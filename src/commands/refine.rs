use crate::impg::AdjustedInterval;
use crate::impg_index::ImpgIndex;
use crate::sequence_index::UnifiedSequenceIndex;
use crate::subset_filter::{apply_subset_filter, SubsetFilter};
use crate::syng::SyngSeedFilter;
use crate::syng_transitive::one_hop_with_query_spans;

use coitrees::{COITree, Interval, IntervalTree};
use log::{debug, info, warn};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use sweepga::pansn::PanSnLevel;

/// Blacklist data structure: sequence name -> interval tree of blacklisted ranges
pub type Blacklist = FxHashMap<String, COITree<(), u32>>;

/// Configuration parameters for the refinement routine.
/// Mirrors CLI flags and constrains how aggressively flanks can be explored while
/// searching for loci that remain well supported at both boundaries.
pub struct RefineConfig<'a> {
    pub span_bp: i32,
    /// Maximum per-side expansion; <=1 interpreted as fraction of the locus, >1 as absolute bp.
    pub max_extension: f64,
    /// Aggregation level used when counting boundary support (PanSN).
    pub support_level: PanSnLevel,
    pub extension_step: i32,
    pub merge_distance: i32,
    pub min_identity: Option<f64>,
    pub use_transitive_bfs: bool,
    pub use_transitive_dfs: bool,
    pub max_transitive_depth: u16,
    pub min_transitive_len: i32,
    pub min_distance_between_ranges: i32,
    pub subset_filter: Option<&'a SubsetFilter>,
    pub blacklist: Option<&'a Blacklist>,
    pub approximate_mode: bool,
    /// Set when the index is a SYNG index: the homologs of each candidate
    /// region come from the one-hop syng query of `impg query`.
    pub syng: Option<SyngRefine<'a>>,
}

/// Parameters of the one-hop syng query (see `impg query` on a SYNG index).
pub struct SyngRefine<'a> {
    /// Sequences for the boundary realignment of each homolog.
    pub sequence_index: &'a UnifiedSequenceIndex,
    pub padding: u64,
    pub extension: u64,
    pub extend_budget: u64,
    pub min_chain_anchors: usize,
    pub min_chain_fraction: f64,
    pub seed_filter: SyngSeedFilter,
    pub max_chain_gap: u64,
}

/// Summary for each refined interval produced by [`run_refine`].
pub struct RefineRecord {
    pub chrom: String,
    pub refined_start: i32,
    pub refined_end: i32,
    pub original_start: i32,
    pub original_end: i32,
    pub label: String,
    pub applied_left_extension: i32,
    pub applied_right_extension: i32,
    pub support_count: usize,
    pub original_support_count: usize,
    pub support_entities: Vec<SupportEntity>,
}

#[derive(Clone, Debug)]
pub struct SupportEntity {
    pub sequence: String,
    pub start: i32,
    pub end: i32,
}

struct SampleInterval {
    query_start: i32,
    query_end: i32,
    target_start: i32,
    target_end: i32,
    /// Target ranges of the alignments merged into this interval
    target_pieces: Vec<(i32, i32)>,
}

/// Candidate solution capturing a concrete left/right expansion and its support.
#[derive(Clone)]
struct CandidateResult {
    start: i32,
    end: i32,
    left_extension: i32,
    right_extension: i32,
    support_count: usize,
    support_entities: Vec<SupportEntity>,
}

fn validate_refine_config(config: &RefineConfig<'_>) -> io::Result<()> {
    if config.extension_step <= 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "extension_step must be positive, got {}",
                config.extension_step
            ),
        ));
    }
    if !config.max_extension.is_finite() || config.max_extension < 0.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "max_extension must be finite and non-negative, got {}",
                config.max_extension
            ),
        ));
    }
    Ok(())
}

/// Run the refinement procedure on the provided ranges
pub fn run_refine(
    impg: &impl ImpgIndex,
    ranges: &[(String, (i32, i32), String)],
    config: RefineConfig<'_>,
) -> io::Result<Vec<RefineRecord>> {
    validate_refine_config(&config)?;
    if impg.syng_index_ref().is_some() != config.syng.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "refine takes syng query parameters with a SYNG index, and only then",
        ));
    }

    info!(
        "Refining {} range(s) with support aggregated by {:?} (span_bp={}, max_extension={}, extension_step={})",
        ranges.len(),
        config.support_level,
        config.span_bp,
        config.max_extension,
        config.extension_step
    );

    if matches!(
        config.support_level,
        PanSnLevel::Sample | PanSnLevel::Haplotype
    ) {
        info!(
            "Early termination enabled for {:?} aggregation",
            config.support_level
        );
    }

    // Build sequence index if impg has sequence files (needed for 1aln support)
    let sequence_index = if !impg.sequence_files().is_empty() {
        info!(
            "Building sequence index from {} file(s) for 1aln support",
            impg.sequence_files().len()
        );
        Some(UnifiedSequenceIndex::from_files(impg.sequence_files())?)
    } else {
        None
    };

    let intermediate: Vec<Result<(usize, RefineRecord), io::Error>> = ranges
        .par_iter()
        .enumerate()
        .map(|(idx, (chrom, (orig_start, orig_end), label))| {
            refine_single_range(
                impg,
                chrom,
                *orig_start,
                *orig_end,
                label,
                &config,
                sequence_index.as_ref(),
            )
            .map(|record| (idx, record))
        })
        .collect();

    let mut ordered = Vec::with_capacity(intermediate.len());
    for entry in intermediate {
        let (idx, record) = entry?;
        ordered.push((idx, record));
    }

    ordered.sort_unstable_by_key(|(idx, _)| *idx);

    Ok(ordered.into_iter().map(|(_, record)| record).collect())
}

fn refine_single_range(
    impg: &impl ImpgIndex,
    chrom: &str,
    orig_start: i32,
    orig_end: i32,
    label: &str,
    config: &RefineConfig<'_>,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<RefineRecord> {
    if orig_end <= orig_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid range {}:{}-{} (end must be greater than start)",
                chrom, orig_start, orig_end
            ),
        ));
    }

    let Some(target_id) = impg.seq_index().get_id(chrom) else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Target sequence '{chrom}' not found in index"),
        ));
    };
    let Some(seq_len) = impg.seq_index().get_len_from_id(target_id) else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Length for sequence '{chrom}' missing from index"),
        ));
    };
    let seq_len = seq_len as i32;

    let locus_len = (orig_end - orig_start).max(0);
    let max_extension_bp = if config.max_extension <= 1.0 {
        ((locus_len as f64) * config.max_extension)
            .ceil()
            .clamp(0.0, i32::MAX as f64) as i32
    } else {
        config.max_extension.ceil().clamp(0.0, i32::MAX as f64) as i32
    };
    let max_extension_bp = max_extension_bp.max(0);

    // Compute max possible entities once for pansn-mode
    let max_entities = if matches!(
        config.support_level,
        PanSnLevel::Sample | PanSnLevel::Haplotype
    ) {
        let max = compute_max_entities(impg, target_id, config.support_level, config.subset_filter);
        debug!(
            "Maximum possible {:?} for target {}: {}",
            config.support_level, chrom, max
        );
        Some(max)
    } else {
        None
    };

    // Pre-populate CIGAR cache for max interval (if not using transitive queries).
    // Approximate mode never reads a CIGAR, so the cache stays empty.
    let mut cigar_cache: FxHashMap<(u32, u64), Vec<crate::impg::CigarOp>> = FxHashMap::default();
    if !config.use_transitive_bfs && !config.use_transitive_dfs && !config.approximate_mode {
        let max_start = orig_start.saturating_sub(max_extension_bp).max(0);
        let max_end = orig_end.saturating_add(max_extension_bp).min(seq_len);
        debug!(
            "Pre-loading CIGARs for max interval {}:{}-{} to cache",
            chrom, max_start, max_end
        );
        impg.populate_cigar_cache(
            target_id,
            max_start,
            max_end,
            config.min_identity,
            sequence_index,
            &mut cigar_cache,
        );
        debug!("Cached {} CIGARs for this region", cigar_cache.len());
    }

    // Build the grid of candidate flank sizes based on dynamic constraints.
    let flanks = build_flanks(max_extension_bp, config.extension_step);
    debug!(
        "Evaluating {} flank steps up to {} bp per side (max_extension={}) for region {}:{}-{}",
        flanks.len(),
        max_extension_bp,
        if config.max_extension <= 1.0 {
            format!("{:.2}x locus", config.max_extension)
        } else {
            format!("{:.0} bp", config.max_extension)
        },
        chrom,
        orig_start,
        orig_end
    );

    let evaluate = |left: i32, right: i32| -> io::Result<Option<CandidateResult>> {
        evaluate_candidate(
            impg,
            target_id,
            chrom,
            orig_start,
            orig_end,
            seq_len,
            left,
            right,
            config,
            sequence_index,
            max_entities,
            &cigar_cache,
        )
    };
    let reduce_candidates =
        |candidates: Vec<io::Result<CandidateResult>>| -> io::Result<Option<CandidateResult>> {
            let mut best = None;
            for candidate in candidates {
                best = update_best_candidate(best, candidate?);
            }
            Ok(best)
        };

    // Helper to check if candidate has reached maximum support
    let check_max = |candidate: &Option<CandidateResult>| -> bool {
        if let (Some(max), Some(c)) = (max_entities, candidate.as_ref()) {
            c.support_count >= max
        } else {
            false
        }
    };

    let mut best_candidate: Option<CandidateResult> = None;

    // Evaluate baseline (0,0) first
    let baseline_candidate = evaluate(0, 0)?;
    let original_support_count = baseline_candidate
        .as_ref()
        .map(|c| c.support_count)
        .unwrap_or(0);

    if let Some(candidate) = baseline_candidate {
        best_candidate = Some(candidate);
    }

    // If baseline already at max, skip all exploration
    if check_max(&best_candidate) {
        debug!(
            "Baseline already has maximum support ({}/{}), skipping flank exploration for {}:{}-{}",
            original_support_count,
            max_entities.unwrap(),
            chrom,
            orig_start,
            orig_end
        );
    } else {
        // Search for minimal left extension, excluding 0 (already evaluated as baseline)
        if let Some(candidate) = reduce_candidates(
            flanks
                .par_iter()
                .filter(|&&left| left > 0)
                .filter_map(|&left| match evaluate(left, 0) {
                    Ok(Some(candidate)) => Some(Ok(candidate)),
                    Ok(None) => None,
                    Err(err) => Some(Err(err)),
                })
                .collect(),
        )? {
            best_candidate = update_best_candidate(best_candidate, candidate);
        }

        // Early exit if we've reached maximum support
        if check_max(&best_candidate) {
            debug!(
            "Reached maximum support ({}/{}) after left extension, skipping further exploration for {}:{}-{}",
            best_candidate.as_ref().unwrap().support_count,
            max_entities.unwrap(),
            chrom,
            orig_start,
            orig_end
        );
        } else {
            let left_fixed = best_candidate
                .as_ref()
                .map(|c| c.left_extension)
                .unwrap_or(0);

            // Next, keep the chosen left flank fixed and look for the best right expansion.
            if let Some(candidate) = reduce_candidates(
                flanks
                    .par_iter()
                    .filter(|&&right| right != 0)
                    .filter_map(|&right| match evaluate(left_fixed, right) {
                        Ok(Some(candidate)) => Some(Ok(candidate)),
                        Ok(None) => None,
                        Err(err) => Some(Err(err)),
                    })
                    .collect(),
            )? {
                best_candidate = update_best_candidate(best_candidate, candidate);
            }

            // Early exit if we've reached maximum support
            if check_max(&best_candidate) {
                debug!(
                "Reached maximum support ({}/{}) after right extension, skipping re-optimization for {}:{}-{}",
                best_candidate.as_ref().unwrap().support_count,
                max_entities.unwrap(),
                chrom,
                orig_start,
                orig_end
            );
            } else {
                let right_fixed = best_candidate
                    .as_ref()
                    .map(|c| c.right_extension)
                    .unwrap_or(0);

                // Finally, re-optimise the left flank while holding the right flank steady to capture asymmetric trade-offs.
                if let Some(candidate) = reduce_candidates(
                    flanks
                        .par_iter()
                        .filter(|&&left| left != left_fixed)
                        .filter_map(|&left| match evaluate(left, right_fixed) {
                            Ok(Some(candidate)) => Some(Ok(candidate)),
                            Ok(None) => None,
                            Err(err) => Some(Err(err)),
                        })
                        .collect(),
                )? {
                    best_candidate = update_best_candidate(best_candidate, candidate);
                }
            }
        }
    }

    let Some(best_candidate) = best_candidate else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "No valid flank sizes evaluated for region {}:{}-{}",
                chrom, orig_start, orig_end
            ),
        ));
    };

    debug!(
        "Selected flanks left={}bp right={}bp for region {}:{}-{} (supporting {:?}: {} -> {})",
        best_candidate.left_extension,
        best_candidate.right_extension,
        chrom,
        best_candidate.start,
        best_candidate.end,
        config.support_level,
        original_support_count,
        best_candidate.support_count
    );

    Ok(RefineRecord {
        chrom: chrom.to_string(),
        refined_start: best_candidate.start,
        refined_end: best_candidate.end,
        original_start: orig_start,
        original_end: orig_end,
        label: label.to_string(),
        applied_left_extension: best_candidate.left_extension,
        applied_right_extension: best_candidate.right_extension,
        support_count: best_candidate.support_count,
        original_support_count,
        support_entities: best_candidate.support_entities,
    })
}

/// Evaluate a single `(left_flank, right_flank)` combination and return its support summary.
fn evaluate_candidate(
    impg: &impl ImpgIndex,
    target_id: u32,
    chrom: &str,
    orig_start: i32,
    orig_end: i32,
    seq_len: i32,
    left_flank: i32,
    right_flank: i32,
    config: &RefineConfig<'_>,
    sequence_index: Option<&UnifiedSequenceIndex>,
    max_entities: Option<usize>,
    cigar_cache: &FxHashMap<(u32, u64), Vec<crate::impg::CigarOp>>,
) -> io::Result<Option<CandidateResult>> {
    let tentative_start = orig_start.saturating_sub(left_flank);
    let tentative_end = orig_end.saturating_add(right_flank);

    let start = tentative_start.max(0);
    let end = tentative_end.min(seq_len);

    if end <= start {
        warn!(
            "Skipping non-positive range {}:{}-{} after applying flanks L{} R{}",
            chrom, start, end, left_flank, right_flank
        );
        return Ok(None);
    }

    let mut overlaps = Vec::new();
    query_overlaps(
        impg,
        target_id,
        (start, end),
        config,
        sequence_index,
        &mut overlaps,
        cigar_cache,
    )?;

    apply_subset_filter(impg, target_id, &mut overlaps, config.subset_filter);

    let stats = compute_supporting_stats(
        impg,
        config.support_level,
        target_id,
        &overlaps,
        start,
        end,
        config.span_bp,
        config.merge_distance,
        max_entities,
        config.blacklist,
    );

    let left_extension = orig_start.saturating_sub(start);
    let right_extension = end.saturating_sub(orig_end);

    let candidate = CandidateResult {
        start,
        end,
        left_extension,
        right_extension,
        support_count: stats.aggregated,
        support_entities: stats.survivors,
    };

    Ok(Some(candidate))
}

fn query_overlaps(
    impg: &impl ImpgIndex,
    target_id: u32,
    range: (i32, i32),
    config: &RefineConfig<'_>,
    sequence_index: Option<&UnifiedSequenceIndex>,
    buffer: &mut Vec<AdjustedInterval>,
    cigar_cache: &FxHashMap<(u32, u64), Vec<crate::impg::CigarOp>>,
) -> io::Result<()> {
    buffer.clear();

    let mut results = if let (Some(syng), Some(index)) = (&config.syng, impg.syng_index_ref()) {
        let name = impg.seq_index().name_of(target_id)?;
        let hits = one_hop_with_query_spans(
            index,
            name,
            range.0 as u64,
            range.1 as u64,
            syng.padding,
            syng.extension,
            syng.extend_budget,
            syng.min_chain_anchors,
            syng.min_chain_fraction,
            None,
            syng.seed_filter,
            config.merge_distance,
            syng.max_chain_gap,
            syng.sequence_index,
        )?;
        // Each homolog with the span of the region it covers as its target.
        hits.into_iter()
            .map(|(h, (qs, qe))| {
                let id = impg.seq_index().get_id(&h.genome).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "syng homolog sequence '{}' missing from the index",
                            h.genome
                        ),
                    )
                })?;
                let (first, last) = if h.strand == '-' {
                    (h.end as i32, h.start as i32)
                } else {
                    (h.start as i32, h.end as i32)
                };
                Ok((
                    Interval::new(first, last, id),
                    Vec::new(),
                    Interval::new(qs as i32, qe as i32, target_id),
                ))
            })
            .collect::<io::Result<Vec<AdjustedInterval>>>()?
    } else if config.use_transitive_bfs {
        impg.query_transitive_bfs(
            target_id,
            range.0,
            range.1,
            None,
            config.max_transitive_depth,
            config.min_transitive_len,
            config.min_distance_between_ranges,
            None, // No min_output_length for refine
            false,
            config.min_identity,
            sequence_index,
            config.approximate_mode,
            config.subset_filter,
            false, // Refine counts spans: strand does not matter
        )?
    } else if config.use_transitive_dfs {
        impg.query_transitive_dfs(
            target_id,
            range.0,
            range.1,
            None,
            config.max_transitive_depth,
            config.min_transitive_len,
            config.min_distance_between_ranges,
            None, // No min_output_length for refine
            false,
            config.min_identity,
            sequence_index,
            config.approximate_mode,
            config.subset_filter,
            false, // Refine counts spans: strand does not matter
        )?
    } else {
        impg.query_with_cache(
            target_id,
            range.0,
            range.1,
            false,
            config.min_identity,
            sequence_index,
            cigar_cache,
            config.approximate_mode,
        )?
    };

    buffer.append(&mut results);
    Ok(())
}

/// Maintain the best-so-far candidate when combining sequential passes.
fn update_best_candidate(
    best: Option<CandidateResult>,
    candidate: CandidateResult,
) -> Option<CandidateResult> {
    match best {
        Some(current) => {
            if compare_candidates(&candidate, &current) == Ordering::Greater {
                Some(candidate)
            } else {
                Some(current)
            }
        }
        None => Some(candidate),
    }
}

fn compare_candidates(a: &CandidateResult, b: &CandidateResult) -> Ordering {
    a.support_count
        .cmp(&b.support_count)
        .then_with(|| {
            let a_total = a.left_extension + a.right_extension;
            let b_total = b.left_extension + b.right_extension;
            b_total.cmp(&a_total)
        })
        .then_with(|| {
            let a_max = a.left_extension.max(a.right_extension);
            let b_max = b.left_extension.max(b.right_extension);
            b_max.cmp(&a_max)
        })
        .then_with(|| {
            let a_len = a.end - a.start;
            let b_len = b.end - b.start;
            b_len.cmp(&a_len)
        })
}

struct SupportStats {
    aggregated: usize,
    survivors: Vec<SupportEntity>,
}

/// Compute the maximum number of unique entities (samples/haplotypes) that align to the target.
/// This counts all entities without applying the blacklist filter, but respects the subset filter.
fn compute_max_entities(
    impg: &impl ImpgIndex,
    target_id: u32,
    level: PanSnLevel,
    subset_filter: Option<&SubsetFilter>,
) -> usize {
    let mut unique_entities = FxHashSet::default();

    // Get the target's entity key to exclude it from the list
    let target_key = impg
        .seq_index()
        .get_name(target_id)
        .and_then(|name| sweepga::pansn::extract_pansn_key(name, level));

    let mut add = |id: u32| {
        if let Some(name) = impg.seq_index().get_name(id) {
            // Apply subset filter if provided
            if subset_filter.is_some_and(|filter| !filter.matches(name)) {
                return;
            }
            if let Some(key) = sweepga::pansn::extract_pansn_key(name, level) {
                // Exclude the target's entity key
                if Some(&key) != target_key.as_ref() {
                    unique_entities.insert(key);
                }
            }
        }
    };
    if impg.syng_index_ref().is_some() {
        // A SYNG index has no per-target alignments: every sequence in it
        // can hold a homolog.
        for id in impg.target_ids() {
            add(id);
        }
    } else if let Some(tree) = impg.get_or_load_tree(target_id) {
        // Get or load the interval tree for this target (handles lazy loading)
        // and iterate through all intervals that align to this target
        for interval in tree.iter() {
            let query_id = interval.metadata.query_id();
            if query_id != target_id {
                add(query_id); // Skip self-alignments
            }
        }
    }

    unique_entities.len()
}

fn compute_supporting_stats(
    impg: &impl ImpgIndex,
    level: PanSnLevel,
    target_id: u32,
    overlaps: &[AdjustedInterval],
    region_start: i32,
    region_end: i32,
    span_bp: i32,
    merge_distance: i32,
    max_entities: Option<usize>,
    blacklist: Option<&Blacklist>,
) -> SupportStats {
    let (aggregated, survivors) = compute_support_sets(
        impg,
        level,
        target_id,
        overlaps,
        region_start,
        region_end,
        span_bp,
        merge_distance,
        max_entities,
        blacklist,
    );

    SupportStats {
        aggregated: aggregated.len(),
        survivors,
    }
}

fn compute_support_sets(
    impg: &impl ImpgIndex,
    level: PanSnLevel,
    target_id: u32,
    overlaps: &[AdjustedInterval],
    region_start: i32,
    region_end: i32,
    span_bp: i32,
    merge_distance: i32,
    max_possible: Option<usize>,
    blacklist: Option<&Blacklist>,
) -> (FxHashSet<String>, Vec<SupportEntity>) {
    let mut aggregated = FxHashSet::default();
    let mut sequence_ranges: FxHashMap<String, (i32, i32)> = FxHashMap::default();

    if overlaps.is_empty() {
        return (aggregated, Vec::new());
    }

    let mut per_sample: FxHashMap<u32, Vec<SampleInterval>> = FxHashMap::default();

    for (query_interval, _, target_interval) in overlaps.iter() {
        if query_interval.metadata == target_id {
            continue;
        }

        let q_start = query_interval.first.min(query_interval.last);
        let q_end = query_interval.first.max(query_interval.last);
        let t_start = target_interval.first.min(target_interval.last);
        let t_end = target_interval.first.max(target_interval.last);

        per_sample
            .entry(query_interval.metadata)
            .or_default()
            .push(SampleInterval {
                query_start: q_start,
                query_end: q_end,
                target_start: t_start,
                target_end: t_end,
                target_pieces: vec![(t_start, t_end)],
            });
    }

    let effective_span = (region_end - region_start).max(0).min(span_bp.max(0));

    for (sample_id, intervals) in per_sample {
        let merged = merge_intervals(intervals, merge_distance);

        let mut query_range: Option<(i32, i32)> = None;
        for interval in &merged {
            if covers_boundaries(interval, region_start, region_end, effective_span) {
                let q_start = interval.query_start.min(interval.query_end);
                let q_end = interval.query_start.max(interval.query_end);
                query_range = Some(match query_range {
                    Some((s, e)) => (s.min(q_start), e.max(q_end)),
                    None => (q_start, q_end),
                });
            }
        }

        if let (Some((q_start, q_end)), Some(name)) =
            (query_range, impg.seq_index().get_name(sample_id))
        {
            // Check if this query range overlaps with any blacklisted region
            if let Some(bl) = blacklist {
                if let Some(tree) = bl.get(name) {
                    let mut has_overlap = false;
                    tree.query(q_start, q_end, |_| {
                        has_overlap = true;
                    });
                    if has_overlap {
                        // This interval overlaps with a blacklisted range, skip it
                        continue;
                    }
                }
            }

            let seq_name = name.to_string();
            let entry = sequence_ranges
                .entry(seq_name.clone())
                .or_insert((q_start, q_end));
            entry.0 = entry.0.min(q_start);
            entry.1 = entry.1.max(q_end);
            if let Some(key) = sweepga::pansn::extract_pansn_key(name, level) {
                aggregated.insert(key);
                // Early termination: if we've reached the maximum possible entities, stop
                if let Some(max) = max_possible {
                    if aggregated.len() >= max {
                        break;
                    }
                }
            }
        }
    }

    let mut survivors: Vec<SupportEntity> = sequence_ranges
        .into_iter()
        .map(|(sequence, (start, end))| SupportEntity {
            sequence,
            start,
            end,
        })
        .collect();
    survivors.sort_unstable_by(|a, b| {
        a.sequence
            .cmp(&b.sequence)
            .then_with(|| a.start.cmp(&b.start))
    });

    (aggregated, survivors)
}

/// True if the merged interval spans the region and its alignments cover
/// at least `span` target bases inside each boundary window.
fn covers_boundaries(
    interval: &SampleInterval,
    region_start: i32,
    region_end: i32,
    span: i32,
) -> bool {
    if interval.target_start > region_start || interval.target_end < region_end {
        return false;
    }
    if span <= 0 {
        return true;
    }
    covered_bases(&interval.target_pieces, region_start, region_start + span) >= span
        && covered_bases(&interval.target_pieces, region_end - span, region_end) >= span
}

/// Bases of `[start, end)` covered by the union of `pieces`.
fn covered_bases(pieces: &[(i32, i32)], start: i32, end: i32) -> i32 {
    if end <= start || pieces.is_empty() {
        return 0;
    }
    if pieces.len() == 1 {
        let (s, e) = pieces[0];
        return (e.min(end) - s.max(start)).max(0);
    }
    let mut clipped: Vec<_> = pieces
        .iter()
        .filter_map(|&(s, e)| {
            let cs = s.max(start);
            let ce = e.min(end);
            (cs < ce).then_some((cs, ce))
        })
        .collect();
    if clipped.is_empty() {
        return 0;
    }
    clipped.sort_unstable();
    let mut covered_to = start;
    clipped
        .into_iter()
        .map(|(s, e)| {
            let n = (e - s.max(covered_to)).max(0);
            covered_to = covered_to.max(e);
            n
        })
        .sum()
}

fn merge_intervals(mut intervals: Vec<SampleInterval>, merge_distance: i32) -> Vec<SampleInterval> {
    if intervals.is_empty() {
        return intervals;
    }

    if merge_distance < 0 {
        return intervals;
    }

    intervals.sort_by(|a, b| {
        a.query_start
            .cmp(&b.query_start)
            .then_with(|| a.query_end.cmp(&b.query_end))
    });

    let mut merged = Vec::with_capacity(intervals.len());
    let mut iter = intervals.into_iter();
    let mut current = iter.next().unwrap();

    for next in iter {
        if should_merge(&current, &next, merge_distance) {
            current.query_start = current.query_start.min(next.query_start);
            current.query_end = current.query_end.max(next.query_end);
            current.target_start = current.target_start.min(next.target_start);
            current.target_end = current.target_end.max(next.target_end);
            current.target_pieces.extend(next.target_pieces);
        } else {
            merged.push(current);
            current = next;
        }
    }

    merged.push(current);
    merged
}

/// Two intervals of the same sequence merge when they overlap, or when the gap
/// between them is at most `merge_distance`, on the query (homolog) axis.
/// Overlap on the target axis alone does not merge: paralogs far apart on the
/// homolog would otherwise join the ortholog and count as one spanning copy.
/// A negative `merge_distance` disables merging.
fn should_merge(a: &SampleInterval, b: &SampleInterval, merge_distance: i32) -> bool {
    merge_distance >= 0
        && interval_gap(a.query_start, a.query_end, b.query_start, b.query_end)
            <= i64::from(merge_distance)
}

/// Gap in bp between `[a0, a1)` and `[b0, b1)`: 0 when they overlap or touch.
/// Computed in i64 so extreme i32 coordinates cannot overflow.
fn interval_gap(a0: i32, a1: i32, b0: i32, b1: i32) -> i64 {
    (i64::from(b0) - i64::from(a1))
        .max(i64::from(a0) - i64::from(b1))
        .max(0)
}

fn build_flanks(max_extension: i32, step: i32) -> Vec<i32> {
    if max_extension <= 0 {
        return vec![0];
    }
    if step <= 0 {
        return vec![0, max_extension];
    }

    let mut flanks = Vec::new();
    let mut current = 0;

    while current <= max_extension {
        flanks.push(current);
        if max_extension - current < step {
            break;
        }
        current = current.saturating_add(step);
    }

    if flanks.last().copied() != Some(max_extension) {
        flanks.push(max_extension);
    }

    flanks.sort_unstable();
    flanks.dedup();
    flanks
}
/// Parse a BED file to build a blacklist of ranges.
/// Returns a HashMap where keys are sequence names and values are interval trees.
pub fn parse_blacklist_bed(path: &str) -> io::Result<Blacklist> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);

    // Collect intervals per sequence
    let mut intervals_by_seq: FxHashMap<String, Vec<Interval<()>>> = FxHashMap::default();

    for (line_num, line_result) in reader.lines().enumerate() {
        let line = line_result?;
        let line = line.trim();

        // Skip empty lines and comments
        if line.is_empty() || line.starts_with('#') {
            continue;
        }

        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Line {} has fewer than 3 fields in BED file: {}",
                    line_num + 1,
                    path
                ),
            ));
        }

        let chrom = fields[0].to_string();
        let start: i32 = fields[1].parse().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid start position on line {}: {}", line_num + 1, e),
            )
        })?;
        let end: i32 = fields[2].parse().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid end position on line {}: {}", line_num + 1, e),
            )
        })?;

        if end <= start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Invalid range on line {}: end ({}) <= start ({})",
                    line_num + 1,
                    end,
                    start
                ),
            ));
        }

        intervals_by_seq.entry(chrom).or_default().push(Interval {
            first: start,
            last: end,
            metadata: (),
        });
    }

    // Build interval trees for each sequence
    let mut blacklist = Blacklist::default();
    for (chrom, intervals) in intervals_by_seq {
        let tree = COITree::new(&intervals);
        blacklist.insert(chrom, tree);
    }

    Ok(blacklist)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn span_bp_counts_aligned_bases_at_each_edge() {
        let piece = |s, e| SampleInterval {
            query_start: s,
            query_end: e,
            target_start: s,
            target_end: e,
            target_pieces: vec![(s, e)],
        };
        // 10 bp at the left edge, a 50 kb gap, then the rest
        let mut merged =
            merge_intervals(vec![piece(1_000, 1_010), piece(51_010, 100_000)], 200_000);
        assert_eq!(merged.len(), 1);
        let b = merged.pop().unwrap();
        assert!(covers_boundaries(&b, 1_000, 100_000, 10));
        assert!(!covers_boundaries(&b, 1_000, 100_000, 1_000));
        assert!(!covers_boundaries(&b, 900, 100_000, 0));
        assert_eq!(
            covered_bases(&[(0, 600), (500, 1_200), (1_500, 9_000)], 0, 2_000),
            1_700
        );
    }

    #[test]
    fn should_merge_joins_overlaps_and_gaps_within_distance() {
        let interval = |s, e| SampleInterval {
            query_start: s,
            query_end: e,
            target_start: 10_000 + s,
            target_end: 10_000 + e,
            target_pieces: vec![(10_000 + s, 10_000 + e)],
        };
        let merges = |a: (i32, i32), b: (i32, i32), d: i32| {
            let (a, b) = (interval(a.0, a.1), interval(b.0, b.1));
            let forward = should_merge(&a, &b, d);
            assert_eq!(forward, should_merge(&b, &a, d), "merge must not depend on order");
            forward
        };
        // Overlap larger than the merge distance merges
        assert!(merges((0, 10_000), (5_000, 15_000), 100));
        assert!(merges((0, 10_000), (5_000, 15_000), 0));
        // Containment merges
        assert!(merges((0, 10_000), (2_000, 3_000), 100));
        assert!(merges((0, 10_000), (0, 10_000), 0));
        // A gap up to the merge distance merges, touching intervals have gap 0
        assert!(merges((0, 1_000), (1_100, 2_000), 100));
        assert!(merges((0, 1_000), (1_000, 2_000), 0));
        // A gap beyond the merge distance does not merge
        assert!(!merges((0, 1_000), (1_200, 2_000), 100));
        assert!(!merges((0, 1_000), (1_001, 2_000), 0));
        // Extreme coordinates do not overflow
        assert!(!merges((i32::MIN + 20_000, 0), (i32::MAX - 20_000, i32::MAX - 10_001), 100));
        // A negative merge distance disables merging, even for overlaps
        assert!(!merges((0, 10_000), (5_000, 15_000), -1));
        // Overlap on the target axis alone does not merge (a paralog 1 Mb away)
        let paralog = SampleInterval {
            query_start: 1_000_000,
            query_end: 1_010_000,
            ..interval(0, 10_000)
        };
        assert!(!should_merge(&interval(0, 10_000), &paralog, 100));
    }

    #[test]
    fn merge_intervals_joins_pieces_that_overlap_by_more_than_distance() {
        // Two alignments of one sequence across a tandem array with one copy
        // fewer than the target: the pieces overlap by about 15 kb on both axes.
        let piece = |qs, qe, ts, te| SampleInterval {
            query_start: qs,
            query_end: qe,
            target_start: ts,
            target_end: te,
            target_pieces: vec![(ts, te)],
        };
        let merged = merge_intervals(
            vec![
                piece(532_455, 552_503, 531_119, 551_182),
                piece(527_577, 547_546, 522_366, 542_331),
            ],
            10_000,
        );
        assert_eq!(merged.len(), 1);
        let m = &merged[0];
        assert_eq!((m.query_start, m.query_end), (527_577, 552_503));
        assert_eq!((m.target_start, m.target_end), (522_366, 551_182));
        assert!(covers_boundaries(m, 522_366, 551_182, 1_000));
    }

    #[test]
    fn validate_refine_config_and_build_flanks_reject_invalid_steps() {
        assert_eq!(build_flanks(100, 0), vec![0, 100]);
        let mut config = RefineConfig {
            span_bp: 100,
            max_extension: 0.5,
            support_level: PanSnLevel::Sample,
            extension_step: 0,
            merge_distance: 1000,
            min_identity: None,
            use_transitive_bfs: false,
            use_transitive_dfs: false,
            max_transitive_depth: 0,
            min_transitive_len: 0,
            min_distance_between_ranges: 0,
            subset_filter: None,
            blacklist: None,
            approximate_mode: false,
            syng: None,
        };
        assert_eq!(
            validate_refine_config(&config).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
        config.extension_step = 100;
        config.max_extension = f64::NAN;
        assert_eq!(
            validate_refine_config(&config).unwrap_err().kind(),
            io::ErrorKind::InvalidInput
        );
    }
}
