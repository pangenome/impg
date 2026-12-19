// lib.rs
#![recursion_limit = "512"]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::type_complexity)]
pub mod agc_index;
pub mod alignment_record;
pub mod commands;
pub mod faidx;
pub mod fasta;
pub mod forest_map;
pub mod genome_inference;
pub mod genotyping;
pub mod gfa_self_loops;
pub mod graph;
pub mod graph_pipeline;
pub mod graph_report;
pub mod impg;
pub mod impg_index;
pub mod multi_impg;
pub mod onealn;
pub mod pack;
pub mod paf;
mod partition_profile;
pub mod projection;
pub mod region_filter;
pub mod render_bundle;
pub mod resolution;
pub mod sample_mem_bwt;
pub mod seqidx;
pub mod sequence_index;
pub mod sequence_namespace;
pub mod smooth;
pub mod subset_filter;
pub mod syng;
pub mod syng_graph;
pub mod syng_graph_norm;
pub mod syng_one_hop;
pub mod syng_parallel;
pub mod syng_transitive;
pub mod tpa_parser;

/// GFA engine selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum GfaEngine {
    /// Alignment + seqwish graph induction + smoothing + gfaffix normalization
    Pggb,
    /// Alignment + seqwish graph induction + gfaffix normalization (no smoothing)
    Seqwish,
    /// Single-pass partial order alignment (POA)
    Poa,
    /// Syng-native: anchor-seeded BiWFA between allwave-sparsified pairs,
    /// strand-groomed to partition reference frame, indel-left-aligned,
    /// then fed to seqwish. Fast path for many-haplotype low-divergence
    /// partitions — skips running an external aligner (wfmash/fastGA) by
    /// reusing the syng anchor chains the partition step already computed.
    ///
    /// Pipeline stages (to be filled in):
    ///   1. per-partition distance matrix from syng shared-anchor counts
    ///   2. pair selection via `sweepga::knn_graph::extract_tree_pairs_from_matrix`
    ///   3. strand groom: reverse-complement members to match partition-ref frame
    ///   4. anchor-seeded BiWFA: match blocks from syncmers, fill inter-anchor gaps
    ///   5. left-align indels in partition-ref frame
    ///   6. emit PAF → seqwish → GFA
    SyngNative,
    /// Syng-local: extract query-selected sequences, build a fresh regional
    /// syng syncmer graph with explicit local syncmer parameters, then apply
    /// the same blunt/crush/sort graph transforms as other GFA engines.
    SyngLocal,
}

pub const DEFAULT_SYNG_GFA_SORT_PIPELINE: &str = "Ygs";

/// Configuration for a post-crush smoothxg pass applied as a pipeline stage.
/// Distinct from the pggb-engine smoothing knobs in `EngineOpts` because it
/// is a separate stage with its own enable/disable flag (`Option<...>`) and
/// reuses the same defaults pggb does.
#[derive(Clone, Debug)]
pub struct SmoothPipelineConfig {
    pub target_poa_lengths: Vec<usize>,
    pub max_node_length: usize,
    pub poa_padding_fraction: f64,
    pub block_source: smooth::SmoothBlockSource,
    pub flubble_reference_names: Vec<String>,
}

impl Default for SmoothPipelineConfig {
    fn default() -> Self {
        Self {
            target_poa_lengths: vec![700, 1100],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            block_source: smooth::SmoothBlockSource::PathOverlap,
            flubble_reference_names: Vec::new(),
        }
    }
}

/// Resolved engine configuration passed to subcommand functions.
#[derive(Clone)]
pub struct EngineOpts {
    pub engine: GfaEngine,
    /// Syng GFA mode when `engine` is `GfaEngine::SyngNative` or
    /// `GfaEngine::SyngLocal`.
    pub syng_gfa_mode: Option<commands::syng2gfa::SyngGfaMode>,
    /// Optional assertion about the syncmer scheme of a syng input index
    /// (`SyngNative`) or requested local rebuild scheme (`SyngLocal`).
    pub syng_params: Option<syng::SyncmerParams>,
    /// Frequency-aware node sharing policy for syng-native local GFA output.
    pub syng_gfa_frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask,
    pub pipeline: commands::graph::GraphBuildConfig,
    // Smoothxg-style smoothing parameters (pggb engine)
    /// Target POA length(s) per pass — one value per smoothing pass (default: [700, 1100]).
    pub target_poa_lengths: Vec<usize>,
    pub max_node_length: usize,
    pub poa_padding_fraction: f64,
    /// When set, activates the partitioned GFA pipeline: build per-partition GFA,
    /// lace together, then run gfaffix once at the end.
    pub partition_size: Option<usize>,
    /// Optional exact path-preserving blunt-graph resolution pass.
    pub crush_config: Option<resolution::ResolutionConfig>,
    /// Optional post-crush smoothxg pass on the whole graph.
    pub smooth_after_crush: Option<SmoothPipelineConfig>,
    /// Optional final gfasort pipeline, e.g. `Yg` or `Ygs`. Currently enabled
    /// by default for syng-native GFA output and for any graph-output `:crush`
    /// stage; disabled for already-normalized alignment engines otherwise.
    pub graph_sort_pipeline: Option<String>,
}

/// Minimal ImpgIndex wrapper around a SequenceIndex for syng query path.
/// Only `seq_index()` is functional; query methods are not called.
struct SeqIndexWrapper {
    seq_index: seqidx::SequenceIndex,
}

impl impg_index::ImpgIndex for SeqIndexWrapper {
    // Bare-minimum wrapper for `dispatch_gfa_engine_with_seq_index`:
    // every method returns a safe empty value so this can sit inside
    // a heterogeneous `Vec<Arc<dyn ImpgIndex + Send + Sync>>` without
    // risking a panic. Only `seq_index()` is called in practice.
    fn seq_index(&self) -> &seqidx::SequenceIndex {
        &self.seq_index
    }

    fn query(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        Ok(Vec::new())
    }

    fn query_with_cache(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: &rustc_hash::FxHashMap<(u32, u64), Vec<impg::CigarOp>>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        Ok(Vec::new())
    }

    fn populate_cigar_cache(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: &mut rustc_hash::FxHashMap<(u32, u64), Vec<impg::CigarOp>>,
    ) {
    }

    fn query_transitive_dfs(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: Option<&rustc_hash::FxHashMap<u32, impg::SortedRanges>>,
        _: u16,
        _: i32,
        _: i32,
        _: Option<i32>,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
        _: Option<&subset_filter::SubsetFilter>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        Ok(Vec::new())
    }

    fn query_transitive_bfs(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: Option<&rustc_hash::FxHashMap<u32, impg::SortedRanges>>,
        _: u16,
        _: i32,
        _: i32,
        _: Option<i32>,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
        _: Option<&subset_filter::SubsetFilter>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        Ok(Vec::new())
    }

    fn get_or_load_tree(
        &self,
        _: u32,
    ) -> Option<std::sync::Arc<coitrees::BasicCOITree<impg::QueryMetadata, u32>>> {
        None
    }

    fn target_ids(&self) -> Vec<u32> {
        (0..self.seq_index.len() as u32).collect()
    }

    fn remove_cached_tree(&self, _: u32) {}

    fn sequence_files(&self) -> &[String] {
        &[]
    }
}

/// Full ImpgIndex adapter around a SyngIndex.
///
/// Translates `query_transitive_dfs`/`bfs` calls into `SyngIndex::query_region`
/// so that `partition_alignments` (and any other code taking `&impl ImpgIndex`)
/// can work transparently with syng-based queries.
pub struct SyngImpgWrapper {
    syng_index: syng::SyngIndex,
    seq_index: seqidx::SequenceIndex,
    syng_padding: u64,
    /// Optional chain filter: only chains with at least this many anchors
    /// survive. `None` means no chain-based filtering (raw query_region).
    /// Populated via [`Self::with_chain_filter`].
    min_chain_anchors: Option<usize>,
    min_chain_fraction: f64,
}

impl SyngImpgWrapper {
    pub fn new(
        syng_index: syng::SyngIndex,
        seq_index: seqidx::SequenceIndex,
        syng_padding: u64,
    ) -> Self {
        Self {
            syng_index,
            seq_index,
            syng_padding,
            min_chain_anchors: None,
            min_chain_fraction: 0.0,
        }
    }

    /// Enable chain-based filtering in `query_via_syng`. When set, raw syncmer
    /// matches are first plane-sweep-chained (same algorithm as
    /// `query_transitive_ext`), then only chains meeting both thresholds
    /// survive. Weaker/paralog-noise chains are dropped before partition's
    /// union-find sees them.
    pub fn with_chain_filter(mut self, min_chain_anchors: usize, min_chain_fraction: f64) -> Self {
        self.min_chain_anchors = Some(min_chain_anchors.max(1));
        self.min_chain_fraction = min_chain_fraction.clamp(0.0, 1.0);
        self
    }

    /// Borrow the inner `SyngIndex` — for callers that need full
    /// `HomologousInterval` results (strand, genome name) rather than just
    /// coitrees intervals.
    pub fn syng_index(&self) -> &syng::SyngIndex {
        &self.syng_index
    }

    pub fn syng_padding(&self) -> u64 {
        self.syng_padding
    }

    /// Convert syng query_region results into AdjustedInterval format.
    ///
    /// If chain filtering is enabled (via [`Self::with_chain_filter`]),
    /// raw syncmer matches are plane-sweep-chained and filtered by anchor
    /// count / query-coverage fraction before being emitted — otherwise the
    /// raw per-syncmer intervals flow through unchanged.
    fn query_via_syng(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        let name = match self.seq_index.get_name(target_id) {
            Some(n) => n,
            None => return Ok(Vec::new()),
        };
        match self.min_chain_anchors {
            None => self.query_via_syng_raw(name, range_start, range_end),
            Some(min_anchors) => self.query_via_syng_filtered(
                name,
                range_start,
                range_end,
                min_anchors,
                self.min_chain_fraction,
            ),
        }
    }

    /// Transitive discovery honors an explicit chain filter; without one it
    /// takes the capped coverage-only interval path.
    fn query_via_syng_transitive(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        if self.min_chain_anchors.is_some() {
            self.query_via_syng(target_id, range_start, range_end)
        } else {
            self.query_via_syng_intervals(target_id, range_start, range_end)
        }
    }

    /// Map syng interval-only results into AdjustedInterval format.
    ///
    /// Used by transitive queries (partition discovery, similarity, refine):
    /// these callers need homolog coverage, not per-syncmer anchors. The
    /// interval path caps locate work per node and skips the anchor
    /// Cartesian product, which otherwise explodes on low-complexity windows
    /// (satellites, poly-N runs) — see [`syng::SyngIndex::query_region_intervals`].
    fn query_via_syng_intervals(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        let name = match self.seq_index.get_name(target_id) {
            Some(n) => n,
            None => return Ok(Vec::new()),
        };
        let profile_start = partition_profile::backend_enabled().then(std::time::Instant::now);
        let intervals = self
            .syng_index
            .query_region_intervals(name, range_start as u64, range_end as u64, self.syng_padding)
            .map_err(|e| {
                std::io::Error::new(
                    e.kind(),
                    format!(
                        "syng query_region_intervals failed for {}:{}-{}: {}",
                        name, range_start, range_end, e
                    ),
                )
            })?;
        if let Some(start) = profile_start {
            partition_profile::record_backend(partition_profile::BackendMetrics {
                raw_hits: intervals.len(),
                lookup: start.elapsed(),
                ..Default::default()
            });
        }
        Ok(intervals
            .into_iter()
            .filter_map(|iv| {
                let id = self.seq_index.get_id(&iv.genome)?;
                Some(syng_homolog(iv.start, iv.end, iv.strand, id))
            })
            .collect())
    }

    fn query_via_syng_raw(
        &self,
        name: &str,
        range_start: i32,
        range_end: i32,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        let profile_start = partition_profile::backend_enabled().then(std::time::Instant::now);
        let intervals = self
            .syng_index
            .query_region(
                name,
                range_start as u64,
                range_end as u64,
                self.syng_padding,
            )
            .map_err(|e| {
                std::io::Error::new(
                    e.kind(),
                    format!(
                        "syng query_region failed for {}:{}-{}: {}",
                        name, range_start, range_end, e
                    ),
                )
            })?;
        if let Some(start) = profile_start {
            partition_profile::record_backend(partition_profile::BackendMetrics {
                raw_hits: intervals.len(),
                lookup: start.elapsed(),
                ..Default::default()
            });
        }
        Ok(intervals
            .into_iter()
            .filter_map(|iv| {
                let id = self.seq_index.get_id(&iv.genome)?;
                Some(syng_homolog(iv.start, iv.end, iv.strand, id))
            })
            .collect())
    }

    fn query_via_syng_filtered(
        &self,
        name: &str,
        range_start: i32,
        range_end: i32,
        min_anchors: usize,
        min_fraction: f64,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        let profile_start = partition_profile::backend_enabled().then(std::time::Instant::now);
        let hits = self
            .syng_index
            .query_region_with_anchors_ext(
                name,
                range_start as u64,
                range_end as u64,
                self.syng_padding,
                0,
            )
            .map_err(|e| {
                std::io::Error::new(
                    e.kind(),
                    format!(
                        "syng query_region_with_anchors failed for {}:{}-{}: {}",
                        name, range_start, range_end, e
                    ),
                )
            })?;
        let mut metrics = profile_start.map(|start| {
            let lookup = start.elapsed();
            partition_profile::BackendMetrics {
                raw_hits: hits.len(),
                raw_anchors: Some(hits.iter().map(|h| h.anchors.len()).sum()),
                lookup,
                ..Default::default()
            }
        });
        let chain_start = profile_start.map(|_| std::time::Instant::now());
        let syncmer_len = (self.syng_index.params.w + self.syng_index.params.k) as u64;
        let query_range_len = (range_end - range_start).max(0) as u64;
        let effective_min = syng_transitive::effective_min_chain_anchors_for_syncmer(
            query_range_len,
            syncmer_len,
            self.syng_index.params.k as u64,
            min_anchors,
        );
        // Reuse the same extend_budget default as `query_transitive_ext`,
        // but pass the requested anchor support as SweepGA scaffold mass.
        let chained = syng_transitive::chain_anchors_with_sweepga_scaffold_mass(
            hits,
            syncmer_len,
            syng_transitive::DEFAULT_EXTEND_BUDGET_BP,
            (effective_min as u64).saturating_mul(syncmer_len),
        )?;
        if let Some(m) = metrics.as_mut() {
            m.chains = Some(chained.len());
            m.passing_chains = Some(0);
        }
        let min_extent_bp = (query_range_len as f64 * min_fraction.max(0.0)) as u64;
        let result = chained
            .into_iter()
            .filter(|c| {
                if c.anchors.len() < effective_min {
                    return false;
                }
                if min_extent_bp == 0 {
                    return true;
                }
                let mut qmin = u64::MAX;
                let mut qmax = 0u64;
                for a in &c.anchors {
                    qmin = qmin.min(a.query_pos);
                    qmax = qmax.max(a.query_pos);
                }
                qmax.saturating_sub(qmin).saturating_add(syncmer_len) >= min_extent_bp
            })
            .filter_map(|c| {
                if let Some(m) = metrics.as_mut() {
                    *m.passing_chains.as_mut().unwrap() += 1;
                }
                let tid = self.seq_index.get_id(&c.genome)?;
                // Match raw-path AdjustedInterval shape: both fields are the
                // target (homolog) interval. partition uses the first element
                // as "the other genome's region that belongs in this
                // partition" — which is the homolog, not the query region.
                Some(syng_homolog(c.start, c.end, c.strand, tid))
            })
            .collect();
        if let Some(mut metrics) = metrics {
            metrics.chaining = chain_start.map(|start| start.elapsed());
            partition_profile::record_backend(metrics);
        }
        Ok(result)
    }
}

/// A syng homolog as an `AdjustedInterval`: the homolog with its strand, and
/// the same homolog forward in the target slot.
///
/// impg encodes reverse orientation as `first > last`, like
/// `syng_intervals_to_adjusted` in `main.rs`. Building the homolog as
/// `(start, end)` dropped the strand, so reverse-strand homologs were reported
/// forward and never reverse-complemented. The target slot stays forward
/// because partition scales it with `last - first` (`mask_and_update_regions`).
fn syng_homolog(start: u64, end: u64, strand: char, id: u32) -> impg::AdjustedInterval {
    let forward = coitrees::Interval::new(start as i32, end as i32, id);
    let homolog = if strand == '-' {
        coitrees::Interval::new(end as i32, start as i32, id)
    } else {
        forward
    };
    (homolog, Vec::new(), forward)
}

impl impg_index::ImpgIndex for SyngImpgWrapper {
    fn seq_index(&self) -> &seqidx::SequenceIndex {
        &self.seq_index
    }

    fn query(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        self.query_via_syng(target_id, range_start, range_end)
    }

    // CIGAR-cache methods are PAF-native concepts; syng has no cached
    // alignment storage, so they no-op. Reshaped from `unimplemented!()`
    // panics so `SyngImpgWrapper` can safely live inside a heterogeneous
    // `Vec<Arc<dyn ImpgIndex + Send + Sync>>` alongside alignment backends.
    fn query_with_cache(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: &rustc_hash::FxHashMap<(u32, u64), Vec<impg::CigarOp>>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        self.query_via_syng(target_id, range_start, range_end)
    }

    fn populate_cigar_cache(
        &self,
        _: u32,
        _: i32,
        _: i32,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: &mut rustc_hash::FxHashMap<(u32, u64), Vec<impg::CigarOp>>,
    ) {
    }

    fn query_transitive_dfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        _: Option<&rustc_hash::FxHashMap<u32, impg::SortedRanges>>,
        _: u16,
        _: i32,
        _: i32,
        _: Option<i32>,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
        _: Option<&subset_filter::SubsetFilter>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        // syng finds homologs from the queried range itself, not through
        // alignment hops, so there is no strand to compose (last argument).
        self.query_via_syng_transitive(target_id, range_start, range_end)
    }

    fn query_transitive_bfs(
        &self,
        target_id: u32,
        range_start: i32,
        range_end: i32,
        _: Option<&rustc_hash::FxHashMap<u32, impg::SortedRanges>>,
        _: u16,
        _: i32,
        _: i32,
        _: Option<i32>,
        _: bool,
        _: Option<f64>,
        _: Option<&sequence_index::UnifiedSequenceIndex>,
        _: bool,
        _: Option<&subset_filter::SubsetFilter>,
        _: bool,
    ) -> std::io::Result<Vec<impg::AdjustedInterval>> {
        // syng finds homologs from the queried range itself, not through
        // alignment hops, so there is no strand to compose (last argument).
        self.query_via_syng_transitive(target_id, range_start, range_end)
    }

    fn get_or_load_tree(
        &self,
        _: u32,
    ) -> Option<std::sync::Arc<coitrees::BasicCOITree<impg::QueryMetadata, u32>>> {
        // Syng has no alignment interval tree. Returning None is correct —
        // callers that need this (partition / similarity / stats on PAF)
        // should dispatch via `query()` instead.
        None
    }

    fn target_ids(&self) -> Vec<u32> {
        // Every syng-indexed path is a potential target. Map through this
        // wrapper's sequence index so IDs match the caller's namespace.
        self.syng_index
            .name_map
            .path_to_name
            .iter()
            .filter_map(|name| self.seq_index.get_id(name))
            .collect()
    }

    fn remove_cached_tree(&self, _: u32) {}

    fn sequence_files(&self) -> &[String] {
        &[]
    }

    fn syng_index_ref(&self) -> Option<&syng::SyngIndex> {
        Some(&self.syng_index)
    }
}

/// Dispatch GFA generation using a SequenceIndex directly (for syng queries).
///
/// This avoids needing a full ImpgIndex when the intervals come from syng
/// rather than from alignment-based queries.
pub fn dispatch_gfa_engine_with_seq_index(
    seq_index: &seqidx::SequenceIndex,
    query_intervals: &[coitrees::Interval<u32>],
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
) -> std::io::Result<String> {
    let wrapper = SeqIndexWrapper {
        seq_index: seq_index.clone(),
    };
    dispatch_gfa_engine(
        &wrapper,
        query_intervals,
        sequence_index,
        scoring_params,
        engine_opts,
    )
}

fn format_syng_params(params: syng::SyncmerParams) -> String {
    format!(
        "k={},s={},seed={}",
        params.k + params.w,
        params.k,
        params.seed
    )
}

fn validate_syng_param_assertion(
    actual: syng::SyncmerParams,
    expected: Option<syng::SyncmerParams>,
) -> std::io::Result<()> {
    if let Some(expected) = expected {
        if actual != expected {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!(
                    "syng parameter assertion does not match index: requested {}, index has {}",
                    format_syng_params(expected),
                    format_syng_params(actual)
                ),
            ));
        }
    }
    Ok(())
}

fn write_fasta_records(
    path: &std::path::Path,
    records: &[(String, Vec<u8>)],
) -> std::io::Result<()> {
    use std::io::Write;
    let mut out = std::io::BufWriter::new(std::fs::File::create(path)?);
    for (name, seq) in records {
        writeln!(out, ">{name}")?;
        out.write_all(seq)?;
        writeln!(out)?;
    }
    out.flush()
}

pub fn write_syng_region_gfa_from_sequences_with_params<W: std::io::Write>(
    sequences: &[(String, Vec<u8>)],
    out: &mut W,
    params: syng::SyncmerParams,
    mode: commands::syng2gfa::SyngGfaMode,
    frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask,
) -> std::io::Result<()> {
    if sequences.is_empty() {
        writeln!(out, "H\tVN:Z:1.0")?;
        return Ok(());
    }

    let total_start = std::time::Instant::now();
    let total_bp: usize = sequences.iter().map(|(_, seq)| seq.len()).sum();
    log::info!(
        "[syng local gfa] rendering {} sequence(s), {} bp, syncmer k={},s={},seed={}, mode={}",
        sequences.len(),
        total_bp,
        params.k + params.w,
        params.k,
        params.seed,
        mode.label()
    );

    let tempdir = tempfile::Builder::new()
        .prefix("impg-syng-gfa-")
        .tempdir()?;
    let region_prefix_path = tempdir.path().join("region");
    let region_prefix = region_prefix_path.to_str().ok_or_else(|| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "region prefix is not UTF-8",
        )
    })?;
    let seq_refs: Vec<(String, &[u8])> = sequences
        .iter()
        .map(|(name, seq)| (name.clone(), seq.as_slice()))
        .collect();
    let build_start = std::time::Instant::now();
    let local_builder = syng::SyngIndex::new(params);
    local_builder.build_region_gbwt(&seq_refs, region_prefix)?;
    log::info!(
        "[syng local gfa] built regional syng GBWT in {:.3}s",
        build_start.elapsed().as_secs_f64()
    );

    let fasta_path = tempdir.path().join("region.fa");
    let fasta_start = std::time::Instant::now();
    write_fasta_records(&fasta_path, sequences)?;
    log::info!(
        "[syng local gfa] wrote temporary FASTA in {:.3}s",
        fasta_start.elapsed().as_secs_f64()
    );
    let sequence_files = vec![fasta_path.to_string_lossy().to_string()];
    let seqidx_start = std::time::Instant::now();
    let sequence_index = sequence_index::UnifiedSequenceIndex::from_files(&sequence_files)?;
    log::info!(
        "[syng local gfa] built temporary sequence index in {:.3}s",
        seqidx_start.elapsed().as_secs_f64()
    );
    let load_start = std::time::Instant::now();
    let region_index = syng::SyngIndex::load(region_prefix, params)?;
    log::info!(
        "[syng local gfa] loaded regional syng index in {:.3}s",
        load_start.elapsed().as_secs_f64()
    );

    let ranges: Vec<commands::syng2gfa::SyngGfaPathRange> = sequences
        .iter()
        .map(|(name, seq)| {
            let path_idx = region_index
                .name_map
                .name_to_path
                .get(name)
                .copied()
                .ok_or_else(|| {
                    std::io::Error::new(
                        std::io::ErrorKind::NotFound,
                        format!("local syng path '{name}' was not recorded in the name map"),
                    )
                })? as usize;
            Ok(commands::syng2gfa::SyngGfaPathRange {
                path_idx,
                name: name.clone(),
                start: 0,
                end: seq.len() as u64,
                strand: '+',
            })
        })
        .collect::<std::io::Result<Vec<_>>>()?;

    let write_start = std::time::Instant::now();
    commands::syng2gfa::write_range_gfa_with_mode(
        &region_index,
        &ranges,
        out,
        commands::syng2gfa::GfaVersion::V1_0,
        Some(&sequence_index),
        mode,
        frequency_mask,
    )?;
    log::info!(
        "[syng local gfa] wrote regional GFA in {:.3}s; total {:.3}s",
        write_start.elapsed().as_secs_f64(),
        total_start.elapsed().as_secs_f64()
    );
    Ok(())
}

pub fn write_syng_region_gfa_from_sequences<W: std::io::Write>(
    source_index: &syng::SyngIndex,
    sequences: &[(String, Vec<u8>)],
    out: &mut W,
    mode: commands::syng2gfa::SyngGfaMode,
) -> std::io::Result<()> {
    write_syng_region_gfa_from_sequences_with_params(
        sequences,
        out,
        source_index.params,
        mode,
        commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
    )
}

fn build_syng_local_region_gfa_from_intervals(
    impg: &impl impg_index::ImpgIndex,
    query_intervals: &[coitrees::Interval<u32>],
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    mode: commands::syng2gfa::SyngGfaMode,
    params: syng::SyncmerParams,
    frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask,
) -> std::io::Result<String> {
    let sequences = graph::prepare_sequences(impg, query_intervals, sequence_index)?;
    if sequences.is_empty() {
        return Ok(String::from("H\tVN:Z:1.0\n"));
    }
    let seq_pairs: Vec<(String, Vec<u8>)> = sequences
        .iter()
        .map(|(seq, meta)| (meta.path_name(), seq.as_bytes().to_vec()))
        .collect();
    let mut out = Vec::new();
    write_syng_region_gfa_from_sequences_with_params(
        &seq_pairs,
        &mut out,
        params,
        mode,
        frequency_mask,
    )?;
    let gfa = String::from_utf8(out).map_err(|e| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("local syng GFA is not UTF-8: {e}"),
        )
    })?;
    // `prepare_sequences` reverse-complements `-` intervals; without this their
    // P lines spelled the reverse complement in forward order.
    graph::post_process_gfa_for_strands(gfa, &graph::sequence_metadata(&sequences))
}

fn build_syng_region_gfa_from_intervals(
    syng_idx: &syng::SyngIndex,
    impg: &impl impg_index::ImpgIndex,
    query_intervals: &[coitrees::Interval<u32>],
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    mode: commands::syng2gfa::SyngGfaMode,
    frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask,
) -> std::io::Result<String> {
    let range_start = std::time::Instant::now();
    let ranges: Vec<commands::syng2gfa::SyngGfaPathRange> = query_intervals
        .iter()
        .map(|interval| {
            let seq_name = impg
                .seq_index()
                .get_name(interval.metadata)
                .ok_or_else(|| {
                    std::io::Error::new(
                        std::io::ErrorKind::NotFound,
                        format!("Sequence name not found for ID {}", interval.metadata),
                    )
                })?;
            let path_idx = syng_idx
                .name_map
                .name_to_path
                .get(seq_name)
                .copied()
                .ok_or_else(|| {
                    std::io::Error::new(
                        std::io::ErrorKind::NotFound,
                        format!("Sequence '{seq_name}' not found in syng name map"),
                    )
                })? as usize;
            let (start, end, strand) = if interval.first <= interval.last {
                (interval.first as u64, interval.last as u64, '+')
            } else {
                (interval.last as u64, interval.first as u64, '-')
            };
            Ok(commands::syng2gfa::SyngGfaPathRange {
                path_idx,
                name: format!("{seq_name}:{start}-{end}"),
                start,
                end,
                strand,
            })
        })
        .collect::<std::io::Result<Vec<_>>>()?;
    log::info!(
        "[syng region gfa] prepared {} direct syng path range(s) in {:.3}s",
        ranges.len(),
        range_start.elapsed().as_secs_f64()
    );
    let mut out = Vec::new();
    let write_start = std::time::Instant::now();
    commands::syng2gfa::write_range_gfa_with_mode(
        syng_idx,
        &ranges,
        &mut out,
        commands::syng2gfa::GfaVersion::V1_0,
        Some(sequence_index),
        mode,
        frequency_mask,
    )?;
    log::info!(
        "[syng region gfa] wrote direct syng range GFA in {:.3}s",
        write_start.elapsed().as_secs_f64()
    );
    String::from_utf8(out).map_err(|e| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("regional syng GFA is not UTF-8: {e}"),
        )
    })
}

/// Dispatch GFA generation to the selected engine.
///
/// Shared by `query -o gfa` and `partition -o gfa` so the engine match
/// logic lives in one place.
pub fn dispatch_gfa_engine(
    impg: &impl impg_index::ImpgIndex,
    query_intervals: &[coitrees::Interval<u32>],
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
) -> std::io::Result<String> {
    // Create debug dir once — needed by both seqwish and pggb pipelines.
    if let Some(ref dir) = engine_opts.pipeline.debug_dir {
        std::fs::create_dir_all(dir).map_err(|e| {
            std::io::Error::other(format!("Failed to create debug dir '{}': {}", dir, e))
        })?;
    }
    let gfa = dispatch_gfa_engine_inner(
        impg,
        query_intervals,
        sequence_index,
        scoring_params,
        engine_opts,
    )?;
    apply_graph_transforms(gfa, engine_opts)
}

/// Run the post-engine stages of `--gfa-engine`: crush, smooth, sort.
pub fn apply_graph_transforms(mut gfa: String, engine_opts: &EngineOpts) -> std::io::Result<String> {
    if let Some(config) = &engine_opts.crush_config {
        let resolved = resolution::resolve_gfa_bubbles(&gfa, config)?;
        log::info!(
            "crush: {} resolved, {} bailed, {} candidates seen across {} rounds",
            resolved.stats.resolved,
            resolved.stats.bailed,
            resolved.stats.candidates_seen,
            resolved.stats.iterations
        );
        gfa = resolved.gfa;
    }

    if let Some(config) = &engine_opts.smooth_after_crush {
        let t0 = std::time::Instant::now();
        // Count haplotypes from path names on the post-crush graph so the
        // smoothxg block-weight scales the same way pggb does (target_poa_length
        // * n_haps). Path names come from the syng/seqwish pipeline as
        // `<sample>#<hap>#<chr>[:start-end]`; PanSnLevel::Haplotype groups by
        // sample#hap and falls back to whole name for non-PanSN input.
        let n_haps = sweepga::pansn::count_pansn_keys(
            gfa.lines().filter_map(|line| {
                let bytes = line.as_bytes();
                if bytes.is_empty() || bytes[0] != b'P' {
                    return None;
                }
                let mut iter = line.split('\t');
                iter.next()?;
                iter.next()
            }),
            sweepga::pansn::PanSnLevel::Haplotype,
        );
        let smooth_config = smooth::SmoothConfig {
            num_threads: engine_opts.pipeline.aln.num_threads,
            target_poa_lengths: config.target_poa_lengths.clone(),
            max_node_length: config.max_node_length,
            poa_padding_fraction: config.poa_padding_fraction,
            temp_dir: engine_opts.pipeline.aln.temp_dir.clone(),
            pre_sorted: false,
            block_source: config.block_source,
            flubble_reference_names: config.flubble_reference_names.clone(),
            ..smooth::SmoothConfig::new(n_haps)
        };
        let smoothed = smooth::smooth_gfa(&gfa, &smooth_config)?;
        log::info!(
            "smooth: {:.3}s (n_haps={}, target_poa_lengths={:?})",
            t0.elapsed().as_secs_f64(),
            n_haps,
            config.target_poa_lengths
        );
        // gfaffix normalize after smoothing (matches pggb's post-smooth step;
        // sort is left for the optional graph_sort_pipeline below).
        gfa = graph::run_gfaffix(&smoothed, engine_opts.pipeline.aln.num_threads)?;
    }

    if let Some(pipeline) = &engine_opts.graph_sort_pipeline {
        let t0 = std::time::Instant::now();
        let gfa = graph::normalize_self_loop_runs(gfa)?;
        let sorted =
            graph::sort_gfa_pipeline(&gfa, pipeline, engine_opts.pipeline.aln.num_threads)?;
        log::info!(
            "gfasort: pipeline '{}' sorted graph in {:.3}s",
            pipeline,
            t0.elapsed().as_secs_f64()
        );
        Ok(sorted)
    } else {
        Ok(gfa)
    }
}

/// Convert an in-memory GFA string to VCF using the native Rust POVU path.
///
/// `reference_names` are matched against full path names, sample names, or path
/// prefixes by POVU; callers should pass the queried range name and the bare
/// target sequence name when both are known. With `n_gaps_as_missing`, all-N
/// path stretches give missing genotypes instead of sites. A site with an allele
/// longer than `max_allele_length` bp (0: no limit) is replaced by its nested sites.
pub fn gfa_to_vcf_string(
    gfa: &str,
    reference_names: &[String],
    n_gaps_as_missing: bool,
    max_allele_length: usize,
) -> std::io::Result<String> {
    if !gfa
        .lines()
        .any(|line| line.starts_with("P\t") || line.starts_with("W\t"))
    {
        return povu::VcfDocument::new(Vec::<String>::new(), Vec::new())
            .with_source("povu-rs-native")
            .to_vcf_string()
            .map_err(povu_to_io_error);
    }

    let graph = povu::NativeGfa::parse(gfa)
        .map_err(povu_to_io_error)?
        .with_n_gaps_as_missing(n_gaps_as_missing);
    let mut document = graph
        .to_vcf_document(reference_names)
        .map_err(povu_to_io_error)?;
    if max_allele_length > 0 {
        let popped = pop_long_sites(&mut document.calls, max_allele_length);
        log::info!(
            "gfa2vcf: replaced {} site(s) with an allele > {} bp by their nested sites, {} record(s) left",
            popped,
            max_allele_length,
            document.calls.len()
        );
    }
    document.to_vcf_string().map_err(povu_to_io_error)
}

/// Default of `gfa2vcf --max-allele-length`.
pub const DEFAULT_MAX_ALLELE_LENGTH: usize = 10_000;

/// Removes sites that have nested sites and an allele > `max_len` bp (as vcfbub -a);
/// each nested site moves up one level per removed ancestor. Returns the removed count.
fn pop_long_sites(calls: &mut Vec<povu::VariantCall>, max_len: usize) -> usize {
    use povu::VariantSource::Flubble;
    let parents: std::collections::HashSet<String> = calls
        .iter()
        .filter_map(|c| match &c.source {
            Flubble { parent_id, .. } => parent_id.clone(),
            _ => None,
        })
        .collect();
    let popped: std::collections::HashMap<String, Option<String>> = calls
        .iter()
        .filter_map(|c| match &c.source {
            Flubble {
                site_id, parent_id, ..
            } if parents.contains(site_id)
                && (c.ref_allele.len() > max_len
                    || c.alternates
                        .iter()
                        .any(|a| a.construction.alternate_allele().len() > max_len)) =>
            {
                Some((site_id.clone(), parent_id.clone()))
            }
            _ => None,
        })
        .collect();
    calls.retain(|c| !matches!(&c.source, Flubble { site_id, .. } if popped.contains_key(site_id)));
    for c in calls.iter_mut() {
        if let Flubble {
            parent_id, level, ..
        } = &mut c.source
        {
            while let Some(grandparent) = parent_id.as_ref().and_then(|p| popped.get(p)) {
                *parent_id = grandparent.clone();
                *level -= 1;
            }
        }
    }
    popped.len()
}

fn povu_to_io_error(err: povu::Error) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, err.to_string())
}

/// Dispatch that assumes `debug_dir` (if any) has already been created.
fn dispatch_gfa_engine_inner(
    impg: &impl impg_index::ImpgIndex,
    query_intervals: &[coitrees::Interval<u32>],
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
) -> std::io::Result<String> {
    let skip_normalize = engine_opts.partition_size.is_some();
    let num_threads = engine_opts.pipeline.aln.num_threads;
    let clipped_query_intervals;
    let query_intervals = if let Some(clip) = engine_opts.pipeline.terminal_n_clip {
        let before_bp = interval_bp(query_intervals);
        clipped_query_intervals =
            graph::clip_intervals_terminal_n_runs(impg, query_intervals, sequence_index, clip)?;
        let after_bp = interval_bp(&clipped_query_intervals);
        log::info!(
            "terminal N clipping: min-run={} kept {} / {} interval(s), {} -> {} bp",
            clip.min_run,
            clipped_query_intervals.len(),
            query_intervals.len(),
            before_bp,
            after_bp
        );
        clipped_query_intervals.as_slice()
    } else {
        query_intervals
    };
    if query_intervals.is_empty() {
        return Ok(String::from("H\tVN:Z:1.0\n"));
    }

    match engine_opts.engine {
        GfaEngine::Poa => {
            let params = scoring_params.ok_or_else(|| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "POA scoring parameters required for poa engine",
                )
            })?;
            let gfa =
                graph::generate_gfa_from_intervals(impg, query_intervals, sequence_index, params)?;
            if skip_normalize {
                Ok(gfa)
            } else {
                graph::normalize_and_sort(gfa, num_threads)
            }
        }
        GfaEngine::Seqwish => {
            let gfa = graph::generate_gfa_seqwish_from_intervals(
                impg,
                query_intervals,
                sequence_index,
                &engine_opts.pipeline,
            )?;
            if skip_normalize {
                Ok(gfa)
            } else {
                graph::normalize_and_sort(gfa, num_threads)
            }
        }
        GfaEngine::Pggb => {
            let sequences = graph::prepare_sequences(impg, query_intervals, sequence_index)?;
            let Some(fasta) = graph::sequences_to_temp_fasta(&sequences)? else {
                return Ok(String::from("H\tVN:Z:1.0\n"));
            };
            // n_haps counts distinct SAMPLE#HAPLOTYPE prefixes, not intervals
            let n_haps = sweepga::pansn::count_pansn_keys(
                query_intervals
                    .iter()
                    .filter_map(|iv| impg.seq_index().get_name(iv.metadata)),
                sweepga::pansn::PanSnLevel::Haplotype,
            );
            let gfa = commands::graph::pggb_from_fasta(
                &[graph::temp_path_string(&fasta)?],
                n_haps,
                &engine_opts.pipeline,
                &engine_opts.target_poa_lengths,
                engine_opts.max_node_length,
                engine_opts.poa_padding_fraction,
                scoring_params.unwrap_or(graph::POA_SCORING_DEFAULT),
                !skip_normalize,
            )?;
            // `prepare_sequences` reverse-complements `-` intervals; without this
            // their P lines spelled the reverse complement in forward order.
            graph::post_process_gfa_for_strands(gfa, &graph::sequence_metadata(&sequences))
        }
        GfaEngine::SyngNative => {
            // The CLI always sets a mode; library callers get its default
            let mode = engine_opts
                .syng_gfa_mode
                .unwrap_or(commands::syng2gfa::SyngGfaMode::Blunt);
            let syng_idx = impg.syng_index_ref().ok_or_else(|| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "--gfa-engine syng[:raw|:blunt] requires syng-index input; use `impg query -a <prefix>.syng -o gfa --gfa-engine syng` or `impg render --engine syng`",
                )
            })?;
            validate_syng_param_assertion(syng_idx.params, engine_opts.syng_params)?;
            build_syng_region_gfa_from_intervals(
                syng_idx,
                impg,
                query_intervals,
                sequence_index,
                mode,
                engine_opts.syng_gfa_frequency_mask,
            )
        }
        GfaEngine::SyngLocal => {
            let mode = engine_opts
                .syng_gfa_mode
                .unwrap_or(commands::syng2gfa::SyngGfaMode::Blunt);
            let params = engine_opts
                .syng_params
                .or_else(|| impg.syng_index_ref().map(|idx| idx.params))
                .unwrap_or_default();
            log::info!(
                "[syng local gfa] rebuilding query-selected sequences with syncmer k={},s={},seed={}",
                params.k + params.w,
                params.k,
                params.seed
            );
            build_syng_local_region_gfa_from_intervals(
                impg,
                query_intervals,
                sequence_index,
                mode,
                params,
                engine_opts.syng_gfa_frequency_mask,
            )
        }
    }
}

fn interval_bp(intervals: &[coitrees::Interval<u32>]) -> u64 {
    intervals
        .iter()
        .map(|iv| (iv.last - iv.first).unsigned_abs() as u64)
        .sum()
}

/// Run the partitioned GFA pipeline: build per-partition GFAs (one per
/// thread, `num_threads` at a time), lace them together, then run a single
/// final gfaffix normalization + sort.
pub fn partitioned_gfa_pipeline(
    partitions: &[Vec<coitrees::Interval<u32>>],
    impg: &impl impg_index::ImpgIndex,
    sequence_index: &sequence_index::UnifiedSequenceIndex,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
) -> std::io::Result<String> {
    use log::info;
    use std::time::Instant;

    if partitions.is_empty() {
        return Ok(String::from("H\tVN:Z:1.0\n"));
    }

    // Create debug dir once here (not inside each dispatch_gfa_engine call).
    if let Some(ref dir) = engine_opts.pipeline.debug_dir {
        std::fs::create_dir_all(dir).map_err(|e| {
            std::io::Error::other(format!("Failed to create debug dir '{}': {}", dir, e))
        })?;
    }

    // Compute per-partition bp once for deterministic output ordering below.
    let per_partition_bp: Vec<u64> = partitions
        .iter()
        .map(|ivs| {
            ivs.iter()
                .map(|iv| (iv.last - iv.first).unsigned_abs() as u64)
                .sum()
        })
        .collect();

    // 1. Generate per-partition GFAs on the global rayon pool (`-t` threads).
    //
    // Each pool thread runs one driver loop that takes the next partition, so
    // no whole partition waits in a rayon queue: a thread that waits inside
    // a parallel step takes up only tasks of parallel steps, never a whole
    // partition (that deadlocked on the seqwish induction lock and nested
    // partitions on the stack without bound). The parallel steps (seqwish
    // loops, smoothing blocks, deterministic path SGD) run on the same pool,
    // so a large partition gets the threads of the drivers that have no
    // partition left. Steps with their own threads (alignment, seqwish
    // workers, Hogwild SGD) get one: the driver's.
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    let total_partitions = partitions.len();
    let pool_threads = rayon::current_num_threads();
    info!(
        "[partitioned] Building {} partition graphs on {} pool threads, steps with their own threads on 1",
        total_partitions, pool_threads
    );
    let mut part_opts = engine_opts.clone();
    part_opts.pipeline.aln.num_threads = 1;
    let next = AtomicUsize::new(0);
    let completed = AtomicUsize::new(0);
    let pipeline_start = Instant::now();

    let build = |idx: usize, intervals: &[coitrees::Interval<u32>]| -> std::io::Result<String> {
        let part_start = Instant::now();
        let gfa = dispatch_gfa_engine_inner(
            impg,
            intervals,
            sequence_index,
            scoring_params,
            &part_opts,
        )?;
        let done = completed.fetch_add(1, Relaxed) + 1;
        info!(
            "[partitioned] Completed partition {}/{} ({} intervals, {} bp) in {:.1}s (pipeline elapsed: {:.1}s)",
            done, total_partitions, intervals.len(), per_partition_bp[idx],
            part_start.elapsed().as_secs_f64(),
            pipeline_start.elapsed().as_secs_f64(),
        );
        Ok(gfa)
    };
    let per_driver = rayon::broadcast(|ctx| -> std::io::Result<Vec<(usize, String)>> {
        let mut gfas = Vec::new();
        loop {
            let idx = next.fetch_add(1, Relaxed);
            let Some(intervals) = partitions.get(idx) else {
                info!(
                    "[partitioned] Pool thread {} has no partition left after {} (pipeline elapsed: {:.1}s)",
                    ctx.index(),
                    gfas.len(),
                    pipeline_start.elapsed().as_secs_f64()
                );
                return Ok(gfas);
            };
            // On an error the other drivers take no new partition
            let gfa = build(idx, intervals).inspect_err(|_| next.store(total_partitions, Relaxed))?;
            gfas.push((idx, gfa));
        }
    });
    let mut indexed_gfas: Vec<(usize, String)> = Vec::with_capacity(total_partitions);
    for gfas in per_driver {
        indexed_gfas.extend(gfas?);
    }
    indexed_gfas.sort_unstable_by_key(|(idx, _)| *idx);
    let sub_gfas: Vec<String> = indexed_gfas.into_iter().map(|(_, gfa)| gfa).collect();
    let total_partitioned_bp: u64 = per_partition_bp.iter().sum();
    let _ = total_partitioned_bp;

    // 2. Lace all partition GFAs together
    info!("[partitioned] Lacing {} partition GFAs", sub_gfas.len());
    let laced = commands::lace::lace_subgraphs(&sub_gfas, None)?;
    // Free all sub-partition GFAs before gfaffix/sort
    drop(sub_gfas);

    // 3. Single final gfaffix normalization + sort
    info!("[partitioned] Running final gfaffix normalization");
    let final_gfa = graph::normalize_and_sort(laced, engine_opts.pipeline.aln.num_threads)?;
    apply_graph_transforms(final_gfa, engine_opts)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::impg_index::ImpgIndex;

    // Syng C library has non-thread-safe global state; serialize all FFI tests.
    static SYNG_LOCK: std::sync::LazyLock<std::sync::Mutex<()>> =
        std::sync::LazyLock::new(|| std::sync::Mutex::new(()));
    fn lock_syng() -> std::sync::MutexGuard<'static, ()> {
        SYNG_LOCK.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// The default alignment settings, one thread.
    fn test_aln_config() -> sweepga::library_api::SweepgaAlignConfig {
        commands::align::AlnOpts::default()
            .sweepga_config(1, None)
            .unwrap()
    }

    fn make_test_sequence(len: usize, seed: u8) -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut seq = Vec::with_capacity(len);
        let mut state: u64 = seed as u64;
        for _ in 0..len {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(bases[(state >> 62) as usize]);
        }
        seq
    }

    fn graph_output_crush_opts(graph_sort_pipeline: Option<&str>) -> EngineOpts {
        EngineOpts {
            engine: GfaEngine::Pggb,
            syng_gfa_mode: None,
            syng_params: None,
            syng_gfa_frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
            pipeline: commands::graph::GraphBuildConfig {
                aln: test_aln_config(),
                show_progress: false,
                ..commands::graph::GraphBuildConfig::default()
            },
            target_poa_lengths: vec![700, 1100],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            partition_size: None,
            crush_config: Some(resolution::ResolutionConfig::default()),
            smooth_after_crush: None,
            graph_sort_pipeline: graph_sort_pipeline.map(str::to_string),
        }
    }

    fn graph_output_path_map(gfa: &str) -> std::collections::BTreeMap<String, String> {
        resolution::path_sequences(gfa)
            .unwrap()
            .into_iter()
            .collect()
    }

    fn has_multiple_syncmers_and_non_syncmer_span(
        index: &syng::SyngIndex,
        name: &str,
        len: usize,
    ) -> bool {
        let path_idx = index.name_map.name_to_path[name] as usize;
        let walk = index
            .walk_path_range(path_idx, 0, len as u64)
            .expect("walk_path_range failed");
        let syncmer_len = index.syncmer_length_bp() as u64;
        let has_internal_gap = walk
            .windows(2)
            .any(|pair| pair[1].1.saturating_sub(pair[0].1) > syncmer_len);
        let has_prefix = walk.first().is_some_and(|(_, pos)| *pos > 0);
        let has_suffix = walk
            .last()
            .is_some_and(|(_, pos)| pos.saturating_add(syncmer_len) < len as u64);
        walk.len() >= 3 && (has_internal_gap || has_prefix || has_suffix)
    }

    fn find_syng_local_roundtrip_sequence(params: syng::SyncmerParams, len: usize) -> Vec<u8> {
        for seed in 1..=64 {
            let seq = make_test_sequence(len, seed);
            let index = syng::SyngIndex::build(
                params,
                vec![("probe".to_string(), seq.clone())].into_iter(),
            );
            if has_multiple_syncmers_and_non_syncmer_span(&index, "probe", seq.len()) {
                return seq;
            }
        }
        panic!(
            "could not find a deterministic {len} bp fixture with multiple syncmers and a non-syncmer span"
        );
    }

    /// Build a SyngIndex with shared-backbone sequences for testing.
    fn build_test_syng() -> (syng::SyngIndex, seqidx::SequenceIndex) {
        let params = syng::SyncmerParams {
            k: 8,
            w: 55,
            seed: 7,
        };
        let shared_len = 500;
        let total_len = 1000;
        let backbone = make_test_sequence(shared_len, 42);

        let mut seq_a = backbone.clone();
        seq_a.extend_from_slice(&make_test_sequence(total_len - shared_len, 1));

        let mut seq_b = backbone.clone();
        seq_b.extend_from_slice(&make_test_sequence(total_len - shared_len, 2));

        let seq_c = make_test_sequence(total_len, 99);

        let sequences = vec![
            ("genome_a".to_string(), seq_a),
            ("genome_b".to_string(), seq_b),
            ("genome_c".to_string(), seq_c),
        ];

        let index = syng::SyngIndex::build(params, sequences.into_iter());
        let seq_index = index.build_seq_index();
        (index, seq_index)
    }

    fn build_test_syng_without_sampled_steps() -> (syng::SyngIndex, seqidx::SequenceIndex) {
        let params = syng::SyncmerParams {
            k: 8,
            w: 55,
            seed: 7,
        };
        let shared_len = 500;
        let total_len = 1000;
        let backbone = make_test_sequence(shared_len, 42);

        let mut seq_a = backbone.clone();
        seq_a.extend_from_slice(&make_test_sequence(total_len - shared_len, 1));

        let mut seq_b = backbone;
        seq_b.extend_from_slice(&make_test_sequence(total_len - shared_len, 2));

        let mut index = syng::SyngIndex::new(params);
        index.add_sequence("genome_a".to_string(), seq_a);
        index.add_sequence("genome_b".to_string(), seq_b);
        let seq_index = index.build_seq_index();
        (index, seq_index)
    }

    #[test]
    fn test_syng_impg_wrapper_seq_index() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);

        // All three genomes should be in the seq_index
        assert_eq!(wrapper.seq_index().len(), 3);
        assert!(wrapper.seq_index().get_id("genome_a").is_some());
        assert!(wrapper.seq_index().get_id("genome_b").is_some());
        assert!(wrapper.seq_index().get_id("genome_c").is_some());
    }

    #[test]
    fn test_syng_impg_wrapper_query_transitive_dfs() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);

        let target_id = wrapper.seq_index().get_id("genome_a").unwrap();

        // Query the shared backbone region via the ImpgIndex trait
        let results = wrapper
            .query_transitive_dfs(
                target_id, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();

        // Should find at least genome_a (self) and genome_b (shared backbone)
        let genomes_found: Vec<&str> = results
            .iter()
            .filter_map(|(iv, _, _)| wrapper.seq_index().get_name(iv.metadata))
            .collect();
        assert!(
            genomes_found.contains(&"genome_a"),
            "should find self-hit; found: {:?}",
            genomes_found
        );
        assert!(
            genomes_found.contains(&"genome_b"),
            "should find genome_b (shared backbone); found: {:?}",
            genomes_found
        );

        // All intervals should have valid coordinates
        for (iv, cigar, target_iv) in &results {
            assert!(iv.last > iv.first, "interval end > start");
            assert!(cigar.is_empty(), "syng path produces no CIGAR ops");
            assert_eq!(
                iv.first, target_iv.first,
                "query and target intervals should match"
            );
            assert_eq!(iv.last, target_iv.last);
            assert_eq!(iv.metadata, target_iv.metadata);
        }
    }

    #[test]
    fn test_syng_impg_wrapper_keeps_the_reverse_strand() {
        // D is the reverse complement of A: its homologs must come back with
        // first > last, the target slot forward over the same span
        let _guard = lock_syng();
        let a = make_test_sequence(20_000, 42);
        let d = graph::reverse_complement(&a);
        for min_chain_anchors in [None, Some(1)] {
            let index = syng::SyngIndex::build(
                syng::SyncmerParams::default(),
                vec![("A".to_string(), a.clone()), ("D".to_string(), d.clone())].into_iter(),
            );
            let seq_index = index.build_seq_index();
            let mut wrapper = SyngImpgWrapper::new(index, seq_index, 0);
            wrapper.min_chain_anchors = min_chain_anchors;
            let a_id = wrapper.seq_index().get_id("A").unwrap();
            let d_id = wrapper.seq_index().get_id("D").unwrap();
            let results = wrapper
                .query_transitive_dfs(a_id, 1_000, 19_000, None, 1, 0, 0, None, false, None, None, false, None, false)
                .unwrap();
            let d_hits: Vec<_> = results.iter().filter(|(iv, _, _)| iv.metadata == d_id).collect();
            assert!(!d_hits.is_empty(), "{min_chain_anchors:?}: no hit on D");
            for (iv, _, target) in d_hits {
                assert!(iv.first > iv.last, "{min_chain_anchors:?}: D hit {iv:?} is not reverse");
                assert_eq!((target.first, target.last), (iv.last, iv.first), "{min_chain_anchors:?}");
            }
        }
    }

    #[test]
    fn test_syng_impg_wrapper_query_bfs_same_as_dfs() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);

        let target_id = wrapper.seq_index().get_id("genome_a").unwrap();

        let dfs = wrapper
            .query_transitive_dfs(
                target_id, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();
        let bfs = wrapper
            .query_transitive_bfs(
                target_id, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();

        // Both should return the same results since they both call query_region
        assert_eq!(dfs.len(), bfs.len());
        for (d, b) in dfs.iter().zip(bfs.iter()) {
            assert_eq!(d.0.first, b.0.first);
            assert_eq!(d.0.last, b.0.last);
            assert_eq!(d.0.metadata, b.0.metadata);
        }
    }

    #[test]
    fn test_syng_impg_wrapper_unknown_target() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);

        // Query with an invalid target_id should return empty (not panic)
        let results = wrapper
            .query_transitive_dfs(
                999, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();
        assert!(results.is_empty());
    }

    #[test]
    fn test_syng_impg_wrapper_query_failure_returns_error() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng_without_sampled_steps();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);
        let target_id = wrapper.seq_index().get_id("genome_a").unwrap();

        let err = wrapper
            .query_transitive_dfs(
                target_id, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap_err();

        assert!(
            err.to_string()
                .contains("sampled path-step sidecar is missing"),
            "unexpected syng query error: {err}"
        );
    }

    #[test]
    fn test_syng_impg_wrapper_no_hit_query_returns_empty_ok() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let wrapper = SyngImpgWrapper::new(syng_index, seq_index, 0);
        let target_id = wrapper.seq_index().get_id("genome_a").unwrap();

        let results = wrapper
            .query_transitive_dfs(
                target_id, 0, 1, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();

        assert!(results.is_empty());
    }

    #[test]
    fn test_syng_impg_wrapper_with_padding() {
        let _guard = lock_syng();
        let (syng_index, seq_index) = build_test_syng();
        let no_pad = SyngImpgWrapper::new(syng_index, seq_index, 0);

        // Re-build for the padded wrapper (SyngIndex is consumed by first wrapper)
        let (syng_index2, seq_index2) = build_test_syng();
        let with_pad = SyngImpgWrapper::new(syng_index2, seq_index2, 120);

        let target_a = no_pad.seq_index().get_id("genome_a").unwrap();

        let results_no_pad = no_pad
            .query_transitive_dfs(
                target_a, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();
        let results_with_pad = with_pad
            .query_transitive_dfs(
                target_a, 0, 500, None, 1, 0, 0, None, false, None, None, false, None, false,
            )
            .unwrap();

        // The loop below needs paired results
        assert!(
            !results_no_pad.is_empty() && !results_with_pad.is_empty(),
            "both queries must return intervals: {} unpadded, {} padded",
            results_no_pad.len(),
            results_with_pad.len()
        );
        assert_eq!(
            results_no_pad.len(),
            results_with_pad.len(),
            "padding must not change the number of intervals"
        );

        // With padding, intervals should be at least as wide
        for (no_p, with_p) in results_no_pad.iter().zip(results_with_pad.iter()) {
            if no_p.0.metadata == with_p.0.metadata {
                assert!(
                    (with_p.0.last - with_p.0.first) >= (no_p.0.last - no_p.0.first),
                    "padded intervals should be >= unpadded"
                );
            }
        }
    }

    #[test]
    fn test_crush_transform_is_applied_path_preserving() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\tAAA
S\t2\tC
S\t3\tG
S\t4\tTTT
L\t1\t+\t2\t+\t0M
L\t2\t+\t4\t+\t0M
L\t1\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
P\tref\t1+,2+,4+\t*
P\talt\t1+,3+,4+\t*
";
        let before = resolution::path_sequences(gfa).unwrap();
        let opts = EngineOpts {
            engine: GfaEngine::Poa,
            syng_gfa_mode: None,
            syng_params: None,
            syng_gfa_frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
            pipeline: commands::graph::GraphBuildConfig::default(),
            target_poa_lengths: vec![700, 1100],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            partition_size: None,
            crush_config: Some(resolution::ResolutionConfig::default()),
            smooth_after_crush: None,
            graph_sort_pipeline: None,
        };
        let out = super::apply_graph_transforms(gfa.to_string(), &opts).unwrap();
        let after = resolution::path_sequences(&out).unwrap();
        assert_eq!(before, after);
        assert_ne!(gfa, out);
    }

    #[test]
    fn graph_output_crush_preserves_path_names_and_spellings_through_finalization() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\tAAA
S\t2\tC
S\t3\tG
S\t4\tTTT
L\t1\t+\t2\t+\t0M
L\t2\t+\t4\t+\t0M
L\t1\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
P\tHG001#1#chr6:10-17(+)\t1+,2+,4+\t*
P\tHG002#2#chr6:11-18(-)\t1+,3+,4+\t*
";
        let before = graph_output_path_map(gfa);
        let opts = graph_output_crush_opts(Some(DEFAULT_SYNG_GFA_SORT_PIPELINE));
        let out = super::apply_graph_transforms(gfa.to_string(), &opts).unwrap();
        let after = graph_output_path_map(&out);

        assert_eq!(before, after);
        assert_eq!(after["HG001#1#chr6:10-17(+)"], "AAACTTT");
        assert_eq!(after["HG002#2#chr6:11-18(-)"], "AAAGTTT");
        assert!(
            out.lines()
                .any(|line| line.starts_with("P\tHG001#1#chr6:10-17(+)\t")),
            "graph-output crush should not synthesize replacement path names:\n{out}"
        );
    }

    #[test]
    fn graph_output_crush_finalization_normalizes_self_loop_runs() {
        let gfa = "\
H\tVN:Z:1.0
S\tstart\tGG
S\ta\tA
S\tend\tTT
L\tstart\t+\ta\t+\t0M
L\ta\t+\ta\t+\t0M
L\ta\t+\tend\t+\t0M
P\tHG001#1#chr6:20-27(+)\tstart+,a+,a+,a+,end+\t*
P\tHG002#1#chr6:20-25(+)\tstart+,a+,end+\t*
";
        let before = graph_output_path_map(gfa);
        let before_loops = gfa_self_loops::diagnose_gfa(gfa).unwrap();
        assert_eq!(before_loops.direct_self_loop_edges, 1);
        assert_eq!(before_loops.adjacent_same_step_path_steps, 2);

        let opts = graph_output_crush_opts(Some(DEFAULT_SYNG_GFA_SORT_PIPELINE));
        let out = super::apply_graph_transforms(gfa.to_string(), &opts).unwrap();
        let after = graph_output_path_map(&out);
        let after_loops = gfa_self_loops::diagnose_gfa(&out).unwrap();

        assert_eq!(before, after);
        assert_eq!(after["HG001#1#chr6:20-27(+)"], "GGAAATT");
        assert_eq!(after_loops.direct_self_loop_edges, 0);
        assert_eq!(after_loops.adjacent_same_step_path_steps, 0);
        assert!(
            out.contains("a_selfloop_run3") || !out.contains("\nL\ta\t+\ta\t+\t0M\n"),
            "self-loop normalization should run before final graph output is emitted:\n{out}"
        );
    }

    fn terminal_n_query_fixture() -> std::io::Result<(
        tempfile::TempDir,
        SeqIndexWrapper,
        sequence_index::UnifiedSequenceIndex,
        Vec<coitrees::Interval<u32>>,
    )> {
        let tempdir = tempfile::tempdir()?;
        let fasta_path = tempdir.path().join("terminal_n.fa");
        std::fs::write(
            &fasta_path,
            b">seq1\nNNNNNACGTNNNNN\n>seq2\nNNNNNACGANNNNN\n",
        )?;
        let fasta_files = vec![fasta_path.to_string_lossy().to_string()];
        let sequence_index = sequence_index::UnifiedSequenceIndex::from_files(&fasta_files)?;

        let mut seq_index = seqidx::SequenceIndex::new();
        let seq1 = seq_index.get_or_insert_id("seq1", Some(14));
        let seq2 = seq_index.get_or_insert_id("seq2", Some(14));
        let intervals = vec![
            coitrees::Interval::new(0, 14, seq1),
            coitrees::Interval::new(0, 14, seq2),
        ];

        Ok((
            tempdir,
            SeqIndexWrapper { seq_index },
            sequence_index,
            intervals,
        ))
    }

    fn poa_test_engine_opts(terminal_n_clip: Option<graph::TerminalNRunClip>) -> EngineOpts {
        EngineOpts {
            engine: GfaEngine::Poa,
            syng_gfa_mode: None,
            syng_params: None,
            syng_gfa_frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
            pipeline: commands::graph::GraphBuildConfig {
                aln: test_aln_config(),
                show_progress: false,
                terminal_n_clip,
                ..commands::graph::GraphBuildConfig::default()
            },
            target_poa_lengths: vec![700, 1100],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            partition_size: Some(1),
            crush_config: None,
            smooth_after_crush: None,
            graph_sort_pipeline: None,
        }
    }

    #[test]
    fn query_gfa_keeps_terminal_ns_by_default() {
        let (_tempdir, impg, sequence_index, intervals) = terminal_n_query_fixture().unwrap();
        let opts = poa_test_engine_opts(None);
        let gfa = dispatch_gfa_engine(
            &impg,
            &intervals,
            &sequence_index,
            Some((1, 4, 6, 2, 26, 1)),
            &opts,
        )
        .unwrap();

        let paths = resolution::path_sequences(&gfa).unwrap();
        assert!(paths
            .iter()
            .any(|(name, seq)| { name == "seq1:0-14" && seq == "NNNNNACGTNNNNN" }));
        assert!(paths
            .iter()
            .any(|(name, seq)| { name == "seq2:0-14" && seq == "NNNNNACGANNNNN" }));
    }

    #[test]
    fn query_gfa_cut_n_removes_terminal_n_tips_before_graph_build() {
        let (_tempdir, impg, sequence_index, intervals) = terminal_n_query_fixture().unwrap();
        let opts = poa_test_engine_opts(Some(graph::TerminalNRunClip { min_run: 5 }));
        let gfa = dispatch_gfa_engine(
            &impg,
            &intervals,
            &sequence_index,
            Some((1, 4, 6, 2, 26, 1)),
            &opts,
        )
        .unwrap();

        assert!(
            !gfa.lines().any(|line| {
                line.starts_with("S\t")
                    && line
                        .split('\t')
                        .nth(2)
                        .is_some_and(|seq| seq.contains("NNNNN"))
            }),
            "terminal N-run reached graph segments:\n{gfa}"
        );
        let paths = resolution::path_sequences(&gfa).unwrap();
        assert!(paths
            .iter()
            .any(|(name, seq)| name == "seq1:5-9" && seq == "ACGT"));
        assert!(paths
            .iter()
            .any(|(name, seq)| name == "seq2:5-9" && seq == "ACGA"));
    }

    #[test]
    fn syng_local_rebuild_uses_requested_syncmer_length() {
        let tempdir = tempfile::tempdir().unwrap();
        let seq: String = (0..127)
            .map(|i| match (i * 5 + 3) % 4 {
                0 => 'A',
                1 => 'C',
                2 => 'G',
                _ => 'T',
            })
            .collect();
        let fasta_path = tempdir.path().join("local.fa");
        std::fs::write(&fasta_path, format!(">sample#0#chr1\n{seq}\n")).unwrap();
        let fasta_files = vec![fasta_path.to_string_lossy().to_string()];
        let sequence_index =
            sequence_index::UnifiedSequenceIndex::from_files(&fasta_files).unwrap();

        let mut seq_index = seqidx::SequenceIndex::new();
        let seq_id = seq_index.get_or_insert_id("sample#0#chr1", Some(seq.len()));
        let intervals = vec![coitrees::Interval::new(0, seq.len() as i32, seq_id)];

        let opts = EngineOpts {
            engine: GfaEngine::SyngLocal,
            syng_gfa_mode: Some(commands::syng2gfa::SyngGfaMode::Raw),
            syng_params: Some(syng::SyncmerParams {
                k: 16,
                w: 111,
                seed: 7,
            }),
            syng_gfa_frequency_mask: commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
            pipeline: commands::graph::GraphBuildConfig {
                aln: test_aln_config(),
                show_progress: false,
                ..commands::graph::GraphBuildConfig::default()
            },
            target_poa_lengths: vec![700, 1100],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            partition_size: None,
            crush_config: None,
            smooth_after_crush: None,
            graph_sort_pipeline: None,
        };
        let impg = SeqIndexWrapper { seq_index };
        let gfa = dispatch_gfa_engine(&impg, &intervals, &sequence_index, None, &opts).unwrap();

        let segment_lengths: Vec<usize> = gfa
            .lines()
            .filter_map(|line| {
                let mut fields = line.split('\t');
                (fields.next()? == "S").then(|| fields.nth(1).unwrap_or("").len())
            })
            .collect();
        assert_eq!(
            segment_lengths,
            vec![127],
            "syng-local should emit a 127 bp syncmer segment when k=127,s=16 is requested:\n{gfa}"
        );
        assert!(gfa.contains("P\tsample#0#chr1:0-127\t"));
    }

    #[test]
    fn syng_local_blunt_crush_round_trips_source_sequence() {
        let _guard = lock_syng();
        let params = syng::SyncmerParams {
            k: 8,
            w: 55,
            seed: 7,
        };
        let seq_a = find_syng_local_roundtrip_sequence(params, 4096);
        let mut seq_b = seq_a.clone();
        for pos in [257usize, 811, 1597, 2609, 3613] {
            seq_b[pos] = match seq_b[pos] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }

        let sequences = vec![
            ("sampleA#0#chr1:100-4196".to_string(), seq_a),
            ("sampleB#0#chr1:100-4196".to_string(), seq_b),
        ];
        let probe_index = syng::SyngIndex::build(params, sequences.clone().into_iter());
        for (name, seq) in &sequences {
            assert!(
                has_multiple_syncmers_and_non_syncmer_span(&probe_index, name, seq.len()),
                "{name} fixture must contain multiple syncmers and at least one non-syncmer span"
            );
        }

        let mut gfa_bytes = Vec::new();
        write_syng_region_gfa_from_sequences_with_params(
            &sequences,
            &mut gfa_bytes,
            params,
            commands::syng2gfa::SyngGfaMode::Blunt,
            commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
        )
        .expect("syng-local blunt GFA build failed");
        let gfa = String::from_utf8(gfa_bytes).expect("GFA was not UTF-8");
        assert!(
            gfa.lines()
                .filter(|line| line.starts_with("L\t"))
                .all(|line| line.ends_with("\t0M")),
            "blunt syng-local GFA should contain only 0M links:\n{gfa}"
        );

        let before_paths: std::collections::HashMap<_, _> = resolution::path_sequences(&gfa)
            .unwrap()
            .into_iter()
            .collect();
        for (name, seq) in &sequences {
            let observed = before_paths
                .get(name)
                .unwrap_or_else(|| panic!("missing syng-local path {name} before crush"));
            assert_eq!(
                observed.as_bytes(),
                seq.as_slice(),
                "{name} did not spell the source sequence before crush"
            );
        }

        let resolved =
            resolution::resolve_gfa_bubbles(&gfa, &resolution::ResolutionConfig::default())
                .expect("crush failed on syng-local blunt GFA");
        let after_paths: std::collections::HashMap<_, _> =
            resolution::path_sequences(&resolved.gfa)
                .unwrap()
                .into_iter()
                .collect();
        for (name, seq) in &sequences {
            let observed = after_paths
                .get(name)
                .unwrap_or_else(|| panic!("missing syng-local path {name} after crush"));
            assert_eq!(
                observed.as_bytes(),
                seq.as_slice(),
                "{name} did not spell the source sequence after crush"
            );
        }
    }
}
