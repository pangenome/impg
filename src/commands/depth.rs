//! `impg depth`: how many samples have a homolog at each position of the pangenome.
//!
//! The whole-pangenome mode walks the sequences in a fixed order. Each region
//! that no earlier anchor region reported becomes an anchor: its homologs
//! (direct alignments, or a transitive search with `-x`) are projected onto
//! it, without the homolog bases already reported, and a sweep line counts the
//! samples that cover each anchor interval. Every base is reported in one row
//! (as anchor or as a sample range), and the output does not depend on the
//! number of threads. The `--ref` sample's sequences come first, over their
//! whole length.
//!
//! The region mode (`-r`/`-b`) reports, for given regions, the depth and the
//! positions of every sample along the region.

use crate::impg::SortedRanges;
use crate::impg_index::{ImpgIndex, RawAlignmentInterval};
use bitvec::prelude::*;
use indicatif::{ProgressBar, ProgressStyle};
use log::{debug, info};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::VecDeque;
use std::io::{self, BufWriter, Write};

/// How homologs are searched, in every mode.
pub struct DepthConfig {
    pub transitive: bool,
    pub transitive_dfs: bool,
    pub max_depth: u16,
    pub min_transitive_len: i32,
    pub min_distance_between_ranges: i32,
    /// Region mode: merge adjacent windows with the same depth
    pub merge_adjacent: bool,
    /// Use the CIGAR-precise query/BFS (`--use-BFS`) instead of raw alignment
    /// extents with linear interpolation
    pub use_cigar_bfs: bool,
    /// The index stores each alignment in the trees of both its sequences
    /// (the default; `--unidirectional` stores it in its target's tree only)
    pub bidirectional_index: bool,
}

impl DepthConfig {
    fn is_transitive(&self) -> bool {
        self.transitive || self.transitive_dfs
    }
}

/// Settings of the whole-pangenome mode.
pub struct GlobalDepthOptions<'a> {
    pub separator: &'a str,
    pub output_prefix: Option<&'a str>,
    pub fai_list: Option<&'a str>,
    pub window_size: Option<i64>,
    pub merge_tolerance: f64,
    pub ref_sample: Option<&'a str>,
    pub ref_only: bool,
    pub min_seq_length: i64,
    pub stats: bool,
    pub combined_output: bool,
}

/// Largest anchor region of one transitive search, so that a search from a
/// long chromosome does not visit the whole pangenome at once.
const TRANSITIVE_CHUNK_SIZE: i64 = 5_000_000;

/// Sample of a PanSN sequence name (`sample#haplotype#contig` -> `sample`).
fn sample_of<'a>(seq_name: &'a str, separator: &str) -> &'a str {
    seq_name
        .split_once(separator)
        .map_or(seq_name, |(sample, _)| sample)
}

fn missing_in_index(what: &str, id: u32) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("Sequence {id} has no {what} in the index"),
    )
}

fn seq_name(impg: &impl ImpgIndex, id: u32) -> io::Result<&str> {
    impg.seq_index()
        .get_name(id)
        .ok_or_else(|| missing_in_index("name", id))
}

fn seq_len(impg: &impl ImpgIndex, id: u32) -> io::Result<usize> {
    impg.seq_index()
        .get_len_from_id(id)
        .ok_or_else(|| missing_in_index("length", id))
}

/// Whether adding `depth` to a group of depths in `[min, max]` keeps
/// `(max - min) / max` within `tolerance`.
fn within_tolerance(min: usize, max: usize, depth: usize, tolerance: f64) -> bool {
    let (min, max) = (min.min(depth), max.max(depth));
    max == 0 || (max - min) as f64 / max as f64 <= tolerance
}

/// Query range of an alignment `[aln_target_start, aln_target_end) ->
/// [aln_query_start, aln_query_end)` that covers the target window, by linear
/// interpolation.
fn project_linear(
    (aln_target_start, aln_target_end): (i64, i64),
    (aln_query_start, aln_query_end): (i64, i64),
    (window_start, window_end): (i64, i64),
    is_reverse: bool,
) -> (i64, i64) {
    let target_len = aln_target_end - aln_target_start;
    if target_len == 0 {
        return (aln_query_start, aln_query_end);
    }
    let ratio = (aln_query_end - aln_query_start) as f64 / target_len as f64;
    let start_offset = (window_start.max(aln_target_start) - aln_target_start) as f64 * ratio;
    let end_offset = (window_end.min(aln_target_end) - aln_target_start) as f64 * ratio;
    let (a, b) = if is_reverse {
        (
            aln_query_end - start_offset.round() as i64,
            aln_query_end - end_offset.round() as i64,
        )
    } else {
        (
            aln_query_start + start_offset.round() as i64,
            aln_query_start + end_offset.round() as i64,
        )
    };
    (a.min(b), a.max(b))
}

/// Query range of a raw alignment clipped to the target range
/// `[clip_start, clip_end)`, truncating the interpolated offsets.
fn clip_query_linear(aln: &RawAlignmentInterval, clip_start: i64, clip_end: i64) -> (i64, i64) {
    let (target_start, target_end) = (aln.target_start as i64, aln.target_end as i64);
    let (query_start, query_end) = (aln.query_start as i64, aln.query_end as i64);
    let target_len = target_end - target_start;
    let ratio = if target_len > 0 {
        (query_end - query_start) as f64 / target_len as f64
    } else {
        1.0
    };
    let offset = |pos: i64| ((pos - target_start) as f64 * ratio) as i64;
    let (a, b) = if aln.is_reverse {
        (query_end - offset(clip_end), query_end - offset(clip_start))
    } else {
        (
            query_start + offset(clip_start),
            query_start + offset(clip_end),
        )
    };
    (a.min(b), a.max(b))
}

// ============================================================================
// Samples and sequences
// ============================================================================

/// Samples (sorted by name, the position is the sample id) and the sample and
/// length of every sequence of the index.
struct SampleTable {
    names: Vec<String>,
    seq_sample: Vec<u16>,
    seq_len: Vec<i64>,
}

impl SampleTable {
    fn new(impg: &impl ImpgIndex, separator: &str) -> io::Result<Self> {
        let num_seqs = impg.seq_index().len() as u32;
        let seq_names = (0..num_seqs)
            .map(|id| seq_name(impg, id))
            .collect::<io::Result<Vec<&str>>>()?;
        let seq_len = (0..num_seqs)
            .map(|id| seq_len(impg, id).map(|len| len as i64))
            .collect::<io::Result<Vec<i64>>>()?;
        let mut names: Vec<String> = seq_names
            .iter()
            .map(|name| sample_of(name, separator))
            .collect::<FxHashSet<_>>()
            .into_iter()
            .map(str::to_string)
            .collect();
        names.sort();
        if names.len() > u16::MAX as usize + 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "{} samples found, at most {} are supported",
                    names.len(),
                    u16::MAX as usize + 1
                ),
            ));
        }
        let ids: FxHashMap<&str, u16> = names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.as_str(), i as u16))
            .collect();
        let seq_sample = seq_names
            .iter()
            .map(|name| ids[sample_of(name, separator)])
            .collect();
        Ok(Self {
            names,
            seq_sample,
            seq_len,
        })
    }

    fn id(&self, sample: &str) -> Option<u16> {
        self.names
            .binary_search_by(|name| name.as_str().cmp(sample))
            .ok()
            .map(|i| i as u16)
    }

    fn sample(&self, seq_id: u32) -> u16 {
        self.seq_sample[seq_id as usize]
    }

    fn len(&self, seq_id: u32) -> i64 {
        self.seq_len[seq_id as usize]
    }

    fn num_samples(&self) -> usize {
        self.names.len()
    }
}

/// Sequences of FAI files listed in `fai_list`, in file order, without
/// repeated names.
fn read_fai_list(fai_list: &str) -> io::Result<Vec<(String, i64)>> {
    let mut seen = FxHashSet::default();
    let mut sequences = Vec::new();
    for fai in crate::commands::read_list_file(fai_list)? {
        let text = std::fs::read_to_string(&fai).map_err(|e| {
            io::Error::new(e.kind(), format!("Failed to read FAI file '{fai}': {e}"))
        })?;
        for (n, line) in text
            .lines()
            .enumerate()
            .filter(|(_, line)| !line.is_empty())
        {
            let mut fields = line.split('\t');
            let (Some(name), Some(len)) = (fields.next(), fields.next()) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{fai}:{}: expected at least 2 tab-separated fields", n + 1),
                ));
            };
            let len = len.parse::<i64>().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{fai}:{}: invalid length '{len}': {e}", n + 1),
                )
            })?;
            if seen.insert(name.to_string()) {
                sequences.push((name.to_string(), len));
            }
        }
    }
    Ok(sequences)
}

// ============================================================================
// Statistics (--stats)
// ============================================================================

struct StatsInterval {
    seq_name: String,
    start: i64,
    end: i64,
    depth: usize,
    /// Covering samples, sorted by name (kept only for --combined-output)
    samples: Vec<String>,
}

/// Depth distribution and intervals for `--stats`.
#[derive(Default)]
struct DepthStats {
    /// Anchor bases (sum of the lengths of the anchor intervals)
    total_bases: i64,
    depth_distribution: FxHashMap<usize, i64>,
    /// Bases of all samples (per sample, the union of its homologous ranges)
    pangenome_total_bases: i64,
    pangenome_depth_distribution: FxHashMap<usize, i64>,
    intervals: Vec<StatsInterval>,
}

impl DepthStats {
    fn add(
        &mut self,
        seq_name: &str,
        (start, end): (i64, i64),
        depth: usize,
        samples: Vec<String>,
        pangenome_bases: i64,
    ) {
        if end <= start {
            return;
        }
        self.total_bases += end - start;
        *self.depth_distribution.entry(depth).or_insert(0) += end - start;
        self.pangenome_total_bases += pangenome_bases;
        *self.pangenome_depth_distribution.entry(depth).or_insert(0) += pangenome_bases;
        self.intervals.push(StatsInterval {
            seq_name: seq_name.to_string(),
            start,
            end,
            depth,
            samples,
        });
    }

    fn max_depth(&self) -> usize {
        self.depth_distribution.keys().copied().max().unwrap_or(0)
    }

    fn write_summary<W: Write>(&self, writer: &mut W) -> io::Result<()> {
        let write_distribution = |w: &mut W,
                                  title: &str,
                                  total_label: &str,
                                  total: i64,
                                  dist: &FxHashMap<usize, i64>| {
            writeln!(w, "{title}")?;
            writeln!(w, "{total_label}: {total}")?;
            let mut dist: Vec<_> = dist.iter().map(|(&d, &b)| (d, b)).collect();
            dist.sort_unstable();
            for (depth, bases) in dist {
                let pct = if total > 0 {
                    100.0 * bases as f64 / total as f64
                } else {
                    0.0
                };
                writeln!(w, "  depth={depth}: {bases} bp ({pct:.2}%)")?;
            }
            Ok::<_, io::Error>(())
        };
        write_distribution(
            writer,
            "Anchor-perspective depth distribution:",
            "Total anchor bases",
            self.total_bases,
            &self.depth_distribution,
        )?;
        writeln!(writer)?;
        write_distribution(
            writer,
            "Pangenome-wide depth distribution:",
            "Total pangenome bases",
            self.pangenome_total_bases,
            &self.pangenome_depth_distribution,
        )
    }

    /// One BED file per depth: `{prefix}.depth{N}.bed`
    fn write_depth_bed_files(&self, prefix: &str) -> io::Result<()> {
        let mut by_depth: FxHashMap<usize, Vec<&StatsInterval>> = FxHashMap::default();
        for interval in &self.intervals {
            by_depth.entry(interval.depth).or_default().push(interval);
        }
        for (depth, intervals) in by_depth {
            let path = format!("{prefix}.depth{depth}.bed");
            let mut writer = BufWriter::new(std::fs::File::create(&path)?);
            for iv in &intervals {
                writeln!(writer, "{}\t{}\t{}", iv.seq_name, iv.start, iv.end)?;
            }
            writer.flush()?;
            info!("Wrote {} intervals to {}", intervals.len(), path);
        }
        Ok(())
    }

    /// `{prefix}.combined.bed`: intervals sorted by sequence and position, with
    /// their samples. With `merge_tolerance > 0`, adjacent intervals whose
    /// depths stay within the tolerance are merged (depth = max, samples = union).
    fn write_combined_output(&mut self, prefix: &str, merge_tolerance: f64) -> io::Result<()> {
        self.intervals
            .sort_by(|a, b| (&a.seq_name, a.start, a.end).cmp(&(&b.seq_name, b.start, b.end)));
        let rows: Vec<(&str, i64, usize, Vec<String>)> = if merge_tolerance > 0.0
            && !self.intervals.is_empty()
        {
            // (first interval, end, min depth, max depth, samples) of the current group
            type Group<'a> = (&'a StatsInterval, i64, usize, usize, FxHashSet<&'a String>);
            fn row<'a>(
                (first, end, _, max, samples): Group<'a>,
            ) -> (&'a str, i64, usize, Vec<String>) {
                let mut samples: Vec<String> = samples.into_iter().cloned().collect();
                samples.sort();
                (first.seq_name.as_str(), end - first.start, max, samples)
            }
            let mut rows = Vec::new();
            let mut group: Option<Group> = None;
            for iv in &self.intervals {
                match &mut group {
                    Some((first, end, min, max, samples))
                        if iv.seq_name == first.seq_name
                            && iv.start == *end
                            && within_tolerance(*min, *max, iv.depth, merge_tolerance) =>
                    {
                        *end = iv.end;
                        *min = (*min).min(iv.depth);
                        *max = (*max).max(iv.depth);
                        samples.extend(&iv.samples);
                    }
                    _ => {
                        if let Some(done) = group.take() {
                            rows.push(row(done));
                        }
                        group = Some((iv, iv.end, iv.depth, iv.depth, iv.samples.iter().collect()));
                    }
                }
            }
            if let Some(done) = group {
                rows.push(row(done));
            }
            info!(
                "Merged {} intervals into {} intervals (tolerance: {:.1}%)",
                self.intervals.len(),
                rows.len(),
                merge_tolerance * 100.0
            );
            rows
        } else {
            self.intervals
                .iter()
                .map(|iv| {
                    (
                        iv.seq_name.as_str(),
                        iv.end - iv.start,
                        iv.depth,
                        iv.samples.clone(),
                    )
                })
                .collect()
        };

        let path = format!("{prefix}.combined.bed");
        let mut writer = BufWriter::new(std::fs::File::create(&path)?);
        writeln!(writer, "#seq_name\tlength\tdepth\tsamples")?;
        for (seq_name, length, depth, samples) in &rows {
            writeln!(
                writer,
                "{seq_name}\t{length}\t{depth}\t{}",
                samples.join(",")
            )?;
        }
        writer.flush()?;
        info!(
            "Wrote {} intervals to {} (combined output with samples)",
            rows.len(),
            path
        );
        Ok(())
    }
}

// ============================================================================
// Sweep line over the homologs of one anchor region
// ============================================================================

/// A homolog placed on the anchor: query range `[query_start, query_end)` of
/// `query_id` covers anchor range `[target_start, target_end)`.
struct AnchorAlignment {
    sample_id: u16,
    query_id: u32,
    query_start: i64,
    query_end: i64,
    target_start: i64,
    target_end: i64,
    is_reverse: bool,
}

impl AnchorAlignment {
    /// The anchor covering itself.
    fn anchor(sample_id: u16, seq_id: u32, start: i64, end: i64) -> Self {
        Self {
            sample_id,
            query_id: seq_id,
            query_start: start,
            query_end: end,
            target_start: start,
            target_end: end,
            is_reverse: false,
        }
    }
}

/// A sample's range `[start, end)` on `query_id` that covers an anchor
/// interval; with `is_reverse`, `start` faces the interval's end.
#[derive(Debug, Clone, Copy)]
struct SamplePosition {
    sample_id: u16,
    query_id: u32,
    start: i64,
    end: i64,
    is_reverse: bool,
}

/// Anchor interval with the samples covering it (sorted by sample id).
#[derive(Debug, Clone)]
struct SparseDepthInterval {
    start: i64,
    end: i64,
    samples: Vec<SamplePosition>,
}

impl SparseDepthInterval {
    fn depth(&self) -> usize {
        self.samples.len()
    }

    /// Bases of all samples in the interval: the sum of their ranges.
    fn pangenome_bases(&self) -> i64 {
        self.samples.iter().map(|s| s.end - s.start).sum()
    }

    fn get_sample(&self, sample_id: u16) -> Option<&SamplePosition> {
        let idx = self
            .samples
            .binary_search_by_key(&sample_id, |s| s.sample_id)
            .ok()?;
        Some(&self.samples[idx])
    }
}

/// Samples with at least one active alignment, with per-sample counts.
struct SampleBitmap {
    bits: BitVec,
    counts: Vec<u32>,
    active: usize,
}

impl SampleBitmap {
    fn new(num_samples: usize) -> Self {
        Self {
            bits: bitvec![0; num_samples],
            counts: vec![0; num_samples],
            active: 0,
        }
    }

    fn add(&mut self, sample_id: u16) {
        let i = sample_id as usize;
        if self.counts[i] == 0 {
            self.bits.set(i, true);
            self.active += 1;
        }
        self.counts[i] += 1;
    }

    fn remove(&mut self, sample_id: u16) {
        let i = sample_id as usize;
        if self.counts[i] > 0 {
            self.counts[i] -= 1;
            if self.counts[i] == 0 {
                self.bits.set(i, false);
                self.active -= 1;
            }
        }
    }
}

/// Depth intervals of the anchor region `[region_start, region_end)`. The
/// alignments must include the anchor covering itself. Each sample reports
/// the alignment that overlaps an interval the most.
fn sweep_line_depth(
    alignments: &[AnchorAlignment],
    num_samples: usize,
    region_start: i64,
    region_end: i64,
) -> Vec<SparseDepthInterval> {
    // (position, is_start, sample_id, alignment index); starts before ends
    let mut events: Vec<(i64, bool, u16, usize)> = alignments
        .iter()
        .enumerate()
        .flat_map(|(i, aln)| {
            [
                (aln.target_start, true, aln.sample_id, i),
                (aln.target_end, false, aln.sample_id, i),
            ]
        })
        .collect();
    events.sort_by_key(|&(pos, is_start, sample_id, _)| (pos, !is_start, sample_id));

    let mut intervals = Vec::new();
    let mut active = SampleBitmap::new(num_samples);
    let mut active_alns: Vec<Vec<usize>> = vec![Vec::new(); num_samples];
    let mut prev_pos: Option<i64> = None;

    for (pos, is_start, sample_id, aln_idx) in events {
        if let Some(prev) = prev_pos {
            let (start, end) = (prev.max(region_start), pos.min(region_end));
            if pos > prev && active.active > 0 && start < end {
                let mut samples: Vec<SamplePosition> = Vec::new();
                for sid in active.bits.iter_ones() {
                    // The alignment with the largest overlap represents the sample
                    let mut best: Option<(i64, usize)> = None;
                    for &i in &active_alns[sid] {
                        let aln = &alignments[i];
                        let overlap = end.min(aln.target_end) - start.max(aln.target_start);
                        if overlap > 0
                            && best.is_none_or(|(best_overlap, _)| overlap > best_overlap)
                        {
                            best = Some((overlap, i));
                        }
                    }
                    if let Some((_, i)) = best {
                        let aln = &alignments[i];
                        let (q_start, q_end) = project_linear(
                            (aln.target_start, aln.target_end),
                            (aln.query_start, aln.query_end),
                            (start, end),
                            aln.is_reverse,
                        );
                        samples.push(SamplePosition {
                            sample_id: sid as u16,
                            query_id: aln.query_id,
                            start: q_start,
                            end: q_end,
                            is_reverse: aln.is_reverse,
                        });
                    }
                }
                if !samples.is_empty() {
                    intervals.push(SparseDepthInterval {
                        start,
                        end,
                        samples,
                    });
                }
            }
        }
        if is_start {
            active.add(sample_id);
            active_alns[sample_id as usize].push(aln_idx);
        } else {
            active.remove(sample_id);
            active_alns[sample_id as usize].retain(|&i| i != aln_idx);
        }
        prev_pos = Some(pos);
    }
    intervals
}

/// Cut intervals at multiples of `window_size`, scaling the sample query
/// ranges to each piece (from their end for reverse-strand ranges).
fn split_intervals_by_window(
    intervals: Vec<SparseDepthInterval>,
    window_size: i64,
) -> Vec<SparseDepthInterval> {
    let mut result = Vec::new();
    for iv in intervals {
        let len = iv.end - iv.start;
        let mut pos = iv.start;
        while pos < iv.end {
            let chunk_end = iv.end.min((pos / window_size + 1) * window_size);
            let frac = |p: i64| (p - iv.start) as f64 / len as f64;
            let samples = iv
                .samples
                .iter()
                .map(|s| {
                    let offset = |p: i64| (frac(p) * (s.end - s.start) as f64) as i64;
                    let (start, end) = if s.is_reverse {
                        (s.end - offset(chunk_end), s.end - offset(pos))
                    } else {
                        (s.start + offset(pos), s.start + offset(chunk_end))
                    };
                    SamplePosition { start, end, ..*s }
                })
                .collect();
            result.push(SparseDepthInterval {
                start: pos,
                end: chunk_end,
                samples,
            });
            pos = chunk_end;
        }
    }
    result
}

/// Merge adjacent intervals whose depths stay within `tolerance` (a fraction)
/// and whose shared samples continue on the same sequence and strand, with
/// neither gap nor overlap: samples are united and their ranges extended.
fn merge_sparse_intervals(
    intervals: Vec<SparseDepthInterval>,
    tolerance: f64,
) -> Vec<SparseDepthInterval> {
    if tolerance <= 0.0 {
        return intervals;
    }
    let continues = |cur: &SparseDepthInterval, next: &SparseDepthInterval| {
        next.samples
            .iter()
            .all(|s| match cur.get_sample(s.sample_id) {
                Some(c) => {
                    c.query_id == s.query_id
                        && c.is_reverse == s.is_reverse
                        && if s.is_reverse {
                            s.end == c.start
                        } else {
                            s.start == c.end
                        }
                }
                None => true,
            })
    };
    let mut merged: Vec<SparseDepthInterval> = Vec::new();
    let (mut min_depth, mut max_depth) = (0, 0);
    for iv in intervals {
        let depth = iv.depth();
        match merged.last_mut() {
            Some(cur)
                if iv.start == cur.end
                    && within_tolerance(min_depth, max_depth, depth, tolerance)
                    && continues(cur, &iv) =>
            {
                cur.end = iv.end;
                min_depth = min_depth.min(depth);
                max_depth = max_depth.max(depth);
                for s in iv.samples {
                    match cur
                        .samples
                        .binary_search_by_key(&s.sample_id, |c| c.sample_id)
                    {
                        Ok(i) => {
                            let c = &mut cur.samples[i];
                            (c.start, c.end) = (c.start.min(s.start), c.end.max(s.end));
                        }
                        Err(i) => cur.samples.insert(i, s),
                    }
                }
            }
            _ => {
                (min_depth, max_depth) = (depth, depth);
                merged.push(iv);
            }
        }
    }
    merged
}

// ============================================================================
// Homologs of an anchor region
// ============================================================================

/// A homolog found by a transitive search: `[query_start, query_end)` of
/// `query_id` aligns to `[target_start, target_end)` of `target_id`, which is
/// the anchor or an intermediate sequence.
struct Hit {
    query_id: u32,
    query_start: i64,
    query_end: i64,
    target_id: u32,
    target_start: i64,
    target_end: i64,
    is_reverse: bool,
}

/// Breadth-first transitive search on raw alignment extents. Query ranges of
/// the hits are clipped by linear interpolation; the search expands from the
/// full query extent of each alignment, so that it reaches at least as far as
/// the CIGAR-precise BFS.
fn raw_transitive_bfs(
    impg: &impl ImpgIndex,
    config: &DepthConfig,
    target_id: u32,
    range_start: i32,
    range_end: i32,
) -> io::Result<Vec<Hit>> {
    let mut hits = Vec::new();
    let mut visited: FxHashMap<u32, SortedRanges> = FxHashMap::default();
    let mut queue: VecDeque<(u32, i32, i32, u16)> = visited
        .entry(target_id)
        .or_insert(SortedRanges::with_distance(
            seq_len(impg, target_id)? as i32,
            0,
        ))
        .insert((range_start, range_end))
        .into_iter()
        .filter(|(s, e)| (e - s).abs() >= config.min_transitive_len)
        .map(|(s, e)| (target_id, s, e, 0))
        .collect();

    while let Some((current_id, current_start, current_end, depth)) = queue.pop_front() {
        if config.max_depth > 0 && depth >= config.max_depth {
            continue;
        }
        let mut next_ranges: Vec<(u32, i32, i32)> = Vec::new();
        for aln in impg.raw_alignments(current_id, Some((current_start, current_end)))? {
            if aln.query_id == current_id {
                continue;
            }
            let clipped_start = aln.target_start.max(current_start);
            let clipped_end = aln.target_end.min(current_end);
            if clipped_start >= clipped_end {
                continue;
            }
            let target_len = aln.target_end - aln.target_start;
            let ratio = if target_len > 0 {
                (aln.query_end - aln.query_start) as f64 / target_len as f64
            } else {
                1.0
            };
            let offset = |pos: i32| ((pos - aln.target_start) as f64 * ratio) as i32;
            let (a, b) = if aln.is_reverse {
                (
                    aln.query_end - offset(clipped_start),
                    aln.query_end - offset(clipped_end),
                )
            } else {
                (
                    aln.query_start + offset(clipped_start),
                    aln.query_start + offset(clipped_end),
                )
            };
            hits.push(Hit {
                query_id: aln.query_id,
                query_start: a.min(b) as i64,
                query_end: a.max(b) as i64,
                target_id: current_id,
                target_start: clipped_start as i64,
                target_end: clipped_end as i64,
                is_reverse: aln.is_reverse,
            });

            let (explore_start, explore_end) = (
                aln.query_start.min(aln.query_end),
                aln.query_start.max(aln.query_end),
            );
            let query_len = seq_len(impg, aln.query_id)? as i32;
            let ranges = visited
                .entry(aln.query_id)
                .or_insert_with(|| SortedRanges::with_distance(query_len, 0));
            // Skip ranges that end too close to an already visited range
            if config.min_distance_between_ranges > 0 {
                let idx = ranges
                    .ranges
                    .partition_point(|&(start, _)| start < explore_start);
                let too_close_prev = idx > 0
                    && (explore_start - ranges.ranges[idx - 1].1).abs()
                        < config.min_distance_between_ranges;
                let too_close_next = idx < ranges.ranges.len()
                    && (ranges.ranges[idx].0 - explore_end).abs()
                        < config.min_distance_between_ranges;
                if too_close_prev || too_close_next {
                    continue;
                }
            }
            next_ranges.extend(
                ranges
                    .insert((explore_start, explore_end))
                    .into_iter()
                    .filter(|(s, e)| (e - s).abs() >= config.min_transitive_len)
                    .map(|(s, e)| (aln.query_id, s, e)),
            );
        }

        // Merge contiguous ranges of the same sequence before queueing them
        next_ranges.sort_by_key(|&(id, start, _)| (id, start));
        let mut merged: Vec<(u32, i32, i32)> = Vec::with_capacity(next_ranges.len());
        for (id, start, end) in next_ranges {
            match merged.last_mut() {
                Some(last) if last.0 == id && last.2 >= start => last.2 = last.2.max(end),
                _ => merged.push((id, start, end)),
            }
        }
        queue.extend(merged.into_iter().map(|(id, s, e)| (id, s, e, depth + 1)));
    }
    Ok(hits)
}

/// Transitive homologs of `[range_start, range_end)` on `target_id`: raw BFS,
/// or with `--use-BFS` the CIGAR-precise BFS/DFS of `impg query`.
fn transitive_hits<I: ImpgIndex>(
    impg: &I,
    config: &DepthConfig,
    target_id: u32,
    range_start: i32,
    range_end: i32,
) -> io::Result<Vec<Hit>> {
    if !config.use_cigar_bfs {
        return raw_transitive_bfs(impg, config, target_id, range_start, range_end);
    }
    let search = if config.transitive_dfs {
        I::query_transitive_dfs
    } else {
        I::query_transitive_bfs
    };
    let overlaps = search(
        impg,
        target_id,
        range_start,
        range_end,
        None,
        config.max_depth,
        config.min_transitive_len,
        config.min_distance_between_ranges,
        None,
        false,
        None,
        None,
        false,
        None,
        false,
    )?;
    Ok(overlaps
        .iter()
        .map(|(query, _, target)| Hit {
            query_id: query.metadata,
            query_start: query.first.min(query.last) as i64,
            query_end: query.first.max(query.last) as i64,
            target_id: target.metadata,
            target_start: target.first.min(target.last) as i64,
            target_end: target.first.max(target.last) as i64,
            is_reverse: query.first > query.last,
        })
        .collect())
}

/// Anchor range of each hit, or `None` when it is empty. Hits on the anchor
/// keep their target range; hits on an intermediate sequence are projected
/// linearly through the anchor range that this sequence covers directly (the
/// whole region when it covers none).
fn anchor_ranges(
    hits: &[Hit],
    anchor_id: u32,
    region_start: i64,
    region_end: i64,
) -> Vec<Option<(i64, i64)>> {
    let mut coverage: FxHashMap<u32, (i64, i64, i64, i64)> = FxHashMap::default();
    for hit in hits.iter().filter(|hit| hit.target_id == anchor_id) {
        let entry = coverage.entry(hit.query_id).or_insert((
            hit.query_start,
            hit.query_end,
            hit.target_start,
            hit.target_end,
        ));
        entry.0 = entry.0.min(hit.query_start);
        entry.1 = entry.1.max(hit.query_end);
        entry.2 = entry.2.min(hit.target_start);
        entry.3 = entry.3.max(hit.target_end);
    }
    hits.iter()
        .map(|hit| {
            let (start, end) = if hit.target_id == anchor_id {
                (
                    hit.target_start.max(region_start),
                    hit.target_end.min(region_end),
                )
            } else {
                match coverage.get(&hit.target_id) {
                    Some(&(seq_start, seq_end, anc_start, anc_end))
                        if seq_end > seq_start && anc_end > anc_start =>
                    {
                        let to_anchor = |pos: i64| {
                            let frac = (pos - seq_start) as f64 / (seq_end - seq_start) as f64;
                            anc_start + (frac * (anc_end - anc_start) as f64) as i64
                        };
                        let (a, b) = (to_anchor(hit.target_start), to_anchor(hit.target_end));
                        (a.min(b).max(region_start), a.max(b).min(region_end))
                    }
                    _ => (region_start, region_end),
                }
            };
            (start < end).then_some((start, end))
        })
        .collect()
}

/// Same sample as the anchor, on another sequence (an intra-genome duplication).
fn is_self_alignment(
    query_sample_id: u16,
    anchor_sample_id: u16,
    query_id: u32,
    anchor_seq_id: u32,
) -> bool {
    query_sample_id == anchor_sample_id && query_id != anchor_seq_id
}

/// What the whole-pangenome mode shares across anchor regions.
struct GlobalCtx<'a, I: ImpgIndex> {
    impg: &'a I,
    config: &'a DepthConfig,
    samples: &'a SampleTable,
    /// Sequences long enough for --min-seq-length
    seq_included: &'a [bool],
}

struct AnchorRegionResult {
    intervals: Vec<SparseDepthInterval>,
    anchor_seq_id: u32,
    anchor_sample_id: u16,
}

impl AnchorRegionResult {
    /// Bases this result reports, as (seq_id, start, end): the anchor
    /// intervals and the range of every other sample.
    fn reported(&self) -> impl Iterator<Item = (u32, i64, i64)> + '_ {
        self.intervals.iter().flat_map(move |iv| {
            std::iter::once((self.anchor_seq_id, iv.start, iv.end)).chain(
                iv.samples
                    .iter()
                    .filter(move |s| s.sample_id != self.anchor_sample_id)
                    .map(|s| (s.query_id, s.start, s.end)),
            )
        })
    }
}

/// Bases reported by earlier anchor regions: `base` (fixed while a unit of
/// work runs) plus the regions the unit reported itself. Every range looked
/// up is recorded in `reads`.
struct Claims<'a> {
    base: &'a [IntervalSet],
    local: FxHashMap<u32, IntervalSet>,
    reads: Vec<(u32, i64, i64)>,
    writes: Vec<(u32, i64, i64)>,
}

impl<'a> Claims<'a> {
    fn new(base: &'a [IntervalSet]) -> Self {
        Self {
            base,
            local: FxHashMap::default(),
            reads: Vec::new(),
            writes: Vec::new(),
        }
    }

    /// Parts of `[start, end)` of `seq_id` that no anchor region reported.
    fn unclaimed(&mut self, seq_id: u32, start: i64, end: i64) -> Vec<(i64, i64)> {
        self.reads.push((seq_id, start, end));
        let gaps = self.base[seq_id as usize].complement_within(start, end);
        match self.local.get(&seq_id) {
            Some(local) => gaps
                .into_iter()
                .flat_map(|(s, e)| local.complement_within(s, e))
                .collect(),
            None => gaps,
        }
    }

    fn claim(&mut self, result: &AnchorRegionResult) {
        for (seq_id, start, end) in result.reported() {
            self.local.entry(seq_id).or_default().add(start, end);
            self.writes.push((seq_id, start, end));
        }
    }
}

/// Parts of a homolog whose query bases no earlier anchor region reported,
/// each with its anchor range by linear interpolation.
fn unclaimed_parts(aln: AnchorAlignment, claims: &mut Claims) -> Vec<AnchorAlignment> {
    let (query_len, target_len) = (
        aln.query_end - aln.query_start,
        aln.target_end - aln.target_start,
    );
    let gaps = claims.unclaimed(aln.query_id, aln.query_start, aln.query_end);
    if gaps == [(aln.query_start, aln.query_end)] {
        return vec![aln];
    }
    let to_target = |pos: i64| {
        let offset =
            ((pos - aln.query_start) as f64 / query_len as f64 * target_len as f64).round() as i64;
        if aln.is_reverse {
            aln.target_end - offset
        } else {
            aln.target_start + offset
        }
    };
    gaps.into_iter()
        .filter_map(|(start, end)| {
            let (a, b) = (to_target(start), to_target(end));
            (a.min(b) < a.max(b)).then_some(AnchorAlignment {
                query_start: start,
                query_end: end,
                target_start: a.min(b),
                target_end: a.max(b),
                ..aln
            })
        })
        .collect()
}

/// Anchor regions found in one unit of work, and the claims they read and wrote.
struct UnitOutcome {
    results: Vec<AnchorRegionResult>,
    reads: Vec<(u32, i64, i64)>,
    writes: Vec<(u32, i64, i64)>,
}

impl<I: ImpgIndex> GlobalCtx<'_, I> {
    /// Direct alignments of a sequence (or of a range of it) to included
    /// sequences, sorted by target start.
    fn direct_alignments(
        &self,
        seq_id: u32,
        range: Option<(i32, i32)>,
    ) -> io::Result<Vec<RawAlignmentInterval>> {
        let mut alns = self.impg.raw_alignments(seq_id, range)?;
        alns.retain(|aln| self.seq_included[aln.query_id as usize]);
        alns.sort_unstable_by_key(|aln| aln.target_start);
        Ok(alns)
    }

    /// Depth intervals of an anchor region from the homologs placed on it.
    /// Homolog bases reported by earlier anchor regions are left out, and a
    /// sample range that overlaps one reported earlier in the region (two
    /// alignments of the same bases) is cut to its longest new part, or
    /// dropped when nothing is new, so that no base is reported twice.
    fn sweep(
        &self,
        anchor_seq_id: u32,
        (region_start, region_end): (i64, i64),
        homologs: Vec<AnchorAlignment>,
        claims: &mut Claims,
    ) -> AnchorRegionResult {
        let anchor_sample_id = self.samples.sample(anchor_seq_id);
        let mut alignments = vec![AnchorAlignment::anchor(
            anchor_sample_id,
            anchor_seq_id,
            region_start,
            region_end,
        )];
        alignments.extend(
            homologs
                .into_iter()
                .flat_map(|aln| unclaimed_parts(aln, claims)),
        );
        let mut intervals = sweep_line_depth(
            &alignments,
            self.samples.num_samples(),
            region_start,
            region_end,
        );
        let mut reported: FxHashMap<u32, IntervalSet> = FxHashMap::default();
        for iv in &mut intervals {
            iv.samples.retain_mut(|s| {
                if s.sample_id == anchor_sample_id {
                    return true;
                }
                let set = reported.entry(s.query_id).or_default();
                let new = set.complement_within(s.start, s.end);
                let Some(&(new_start, new_end)) = new.iter().max_by_key(|&&(s, e)| e - s) else {
                    return false;
                };
                (s.start, s.end) = (new_start, new_end);
                set.add(new_start, new_end);
                true
            });
        }
        AnchorRegionResult {
            intervals,
            anchor_seq_id,
            anchor_sample_id,
        }
    }

    /// Homologs of an anchor region from its direct alignments (`alns`,
    /// sorted by target start), without reading CIGARs.
    fn direct_homologs(
        &self,
        alns: &[RawAlignmentInterval],
        anchor_seq_id: u32,
        region_start: i64,
        region_end: i64,
    ) -> Vec<AnchorAlignment> {
        let anchor_sample_id = self.samples.sample(anchor_seq_id);
        let end_idx = alns.partition_point(|aln| (aln.target_start as i64) < region_end);
        alns[..end_idx]
            .iter()
            .filter(|aln| aln.target_end as i64 > region_start)
            .filter_map(|aln| {
                let sample_id = self.samples.sample(aln.query_id);
                if is_self_alignment(sample_id, anchor_sample_id, aln.query_id, anchor_seq_id) {
                    return None;
                }
                let target_start = (aln.target_start as i64).max(region_start);
                let target_end = (aln.target_end as i64).min(region_end);
                let (query_start, query_end) = clip_query_linear(aln, target_start, target_end);
                Some(AnchorAlignment {
                    sample_id,
                    query_id: aln.query_id,
                    query_start,
                    query_end,
                    target_start,
                    target_end,
                    is_reverse: aln.is_reverse,
                })
            })
            .collect()
    }

    /// Transitive homologs of an anchor region. Callers bound the region size
    /// (see `TRANSITIVE_CHUNK_SIZE`).
    fn transitive_homologs(
        &self,
        anchor_seq_id: u32,
        region_start: i64,
        region_end: i64,
    ) -> io::Result<Vec<AnchorAlignment>> {
        let anchor_sample_id = self.samples.sample(anchor_seq_id);
        let hits = transitive_hits(
            self.impg,
            self.config,
            anchor_seq_id,
            region_start as i32,
            region_end as i32,
        )?;
        let anchored = anchor_ranges(&hits, anchor_seq_id, region_start, region_end);
        Ok(hits
            .iter()
            .zip(anchored)
            .filter_map(|(hit, anchored)| {
                let sample_id = self.samples.sample(hit.query_id);
                if !self.seq_included[hit.query_id as usize] || sample_id == anchor_sample_id {
                    return None;
                }
                let (target_start, target_end) = anchored?;
                Some(AnchorAlignment {
                    sample_id,
                    query_id: hit.query_id,
                    query_start: hit.query_start,
                    query_end: hit.query_end,
                    target_start,
                    target_end,
                    is_reverse: hit.is_reverse,
                })
            })
            .collect())
    }

    /// Anchor regions of the parts of `[start, end)` on `seq_id` that no
    /// anchor region reported (in `base`, or earlier in this unit), with the
    /// homolog bases already reported left out.
    fn process_unit(
        &self,
        (seq_id, start, end): (u32, i64, i64),
        base: &[IntervalSet],
    ) -> io::Result<UnitOutcome> {
        let mut claims = Claims::new(base);
        let regions = claims.unclaimed(seq_id, start, end);
        // Direct alignments are loaded once per unit, not per region
        let direct = if self.config.is_transitive() || regions.is_empty() {
            None
        } else {
            Some(self.direct_alignments(seq_id, None)?)
        };
        let mut results = Vec::with_capacity(regions.len());
        for (region_start, region_end) in regions {
            let homologs = match &direct {
                Some(alns) => self.direct_homologs(alns, seq_id, region_start, region_end),
                // Regions shorter than --min-transitive-len cannot start a transitive search
                None if region_end - region_start < self.config.min_transitive_len as i64 => {
                    let range = Some((region_start as i32, region_end as i32));
                    let alns = self.direct_alignments(seq_id, range)?;
                    self.direct_homologs(&alns, seq_id, region_start, region_end)
                }
                None => self.transitive_homologs(seq_id, region_start, region_end)?,
            };
            let result = self.sweep(seq_id, (region_start, region_end), homologs, &mut claims);
            claims.claim(&result);
            results.push(result);
        }
        Ok(UnitOutcome {
            results,
            reads: claims.reads,
            writes: claims.writes,
        })
    }
}

/// Sorted, non-overlapping intervals.
#[derive(Default)]
struct IntervalSet {
    intervals: Vec<(i64, i64)>,
}

impl IntervalSet {
    fn add(&mut self, start: i64, end: i64) {
        if start >= end {
            return;
        }
        let first = self.intervals.partition_point(|&(_, e)| e < start);
        let last = first + self.intervals[first..].partition_point(|&(s, _)| s <= end);
        let merged_start = self
            .intervals
            .get(first)
            .filter(|_| first < last)
            .map_or(start, |iv| iv.0.min(start));
        let merged_end = if first < last {
            self.intervals[last - 1].1.max(end)
        } else {
            end
        };
        self.intervals
            .splice(first..last, [(merged_start, merged_end)]);
    }

    /// Whether any interval overlaps `[start, end)`.
    fn overlaps(&self, start: i64, end: i64) -> bool {
        let idx = self.intervals.partition_point(|&(_, e)| e <= start);
        self.intervals.get(idx).is_some_and(|&(s, _)| s < end)
    }

    /// Parts of `[start, end)` not in the set.
    fn complement_within(&self, start: i64, end: i64) -> Vec<(i64, i64)> {
        let mut gaps = Vec::new();
        let mut pos = start;
        for &(s, e) in &self.intervals[self.intervals.partition_point(|&(_, e)| e <= start)..] {
            if s >= end {
                break;
            }
            if s > pos {
                gaps.push((pos, s));
            }
            pos = pos.max(e);
        }
        if pos < end {
            gaps.push((pos, end));
        }
        gaps
    }
}

fn progress_bar(len: usize, unit: &str, label: &str) -> ProgressBar {
    let pb = ProgressBar::new(len as u64);
    pb.set_style(
        ProgressStyle::default_bar()
            .template(&format!(
                "{{spinner:.green}} [{{elapsed_precise}}] [{{wide_bar:.cyan/blue}}] {{pos}}/{{len}} {unit} ({{eta}}) | {label}"
            ))
            .expect("valid progress bar template")
            .progress_chars("#>-"),
    );
    pb
}

// ============================================================================
// Whole-pangenome mode
// ============================================================================

/// Number of other samples aligned directly to each included sequence.
fn compute_alignment_degrees(
    impg: &impl ImpgIndex,
    samples: &SampleTable,
    seq_included: &[bool],
) -> io::Result<Vec<u16>> {
    (0..seq_included.len() as u32)
        .into_par_iter()
        .map(|seq_id| {
            if !seq_included[seq_id as usize] {
                return Ok(0);
            }
            let own = samples.sample(seq_id);
            let others: FxHashSet<u16> = impg
                .raw_alignments(seq_id, None)?
                .iter()
                .filter(|aln| seq_included[aln.query_id as usize])
                .map(|aln| samples.sample(aln.query_id))
                .filter(|&sample| sample != own)
                .collect();
            Ok(others.len().min(u16::MAX as usize) as u16)
        })
        .collect()
}

/// Whole-pangenome depth, reported in the coordinates of the anchor of each
/// region.
///
/// Sequences are taken in this order: the `--ref` sample's, then by alignment
/// degree and length (both descending). The `--ref` sequences are anchored
/// over their whole length, independently of each other, so a base homologous
/// to two of them is reported in a row of each. Every other sequence reports
/// only the regions no earlier anchor region reported, with only the homolog
/// bases not yet reported, so that each of its bases is in exactly one row.
/// Rows are written in this order, whatever the number of threads.
pub fn compute_depth_global(
    impg: &impl ImpgIndex,
    config: &DepthConfig,
    opts: &GlobalDepthOptions,
) -> io::Result<()> {
    let is_transitive = config.is_transitive();
    if is_transitive {
        info!(
            "Computing depth (global mode, transitive {} BFS, {}MB query chunks)",
            if config.use_cigar_bfs {
                "CIGAR"
            } else {
                "raw-interval"
            },
            TRANSITIVE_CHUNK_SIZE / 1_000_000
        );
    } else {
        info!("Computing depth (global mode, direct alignments + sweep-line)");
    }
    info!(
        "Window size: {}, merge tolerance: {:.1}%, min sequence length: {} bp",
        opts.window_size
            .map_or("none".to_string(), |w| format!("{w} bp")),
        opts.merge_tolerance * 100.0,
        opts.min_seq_length
    );
    if opts.stats {
        info!(
            "Stats add-on enabled ({} output), output prefix: {}",
            if opts.combined_output {
                "combined"
            } else {
                "per-depth BED"
            },
            opts.output_prefix.unwrap_or("depth_stats")
        );
    }

    let samples = SampleTable::new(impg, opts.separator)?;
    let num_samples = samples.num_samples();
    let num_sequences = impg.seq_index().len();
    info!("Found {num_samples} samples, {num_sequences} sequences");

    let seq_included: Vec<bool> = (0..num_sequences as u32)
        .map(|id| samples.len(id) >= opts.min_seq_length)
        .collect();
    let included_count = seq_included.iter().filter(|&&v| v).count();
    if opts.min_seq_length > 0 {
        info!(
            "Sequence length filter (>= {} bp): {} included, {} excluded",
            opts.min_seq_length,
            included_count,
            num_sequences - included_count
        );
    }

    let ref_sample_id = match opts.ref_sample {
        Some(name) => {
            let id = samples.id(name).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::NotFound,
                    format!("Reference sample '{name}' not found in alignment index"),
                )
            })?;
            if opts.ref_only {
                info!(
                    "Ref-only mode: '{name}' (output filtered to this sample's anchored regions)"
                );
            } else {
                info!("Ref-anchored mode: '{name}' (anchored first, over its whole length)");
            }
            Some(id)
        }
        None => None,
    };

    let fai_sequences = opts.fai_list.map(read_fai_list).transpose()?;
    if let Some(fai) = &fai_sequences {
        info!("Read {} sequences from the FAI files", fai.len());
    }

    info!("Pre-scanning alignment degrees...");
    let degrees = compute_alignment_degrees(impg, &samples, &seq_included)?;
    let max_degree = degrees.iter().copied().max().unwrap_or(0);
    info!("Degree scan complete: {included_count} sequences, max degree = {max_degree}");

    // Processing order: --ref sample first, then degree and length descending
    let mut sequence_order: Vec<u32> = (0..num_sequences as u32)
        .filter(|&id| seq_included[id as usize] && samples.len(id) > 0)
        .collect();
    sequence_order.sort_by_key(|&id| {
        let is_ref = ref_sample_id == Some(samples.sample(id));
        (
            std::cmp::Reverse(is_ref),
            std::cmp::Reverse(degrees[id as usize]),
            std::cmp::Reverse(samples.len(id)),
        )
    });
    let total_sequences = sequence_order.len();
    debug!("Sequence processing order: {total_sequences} sequences");

    // Units of work: whole sequences, or TRANSITIVE_CHUNK_SIZE windows with -x
    let units_of = |seq_ids: &[u32]| -> Vec<(u32, i64, i64)> {
        seq_ids
            .iter()
            .flat_map(|&id| {
                let len = samples.len(id);
                let step = if is_transitive {
                    TRANSITIVE_CHUNK_SIZE
                } else {
                    len
                };
                (0..len)
                    .step_by(step as usize)
                    .map(move |s| (id, s, (s + step).min(len)))
            })
            .collect()
    };
    let (ref_seqs, other_seqs): (Vec<u32>, Vec<u32>) = sequence_order
        .iter()
        .partition(|&&id| ref_sample_id == Some(samples.sample(id)));
    let (ref_units, other_units) = (units_of(&ref_seqs), units_of(&other_seqs));

    // Output: TSV rows, or statistics with --stats
    let mut writer: Option<Box<dyn Write>> = if opts.stats {
        None
    } else {
        let mut w: Box<dyn Write> = match opts.output_prefix {
            Some(prefix) => Box::new(BufWriter::new(std::fs::File::create(format!(
                "{prefix}.depth.tsv"
            ))?)),
            None => Box::new(BufWriter::new(io::stdout())),
        };
        write!(w, "#id\tlength\tdepth")?;
        for name in &samples.names {
            write!(w, "\t{name}")?;
        }
        writeln!(w)?;
        Some(w)
    };
    let mut stats = DepthStats::default();
    let mut rows = 0usize;

    let mut write_result = |result: AnchorRegionResult| -> io::Result<()> {
        if opts.ref_only && ref_sample_id != Some(result.anchor_sample_id) {
            return Ok(());
        }
        let anchor_name = seq_name(impg, result.anchor_seq_id)?;
        let intervals = match opts.window_size {
            Some(window_size) => split_intervals_by_window(result.intervals, window_size),
            None => result.intervals,
        };
        for iv in merge_sparse_intervals(intervals, opts.merge_tolerance) {
            let Some(w) = writer.as_mut() else {
                let names = if opts.combined_output {
                    iv.samples
                        .iter()
                        .map(|s| samples.names[s.sample_id as usize].clone())
                        .collect()
                } else {
                    Vec::new()
                };
                stats.add(
                    anchor_name,
                    (iv.start, iv.end),
                    iv.depth(),
                    names,
                    iv.pangenome_bases(),
                );
                continue;
            };
            rows += 1;
            write!(w, "{}\t{}\t{}", rows, iv.end - iv.start, iv.depth())?;
            for sid in 0..num_samples as u16 {
                if sid == result.anchor_sample_id {
                    write!(w, "\t{}:{}-{}", anchor_name, iv.start, iv.end)?;
                } else if let Some(s) = iv.get_sample(sid) {
                    write!(w, "\t{}:{}-{}", seq_name(impg, s.query_id)?, s.start, s.end)?;
                } else {
                    write!(w, "\tNA")?;
                }
            }
            writeln!(w)?;
        }
        Ok(())
    };

    let ctx = GlobalCtx {
        impg,
        config,
        samples: &samples,
        seq_included: &seq_included,
    };
    // Bases reported so far, per sequence
    let mut claimed: Vec<IntervalSet> =
        (0..num_sequences).map(|_| IntervalSet::default()).collect();

    // --ref sequences: anchored over their whole length, each independent of
    // the others (no claims exist yet), so all run in parallel
    if !ref_units.is_empty() {
        info!(
            "Reference: {} sequences, {} units of work",
            ref_seqs.len(),
            ref_units.len()
        );
        let pb = progress_bar(ref_units.len(), "units", "reference sequences");
        let outcomes = ref_units
            .par_iter()
            .map(|&unit| {
                let outcome = ctx.process_unit(unit, &claimed);
                pb.inc(1);
                outcome
            })
            .collect::<io::Result<Vec<_>>>()?;
        pb.finish_and_clear();
        for outcome in outcomes {
            for &(seq_id, start, end) in &outcome.writes {
                claimed[seq_id as usize].add(start, end);
            }
            for result in outcome.results {
                write_result(result)?;
            }
        }
        info!("Reference sequences complete");
    }

    // Other sequences, in order: each reports only bases that no earlier
    // anchor region reported. Units run in parallel rounds against the claims
    // at the start of the round; a unit that read a range claimed by an
    // earlier unit of the same round runs again, so that the output is the
    // one of the sequential order, whatever the number of threads.
    if opts.ref_only {
        info!("Ref-only mode: skipping the other sequences");
    } else {
        let round_size = rayon::current_num_threads();
        let pb = progress_bar(other_units.len(), "units", "sequences");
        let mut rerun = 0usize;
        for round in other_units.chunks(round_size) {
            let outcomes: Vec<io::Result<UnitOutcome>> = round
                .par_iter()
                .map(|&unit| ctx.process_unit(unit, &claimed))
                .collect();
            let mut round_claims: FxHashMap<u32, IntervalSet> = FxHashMap::default();
            for (&unit, outcome) in round.iter().zip(outcomes) {
                let mut outcome = outcome?;
                let stale = outcome.reads.iter().any(|&(seq_id, start, end)| {
                    round_claims
                        .get(&seq_id)
                        .is_some_and(|set| set.overlaps(start, end))
                });
                if stale {
                    rerun += 1;
                    outcome = ctx.process_unit(unit, &claimed)?;
                }
                for &(seq_id, start, end) in &outcome.writes {
                    claimed[seq_id as usize].add(start, end);
                    round_claims.entry(seq_id).or_default().add(start, end);
                }
                for result in outcome.results {
                    write_result(result)?;
                }
                pb.inc(1);
            }
        }
        pb.finish_and_clear();
        info!(
            "Other sequences complete: {} units of work, {} run again after a claim of the same round",
            other_units.len(),
            rerun
        );
    }

    // FAI sequences absent from the index have depth 1 over their whole length
    if let Some(fai) = &fai_sequences {
        let mut unaligned = 0;
        for (seq_name, seq_len) in fai
            .iter()
            .filter(|(name, _)| impg.seq_index().get_id(name).is_none())
        {
            let sample = sample_of(seq_name, opts.separator);
            if opts.ref_only && opts.ref_sample != Some(sample) {
                continue;
            }
            unaligned += 1;
            if let Some(w) = writer.as_mut() {
                rows += 1;
                write!(w, "{rows}\t{seq_len}\t1")?;
                for name in &samples.names {
                    if name == sample {
                        write!(w, "\t{seq_name}:0-{seq_len}")?;
                    } else {
                        write!(w, "\tNA")?;
                    }
                }
                writeln!(w)?;
            } else {
                let names = if opts.combined_output {
                    vec![sample.to_string()]
                } else {
                    Vec::new()
                };
                stats.add(seq_name, (0, *seq_len), 1, names, *seq_len);
            }
        }
        info!("Reported {unaligned} FAI sequences absent from the alignments with depth 1");
    }

    if let Some(mut w) = writer {
        w.flush()?;
        info!("Depth complete: {total_sequences} sequences, {rows} intervals output");
    } else {
        let prefix = opts.output_prefix.unwrap_or("depth_stats");
        let summary_path = format!("{prefix}.summary.txt");
        let mut summary = BufWriter::new(std::fs::File::create(&summary_path)?);
        stats.write_summary(&mut summary)?;
        summary.flush()?;
        info!("Wrote summary to {summary_path}");
        stats.write_summary(&mut io::stdout())?;
        if opts.combined_output {
            stats.write_combined_output(prefix, opts.merge_tolerance)?;
        } else {
            stats.write_depth_bed_files(prefix)?;
        }
        info!(
            "Stats complete: {} total bases, {} intervals, max depth = {}",
            stats.total_bases,
            stats.intervals.len(),
            stats.max_depth()
        );
    }
    Ok(())
}

// ============================================================================
// Region mode
// ============================================================================

/// Depth window of a region, with the positions of every covering sample.
struct RegionDepthResult {
    ref_seq: String,
    ref_start: i64,
    ref_end: i64,
    /// sample -> (sequence, start, end) of each of its alignments
    sample_positions: FxHashMap<String, Vec<(String, i64, i64)>>,
}

impl RegionDepthResult {
    fn depth(&self) -> usize {
        self.sample_positions.len()
    }
}

/// A homolog placed on the region's sequence.
struct RegionAlignment {
    sample: String,
    query_name: String,
    query_start: i64,
    query_end: i64,
    target_start: i64,
    target_end: i64,
    is_reverse: bool,
}

/// Depth windows of a sequence: one window between consecutive alignment
/// boundaries, listing every alignment of every covering sample.
fn region_sweep_line(
    anchor_seq: &str,
    alignments: &[RegionAlignment],
    merge_adjacent: bool,
) -> Vec<RegionDepthResult> {
    let mut events: Vec<(i64, bool, &str, usize)> = alignments
        .iter()
        .enumerate()
        .flat_map(|(i, aln)| {
            [
                (aln.target_start, true, aln.sample.as_str(), i),
                (aln.target_end, false, aln.sample.as_str(), i),
            ]
        })
        .collect();
    events.sort_by(|a, b| (a.0, !a.1, a.2).cmp(&(b.0, !b.1, b.2)));

    let mut results: Vec<RegionDepthResult> = Vec::new();
    let mut active: FxHashMap<&str, Vec<usize>> = FxHashMap::default();
    let mut prev_pos: Option<i64> = None;
    for (pos, is_start, sample, aln_idx) in events {
        if let Some(prev) = prev_pos.filter(|&prev| pos > prev) {
            let mut sample_positions: FxHashMap<String, Vec<(String, i64, i64)>> =
                FxHashMap::default();
            for (&active_sample, idxs) in active.iter().filter(|(_, idxs)| !idxs.is_empty()) {
                let positions = sample_positions
                    .entry(active_sample.to_string())
                    .or_default();
                for &i in idxs {
                    let aln = &alignments[i];
                    let (start, end) = project_linear(
                        (aln.target_start, aln.target_end),
                        (aln.query_start, aln.query_end),
                        (prev, pos),
                        aln.is_reverse,
                    );
                    positions.push((aln.query_name.clone(), start, end));
                }
            }
            if !sample_positions.is_empty() {
                results.push(RegionDepthResult {
                    ref_seq: anchor_seq.to_string(),
                    ref_start: prev,
                    ref_end: pos,
                    sample_positions,
                });
            }
        }
        if is_start {
            active.entry(sample).or_default().push(aln_idx);
        } else if let Some(idxs) = active.get_mut(sample) {
            idxs.retain(|&i| i != aln_idx);
        }
        prev_pos = Some(pos);
    }

    if !merge_adjacent {
        return results;
    }
    let mut merged: Vec<RegionDepthResult> = Vec::new();
    for next in results {
        match merged.last_mut() {
            Some(cur)
                if cur.ref_end == next.ref_start
                    && cur.depth() == next.depth()
                    && cur.ref_seq == next.ref_seq =>
            {
                cur.ref_end = next.ref_end;
                for (sample, positions) in next.sample_positions {
                    cur.sample_positions
                        .entry(sample)
                        .or_default()
                        .extend(positions);
                }
            }
            _ => merged.push(next),
        }
    }
    merged
}

/// Depth windows of `[target_start, target_end)` on `target_seq`.
fn query_region_depth(
    impg: &impl ImpgIndex,
    config: &DepthConfig,
    target_seq: &str,
    (target_start, target_end): (i32, i32),
    separator: &str,
    sample_filter: Option<&FxHashSet<String>>,
) -> io::Result<Vec<RegionDepthResult>> {
    debug!("Querying region depth: {target_seq}:{target_start}-{target_end}");
    let target_id = impg.seq_index().get_id(target_seq).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("Sequence '{target_seq}' not found in index"),
        )
    })?;
    let target_sample = sample_of(target_seq, separator);
    let included = |sample: &str| sample_filter.is_none_or(|filter| filter.contains(sample));
    let (region_start, region_end) = (target_start as i64, target_end as i64);
    let mut alignments: Vec<RegionAlignment> = Vec::new();

    if config.is_transitive() {
        let hits = transitive_hits(impg, config, target_id, target_start, target_end)?;
        for (hit, anchored) in
            hits.iter()
                .zip(anchor_ranges(&hits, target_id, region_start, region_end))
        {
            let query_name = seq_name(impg, hit.query_id)?;
            let sample = sample_of(query_name, separator);
            let Some((a_start, a_end)) =
                anchored.filter(|_| sample != target_sample && included(sample))
            else {
                continue;
            };
            alignments.push(RegionAlignment {
                sample: sample.to_string(),
                query_name: query_name.to_string(),
                query_start: hit.query_start,
                query_end: hit.query_end,
                target_start: a_start,
                target_end: a_end,
                is_reverse: hit.is_reverse,
            });
        }
    } else if config.use_cigar_bfs {
        for (query, _, target) in impg.query(
            target_id,
            target_start,
            target_end,
            false,
            None,
            None,
            false,
        )? {
            let query_name = seq_name(impg, query.metadata)?;
            let sample = sample_of(query_name, separator);
            if !included(sample) {
                continue;
            }
            alignments.push(RegionAlignment {
                sample: sample.to_string(),
                query_name: query_name.to_string(),
                query_start: query.first.min(query.last) as i64,
                query_end: query.first.max(query.last) as i64,
                target_start: target.first.min(target.last) as i64,
                target_end: target.first.max(target.last) as i64,
                is_reverse: query.first > query.last,
            });
        }
    } else {
        let mut raw = impg.raw_alignments(target_id, Some((target_start, target_end)))?;
        raw.sort_unstable_by_key(|aln| aln.target_start);
        for aln in &raw {
            let query_name = seq_name(impg, aln.query_id)?;
            let sample = sample_of(query_name, separator);
            if !included(sample) {
                continue;
            }
            let clipped_start = (aln.target_start as i64).max(region_start);
            let clipped_end = (aln.target_end as i64).min(region_end);
            let (query_start, query_end) = clip_query_linear(aln, clipped_start, clipped_end);
            alignments.push(RegionAlignment {
                sample: sample.to_string(),
                query_name: query_name.to_string(),
                query_start,
                query_end,
                target_start: clipped_start,
                target_end: clipped_end,
                is_reverse: aln.is_reverse,
            });
        }
    }

    // A unidirectional index keeps an alignment in its target's tree only:
    // those where the region's sequence is the query are in the other trees.
    // A bidirectional index already returned them above.
    let other_trees = if config.bidirectional_index {
        Vec::new()
    } else {
        impg.target_ids()
    };
    for other_id in other_trees.into_iter().filter(|&id| id != target_id) {
        for aln in impg
            .raw_alignments(other_id, None)?
            .iter()
            .filter(|aln| aln.query_id == target_id)
        {
            let start = (aln.query_start as i64).max(region_start);
            let end = (aln.query_end as i64).min(region_end);
            if start >= end {
                continue;
            }
            let other_name = seq_name(impg, other_id)?;
            let sample = sample_of(other_name, separator);
            if sample == target_sample || !included(sample) {
                continue;
            }
            // The other sequence's range aligned to [start, end) of the region
            let (other_start, other_end) = project_linear(
                (aln.query_start as i64, aln.query_end as i64),
                (aln.target_start as i64, aln.target_end as i64),
                (start, end),
                aln.is_reverse,
            );
            alignments.push(RegionAlignment {
                sample: sample.to_string(),
                query_name: other_name.to_string(),
                query_start: other_start,
                query_end: other_end,
                target_start: start,
                target_end: end,
                is_reverse: aln.is_reverse,
            });
        }
    }

    if included(target_sample) {
        alignments.push(RegionAlignment {
            sample: target_sample.to_string(),
            query_name: target_seq.to_string(),
            query_start: region_start,
            query_end: region_end,
            target_start: region_start,
            target_end: region_end,
            is_reverse: false,
        });
    }

    Ok(
        region_sweep_line(target_seq, &alignments, config.merge_adjacent)
            .into_iter()
            .filter(|r| r.ref_end > region_start && r.ref_start < region_end)
            .map(|mut r| {
                r.ref_start = r.ref_start.max(region_start);
                r.ref_end = r.ref_end.min(region_end);
                r
            })
            .collect(),
    )
}

/// Region mode: depth windows of each region, with one column per sample
/// listing its positions (`seq:start-end`, `;`-separated, `NA` when absent).
pub fn compute_depth_regions(
    impg: &impl ImpgIndex,
    config: &DepthConfig,
    regions: &[(String, (i32, i32))],
    separator: &str,
    sample_filter: Option<&FxHashSet<String>>,
    output_prefix: Option<&str>,
) -> io::Result<()> {
    info!(
        "Running depth in region query mode: {} region(s)",
        regions.len()
    );
    let mut results = Vec::new();
    for (seq_name, range) in regions {
        let windows = query_region_depth(impg, config, seq_name, *range, separator, sample_filter)?;
        debug!(
            "{}:{}-{}: {} windows",
            seq_name,
            range.0,
            range.1,
            windows.len()
        );
        results.extend(windows);
    }
    let mut sample_order: Vec<&str> = results
        .iter()
        .flat_map(|r| r.sample_positions.keys().map(String::as_str))
        .collect::<FxHashSet<_>>()
        .into_iter()
        .collect();
    sample_order.sort_unstable();

    let mut writer: Box<dyn Write> = match output_prefix {
        Some(prefix) => Box::new(BufWriter::new(std::fs::File::create(format!(
            "{prefix}.depth.tsv"
        ))?)),
        None => Box::new(BufWriter::new(io::stdout())),
    };
    write!(writer, "#ref_seq\tref_start\tref_end\tdepth")?;
    for sample in &sample_order {
        write!(writer, "\t{sample}")?;
    }
    writeln!(writer)?;
    for r in &results {
        write!(
            writer,
            "{}\t{}\t{}\t{}",
            r.ref_seq,
            r.ref_start,
            r.ref_end,
            r.depth()
        )?;
        for &sample in &sample_order {
            match r.sample_positions.get(sample).filter(|p| !p.is_empty()) {
                Some(positions) => {
                    let cells: Vec<String> = positions
                        .iter()
                        .map(|(seq, s, e)| format!("{seq}:{s}-{e}"))
                        .collect();
                    write!(writer, "\t{}", cells.join(";"))?;
                }
                None => write!(writer, "\tNA")?,
            }
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    info!(
        "Region query complete: {} windows, {} samples",
        results.len(),
        sample_order.len()
    );
    Ok(())
}
