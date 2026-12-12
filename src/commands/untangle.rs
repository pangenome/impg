//! Untangle query sequences against target sequences through their alignments.
//!
//! This is the alignment-based analogue of `odgi untangle`. Each query
//! sequence is cut into segments, either fixed windows or cut points derived
//! from the alignments. Each segment is projected onto the targets through the
//! direct alignments in the index, and every target interval it reaches is
//! scored with a Jaccard-like similarity:
//!
//! ```text
//! jaccard = matches / (segment length + target span - matches)
//! ```
//!
//! where `matches` counts the segment bases aligned as matches (`=`, and `M`,
//! which impg counts as matches) to the target interval. Up to `n_best` target
//! intervals per segment are reported, ranked by this score.

use crate::alignment_record::Strand;
use crate::genome_inference::reconstruction::union;
use crate::impg::{cigar_counts, AdjustedInterval, CigarCounts};
use crate::impg_index::ImpgIndex;
use crate::seqidx::SequenceIndex;
use crate::sequence_index::{SequenceIndex as _, UnifiedSequenceIndex};

use log::{debug, info, warn};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use std::io::{self, Write};
use std::ops::AddAssign;
use std::sync::Once;
use std::time::Instant;

/// How query sequences are cut into segments when no cut points are read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Window {
    /// Fixed windows of this many bp from position 0; the last one is shorter
    Fixed(i32),
    /// Cut where alignment records to the targets start or end, plus the
    /// target cut points projected onto the queries (see `shared_auto_cut_points`)
    Auto,
}

/// Where the segment boundaries come from.
pub enum Segmentation<'a> {
    /// Compute the boundaries, then merge segments shorter than `merge_dist`
    Window { window: Window, merge_dist: i32 },
    /// Boundaries read from a cut points file, used as they are
    CutPoints(&'a FxHashMap<u32, Vec<i32>>),
}

/// Scoring and reporting parameters.
#[derive(Clone, Debug)]
pub struct UntangleConfig {
    /// Report up to this many target intervals per segment (0: all)
    pub n_best: usize,
    /// Report target intervals with at least this Jaccard score
    pub min_jaccard: f64,
    /// Drop alignment records below this gap-compressed identity (as `impg query`)
    pub min_result_identity: Option<f64>,
    /// Drop alignment records whose target side is shorter than this (as `impg query`)
    pub min_output_length: i32,
    /// Skip segments whose self coverage is above this (0: off), as `odgi untangle -s`
    pub max_self_coverage: f64,
}

impl UntangleConfig {
    pub fn validate(&self) -> io::Result<()> {
        let bad = |msg: String| Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
        if !(0.0..=1.0).contains(&self.min_jaccard) {
            return bad(format!(
                "--min-jaccard ({}) must be in [0, 1]",
                self.min_jaccard
            ));
        }
        if let Some(id) = self.min_result_identity {
            if !(0.0..=1.0).contains(&id) {
                return bad(format!("--min-result-identity ({id}) must be in [0, 1]"));
            }
        }
        if !(self.max_self_coverage >= 0.0 && self.max_self_coverage.is_finite()) {
            return bad(format!(
                "--max-self-coverage ({}) must be a finite number >= 0",
                self.max_self_coverage
            ));
        }
        if self.min_output_length < 0 {
            return bad(format!(
                "--min-output-length ({}) must be >= 0",
                self.min_output_length
            ));
        }
        Ok(())
    }
}

/// One target interval reached by a query segment.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    pub target: u32,
    pub start: i32,
    pub end: i32,
    /// Most matched bases come from reverse-strand records
    pub reverse: bool,
    /// Segment bases aligned as matches to the interval (each base once)
    pub matches: i64,
    pub jaccard: f64,
    /// Gap-compressed identity over the records of the interval
    pub identity: f64,
    /// Fraction of the segment aligned (=, X or M) to the interval
    pub coverage: f64,
    /// 1-based rank among the target intervals of the segment
    pub rank: usize,
}

/// A query segment with its reported target intervals.
#[derive(Clone, Debug, PartialEq)]
pub struct SegmentResult {
    pub query: u32,
    pub start: i32,
    pub end: i32,
    /// 1 + mean depth of alignments between the query and itself over the segment
    pub self_coverage: f64,
    pub hits: Vec<Hit>,
}

/// Counts of alignment records and target intervals, kept and dropped.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// Records returned by the index (they pass --min-result-identity)
    pub records: usize,
    /// Dropped: the record maps the query onto itself, same place and strand
    pub trivial_self: usize,
    /// Dropped: target side shorter than --min-output-length
    pub short: usize,
    /// Dropped: the record's other sequence is not a target
    pub not_target: usize,
    /// Kept records (they build the target intervals)
    pub kept: usize,
    /// Records between the query and itself (they set self.cov)
    pub self_records: usize,
    /// Target intervals built from the kept records
    pub intervals: usize,
    /// Target intervals reported
    pub reported: usize,
    /// Target intervals dropped by --n-best
    pub beyond_n_best: usize,
    /// Target intervals within --n-best dropped by --min-jaccard
    pub below_jaccard: usize,
    /// Segments skipped: self coverage above --max-self-coverage
    pub above_self_coverage: usize,
}

impl AddAssign for Counts {
    fn add_assign(&mut self, o: Self) {
        self.records += o.records;
        self.trivial_self += o.trivial_self;
        self.short += o.short;
        self.not_target += o.not_target;
        self.kept += o.kept;
        self.self_records += o.self_records;
        self.intervals += o.intervals;
        self.reported += o.reported;
        self.beyond_n_best += o.beyond_n_best;
        self.below_jaccard += o.below_jaccard;
        self.above_self_coverage += o.above_self_coverage;
    }
}

/// Boundaries of fixed windows: 0, w, 2w, ... and `len`.
pub fn fixed_cut_points(len: i32, window: i32) -> Vec<i32> {
    assert!(window > 0, "window must be at least 1 bp");
    let mut points: Vec<i32> = (0..len).step_by(window as usize).collect();
    points.push(len);
    points
}

/// Merge segments shorter than `merge_dist` into the previous segment.
///
/// `points` are sorted, unique, start at 0 and end at `len`. Walking from 0,
/// a boundary is kept only if it lies at least `merge_dist` bp after the last
/// kept boundary. If the final segment is then shorter than `merge_dist`, its
/// first boundary is dropped too, so every segment is at least `merge_dist` bp
/// unless the sequence itself is shorter.
pub fn merge_cut_points(points: &[i32], merge_dist: i32) -> Vec<i32> {
    let (Some(&first), Some(&len)) = (points.first(), points.last()) else {
        return Vec::new();
    };
    debug_assert!(first == 0 && points.windows(2).all(|w| w[0] < w[1]) || points.len() == 1);
    let mut kept = vec![first];
    if points.len() == 1 {
        return kept;
    }
    for &p in &points[1..points.len() - 1] {
        if p - kept[kept.len() - 1] >= merge_dist {
            kept.push(p);
        }
    }
    if kept.len() > 1 && len - kept[kept.len() - 1] < merge_dist {
        kept.pop();
    }
    kept.push(len);
    kept
}

/// Boundaries from alignment records, merged by support.
///
/// `points` are `(position, support)` pairs, clamped to `[0, len]`; the
/// supports of equal positions add up. 0 and `len` are always boundaries. The
/// other positions are taken by decreasing support, ties by increasing
/// position, and a position is kept only if it lies at least `merge_dist` bp
/// from every boundary kept so far (0 and `len` included). So each cluster of
/// cuts closer than `merge_dist` keeps its most supported position, and every
/// segment is at least `merge_dist` bp unless the sequence itself is shorter.
/// Returns the boundaries, sorted, with their supports.
pub fn supported_cut_points(
    len: i32,
    points: impl IntoIterator<Item = (i32, u64)>,
    merge_dist: i32,
) -> Vec<(i32, u64)> {
    let mut all: Vec<(i32, u64)> = points
        .into_iter()
        .map(|(p, n)| (p.clamp(0, len), n))
        .collect();
    all.sort_unstable();
    let mut summed: Vec<(i32, u64)> = Vec::with_capacity(all.len());
    for (p, n) in all {
        match summed.last_mut() {
            Some((lp, ln)) if *lp == p => *ln += n,
            _ => summed.push((p, n)),
        }
    }
    let support_at = |p: i32| {
        summed
            .binary_search_by_key(&p, |&(q, _)| q)
            .map_or(0, |i| summed[i].1)
    };
    let mut kept: BTreeMap<i32, u64> = BTreeMap::new();
    kept.insert(0, support_at(0));
    kept.insert(len, support_at(len));
    let mut candidates: Vec<(i32, u64)> = summed
        .iter()
        .copied()
        .filter(|&(p, _)| p != 0 && p != len)
        .collect();
    candidates.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    for (p, n) in candidates {
        let prev = *kept.range(..p).next_back().expect("0 is kept").0;
        let next = *kept.range(p..).next().expect("len is kept").0;
        if p - prev >= merge_dist && next - p >= merge_dist {
            kept.insert(p, n);
        }
    }
    kept.into_iter().collect()
}

/// Strand of record `r`: reverse when its other side runs backwards.
fn strand_of(r: &AdjustedInterval) -> Strand {
    if r.0.first > r.0.last {
        Strand::Reverse
    } else {
        Strand::Forward
    }
}

/// Project `points` of the other side of record `r` (`q`, strictly inside its
/// span) onto the queried side (`t`) through the CIGAR. A point inside an
/// insertion (bases only on the other side) maps to the queried-side position
/// of that insertion. Returns the projections in the order of `points`.
pub fn project_points(r: &AdjustedInterval, points: &[i32]) -> io::Result<Vec<i32>> {
    let (q, cigar, t) = r;
    let strand = strand_of(r);
    let dir: i64 = if strand == Strand::Reverse { -1 } else { 1 };
    let mut todo: Vec<(i64, usize)> = points
        .iter()
        .enumerate()
        .map(|(i, &p)| (i64::from(p), i))
        .collect();
    todo.sort_unstable_by_key(|&(p, _)| p * dir);
    let (mut tp, mut qp) = (i64::from(t.first), i64::from(q.first));
    let mut out = vec![0; todo.len()];
    let mut next = 0;
    for op in cigar {
        let (t_len, q_delta) = (
            i64::from(op.target_delta()),
            i64::from(op.query_delta(strand)),
        );
        while next < todo.len() && (todo[next].0 - qp) * dir <= q_delta * dir {
            let offset = (todo[next].0 - qp) * dir;
            out[todo[next].1] = (tp + offset.min(t_len)) as i32;
            next += 1;
        }
        tp += t_len;
        qp += q_delta;
    }
    if tp != i64::from(t.last) || qp != i64::from(q.last) || next != todo.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "projected CIGAR does not span its intervals: query side {}-{} walked to {tp}, \
                 other side (sequence id {}) {}-{} walked to {qp}, {} of {} points projected",
                t.first,
                t.last,
                q.metadata,
                q.first,
                q.last,
                next,
                todo.len()
            ),
        ));
    }
    Ok(out)
}

/// Sequence ids named by `name`, by the list file `list`, or every indexed
/// sequence. A name with no alignment record that is in the sequence files
/// (`sequences`) is skipped with one warning; a name in neither is an error,
/// as are duplicated names and a list whose names are all skipped.
pub fn sequence_ids(
    seq_index: &SequenceIndex,
    sequences: Option<&UnifiedSequenceIndex>,
    name: Option<&str>,
    list: Option<&str>,
    role: &str,
) -> io::Result<Vec<u32>> {
    let names: Vec<String> = match (name, list) {
        (Some(n), None) => vec![n.to_string()],
        (None, Some(path)) => {
            let names = super::read_list_file(path)?;
            if names.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("{role} list '{path}' names no sequence"),
                ));
            }
            names
        }
        (None, None) => return Ok((0..seq_index.len() as u32).collect()),
        (Some(_), Some(_)) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("give a {role} name or a {role} list, not both"),
            ))
        }
    };
    let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidInput, msg);
    let mut ids = Vec::with_capacity(names.len());
    let mut skipped = Vec::new();
    let mut seen = FxHashSet::default();
    for n in &names {
        if !seen.insert(n.as_str()) {
            return Err(invalid(format!("{role} sequence '{n}' is listed twice")));
        }
        if let Some(id) = seq_index.get_id(n) {
            ids.push(id);
            continue;
        }
        match sequences.map(|s| s.get_sequence_length(n)) {
            Some(Ok(_)) => skipped.push(n.as_str()),
            Some(Err(e)) if e.kind() == io::ErrorKind::NotFound => {
                return Err(invalid(format!(
                    "{role} sequence '{n}' is in neither the alignments nor the sequence files"
                )))
            }
            Some(Err(e)) => return Err(e),
            None => {
                return Err(invalid(format!(
                    "{role} sequence '{n}' is not in the alignments; give its sequence file \
                     (--sequence-files or --sequence-list) to skip sequences without records"
                )))
            }
        }
    }
    if !skipped.is_empty() {
        warn!(
            "Skipped {} of {} {role} sequences without alignment records: {}{}",
            skipped.len(),
            names.len(),
            skipped[..skipped.len().min(5)].join(", "),
            if skipped.len() > 5 { ", ..." } else { "" }
        );
    }
    if ids.is_empty() {
        return Err(invalid(format!(
            "none of the {} {role} sequences has an alignment record",
            names.len()
        )));
    }
    Ok(ids)
}

/// Read a cut points file: one `sequence<TAB>position` per line, `#` lines
/// skipped. Positions 0 and the sequence length are added to every sequence.
/// Every query must have at least one line; lines of indexed sequences that
/// are not queries are ignored.
pub fn read_cut_points(
    path: &str,
    seq_index: &SequenceIndex,
    queries: &[u32],
) -> io::Result<FxHashMap<u32, Vec<i32>>> {
    let text = std::fs::read_to_string(path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("failed to read cut points file '{path}': {e}"),
        )
    })?;
    let mut by_seq: FxHashMap<u32, Vec<i32>> = FxHashMap::default();
    let mut lines = 0usize;
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let bad = |msg: String| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{path} line {}: {msg}", i + 1),
            )
        };
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 2 {
            return Err(bad(format!(
                "expected 2 tab-separated fields (sequence, position), found {}",
                fields.len()
            )));
        }
        let id = seq_index
            .get_id(fields[0])
            .ok_or_else(|| bad(format!("sequence '{}' is not in the index", fields[0])))?;
        let len = seq_len(seq_index, id)?;
        let pos: i32 = fields[1]
            .parse()
            .map_err(|e| bad(format!("invalid position '{}': {e}", fields[1])))?;
        if !(0..=len).contains(&pos) {
            return Err(bad(format!(
                "position {pos} is outside sequence '{}' (length {len})",
                fields[0]
            )));
        }
        by_seq.entry(id).or_default().push(pos);
        lines += 1;
    }
    let mut cuts = FxHashMap::default();
    let mut missing = Vec::new();
    for &q in queries {
        match by_seq.remove(&q) {
            Some(mut points) => {
                points.push(0);
                points.push(seq_len(seq_index, q)?);
                points.sort_unstable();
                points.dedup();
                cuts.insert(q, points);
            }
            None => missing.push(seq_index.name_of(q)?),
        }
    }
    if !missing.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "cut points file '{path}' has no line for {} of {} query sequences, e.g. {}",
                missing.len(),
                queries.len(),
                missing
                    .iter()
                    .take(3)
                    .copied()
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        ));
    }
    info!(
        "Cut points file {path}: {lines} positions; {} sequences with positions are not queries (ignored)",
        by_seq.len()
    );
    Ok(cuts)
}

/// Write cut points as `sequence<TAB>position`, every boundary of every query
/// (0 and the sequence length included), in output order.
pub fn write_cut_points(
    out: &mut dyn Write,
    cut_points: &[(u32, Vec<i32>)],
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    writeln!(out, "#query.name\tposition")?;
    let mut n = 0;
    for (q, points) in cut_points {
        let name = seq_index.name_of(*q)?;
        for p in points {
            writeln!(out, "{name}\t{p}")?;
            n += 1;
        }
    }
    Ok(n)
}

/// Length of sequence `id` as an impg coordinate.
fn seq_len(seq_index: &SequenceIndex, id: u32) -> io::Result<i32> {
    i32::try_from(seq_index.len_of(id)?).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("sequence id {id} is longer than {} bp", i32::MAX),
        )
    })
}

/// What happens to one alignment record returned by a query.
enum Fate {
    TrivialSelf,
    Short,
    NotTarget,
    Kept,
}

/// Classify a record of a query on `query`: impg names the queried side
/// "target" and the other side "query", so `t` is on `query` and `q` on the
/// other sequence (`q.first > q.last` on the reverse strand).
fn classify(query: u32, r: &AdjustedInterval, targets: &[bool], min_len: i32) -> Fate {
    let (q, _, t) = r;
    if q.metadata == query && q.first == t.first && q.last == t.last {
        Fate::TrivialSelf
    } else if (q.last - q.first).abs() < min_len {
        Fate::Short
    } else if !targets[q.metadata as usize] {
        Fate::NotTarget
    } else {
        Fate::Kept
    }
}

/// Query `[start, end)` of `query` and return the records after the self
/// interval that `ImpgIndex::query` puts first.
/// CIGARs of the records of [`query_records`]: none, exact, or only good
/// enough to place cut points (see `ImpgIndex::query_placement`).
#[derive(Clone, Copy, PartialEq)]
enum Cigars {
    None,
    Exact,
    Placement,
}

fn query_records(
    impg: &impl ImpgIndex,
    query: u32,
    start: i32,
    end: i32,
    cigars: Cigars,
    config: &UntangleConfig,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<Vec<AdjustedInterval>> {
    let mut results = match cigars {
        Cigars::Placement => impg.query_placement(
            query,
            start,
            end,
            config.min_result_identity,
            sequence_index,
        )?,
        _ => impg.query(
            query,
            start,
            end,
            cigars == Cigars::Exact,
            config.min_result_identity,
            sequence_index,
            false,
        )?,
    };
    match results.first() {
        Some((q, _, _)) if q.metadata == query && q.first == start && q.last == end => {}
        _ => {
            return Err(io::Error::other(format!(
                "query of sequence id {query}:{start}-{end} did not return the queried range first"
            )))
        }
    }
    results.remove(0);
    Ok(results)
}

/// Runs of one record: segment-side matches, other-side matches, segment-side
/// aligned bases (=, X, M), and matched bases.
struct RecordRuns {
    seg_match: Vec<(u64, u64)>,
    other_match: Vec<(u64, u64)>,
    seg_aligned: Vec<(u64, u64)>,
    matched: i64,
}

fn record_runs(r: &AdjustedInterval) -> io::Result<RecordRuns> {
    static WARN_M: Once = Once::new();
    let (q, cigar, t) = r;
    let strand = strand_of(r);
    let (mut tp, mut qp) = (i64::from(t.first), i64::from(q.first));
    // Coordinates are >= 0: the walk is checked against the record's ends below
    let run = |a: i64, b: i64| (a.min(b) as u64, a.max(b) as u64);
    let mut runs = RecordRuns {
        seg_match: Vec::new(),
        other_match: Vec::new(),
        seg_aligned: Vec::new(),
        matched: 0,
    };
    for op in cigar {
        let (t_len, q_delta) = (
            i64::from(op.target_delta()),
            i64::from(op.query_delta(strand)),
        );
        let c = op.op();
        if c == 'M' {
            WARN_M.call_once(|| {
                warn!(
                    "CIGARs with 'M' operations: impg counts every M base as a match, \
                     so matches, jaccard and identity are overestimated. Use =/X CIGARs \
                     (wfmash, or minimap2 --eqx)."
                )
            });
        }
        if c == '=' || c == 'M' {
            runs.seg_match.push(run(tp, tp + t_len));
            runs.other_match.push(run(qp, qp + q_delta));
            runs.matched += t_len;
        }
        if t_len > 0 && q_delta != 0 {
            runs.seg_aligned.push(run(tp, tp + t_len));
        }
        tp += t_len;
        qp += q_delta;
    }
    if tp != i64::from(t.last) || qp != i64::from(q.last) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "projected CIGAR does not span its intervals: query side {}-{} walked to {tp}, \
                 other side (sequence id {}) {}-{} walked to {qp}",
                t.first, t.last, q.metadata, q.first, q.last
            ),
        ));
    }
    Ok(runs)
}

/// Build the candidate target intervals of segment `[start, end)` of `query`
/// from its records (self interval excluded). Records on one target sequence
/// whose target-side spans overlap or touch form one interval, on either
/// strand (as `impg query -d 0` merges BED output). Also returns the
/// segment's self coverage.
pub fn build_intervals(
    query: u32,
    start: i32,
    end: i32,
    records: &[AdjustedInterval],
    targets: &[bool],
    min_output_length: i32,
    counts: &mut Counts,
) -> io::Result<(f64, Vec<Hit>)> {
    let seg_len = i64::from(end - start);
    let mut self_bp = 0i64;
    let mut kept: Vec<(u32, i32, i32, &AdjustedInterval)> = Vec::new();
    for r in records {
        counts.records += 1;
        match classify(query, r, targets, min_output_length) {
            Fate::TrivialSelf => {
                counts.trivial_self += 1;
                continue;
            }
            Fate::Short => {
                counts.short += 1;
                continue;
            }
            fate => {
                let (q, _, t) = r;
                if q.metadata == query {
                    counts.self_records += 1;
                    self_bp += i64::from(t.last - t.first);
                }
                if let Fate::NotTarget = fate {
                    counts.not_target += 1;
                    continue;
                }
                counts.kept += 1;
                kept.push((q.metadata, q.first.min(q.last), q.first.max(q.last), r));
            }
        }
    }
    let self_coverage = 1.0 + self_bp as f64 / seg_len as f64;

    kept.sort_unstable_by_key(|&(id, s, e, r)| (id, s, e, r.0.first > r.0.last, r.2.first));
    let mut hits = Vec::new();
    let mut i = 0;
    while i < kept.len() {
        let (target, hit_start, mut hit_end, _) = kept[i];
        let mut j = i + 1;
        while j < kept.len() && kept[j].0 == target && kept[j].1 <= hit_end {
            hit_end = hit_end.max(kept[j].2);
            j += 1;
        }
        let group = &kept[i..j];
        let (mut seg_match, mut other_match, mut seg_aligned) =
            (Vec::new(), Vec::new(), Vec::new());
        let (mut fwd, mut rev) = (0i64, 0i64);
        let mut c = CigarCounts::default();
        for &(_, _, _, r) in group {
            let runs = record_runs(r)?;
            if r.0.first > r.0.last {
                rev += runs.matched;
            } else {
                fwd += runs.matched;
            }
            seg_match.extend(runs.seg_match);
            other_match.extend(runs.other_match);
            seg_aligned.extend(runs.seg_aligned);
            let rc = cigar_counts(&r.1);
            c.matches += rc.matches;
            c.mismatches += rc.mismatches;
            c.insertions += rc.insertions;
            c.deletions += rc.deletions;
        }
        let matches = union(seg_match).min(union(other_match)) as i64;
        let span = i64::from(hit_end - hit_start);
        hits.push(Hit {
            target,
            start: hit_start,
            end: hit_end,
            reverse: rev > fwd,
            matches,
            jaccard: matches as f64 / (seg_len + span - matches) as f64,
            identity: c.gap_compressed_identity(),
            coverage: union(seg_aligned) as f64 / seg_len as f64,
            rank: 0,
        });
        i = j;
    }
    counts.intervals += hits.len();
    Ok((self_coverage, hits))
}

/// Rank candidate intervals by Jaccard (descending), then target name, start,
/// end and strand, so ties resolve the same way in every run. Keep the first
/// `n_best` (all if 0) and, among them, those with Jaccard >= `min_jaccard`;
/// ranks count the intervals dropped by `min_jaccard`, as in `odgi untangle`.
pub fn rank_intervals(
    mut hits: Vec<Hit>,
    name_rank: &[u32],
    config: &UntangleConfig,
    counts: &mut Counts,
) -> Vec<Hit> {
    hits.sort_by(|a, b| {
        b.jaccard
            .total_cmp(&a.jaccard)
            .then_with(|| name_rank[a.target as usize].cmp(&name_rank[b.target as usize]))
            .then_with(|| (a.start, a.end, a.reverse).cmp(&(b.start, b.end, b.reverse)))
    });
    let limit = if config.n_best == 0 {
        hits.len()
    } else {
        config.n_best.min(hits.len())
    };
    counts.beyond_n_best += hits.len() - limit;
    hits.truncate(limit);
    let mut reported = Vec::with_capacity(hits.len());
    for (i, mut hit) in hits.into_iter().enumerate() {
        if hit.jaccard >= config.min_jaccard {
            hit.rank = i + 1;
            reported.push(hit);
        } else {
            counts.below_jaccard += 1;
        }
    }
    counts.reported += reported.len();
    reported
}

/// Result of [`run_untangle`].
pub struct UntangleOutput {
    /// Boundaries of every query, in output order
    pub cut_points: Vec<(u32, Vec<i32>)>,
    /// Every segment, in output order (query name, then start)
    pub segments: Vec<SegmentResult>,
}

/// Rank of every sequence id when sequences are sorted by name.
fn name_ranks(seq_index: &SequenceIndex) -> io::Result<Vec<u32>> {
    let mut ids: Vec<(&str, u32)> = (0..seq_index.len() as u32)
        .map(|id| Ok((seq_index.name_of(id)?, id)))
        .collect::<io::Result<_>>()?;
    ids.sort_unstable();
    let mut rank = vec![0u32; ids.len()];
    for (r, (_, id)) in ids.into_iter().enumerate() {
        rank[id as usize] = r as u32;
    }
    Ok(rank)
}

/// Cut points of `-w auto`, shared by homologous positions of the queries.
///
/// 1. Target cuts: for each target T, 0, `len(T)` and every start and end on T
///    of its kept records (see [`classify`]) to query sequences, each record
///    end with support 1, merged by support with `merge_dist` on T
///    ([`supported_cut_points`]).
/// 2. Query cuts: for each query Q, 0, `len(Q)`, every start and end on Q of
///    its kept records to targets (support 1 each), and the projection onto Q,
///    through the placement CIGAR of each such record (`ImpgIndex::query_placement`:
///    the alignment, or the chain anchors of a SYNG index), of every cut of its target that
///    lies strictly inside the record's target span (with the support of the
///    target cut); merged by support with `merge_dist` on Q.
///
/// So queries aligned to the same target position get a boundary at the
/// homologous position, and a stretch of Q with no record to any target lies
/// between the record ends around it (Q's own cuts).
fn shared_auto_cut_points(
    impg: &impl ImpgIndex,
    queries: &[u32],
    targets: &[bool],
    merge_dist: i32,
    config: &UntangleConfig,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<Vec<(u32, Vec<i32>)>> {
    let seq_index = impg.seq_index();
    let mut is_query = vec![false; targets.len()];
    for &q in queries {
        is_query[q as usize] = true;
    }
    let target_ids: Vec<u32> = (0..targets.len() as u32)
        .filter(|&t| targets[t as usize])
        .collect();
    let started = Instant::now();
    info!(
        "Cut points 1/2: cutting {} target sequences at their records to query sequences",
        target_ids.len()
    );
    let per_target: Vec<(u32, Vec<(i32, u64)>, Counts)> = target_ids
        .par_iter()
        .map(|&t| {
            let len = seq_len(seq_index, t)?;
            let records = query_records(impg, t, 0, len, Cigars::None, config, sequence_index)?;
            let mut counts = Counts::default();
            let mut points = Vec::new();
            for r in &records {
                counts.records += 1;
                match classify(t, r, &is_query, config.min_output_length) {
                    Fate::TrivialSelf => counts.trivial_self += 1,
                    Fate::Short => counts.short += 1,
                    Fate::NotTarget => counts.not_target += 1,
                    Fate::Kept => {
                        counts.kept += 1;
                        points.extend([(r.2.first, 1), (r.2.last, 1)]);
                    }
                }
            }
            Ok((t, supported_cut_points(len, points, merge_dist), counts))
        })
        .collect::<io::Result<_>>()?;
    let mut target_cuts: Vec<Vec<(i32, u64)>> = vec![Vec::new(); targets.len()];
    let mut counts = Counts::default();
    for (t, cuts, c) in per_target {
        counts += c;
        target_cuts[t as usize] = cuts;
    }
    info!(
        "Cut points 1/2 done in {:.2?}: {} records returned by the index (after --min-result-identity); \
         dropped {} mapping a target onto itself in place, {} shorter than --min-output-length, \
         {} to non-query sequences; {} kept, their starts and ends give {} target cut points",
        started.elapsed(),
        counts.records,
        counts.trivial_self,
        counts.short,
        counts.not_target,
        counts.kept,
        target_cuts.iter().map(|c| c.len().saturating_sub(2)).sum::<usize>()
    );

    let started = Instant::now();
    info!(
        "Cut points 2/2: projecting the target cut points onto {} query sequences",
        queries.len()
    );
    let per_query: Vec<((u32, Vec<i32>), Counts, usize)> = queries
        .par_iter()
        .map(|&q| {
            let len = seq_len(seq_index, q)?;
            let records =
                query_records(impg, q, 0, len, Cigars::Placement, config, sequence_index)?;
            let mut counts = Counts::default();
            let mut points = Vec::new();
            let mut projected = 0;
            for r in &records {
                counts.records += 1;
                match classify(q, r, targets, config.min_output_length) {
                    Fate::TrivialSelf => counts.trivial_self += 1,
                    Fate::Short => counts.short += 1,
                    Fate::NotTarget => counts.not_target += 1,
                    Fate::Kept => {
                        counts.kept += 1;
                        points.extend([(r.2.first, 1), (r.2.last, 1)]);
                        let (lo, hi) = (r.0.first.min(r.0.last), r.0.first.max(r.0.last));
                        let cuts = &target_cuts[r.0.metadata as usize];
                        let inside = &cuts[cuts.partition_point(|&(c, _)| c <= lo)
                            ..cuts.partition_point(|&(c, _)| c < hi)];
                        let positions: Vec<i32> = inside.iter().map(|&(c, _)| c).collect();
                        let on_query = project_points(r, &positions)?;
                        projected += on_query.len();
                        points.extend(on_query.into_iter().zip(inside.iter().map(|&(_, n)| n)));
                    }
                }
            }
            let cuts: Vec<i32> = supported_cut_points(len, points, merge_dist)
                .into_iter()
                .map(|(p, _)| p)
                .collect();
            debug!(
                "{}: {} records to targets, {} projected target cut points, {} segments",
                seq_index.name_of(q)?,
                counts.kept,
                projected,
                cuts.len() - 1
            );
            Ok(((q, cuts), counts, projected))
        })
        .collect::<io::Result<_>>()?;
    let mut counts = Counts::default();
    let mut projected = 0;
    let cut_points = per_query
        .into_iter()
        .map(|(p, c, n)| {
            counts += c;
            projected += n;
            p
        })
        .collect();
    info!(
        "Cut points 2/2 done in {:.2?}: {} records returned by the index (after --min-result-identity); \
         dropped {} mapping a query onto itself in place, {} shorter than --min-output-length, \
         {} to non-target sequences; {} kept, their starts and ends plus {} projected target cut \
         points are the candidate query cut points",
        started.elapsed(),
        counts.records,
        counts.trivial_self,
        counts.short,
        counts.not_target,
        counts.kept,
        projected
    );
    Ok(cut_points)
}

/// Segment every query and score its segments against the targets.
///
/// `queries` are sequence ids (any order: the output is sorted by name);
/// `targets[id]` says whether sequence `id` is a target. Queries run in
/// parallel and the output does not depend on the number of threads.
pub fn run_untangle(
    impg: &impl ImpgIndex,
    queries: &[u32],
    targets: &[bool],
    segmentation: &Segmentation,
    config: &UntangleConfig,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<UntangleOutput> {
    config.validate()?;
    let seq_index = impg.seq_index();
    if targets.len() != seq_index.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "target mask has {} entries for {} indexed sequences",
                targets.len(),
                seq_index.len()
            ),
        ));
    }
    let name_rank = name_ranks(seq_index)?;
    let mut queries = queries.to_vec();
    queries.sort_unstable_by_key(|&q| name_rank[q as usize]);

    // Step 1: segment boundaries
    let started = Instant::now();
    info!("Step 1/2: segmenting {} query sequences", queries.len());
    let cut_points: Vec<(u32, Vec<i32>)> = match segmentation {
        Segmentation::CutPoints(cuts) => queries
            .iter()
            .map(|q| {
                cuts.get(q).cloned().map(|p| (*q, p)).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("no cut points for query sequence id {q}"),
                    )
                })
            })
            .collect::<io::Result<_>>()?,
        Segmentation::Window {
            window: Window::Fixed(w),
            merge_dist,
        } => queries
            .iter()
            .map(|&q| {
                let len = seq_len(seq_index, q)?;
                Ok((q, merge_cut_points(&fixed_cut_points(len, *w), *merge_dist)))
            })
            .collect::<io::Result<_>>()?,
        Segmentation::Window {
            window: Window::Auto,
            merge_dist,
        } => shared_auto_cut_points(impg, &queries, targets, *merge_dist, config, sequence_index)?,
    };
    let work: Vec<(u32, i32, i32)> = cut_points
        .iter()
        .flat_map(|(q, p)| p.windows(2).map(move |w| (*q, w[0], w[1])))
        .collect();
    let total_bp: i64 = work.iter().map(|&(_, s, e)| i64::from(e - s)).sum();
    let shortest = work.iter().map(|&(_, s, e)| e - s).min().unwrap_or(0);
    let longest = work.iter().map(|&(_, s, e)| e - s).max().unwrap_or(0);
    info!(
        "Step 1/2 done in {:.2} s: {} segments over {total_bp} bp (shortest {shortest} bp, longest {longest} bp)",
        started.elapsed().as_secs_f64(),
        work.len()
    );

    // Step 2: project and score every segment
    let started = Instant::now();
    let n_targets = targets.iter().filter(|&&t| t).count();
    info!(
        "Step 2/2: scoring {} segments against {n_targets} target sequences with {} threads",
        work.len(),
        rayon::current_num_threads()
    );
    let scored: Vec<(Option<SegmentResult>, Counts)> = work
        .par_iter()
        .map(|&(q, s, e)| {
            let records = query_records(impg, q, s, e, Cigars::Exact, config, sequence_index)?;
            let mut counts = Counts::default();
            let (self_coverage, candidates) = build_intervals(
                q,
                s,
                e,
                &records,
                targets,
                config.min_output_length,
                &mut counts,
            )
            .map_err(|err| {
                io::Error::new(
                    err.kind(),
                    format!(
                        "segment {}:{s}-{e}: {err}",
                        seq_index.get_name(q).unwrap_or("?")
                    ),
                )
            })?;
            if config.max_self_coverage > 0.0 && self_coverage > config.max_self_coverage {
                counts.above_self_coverage += 1;
                return Ok((None, counts));
            }
            let hits = rank_intervals(candidates, &name_rank, config, &mut counts);
            Ok((
                Some(SegmentResult {
                    query: q,
                    start: s,
                    end: e,
                    self_coverage,
                    hits,
                }),
                counts,
            ))
        })
        .collect::<io::Result<_>>()?;
    let mut counts = Counts::default();
    let segments: Vec<SegmentResult> = scored
        .into_iter()
        .filter_map(|(seg, c)| {
            counts += c;
            seg
        })
        .collect();
    let with_hits = segments.iter().filter(|s| !s.hits.is_empty()).count();
    info!(
        "Records: {} returned by the index (after --min-result-identity); dropped {} mapping a \
         query onto itself in place, {} shorter than --min-output-length, {} to non-target \
         sequences; {} kept ({} of the kept and non-target records align a query to itself and set self.cov)",
        counts.records,
        counts.trivial_self,
        counts.short,
        counts.not_target,
        counts.kept,
        counts.self_records
    );
    info!(
        "Target intervals: {} built; dropped {} beyond --n-best, {} below --min-jaccard; {} reported",
        counts.intervals, counts.beyond_n_best, counts.below_jaccard, counts.reported
    );
    if config.max_self_coverage > 0.0 {
        info!(
            "Segments: {} skipped with self.cov above --max-self-coverage {}",
            counts.above_self_coverage, config.max_self_coverage
        );
    }
    info!(
        "Step 2/2 done in {:.2} s: {} of {} scored segments have at least one reported target interval",
        started.elapsed().as_secs_f64(),
        with_hits,
        segments.len()
    );
    Ok(UntangleOutput {
        cut_points,
        segments,
    })
}

/// Output of `impg untangle` on stdout.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputFormat {
    Bedpe,
    Paf,
    GeneOrder,
    Gggenes,
}

impl OutputFormat {
    pub fn name(self) -> &'static str {
        match self {
            OutputFormat::Bedpe => "bedpe",
            OutputFormat::Paf => "paf",
            OutputFormat::GeneOrder => "gene order (-G)",
            OutputFormat::Gggenes => "gggenes (-g)",
        }
    }
}

/// Write `output` in `format`; returns the number of lines written (header excluded).
pub fn write_output(
    out: &mut dyn Write,
    format: OutputFormat,
    output: &UntangleOutput,
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    match format {
        OutputFormat::Bedpe => write_bedpe(out, &output.segments, seq_index),
        OutputFormat::Paf => write_paf(out, &output.segments, seq_index),
        OutputFormat::GeneOrder => write_gene_order(out, output, seq_index),
        OutputFormat::Gggenes => write_gggenes(out, output, seq_index),
    }
}

/// BEDPE header; the first 10 columns are those of `odgi untangle`.
pub const BEDPE_HEADER: &str =
    "#query.name\tquery.start\tquery.end\tref.name\tref.start\tref.end\t\
score\tinv\tself.cov\tnth.best\tidentity\tcoverage\tmatches";

/// Write BEDPE: one line per reported target interval.
pub fn write_bedpe(
    out: &mut dyn Write,
    segments: &[SegmentResult],
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    writeln!(out, "{BEDPE_HEADER}")?;
    let mut n = 0;
    for seg in segments {
        let qname = seq_index.name_of(seg.query)?;
        for h in &seg.hits {
            writeln!(
                out,
                "{qname}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{:.6}\t{}\t{:.6}\t{:.6}\t{}",
                seg.start,
                seg.end,
                seq_index.name_of(h.target)?,
                h.start,
                h.end,
                h.jaccard,
                if h.reverse { '-' } else { '+' },
                seg.self_coverage,
                h.rank,
                h.identity,
                h.coverage,
                h.matches
            )?;
            n += 1;
        }
    }
    Ok(n)
}

/// Write PAF: one line per reported target interval, as `odgi untangle -p`
/// (matches in column 10, the longer span in column 11, mapping quality 255),
/// with tags id:f (identity, percent), jc:f (Jaccard), sc:f (self coverage),
/// nb:i (rank) and cv:f (coverage).
pub fn write_paf(
    out: &mut dyn Write,
    segments: &[SegmentResult],
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    let mut n = 0;
    for seg in segments {
        let qname = seq_index.name_of(seg.query)?;
        let qlen = seq_len(seq_index, seg.query)?;
        for h in &seg.hits {
            writeln!(
                out,
                "{qname}\t{qlen}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\tid:f:{:.6}\tjc:f:{:.6}\tsc:f:{:.6}\tnb:i:{}\tcv:f:{:.6}",
                seg.start,
                seg.end,
                if h.reverse { '-' } else { '+' },
                seq_index.name_of(h.target)?,
                seq_len(seq_index, h.target)?,
                h.start,
                h.end,
                h.matches,
                (seg.end - seg.start).max(h.end - h.start),
                h.identity * 100.0,
                h.jaccard,
                seg.self_coverage,
                h.rank,
                h.coverage
            )?;
            n += 1;
        }
    }
    Ok(n)
}

/// Target ranges of one query in segment order, as `odgi untangle -G/-g`:
/// every reported target interval of every segment, in rank order; an
/// interval extends the previous range if it is on the same target and
/// strand and both its segment and its target interval start where the range
/// ends. Returns `(target, query start, query end, target start, target end,
/// reverse)`.
fn gene_order(segments: &[SegmentResult]) -> Vec<(u32, i32, i32, i32, i32, bool)> {
    let mut ranges: Vec<(u32, i32, i32, i32, i32, bool)> = Vec::new();
    for seg in segments {
        for h in &seg.hits {
            match ranges.last_mut() {
                Some(r)
                    if r.0 == h.target
                        && r.2 == seg.start
                        && r.4 == h.start
                        && r.5 == h.reverse =>
                {
                    r.2 = seg.end;
                    r.4 = h.end;
                }
                _ => ranges.push((h.target, seg.start, seg.end, h.start, h.end, h.reverse)),
            }
        }
    }
    ranges
}

/// The segments of each query in `queries` order (`segments` are sorted by
/// query in that order, then by start).
fn segments_by_query<'a>(
    queries: &'a [(u32, Vec<i32>)],
    segments: &'a [SegmentResult],
) -> impl Iterator<Item = (u32, &'a [SegmentResult])> {
    let mut rest = segments;
    queries.iter().map(move |(q, _)| {
        let n = rest.iter().take_while(|s| s.query == *q).count();
        let (mine, tail) = rest.split_at(n);
        rest = tail;
        (*q, mine)
    })
}

/// Write the gene order, as `odgi untangle -G`: one line per query,
/// `query<TAB>target:start-end,...` (target coordinates of the ranges of
/// [`gene_order`]; a query without ranges gets an empty list).
pub fn write_gene_order(
    out: &mut dyn Write,
    output: &UntangleOutput,
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    let mut n = 0;
    for (q, segs) in segments_by_query(&output.cut_points, &output.segments) {
        let ranges = gene_order(segs)
            .into_iter()
            .map(|(t, _, _, ts, te, _)| Ok(format!("{}:{ts}-{te}", seq_index.name_of(t)?)))
            .collect::<io::Result<Vec<_>>>()?;
        writeln!(out, "{}\t{}", seq_index.name_of(q)?, ranges.join(","))?;
        n += 1;
    }
    Ok(n)
}

/// gggenes header, as `odgi untangle -g`.
pub const GGGENES_HEADER: &str = "molecule\tgene\tstart\tend\tstrand";

/// Write a gggenes table, as `odgi untangle -g`: one line per range of
/// [`gene_order`], `query, target, query start, query end, strand` with
/// strand 1 forward and 0 reverse.
pub fn write_gggenes(
    out: &mut dyn Write,
    output: &UntangleOutput,
    seq_index: &SequenceIndex,
) -> io::Result<usize> {
    writeln!(out, "{GGGENES_HEADER}")?;
    let mut n = 0;
    for (q, segs) in segments_by_query(&output.cut_points, &output.segments) {
        let qname = seq_index.name_of(q)?;
        for (t, qs, qe, _, _, reverse) in gene_order(segs) {
            writeln!(
                out,
                "{qname}\t{}\t{qs}\t{qe}\t{}",
                seq_index.name_of(t)?,
                if reverse { 0 } else { 1 }
            )?;
            n += 1;
        }
    }
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::impg::{push_cigar_run, CigarOp};
    use coitrees::Interval;

    fn cigar(ops: &[(i64, char)]) -> Vec<CigarOp> {
        let mut v = Vec::new();
        for &(n, op) in ops {
            push_cigar_run(&mut v, n, op);
        }
        v
    }

    /// A record of the query (id 0) side [ts, te) onto `other` [qf, ql)
    /// (qf > ql on the reverse strand).
    fn rec(
        other: u32,
        (qf, ql): (i32, i32),
        ops: &[(i64, char)],
        (ts, te): (i32, i32),
    ) -> AdjustedInterval {
        (
            Interval {
                first: qf,
                last: ql,
                metadata: other,
            },
            cigar(ops),
            Interval {
                first: ts,
                last: te,
                metadata: 0,
            },
        )
    }

    fn config(n_best: usize, min_jaccard: f64) -> UntangleConfig {
        UntangleConfig {
            n_best,
            min_jaccard,
            min_result_identity: None,
            min_output_length: 0,
            max_self_coverage: 0.0,
        }
    }

    #[test]
    fn fixed_windows_end_with_a_shorter_window() {
        assert_eq!(fixed_cut_points(25, 10), vec![0, 10, 20, 25]);
        assert_eq!(fixed_cut_points(20, 10), vec![0, 10, 20]);
        assert_eq!(fixed_cut_points(5, 10), vec![0, 5]);
        // -m merges the 5 bp tail into the previous window
        assert_eq!(
            merge_cut_points(&fixed_cut_points(25, 10), 6),
            vec![0, 10, 25]
        );
        assert_eq!(
            merge_cut_points(&fixed_cut_points(25, 10), 5),
            vec![0, 10, 20, 25]
        );
    }

    #[test]
    fn merge_keeps_every_segment_at_least_merge_dist() {
        let points = [0, 3, 10, 12, 30, 31, 40];
        assert_eq!(merge_cut_points(&points, 0), points.to_vec());
        assert_eq!(merge_cut_points(&points, 5), vec![0, 10, 30, 40]);
        // 31 is 1 bp after 30, 40 is 10 bp after 30: the tail stays
        assert_eq!(merge_cut_points(&points, 10), vec![0, 10, 30, 40]);
        // the 9 bp tail after 31 would be too short, so 30 goes too: 12..40
        assert_eq!(merge_cut_points(&points, 11), vec![0, 12, 40]);
        // a sequence shorter than merge_dist stays one segment
        assert_eq!(merge_cut_points(&points, 100), vec![0, 40]);
        for m in 0..50 {
            let merged = merge_cut_points(&points, m);
            assert_eq!((merged[0], *merged.last().unwrap()), (0, 40));
            if merged.len() > 2 {
                assert!(
                    merged.windows(2).all(|w| w[1] - w[0] >= m),
                    "m={m}: {merged:?}"
                );
            }
        }
    }

    #[test]
    fn auto_cut_points_follow_record_starts_and_ends() {
        let cuts = |points: &[i32], m| -> Vec<i32> {
            supported_cut_points(100, points.iter().map(|&p| (p, 1)), m)
                .into_iter()
                .map(|(p, _)| p)
                .collect()
        };
        let points = [0, 100, 30, 60, 55, 120, -5, 10];
        assert_eq!(cuts(&points, 0), vec![0, 10, 30, 55, 60, 100]);
        // equal support: the leftmost position of a cluster wins
        assert_eq!(cuts(&points, 20), vec![0, 30, 55, 100]);
        assert_eq!(cuts(&[], 20), vec![0, 100]);
    }

    #[test]
    fn each_cluster_of_cuts_keeps_its_most_supported_position() {
        // 39805 is one record end, 40000 five: 40000 wins within -m 1000
        let points = [(39805, 1), (39994, 1), (40000, 3), (40000, 2), (40004, 1)];
        assert_eq!(
            supported_cut_points(100_000, points, 1000),
            vec![(0, 0), (40000, 5), (100_000, 0)]
        );
        // with -m 0 every position stays, with the summed supports
        assert_eq!(supported_cut_points(100_000, points, 0).len(), 2 + 4);
        // ties go to the smaller position; positions closer than -m to 0 or
        // the end are dropped, whatever their support
        assert_eq!(
            supported_cut_points(100, [(45, 2), (40, 2), (5, 9), (97, 9), (60, 1)], 10),
            vec![(0, 0), (40, 2), (60, 1), (100, 0)]
        );
        // every segment is at least -m long
        let many: Vec<(i32, u64)> = (1..200).map(|i| (i * 37 % 1000, (i % 7) as u64)).collect();
        for m in [1, 10, 50, 333] {
            let kept = supported_cut_points(1000, many.iter().copied(), m);
            assert!(
                kept.windows(2).all(|w| w[1].0 - w[0].0 >= m),
                "m={m}: {kept:?}"
            );
        }
    }

    #[test]
    fn project_points_walks_the_cigar_on_both_strands() {
        let ops = [(50, '='), (10, 'I'), (50, '=')];
        // forward: other side 100..210, a point in the insertion maps to its position
        let fwd = rec(1, (100, 210), &ops, (0, 100));
        assert_eq!(
            project_points(&fwd, &[200, 120, 150, 155, 160]).unwrap(),
            vec![90, 20, 50, 50, 50]
        );
        // reverse: other side walks down from 210
        let rev = rec(1, (210, 100), &ops, (0, 100));
        assert_eq!(
            project_points(&rev, &[120, 155, 190]).unwrap(),
            vec![80, 50, 20]
        );
        // a deletion (bases only on the queried side) is skipped
        let del = rec(1, (0, 90), &[(40, '='), (10, 'D'), (50, '=')], (0, 100));
        assert_eq!(project_points(&del, &[40, 60]).unwrap(), vec![40, 70]);
        // a point outside the record is an error
        assert!(project_points(&fwd, &[215]).is_err());
    }

    #[test]
    fn jaccard_counts_matches_once_and_merges_touching_records() {
        // segment [0, 100) of query 0; targets 1 and 2
        let targets = [false, true, true, false];
        let records = vec![
            // target 1: 0-50 => 100-150, and its copy from the other alignment direction
            rec(1, (100, 150), &[(40, '='), (2, 'X'), (8, '=')], (0, 50)),
            rec(1, (100, 150), &[(40, '='), (2, 'X'), (8, '=')], (0, 50)),
            // target 1: 50-100 => 150-205 with a 5 bp insertion, touching the first
            rec(1, (150, 205), &[(20, '='), (5, 'I'), (30, '=')], (50, 100)),
            // target 2, reverse strand: 10-90 => 380-300
            rec(2, (380, 300), &[(80, '=')], (10, 90)),
            // a record on the non-target 3
            rec(3, (0, 100), &[(100, '=')], (0, 100)),
        ];
        let mut counts = Counts::default();
        let (self_cov, hits) =
            build_intervals(0, 0, 100, &records, &targets, 0, &mut counts).unwrap();
        assert_eq!(self_cov, 1.0);
        assert_eq!(hits.len(), 2);
        let h1 = &hits[0];
        assert_eq!(
            (h1.target, h1.start, h1.end, h1.reverse),
            (1, 100, 205, false)
        );
        assert_eq!(h1.matches, 98);
        assert!((h1.jaccard - 98.0 / (100.0 + 105.0 - 98.0)).abs() < 1e-12);
        assert!((h1.coverage - 1.0).abs() < 1e-12);
        // gap-compressed identity over the 3 records: 146 matches, 4 X, 1 I event
        assert!((h1.identity - 146.0 / 151.0).abs() < 1e-12);
        let h2 = &hits[1];
        assert_eq!(
            (h2.target, h2.start, h2.end, h2.reverse, h2.matches),
            (2, 300, 380, true, 80)
        );
        assert!((h2.jaccard - 80.0 / 100.0).abs() < 1e-12);
        assert!((h2.coverage - 0.8).abs() < 1e-12);
        assert_eq!((counts.records, counts.kept, counts.not_target), (5, 4, 1));

        let mut counts = Counts::default();
        let (_, hits) = build_intervals(0, 0, 100, &records, &targets, 60, &mut counts).unwrap();
        assert_eq!(
            counts.short, 3,
            "only the 80 bp and the 100 bp records reach 60 bp"
        );
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].target, 2);
    }

    #[test]
    fn disjoint_projections_on_one_target_are_separate_intervals() {
        let targets = [false, true];
        let records = vec![
            rec(1, (0, 40), &[(40, '=')], (0, 40)),
            rec(1, (500, 560), &[(60, '=')], (40, 100)),
        ];
        let mut counts = Counts::default();
        let (_, hits) = build_intervals(0, 0, 100, &records, &targets, 0, &mut counts).unwrap();
        let spans: Vec<(i32, i32)> = hits.iter().map(|h| (h.start, h.end)).collect();
        assert_eq!(spans, vec![(0, 40), (500, 560)]);
    }

    #[test]
    fn self_alignments_set_self_coverage_and_the_identity_is_dropped() {
        let targets = [true, true];
        let records = vec![
            // the query onto itself in place: dropped
            rec(0, (0, 100), &[(100, '=')], (0, 100)),
            // a repeat copy elsewhere on the query: self.cov 1 + 50/100
            rec(0, (300, 350), &[(50, '=')], (0, 50)),
        ];
        let mut counts = Counts::default();
        let (self_cov, hits) =
            build_intervals(0, 0, 100, &records, &targets, 0, &mut counts).unwrap();
        assert!((self_cov - 1.5).abs() < 1e-12);
        assert_eq!((counts.trivial_self, counts.self_records), (1, 1));
        assert_eq!(
            hits.len(),
            1,
            "the query is a target, so its repeat copy is reported"
        );
        assert_eq!((hits[0].start, hits[0].end), (300, 350));
    }

    #[test]
    fn cigar_that_does_not_span_its_intervals_is_an_error() {
        let targets = [false, true];
        let records = vec![rec(1, (0, 50), &[(40, '=')], (0, 50))];
        let mut counts = Counts::default();
        assert!(build_intervals(0, 0, 100, &records, &targets, 0, &mut counts).is_err());
    }

    fn hit(target: u32, start: i32, jaccard: f64) -> Hit {
        Hit {
            target,
            start,
            end: start + 10,
            reverse: false,
            matches: 0,
            jaccard,
            identity: 1.0,
            coverage: 1.0,
            rank: 0,
        }
    }

    #[test]
    fn n_best_ranks_by_jaccard_then_name_and_min_jaccard_keeps_ranks() {
        // name ranks: id 2 sorts before id 1
        let name_rank = [0, 2, 1];
        let hits = vec![
            hit(1, 0, 0.5),
            hit(2, 50, 0.5),
            hit(1, 100, 0.9),
            hit(2, 0, 0.1),
        ];
        let mut counts = Counts::default();
        let top = rank_intervals(hits.clone(), &name_rank, &config(2, 0.0), &mut counts);
        let got: Vec<(u32, i32, usize)> = top.iter().map(|h| (h.target, h.start, h.rank)).collect();
        assert_eq!(got, vec![(1, 100, 1), (2, 50, 2)]);
        assert_eq!((counts.reported, counts.beyond_n_best), (2, 2));

        let mut counts = Counts::default();
        let all = rank_intervals(hits.clone(), &name_rank, &config(0, 0.3), &mut counts);
        let got: Vec<(u32, i32, usize)> = all.iter().map(|h| (h.target, h.start, h.rank)).collect();
        assert_eq!(got, vec![(1, 100, 1), (2, 50, 2), (1, 0, 3)]);
        assert_eq!((counts.reported, counts.below_jaccard), (3, 1));

        // input order does not matter
        let mut reversed = hits;
        reversed.reverse();
        let mut counts = Counts::default();
        assert_eq!(
            rank_intervals(reversed, &name_rank, &config(0, 0.3), &mut counts),
            all
        );
    }
}
