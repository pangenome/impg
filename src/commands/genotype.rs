use clap::ValueEnum;
use log::{info, warn};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use crate::commands::{partition, with_path};
use crate::genotyping::{self, FeatureSpace, ScoringMethod};
use crate::pack;
use crate::read_pairs;
use crate::syng;

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum CandidateMode {
    /// Keep path candidates whose shared anchors span the requested reference range.
    Spanning,
    /// Score every query-gathered candidate interval independently.
    Overlapping,
}

#[derive(Debug, Clone)]
pub struct HaplotypeCandidate {
    pub path_name: String,
    pub start: u64,
    pub end: u64,
    pub strand: char,
    pub anchors: usize,
    pub query_span_fraction: f64,
    pub features: Vec<(u32, u64)>,
    pub oriented_walk: Vec<syng::SyngWalkStep>,
    haplotype: String,
    /// The part of the region that the copy covers, if its contig ends inside the region
    piece: Option<(u64, u64)>,
    /// Smaller pieces of the same broken allele, on other contigs, scored with this one
    rest: Vec<HaplotypeCandidate>,
    single_similarity: f64,
}

impl HaplotypeCandidate {
    fn parts(&self) -> impl Iterator<Item = &Self> {
        std::iter::once(self).chain(&self.rest)
    }

    /// The pieces in the order of the region
    pub(crate) fn pieces(&self) -> Vec<&Self> {
        let mut pieces: Vec<_> = self.parts().collect();
        pieces.sort_by_key(|c| c.piece);
        pieces
    }

    /// One value per piece, with ';' between the pieces
    fn joined(&self, value: impl Fn(&Self) -> String) -> String {
        self.pieces().into_iter().map(value).collect::<Vec<_>>().join(";")
    }

    #[cfg(test)]
    pub(crate) fn new_for_test(path_name: &str, start: u64, end: u64, strand: char) -> Self {
        Self {
            path_name: path_name.to_string(),
            start,
            end,
            strand,
            anchors: 10,
            query_span_fraction: 1.0,
            features: Vec::new(),
            oriented_walk: Vec::new(),
            haplotype: haplotype_of(path_name),
            piece: None,
            rest: Vec::new(),
            single_similarity: 1.0,
        }
    }
}

struct CandidateFeatures {
    unoriented: Vec<(u32, u64)>,
    oriented_walk: Vec<syng::SyngWalkStep>,
}

#[derive(Debug)]
pub(crate) struct SyngCandidateGroup {
    pub(crate) start: u64,
    pub(crate) end: u64,
    anchors: Vec<syng::Anchor>,
}

/// PanSN `sample#haplotype`, or the whole name without a haplotype number (`sample#U#contig`).
fn haplotype_of(path: &str) -> String {
    let numbered = path.split('#').nth(1).is_some_and(|h| h.parse::<u32>().is_ok());
    sweepga::pansn::extract_pansn_key(path, sweepga::pansn::PanSnLevel::Haplotype)
        .filter(|_| numbered)
        .unwrap_or_else(|| path.to_string())
}

/// Start, end and unique anchors of a hit, and the query position where it begins along the path
pub(crate) type PathHit = (u64, u64, Vec<syng::Anchor>, i64);
pub(crate) type PathHits = BTreeMap<(String, char), Vec<PathHit>>;

/// Query position of an anchor, growing along the path
fn along(a: &syng::Anchor, strand: char) -> i64 {
    if strand == '-' { -(a.query_pos as i64) } else { a.query_pos as i64 }
}

/// Hits per path and strand, keeping only anchors whose node occurs at one
/// position of the query window and at one position of each haplotype
/// (PanSN `sample#haplotype`, or the whole path name without a haplotype
/// number). A syncmer repeated in the window (a repeat element) matches every copy
/// of it anywhere, so it must neither join copies nor stretch the query span. A
/// syncmer at two places of one haplotype (a transposon, a gene-family copy)
/// cannot tell which place is the allele, so it anchors neither: a copy
/// elsewhere that shares only such syncmers with the window loses every
/// anchor, while the allele keeps those of its single-copy sequence. A hit
/// left without anchors stays, because it shows that the path has no hole there.
pub(crate) fn unique_anchor_hits(hits: &[syng::HomologousIntervalWithAnchors]) -> PathHits {
    let haplotypes: Vec<String> = hits.iter().map(|hit| haplotype_of(&hit.genome)).collect();
    let mut sites: FxHashMap<u32, (u64, bool)> = FxHashMap::default();
    let mut places: FxHashMap<(u32, &str), (u64, bool)> = FxHashMap::default();
    for (hit, haplotype) in hits.iter().zip(&haplotypes) {
        for a in &hit.anchors {
            sites
                .entry(a.node_id)
                .and_modify(|site| site.1 &= site.0 == a.query_pos)
                .or_insert((a.query_pos, true));
            places
                .entry((a.node_id, haplotype.as_str()))
                .and_modify(|place| place.1 &= place.0 == a.target_pos)
                .or_insert((a.target_pos, true));
        }
    }
    let mut by_path = PathHits::new();
    for (hit, haplotype) in hits.iter().zip(&haplotypes) {
        let unique: Vec<syng::Anchor> = hit
            .anchors
            .iter()
            .filter(|a| sites[&a.node_id].1 && places[&(a.node_id, haplotype.as_str())].1)
            .copied()
            .collect();
        let first = hit.anchors.iter().map(|a| along(a, hit.strand)).min();
        if let Some(first) = first.filter(|_| hit.end > hit.start) {
            by_path
                .entry((hit.genome.clone(), hit.strand))
                .or_default()
                .push((hit.start, hit.end, unique, first));
        }
    }
    by_path
}

/// Split the hits of one path and strand into copies by collinear chaining.
/// Hit `j` precedes a later hit when the later one starts at most one syncmer
/// (`syncmer_len` bp) after it (tandem copies, so a duplicated haplotype keeps
/// its count), or continues the same alignment after an indel: its first anchor
/// advances the query past `j`'s last anchor, and no hole between them is longer
/// than `max_gap`. Hits without anchors close holes, so a tandem array of any
/// length links its flanks. A shift of the diagonal above `max_gap` needs such an
/// array: when a hit in between begins before the first anchor of the chain, the
/// path starts the region again, and that is another copy.
/// Each hit takes the predecessor whose chain has the most anchors,
/// so a short repeat on the path (a few syncmers present twice) neither ends
/// a copy nor captures its continuation. Copies are the chains with the most
/// anchors, taken greedily; any other hit is a distinct copy (a paralog, a
/// repeat elsewhere, even a nearby one). Each copy becomes its own candidate,
/// and the stitch picks the one continuing the adjacent blocks.
pub(crate) fn spanning_copies(
    mut hits: Vec<PathHit>,
    strand: char,
    max_gap: u64,
    syncmer_len: u64,
) -> Vec<SyngCandidateGroup> {
    hits.sort_by_key(|&(start, end, ..)| (start, end));
    // Per hit with anchors: its run (a longer hole starts a new one), and where the hits since the one before begin
    let (mut run, mut run_end, mut low) = (0, 0, i64::MAX);
    let (mut hits, runs): (Vec<_>, Vec<(usize, i64)>) = hits
        .into_iter()
        .filter_map(|hit| {
            run += usize::from(hit.0 > run_end + max_gap.max(syncmer_len));
            run_end = run_end.max(hit.1);
            low = low.min(hit.3);
            (!hit.2.is_empty()).then(|| (hit, (run, std::mem::replace(&mut low, i64::MAX))))
        })
        .unzip();
    let ends: Vec<_> = hits
        .iter()
        .map(|(_, _, anchors, _)| {
            let first = anchors.iter().min_by_key(|a| (a.target_pos, a.query_pos));
            let last = anchors.iter().max_by_key(|a| (a.target_pos, a.query_pos));
            (first, last)
        })
        .collect();
    let diagonal = |a: &syng::Anchor| a.target_pos as i64 - along(a, strand);
    let precedes = |j: usize, i: usize, restarts: bool| {
        let (start, end) = (hits[i].0, hits[j].1);
        if start <= end.saturating_add(syncmer_len) {
            return true;
        }
        let (Some(first), Some(last)) = (ends[i].0, ends[j].1) else {
            return false;
        };
        along(first, strand) > along(last, strand)
            && (!restarts || diagonal(first).abs_diff(diagonal(last)) <= max_gap)
    };
    let mut origin: Vec<i64> = ends.iter().map(|e| e.0.map_or(i64::MIN, |a| along(a, strand))).collect();
    let mut score = vec![0usize; hits.len()];
    let mut pred: Vec<Option<usize>> = vec![None; hits.len()];
    for i in 0..hits.len() {
        let mut low = i64::MAX;
        for j in (0..i).rev() {
            if runs[j].0 != runs[i].0 {
                break;
            }
            low = low.min(runs[j + 1].1);
            if pred[i].is_none_or(|p| score[j] > score[p]) && precedes(j, i, low < origin[j]) {
                pred[i] = Some(j);
            }
        }
        score[i] = hits[i].2.len() + pred[i].map_or(0, |p| score[p]);
        origin[i] = pred[i].map_or(origin[i], |p| origin[p]);
    }
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by_key(|&i| (std::cmp::Reverse(score[i]), i));
    let mut used = vec![false; hits.len()];
    let mut copies: Vec<SyngCandidateGroup> = Vec::new();
    for tail in order {
        let mut chain = Vec::new();
        let mut at = Some(tail);
        while let Some(i) = at.filter(|&i| !used[i]) {
            used[i] = true;
            chain.push(i);
            at = pred[i];
        }
        let Some(&first) = chain.last() else {
            continue;
        };
        let mut copy = SyngCandidateGroup {
            start: hits[first].0,
            end: hits[first].1,
            anchors: Vec::new(),
        };
        for &i in chain.iter().rev() {
            copy.end = copy.end.max(hits[i].1);
            copy.anchors.append(&mut hits[i].2);
        }
        copies.push(copy);
    }
    copies.sort_by_key(|copy| (copy.start, copy.end));
    for copy in &mut copies {
        copy.anchors.sort_by(|a, b| {
            a.query_pos
                .cmp(&b.query_pos)
                .then(a.target_pos.cmp(&b.target_pos))
        });
        copy.anchors.dedup_by(|a, b| {
            a.query_pos == b.query_pos && a.target_pos == b.target_pos && a.node_id == b.node_id
        });
    }
    copies
}

/// Two contigs that end inside the region and share less than half of the shorter part.
fn is_broken_allele(x: &HaplotypeCandidate, y: &HaplotypeCandidate) -> bool {
    let (Some(a), Some(b)) = (x.piece, y.piece) else {
        return false;
    };
    let shared = a.1.min(b.1).saturating_sub(a.0.max(b.0));
    x.haplotype == y.haplotype && x.path_name != y.path_name && 2 * shared < (a.1 - a.0).min(b.1 - b.0)
}

/// One haplotype fills ploidy slots with one copy: the same candidate twice
/// is a homozygous call, and a tandem duplication is one candidate whose
/// features count both copies, but two different copies of one haplotype would
/// place it at two loci at once.
fn uses_two_copies_of_one_haplotype(candidates: &[HaplotypeCandidate], combination: &[usize]) -> bool {
    combination.iter().enumerate().any(|(i, &a)| {
        combination[..i]
            .iter()
            .any(|&b| b != a && candidates[b].haplotype == candidates[a].haplotype)
    })
}

pub type CosigtResult = genotyping::CombinationScore;

pub struct SyngCosigtQuery<'a> {
    pub target_range: &'a str,
    pub candidate_mode: CandidateMode,
    pub ploidy: usize,
    pub top_n: usize,
    pub candidate_top_k: usize,
    pub max_combinations: u64,
    pub syng_padding: u64,
    pub syng_extension: u64,
    pub min_anchors: usize,
    pub min_span_fraction: f64,
    /// Minimum anchors of a candidate as a fraction of the region's
    /// best-anchored candidate (0 = no minimum).
    pub min_anchor_ratio: f64,
    /// Keep in the cosine the nodes the panel also carries outside the
    /// candidates (by default they are left out).
    pub keep_shared_nodes: bool,
    /// Keep the genotypes tied with the best one also beyond `top_n`: the stitch chooses among them.
    pub keep_ties: bool,
    /// Syncmer node weight in the cosine (as `--node-weight` of the graph backend).
    pub node_weight: GraphNodeWeight,
    /// Edge counts of the read walks (adjacent syncmer pairs), added as features; None = syncmer nodes only.
    pub sample_edges: Option<&'a FxHashMap<(i64, i64), f64>>,
}

#[derive(Debug)]
pub struct SyngCosigtOutput {
    pub region_name: String,
    pub ploidy: usize,
    pub candidates: Vec<HaplotypeCandidate>,
    pub selected_features: Vec<u32>,
    /// Candidate nodes left out because the panel also carries them elsewhere.
    pub shared_nodes_masked: usize,
    /// Node pair of each edge feature, by id from EDGE_ID_BASE
    pub edges: Vec<(i64, i64)>,
    /// Sample counts of the nodes and edges, with edge features
    pub sample_counts: Option<FxHashMap<u32, u64>>,
    /// Weight of each feature in the dot product (None = all 1)
    pub feature_weights: Option<FxHashMap<u32, f64>>,
    pub results: Vec<CosigtResult>,
    /// Reason of the NO_CALL row when `results` is empty
    pub no_call_reason: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GraphFeatureIdMode {
    /// Use numeric GFA segment names when all segment names are positive u32s; otherwise use dense import order.
    Auto,
    /// Assign feature IDs 1..N in S-line import order.
    Dense,
    /// Require every S-line segment name to be a positive u32 and use that as the feature ID.
    SegmentName,
}

impl GraphFeatureIdMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Dense => "dense",
            Self::SegmentName => "segment-name",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GraphContributionModel {
    /// Score raw graph-node traversal counts.
    Raw,
    /// Divide the sample's aligned bases on each node (in a pack without them, its count) by the segment length and count candidate partial traversals by covered-bp / segment-length.
    LengthNormalized,
}

impl GraphContributionModel {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::LengthNormalized => "length-normalized",
        }
    }
}

/// Graph nodes left out of the cosine before scoring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GraphNodeMask {
    /// Score every node.
    None,
    /// Leave out nodes that some candidate path visits more than once (collapsed repeat copies).
    Repeat,
    /// COSIGT's mask: low-complexity nodes (panplexity) and path-coverage outliers.
    Cosigt,
}

impl GraphNodeMask {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Repeat => "repeat",
            Self::Cosigt => "cosigt",
        }
    }
}

/// Weight of each graph node in the cosine, from how many candidate paths carry it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum GraphNodeWeight {
    /// Every node weight 1, as COSIGT.
    None,
    /// Rarity w = ln(H/n), H candidate paths, n carrying the node; values times sqrt(w), so the node counts w (SIFT).
    SqrtIdf,
}

/// Feature ids of edge features (adjacent node pairs) start here, above every node id.
const EDGE_ID_BASE: u32 = 1 << 31;

/// Key of the step pair a then b, the same for its reverse (-b then -a).
fn edge_key(a: i64, b: i64) -> (i64, i64) {
    (a, b).min((-b, -a))
}

/// Edges of a signed walk and how often it crosses each; steps on skipped nodes break the walk.
fn walk_edges(walk: &[i64], skip: &FxHashSet<u32>) -> BTreeMap<(i64, i64), u64> {
    let mut edges = BTreeMap::new();
    for w in walk.windows(2) {
        if !skip.contains(&(w[0].unsigned_abs() as u32)) && !skip.contains(&(w[1].unsigned_abs() as u32)) {
            *edges.entry(edge_key(w[0], w[1])).or_insert(0) += 1;
        }
    }
    edges
}

/// Name of a feature in the reports: a node, or the two nodes of an edge as in a GAF walk.
fn feature_name(id: u32, edges: &[(i64, i64)], node: impl Fn(u32) -> String) -> String {
    let step = |s: i64| format!("{}{}", if s < 0 { '<' } else { '>' }, node(s.unsigned_abs() as u32));
    match id.checked_sub(EDGE_ID_BASE).and_then(|i| edges.get(i as usize)) {
        // From the side that reads a forward edge as `>a>b`
        Some(&(a, b)) => step(-b) + &step(-a),
        None => node(id),
    }
}

/// Edge counts of the reads in a GAF: each pair of adjacent path steps of a record, counted 1, or 1 / the records of
/// the same query name, start and end with `weight_queries` (as `impg project --weight-queries`).
pub fn read_gaf_edges(path: &str, resolve: &dyn Fn(&str) -> io::Result<i64>, weight_queries: bool) -> io::Result<FxHashMap<(i64, i64), f64>> {
    let open = || {
        crate::fasta::open_reads(Path::new(path)).map_err(|e| io::Error::new(e.kind(), format!("GAF '{path}': {e}")))
    };
    // Header lines of vg giraffe GAFs start with '@'
    let skip = |line: &str| line.trim().is_empty() || line.starts_with(['#', '@']);
    let key = |f: &[&str]| format!("{}\t{}\t{}", f[0], f[2], f[3]);
    let mut per_query: FxHashMap<String, u32> = FxHashMap::default();
    if weight_queries {
        for line in open()?.lines() {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() >= 6 && !skip(&line) {
                *per_query.entry(key(&f)).or_insert(0) += 1;
            }
        }
    }
    let (mut edges, mut records, mut unmapped, mut steps) = (FxHashMap::default(), 0u64, 0u64, Vec::new());
    for (no, line) in open()?.lines().enumerate() {
        let line = line?;
        if skip(&line) {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 6 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("{path} line {}: fewer than 6 GAF columns", no + 1)));
        }
        let p = f[5];
        if p == "*" {
            unmapped += 1;
            continue;
        }
        let w = if weight_queries { 1.0 / per_query[&key(&f)] as f64 } else { 1.0 };
        steps.clear();
        let mut i = 0;
        if !p.starts_with(['>', '<']) {
            // Comma-separated walk
            let walk = crate::projection::converter::parse_gaf_walk(p, no + 1);
            for s in walk.map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))? {
                steps.push(if s.orientation == '-' { -1 } else { 1 } * resolve(&s.segment_name)?);
            }
            i = p.len();
        }
        while i < p.len() {
            let sign = if p.as_bytes()[i] == b'>' { 1 } else { -1 };
            let j = p[i + 1..].find(['>', '<']).map_or(p.len(), |k| i + 1 + k);
            steps.push(sign * resolve(&p[i + 1..j])?);
            i = j;
        }
        for s in steps.windows(2) {
            *edges.entry(edge_key(s[0], s[1])).or_insert(0.0) += w;
        }
        records += 1;
    }
    if records == 0 {
        warn!("GAF '{path}' has no mapped records: every edge of the haplotypes counts as one without reads");
    }
    info!("Edge features from {path}: {records} GAF records, {unmapped} unmapped records skipped, {} distinct edges (weight queries: {weight_queries})", edges.len());
    Ok(edges)
}

/// Region-local feature ids of the candidates' edges, in key order from EDGE_ID_BASE.
fn edge_ids(cand_edges: &[BTreeMap<(i64, i64), u64>]) -> BTreeMap<(i64, i64), u32> {
    let keys: BTreeSet<(i64, i64)> = cand_edges.iter().flat_map(|e| e.keys().copied()).collect();
    keys.into_iter().enumerate().map(|(i, k)| (k, EDGE_ID_BASE + i as u32)).collect()
}

pub enum GraphSource<'a> {
    Gfa {
        path: &'a str,
    },
    RenderBundle {
        path: &'a str,
    },
    Query {
        gfa: &'a str,
        description: &'a str,
        build_command: Option<&'a str>,
        default_target_path: Option<&'a str>,
    },
}

pub struct GraphCosigtConfig<'a> {
    pub graph_source: GraphSource<'a>,
    pub method: ScoringMethod,
    /// Pack of the sample, or with `ScoringMethod::ReadPairs` its alignments to the paths of the graph
    pub pack_path: &'a str,
    pub target_path: Option<&'a str>,
    pub pack_feature_space: Option<&'a str>,
    pub pack_graph_id: Option<&'a str>,
    pub feature_id_mode: GraphFeatureIdMode,
    pub contribution_model: GraphContributionModel,
    pub node_mask: GraphNodeMask,
    pub node_weight: GraphNodeWeight,
    /// GAF of the reads on the graph: its adjacent node pairs (edges) are added as features; None = nodes only.
    pub edge_gaf: Option<&'a str>,
    pub emit_report_path: Option<&'a str>,
    pub ploidy: usize,
    pub top_n: usize,
    pub candidate_top_k: usize,
    pub max_combinations: u64,
}

#[derive(Debug, Clone)]
pub struct GraphSegment {
    pub name: String,
    pub feature_id: u32,
    pub length: u64,
    sequence: Option<String>,
}

#[derive(Debug, Clone)]
pub struct GraphPathStep {
    pub segment_index: usize,
    pub feature_id: u32,
    pub orientation: char,
    pub start: u64,
    pub end: u64,
}

#[derive(Debug, Clone)]
pub struct GraphPath {
    pub name: String,
    pub source_record: char,
    /// Start of a W-line walk on its sequence, 0 for a P-line
    pub start: u64,
    pub steps: Vec<GraphPathStep>,
    pub length: u64,
}

#[derive(Debug, Clone)]
pub struct NormalizedGraph {
    pub source_label: String,
    pub source_path: Option<PathBuf>,
    pub build_command: Option<String>,
    pub feature_space: String,
    pub graph_id: String,
    pub requested_feature_id_mode: GraphFeatureIdMode,
    pub effective_feature_id_mode: GraphFeatureIdMode,
    pub segments: Vec<GraphSegment>,
    pub paths: Vec<GraphPath>,
    feature_ids: BTreeSet<u32>,
    feature_to_segment: FxHashMap<u32, usize>,
    path_name_to_index: FxHashMap<String, usize>,
}

#[derive(Debug, Clone)]
pub struct GraphHaplotypeCandidate {
    pub path_name: String,
    pub start: u64,
    pub end: u64,
    pub strand: char,
    pub anchors: usize,
    pub query_span_fraction: f64,
    pub features: Vec<(u32, u64)>,
    pub scoring_features: Vec<(u32, f64)>,
    single_similarity: f64,
}

#[derive(Debug, Clone, Default)]
pub struct GraphPackMetadata {
    pub feature_space: Option<String>,
    pub graph_id: Option<String>,
    pub feature_id_mode: Option<String>,
    pub contribution_model: Option<String>,
    pub weight_queries: Option<String>,
    pub source: Option<String>,
}

#[derive(Debug)]
pub struct GraphCosigtOutput {
    pub region_name: String,
    pub method: ScoringMethod,
    pub target_path: Option<String>,
    pub ploidy: usize,
    pub contribution_model: GraphContributionModel,
    pub node_mask: GraphNodeMask,
    pub masked_nodes: usize,
    pub graph: NormalizedGraph,
    pub candidates: Vec<GraphHaplotypeCandidate>,
    pub selected_features: Vec<u32>,
    pub sample_raw_counts: FxHashMap<u32, u64>,
    pub sample_weights: FxHashMap<u32, f64>,
    /// Sample values times the square root of the node weight, as the score used them (None = `sample_weights`)
    pub scored_weights: Option<FxHashMap<u32, f64>>,
    pub pack_metadata: GraphPackMetadata,
    pub pack_nonzero_nodes: u64,
    pub pack_universe_nodes: Option<u64>,
    pub pack_retained_records: Option<u64>,
    pub pack_syncmer_anchors: Option<u64>,
    /// With `ScoringMethod::ReadPairs`: read pairs, read length, outer distance of the mates
    pub read_pairs: Option<(u64, u64, Option<u64>)>,
    /// Node pair of each edge feature, by id from EDGE_ID_BASE
    pub edges: Vec<(i64, i64)>,
    pub results: Vec<CosigtResult>,
    /// Reason of the NO_CALL row when `results` is empty
    pub no_call_reason: String,
}

fn anchor_span_fraction(
    anchors: &[syng::Anchor],
    region_start: u64,
    region_end: u64,
    syncmer_len: u64,
) -> f64 {
    if anchors.is_empty() || region_end <= region_start {
        return 0.0;
    }
    let anchor_start = anchors
        .iter()
        .map(|a| a.query_pos)
        .min()
        .unwrap_or(region_start);
    let anchor_end = anchors
        .iter()
        .map(|a| a.query_pos.saturating_add(syncmer_len))
        .max()
        .unwrap_or(anchor_start);
    let clipped_start = anchor_start.max(region_start);
    let clipped_end = anchor_end.min(region_end);
    if clipped_end <= clipped_start {
        return 0.0;
    }
    (clipped_end - clipped_start) as f64 / (region_end - region_start) as f64
}

/// Query extent covered by the window's unique syncmers (the anchors that
/// survive `unique_anchor_hits`), clipped to the window. No copy can show
/// anchors outside it, so spans are measured against it: in a tandem array
/// most syncmers repeat inside the window and only its flanks carry unique
/// anchors, which would otherwise leave even the window's own path short of
/// any span threshold. Without unique anchors the extent is the window.
fn unique_anchor_extent(
    by_path: &PathHits,
    region_start: u64,
    region_end: u64,
    syncmer_len: u64,
) -> (u64, u64) {
    let positions = by_path
        .values()
        .flatten()
        .flat_map(|(_, _, anchors, _)| anchors.iter().map(|a| a.query_pos));
    let (lo, hi) = positions.fold((u64::MAX, 0), |(lo, hi), p| (lo.min(p), hi.max(p)));
    if lo == u64::MAX {
        return (region_start, region_end);
    }
    let (start, end) = (
        lo.max(region_start),
        hi.saturating_add(syncmer_len).min(region_end),
    );
    if end <= start {
        (region_start, region_end)
    } else {
        (start, end)
    }
}

/// Keep the candidates with at least `min_ratio` times the anchors of the
/// best-anchored one, and with `paralogs` = false also at least half of the
/// anchors of the best copy of their haplotype: a copy that shares a small
/// fraction of the best copy's anchors is a paralog or a repeat reaching
/// across the region, not an allele. The pieces of a broken allele, also those
/// that the other filters dropped (`cut`), become one candidate, the largest one,
/// if together they cover `min_span` of the region. Else they stay in `cut`.
fn retain_anchor_ratio(
    candidates: &mut Vec<HaplotypeCandidate>,
    cut: &mut Vec<HaplotypeCandidate>,
    min_anchors: usize,
    min_span: f64,
    min_ratio: f64,
    paralogs: bool,
) {
    let mut best: FxHashMap<String, usize> = FxHashMap::default();
    for (i, c) in candidates.iter().enumerate() {
        let own = best.entry(c.haplotype.clone()).or_insert(i);
        if c.anchors > candidates[*own].anchors {
            *own = i;
        }
    }
    let top = candidates.iter().map(|c| c.anchors).max().unwrap_or(0);
    let least = (min_ratio * top as f64).max(min_anchors as f64);
    let mut keep = Vec::with_capacity(candidates.len());
    for c in candidates.iter() {
        let own = &candidates[best[&c.haplotype]];
        let broken = is_broken_allele(c, own);
        if broken {
            cut.push(c.clone());
        }
        keep.push(!broken && c.anchors as f64 >= least && (paralogs || 2 * c.anchors >= own.anchors));
    }
    let own_best = keep.len();
    cut.sort_by_key(|c| std::cmp::Reverse(c.anchors));
    for c in cut.drain(..) {
        match best.get(&c.haplotype) {
            None => {
                best.insert(c.haplotype.clone(), candidates.len());
                candidates.push(c);
            }
            Some(&own) if is_broken_allele(&c, &candidates[own]) => {
                let own = &mut candidates[own];
                own.features.extend(&c.features);
                own.features.sort_unstable();
                own.features.dedup_by(|b, a| a.0 == b.0 && { a.1 += b.1; true });
                own.rest.push(c);
            }
            _ => {}
        }
    }
    keep.extend(candidates[own_best..].iter().map(|c| {
        c.parts().map(|p| p.anchors).sum::<usize>() as f64 >= least
            && c.parts().map(|p| p.query_span_fraction).sum::<f64>() >= min_span
    }));
    for (i, c) in std::mem::take(candidates).into_iter().enumerate() {
        if keep[i] {
            candidates.push(c);
        } else if i >= own_best {
            cut.push(c);
        }
    }
}

/// Candidate nodes that the panel also carries outside the candidates. A
/// sample's reads on such a node come from every copy in its genome, while the
/// candidate vectors count only the copies in this window, so a repeat shared
/// with other loci (a transposon, a subtelomeric element) lets any candidate
/// containing it explain reads from the whole genome. `gbwt_occurrences`
/// gives a node's occurrences in the GBWT, which holds every panel path in
/// both orientations, so twice its occurrences in the panel; the copies
/// inside the candidates, and inside the pieces of broken alleles (`cut`), are
/// counted once per path position.
fn nodes_outside_candidates(
    candidates: &[HaplotypeCandidate],
    cut: &[HaplotypeCandidate],
    gbwt_occurrences: impl Fn(u32) -> io::Result<u32>,
) -> io::Result<FxHashSet<u32>> {
    let mut inside: FxHashMap<u32, FxHashSet<(&str, u64)>> = FxHashMap::default();
    for c in candidates.iter().chain(cut).flat_map(HaplotypeCandidate::parts) {
        for step in &c.oriented_walk {
            inside
                .entry(step.signed_node.unsigned_abs())
                .or_default()
                .insert((c.path_name.as_str(), step.bp_pos));
        }
    }
    let mut shared = FxHashSet::default();
    for (node, copies) in inside {
        if gbwt_occurrences(node)? as usize > 2 * copies.len() {
            shared.insert(node);
        }
    }
    Ok(shared)
}

fn syng_candidate_features(
    syng_index: &syng::SyngIndex,
    path_name: &str,
    start: u64,
    end: u64,
) -> io::Result<CandidateFeatures> {
    let path_idx = syng_index
        .name_map
        .name_to_path
        .get(path_name)
        .copied()
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "candidate path '{}' is missing from syng name map",
                    path_name
                ),
            )
        })? as usize;
    let mut counts: FxHashMap<u32, u64> = FxHashMap::default();
    let mut oriented_walk = Vec::new();
    for (signed_node, bp_pos) in syng_index.walk_path_range(path_idx, start, end)? {
        *counts.entry(signed_node.unsigned_abs()).or_insert(0) += 1;
        oriented_walk.push(syng::SyngWalkStep {
            signed_node,
            bp_pos,
        });
    }
    let mut unoriented: Vec<(u32, u64)> = counts.into_iter().collect();
    unoriented.sort_unstable_by_key(|&(feature_id, _)| feature_id);
    Ok(CandidateFeatures {
        unoriented,
        oriented_walk,
    })
}

#[allow(clippy::too_many_arguments)]
fn collect_syng_candidates(
    syng_index: &syng::SyngIndex,
    target_name: &str,
    region_start: u64,
    region_end: u64,
    padding: u64,
    extension: u64,
    mode: CandidateMode,
    min_anchors: usize,
    min_span_fraction: f64,
    min_anchor_ratio: f64,
) -> io::Result<(Vec<HaplotypeCandidate>, Vec<HaplotypeCandidate>)> {
    let syncmer_len = syng_index.syncmer_length_bp() as u64;
    let hits = syng_index.query_region_with_anchors_ext(
        target_name,
        region_start,
        region_end,
        padding,
        extension,
    )?;
    let mut candidates = Vec::new();
    let mut cut = Vec::new();
    let (mut copies, mut few_anchors, mut short_span) = (0, 0, 0);

    match mode {
        CandidateMode::Overlapping => {
            for hit in hits {
                copies += 1;
                if hit.anchors.len() < min_anchors || hit.end <= hit.start {
                    few_anchors += 1;
                    continue;
                }
                let query_span_fraction =
                    anchor_span_fraction(&hit.anchors, region_start, region_end, syncmer_len);
                let features =
                    syng_candidate_features(syng_index, &hit.genome, hit.start, hit.end)?;
                if features.unoriented.is_empty() {
                    continue;
                }
                candidates.push(HaplotypeCandidate {
                    haplotype: haplotype_of(&hit.genome),
                    piece: None,
                    rest: Vec::new(),
                    path_name: hit.genome,
                    start: hit.start,
                    end: hit.end,
                    strand: hit.strand,
                    anchors: hit.anchors.len(),
                    query_span_fraction,
                    features: features.unoriented,
                    oriented_walk: features.oriented_walk,
                    single_similarity: 0.0,
                });
            }
        }
        CandidateMode::Spanning => {
            let by_path = unique_anchor_hits(&hits);
            let (reach_start, reach_end) =
                unique_anchor_extent(&by_path, region_start, region_end, syncmer_len);
            let names = &syng_index.name_map;

            for ((path_name, strand), path_hits) in by_path {
                let path_length = names.path_to_length[names.name_to_path[&path_name] as usize];
                for group in spanning_copies(path_hits, strand, region_end - region_start, syncmer_len) {
                    copies += 1;
                    let query_span_fraction =
                        anchor_span_fraction(&group.anchors, reach_start, reach_end, syncmer_len);
                    // The contig ends inside the region when it has no room for the bases that the copy lacks
                    let part = (group.anchors[0].query_pos, group.anchors[group.anchors.len() - 1].query_pos + syncmer_len);
                    let (left, right) = (part.0.saturating_sub(region_start), region_end.saturating_sub(part.1));
                    let (before, after) = if strand == '-' { (right, left) } else { (left, right) };
                    let room = path_length.saturating_sub(group.end);
                    // Bases that the contig has inside the region without anchors: a repeat near a contig end leaves many
                    let lacks = before.min(group.start) + after.min(room);
                    let piece = ((group.start < before || room < after) && lacks <= group.end - group.start).then_some(part);
                    let few = group.anchors.len() < min_anchors;
                    let short = !few && query_span_fraction < min_span_fraction;
                    few_anchors += usize::from(few);
                    short_span += usize::from(short);
                    if (few || short) && piece.is_none() {
                        continue;
                    }
                    let features =
                        syng_candidate_features(syng_index, &path_name, group.start, group.end)?;
                    if features.unoriented.is_empty() {
                        continue;
                    }
                    let copy = HaplotypeCandidate {
                        haplotype: haplotype_of(&path_name),
                        piece,
                        rest: Vec::new(),
                        path_name: path_name.clone(),
                        start: group.start,
                        end: group.end,
                        strand,
                        anchors: group.anchors.len(),
                        query_span_fraction,
                        features: features.unoriented,
                        oriented_walk: features.oriented_walk,
                        single_similarity: 0.0,
                    };
                    if few || short { cut.push(copy) } else { candidates.push(copy) }
                }
            }
        }
    }

    let found = format!("{copies} copies with anchors, {few_anchors} below --min-anchors, {short_span} below --min-span-fraction");
    if candidates.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("no syng genotype candidates were found for the requested range ({found})"),
        ));
    }
    let before = candidates.len();
    retain_anchor_ratio(&mut candidates, &mut cut, min_anchors, min_span_fraction, min_anchor_ratio, mode == CandidateMode::Overlapping);
    info!(
        "{target_name}:{region_start}-{region_end}: {found}, {before} pass, {} candidates after --min-anchor-ratio, half of the best copy of the haplotype, and pieces of broken alleles",
        candidates.len()
    );

    candidates.sort_by(|a, b| {
        a.path_name
            .cmp(&b.path_name)
            .then(a.strand.cmp(&b.strand))
            .then(a.start.cmp(&b.start))
            .then(a.end.cmp(&b.end))
    });
    Ok((candidates, cut))
}

pub(crate) trait CosigtCandidate {
    type Weight: Copy;
    fn path_name(&self) -> &str;
    fn start(&self) -> u64;
    fn end(&self) -> u64;
    fn strand(&self) -> char;
    fn anchors(&self) -> usize;
    fn query_span_fraction(&self) -> f64;
    /// Path, called sequence, anchors and span fraction, with ';' between the contigs of a broken allele
    fn columns(&self) -> [String; 4] {
        let region = format_candidate_region_parts(self.path_name(), self.start(), self.end(), self.strand());
        [self.path_name().to_string(), region, self.anchors().to_string(), format!("{:.6}", self.query_span_fraction())]
    }
    fn raw_features(&self) -> &[(u32, u64)];
    fn scoring_features(&self) -> &[(u32, Self::Weight)];
    fn single_similarity(&self) -> f64;
    fn set_single_similarity(&mut self, value: f64);
}

impl CosigtCandidate for HaplotypeCandidate {
    type Weight = u64;
    fn columns(&self) -> [String; 4] {
        [
            self.joined(|c| c.path_name.clone()),
            self.joined(|c| format_candidate_region_parts(&c.path_name, c.start, c.end, c.strand)),
            self.joined(|c| c.anchors.to_string()),
            self.joined(|c| format!("{:.6}", c.query_span_fraction)),
        ]
    }
    fn path_name(&self) -> &str {
        &self.path_name
    }
    fn start(&self) -> u64 {
        self.start
    }
    fn end(&self) -> u64 {
        self.end
    }
    fn strand(&self) -> char {
        self.strand
    }
    fn anchors(&self) -> usize {
        self.anchors
    }
    fn query_span_fraction(&self) -> f64 {
        self.query_span_fraction
    }
    fn raw_features(&self) -> &[(u32, u64)] {
        &self.features
    }
    fn scoring_features(&self) -> &[(u32, u64)] {
        &self.features
    }
    fn single_similarity(&self) -> f64 {
        self.single_similarity
    }
    fn set_single_similarity(&mut self, value: f64) {
        self.single_similarity = value;
    }
}

impl CosigtCandidate for GraphHaplotypeCandidate {
    type Weight = f64;
    fn path_name(&self) -> &str {
        &self.path_name
    }
    fn start(&self) -> u64 {
        self.start
    }
    fn end(&self) -> u64 {
        self.end
    }
    fn strand(&self) -> char {
        self.strand
    }
    fn anchors(&self) -> usize {
        self.anchors
    }
    fn query_span_fraction(&self) -> f64 {
        self.query_span_fraction
    }
    fn raw_features(&self) -> &[(u32, u64)] {
        &self.features
    }
    fn scoring_features(&self) -> &[(u32, f64)] {
        &self.scoring_features
    }
    fn single_similarity(&self) -> f64 {
        self.single_similarity
    }
    fn set_single_similarity(&mut self, value: f64) {
        self.single_similarity = value;
    }
}

fn rank_candidates_with<C: CosigtCandidate>(
    candidates: &mut Vec<C>,
    candidate_top_k: usize,
    top_n: usize,
    feature_universe_fn: impl Fn(&[C]) -> Vec<u32>,
    sample_norm_sq_fn: impl Fn(&[u32]) -> f64,
    single_cosine_fn: impl Fn(&[(u32, C::Weight)], f64) -> io::Result<f64>,
    combo_search_fn: impl Fn(&[&[(u32, C::Weight)]], f64) -> io::Result<Vec<CosigtResult>>,
) -> io::Result<(Vec<CosigtResult>, Vec<u32>)> {
    let all_locus_features = feature_universe_fn(candidates);
    let all_sample_norm_sq = sample_norm_sq_fn(&all_locus_features);
    for candidate in candidates.iter_mut() {
        let sim = single_cosine_fn(candidate.scoring_features(), all_sample_norm_sq)
            .map_err(|e| {
                let name = candidate.path_name();
                io::Error::new(e.kind(), format!("candidate {name}: {e}"))
            })?;
        candidate.set_single_similarity(sim);
    }
    candidates.sort_by(|a, b| {
        b.single_similarity()
            .total_cmp(&a.single_similarity())
            .then(b.anchors().cmp(&a.anchors()))
            .then(a.path_name().cmp(b.path_name()))
            .then(a.start().cmp(&b.start()))
    });
    if candidate_top_k > 0 && candidates.len() > candidate_top_k {
        candidates.truncate(candidate_top_k);
    }

    let selected_features = feature_universe_fn(candidates);
    let sample_norm_sq = sample_norm_sq_fn(&selected_features);
    // Zero sample coverage: no results (a no-call)
    if sample_norm_sq == 0.0 {
        return Ok((Vec::new(), selected_features));
    }

    let candidate_features: Vec<&[(u32, C::Weight)]> = candidates
        .iter()
        .map(CosigtCandidate::scoring_features)
        .collect();
    let mut results = combo_search_fn(&candidate_features, sample_norm_sq)?;
    results.truncate(top_n);
    Ok((results, selected_features))
}

fn rank_cosigt(
    candidates: &mut Vec<HaplotypeCandidate>,
    sample_counts: &FxHashMap<u32, u64>,
    query: &SyngCosigtQuery<'_>,
) -> io::Result<(Vec<CosigtResult>, Vec<u32>)> {
    rank_candidates_with(
        candidates,
        query.candidate_top_k,
        usize::MAX,
        |cands| genotyping::feature_universe(cands.iter().map(CosigtCandidate::scoring_features)),
        |features| genotyping::sample_norm_sq_for_features(sample_counts, features),
        |features, norm_sq| genotyping::cosine_for_feature_counts(features, sample_counts, norm_sq),
        |cand_features, norm_sq| {
            genotyping::run_cosine_combination_search(
                cand_features,
                sample_counts,
                norm_sq,
                query.ploidy,
                query.max_combinations,
            )
        },
    )
}

pub(crate) fn format_candidate_region_parts(
    path_name: &str,
    start: u64,
    end: u64,
    strand: char,
) -> String {
    format!("{path_name}:{start}-{end}({strand})")
}

pub(crate) fn format_combination_columns<C: CosigtCandidate>(
    candidates: &[C],
    combination: &[usize],
) -> (String, String, String, String) {
    let columns: Vec<_> = combination.iter().map(|&idx| candidates[idx].columns()).collect();
    let [haplotypes, regions, anchors, spans] =
        [0, 1, 2, 3].map(|k| columns.iter().map(|c| c[k].as_str()).collect::<Vec<_>>().join(","));
    (haplotypes, regions, anchors, spans)
}

/// Columns of the call table of `impg genotype`, the same for a SYNG index and a GFA.
const CALL_COLUMNS: &str = "#rank\tpartition\tchrom\tstart\tend\tmethod\tploidy\tsimilarity\tqv\thaplotypes\tregions\tcandidate_anchors\tcandidate_span_fractions\tstatus";

/// First lines of the call table, then the `input` lines that only a SYNG index or a GFA has.
pub(crate) fn write_call_header<W: Write>(
    out: &mut W,
    method: ScoringMethod,
    feature_space: &str,
    targets: usize,
    ploidy: usize,
    input: &[(&str, String)],
) -> io::Result<()> {
    writeln!(out, "#impg genotype")?;
    let backend = if method == ScoringMethod::ReadPairs { genotyping::EvidenceBackend::HaplotypeAlignment } else { genotyping::EvidenceBackend::Pack };
    writeln!(out, "#evidence_backend\t{}", backend.as_str())?;
    writeln!(out, "#score\t{}", method.as_str())?;
    writeln!(out, "#feature_space\t{feature_space}")?;
    writeln!(out, "#targets\t{targets}")?;
    writeln!(out, "#ploidy\t{ploidy}")?;
    for (key, value) in input {
        writeln!(out, "#{key}\t{value}")?;
    }
    writeln!(out, "{CALL_COLUMNS}")
}

/// Rows of one region, whose partition, chrom, start and end are in `region`.
pub(crate) fn write_call_rows<W: Write, C: CosigtCandidate>(
    out: &mut W,
    method: ScoringMethod,
    region: &str,
    ploidy: usize,
    candidates: &[C],
    results: &[CosigtResult],
) -> io::Result<()> {
    let method = method.as_str();
    for (rank, result) in results.iter().enumerate() {
        let (haplotypes, regions, anchors, spans) =
            format_combination_columns(candidates, &result.combination);
        writeln!(
            out,
            "{}\t{region}\t{method}\t{ploidy}\t{:.9}\t{:.3}\t{haplotypes}\t{regions}\t{anchors}\t{spans}\tPASS",
            rank + 1,
            result.similarity,
            result.qv,
        )?;
    }
    Ok(())
}

const ZERO_COVERAGE: &str = "sample pack has zero coverage over candidate graph features";

/// NO_CALL reason when no scored node has reads, `masked` nodes have reads but `mask` hides them.
fn no_coverage_reason(masked: usize, mask: &str) -> String {
    match masked {
        0 => ZERO_COVERAGE.to_string(),
        _ => format!("the sample has reads only on masked nodes, {masked} of them ({mask})"),
    }
}

pub(crate) fn write_no_call_row<W: Write>(
    out: &mut W,
    method: ScoringMethod,
    region: &str,
    ploidy: usize,
    reason: &str,
) -> io::Result<()> {
    let method = method.as_str();
    writeln!(
        out,
        "1\t{region}\t{method}\t{ploidy}\t0.000000000\t0.000\t.\t.\t.\t.\tNO_CALL:{reason}"
    )
}

/// `result_scores` rows of the evidence reports.
fn write_report_result_rows<W: Write, C: CosigtCandidate>(
    out: &mut W,
    ploidy: usize,
    candidates: &[C],
    results: &[CosigtResult],
    no_call_reason: &str,
) -> io::Result<()> {
    if results.is_empty() {
        writeln!(out, "#no_call\t{no_call_reason}")?;
        let method = ScoringMethod::Cos.as_str();
        writeln!(out, "1\t{method}\t{ploidy}\tNA\tNA\tNA\t0.000000\tNA\t.\t.\t.\t.\t.")?;
    }
    for (rank, genotype_result) in results.iter().enumerate() {
        let (haplotypes, regions, anchors, spans) =
            format_combination_columns(candidates, &genotype_result.combination);
        let candidate_indices: Vec<String> = genotype_result
            .combination
            .iter()
            .map(|idx| idx.to_string())
            .collect();
        writeln!(
            out,
            "{}\t{}\t{}\t{:.9}\t{:.3}\t{:.3}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
            rank + 1,
            ScoringMethod::Cos.as_str(),
            ploidy,
            genotype_result.similarity,
            genotype_result.qv,
            genotype_result.dot,
            genotype_result.sample_norm,
            genotype_result.genotype_norm,
            candidate_indices.join(","),
            haplotypes,
            regions,
            anchors,
            spans,
        )?;
    }
    Ok(())
}

fn candidate_count_for_feature<C: CosigtCandidate>(candidate: &C, node_id: u32) -> u64 {
    candidate
        .raw_features()
        .binary_search_by_key(&node_id, |&(feature_id, _)| feature_id)
        .map(|idx| candidate.raw_features()[idx].1)
        .unwrap_or(0)
}

fn feature_count_stats(features: &[(u32, u64)]) -> (u64, usize, u64, u64) {
    let mut total_mass = 0u64;
    let mut repeated_nodes = 0usize;
    let mut repeated_extra_count = 0u64;
    let mut max_node_count = 0u64;
    for &(_, count) in features {
        total_mass += count;
        if count > 1 {
            repeated_nodes += 1;
            repeated_extra_count += count - 1;
        }
        max_node_count = max_node_count.max(count);
    }
    (
        total_mass,
        repeated_nodes,
        repeated_extra_count,
        max_node_count,
    )
}

fn candidate_sample_overlap(
    candidate: &HaplotypeCandidate,
    sample_counts: &FxHashMap<u32, u64>,
    weight: impl Fn(u32) -> f64,
) -> (usize, u64, f64) {
    let mut overlap_unique_nodes = 0usize;
    let mut overlap_sample_count_mass = 0u64;
    let mut dot = 0.0;
    for &(node_id, candidate_count) in &candidate.features {
        let sample_count = sample_counts.get(&node_id).copied().unwrap_or(0);
        if sample_count > 0 {
            overlap_unique_nodes += 1;
            overlap_sample_count_mass += sample_count;
            dot += sample_count as f64 * candidate_count as f64 * weight(node_id);
        }
    }
    (overlap_unique_nodes, overlap_sample_count_mass, dot)
}

fn format_optional_u64(value: Option<u64>) -> String {
    value
        .map(|value| value.to_string())
        .unwrap_or_else(|| "NA".to_string())
}

fn write_report_kv<W: Write>(
    out: &mut W,
    key: &str,
    value: impl std::fmt::Display,
) -> io::Result<()> {
    writeln!(out, "{key}\t{value}")
}

pub fn write_syng_cosigt_report<W: Write>(
    out: &mut W,
    syng_prefix: &str,
    pack_path: &str,
    config: &SyngCosigtQuery<'_>,
    coverage: &pack::Coverage,
    result: &SyngCosigtOutput,
) -> io::Result<()> {
    let counts = result.sample_counts.as_ref().unwrap_or(&coverage.counts);
    let weight = |id: u32| result.feature_weights.as_ref().map_or(1.0, |w| w[&id]);
    let results = &result.results[..result.results.len().min(config.top_n)];
    let name = |id: u32| feature_name(id, &result.edges, |node| node.to_string());
    writeln!(out, "#impg genotype report")?;
    writeln!(out, "#format\tsectioned-tsv-v1")?;

    writeln!(out, "#section\tinput_metadata")?;
    writeln!(out, "key\tvalue")?;
    write_report_kv(out, "syng_prefix", syng_prefix)?;
    write_report_kv(out, "pack_path", pack_path)?;
    write_report_kv(out, "target_range", config.target_range)?;
    write_report_kv(out, "resolved_region", &result.region_name)?;
    write_report_kv(out, "feature_space", FeatureSpace::SyngSyncmerNode.as_str())?;
    write_report_kv(out, "method", ScoringMethod::Cos.as_str())?;
    write_report_kv(out, "metric", ScoringMethod::Cos.metric_str())?;
    write_report_kv(
        out,
        "candidate_mode",
        format!("{:?}", config.candidate_mode),
    )?;
    write_report_kv(out, "ploidy", config.ploidy)?;
    write_report_kv(out, "top_n", config.top_n)?;
    write_report_kv(out, "candidate_top_k", config.candidate_top_k)?;
    write_report_kv(out, "max_combinations", config.max_combinations)?;
    write_report_kv(out, "syng_padding", config.syng_padding)?;
    write_report_kv(out, "syng_extension", config.syng_extension)?;
    write_report_kv(out, "min_anchors", config.min_anchors)?;
    write_report_kv(
        out,
        "min_span_fraction",
        format!("{:.6}", config.min_span_fraction),
    )?;
    write_report_kv(
        out,
        "min_anchor_ratio",
        format!("{:.6}", config.min_anchor_ratio),
    )?;
    write_report_kv(out, "shared_nodes_masked", result.shared_nodes_masked)?;
    write_report_kv(out, "pack_nonzero_nodes", coverage.nonzero_nodes)?;
    write_report_kv(
        out,
        "pack_universe_nodes",
        format_optional_u64(coverage.universe_nodes),
    )?;
    write_report_kv(
        out,
        "pack_retained_records",
        format_optional_u64(coverage.retained_records),
    )?;
    write_report_kv(
        out,
        "pack_syncmer_anchors",
        format_optional_u64(coverage.syncmer_anchors),
    )?;
    write_report_kv(
        out,
        "sample_pack_counting_semantics",
        "distinct_nodes_per_read",
    )?;
    write_report_kv(
        out,
        "sample_pack_counting_detail",
        "impg map pack counts each distinct syng node at most once per retained read; repeated node occurrences in one read do not increase that node count",
    )?;

    let sample_locus_count_mass: u64 = result
        .selected_features
        .iter()
        .map(|node_id| counts.get(node_id).copied().unwrap_or(0))
        .sum();
    let sample_locus_overlap_features = result
        .selected_features
        .iter()
        .filter(|node_id| counts.get(node_id).copied().unwrap_or(0) > 0)
        .count();
    let sample_norm_sq: f64 = result
        .selected_features
        .iter()
        .map(|&id| weight(id) * (counts.get(&id).copied().unwrap_or(0) as f64).powi(2))
        .sum();
    writeln!(out, "#section\tpack_evidence_summary")?;
    writeln!(out, "metric\tvalue")?;
    write_report_kv(out, "pack_nonzero_nodes", coverage.nonzero_nodes)?;
    write_report_kv(
        out,
        "pack_universe_nodes",
        format_optional_u64(coverage.universe_nodes),
    )?;
    write_report_kv(
        out,
        "pack_retained_records",
        format_optional_u64(coverage.retained_records),
    )?;
    write_report_kv(
        out,
        "pack_syncmer_anchors",
        format_optional_u64(coverage.syncmer_anchors),
    )?;
    write_report_kv(
        out,
        "selected_locus_features",
        result.selected_features.len(),
    )?;
    write_report_kv(
        out,
        "locus_feature_overlap_nonzero_nodes",
        sample_locus_overlap_features,
    )?;
    write_report_kv(
        out,
        "locus_feature_overlap_sample_count_mass",
        sample_locus_count_mass,
    )?;
    write_report_kv(
        out,
        "sample_norm_over_selected_locus_features",
        format!("{:.6}", sample_norm_sq.sqrt()),
    )?;

    writeln!(out, "#section\tsample_locus_features")?;
    writeln!(out, "node_id\tsample_count")?;
    for &node_id in &result.selected_features {
        writeln!(
            out,
            "{}\t{}",
            name(node_id),
            counts.get(&node_id).copied().unwrap_or(0)
        )?;
    }

    writeln!(out, "#section\tcandidates")?;
    writeln!(
        out,
        "candidate_index\tpath\tinterval\tstart\tend\tstrand\tanchors\tspan_fraction\tfeature_count\ttotal_candidate_node_count_mass\tunique_nodes\trepeated_nodes\trepeated_extra_count\tmax_node_count\tsingle_haplotype_cosine\tsample_overlap_unique_nodes\tsample_overlap_sample_count_mass\tsample_overlap_dot_contribution"
    )?;
    for (idx, candidate) in result.candidates.iter().enumerate() {
        let (total_mass, repeated_nodes, repeated_extra_count, max_node_count) =
            feature_count_stats(&candidate.features);
        let (overlap_unique_nodes, overlap_sample_count_mass, overlap_dot) =
            candidate_sample_overlap(candidate, counts, weight);
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9}\t{}\t{}\t{:.3}",
            idx,
            candidate.joined(|c| c.path_name.clone()),
            candidate.joined(|c| format!("{}:{}-{}", c.path_name, c.start, c.end)),
            candidate.joined(|c| c.start.to_string()),
            candidate.joined(|c| c.end.to_string()),
            candidate.joined(|c| c.strand.to_string()),
            candidate.joined(|c| c.anchors.to_string()),
            candidate.joined(|c| format!("{:.6}", c.query_span_fraction)),
            candidate.features.len(),
            total_mass,
            candidate.features.len(),
            repeated_nodes,
            repeated_extra_count,
            max_node_count,
            candidate.single_similarity,
            overlap_unique_nodes,
            overlap_sample_count_mass,
            overlap_dot,
        )?;
    }

    writeln!(out, "#section\tcandidate_features")?;
    writeln!(
        out,
        "candidate_index\tpath\tnode_id\tsample_count\tcandidate_count\tdot_contribution"
    )?;
    for (idx, candidate) in result.candidates.iter().enumerate() {
        let path = candidate.joined(|c| c.path_name.clone());
        for &(node_id, candidate_count) in &candidate.features {
            let sample_count = counts.get(&node_id).copied().unwrap_or(0);
            let dot_contribution = sample_count as f64 * candidate_count as f64 * weight(node_id);
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{:.9}",
                idx, path, name(node_id), sample_count, candidate_count, dot_contribution,
            )?;
        }
    }

    writeln!(out, "#section\tresult_scores")?;
    writeln!(
        out,
        "rank\tmethod\tploidy\tsimilarity\tqv\tdot\tsample_norm\tgenotype_norm\tcandidate_indices\thaplotypes\tregions\tcandidate_anchors\tcandidate_span_fractions"
    )?;
    write_report_result_rows(out, result.ploidy, &result.candidates, results, &result.no_call_reason)?;

    writeln!(out, "#section\tresult_features")?;
    writeln!(
        out,
        "rank\tnode_id\tsample_count\tcandidate_counts\tgenotype_count\tdot_contribution"
    )?;
    for (rank, genotype_result) in results.iter().enumerate() {
        let mut genotype_counts = BTreeMap::new();
        for &candidate_idx in &genotype_result.combination {
            for &(node_id, count) in &result.candidates[candidate_idx].features {
                *genotype_counts.entry(node_id).or_insert(0u64) += count;
            }
        }
        for (node_id, genotype_count) in genotype_counts {
            let sample_count = counts.get(&node_id).copied().unwrap_or(0);
            let candidate_counts: Vec<String> = genotype_result
                .combination
                .iter()
                .map(|&candidate_idx| {
                    candidate_count_for_feature(&result.candidates[candidate_idx], node_id)
                        .to_string()
                })
                .collect();
            let dot_contribution = sample_count as f64 * genotype_count as f64 * weight(node_id);
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{:.9}",
                rank + 1,
                name(node_id),
                sample_count,
                candidate_counts.join(","),
                genotype_count,
                dot_contribution,
            )?;
        }
    }

    Ok(())
}

/// Errors for option values that no region can use.
pub(crate) fn check_scoring_options(
    ploidy: usize,
    top_n: usize,
    min_span_fraction: f64,
    min_anchor_ratio: f64,
) -> io::Result<()> {
    let invalid = |message: &str| Err(io::Error::new(io::ErrorKind::InvalidInput, message));
    if ploidy == 0 {
        return invalid("--ploidy must be greater than 0");
    }
    if top_n == 0 {
        return invalid("--top-n must be greater than 0");
    }
    if !(0.0..=1.0).contains(&min_span_fraction) {
        return invalid("--min-span-fraction must be between 0 and 1");
    }
    if !(0.0..=1.0).contains(&min_anchor_ratio) {
        return invalid("--min-anchor-ratio must be between 0 and 1");
    }
    Ok(())
}

/// Candidates to combine: with --candidate-top-k 0 as many as --max-combinations allows.
fn fit_top_k(top_k: usize, candidates: usize, ploidy: usize, max_combinations: u64, region: &str) -> usize {
    let fits = |k: usize| (1..=ploidy).fold(1.0, |n, i| n * (k + ploidy - i) as f64 / i as f64) <= max_combinations as f64;
    if top_k > 0 || fits(candidates) {
        return top_k;
    }
    let k = (1..candidates).rev().find(|&k| fits(k)).unwrap_or(1);
    warn!("{region}: {candidates} candidates make more than --max-combinations ({max_combinations}) genotypes, only the {k} most similar candidates are combined");
    k
}

pub fn compute_syng_cosigt(
    syng_index: &syng::SyngIndex,
    coverage: &pack::Coverage,
    query: &SyngCosigtQuery<'_>,
) -> io::Result<SyngCosigtOutput> {
    let (target_name, (range_start, range_end), region_name) =
        partition::parse_target_range(query.target_range)?;
    if range_start < 0 || range_end <= range_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "target range must be non-empty with non-negative coordinates: {}",
                query.target_range
            ),
        ));
    }
    let region_start = range_start as u64;
    let region_end = range_end as u64;

    let (mut candidates, cut) = collect_syng_candidates(
        syng_index,
        &target_name,
        region_start,
        region_end,
        query.syng_padding,
        query.syng_extension,
        query.candidate_mode,
        query.min_anchors,
        query.min_span_fraction,
        query.min_anchor_ratio,
    )?;
    let query = &SyngCosigtQuery {
        candidate_top_k: fit_top_k(query.candidate_top_k, candidates.len(), query.ploidy, query.max_combinations, &region_name),
        ..*query
    };
    let shared = if !query.keep_shared_nodes {
        nodes_outside_candidates(&candidates, &cut, |node| {
            syng_index.syncmer_node_occurrence_count(node)
        })?
    } else {
        FxHashSet::default()
    };
    if !shared.is_empty() {
        for c in &mut candidates {
            c.features.retain(|(node, _)| !shared.contains(node));
        }
        if candidates.iter().all(|c| c.features.is_empty()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "every syncmer node of the candidates also occurs elsewhere in the panel",
            ));
        }
    }

    // Edge features: adjacent syncmer pairs of each candidate walk, sample side from the read walks
    let mut local_counts: Option<FxHashMap<u32, u64>> = None;
    let mut edges = Vec::new();
    if let Some(sample_edges) = query.sample_edges {
        if let Some(n) = candidates.iter().flat_map(|c| c.features.iter().map(|f| f.0)).find(|&n| n >= EDGE_ID_BASE) {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("syncmer id {n} collides with edge feature ids")));
        }
        let cand_edges: Vec<_> = candidates
            .iter()
            .map(|c| {
                let mut edges = BTreeMap::new();
                for part in c.parts() {
                    for (k, n) in walk_edges(&part.oriented_walk.iter().map(|s| s.signed_node as i64).collect::<Vec<_>>(), &shared) {
                        *edges.entry(k).or_insert(0) += n;
                    }
                }
                edges
            })
            .collect();
        let ids = edge_ids(&cand_edges);
        let mut local: FxHashMap<u32, u64> = FxHashMap::default();
        for c in &candidates {
            for &(n, _) in &c.features {
                if let Some(&v) = coverage.counts.get(&n) {
                    local.insert(n, v);
                }
            }
        }
        let mut with_reads = 0usize;
        for (k, &id) in &ids {
            if let Some(&v) = sample_edges.get(k) {
                local.insert(id, v.round() as u64);
                with_reads += 1;
            }
        }
        for (c, e) in candidates.iter_mut().zip(&cand_edges) {
            c.features.extend(e.iter().map(|(k, &n)| (ids[k], n)));
            c.features.sort_unstable();
        }
        info!("{region_name}: edge features: {} candidate edges, {with_reads} crossed by reads", ids.len());
        local_counts = Some(local);
        edges.extend(ids.into_keys());
    }
    let sample_counts = local_counts.as_ref().unwrap_or(&coverage.counts);
    let (mut results, selected_features, feature_weights) = match query.node_weight {
        GraphNodeWeight::None => {
            let (results, selected) = rank_cosigt(&mut candidates, sample_counts, query)?;
            (results, selected, None)
        }
        GraphNodeWeight::SqrtIdf => rank_syng_sqrt_idf(&mut candidates, sample_counts, query, &region_name)?,
    };
    if query.candidate_mode == CandidateMode::Spanning {
        results.retain(|result| !uses_two_copies_of_one_haplotype(&candidates, &result.combination));
    }
    let tied = results.iter().take_while(|r| results[0].similarity - r.similarity < COSIGT_TIE_EPSILON).count();
    results.truncate(if query.keep_ties { tied.max(query.top_n) } else { query.top_n });
    let masked_with_reads = shared.iter().filter(|&n| coverage.counts.get(n).is_some_and(|&count| count > 0)).count();

    Ok(SyngCosigtOutput {
        region_name,
        ploidy: query.ploidy,
        candidates,
        selected_features,
        shared_nodes_masked: shared.len(),
        edges,
        sample_counts: local_counts,
        feature_weights,
        results,
        no_call_reason: no_coverage_reason(masked_with_reads, "the panel also carries them elsewhere, --keep-shared-nodes scores them"),
    })
}

/// SYNG candidate with syncmer counts scaled by the sqrt-idf node weight.
struct WeightedSyngCandidate {
    c: HaplotypeCandidate,
    w: Vec<(u32, f64)>,
}

impl CosigtCandidate for WeightedSyngCandidate {
    type Weight = f64;
    fn path_name(&self) -> &str {
        &self.c.path_name
    }
    fn start(&self) -> u64 {
        self.c.start
    }
    fn end(&self) -> u64 {
        self.c.end
    }
    fn strand(&self) -> char {
        self.c.strand
    }
    fn anchors(&self) -> usize {
        self.c.anchors
    }
    fn query_span_fraction(&self) -> f64 {
        self.c.query_span_fraction
    }
    fn raw_features(&self) -> &[(u32, u64)] {
        &self.c.features
    }
    fn scoring_features(&self) -> &[(u32, f64)] {
        &self.w
    }
    fn single_similarity(&self) -> f64 {
        self.c.single_similarity
    }
    fn set_single_similarity(&mut self, value: f64) {
        self.c.single_similarity = value;
    }
}

/// rank_cosigt with each syncmer node weighted w = ln(H/n) in the dot product (values times sqrt(w)), as the graph backend.
/// Returns also the weights, None when the ranking is unweighted.
#[allow(clippy::type_complexity)]
fn rank_syng_sqrt_idf(
    candidates: &mut Vec<HaplotypeCandidate>,
    sample_counts: &FxHashMap<u32, u64>,
    query: &SyngCosigtQuery<'_>,
    region: &str,
) -> io::Result<(Vec<CosigtResult>, Vec<u32>, Option<FxHashMap<u32, f64>>)> {
    let mut paths_with: FxHashMap<u32, usize> = FxHashMap::default();
    for c in candidates.iter() {
        for &(node, _) in &c.features {
            *paths_with.entry(node).or_insert(0) += 1;
        }
    }
    let h = candidates.len() as f64;
    let w: FxHashMap<u32, f64> = paths_with.iter().map(|(&n, &k)| (n, (h / k as f64).ln().sqrt())).collect();
    let zero = w.values().filter(|&&x| x == 0.0).count();
    info!("{region}: syncmer node weight sqrt-idf over {} candidates, {} nodes, {zero} on every candidate (weight 0)", candidates.len(), w.len());
    let sample: FxHashMap<u32, f64> = sample_counts.iter().filter_map(|(n, &v)| w.get(n).map(|x| (*n, v as f64 * x))).collect();
    if sample.values().all(|&v| v == 0.0) {
        warn!("{region}: no sample coverage on syncmers with weight > 0, ranking with the unweighted cosine");
        let (results, selected) = rank_cosigt(candidates, sample_counts, query)?;
        return Ok((results, selected, None));
    }
    let mut wc: Vec<WeightedSyngCandidate> = candidates
        .drain(..)
        .map(|c| {
            let wf = c.features.iter().map(|&(n, v)| (n, v as f64 * w[&n])).collect();
            WeightedSyngCandidate { c, w: wf }
        })
        .collect();
    let (results, selected) = rank_candidates_with(
        &mut wc,
        query.candidate_top_k,
        usize::MAX,
        |cands| genotyping::feature_universe_f64(cands.iter().map(CosigtCandidate::scoring_features)),
        |features| genotyping::sample_norm_sq_for_weight_features(&sample, features),
        |features, norm_sq| genotyping::cosine_for_feature_weights(features, &sample, norm_sq),
        |cand_features, norm_sq| {
            genotyping::run_cosine_combination_search_f64(cand_features, &sample, norm_sq, query.ploidy, query.max_combinations)
        },
    )?;
    candidates.extend(wc.into_iter().map(|x| x.c));
    Ok((results, selected, Some(w.into_iter().map(|(n, x)| (n, x * x)).collect())))
}

struct LoadedGraphSource {
    source_label: String,
    source_path: Option<PathBuf>,
    build_command: Option<String>,
    default_target_path: Option<String>,
    feature_space: String,
    gfa_text: String,
}

/// Text of a plain or compressed file.
fn read_text(path: &Path) -> io::Result<String> {
    let mut text = String::new();
    crate::fasta::open_reader(path)
        .and_then(|mut reader| reader.read_to_string(&mut text))
        .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    Ok(text)
}

fn load_graph_source(source: &GraphSource<'_>) -> io::Result<LoadedGraphSource> {
    match source {
        GraphSource::Gfa { path } => Ok(LoadedGraphSource {
            source_label: "gfa".to_string(),
            source_path: Some(PathBuf::from(path)),
            build_command: None,
            default_target_path: None,
            feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
            gfa_text: read_text(Path::new(path))?,
        }),
        GraphSource::RenderBundle { path } => {
            let bundle = crate::render_bundle::load_bundle(path)?;
            let feature_space = bundle.manifest.feature_space.clone();
            if !matches!(
                feature_space.as_str(),
                "gfa-segment" | "variation-graph-node"
            ) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "render bundle feature_space '{}' is not a graph-node genotype space",
                        feature_space
                    ),
                ));
            }
            let graph_gfa = bundle.manifest.graph_gfa.as_deref().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "render bundle does not contain graph_gfa",
                )
            })?;
            let graph_path = crate::render_bundle::resolve_bundle_path(&bundle.root, graph_gfa);
            let default_target_path = bundle.rendered_target_range(None).ok();
            Ok(LoadedGraphSource {
                source_label: format!("render-bundle:{}", bundle.manifest.engine),
                source_path: Some(PathBuf::from(path)),
                build_command: None,
                default_target_path,
                feature_space,
                gfa_text: read_text(&graph_path)?,
            })
        }
        GraphSource::Query {
            gfa,
            description,
            build_command,
            default_target_path,
        } => Ok(LoadedGraphSource {
            source_label: format!("query:{description}"),
            source_path: None,
            build_command: build_command.map(ToString::to_string),
            default_target_path: default_target_path.map(ToString::to_string),
            feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
            gfa_text: (*gfa).to_string(),
        }),
    }
}

fn parse_segment_length(fields: &[&str], line_no: usize) -> io::Result<(u64, Option<String>)> {
    let seq = fields.get(2).copied().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("GFA S-line {} is missing sequence", line_no),
        )
    })?;
    if seq != "*" {
        return Ok((seq.len() as u64, Some(seq.to_string())));
    }
    for field in fields.iter().skip(3) {
        if let Some(value) = field.strip_prefix("LN:i:") {
            let len = value.parse::<u64>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("GFA S-line {} has invalid LN tag '{}'", line_no, field),
                )
            })?;
            return Ok((len, None));
        }
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "GFA S-line {} has '*' sequence but no LN:i:length tag",
            line_no
        ),
    ))
}

pub(crate) fn parse_p_step_token(token: &str, line_no: usize) -> io::Result<(String, char)> {
    if let Some(name) = token.strip_suffix('+') {
        if !name.is_empty() {
            return Ok((name.to_string(), '+'));
        }
    }
    if let Some(name) = token.strip_suffix('-') {
        if !name.is_empty() {
            return Ok((name.to_string(), '-'));
        }
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!("GFA P-line {} has invalid step token '{}'", line_no, token),
    ))
}

pub(crate) fn parse_w_walk(walk: &str, line_no: usize) -> io::Result<Vec<(String, char)>> {
    let mut parsed = Vec::new();
    let mut orientation: Option<char> = None;
    let mut name = String::new();
    for ch in walk.chars() {
        if ch == '>' || ch == '<' {
            if let Some(prev) = orientation {
                if name.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA W-line {} has an empty walk step", line_no),
                    ));
                }
                parsed.push((std::mem::take(&mut name), prev));
            }
            orientation = Some(if ch == '>' { '+' } else { '-' });
        } else {
            if orientation.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("GFA W-line {} walk must start with '>' or '<'", line_no),
                ));
            }
            name.push(ch);
        }
    }
    if let Some(prev) = orientation {
        if name.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA W-line {} has an empty trailing walk step", line_no),
            ));
        }
        parsed.push((name, prev));
    }
    if parsed.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("GFA W-line {} has an empty walk", line_no),
        ));
    }
    Ok(parsed)
}

fn parse_overlap_bases(raw: &str) -> u64 {
    if raw == "*" {
        return 0;
    }
    raw.strip_suffix('M')
        .and_then(|value| value.parse::<u64>().ok())
        .unwrap_or(0)
}

fn build_graph_path(
    name: String,
    source_record: char,
    parsed_steps: Vec<(String, char)>,
    overlaps: &[&str],
    line_no: usize,
    segment_name_to_index: &FxHashMap<String, usize>,
    segments: &[GraphSegment],
) -> io::Result<GraphPath> {
    let mut steps = Vec::with_capacity(parsed_steps.len());
    let mut pos = 0u64;
    for (idx, (segment_name, orientation)) in parsed_steps.into_iter().enumerate() {
        let segment_index = segment_name_to_index
            .get(&segment_name)
            .copied()
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "GFA {}-line {} references unknown segment '{}'",
                        source_record, line_no, segment_name
                    ),
                )
            })?;
        let segment = &segments[segment_index];
        let start = pos;
        let end = start.checked_add(segment.length).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA path '{}' length overflows u64", name),
            )
        })?;
        steps.push(GraphPathStep {
            segment_index,
            feature_id: segment.feature_id,
            orientation,
            start,
            end,
        });
        pos = end;
        if idx < overlaps.len() {
            let overlap = parse_overlap_bases(overlaps[idx]);
            pos = pos.saturating_sub(overlap.min(segment.length));
        }
    }
    Ok(GraphPath {
        name,
        source_record,
        start: 0,
        steps,
        length: pos,
    })
}

fn resolve_feature_id_mode(
    segments: &[GraphSegment],
    requested: GraphFeatureIdMode,
) -> io::Result<GraphFeatureIdMode> {
    let segment_name_mode_valid = || {
        let mut seen = BTreeSet::new();
        segments.iter().all(|segment| {
            segment
                .name
                .parse::<u32>()
                .ok()
                .filter(|&id| id > 0)
                .is_some_and(|id| seen.insert(id))
        })
    };
    match requested {
        GraphFeatureIdMode::Auto => {
            if segment_name_mode_valid() {
                Ok(GraphFeatureIdMode::SegmentName)
            } else {
                Ok(GraphFeatureIdMode::Dense)
            }
        }
        GraphFeatureIdMode::Dense => Ok(GraphFeatureIdMode::Dense),
        GraphFeatureIdMode::SegmentName => {
            if segment_name_mode_valid() {
                Ok(GraphFeatureIdMode::SegmentName)
            } else {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "--graph-feature-id-mode segment-name requires every GFA S-line name to be a unique positive u32",
                ))
            }
        }
    }
}

fn fnv1a_update(hash: &mut u64, bytes: &[u8]) {
    const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;
    for byte in bytes {
        *hash ^= u64::from(*byte);
        *hash = hash.wrapping_mul(FNV_PRIME);
    }
    *hash ^= 0xff;
    *hash = hash.wrapping_mul(FNV_PRIME);
}

fn fnv1a_update_u64(hash: &mut u64, mut value: u64) {
    let mut buf = [0u8; 20];
    let mut pos = buf.len();
    loop {
        pos -= 1;
        buf[pos] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    fnv1a_update(hash, &buf[pos..]);
}

fn graph_id_for(graph: &NormalizedGraph) -> String {
    let mut hash = 0xcbf2_9ce4_8422_2325u64;
    fnv1a_update(&mut hash, graph.feature_space.as_bytes());
    fnv1a_update(
        &mut hash,
        graph.effective_feature_id_mode.as_str().as_bytes(),
    );
    for segment in &graph.segments {
        fnv1a_update(&mut hash, b"S");
        fnv1a_update(&mut hash, segment.name.as_bytes());
        fnv1a_update_u64(&mut hash, u64::from(segment.feature_id));
        fnv1a_update_u64(&mut hash, segment.length);
        if let Some(sequence) = &segment.sequence {
            fnv1a_update(&mut hash, sequence.as_bytes());
        }
    }
    for path in &graph.paths {
        fnv1a_update(&mut hash, b"P");
        fnv1a_update(&mut hash, path.name.as_bytes());
        fnv1a_update(&mut hash, &[path.source_record as u8]);
        for step in &path.steps {
            fnv1a_update(
                &mut hash,
                graph.segments[step.segment_index].name.as_bytes(),
            );
            fnv1a_update(&mut hash, &[step.orientation as u8]);
        }
    }
    format!("gfa-fnv1a64:{hash:016x}")
}

pub fn parse_normalized_gfa(
    gfa_text: &str,
    source_label: impl Into<String>,
    source_path: Option<PathBuf>,
    build_command: Option<String>,
    feature_space: impl Into<String>,
    requested_feature_id_mode: GraphFeatureIdMode,
) -> io::Result<NormalizedGraph> {
    let feature_space = feature_space.into();
    let mut segments = Vec::new();
    let mut segment_name_to_index = FxHashMap::default();
    let mut fields = Vec::new();

    for (line_idx, line) in gfa_text.lines().enumerate() {
        let line_no = line_idx + 1;
        if !(line == "S" || line.starts_with("S\t")) {
            continue;
        }
        fields.clear();
        fields.extend(line.split('\t'));
        let name = fields.get(1).copied().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA S-line {} is missing segment name", line_no),
            )
        })?;
        if segment_name_to_index.contains_key(name) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA repeats segment name '{}'", name),
            ));
        }
        let (length, sequence) = parse_segment_length(&fields, line_no)?;
        if length == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GFA segment '{}' has zero length", name),
            ));
        }
        segment_name_to_index.insert(name.to_string(), segments.len());
        segments.push(GraphSegment {
            name: name.to_string(),
            feature_id: 0,
            length,
            sequence,
        });
    }
    if segments.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "GFA contains no S-lines",
        ));
    }

    let effective_feature_id_mode = resolve_feature_id_mode(&segments, requested_feature_id_mode)?;
    let mut feature_ids = BTreeSet::new();
    let mut feature_to_segment = FxHashMap::default();
    for (idx, segment) in segments.iter_mut().enumerate() {
        segment.feature_id = match effective_feature_id_mode {
            GraphFeatureIdMode::Dense => (idx + 1) as u32,
            GraphFeatureIdMode::SegmentName => segment.name.parse::<u32>().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("segment '{}' is not a positive u32", segment.name),
                )
            })?,
            GraphFeatureIdMode::Auto => unreachable!("auto was resolved"),
        };
        if !feature_ids.insert(segment.feature_id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("duplicate graph feature ID {}", segment.feature_id),
            ));
        }
        feature_to_segment.insert(segment.feature_id, idx);
    }

    let mut paths = Vec::new();
    let mut path_name_to_index = FxHashMap::default();
    let mut walks_per_contig: FxHashMap<Vec<&str>, usize> = FxHashMap::default();
    for line in gfa_text.lines().filter(|line| line.starts_with("W\t")) {
        *walks_per_contig.entry(line.split('\t').skip(1).take(3).collect()).or_insert(0) += 1;
    }
    for (line_idx, line) in gfa_text.lines().enumerate() {
        let line_no = line_idx + 1;
        let is_p = line == "P" || line.starts_with("P\t");
        let is_w = !is_p && (line == "W" || line.starts_with("W\t"));
        if !is_p && !is_w {
            continue;
        }
        fields.clear();
        fields.extend(line.split('\t'));
        match fields.first().copied() {
            Some("P") => {
                let name = fields.get(1).copied().ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA P-line {} is missing path name", line_no),
                    )
                })?;
                let walk = fields.get(2).copied().ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA P-line {} is missing segment walk", line_no),
                    )
                })?;
                let parsed_steps = if walk == "*" || walk.is_empty() {
                    Vec::new()
                } else {
                    walk.split(',')
                        .map(|token| parse_p_step_token(token, line_no))
                        .collect::<io::Result<Vec<_>>>()?
                };
                if parsed_steps.is_empty() {
                    continue;
                }
                let overlaps: Vec<&str> = fields
                    .get(3)
                    .map(|value| value.split(',').collect())
                    .unwrap_or_default();
                let path = build_graph_path(
                    name.to_string(),
                    'P',
                    parsed_steps,
                    &overlaps,
                    line_no,
                    &segment_name_to_index,
                    &segments,
                )?;
                if path_name_to_index
                    .insert(path.name.clone(), paths.len())
                    .is_some()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA repeats path/walk name '{}'", path.name),
                    ));
                }
                paths.push(path);
            }
            Some("W") => {
                if fields.len() < 7 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA W-line {} has fewer than 7 fields", line_no),
                    ));
                }
                let sample = fields[1];
                let hap = fields[2];
                let seqid = fields[3];
                let mut name = if hap == "*" {
                    format!("{sample}#{seqid}")
                } else {
                    format!("{sample}#{hap}#{seqid}")
                };
                // The walks of one contig differ in their intervals
                if walks_per_contig[&fields[1..4]] > 1 {
                    name += &format!(":{}-{}", fields[4], fields[5]);
                }
                let parsed_steps = parse_w_walk(fields[6], line_no)?;
                let mut path = build_graph_path(
                    name,
                    'W',
                    parsed_steps,
                    &[],
                    line_no,
                    &segment_name_to_index,
                    &segments,
                )?;
                if fields[4] != "*" {
                    path.start = fields[4].parse().map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidData, format!("GFA W-line {line_no} start '{}': {e}", fields[4]))
                    })?;
                }
                if path_name_to_index
                    .insert(path.name.clone(), paths.len())
                    .is_some()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GFA repeats path/walk name '{}'", path.name),
                    ));
                }
                paths.push(path);
            }
            _ => {}
        }
    }
    if paths.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "GFA contains no P-lines or W-lines",
        ));
    }

    let mut graph = NormalizedGraph {
        source_label: source_label.into(),
        source_path,
        build_command,
        feature_space,
        graph_id: String::new(),
        requested_feature_id_mode,
        effective_feature_id_mode,
        segments,
        paths,
        feature_ids,
        feature_to_segment,
        path_name_to_index,
    };
    graph.graph_id = graph_id_for(&graph);
    Ok(graph)
}

pub fn parse_graph_path_spec(spec: &str) -> io::Result<(String, Option<(u64, u64)>)> {
    if let Some((name, coords)) = spec.rsplit_once(':') {
        if let Some((start, end)) = coords.split_once('-') {
            if let (Ok(start), Ok(end)) = (start.parse::<u64>(), end.parse::<u64>()) {
                if end <= start {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("target path interval '{}' is empty", spec),
                    ));
                }
                return Ok((name.to_string(), Some((start, end))));
            }
        }
    }
    Ok((spec.to_string(), None))
}

fn build_graph_candidate_for_path(
    graph: &NormalizedGraph,
    path: &GraphPath,
    start: u64,
    end: u64,
    target_span: u64,
    contribution_model: GraphContributionModel,
) -> Option<GraphHaplotypeCandidate> {
    if end <= start {
        return None;
    }
    let mut raw_counts: BTreeMap<u32, u64> = BTreeMap::new();
    let mut scoring_counts: BTreeMap<u32, f64> = BTreeMap::new();
    let mut anchors = 0usize;
    let mut covered_bp = 0u64;
    for step in &path.steps {
        let overlap_start = start.max(step.start);
        let overlap_end = end.min(step.end);
        if overlap_end <= overlap_start {
            continue;
        }
        anchors += 1;
        let overlap_bp = overlap_end - overlap_start;
        covered_bp += overlap_bp;
        *raw_counts.entry(step.feature_id).or_insert(0) += 1;
        let segment_len = graph.segments[step.segment_index].length.max(1) as f64;
        let weight = match contribution_model {
            GraphContributionModel::Raw => 1.0,
            GraphContributionModel::LengthNormalized => overlap_bp as f64 / segment_len,
        };
        *scoring_counts.entry(step.feature_id).or_insert(0.0) += weight;
    }
    if raw_counts.is_empty() {
        return None;
    }
    let query_span_fraction = if target_span == 0 {
        1.0
    } else {
        (covered_bp.min(target_span)) as f64 / target_span as f64
    };
    Some(GraphHaplotypeCandidate {
        path_name: path.name.clone(),
        start,
        end,
        strand: '+',
        anchors,
        query_span_fraction,
        features: raw_counts.into_iter().collect(),
        scoring_features: scoring_counts.into_iter().collect(),
        single_similarity: 0.0,
    })
}

pub fn collect_graph_candidates(
    graph: &NormalizedGraph,
    target_path: Option<&str>,
    contribution_model: GraphContributionModel,
) -> io::Result<(Vec<GraphHaplotypeCandidate>, String, Option<String>)> {
    let (target_name, target_interval) = if let Some(target_path) = target_path {
        // A P-line name can itself end in ':start-end' (impg query -o gfa writes such names), so
        // the whole spec is a path name first and a PATH:start-end interval only otherwise.
        let (name, interval) = if graph.path_name_to_index.contains_key(target_path) {
            (target_path.to_string(), None)
        } else {
            parse_graph_path_spec(target_path)?
        };
        // impg names the paths of its GFAs `sequence:start-end`, with the strand in a render bundle
        let own_interval = |p: &GraphPath| {
            let (path, own) = parse_graph_path_spec(p.name.trim_end_matches(&['(', ')', '+', '-'])).ok()?;
            own.filter(|&(start, end)| path == name && interval.is_some_and(|(a, b)| a < end && b > start))
        };
        let (target_start, target_end) = match graph.path_name_to_index.get(&name) {
            Some(&idx) => (graph.paths[idx].start, graph.paths[idx].start + graph.paths[idx].length),
            // the region is only the label, so it has to overlap the path and not to lie inside it
            None if graph.paths.iter().any(|p| own_interval(p).is_some()) => (0, u64::MAX),
            None => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("target path '{target_path}' is not present in graph"),
                ))
            }
        };
        if let Some((start, end)) = interval {
            if start < target_start || end > target_end {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("target interval '{name}:{start}-{end}' is not inside the path, {target_start}-{target_end}"),
                ));
            }
            (Some(name), Some((start, end)))
        } else {
            (Some(name), None)
        }
    } else {
        (None, None)
    };

    let target_span = target_interval.map(|(start, end)| end - start).unwrap_or(0);
    if let (Some(name), Some((start, end))) = (&target_name, target_interval) {
        info!(
            "Target interval {name}:{start}-{end} sets the region label and the span-fraction denominator; every candidate is scored on its whole path, because offsets on the target path are not homologous offsets on the other paths"
        );
    }
    let mut candidates = Vec::new();
    for path in &graph.paths {
        if let Some(candidate) = build_graph_candidate_for_path(
            graph,
            path,
            0,
            path.length,
            target_span,
            contribution_model,
        ) {
            candidates.push(candidate);
        }
    }
    candidates.sort_by(|a, b| {
        a.path_name
            .cmp(&b.path_name)
            .then(a.start.cmp(&b.start))
            .then(a.end.cmp(&b.end))
    });

    let region_name = match (&target_name, target_interval) {
        (Some(name), Some((start, end))) => format!("{name}:{start}-{end}"),
        (Some(name), None) => name.clone(),
        (None, None) => "all-graph-paths".to_string(),
        (None, Some(_)) => unreachable!(),
    };
    Ok((candidates, region_name, target_name))
}

fn sample_weights_for_graph(
    graph: &NormalizedGraph,
    coverage: &pack::Coverage,
    contribution_model: GraphContributionModel,
    weight_queries: bool,
) -> io::Result<FxHashMap<u32, f64>> {
    let mut weights = FxHashMap::default();
    let bases = coverage
        .weighted_bp
        .as_ref()
        .filter(|_| weight_queries || contribution_model == GraphContributionModel::LengthNormalized);
    if bases.is_some() {
        info!("Sample weights from the pack's weighted_bp column (weight queries: {weight_queries})");
    }
    for (&feature_id, &count) in &coverage.counts {
        let segment_idx = graph
            .feature_to_segment
            .get(&feature_id)
            .copied()
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "sample graph pack contains feature ID {} that is not present in graph {}",
                        feature_id, graph.graph_id
                    ),
                )
            })?;
        let segment_len = graph.segments[segment_idx].length.max(1) as f64;
        let value = match bases {
            Some(weighted) => *weighted.get(&feature_id).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("sample graph pack has no weighted_bp for feature ID {}", feature_id),
                )
            })?,
            None => count as f64,
        };
        let weight = match contribution_model {
            GraphContributionModel::Raw => value,
            GraphContributionModel::LengthNormalized => value / segment_len,
        };
        if weight > 0.0 {
            weights.insert(feature_id, weight);
        }
    }
    Ok(weights)
}

#[allow(clippy::too_many_arguments)]
fn rank_graph_cosigt(
    candidates: &mut Vec<GraphHaplotypeCandidate>,
    sample_weights: &FxHashMap<u32, f64>,
    ploidy: usize,
    top_n: usize,
    candidate_top_k: usize,
    max_combinations: u64,
    norm_features: Option<&[u32]>,
) -> io::Result<(Vec<CosigtResult>, Vec<u32>)> {
    rank_candidates_with(
        candidates,
        candidate_top_k,
        top_n,
        |cands| genotyping::feature_universe_f64(cands.iter().map(CosigtCandidate::scoring_features)),
        |features| {
            genotyping::sample_norm_sq_for_weight_features(sample_weights, norm_features.unwrap_or(features))
        },
        |features, norm_sq| {
            genotyping::cosine_for_feature_weights(features, sample_weights, norm_sq)
        },
        |cand_features, norm_sq| {
            genotyping::run_cosine_combination_search_f64(
                cand_features,
                sample_weights,
                norm_sq,
                ploidy,
                max_combinations,
            )
        },
    )
}

fn merge_pack_metadata(target: &mut GraphPackMetadata, key: &str, value: &str, source: &str) {
    let value = value.trim().to_string();
    match key.trim() {
        "feature_space" | "pack_feature_space" => {
            target.feature_space.get_or_insert(value);
        }
        "graph_id" | "pack_graph_id" => {
            target.graph_id.get_or_insert(value);
        }
        "feature_id_mode" | "graph_feature_id_mode" | "pack_feature_id_mode" => {
            target.feature_id_mode.get_or_insert(value);
        }
        "contribution_model" | "graph_contribution_model" | "pack_contribution_model" => {
            target.contribution_model.get_or_insert(value);
        }
        "weight_queries" => {
            target.weight_queries.get_or_insert(value);
        }
        _ => return,
    }
    target.source.get_or_insert_with(|| source.to_string());
}

fn read_pack_metadata_sidecar(path: &Path, metadata: &mut GraphPackMetadata) -> io::Result<()> {
    let path_str = path.to_string_lossy();
    let candidates = [
        PathBuf::from(format!("{path_str}.meta.tsv")),
        PathBuf::from(format!("{path_str}.metadata.tsv")),
    ];
    for candidate in candidates {
        if !candidate.exists() {
            continue;
        }
        let file = File::open(&candidate)?;
        for line in BufReader::new(file).lines() {
            let line = line?;
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if let Some((key, value)) = line.split_once('\t') {
                merge_pack_metadata(metadata, key, value, &candidate.to_string_lossy());
            }
        }
    }
    Ok(())
}

fn read_pack_metadata_inline(path: &Path, metadata: &mut GraphPackMetadata) -> io::Result<()> {
    let mut buf = Vec::new();
    crate::fasta::open_reader(path)?.take(8192).read_to_end(&mut buf)?;
    if buf.starts_with(pack::BINARY_MAGIC) {
        return Ok(());
    }
    let Ok(prefix) = std::str::from_utf8(&buf) else {
        return Ok(());
    };
    for line in prefix.lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if !line.starts_with('#') {
            break;
        }
        let line = line.trim_start_matches('#');
        if let Some((key, value)) = line.split_once('\t') {
            merge_pack_metadata(metadata, key, value, &path.to_string_lossy());
        }
    }
    Ok(())
}

pub(crate) fn read_graph_pack_metadata(path: &str) -> io::Result<GraphPackMetadata> {
    let path = Path::new(path);
    let mut metadata = GraphPackMetadata::default();
    read_pack_metadata_inline(path, &mut metadata)?;
    read_pack_metadata_sidecar(path, &mut metadata)?;
    Ok(metadata)
}

fn validate_graph_pack_compatibility(
    graph: &NormalizedGraph,
    coverage: &pack::Coverage,
    pack_path: &str,
    pack_feature_space: Option<&str>,
    pack_graph_id: Option<&str>,
    contribution_model: GraphContributionModel,
) -> io::Result<GraphPackMetadata> {
    let mut metadata = read_graph_pack_metadata(pack_path)?;
    if let Some(feature_space) = pack_feature_space {
        metadata.feature_space = Some(feature_space.to_string());
        metadata.source = Some("cli".to_string());
    }
    if let Some(graph_id) = pack_graph_id {
        metadata.graph_id = Some(graph_id.to_string());
        metadata.source = Some("cli".to_string());
    }

    let feature_space = metadata.feature_space.as_deref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "graph genotype packs must declare feature_space=gfa-segment or variation-graph-node in #feature_space TSV metadata, a .meta.tsv sidecar, or --pack-feature-space",
        )
    })?;
    if !matches!(feature_space, "gfa-segment" | "variation-graph-node") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "pack feature_space '{}' is incompatible with graph genotype feature_space '{}'",
                feature_space, graph.feature_space
            ),
        ));
    }
    if let Some(graph_id) = metadata.graph_id.as_deref() {
        if graph_id != graph.graph_id {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "pack graph_id '{}' does not match loaded graph_id '{}'",
                    graph_id, graph.graph_id
                ),
            ));
        }
    } else if graph.build_command.is_some() {
        // the node ids of an engine can change from one build to the next
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "the pack does not name its graph, and the graph was built now (graph_id '{}'): give a pack of `impg project` or --pack-graph-id",
                graph.graph_id
            ),
        ));
    }
    if let Some(mode) = metadata.feature_id_mode.as_deref() {
        if mode != graph.effective_feature_id_mode.as_str() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "pack feature_id_mode '{}' does not match graph feature_id_mode '{}'",
                    mode,
                    graph.effective_feature_id_mode.as_str()
                ),
            ));
        }
    }
    if let Some(model) = metadata.contribution_model.as_deref() {
        if model != contribution_model.as_str() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "pack graph_contribution_model '{}' does not match requested graph_contribution_model '{}'",
                    model,
                    contribution_model.as_str()
                ),
            ));
        }
    }
    for feature_id in coverage.counts.keys() {
        if !graph.feature_ids.contains(feature_id) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "pack feature ID {} is not present in the loaded graph feature universe",
                    feature_id
                ),
            ));
        }
    }
    Ok(metadata)
}

pub fn run_graph_cosigt<W: Write>(out: &mut W, config: &GraphCosigtConfig<'_>) -> io::Result<()> {
    let output = compute_graph_cosigt(config)?;
    if output.results.is_empty() {
        warn!("{}: NO_CALL for sample {}: {}", output.region_name, config.pack_path, output.no_call_reason);
    }
    write_graph_cosigt_output(out, &output)?;
    if let Some(path) = config.emit_report_path {
        let mut report = BufWriter::new(File::create(path).map_err(with_path(path))?);
        write_graph_cosigt_report(&mut report, config, &output)?;
        report.flush()?;
    }
    Ok(())
}

pub fn compute_graph_cosigt(config: &GraphCosigtConfig<'_>) -> io::Result<GraphCosigtOutput> {
    if config.ploidy == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--ploidy must be greater than 0",
        ));
    }
    if config.top_n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--top-n must be greater than 0",
        ));
    }
    let loaded = load_graph_source(&config.graph_source)?;
    let target_path = config
        .target_path
        .map(ToString::to_string)
        .or(loaded.default_target_path.clone());
    let graph = parse_normalized_gfa(
        &loaded.gfa_text,
        loaded.source_label,
        loaded.source_path,
        loaded.build_command,
        loaded.feature_space,
        config.feature_id_mode,
    )?;
    info!(
        "Loaded graph {} with {} segment(s), {} path(s), feature_id_mode={}",
        graph.graph_id,
        graph.segments.len(),
        graph.paths.len(),
        graph.effective_feature_id_mode.as_str()
    );
    let read_pairs = match config.method {
        ScoringMethod::ReadPairs => Some(ReadPairEvidence::new(&graph, config.pack_path)?),
        _ => None,
    };
    let (coverage, pack_metadata) = match &read_pairs {
        Some(evidence) => (evidence.coverage(), GraphPackMetadata::default()),
        None => {
            let coverage = pack::read(config.pack_path)?;
            let metadata = validate_graph_pack_compatibility(
                &graph,
                &coverage,
                config.pack_path,
                config.pack_feature_space,
                config.pack_graph_id,
                config.contribution_model,
            )?;
            (coverage, metadata)
        }
    };
    // Without the line the pack is older than it, and had the bases only with --weight-queries
    let weight_queries = coverage.weighted_bp.is_some() && pack_metadata.weight_queries.as_deref() != Some("false");
    let sample_weights = sample_weights_for_graph(&graph, &coverage, config.contribution_model, weight_queries)?;
    let (mut candidates, region_name, resolved_target_path) =
        collect_graph_candidates(&graph, target_path.as_deref(), config.contribution_model)?;
    if candidates.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no graph genotype candidates were found",
        ));
    }
    let mask = match config.node_mask {
        GraphNodeMask::None => Ok(FxHashSet::default()),
        GraphNodeMask::Repeat => Ok(mask_repeat_nodes(&candidates, &sample_weights, &region_name)),
        GraphNodeMask::Cosigt => cosigt_node_mask(&graph, &region_name),
    };
    let (masked, mask_error) = mask.map_or_else(|e| (FxHashSet::default(), Some(e)), |m| (m, None));
    for c in candidates.iter_mut() {
        c.scoring_features.retain(|(node, _)| !masked.contains(node));
    }
    // As COSIGT: norm over every unmasked node, ties by name
    let mut norm_features: Vec<u32> = graph.feature_ids.iter().copied().filter(|n| !masked.contains(n)).collect();
    // Edge features: adjacent node pairs of each candidate path, sample side from the read paths of the GAF
    let mut sample_weights = sample_weights;
    let mut edges = Vec::new();
    if let Some(gaf) = config.edge_gaf {
        if let Some(&n) = graph.feature_ids.iter().next_back().filter(|&&n| n >= EDGE_ID_BASE) {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("graph feature id {n} collides with edge feature ids")));
        }
        let by_name: FxHashMap<&str, u32> = graph.segments.iter().map(|s| (s.name.as_str(), s.feature_id)).collect();
        let resolve = |name: &str| -> io::Result<i64> {
            by_name.get(name).map(|&f| f as i64).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("GAF segment '{name}' is not in the graph")))
        };
        // Records of one query share a count in the edges only if they do in the nodes
        let sample_edges = read_gaf_edges(gaf, &resolve, weight_queries)?;
        let cand_edges: Vec<_> = candidates
            .iter()
            .map(|c| {
                let steps = &graph.paths[graph.path_name_to_index[&c.path_name]].steps;
                let walk: Vec<i64> = steps.iter().map(|s| if s.orientation == '-' { -(s.feature_id as i64) } else { s.feature_id as i64 }).collect();
                walk_edges(&walk, &masked)
            })
            .collect();
        let ids = edge_ids(&cand_edges);
        let mut with_reads = 0usize;
        for (k, &id) in &ids {
            if let Some(&v) = sample_edges.get(k) {
                sample_weights.insert(id, v);
                with_reads += 1;
            }
        }
        for (c, e) in candidates.iter_mut().zip(&cand_edges) {
            c.features.extend(e.iter().map(|(k, &n)| (ids[k], n)));
            c.scoring_features.extend(e.iter().map(|(k, &n)| (ids[k], n as f64)));
            c.features.sort_unstable_by_key(|x| x.0);
            c.scoring_features.sort_unstable_by_key(|x| x.0);
        }
        norm_features.extend(ids.values());
        info!("{region_name}: edge features: {} candidate edges, {with_reads} crossed by reads", ids.len());
        edges.extend(ids.into_keys());
    } else {
        info!("{region_name}: node features only (no --gaf, or --no-edge-features)");
    }
    let scored_weights = idf_weight_vectors(&mut candidates, &sample_weights, config.node_weight, &region_name);
    // The score on read pairs is of all pairs
    let max_combinations = if read_pairs.is_some() { u64::MAX } else { config.max_combinations };
    let candidate_top_k = fit_top_k(config.candidate_top_k, candidates.len(), config.ploidy, max_combinations, &region_name);
    info!(
        "{region_name}: ranking {} candidate paths (--candidate-top-k {candidate_top_k}), sample norm over {} unmasked graph nodes, ties within {COSIGT_TIE_EPSILON:e} ordered by path names",
        candidates.len(),
        norm_features.len()
    );
    let ranked = mask_error.map_or(Ok(()), Err).and_then(|()| {
        rank_graph_cosigt(
            &mut candidates,
            scored_weights.as_ref().unwrap_or(&sample_weights),
            config.ploidy,
            usize::MAX,
            candidate_top_k,
            max_combinations,
            Some(&norm_features),
        )
    });
    // As with a SYNG index, a region that cannot be scored is a NO_CALL row
    let masked_with_reads = masked.iter().filter(|&n| sample_weights.contains_key(n)).count();
    let no_call_reason = match (&ranked, &read_pairs) {
        (Err(e), _) => e.to_string(),
        (_, Some(_)) => "no reads on the nodes that every haplotype has once".to_string(),
        _ => no_coverage_reason(masked_with_reads, &format!("--node-mask {}", config.node_mask.as_str())),
    };
    let read_pairs_rank = read_pairs.as_ref().filter(|_| ranked.is_ok());
    let (mut results, selected_features) = ranked.unwrap_or_else(|_| {
        (Vec::new(), genotyping::feature_universe_f64(candidates.iter().map(CosigtCandidate::scoring_features)))
    });
    cosigt_tie_order(&mut results, &candidates, &graph, &region_name);
    if let Some(evidence) = read_pairs_rank {
        results = evidence.rank(&candidates, &masked, &results);
    }
    results.truncate(config.top_n);
    if results.first().is_some_and(|r| r.similarity == 0.0) {
        results.clear();
    }
    Ok(GraphCosigtOutput {
        region_name,
        method: config.method,
        target_path: resolved_target_path,
        ploidy: config.ploidy,
        contribution_model: config.contribution_model,
        node_mask: config.node_mask,
        masked_nodes: masked.len(),
        graph,
        candidates,
        selected_features,
        sample_raw_counts: coverage.counts.clone(),
        sample_weights,
        scored_weights,
        pack_metadata,
        pack_nonzero_nodes: coverage.nonzero_nodes,
        pack_universe_nodes: coverage.universe_nodes,
        pack_retained_records: coverage.retained_records,
        pack_syncmer_anchors: coverage.syncmer_anchors,
        read_pairs: read_pairs.map(|e| (e.sample.pairs as u64, e.sample.read_len as u64, e.sample.distance.map(|d| d as u64))),
        edges,
        results,
        no_call_reason,
    })
}

/// The alignments of a sample to the paths of a graph, for the score on read pairs.
struct ReadPairEvidence {
    haplotypes: read_pairs::Haplotypes,
    names: Vec<String>,
    sample: read_pairs::Sample,
}

impl ReadPairEvidence {
    fn new(graph: &NormalizedGraph, alignments: &str) -> io::Result<Self> {
        let mut paths: Vec<&GraphPath> = graph.paths.iter().collect();
        paths.sort_by(|a, b| a.name.cmp(&b.name));
        let step = |s: &GraphPathStep| if s.orientation == '-' { -(s.feature_id as i64) } else { s.feature_id as i64 };
        let walks = paths.iter().map(|p| (p.name.clone(), p.steps.iter().map(step).collect())).collect();
        let haplotypes = read_pairs::Haplotypes::new(walks, |node| graph.segments[graph.feature_to_segment[&node]].length as i64);
        let sample = haplotypes.read_alignments(alignments)?;
        Ok(Self { haplotypes, names: paths.iter().map(|p| p.name.clone()).collect(), sample })
    }

    fn coverage(&self) -> pack::Coverage {
        pack::Coverage {
            counts: self.sample.bases.keys().map(|&node| (node, 1)).collect(),
            universe_nodes: None,
            nonzero_nodes: self.sample.bases.len() as u64,
            retained_records: None,
            syncmer_anchors: None,
            weighted_bp: Some(self.sample.bases.clone()),
        }
    }

    /// Genotypes by the score on read pairs, equal ones in the order of `by_cosine`.
    fn rank(&self, candidates: &[GraphHaplotypeCandidate], masked: &FxHashSet<u32>, by_cosine: &[CosigtResult]) -> Vec<CosigtResult> {
        let index: FxHashMap<&str, usize> = candidates.iter().enumerate().map(|(i, c)| (c.path_name.as_str(), i)).collect();
        let combination = |haplotypes: [usize; 2]| {
            let mut c = haplotypes.map(|h| index[self.names[h].as_str()]).to_vec();
            c.sort_unstable();
            c
        };
        let order: FxHashMap<&[usize], usize> = by_cosine.iter().enumerate().map(|(i, r)| (r.combination.as_slice(), i)).collect();
        let ranked = self.haplotypes.rank(&self.sample, masked, |h| order.get(combination(h).as_slice()).copied().unwrap_or(usize::MAX));
        let result = |p: read_pairs::RankedPair| CosigtResult {
            combination: combination(p.haplotypes),
            similarity: p.right,
            qv: genotyping::similarity_qv(p.right),
            dot: p.score,
            sample_norm: f64::NAN,
            genotype_norm: f64::NAN,
        };
        ranked.into_iter().flatten().map(result).collect()
    }
}

/// Scales candidate and sample values by the node weight; None with `GraphNodeWeight::None` or zero weighted sample. Nodes on all or no paths get 0.
fn idf_weight_vectors(
    candidates: &mut [GraphHaplotypeCandidate],
    sample_weights: &FxHashMap<u32, f64>,
    mode: GraphNodeWeight,
    region: &str,
) -> Option<FxHashMap<u32, f64>> {
    if mode == GraphNodeWeight::None {
        return None;
    }
    let mut paths_with: FxHashMap<u32, usize> = FxHashMap::default();
    for c in candidates.iter() {
        for &(node, _) in &c.scoring_features {
            *paths_with.entry(node).or_insert(0) += 1;
        }
    }
    let h = candidates.len() as f64;
    let w: FxHashMap<u32, f64> = paths_with
        .iter()
        .map(|(&node, &n)| (node, (h / n as f64).ln().sqrt()))
        .collect();
    let zero = w.values().filter(|&&x| x == 0.0).count();
    info!("{region}: node weight {mode:?} over {} candidate paths, {} nodes, {zero} on every path (weight 0)", candidates.len(), w.len());
    let sample: FxHashMap<u32, f64> = sample_weights.iter().map(|(n, &v)| (*n, v * w.get(n).copied().unwrap_or(0.0))).collect();
    if sample.values().all(|&v| v == 0.0) {
        warn!("{region}: no sample coverage on nodes with weight > 0, ranking with the unweighted cosine");
        return None;
    }
    for c in candidates.iter_mut() {
        for (node, v) in c.scoring_features.iter_mut() {
            *v *= w[node];
        }
    }
    Some(sample)
}

/// Removes from the candidates' scoring features the nodes that some candidate path visits more than once. Reads from
/// every copy of a collapsed repeat pile up on such a node, so its sample coverage does not follow the haplotypes.
/// COSIGT masks nodes whose mean path coverage is an interquartile outlier instead; in graphs where most nodes have
/// mean path coverage 1, that rule masks every node that separates haplotypes. Here the mask is not applied, with a
/// warning, when it would leave no node that separates the candidates or no sample coverage. Returns the nodes to mask.
fn mask_repeat_nodes(
    candidates: &[GraphHaplotypeCandidate],
    sample_weights: &FxHashMap<u32, f64>,
    region: &str,
) -> FxHashSet<u32> {
    // per node: candidate paths that visit it, fewest and most visits by one path
    let mut visits: FxHashMap<u32, (usize, u64, u64)> = FxHashMap::default();
    for c in candidates.iter() {
        for &(node, count) in &c.features {
            let v = visits.entry(node).or_insert((0, u64::MAX, 0));
            *v = (v.0 + 1, v.1.min(count), v.2.max(count));
        }
    }
    let masked: FxHashSet<u32> = visits
        .iter()
        .filter(|(_, v)| v.2 > 1)
        .map(|(&n, _)| n)
        .collect();
    let kept = || visits.iter().filter(|(n, _)| !masked.contains(n));
    let separating = |v: &(usize, u64, u64)| v.0 < candidates.len() || v.1 != v.2;
    let any_separating = visits.values().any(separating);
    let separating_kept = kept().filter(|(_, v)| separating(v)).count();
    let coverage_kept = kept().any(|(n, _)| sample_weights.get(n).is_some_and(|&w| w > 0.0));
    if masked.is_empty() {
        info!("{region}: node mask repeat: no node is visited twice by one path, 0 of {} nodes masked", visits.len());
        return masked;
    }
    if (any_separating && separating_kept == 0) || !coverage_kept {
        warn!(
            "{region}: node mask repeat would mask {} of {} nodes and leave {separating_kept} separating nodes and {} sample coverage; mask not applied",
            masked.len(),
            visits.len(),
            if coverage_kept { "some" } else { "no" }
        );
        return FxHashSet::default();
    }
    info!(
        "{region}: node mask repeat: {} of {} nodes masked (visited more than once by one path), {separating_kept} separating nodes kept",
        masked.len(),
        visits.len()
    );
    masked
}

/// COSIGT ties cosines closer than this.
pub(crate) const COSIGT_TIE_EPSILON: f64 = 1e-10;

/// R's quantile type 7 of sorted values.
fn r_quantile7(sorted: &[f64], p: f64) -> f64 {
    let index = 1.0 + (sorted.len() - 1) as f64 * p;
    let (lo, hi) = (index.floor(), index.ceil());
    let (x_lo, x_hi) = (sorted[lo as usize - 1], sorted[hi as usize - 1]);
    if index > lo && x_hi != x_lo {
        let h = index - lo;
        (1.0 - h) * x_lo + h * x_hi
    } else {
        x_lo
    }
}

/// COSIGT's mask: panplexity -k 16 -w 100 -d 100 linguistic, or mean path coverage outside Q1/Q3 -/+ 1.5 IQR.
fn cosigt_node_mask(graph: &NormalizedGraph, region: &str) -> io::Result<FxHashSet<u32>> {
    const W: usize = 100;
    const MERGE: usize = 100;
    let measure = panplexity::Measure::Linguistic { k: 16 };
    let path_sequence = |path: &GraphPath| -> io::Result<Vec<u8>> {
        let steps = path.steps.iter().map(|step| {
            let segment = &graph.segments[step.segment_index];
            let s = segment.sequence.as_deref().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("--node-mask cosigt needs segment sequences, segment '{}' has none", segment.name),
                )
            })?;
            Ok((s.as_bytes(), step.orientation != '-'))
        });
        Ok(panplexity::path_sequence(steps.collect::<io::Result<Vec<_>>>()?))
    };
    let complexities: Vec<Option<panplexity::Complexity>> = graph
        .paths
        .par_iter()
        .map(|path| Ok(panplexity::path_complexity(&path_sequence(path)?, measure, W)))
        .collect::<io::Result<_>>()?;
    if complexities.iter().flatten().all(|c| c.is_empty()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{region}: --node-mask cosigt: no path is longer than {W} bp, no complexity threshold"),
        ));
    }
    let (q1, q3, _, threshold) = panplexity::iqr_threshold(&complexities, 1.5);
    let mut low_complexity = vec![false; graph.segments.len()];
    for (path, complexity) in graph.paths.iter().zip(&complexities) {
        let Some(complexity) = complexity else { continue };
        let (regions, _) =
            panplexity::find_low_complexity_regions(complexity, threshold, W, measure.step(W), MERGE);
        let lengths = path.steps.iter().map(|s| (s.end - s.start) as usize);
        for (step, hit) in path.steps.iter().zip(panplexity::overlapping_steps(&regions, lengths)) {
            low_complexity[step.segment_index] |= hit;
        }
    }

    let mut visits = vec![0u64; graph.segments.len()];
    for step in graph.paths.iter().flat_map(|p| &p.steps) {
        visits[step.segment_index] += 1;
    }
    let mean: Vec<f64> = visits.iter().map(|&v| v as f64 / graph.paths.len() as f64).collect();
    let mut sorted = mean.clone();
    sorted.sort_by(f64::total_cmp);
    let (c1, c3) = (r_quantile7(&sorted, 0.25), r_quantile7(&sorted, 0.75));
    let (lower, upper) = (c1 - 1.5 * (c3 - c1), c3 + 1.5 * (c3 - c1));
    let coverage_outlier: Vec<bool> = mean.iter().map(|&m| !(m >= lower && m <= upper)).collect();

    let masked: FxHashSet<u32> = graph
        .segments
        .iter()
        .enumerate()
        .filter(|(i, _)| low_complexity[*i] || coverage_outlier[*i])
        .map(|(_, s)| s.feature_id)
        .collect();
    info!(
        "{region}: node mask cosigt: {} of {} nodes masked: low complexity {} (linguistic complexity threshold {threshold:.4}, Q1 {q1:.4}, Q3 {q3:.4}), mean path coverage outside [{lower:.4}, {upper:.4}] {}",
        masked.len(),
        graph.segments.len(),
        low_complexity.iter().filter(|&&m| m).count(),
        coverage_outlier.iter().filter(|&&m| m).count()
    );
    Ok(masked)
}

/// COSIGT order: ties within COSIGT_TIE_EPSILON of the best go by '$'-joined path names in graph order.
fn cosigt_tie_order(
    results: &mut Vec<CosigtResult>,
    candidates: &[GraphHaplotypeCandidate],
    graph: &NormalizedGraph,
    region: &str,
) {
    let key = |r: &CosigtResult| {
        let mut idx: Vec<usize> = r
            .combination
            .iter()
            .map(|&c| graph.path_name_to_index[&candidates[c].path_name])
            .collect();
        idx.sort_unstable();
        idx.iter().map(|&i| graph.paths[i].name.as_str()).collect::<Vec<_>>().join("$")
    };
    let mut keyed: Vec<(String, CosigtResult)> = results.drain(..).map(|r| (key(&r), r)).collect();
    let (mut i, mut tied, mut chains) = (0, 0usize, 0usize);
    while i < keyed.len() {
        let top = keyed[i].1.similarity;
        let mut j = i + 1;
        while j < keyed.len() && top - keyed[j].1.similarity < COSIGT_TIE_EPSILON {
            j += 1;
        }
        if j < keyed.len() && keyed[j - 1].1.similarity - keyed[j].1.similarity < COSIGT_TIE_EPSILON {
            chains += 1;
        }
        if j - i > 1 {
            tied += j - i;
            keyed[i..j].sort_by(|a, b| a.0.cmp(&b.0));
        }
        i = j;
    }
    if chains > 0 {
        warn!("{region}: {chains} chain(s) of cosines closer than {COSIGT_TIE_EPSILON:e} step by step but not overall; COSIGT's order is undefined there");
    }
    info!("{region}: COSIGT tie rule: {tied} of {} genotypes in tie groups", keyed.len());
    results.extend(keyed.into_iter().map(|(_, r)| r));
}

fn graph_candidate_weight_for_feature(candidate: &GraphHaplotypeCandidate, node_id: u32) -> f64 {
    candidate
        .scoring_features
        .binary_search_by_key(&node_id, |&(feature_id, _)| feature_id)
        .map(|idx| candidate.scoring_features[idx].1)
        .unwrap_or(0.0)
}

fn graph_segment_by_feature(graph: &NormalizedGraph, feature_id: u32) -> io::Result<&GraphSegment> {
    graph
        .feature_to_segment
        .get(&feature_id)
        .map(|&idx| &graph.segments[idx])
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("feature ID {} is not present in graph", feature_id),
            )
        })
}

pub fn write_graph_cosigt_output<W: Write>(
    out: &mut W,
    result: &GraphCosigtOutput,
) -> io::Result<()> {
    let graph = &result.graph;
    let mut input = vec![
        ("graph_source", graph.source_label.clone()),
        ("graph_id", graph.graph_id.clone()),
        ("graph_feature_id_mode", graph.effective_feature_id_mode.as_str().to_string()),
        ("graph_contribution_model", result.contribution_model.as_str().to_string()),
        ("node_mask", result.node_mask.as_str().to_string()),
        ("masked_nodes", result.masked_nodes.to_string()),
        ("candidates", result.candidates.len().to_string()),
        ("locus_features", result.selected_features.len().to_string()),
        ("pack_nonzero_nodes", result.pack_nonzero_nodes.to_string()),
    ];
    for (key, value) in [
        ("pack_universe_nodes", result.pack_universe_nodes),
        ("pack_retained_records", result.pack_retained_records),
        ("pack_syncmer_anchors", result.pack_syncmer_anchors),
        ("read_pairs", result.read_pairs.map(|r| r.0)),
        ("read_length", result.read_pairs.map(|r| r.1)),
        ("mate_outer_distance", result.read_pairs.and_then(|r| r.2)),
    ] {
        input.extend(value.map(|v| (key, v.to_string())));
    }
    write_call_header(out, result.method, &graph.feature_space, 1, result.ploidy, &input)?;
    // The target path names the region: PATH:start-end, or the whole path
    let region = match (&result.target_path, partition::parse_target_range(&result.region_name)) {
        (None, _) => "0\t.\t.\t.".to_string(),
        (Some(_), Ok((chrom, (start, end), _))) => format!("0\t{chrom}\t{start}\t{end}"),
        (Some(path), Err(_)) => {
            let p = &graph.paths[graph.path_name_to_index[path]];
            format!("0\t{path}\t{}\t{}", p.start, p.start + p.length)
        }
    };
    if result.results.is_empty() {
        return write_no_call_row(out, result.method, &region, result.ploidy, &result.no_call_reason);
    }
    write_call_rows(out, result.method, &region, result.ploidy, &result.candidates, &result.results)
}

pub fn write_graph_cosigt_report<W: Write>(
    out: &mut W,
    config: &GraphCosigtConfig<'_>,
    result: &GraphCosigtOutput,
) -> io::Result<()> {
    // Name and length of a feature, an edge has no length
    let feature = |id: u32| -> io::Result<(String, u64)> {
        let segment = |id: u32| graph_segment_by_feature(&result.graph, id);
        let length = if id < EDGE_ID_BASE || result.edges.is_empty() { segment(id)?.length } else { 0 };
        Ok((feature_name(id, &result.edges, |node| segment(node).map_or_else(|e| e.to_string(), |s| s.name.clone())), length))
    };
    // The candidate values hold the square root of the node weight, the sample values need it too
    let scored = result.scored_weights.as_ref().unwrap_or(&result.sample_weights);
    writeln!(out, "#impg genotype report")?;
    writeln!(out, "#format\tsectioned-tsv-v1")?;

    writeln!(out, "#section\tinput_metadata")?;
    writeln!(out, "key\tvalue")?;
    write_report_kv(out, "graph_source", &result.graph.source_label)?;
    write_report_kv(
        out,
        "graph_source_path",
        result
            .graph
            .source_path
            .as_ref()
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_else(|| "NA".to_string()),
    )?;
    write_report_kv(
        out,
        "graph_build_command",
        result.graph.build_command.as_deref().unwrap_or("NA"),
    )?;
    write_report_kv(out, "graph_id", &result.graph.graph_id)?;
    write_report_kv(out, "feature_space", &result.graph.feature_space)?;
    write_report_kv(
        out,
        "requested_feature_id_mode",
        result.graph.requested_feature_id_mode.as_str(),
    )?;
    write_report_kv(
        out,
        "effective_feature_id_mode",
        result.graph.effective_feature_id_mode.as_str(),
    )?;
    write_report_kv(out, "pack_path", config.pack_path)?;
    write_report_kv(
        out,
        "pack_declared_feature_space",
        result
            .pack_metadata
            .feature_space
            .as_deref()
            .unwrap_or("NA"),
    )?;
    write_report_kv(
        out,
        "pack_declared_graph_id",
        result.pack_metadata.graph_id.as_deref().unwrap_or("NA"),
    )?;
    write_report_kv(
        out,
        "pack_declared_contribution_model",
        result
            .pack_metadata
            .contribution_model
            .as_deref()
            .unwrap_or("NA"),
    )?;
    write_report_kv(
        out,
        "pack_metadata_source",
        result.pack_metadata.source.as_deref().unwrap_or("NA"),
    )?;
    write_report_kv(out, "resolved_region", &result.region_name)?;
    write_report_kv(
        out,
        "target_path",
        result.target_path.as_deref().unwrap_or("NA"),
    )?;
    write_report_kv(out, "method", ScoringMethod::Cos.as_str())?;
    write_report_kv(out, "metric", ScoringMethod::Cos.metric_str())?;
    write_report_kv(
        out,
        "contribution_model",
        result.contribution_model.as_str(),
    )?;
    write_report_kv(out, "ploidy", result.ploidy)?;
    write_report_kv(out, "top_n", config.top_n)?;
    write_report_kv(out, "candidate_top_k", config.candidate_top_k)?;
    write_report_kv(out, "max_combinations", config.max_combinations)?;
    write_report_kv(out, "graph_segments", result.graph.segments.len())?;
    write_report_kv(out, "graph_paths", result.graph.paths.len())?;
    write_report_kv(out, "candidate_count", result.candidates.len())?;
    write_report_kv(out, "pack_nonzero_nodes", result.pack_nonzero_nodes)?;
    write_report_kv(
        out,
        "pack_universe_nodes",
        format_optional_u64(result.pack_universe_nodes),
    )?;
    write_report_kv(
        out,
        "pack_retained_records",
        format_optional_u64(result.pack_retained_records),
    )?;
    write_report_kv(
        out,
        "pack_syncmer_anchors",
        format_optional_u64(result.pack_syncmer_anchors),
    )?;

    writeln!(out, "#section\tgraph_feature_universe")?;
    writeln!(
        out,
        "feature_id\tsegment_name\tsegment_length\tsample_raw_count\tsample_weight"
    )?;
    for segment in &result.graph.segments {
        let raw = result
            .sample_raw_counts
            .get(&segment.feature_id)
            .copied()
            .unwrap_or(0);
        let weight = result
            .sample_weights
            .get(&segment.feature_id)
            .copied()
            .unwrap_or(0.0);
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{:.9}",
            segment.feature_id, segment.name, segment.length, raw, weight
        )?;
    }

    writeln!(out, "#section\tpack_evidence_summary")?;
    writeln!(out, "metric\tvalue")?;
    write_report_kv(
        out,
        "selected_locus_features",
        result.selected_features.len(),
    )?;
    let sample_locus_weight_mass: f64 = result
        .selected_features
        .iter()
        .map(|node_id| result.sample_weights.get(node_id).copied().unwrap_or(0.0))
        .sum();
    let sample_locus_overlap_features = result
        .selected_features
        .iter()
        .filter(|node_id| result.sample_weights.get(node_id).copied().unwrap_or(0.0) > 0.0)
        .count();
    let sample_norm_sq = genotyping::sample_norm_sq_for_weight_features(scored, &result.selected_features);
    write_report_kv(
        out,
        "locus_feature_overlap_nonzero_nodes",
        sample_locus_overlap_features,
    )?;
    write_report_kv(
        out,
        "locus_feature_overlap_sample_weight_mass",
        format!("{sample_locus_weight_mass:.9}"),
    )?;
    write_report_kv(
        out,
        "sample_norm_over_selected_locus_features",
        format!("{:.6}", sample_norm_sq.sqrt()),
    )?;

    writeln!(out, "#section\tsample_locus_features")?;
    writeln!(
        out,
        "feature_id\tsegment_name\tsegment_length\tsample_weight"
    )?;
    for &feature_id in &result.selected_features {
        let (name, length) = feature(feature_id)?;
        writeln!(
            out,
            "{}\t{}\t{}\t{:.9}",
            feature_id,
            name,
            length,
            result
                .sample_weights
                .get(&feature_id)
                .copied()
                .unwrap_or(0.0)
        )?;
    }

    writeln!(out, "#section\tcandidates")?;
    writeln!(
        out,
        "candidate_index\tpath\tinterval\tstart\tend\tstrand\tpath_steps\tspan_fraction\tfeature_count\ttotal_candidate_node_count_mass\tunique_nodes\trepeated_nodes\trepeated_extra_count\tmax_node_count\tsingle_haplotype_cosine\tsample_overlap_unique_nodes\tsample_overlap_weight_mass\tsample_overlap_dot_contribution"
    )?;
    for (idx, candidate) in result.candidates.iter().enumerate() {
        let (total_mass, repeated_nodes, repeated_extra_count, max_node_count) =
            feature_count_stats(&candidate.features);
        let mut overlap_unique_nodes = 0usize;
        let mut overlap_weight_mass = 0.0;
        let mut overlap_dot = 0.0;
        for &(feature_id, candidate_weight) in &candidate.scoring_features {
            let sample_weight = result
                .sample_weights
                .get(&feature_id)
                .copied()
                .unwrap_or(0.0);
            if sample_weight > 0.0 {
                overlap_unique_nodes += 1;
                overlap_weight_mass += sample_weight;
                overlap_dot += scored[&feature_id] * candidate_weight;
            }
        }
        writeln!(
            out,
            "{}\t{}\t{}:{}-{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9}\t{}\t{:.9}\t{:.9}",
            idx,
            candidate.path_name,
            candidate.path_name,
            candidate.start,
            candidate.end,
            candidate.start,
            candidate.end,
            candidate.strand,
            candidate.anchors,
            candidate.query_span_fraction,
            candidate.features.len(),
            total_mass,
            candidate.features.len(),
            repeated_nodes,
            repeated_extra_count,
            max_node_count,
            candidate.single_similarity,
            overlap_unique_nodes,
            overlap_weight_mass,
            overlap_dot,
        )?;
    }

    writeln!(out, "#section\tcandidate_features")?;
    writeln!(
        out,
        "candidate_index\tpath\tfeature_id\tsegment_name\tsegment_length\tsample_weight\tcandidate_count\tcandidate_weight\tdot_contribution"
    )?;
    for (idx, candidate) in result.candidates.iter().enumerate() {
        for &(feature_id, candidate_weight) in &candidate.scoring_features {
            let (name, length) = feature(feature_id)?;
            let sample_weight = scored.get(&feature_id).copied().unwrap_or(0.0);
            let candidate_count = candidate_count_for_feature(candidate, feature_id);
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{:.9}\t{}\t{:.9}\t{:.9}",
                idx,
                candidate.path_name,
                feature_id,
                name,
                length,
                sample_weight,
                candidate_count,
                candidate_weight,
                sample_weight * candidate_weight,
            )?;
        }
    }

    writeln!(out, "#section\tresult_scores")?;
    writeln!(
        out,
        "rank\tmethod\tploidy\tsimilarity\tqv\tdot\tsample_norm\tgenotype_norm\tcandidate_indices\thaplotypes\tregions\tcandidate_anchors\tcandidate_span_fractions"
    )?;
    write_report_result_rows(out, result.ploidy, &result.candidates, &result.results, &result.no_call_reason)?;

    writeln!(out, "#section\tresult_features")?;
    writeln!(
        out,
        "rank\tfeature_id\tsegment_name\tsegment_length\tsample_weight\tcandidate_weights\tgenotype_weight\tdot_contribution"
    )?;
    for (rank, genotype_result) in result.results.iter().enumerate() {
        let mut genotype_weights = BTreeMap::new();
        for &candidate_idx in &genotype_result.combination {
            for &(feature_id, weight) in &result.candidates[candidate_idx].scoring_features {
                *genotype_weights.entry(feature_id).or_insert(0.0) += weight;
            }
        }
        for (feature_id, genotype_weight) in genotype_weights {
            let (name, length) = feature(feature_id)?;
            let sample_weight = scored.get(&feature_id).copied().unwrap_or(0.0);
            let candidate_weights: Vec<String> = genotype_result
                .combination
                .iter()
                .map(|&candidate_idx| {
                    format!(
                        "{:.9}",
                        graph_candidate_weight_for_feature(
                            &result.candidates[candidate_idx],
                            feature_id
                        )
                    )
                })
                .collect();
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{:.9}\t{}\t{:.9}\t{:.9}",
                rank + 1,
                feature_id,
                name,
                length,
                sample_weight,
                candidate_weights.join(","),
                genotype_weight,
                sample_weight * genotype_weight,
            )?;
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spanning_candidate_keeps_one_copy_per_path() {
        let anchor = |q, t| syng::Anchor {
            query_pos: q,
            target_pos: t,
            node_id: (q + t) as u32,
        };
        // A 10 kb region: hits at 1-6 kb and 7-11 kb repeat the same query
        // 1 kb apart, and a hit 489 kb further is a paralog: three copies
        let hits = vec![
            (500_000, 501_000, vec![anchor(100, 500_000)], 100),
            (1_000, 6_000, vec![anchor(0, 1_000), anchor(4_000, 5_000)], 0),
            (7_000, 11_000, vec![anchor(0, 7_000), anchor(4_000, 10_000)], 0),
        ];
        let copies: Vec<_> = spanning_copies(hits, '+', 10_000, 63)
            .into_iter()
            .map(|copy| (copy.start, copy.end, copy.anchors.len()))
            .collect();
        assert_eq!(
            copies,
            [(1_000, 6_000, 2), (7_000, 11_000, 2), (500_000, 501_000, 1)]
        );
    }

    #[test]
    fn spanning_copies_join_only_collinear_hits() {
        let anchor = |q, t| syng::Anchor {
            query_pos: q,
            target_pos: t,
            node_id: (q + t) as u32,
        };
        // A 2 kb region: the alignment resumes after a 300 bp insertion
        // (query continues, diagonal +300), then a second copy 400 bp later
        // repeats the query from its start
        let hits = vec![
            (0, 1_000, vec![anchor(0, 0), anchor(900, 900)], 0),
            (
                1_300,
                2_300,
                vec![anchor(1_000, 1_300), anchor(1_900, 2_200)],
                1_000,
            ),
            (2_700, 3_700, vec![anchor(0, 2_700), anchor(900, 3_600)], 0),
        ];
        let copies: Vec<_> = spanning_copies(hits, '+', 2_000, 63)
            .into_iter()
            .map(|copy| (copy.start, copy.end, copy.anchors.len()))
            .collect();
        assert_eq!(copies, [(0, 2_300, 4), (2_700, 3_700, 2)]);
    }

    #[test]
    fn spanning_copies_skip_a_short_repeat_inside_the_alignment() {
        let anchor = |q, t| syng::Anchor {
            query_pos: q,
            target_pos: t,
            node_id: q as u32,
        };
        // A 2 kb region: a collinear run to query 901, a 2-anchor hit 216 bp
        // later repeating query 900-901 (a short tandem repeat on the path),
        // then the alignment continues on the shifted diagonal
        let hits = vec![
            (
                0,
                1_000,
                vec![
                    anchor(0, 0),
                    anchor(500, 500),
                    anchor(900, 900),
                    anchor(901, 901),
                ],
                0,
            ),
            (1_116, 1_180, vec![anchor(900, 1_116), anchor(901, 1_117)], 900),
            (
                1_400,
                2_400,
                vec![anchor(1_100, 1_400), anchor(1_900, 2_200)],
                1_100,
            ),
        ];
        let copies: Vec<_> = spanning_copies(hits, '+', 2_000, 63)
            .into_iter()
            .map(|copy| (copy.start, copy.end, copy.anchors.len()))
            .collect();
        assert_eq!(copies, [(0, 2_400, 6), (1_116, 1_180, 2)]);
    }

    #[test]
    fn unique_anchor_hits_drop_syncmers_repeated_in_the_window() {
        let anchor = |q, t, node_id| syng::Anchor {
            query_pos: q,
            target_pos: t,
            node_id,
        };
        let hit = |genome: &str, start, end, anchors| syng::HomologousIntervalWithAnchors {
            genome: genome.to_string(),
            start,
            end,
            strand: '+',
            anchors,
        };
        // Node 7 occurs twice in the window (query 0 and 9,000): its hits
        // 290 kb away carry nothing. Node 8 occurs once in the window but at
        // two places of haplotype A#1 (on two contigs): neither copy keeps it,
        // and the copy that has no other anchor is left empty. Node 9 occurs once
        // on A#1 and once on B#1, so both keep it
        let hits = vec![
            hit(
                "A#1#chr1",
                1_000,
                2_000,
                vec![
                    anchor(0, 1_000, 7),
                    anchor(500, 1_500, 8),
                    anchor(800, 1_800, 9),
                ],
            ),
            hit(
                "A#1#chr1",
                300_000,
                300_100,
                vec![anchor(9_000, 300_000, 7)],
            ),
            hit("A#1#chr2", 400_000, 400_100, vec![anchor(500, 400_000, 8)]),
            hit(
                "B#1#chr1",
                0,
                100,
                vec![anchor(0, 0, 7), anchor(800, 80, 9)],
            ),
            // Unassigned contigs of C are two haplotypes, not two places of one
            hit("C#U#ctg1", 0, 100, vec![anchor(800, 80, 9)]),
            hit("C#U#ctg2", 0, 100, vec![anchor(800, 80, 9)]),
        ];
        let by_path = unique_anchor_hits(&hits);
        let kept: Vec<_> = by_path
            .iter()
            .flat_map(|((genome, _), hits)| {
                hits.iter()
                    .map(move |(start, _, anchors, _)| (genome.as_str(), *start, anchors.len()))
            })
            .collect();
        assert_eq!(
            kept,
            [("A#1#chr1", 1_000, 1), ("A#1#chr1", 300_000, 0), ("A#1#chr2", 400_000, 0), ("B#1#chr1", 0, 1), ("C#U#ctg1", 0, 1), ("C#U#ctg2", 0, 1)]
        );
    }

    #[test]
    fn spanning_copies_cross_a_tandem_array_longer_than_the_region() {
        let anchor = |q, t| syng::Anchor {
            query_pos: q,
            target_pos: t,
            node_id: q as u32,
        };
        // A 5 kb region with one copy of a 3 kb unit, the path has three: the
        // flanks are 9 kb apart, and only hits without anchors lie between them
        let mut hits = vec![
            (0, 1_000, vec![anchor(100, 100), anchor(900, 900)], 0),
            (1_000, 4_000, Vec::new(), 1_000),
            (4_000, 7_000, Vec::new(), 1_000),
            (7_000, 10_000, Vec::new(), 1_000),
            (10_000, 11_000, vec![anchor(4_000, 10_000), anchor(4_900, 10_900)], 4_000),
        ];
        let copies = |hits: &[_]| -> Vec<_> {
            let copies = spanning_copies(hits.to_vec(), '+', 5_000, 63);
            copies.iter().map(|copy| (copy.start, copy.end, copy.anchors.len())).collect()
        };
        assert_eq!(copies(&hits), [(0, 11_000, 4)]);
        // A hit in between that begins before the first anchor starts the region again
        hits[2].3 = 0;
        assert_eq!(copies(&hits), [(0, 1_000, 2), (10_000, 11_000, 2)]);
        // Without the array the hole of 9 kb separates two copies
        hits.retain(|hit| !hit.2.is_empty());
        assert_eq!(copies(&hits), [(0, 1_000, 2), (10_000, 11_000, 2)]);
    }

    #[test]
    fn anchor_ratio_drops_weakly_anchored_copies() {
        let copy = |path, anchors| {
            let mut c = HaplotypeCandidate::new_for_test(path, 0, 1_000, '+');
            c.anchors = anchors;
            c
        };
        let mut candidates = vec![
            copy("hapA", 5572),
            copy("hapB", 316),
            copy("hapA_paralog", 48),
        ];
        retain_anchor_ratio(&mut candidates, &mut Vec::new(), 2, 0.25, 0.05, false);
        let kept: Vec<_> = candidates.iter().map(|c| c.path_name.as_str()).collect();
        assert_eq!(kept, ["hapA", "hapB"]);
    }

    #[test]
    fn nodes_outside_candidates_counts_both_gbwt_orientations() {
        let step = |signed_node, bp_pos| syng::SyngWalkStep {
            signed_node,
            bp_pos,
        };
        let mut a = HaplotypeCandidate::new_for_test("hapA", 0, 1_000, '+');
        a.oriented_walk = vec![step(1, 0), step(2, 100), step(2, 600), step(-3, 900)];
        let mut b = HaplotypeCandidate::new_for_test("hapB", 0, 1_000, '+');
        b.oriented_walk = vec![step(1, 0), step(-3, 900)];
        // GBWT counts: node 1 is in hapA and hapB only (2 x 2), node 2 is a
        // tandem pair in hapA only (2 x 2), node 3 has a third copy elsewhere
        let gbwt = |node: u32| Ok([0, 4, 4, 6][node as usize]);
        let shared = nodes_outside_candidates(&[a, b], &[], gbwt).unwrap();
        assert_eq!(shared.into_iter().collect::<Vec<_>>(), [3]);
    }

    #[test]
    fn combination_uses_one_copy_per_haplotype() {
        let copy =
            |path: &str, start| HaplotypeCandidate::new_for_test(path, start, start + 760, '+');
        let candidates = [copy("hapA", 0), copy("hapA", 1_540), copy("hapB", 0)];
        assert!(!uses_two_copies_of_one_haplotype(&candidates, &[0, 0]));
        assert!(!uses_two_copies_of_one_haplotype(&candidates, &[0, 2]));
        assert!(uses_two_copies_of_one_haplotype(&candidates, &[0, 1]));
    }

    #[test]
    fn paralog_on_another_chromosome_is_not_a_second_allele() {
        let copy = |path: &str, anchors, piece| {
            let mut c = HaplotypeCandidate::new_for_test(path, 0, 1_000, '+');
            (c.anchors, c.piece) = (anchors, piece);
            c
        };
        // A paralog on another contig: with few anchors (A), with many (B), at the end of the contig (D)
        // The allele of C is broken in three contigs
        let mut candidates = vec![
            copy("A#1#chr1", 100, None),
            copy("A#1#chr2", 49, None),
            copy("B#1#chr1", 100, None),
            copy("B#1#chr2", 60, None),
            copy("C#1#ctg1", 60, Some((0, 600))),
            copy("C#1#ctg2", 20, Some((600, 800))),
            copy("D#1#ctg1", 100, None),
        ];
        // Too small to be candidates. E and F have only such pieces, those of E are long enough together
        let piece = |path, anchors, start| {
            let mut c = copy(path, anchors, Some((start, start + 200)));
            c.query_span_fraction = 0.2;
            c
        };
        let mut cut = vec![piece("C#1#ctg3", 1, 800), piece("D#1#ctg2", 1, 800), piece("E#1#ctg1", 1, 0), piece("E#1#ctg2", 3, 800), piece("F#1#ctg1", 9, 0)];
        retain_anchor_ratio(&mut candidates, &mut cut, 2, 0.25, 0.02, false);
        assert_eq!(cut.iter().map(|c| c.path_name.as_str()).collect::<Vec<_>>(), ["F#1#ctg1"]);
        let names = |copies: &[HaplotypeCandidate]| copies.iter().map(|c| c.path_name.clone()).collect::<Vec<_>>();
        assert_eq!(names(&candidates), ["A#1#chr1", "B#1#chr1", "B#1#chr2", "C#1#ctg1", "D#1#ctg1", "E#1#ctg2"]);
        assert_eq!(names(&candidates[3].rest), ["C#1#ctg2", "C#1#ctg3"]);
        assert_eq!(names(&candidates[5].rest), ["E#1#ctg1"]);
        assert_eq!(candidates[5].columns()[0].split(';').count(), 2);
        assert!(uses_two_copies_of_one_haplotype(&candidates, &[1, 2]));
        assert!(!uses_two_copies_of_one_haplotype(&candidates, &[0, 1]));
    }

    #[test]
    fn sqrt_idf_weights_nodes_by_rarity() {
        let cand = |name: &str, nodes: &[u32]| GraphHaplotypeCandidate {
            path_name: name.to_string(),
            start: 0,
            end: 1,
            strand: '+',
            anchors: 0,
            query_span_fraction: 1.0,
            features: Vec::new(),
            scoring_features: nodes.iter().map(|&n| (n, 1.0)).collect(),
            single_similarity: 0.0,
        };
        // node 1 on all 4 paths (w = 0), node 2 on one (w = ln 4), node 3 on none
        let mut cands = [cand("a", &[1, 2]), cand("b", &[1]), cand("c", &[1]), cand("d", &[1])];
        let sample: FxHashMap<u32, f64> = [(1, 2.0), (2, 2.0), (3, 2.0)].into_iter().collect();
        let w = idf_weight_vectors(&mut cands, &sample, GraphNodeWeight::SqrtIdf, "t").unwrap();
        let w2 = 4f64.ln().sqrt();
        assert_eq!(cands[0].scoring_features, [(1, 0.0), (2, w2)]);
        assert_eq!((w[&1], w[&2], w[&3]), (0.0, 2.0 * w2, 0.0));
    }

    #[test]
    fn syng_sqrt_idf_favours_rare_syncmers() {
        let cand = |name: &str, features: Vec<(u32, u64)>| {
            let mut c = HaplotypeCandidate::new_for_test(name, 0, 100, '+');
            c.features = features;
            c
        };
        // syncmer 1 on all 3 candidates, 2 on "a" only, 3 on "b" and "c", 4 on "c" only
        let mk = || vec![cand("a", vec![(1, 5), (2, 1)]), cand("b", vec![(1, 5), (3, 1)]), cand("c", vec![(1, 5), (3, 1), (4, 1)])];
        let sample: FxHashMap<u32, u64> = [(1, 10), (2, 2), (3, 3)].into_iter().collect();
        let query = SyngCosigtQuery {
            target_range: "t",
            candidate_mode: CandidateMode::Overlapping,
            ploidy: 1,
            top_n: 1,
            candidate_top_k: 0,
            max_combinations: 1000,
            syng_padding: 0,
            syng_extension: 0,
            min_anchors: 0,
            min_span_fraction: 0.0,
            min_anchor_ratio: 0.0,
            keep_shared_nodes: false,
            keep_ties: false,
            node_weight: GraphNodeWeight::SqrtIdf,
            sample_edges: None,
        };
        let best = |c: &[HaplotypeCandidate], r: &[CosigtResult]| c[r[0].combination[0]].path_name.clone();
        let mut c = mk();
        let (r, _) = rank_cosigt(&mut c, &sample, &query).unwrap();
        assert_eq!(best(&c, &r), "b");
        let mut c = mk();
        let (r, ..) = rank_syng_sqrt_idf(&mut c, &sample, &query, "t").unwrap();
        assert_eq!(best(&c, &r), "a");
        // sample only on syncmer 1 (weight 0): unweighted cosine, not a no-call
        let mut c = mk();
        let (r, ..) = rank_syng_sqrt_idf(&mut c, &[(1, 10)].into_iter().collect(), &query, "t").unwrap();
        assert!(!r.is_empty());
    }

    const TWO_HAP_GFA: &str = "\
H\tVN:Z:1.0
S\t1\tA
S\t2\tC
S\t3\tG
S\t4\tT
P\th1\t1+,2+,4+\t*
P\th2\t1+,3+,4+\t*
";

    fn write_pack(dir: &Path, rows: &[(u32, u64)], with_metadata: bool) -> PathBuf {
        let path = dir.join("sample.pack.tsv");
        let mut text = String::new();
        if with_metadata {
            text.push_str("#feature_space\tgfa-segment\n");
            text.push_str("#feature_id_mode\tsegment-name\n");
        }
        text.push_str("#node_id\tcount\n");
        for (node_id, count) in rows {
            text.push_str(&format!("{node_id}\t{count}\n"));
        }
        std::fs::write(&path, text).unwrap();
        path
    }

    fn graph_config<'a>(
        gfa: &'a str,
        pack_path: &'a str,
        contribution_model: GraphContributionModel,
    ) -> GraphCosigtConfig<'a> {
        GraphCosigtConfig {
            graph_source: GraphSource::Query {
                gfa,
                description: "unit-test",
                build_command: None,
                default_target_path: None,
            },
            method: ScoringMethod::Cos,
            pack_path,
            target_path: None,
            pack_feature_space: None,
            pack_graph_id: None,
            feature_id_mode: GraphFeatureIdMode::SegmentName,
            contribution_model,
            node_mask: GraphNodeMask::None,
            node_weight: GraphNodeWeight::None,
            edge_gaf: None,
            emit_report_path: None,
            ploidy: 2,
            top_n: 5,
            candidate_top_k: 0,
            max_combinations: 100,
        }
    }

    #[test]
    fn parses_p_line_paths_and_extracts_intervals() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\tAAAA
S\t2\tCC
S\t3\tG
P\tref\t1+,2+,3+\t*
P\talt\t1+,3+\t*
";
        let graph = parse_normalized_gfa(
            gfa,
            "test",
            None,
            None,
            FeatureSpace::GfaSegment.as_str(),
            GraphFeatureIdMode::SegmentName,
        )
        .unwrap();
        assert_eq!(graph.segments.len(), 3);
        assert_eq!(graph.paths[graph.path_name_to_index["ref"]].length, 7);

        let (candidates, region, target) =
            collect_graph_candidates(&graph, Some("ref:2-6"), GraphContributionModel::Raw).unwrap();
        assert_eq!(region, "ref:2-6");
        assert_eq!(target.as_deref(), Some("ref"));
        let ref_candidate = candidates
            .iter()
            .find(|candidate| candidate.path_name == "ref")
            .unwrap();
        assert_eq!(ref_candidate.features, vec![(1, 1), (2, 1), (3, 1)]);
        assert_eq!(ref_candidate.anchors, 3);
        assert!((ref_candidate.query_span_fraction - 1.0).abs() < 1e-9);
    }

    #[test]
    fn region_outside_the_graph_is_an_error() {
        let gfa = "S\t1\tAAAA\nP\tref#1#chr:1000-1004\t1+\t*\n";
        let mode = GraphFeatureIdMode::SegmentName;
        let graph = parse_normalized_gfa(gfa, "test", None, None, FeatureSpace::GfaSegment.as_str(), mode).unwrap();
        let region = |r| collect_graph_candidates(&graph, Some(r), GraphContributionModel::Raw);
        assert!(region("ref#1#chr:990-1010").is_ok());
        assert!(region("ref#1#chr:1004-1010").is_err());
    }

    #[test]
    fn star_segments_use_ln_tags_for_candidate_intervals_and_weights() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\t*\tLN:i:4
S\t2\t*\tLN:i:6
S\t3\tA
P\tref\t1+,2+,3+\t*
P\talt\t1+,3+\t*
";
        let graph = parse_normalized_gfa(
            gfa,
            "test",
            None,
            None,
            FeatureSpace::GfaSegment.as_str(),
            GraphFeatureIdMode::SegmentName,
        )
        .unwrap();
        assert_eq!(graph.segments[0].length, 4);
        assert_eq!(graph.segments[1].length, 6);
        assert_eq!(graph.paths[graph.path_name_to_index["ref"]].length, 11);

        let (candidates, region, target) = collect_graph_candidates(
            &graph,
            Some("ref:3-7"),
            GraphContributionModel::LengthNormalized,
        )
        .unwrap();
        assert_eq!(region, "ref:3-7");
        assert_eq!(target.as_deref(), Some("ref"));

        let ref_candidate = candidates
            .iter()
            .find(|candidate| candidate.path_name == "ref")
            .unwrap();
        assert_eq!(ref_candidate.features, vec![(1, 1), (2, 1), (3, 1)]);
        assert_eq!(ref_candidate.anchors, 3);
        assert_eq!(ref_candidate.scoring_features, vec![(1, 1.0), (2, 1.0), (3, 1.0)]);
    }

    #[test]
    fn repeated_gfa_path_steps_are_counted_in_candidate_vectors() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\tA
S\t2\tCC
S\t3\tG
P\tsingle\t1+,2+,3+\t*
P\tduplicated\t1+,2+,2+,3+\t*
";
        let graph = parse_normalized_gfa(
            gfa,
            "test",
            None,
            None,
            FeatureSpace::GfaSegment.as_str(),
            GraphFeatureIdMode::SegmentName,
        )
        .unwrap();

        let (candidates, _, _) =
            collect_graph_candidates(&graph, None, GraphContributionModel::Raw).unwrap();
        let duplicated = candidates
            .iter()
            .find(|candidate| candidate.path_name == "duplicated")
            .unwrap();

        assert_eq!(duplicated.features, vec![(1, 1), (2, 2), (3, 1)]);
        assert_eq!(
            duplicated.scoring_features,
            vec![(1, 1.0), (2, 2.0), (3, 1.0)]
        );
        assert_eq!(duplicated.anchors, 4);
    }

    #[test]
    fn parses_w_line_walks_as_pansn_paths() {
        let gfa = "\
H\tVN:Z:1.1
S\t1\tAC
S\t2\tGGG
S\t3\tTA
W\tsample\t0\tref\t0\t4\t>1>3
W\tsample\t0\tins\t10\t17\t>1>2>3
";
        let graph = parse_normalized_gfa(
            gfa,
            "test",
            None,
            None,
            FeatureSpace::GfaSegment.as_str(),
            GraphFeatureIdMode::SegmentName,
        )
        .unwrap();
        assert!(graph.path_name_to_index.contains_key("sample#0#ref"));
        assert!(graph.path_name_to_index.contains_key("sample#0#ins"));

        let (candidates, region, _) = collect_graph_candidates(
            &graph,
            Some("sample#0#ins:12-15"),
            GraphContributionModel::Raw,
        )
        .unwrap();
        assert_eq!(region, "sample#0#ins:12-15");
        let ins = candidates
            .iter()
            .find(|candidate| candidate.path_name == "sample#0#ins")
            .unwrap();
        assert_eq!(ins.features, vec![(1, 1), (2, 1), (3, 1)]);
        assert_eq!(ins.anchors, 3);
    }

    #[test]
    fn target_path_named_with_range_and_candidates_on_whole_paths() {
        let gfa = "S\t1\tAAAA\nS\t2\tCC\nS\t3\tGGGGGG\nP\tref:10-16\t1+,2+\t*\nP\talt:5-17\t1+,3+,2+\t*\n";
        let graph = parse_normalized_gfa(
            gfa,
            "test",
            None,
            None,
            FeatureSpace::GfaSegment.as_str(),
            GraphFeatureIdMode::SegmentName,
        )
        .unwrap();
        let (_, region, target) =
            collect_graph_candidates(&graph, Some("ref:10-16"), GraphContributionModel::Raw).unwrap();
        assert_eq!((region.as_str(), target.as_deref()), ("ref:10-16", Some("ref:10-16")));
        let (candidates, region, _) =
            collect_graph_candidates(&graph, Some("ref:10-16:0-4"), GraphContributionModel::Raw).unwrap();
        assert_eq!(region, "ref:10-16:0-4");
        let alt = candidates.iter().find(|c| c.path_name == "alt:5-17").unwrap();
        assert_eq!((alt.start, alt.end, alt.features.len()), (0, 12, 3));
        // a region of the sequence, and a sequence without paths
        let target = |spec| collect_graph_candidates(&graph, Some(spec), GraphContributionModel::Raw);
        assert_eq!(target("ref:8-20").unwrap().1, "ref:8-20");
        assert!(target("re:8-20").is_err());
    }

    #[test]
    fn synthetic_graph_calls_expected_heterozygote() {
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (2, 1), (3, 1), (4, 2)], true);
        let config = graph_config(
            TWO_HAP_GFA,
            pack.to_str().unwrap(),
            GraphContributionModel::Raw,
        );
        let result = compute_graph_cosigt(&config).unwrap();
        let best = &result.results[0];
        let best_haps: Vec<&str> = best
            .combination
            .iter()
            .map(|&idx| result.candidates[idx].path_name.as_str())
            .collect();
        assert_eq!(best_haps, vec!["h1", "h2"]);
        assert!((best.similarity - 1.0).abs() < 1e-9);
    }

    #[test]
    fn repeat_node_mask_drops_collapsed_repeat_coverage() {
        // h2 visits node 3 twice; reads of the h1/h2 sample pile up on it (4x)
        let gfa = "H\tVN:Z:1.0\nS\t1\tA\nS\t2\tC\nS\t3\tG\nS\t4\tT\nP\th1\t1+,2+,4+\t*\nP\th2\t1+,3+,3+,4+\t*\n";
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (2, 1), (3, 4), (4, 2)], true);
        let mut config = graph_config(gfa, pack.to_str().unwrap(), GraphContributionModel::Raw);
        for (mask, masked, call) in [
            (GraphNodeMask::None, 0, ["h2", "h2"]),
            (GraphNodeMask::Repeat, 1, ["h1", "h2"]),
        ] {
            config.node_mask = mask;
            let result = compute_graph_cosigt(&config).unwrap();
            let haps: Vec<&str> = result.results[0]
                .combination
                .iter()
                .map(|&i| result.candidates[i].path_name.as_str())
                .collect();
            assert_eq!((result.masked_nodes, haps), (masked, call.to_vec()));
        }
    }

    #[test]
    fn edge_features_separate_candidates_with_equal_nodes_in_different_order() {
        let gfa = "H\tVN:Z:1.0\nS\t1\tA\nS\t2\tC\nS\t3\tG\nS\t4\tT\nP\th1\t1+,2+,3+,4+\t*\nP\th2\t1+,3+,2+,4+\t*\n";
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (2, 2), (3, 2), (4, 2)], true);
        let gaf = dir.path().join("reads.gaf");
        std::fs::write(&gaf, "r1\t4\t0\t4\t+\t>1>3>2>4\t4\t0\t4\t4\t4\t60\nr2\t2\t0\t2\t+\t<2<3\t2\t0\t2\t2\t2\t60\n").unwrap();
        let mut config = graph_config(gfa, pack.to_str().unwrap(), GraphContributionModel::Raw);
        for (edge_gaf, call) in [(None, ["h1", "h1"]), (gaf.to_str(), ["h2", "h2"])] {
            config.edge_gaf = edge_gaf;
            let result = compute_graph_cosigt(&config).unwrap();
            let haps: Vec<&str> = result.results[0].combination.iter().map(|&i| result.candidates[i].path_name.as_str()).collect();
            assert_eq!(haps, call.to_vec());
        }
    }

    #[test]
    fn zero_coverage_sample_is_a_no_call() {
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 0), (2, 0), (3, 0), (4, 0)], true);
        let config = graph_config(TWO_HAP_GFA, pack.to_str().unwrap(), GraphContributionModel::Raw);
        assert!(compute_graph_cosigt(&config).unwrap().results.is_empty());
    }

    #[test]
    fn synthetic_graph_calls_expected_homozygote() {
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (3, 2), (4, 2)], true);
        let config = graph_config(
            TWO_HAP_GFA,
            pack.to_str().unwrap(),
            GraphContributionModel::Raw,
        );
        let result = compute_graph_cosigt(&config).unwrap();
        let best = &result.results[0];
        let best_haps: Vec<&str> = best
            .combination
            .iter()
            .map(|&idx| result.candidates[idx].path_name.as_str())
            .collect();
        assert_eq!(best_haps, vec!["h2", "h2"]);
        assert!((best.similarity - 1.0).abs() < 1e-9);
    }

    #[test]
    fn prebuilt_gfa_and_query_graph_sources_are_equivalent() {
        let dir = tempfile::tempdir().unwrap();
        let gfa_path = dir.path().join("locus.gfa");
        std::fs::write(&gfa_path, TWO_HAP_GFA).unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (2, 1), (3, 1), (4, 2)], true);
        let pack_path = pack.to_str().unwrap();
        let prebuilt = GraphCosigtConfig {
            graph_source: GraphSource::Gfa {
                path: gfa_path.to_str().unwrap(),
            },
            method: ScoringMethod::Cos,
            pack_path,
            target_path: None,
            pack_feature_space: None,
            pack_graph_id: None,
            feature_id_mode: GraphFeatureIdMode::SegmentName,
            contribution_model: GraphContributionModel::Raw,
            node_mask: GraphNodeMask::None,
            node_weight: GraphNodeWeight::None,
            edge_gaf: None,
            emit_report_path: None,
            ploidy: 2,
            top_n: 5,
            candidate_top_k: 0,
            max_combinations: 100,
        };
        let query = graph_config(TWO_HAP_GFA, pack_path, GraphContributionModel::Raw);

        let prebuilt_result = compute_graph_cosigt(&prebuilt).unwrap();
        let query_result = compute_graph_cosigt(&query).unwrap();

        assert_eq!(
            prebuilt_result.results[0].combination,
            query_result.results[0].combination
        );
        assert!(
            (prebuilt_result.results[0].similarity - query_result.results[0].similarity).abs()
                < 1e-12
        );
    }

    #[test]
    fn render_bundle_graph_source_calls_expected_heterozygote() {
        use crate::render_bundle::{
            write_manifest, write_translation_binary, RenderBundlePaths, RenderManifest,
            RenderTranslationTables, RenderedPathRecord, StepTranslationRecord,
        };
        use crate::sequence_namespace::{SequenceNamespace, SourceInterval};

        let dir = tempfile::tempdir().unwrap();
        let paths = RenderBundlePaths::new(dir.path());
        std::fs::write(&paths.graph_gfa, TWO_HAP_GFA).unwrap();
        let mut namespace = SequenceNamespace::new();
        let source_id = namespace.add_sequence("source", 3);
        let tables = RenderTranslationTables {
            namespace,
            rendered_paths: vec![RenderedPathRecord {
                rendered_path_id: 0,
                rendered_name: "h1".to_string(),
                source_interval: SourceInterval::new(source_id, 0, 3, '+').unwrap(),
                gbwt_path_id: None,
            }],
            step_samples: vec![
                StepTranslationRecord {
                    rendered_path_id: 0,
                    rendered_step: 0,
                    source_bp: 0,
                    feature_id: 1,
                    orientation: '+',
                },
                StepTranslationRecord {
                    rendered_path_id: 0,
                    rendered_step: 1,
                    source_bp: 1,
                    feature_id: 2,
                    orientation: '+',
                },
                StepTranslationRecord {
                    rendered_path_id: 0,
                    rendered_step: 2,
                    source_bp: 2,
                    feature_id: 4,
                    orientation: '+',
                },
            ],
        };
        let manifest = RenderManifest::new_local_graph(
            "unit-test".to_string(),
            "source-index".to_string(),
            "source:0-3".to_string(),
            &paths,
            1,
            1,
            tables.step_samples.len(),
        );
        write_manifest(&paths.manifest, &manifest).unwrap();
        write_translation_binary(&paths.translation, &tables).unwrap();

        let pack = write_pack(dir.path(), &[(1, 2), (2, 1), (3, 1), (4, 2)], true);
        let config = GraphCosigtConfig {
            graph_source: GraphSource::RenderBundle {
                path: dir.path().to_str().unwrap(),
            },
            method: ScoringMethod::Cos,
            pack_path: pack.to_str().unwrap(),
            target_path: None,
            pack_feature_space: None,
            pack_graph_id: None,
            feature_id_mode: GraphFeatureIdMode::SegmentName,
            contribution_model: GraphContributionModel::Raw,
            node_mask: GraphNodeMask::None,
            node_weight: GraphNodeWeight::None,
            edge_gaf: None,
            emit_report_path: None,
            ploidy: 2,
            top_n: 5,
            candidate_top_k: 0,
            max_combinations: 100,
        };

        let result = compute_graph_cosigt(&config).unwrap();
        assert_eq!(result.region_name, "h1:0-3");
        let best_haps: Vec<&str> = result.results[0]
            .combination
            .iter()
            .map(|&idx| result.candidates[idx].path_name.as_str())
            .collect();
        assert_eq!(best_haps, vec!["h1", "h2"]);
    }

    #[test]
    fn length_normalized_model_changes_variable_length_node_weights() {
        let gfa = "\
H\tVN:Z:1.0
S\t1\tA
S\t2\tAAAAAAAAAA
S\t3\tC
P\tlong\t2+,3+\t*
P\tshort\t1+,3+\t*
";
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 1), (2, 1), (3, 1)], true);
        let mut raw = graph_config(gfa, pack.to_str().unwrap(), GraphContributionModel::Raw);
        raw.ploidy = 1;
        let raw_result = compute_graph_cosigt(&raw).unwrap();
        let mut normalized = graph_config(
            gfa,
            pack.to_str().unwrap(),
            GraphContributionModel::LengthNormalized,
        );
        normalized.ploidy = 1;
        let normalized_result = compute_graph_cosigt(&normalized).unwrap();

        assert_eq!(raw_result.sample_weights[&2], 1.0);
        assert!((normalized_result.sample_weights[&2] - 0.1).abs() < 1e-12);
        let raw_best = raw_result.candidates[raw_result.results[0].combination[0]]
            .path_name
            .as_str();
        let normalized_best = normalized_result.candidates
            [normalized_result.results[0].combination[0]]
            .path_name
            .as_str();
        assert_eq!(raw_best, "long");
        assert_eq!(normalized_best, "short");
    }

    #[test]
    fn graph_pack_requires_feature_space_declaration() {
        let dir = tempfile::tempdir().unwrap();
        let pack = write_pack(dir.path(), &[(1, 2), (2, 1), (3, 1), (4, 2)], false);
        let config = graph_config(
            TWO_HAP_GFA,
            pack.to_str().unwrap(),
            GraphContributionModel::Raw,
        );
        let err = compute_graph_cosigt(&config).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(err
            .to_string()
            .contains("graph genotype packs must declare"));
    }
}
