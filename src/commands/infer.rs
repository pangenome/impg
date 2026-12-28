use clap::ValueEnum;
use log::{info, warn};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::commands::{genotype, graph, partition, with_path};
use crate::genotyping::{FeatureSpace, ScoringMethod};
use crate::graph::reverse_complement;
use crate::pack;
use crate::sequence_index::{SequenceIndex, UnifiedSequenceIndex};
use crate::sequence_namespace::PanSn;
use crate::syng;
use crate::{EngineOpts, GfaEngine, SyngImpgWrapper};

#[derive(Debug, Clone)]
pub struct InferTarget {
    pub partition: String,
    pub chrom: String,
    pub start: i32,
    pub end: i32,
    pub name: String,
}

#[derive(Debug, Clone)]
pub struct PartitionDiscoveryConfig<'a> {
    pub window_size: usize,
    pub merge_distance: i32,
    pub starting_sequences_file: Option<&'a str>,
    pub selection_mode: &'a str,
    pub min_missing_size: i32,
    pub min_boundary_distance: i32,
    pub syng_padding: u64,
    pub syng_min_chain_anchors: usize,
    pub syng_min_chain_fraction: f64,
    pub rehome_singletons: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StitchMode {
    /// Emit independent local calls only.
    None,
    /// Stitch retained local calls into phased mosaics with a beam search.
    Beam,
}

pub struct InferConfig<'a> {
    pub syng_prefix: &'a str,
    pub pack_path: &'a str,
    pub targets: Vec<InferTarget>,
    pub discovery: Option<PartitionDiscoveryConfig<'a>>,
    pub candidate_mode: genotype::CandidateMode,
    pub ploidy: usize,
    pub top_n: usize,
    pub candidate_top_k: usize,
    pub max_combinations: u64,
    pub syng_padding: u64,
    pub syng_extension: u64,
    pub min_anchors: usize,
    pub min_span_fraction: f64,
    pub min_anchor_ratio: f64,
    pub keep_shared_nodes: bool,
    pub node_weight: genotype::GraphNodeWeight,
    pub gaf_path: Option<&'a str>,
    /// Add adjacent syncmer pairs (edges) of the `gaf_path` read walks to the cosine features.
    pub edge_features: bool,
    pub stitch: StitchMode,
    pub phase_block_size: usize,
    pub stitch_beam: usize,
    pub switch_penalty: f64,
    pub stitch_gap: u64,
    pub read_link_weight: f64,
    pub min_read_link_anchors: usize,
    /// Span (bp) of node starts a read or candidate walk may skip after a
    /// mismatch before the two must line up again (the syncmers one sequencing
    /// error removes); `None` = one syncmer length of the index
    pub read_resync_bp: Option<u64>,
    pub strict_stitch: bool,
    /// Report of the scoring, for one region
    pub emit_report: Option<&'a str>,
    pub emit_mosaic: Option<&'a str>,
    pub emit_fasta: Option<&'a str>,
    pub emit_gfa: Option<&'a str>,
    pub sequence_index: Option<&'a UnifiedSequenceIndex>,
}

impl InferConfig<'_> {
    fn stitches(&self) -> bool {
        self.stitch == StitchMode::Beam
            || self.emit_mosaic.is_some()
            || self.emit_fasta.is_some()
            || self.emit_gfa.is_some()
    }
}

#[derive(Debug)]
pub struct LocalCallSet {
    pub target: InferTarget,
    pub output: Option<genotype::SyngCosigtOutput>,
    pub error: Option<String>,
}

#[derive(Debug, Clone)]
struct OrderedState {
    result_idx: usize,
    candidates: Vec<usize>,
    emission: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct CandidateKey {
    call_idx: usize,
    candidate_idx: usize,
}

#[derive(Debug, Clone, Copy)]
struct WalkOccurrence {
    key: CandidateKey,
    /// Contig of the candidate
    piece: u32,
    position: u32,
}

#[derive(Debug, Default, Clone)]
struct LinkEvidence {
    read_weight: f64,
    anchor_weight: f64,
}

#[derive(Debug, Default)]
struct ReadWalkEvidence {
    candidate_support: FxHashMap<CandidateKey, LinkEvidence>,
    links: FxHashMap<(CandidateKey, CandidateKey), LinkEvidence>,
    records: u64,
    records_with_candidate_hits: u64,
    candidate_hits: u64,
    linked_read_pairs: u64,
}

#[derive(Debug, Default, Clone)]
struct CandidateEmissionScore {
    read_weight: f64,
    anchor_weight: f64,
    reward: f64,
}

#[derive(Debug, Clone)]
struct PhaseTransitionScore {
    kind: TransitionKind,
    cost: f64,
    read_link_reads: f64,
    read_link_anchors: f64,
    read_link_reward: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TransitionKind {
    Start,
    Continue,
    Recombine,
    Uncertain,
}

impl TransitionKind {
    fn as_str(self) -> &'static str {
        match self {
            TransitionKind::Start => "start",
            TransitionKind::Continue => "continue",
            TransitionKind::Recombine => "recombine",
            TransitionKind::Uncertain => "uncertain",
        }
    }
}

#[derive(Debug, Clone)]
struct MosaicStep {
    call_idx: usize,
    state: OrderedState,
    transitions: Vec<PhaseTransitionScore>,
}

#[derive(Debug, Clone)]
struct MosaicPath {
    score: f64,
    steps: Vec<MosaicStep>,
}

/// `join_gap`: group rows by partition (BED column 4); each run of rows on
/// one sequence of the first row's haplotype (PanSN `sample#haplotype`, else
/// the first row's sequence), gaps at most `join_gap`, is a target.
fn parse_bed_like(path: &str, join_gap: Option<u64>) -> io::Result<Vec<InferTarget>> {
    let group_partitions = join_gap.is_some();
    let file = File::open(path).map_err(|e| io::Error::new(e.kind(), format!("'{path}': {e}")))?;
    let reader = BufReader::new(file);
    let mut targets = Vec::new();
    let mut rows_by_partition: BTreeMap<String, Vec<InferTarget>> = BTreeMap::new();

    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("BED line {} has fewer than 3 fields", line_no + 1),
            ));
        }
        let start = fields[1].parse::<i32>().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid BED start on line {}: {}", line_no + 1, e),
            )
        })?;
        let end = fields[2].parse::<i32>().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid BED end on line {}: {}", line_no + 1, e),
            )
        })?;
        if start < 0 || end <= start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "invalid BED range on line {}: {}-{}",
                    line_no + 1,
                    start,
                    end
                ),
            ));
        }
        let name = fields
            .get(3)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && *s != ".")
            .map(str::to_string)
            .unwrap_or_else(|| format!("{}:{}-{}", fields[0], start, end));
        let partition = if group_partitions {
            name.clone()
        } else {
            format!("{}", targets.len())
        };
        let target = InferTarget {
            partition: partition.clone(),
            chrom: fields[0].to_string(),
            start,
            end,
            name,
        };
        if group_partitions {
            rows_by_partition.entry(partition).or_default().push(target);
        } else {
            targets.push(target);
        }
    }

    let gap = join_gap.unwrap_or(0);
    let haplotype = |chrom: &str| {
        PanSn::parse(chrom).map_or_else(|| chrom.to_string(), |p| p.sample + "#" + &p.haplotype)
    };
    let (n_partitions, mut n_used, mut n_other) = (rows_by_partition.len(), 0, 0);
    let mut first_haplotypes: BTreeMap<String, usize> = BTreeMap::new();
    for (partition, rows) in rows_by_partition {
        let reference = haplotype(&rows[0].chrom);
        let (mut on_ref, other): (Vec<InferTarget>, Vec<InferTarget>) = rows
            .into_iter()
            .partition(|r| haplotype(&r.chrom) == reference);
        n_used += on_ref.len();
        n_other += other.len();
        *first_haplotypes.entry(reference).or_default() += 1;
        on_ref.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.start.cmp(&b.start)));
        let mut blocks: Vec<InferTarget> = Vec::new();
        for row in on_ref {
            match blocks.last_mut() {
                // Saturation keeps the comparison exact
                Some(last)
                    if last.chrom == row.chrom
                        && (row.start as u64) <= (last.end as u64).saturating_add(gap) =>
                {
                    last.end = last.end.max(row.end);
                }
                _ => blocks.push(row),
            }
        }
        let n = blocks.len();
        for (i, mut block) in blocks.into_iter().enumerate() {
            if n > 1 {
                block.partition = format!("{partition}#part{i}");
                block.name = format!("{}#part{i}", block.name);
            }
            targets.push(block);
        }
    }
    if group_partitions {
        info!(
            "{path}: {n_partitions} partitions, first rows on haplotypes {first_haplotypes:?}; {n_used} rows on the first row's haplotype typed as {} windows, {n_other} rows on other haplotypes not typed",
            targets.len()
        );
        // Stitch adjacent windows: order by position, not partition label
        targets.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.start.cmp(&b.start)));
    }
    Ok(targets)
}

pub fn parse_target_range(target_range: &str) -> io::Result<InferTarget> {
    let (chrom, (start, end), name) = partition::parse_target_range(target_range)?;
    Ok(InferTarget {
        partition: "0".to_string(),
        chrom,
        start,
        end,
        name,
    })
}

pub fn parse_target_bed(path: &str) -> io::Result<Vec<InferTarget>> {
    parse_bed_like(path, None)
}

pub fn parse_partitions(path: &str, join_gap: u64) -> io::Result<Vec<InferTarget>> {
    parse_bed_like(path, Some(join_gap))
}

fn temp_partition_dir() -> io::Result<PathBuf> {
    let stamp = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_err(io::Error::other)?
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "impg-infer-partitions-{}-{stamp}",
        std::process::id()
    ));
    fs::create_dir_all(&dir)?;
    Ok(dir)
}

fn discover_partitions(
    syng_prefix: &str,
    discovery: &PartitionDiscoveryConfig<'_>,
) -> io::Result<Vec<InferTarget>> {
    let temp_dir = temp_partition_dir()?;
    let temp_dir_str = temp_dir.to_string_lossy().to_string();
    let syng_index = syng::SyngIndex::load(syng_prefix, syng::SyncmerParams::default())?;
    let seq_index = syng_index.build_seq_index();
    let wrapper = {
        let base = SyngImpgWrapper::new(syng_index, seq_index, discovery.syng_padding);
        if discovery.syng_min_chain_anchors > 0 {
            base.with_chain_filter(
                discovery.syng_min_chain_anchors,
                discovery.syng_min_chain_fraction,
            )
        } else {
            base
        }
    };
    let engine_config = EngineOpts {
        engine: GfaEngine::Poa,
        syng_gfa_mode: None,
        syng_params: None,
        syng_gfa_frequency_mask: crate::commands::syng2gfa::SyngGfaFrequencyMask::disabled(),
        pipeline: graph::GraphBuildConfig::default(),
        target_poa_lengths: vec![700, 1100],
        max_node_length: 100,
        poa_padding_fraction: 0.001,
        partition_size: None,
        crush_config: None,
        smooth_after_crush: None,
        graph_sort_pipeline: None,
    };

    info!(
        "Discovering inference partitions with window_size={} merge_distance={}",
        discovery.window_size, discovery.merge_distance
    );
    partition::partition_alignments(
        &wrapper,
        discovery.window_size,
        discovery.starting_sequences_file,
        discovery.selection_mode,
        discovery.merge_distance,
        None,
        discovery.min_missing_size,
        discovery.min_boundary_distance,
        false,
        1,
        0,
        0,
        "bed",
        Some(&temp_dir_str),
        None,
        None,
        false,
        false,
        false,
        false,
        &engine_config,
        discovery.rehome_singletons,
    )?;

    let partitions_path = temp_dir.join("partitions.bed");
    let result = parse_partitions(
        partitions_path.to_str().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "temporary path is not UTF-8")
        })?,
        discovery.merge_distance.max(0) as u64,
    );
    fs::remove_dir_all(&temp_dir).ok();
    result
}

fn target_range_string(target: &InferTarget) -> String {
    format!("{}:{}-{}", target.chrom, target.start, target.end)
}

fn resolve_targets(config: &InferConfig<'_>) -> io::Result<Vec<InferTarget>> {
    let targets = if config.targets.is_empty() {
        let discovery = config.discovery.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "impg genotype requires --target-range, --target-bed, --partitions, or discovery settings",
            )
        })?;
        discover_partitions(config.syng_prefix, discovery)?
    } else {
        config.targets.clone()
    };

    if targets.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no inference targets were found",
        ));
    }
    Ok(targets)
}

fn split_phase_blocks(targets: Vec<InferTarget>, block_size: usize) -> Vec<InferTarget> {
    if block_size == 0 {
        return targets;
    }

    let mut blocks = Vec::new();
    for target in targets {
        let len = target.end.saturating_sub(target.start) as usize;
        if len <= block_size {
            blocks.push(target);
            continue;
        }

        let mut block_start = target.start;
        let mut block_idx = 0usize;
        while block_start < target.end {
            let block_end = block_start
                .saturating_add(block_size.min(i32::MAX as usize) as i32)
                .min(target.end);
            blocks.push(InferTarget {
                partition: format!("{}#block{}", target.partition, block_idx),
                chrom: target.chrom.clone(),
                start: block_start,
                end: block_end,
                name: format!("{}#block{}", target.name, block_idx),
            });
            block_start = block_end;
            block_idx += 1;
        }
    }
    blocks
}

fn compute_local_call_sets(
    syng_index: &syng::SyngIndex,
    coverage: &pack::Coverage,
    targets: &[InferTarget],
    config: &InferConfig<'_>,
    sample_edges: Option<&FxHashMap<(i64, i64), f64>>,
) -> io::Result<Vec<LocalCallSet>> {
    let mut call_sets = Vec::with_capacity(targets.len());
    for target in targets {
        let target_range = target_range_string(target);
        let query = genotype::SyngCosigtQuery {
            target_range: &target_range,
            candidate_mode: config.candidate_mode,
            ploidy: config.ploidy,
            top_n: config.top_n,
            candidate_top_k: config.candidate_top_k,
            max_combinations: config.max_combinations,
            syng_padding: config.syng_padding,
            syng_extension: config.syng_extension,
            min_anchors: config.min_anchors,
            min_span_fraction: config.min_span_fraction,
            min_anchor_ratio: config.min_anchor_ratio,
            keep_shared_nodes: config.keep_shared_nodes,
            keep_ties: config.stitches(),
            node_weight: config.node_weight,
            sample_edges,
        };
        let result = genotype::compute_syng_cosigt(syng_index, coverage, &query);
        if let Some(path) = config.emit_report {
            let mut report = BufWriter::new(File::create(path).map_err(with_path(path))?);
            match &result {
                Ok(output) => genotype::write_syng_cosigt_report(&mut report, config.syng_prefix, config.pack_path, &query, coverage, output)?,
                Err(e) => writeln!(report, "#impg genotype report\n#format\tsectioned-tsv-v1\n#no_call\t{e}")?,
            }
            report.flush()?;
        }
        let (output, error) = match result {
            Ok(output) if output.results.is_empty() => (None, Some(output.no_call_reason)),
            Ok(output) => (Some(output), None),
            Err(e) => (None, Some(e.to_string().replace('\t', " "))),
        };
        if let Some(reason) = &error {
            warn!("{target_range}: NO_CALL for sample {}: {reason}", config.pack_path);
        }
        call_sets.push(LocalCallSet { target: target.clone(), output, error });
    }
    Ok(call_sets)
}

fn write_local_infer_output<W: Write>(
    out: &mut W,
    call_sets: &[LocalCallSet],
    config: &InferConfig<'_>,
) -> io::Result<()> {
    let mut input = vec![("candidate_mode", format!("{:?}", config.candidate_mode))];
    if config.gaf_path.is_some() {
        input.push(("read_walks", "gaf".to_string()));
        input.push((
            "read_link_model",
            format!(
                "adjacent-candidate-walk-links;min_anchors={};weight={:.6};resync_bp={}",
                config.min_read_link_anchors,
                config.read_link_weight,
                config
                    .read_resync_bp
                    .map_or_else(|| "syncmer".to_string(), |bp| bp.to_string())
            ),
        ));
    }
    if config.phase_block_size > 0 {
        input.push(("phase_block_size", config.phase_block_size.to_string()));
    }
    genotype::write_call_header(
        out,
        ScoringMethod::Cos,
        FeatureSpace::SyngSyncmerNode.as_str(),
        call_sets.len(),
        config.ploidy,
        &input,
    )?;
    for call_set in call_sets {
        let t = &call_set.target;
        let region = format!("{}\t{}\t{}\t{}", t.partition, t.chrom, t.start, t.end);
        match &call_set.output {
            Some(r) => genotype::write_call_rows(out, ScoringMethod::Cos, &region, r.ploidy, &r.candidates, &r.results[..r.results.len().min(config.top_n)])?,
            None => genotype::write_no_call_row(
                out,
                ScoringMethod::Cos,
                &region,
                config.ploidy,
                call_set.error.as_deref().unwrap_or("unknown error"),
            )?,
        }
    }
    Ok(())
}

fn unique_ordered_permutations(values: &[usize]) -> Vec<Vec<usize>> {
    fn visit(
        values: &[usize],
        used: &mut [bool],
        current: &mut Vec<usize>,
        out: &mut Vec<Vec<usize>>,
    ) {
        if current.len() == values.len() {
            out.push(current.clone());
            return;
        }
        for idx in 0..values.len() {
            // Of equal values only the first free one is tried
            if used[idx] || (idx > 0 && values[idx] == values[idx - 1] && !used[idx - 1]) {
                continue;
            }
            used[idx] = true;
            current.push(values[idx]);
            visit(values, used, current, out);
            current.pop();
            used[idx] = false;
        }
    }

    let mut out = Vec::new();
    let mut used = vec![false; values.len()];
    let mut current = Vec::with_capacity(values.len());
    let mut values = values.to_vec();
    values.sort_unstable();
    visit(&values, &mut used, &mut current, &mut out);
    out
}

fn candidate_read_emission(
    read_evidence: Option<&ReadWalkEvidence>,
    key: CandidateKey,
    read_link_weight: f64,
) -> CandidateEmissionScore {
    let support = read_evidence
        .and_then(|evidence| evidence.candidate_support.get(&key))
        .cloned()
        .unwrap_or_default();
    CandidateEmissionScore {
        read_weight: support.read_weight,
        anchor_weight: support.anchor_weight,
        reward: read_link_reward(support.anchor_weight, read_link_weight),
    }
}

/// Read walks decide only among tied genotypes: they support also haplotypes that resemble the right one.
fn ordered_states(
    call_idx: usize,
    output: &genotype::SyngCosigtOutput,
    config: &InferConfig<'_>,
    read_evidence: Option<&ReadWalkEvidence>,
) -> Vec<OrderedState> {
    let reward = |result: &genotype::CosigtResult| -> f64 {
        let keys = result.combination.iter().map(|&candidate_idx| CandidateKey { call_idx, candidate_idx });
        keys.map(|key| candidate_read_emission(read_evidence, key, config.read_link_weight).reward).sum()
    };
    let mut states = Vec::new();
    let mut result_idx = 0;
    for tied in output.results.chunk_by(|a, b| a.similarity - b.similarity < genotype::COSIGT_TIE_EPSILON) {
        let best = tied.iter().map(reward).fold(0.0, f64::max);
        for result in tied {
            for candidates in unique_ordered_permutations(&result.combination) {
                states.push(OrderedState {
                    result_idx,
                    candidates,
                    emission: result.qv + reward(result) - best,
                });
            }
            result_idx += 1;
        }
    }
    states
}

fn start_transition() -> PhaseTransitionScore {
    PhaseTransitionScore {
        kind: TransitionKind::Start,
        cost: 0.0,
        read_link_reads: 0.0,
        read_link_anchors: 0.0,
        read_link_reward: 0.0,
    }
}

fn parse_gaf_path_nodes(path: &str, nodes: &mut Vec<i32>) -> io::Result<()> {
    nodes.clear();
    let bytes = path.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let orientation = bytes[i];
        if orientation != b'>' && orientation != b'<' {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GAF path contains non-orientation byte at offset {i}: {path}"),
            ));
        }
        i += 1;
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GAF path step is missing numeric syncmer node: {path}"),
            ));
        }
        let node = path[start..i].parse::<i32>().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid syncmer node in GAF path '{path}': {e}"),
            )
        })?;
        if node <= 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GAF path step must be a positive syncmer node: {path}"),
            ));
        }
        nodes.push(if orientation == b'<' { -node } else { node });
    }
    Ok(())
}

fn parse_gaf_query_positions(
    line: &str,
    field_bounds: &[(usize, usize)],
    anchors: usize,
) -> io::Result<Option<Vec<u64>>> {
    for &(start, end) in field_bounds.iter().skip(12) {
        let field = &line[start..end];
        if let Some(values) = field.strip_prefix("qp:B:I") {
            let mut positions = Vec::with_capacity(anchors);
            let values = values.strip_prefix(',').unwrap_or(values);
            if !values.is_empty() {
                for value in values.split(',') {
                    positions.push(value.parse::<u64>().map_err(|e| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid qp:B:I query position in GAF tag '{field}': {e}"),
                        )
                    })?);
                }
            }
            if positions.len() != anchors {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "GAF qp:B:I tag has {} positions but path has {} syncmer nodes",
                        positions.len(),
                        anchors
                    ),
                ));
            }
            return Ok(Some(positions));
        }
    }
    Ok(None)
}

fn build_read_walk_steps(nodes: &[i32], positions: &[u64], out: &mut Vec<syng::SyngWalkStep>) {
    out.clear();
    out.extend(
        nodes
            .iter()
            .zip(positions.iter())
            .map(|(&signed_node, &bp_pos)| syng::SyngWalkStep {
                signed_node,
                bp_pos,
            }),
    );
    out.sort_unstable_by(|a, b| {
        a.bp_pos
            .cmp(&b.bp_pos)
            .then(a.signed_node.cmp(&b.signed_node))
    });
}

/// Per call, the candidates a read supports: those it shares at least
/// `min_read_link_anchors` nodes with, and among them only the ones it matches
/// with the fewest skipped read nodes. A read node a candidate lacks is an
/// allele of another haplotype (a sequencing error makes a syncmer absent
/// from the graph, not a different node), so a haplotype that differs from
/// the read by SNPs loses the read to the one that carries them.
fn sorted_candidate_hits(
    counts: &FxHashMap<CandidateKey, ReadMatch>,
    min_read_link_anchors: usize,
) -> Vec<(usize, Vec<(usize, u32)>)> {
    let mut by_call: BTreeMap<usize, Vec<(usize, ReadMatch)>> = BTreeMap::new();
    let min_read_link_anchors = min_read_link_anchors.max(1) as u32;
    for (&key, &found) in counts {
        if found.shared >= min_read_link_anchors {
            by_call
                .entry(key.call_idx)
                .or_default()
                .push((key.candidate_idx, found));
        }
    }
    let mut hits: Vec<(usize, Vec<(usize, u32)>)> = by_call
        .into_iter()
        .map(|(call_idx, found)| {
            let fewest = found.iter().map(|(_, m)| m.read_skips).min().unwrap_or(0);
            let best = found
                .into_iter()
                .filter(|(_, m)| m.read_skips == fewest)
                .map(|(candidate_idx, m)| (candidate_idx, m.shared))
                .collect();
            (call_idx, best)
        })
        .collect();
    for (_, candidates) in &mut hits {
        candidates.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    }
    hits
}

fn add_read_links(evidence: &mut ReadWalkEvidence, hits_by_call: &[(usize, Vec<(usize, u32)>)]) {
    if hits_by_call.len() < 2 {
        return;
    }

    for adjacent in hits_by_call.windows(2) {
        let (prev_call_idx, prev_hits) = &adjacent[0];
        let (curr_call_idx, curr_hits) = &adjacent[1];
        if prev_hits.is_empty() || curr_hits.is_empty() {
            continue;
        }
        let denominator = (prev_hits.len() * curr_hits.len()) as f64;
        for &(prev_candidate_idx, prev_count) in prev_hits {
            for &(curr_candidate_idx, curr_count) in curr_hits {
                let prev_key = CandidateKey {
                    call_idx: *prev_call_idx,
                    candidate_idx: prev_candidate_idx,
                };
                let curr_key = CandidateKey {
                    call_idx: *curr_call_idx,
                    candidate_idx: curr_candidate_idx,
                };
                let entry = evidence.links.entry((prev_key, curr_key)).or_default();
                entry.read_weight += 1.0 / denominator;
                entry.anchor_weight += f64::from(prev_count.min(curr_count)) / denominator;
                evidence.linked_read_pairs += 1;
            }
        }
    }
}

fn add_candidate_support(
    evidence: &mut ReadWalkEvidence,
    hits_by_call: &[(usize, Vec<(usize, u32)>)],
) {
    if hits_by_call.is_empty() {
        return;
    }
    evidence.records_with_candidate_hits += 1;
    evidence.candidate_hits += hits_by_call
        .iter()
        .map(|(_, hits)| hits.len() as u64)
        .sum::<u64>();

    for (call_idx, hits) in hits_by_call {
        if hits.is_empty() {
            continue;
        }
        let denominator = hits.len() as f64;
        for &(candidate_idx, count) in hits {
            let key = CandidateKey {
                call_idx: *call_idx,
                candidate_idx,
            };
            let entry = evidence.candidate_support.entry(key).or_default();
            entry.read_weight += 1.0 / denominator;
            entry.anchor_weight += f64::from(count) / denominator;
        }
    }
}

/// Extend a read/candidate match away from its seed (offset 0). `read(k)` and
/// `cand(k)` give the node `k` steps from the seed and its bp position. After
/// a mismatch the walks must line up again past skipped nodes whose starts
/// span at most `resync_bp` on each walk: the syncmers one sequencing error
/// removes. Returns false when they diverge while both continue past that
/// span: the read then comes from another copy of the shared sequence.
fn extend_consistent(
    read: impl Fn(usize) -> (i32, u64),
    read_len: usize,
    cand: impl Fn(usize) -> (i32, u64),
    cand_len: usize,
    resync_bp: u64,
    mut on_match: impl FnMut(usize, usize),
) -> bool {
    // Largest step from `at` whose skipped nodes start within `resync_bp`
    let reach = |walk: &dyn Fn(usize) -> (i32, u64), at: usize, len: usize| {
        let mut step = 1;
        while at + step + 1 < len && walk(at + step).1.abs_diff(walk(at + 1).1) <= resync_bp {
            step += 1;
        }
        step
    };
    // The rest of the walk after `at` fits in one error span
    let ends = |walk: &dyn Fn(usize) -> (i32, u64), at: usize, len: usize| {
        walk(len - 1).1.abs_diff(walk(at + 1).1) <= resync_bp
    };
    let (mut r, mut c) = (0usize, 0usize);
    loop {
        let read_left = read_len - 1 - r;
        let cand_left = cand_len - 1 - c;
        if read_left == 0 || cand_left == 0 {
            return true;
        }
        let (max_a, max_b) = (reach(&read, r, read_len), reach(&cand, c, cand_len));
        // Fewest skipped nodes first
        let step = (2..=max_a + max_b).find_map(|total| {
            (1..total)
                .map(|a| (a, total - a))
                .find(|&(a, b)| a <= max_a && b <= max_b && read(r + a).0 == cand(c + b).0)
        });
        match step {
            Some((a, b)) => {
                r += a;
                c += b;
                on_match(r, c);
            }
            // A walk that ends within one error span is consistent
            None => return ends(&read, r, read_len) || ends(&cand, c, cand_len),
        }
    }
}

/// Nodes a read shares with a candidate walk along their whole overlap,
/// seeded at `read[i] == cand[j]`; `None` if the walks diverge inside the
/// overlap. `matched` receives the matched (read, candidate) index pairs.
fn consistent_overlap(
    read: &[syng::SyngWalkStep],
    cand: &[syng::SyngWalkStep],
    i: usize,
    j: usize,
    resync_bp: u64,
    matched: &mut Vec<(u32, u32)>,
) -> Option<u32> {
    let step = |s: &syng::SyngWalkStep| (s.signed_node, s.bp_pos);
    matched.clear();
    matched.push((i as u32, j as u32));
    let right = extend_consistent(
        |k| step(&read[i + k]),
        read.len() - i,
        |k| step(&cand[j + k]),
        cand.len() - j,
        resync_bp,
        |r, c| matched.push(((i + r) as u32, (j + c) as u32)),
    );
    let left = right
        && extend_consistent(
            |k| step(&read[i - k]),
            i + 1,
            |k| step(&cand[j - k]),
            j + 1,
            resync_bp,
            |r, c| matched.push(((i - r) as u32, (j - c) as u32)),
        );
    left.then_some(matched.len() as u32)
}

/// Per candidate, the most nodes one read orientation shares with the
/// candidate walk along a consistent overlap. A read that matches a candidate
/// only inside a stretch whose context differs (a paralog, a repeat copy
/// elsewhere) is no evidence for it.
/// A read's best consistent overlap with one candidate walk: shared nodes,
/// and read nodes inside the overlap that the candidate walk lacks
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ReadMatch {
    shared: u32,
    read_skips: u32,
}

fn add_consistent_hits(
    counts: &mut FxHashMap<CandidateKey, ReadMatch>,
    walk_index: &FxHashMap<i32, Vec<WalkOccurrence>>,
    candidate_walks: &[Vec<Vec<&[syng::SyngWalkStep]>>],
    read_walk: &[syng::SyngWalkStep],
    resync_bp: u64,
    seen: &mut FxHashSet<(CandidateKey, u32, u32, u32)>,
    matched: &mut Vec<(u32, u32)>,
) {
    seen.clear();
    for (i, step) in read_walk.iter().enumerate() {
        let Some(occurrences) = walk_index.get(&step.signed_node) else {
            continue;
        };
        for occurrence in occurrences {
            let key = occurrence.key;
            let piece = occurrence.piece;
            if seen.contains(&(key, piece, i as u32, occurrence.position)) {
                continue;
            }
            let cand = candidate_walks[key.call_idx][key.candidate_idx][piece as usize];
            let shared = consistent_overlap(
                read_walk,
                cand,
                i,
                occurrence.position as usize,
                resync_bp,
                matched,
            );
            seen.extend(matched.iter().map(|&(r, c)| (key, piece, r, c)));
            if let Some(shared) = shared {
                let (lo, hi) = matched
                    .iter()
                    .fold((u32::MAX, 0), |(lo, hi), &(r, _)| (lo.min(r), hi.max(r)));
                let found = ReadMatch {
                    shared,
                    read_skips: hi - lo + 1 - shared,
                };
                counts
                    .entry(key)
                    .and_modify(|best| {
                        if (found.shared, std::cmp::Reverse(found.read_skips))
                            > (best.shared, std::cmp::Reverse(best.read_skips))
                        {
                            *best = found;
                        }
                    })
                    .or_insert(found);
            }
        }
    }
}

fn build_read_walk_evidence(
    call_sets: &[LocalCallSet],
    gaf_path: &str,
    min_read_link_anchors: usize,
    read_resync_bp: u64,
) -> io::Result<ReadWalkEvidence> {
    let mut walk_index: FxHashMap<i32, Vec<WalkOccurrence>> = FxHashMap::default();
    let candidate_walks: Vec<Vec<Vec<&[syng::SyngWalkStep]>>> = call_sets
        .iter()
        .map(|call_set| {
            call_set.output.as_ref().map_or_else(Vec::new, |output| {
                output
                    .candidates
                    .iter()
                    .map(|c| c.pieces().into_iter().map(|p| p.oriented_walk.as_slice()).collect())
                    .collect()
            })
        })
        .collect();
    for (call_idx, call_set) in call_sets.iter().enumerate() {
        let Some(output) = &call_set.output else {
            continue;
        };
        for candidate_idx in 0..output.candidates.len() {
            let key = CandidateKey {
                call_idx,
                candidate_idx,
            };
            for (piece, walk) in candidate_walks[call_idx][candidate_idx].iter().enumerate() {
                for (position, node) in walk.iter().enumerate() {
                    walk_index
                        .entry(node.signed_node)
                        .or_default()
                        .push(WalkOccurrence {
                            key,
                            piece: piece as u32,
                            position: position as u32,
                        });
                }
            }
        }
    }
    for occurrences in walk_index.values_mut() {
        occurrences.sort_unstable_by(|a, b| {
            a.key
                .call_idx
                .cmp(&b.key.call_idx)
                .then(a.key.candidate_idx.cmp(&b.key.candidate_idx))
                .then(a.piece.cmp(&b.piece))
                .then(b.position.cmp(&a.position))
        });
    }

    if walk_index.is_empty() {
        return Ok(ReadWalkEvidence::default());
    }

    let mut reader = crate::fasta::open_reads(Path::new(gaf_path))
        .map_err(|e| io::Error::new(e.kind(), format!("read-walk GAF '{gaf_path}': {e}")))?;
    let mut evidence = ReadWalkEvidence::default();
    let mut raw_line = String::new();
    let mut line_no = 0usize;
    let mut field_bounds: Vec<(usize, usize)> = Vec::with_capacity(16);
    let mut nodes = Vec::new();
    let mut reverse_steps = Vec::new();
    let mut read_steps = Vec::new();
    let mut walk_counts: FxHashMap<CandidateKey, ReadMatch> = FxHashMap::default();
    let mut seen: FxHashSet<(CandidateKey, u32, u32, u32)> = FxHashSet::default();
    let mut matched: Vec<(u32, u32)> = Vec::new();

    loop {
        raw_line.clear();
        if reader.read_line(&mut raw_line)? == 0 {
            break;
        }
        line_no += 1;
        if raw_line.ends_with('\n') {
            raw_line.pop();
            if raw_line.ends_with('\r') {
                raw_line.pop();
            }
        }
        if raw_line.is_empty() || raw_line.starts_with('#') {
            continue;
        }
        evidence.records += 1;
        field_bounds.clear();
        let bytes = raw_line.as_bytes();
        let mut start = 0usize;
        for (idx, &b) in bytes.iter().enumerate() {
            if b == b'\t' {
                field_bounds.push((start, idx));
                start = idx + 1;
            }
        }
        field_bounds.push((start, bytes.len()));
        if field_bounds.len() < 6 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("GAF line {} has fewer than 6 fields", line_no),
            ));
        }
        if &raw_line[field_bounds[5].0..field_bounds[5].1] == "*" {
            continue;
        }
        parse_gaf_path_nodes(
            &raw_line[field_bounds[5].0..field_bounds[5].1],
            &mut nodes,
        )?;
        // Read order and skip spans come from the query positions
        let positions = parse_gaf_query_positions(&raw_line, &field_bounds, nodes.len())?
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "GAF line {} has no qp:B:I query positions, which read-walk evidence needs (impg map -o gaf writes them)",
                        line_no
                    ),
                )
            })?;
        build_read_walk_steps(&nodes, &positions, &mut read_steps);
        reverse_steps.clear();
        reverse_steps.extend(read_steps.iter().rev().map(|step| syng::SyngWalkStep {
            signed_node: -step.signed_node,
            bp_pos: step.bp_pos,
        }));
        walk_counts.clear();
        for read_walk in [&read_steps, &reverse_steps] {
            add_consistent_hits(
                &mut walk_counts,
                &walk_index,
                &candidate_walks,
                read_walk,
                read_resync_bp,
                &mut seen,
                &mut matched,
            );
        }
        let walk_hits_by_call = sorted_candidate_hits(&walk_counts, min_read_link_anchors);
        add_candidate_support(&mut evidence, &walk_hits_by_call);
        add_read_links(&mut evidence, &walk_hits_by_call);
    }

    Ok(evidence)
}

fn read_link_reward(anchor_weight: f64, read_link_weight: f64) -> f64 {
    if anchor_weight <= 0.0 || read_link_weight <= 0.0 {
        0.0
    } else {
        read_link_weight * 10.0 * (1.0 + anchor_weight).log10()
    }
}

fn phase_transition(
    prev: &genotype::HaplotypeCandidate,
    curr: &genotype::HaplotypeCandidate,
    switch_penalty: f64,
    stitch_gap: u64,
) -> (TransitionKind, f64) {
    if prev.path_name == curr.path_name && prev.strand == curr.strand {
        // The haplotype goes on in the direction of its strand
        let (left, right) = if curr.strand == '-' { (curr, prev) } else { (prev, curr) };
        if left.start < right.end && right.start.saturating_sub(left.end) <= stitch_gap {
            return (TransitionKind::Continue, 0.0);
        }
        return (TransitionKind::Uncertain, switch_penalty * 0.5);
    }
    (TransitionKind::Recombine, switch_penalty)
}

fn transition_between(
    call_sets: &[LocalCallSet],
    prev: CandidateKey,
    curr: CandidateKey,
    config: &InferConfig<'_>,
    read_evidence: Option<&ReadWalkEvidence>,
) -> PhaseTransitionScore {
    if call_sets[prev.call_idx].target.chrom != call_sets[curr.call_idx].target.chrom {
        return start_transition();
    }
    let candidate = |key: CandidateKey| {
        &call_sets[key.call_idx].output.as_ref().expect("mosaic step has output").candidates[key.candidate_idx]
    };
    let (last, first) = (candidate(prev).pieces(), candidate(curr).pieces());
    let (kind, cost) = phase_transition(
        last[last.len() - 1],
        first[0],
        config.switch_penalty,
        config.stitch_gap,
    );
    let link = read_evidence
        .and_then(|evidence| evidence.links.get(&(prev, curr)))
        .cloned()
        .unwrap_or_default();
    PhaseTransitionScore {
        kind,
        cost,
        read_link_reads: link.read_weight,
        read_link_anchors: link.anchor_weight,
        read_link_reward: read_link_reward(link.anchor_weight, config.read_link_weight),
    }
}

fn stitch_mosaic(
    call_sets: &[LocalCallSet],
    config: &InferConfig<'_>,
    read_evidence: Option<&ReadWalkEvidence>,
) -> io::Result<Option<MosaicPath>> {
    if config.stitch_beam == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--stitch-beam must be greater than 0",
        ));
    }

    let mut calls = call_sets.iter().enumerate().filter_map(|(idx, call_set)| Some((idx, call_set.output.as_ref()?)));
    let Some((first_idx, first_output)) = calls.next() else {
        return Ok(None);
    };

    struct BeamArenaNode {
        parent: Option<usize>,
        step: MosaicStep,
    }
    struct BeamCandidate {
        score: f64,
        prev_arena_idx: usize,
        state_idx: usize,
    }

    let first_states = ordered_states(first_idx, first_output, config, read_evidence);
    let mut initial: Vec<(f64, usize)> = first_states
        .iter()
        .enumerate()
        .map(|(state_idx, state)| (state.emission, state_idx))
        .collect();
    initial.sort_by(|a, b| b.0.total_cmp(&a.0));
    initial.truncate(config.stitch_beam);

    // Capacity is a hint; cap it
    let beam_cap = config.stitch_beam.min(1 << 20);
    let mut arena: Vec<BeamArenaNode> =
        Vec::with_capacity(call_sets.len().saturating_mul(beam_cap).min(1 << 20));
    let mut beam: Vec<(f64, usize)> = Vec::with_capacity(beam_cap);
    for (score, state_idx) in initial {
        let state = &first_states[state_idx];
        let arena_idx = arena.len();
        arena.push(BeamArenaNode {
            parent: None,
            step: MosaicStep {
                call_idx: first_idx,
                state: state.clone(),
                transitions: vec![start_transition(); state.candidates.len()],
            },
        });
        beam.push((score, arena_idx));
    }

    let mut next_candidates: Vec<BeamCandidate> = Vec::new();
    let mut next_beam: Vec<(f64, usize)> = Vec::with_capacity(beam_cap);
    for (call_idx, output) in calls {
        let states = ordered_states(call_idx, output, config, read_evidence);
        // Transitions by previous and current candidate: tied genotypes share them
        let mut transitions: FxHashMap<(usize, usize), PhaseTransitionScore> = FxHashMap::default();
        let mut worst_kept = f64::NEG_INFINITY;
        next_candidates.clear();
        for &(prev_score, prev_arena_idx) in &beam {
            let prev_step = &arena[prev_arena_idx].step;
            for (state_idx, state) in states.iter().enumerate() {
                let (mut transition_cost, mut read_link_reward) = (0.0, 0.0);
                for (&prev, &curr) in prev_step.state.candidates.iter().zip(&state.candidates) {
                    let transition = transitions.entry((prev, curr)).or_insert_with(|| {
                        let prev = CandidateKey { call_idx: prev_step.call_idx, candidate_idx: prev };
                        transition_between(call_sets, prev, CandidateKey { call_idx, candidate_idx: curr }, config, read_evidence)
                    });
                    transition_cost += transition.cost;
                    read_link_reward += transition.read_link_reward;
                }
                let score = prev_score + state.emission - transition_cost + read_link_reward;
                if score > worst_kept {
                    next_candidates.push(BeamCandidate { score, prev_arena_idx, state_idx });
                }
            }
            next_candidates.sort_by(|a, b| b.score.total_cmp(&a.score));
            next_candidates.truncate(config.stitch_beam);
            if next_candidates.len() == config.stitch_beam {
                worst_kept = next_candidates[config.stitch_beam - 1].score;
            }
        }

        next_beam.clear();
        for cand in next_candidates.drain(..) {
            let arena_idx = arena.len();
            let state = states[cand.state_idx].clone();
            let phases = arena[cand.prev_arena_idx].step.state.candidates.iter().zip(&state.candidates);
            let transitions = phases.map(|(&prev, &curr)| transitions[&(prev, curr)].clone()).collect();
            arena.push(BeamArenaNode {
                parent: Some(cand.prev_arena_idx),
                step: MosaicStep {
                    call_idx,
                    state,
                    transitions,
                },
            });
            next_beam.push((cand.score, arena_idx));
        }
        std::mem::swap(&mut beam, &mut next_beam);
    }

    // The beam is sorted: of equal scores the first, the genotype with the best rank
    let Some(&(best_score, mut cursor)) = beam.first() else {
        return Ok(None);
    };

    let mut steps = Vec::with_capacity(call_sets.len());
    loop {
        let node = &mut arena[cursor];
        let parent = node.parent;
        steps.push(std::mem::replace(
            &mut node.step,
            MosaicStep {
                call_idx: 0,
                state: OrderedState {
                    result_idx: 0,
                    candidates: Vec::new(),
                    emission: 0.0,
                },
                transitions: Vec::new(),
            },
        ));
        match parent {
            Some(prev) => cursor = prev,
            None => break,
        }
    }
    steps.reverse();
    Ok(Some(MosaicPath {
        score: best_score,
        steps,
    }))
}

fn transition_for_phase(step: &MosaicStep, phase: usize) -> PhaseTransitionScore {
    step.transitions
        .get(phase)
        .cloned()
        .unwrap_or_else(|| PhaseTransitionScore {
            kind: TransitionKind::Uncertain,
            cost: 0.0,
            read_link_reads: 0.0,
            read_link_anchors: 0.0,
            read_link_reward: 0.0,
        })
}

fn write_mosaic_tsv(
    path: &str,
    mosaic: &MosaicPath,
    call_sets: &[LocalCallSet],
    config: &InferConfig<'_>,
    read_evidence: Option<&ReadWalkEvidence>,
) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(path).map_err(with_path(path))?);
    writeln!(out, "#impg genotype mosaic")?;
    writeln!(out, "#score\t{:.6}", mosaic.score)?;
    writeln!(
        out,
        "#phase\tpartition\tchrom\tstart\tend\tpath\tpath_start\tpath_end\tstrand\tlocal_rank\tlocal_similarity\tlocal_qv\ttransition_kind\ttransition_cost\tread_link_reads\tread_link_anchors\tread_link_reward\tread_emission_reads\tread_emission_anchors\tread_emission_reward"
    )?;
    for step in &mosaic.steps {
        let call_set = &call_sets[step.call_idx];
        let output = call_set.output.as_ref().expect("mosaic step has output");
        let result = &output.results[step.state.result_idx];
        for (phase, &candidate_idx) in step.state.candidates.iter().enumerate() {
            let candidate = &output.candidates[candidate_idx];
            let transition = transition_for_phase(step, phase);
            let key = CandidateKey { call_idx: step.call_idx, candidate_idx };
            let read_emission = candidate_read_emission(read_evidence, key, config.read_link_weight);
            for piece in candidate.pieces() {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9}\t{:.3}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}\t{:.3}",
                    phase,
                    call_set.target.partition,
                    call_set.target.chrom,
                    call_set.target.start,
                    call_set.target.end,
                    piece.path_name,
                    piece.start,
                    piece.end,
                    piece.strand,
                    step.state.result_idx + 1,
                    result.similarity,
                    result.qv,
                    transition.kind.as_str(),
                    transition.cost,
                    transition.read_link_reads,
                    transition.read_link_anchors,
                    transition.read_link_reward,
                    read_emission.read_weight,
                    read_emission.anchor_weight,
                    read_emission.reward,
                )?;
            }
        }
    }
    out.flush()
}

fn fetch_candidate_sequence(
    sequence_index: &UnifiedSequenceIndex,
    candidate: &genotype::HaplotypeCandidate,
    start: u64,
    end: u64,
) -> io::Result<Vec<u8>> {
    let mut seq = sequence_index.fetch_sequence(&candidate.path_name, start as i32, end as i32)?;
    if candidate.strand == '-' {
        seq = reverse_complement(&seq);
    }
    Ok(seq)
}

fn write_wrapped_fasta<W: Write>(out: &mut W, name: &str, seq: &[u8]) -> io::Result<()> {
    crate::fasta::write_wrapped_fasta(out, name, seq)
}

fn check_strict_join(strict: bool, kind: TransitionKind, partition: &str) -> io::Result<()> {
    if strict && matches!(kind, TransitionKind::Recombine | TransitionKind::Uncertain) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "strict stitch rejected {} join in partition {}",
                kind.as_str(),
                partition
            ),
        ));
    }
    Ok(())
}

/// One phase along one chromosome: its name, and per step the segment name, the join and the bases it adds.
type StitchedRecord = (String, Vec<(String, TransitionKind, Vec<u8>)>);

/// At a `continue` join a step adds only the bases after the last written one.
fn stitched_records(
    mosaic: &MosaicPath,
    call_sets: &[LocalCallSet],
    sequence_index: &UnifiedSequenceIndex,
    strict: bool,
) -> io::Result<Vec<StitchedRecord>> {
    let target = |step: &MosaicStep| &call_sets[step.call_idx].target;
    let one_chrom = call_sets.windows(2).all(|w| w[0].target.chrom == w[1].target.chrom);
    let ploidy = mosaic.steps.first().map_or(0, |step| step.state.candidates.len());
    let mut records: Vec<StitchedRecord> = Vec::new();
    for phase in 0..ploidy {
        let mut written = (0, 0);
        for (step_idx, step) in mosaic.steps.iter().enumerate() {
            let output = call_sets[step.call_idx].output.as_ref().expect("mosaic step has output");
            let candidate = &output.candidates[step.state.candidates[phase]];
            let kind = transition_for_phase(step, phase).kind;
            check_strict_join(strict, kind, &target(step).partition)?;
            if kind == TransitionKind::Start {
                let chrom = if one_chrom { String::new() } else { format!("_{}", target(step).chrom) };
                records.push((format!("impg_phase_{phase}{chrom}"), Vec::new()));
            }
            for (i, piece) in candidate.pieces().into_iter().enumerate() {
                let kind = if i == 0 { kind } else { TransitionKind::Uncertain };
                let (start, end) = match (kind, piece.strand) {
                    (TransitionKind::Continue, '-') => (piece.start, written.0),
                    (TransitionKind::Continue, _) => (written.1, piece.end),
                    _ => (piece.start, piece.end),
                };
                if start < end {
                    written = (start, end);
                    let seq = fetch_candidate_sequence(sequence_index, piece, start, end)?;
                    let (_, segments) = records.last_mut().expect("a mosaic begins with a start");
                    let name = if i == 0 { format!("phase{phase}_{step_idx}") } else { format!("phase{phase}_{step_idx}.{i}") };
                    segments.push((name, kind, seq));
                }
            }
        }
    }
    Ok(records)
}

fn write_mosaic_fasta(path: &str, records: &[StitchedRecord]) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(path).map_err(with_path(path))?);
    for (name, segments) in records {
        let mut sequence = Vec::new();
        for (_, kind, seq) in segments {
            if matches!(kind, TransitionKind::Recombine | TransitionKind::Uncertain) {
                sequence.extend_from_slice(b"NNNNNNNNNN");
            }
            sequence.extend_from_slice(seq);
        }
        write_wrapped_fasta(&mut out, name, &sequence)?;
    }
    out.flush()
}

fn write_mosaic_gfa(path: &str, records: &[StitchedRecord]) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(path).map_err(with_path(path))?);
    writeln!(out, "H\tVN:Z:1.0")?;
    for (_, segments) in records {
        for (i, (segment, kind, seq)) in segments.iter().enumerate() {
            writeln!(out, "S\t{}\t{}", segment, String::from_utf8_lossy(seq))?;
            if i > 0 {
                writeln!(
                    out,
                    "L\t{}\t+\t{}\t+\t0M\tTK:Z:{}",
                    segments[i - 1].0,
                    segment,
                    kind.as_str()
                )?;
            }
        }
    }
    for (name, segments) in records {
        let walk = segments
            .iter()
            .map(|(segment, ..)| format!("{segment}+"))
            .collect::<Vec<_>>()
            .join(",");
        writeln!(out, "P\t{name}\t{}\t*", walk)?;
    }
    out.flush()
}

pub fn run_syng_pack_infer<W: Write>(out: &mut W, config: &InferConfig<'_>) -> io::Result<()> {
    genotype::check_scoring_options(
        config.ploidy,
        config.top_n,
        config.min_span_fraction,
        config.min_anchor_ratio,
    )?;
    let targets = split_phase_blocks(resolve_targets(config)?, config.phase_block_size);
    if config.emit_report.is_some() && targets.len() > 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--emit-report needs one region (or phase block), but there are {}", targets.len()),
        ));
    }

    info!("Loading syng index from prefix: {}", config.syng_prefix);
    let syng_index = syng::SyngIndex::load(config.syng_prefix, syng::SyncmerParams::default())?;
    info!("Loading sample pack coverage from {}", config.pack_path);
    let coverage = pack::read(config.pack_path)?;
    let invalid = |message: String| Err(io::Error::new(io::ErrorKind::InvalidInput, message));
    if let Some(space) = genotype::read_graph_pack_metadata(config.pack_path)?.feature_space {
        if space != FeatureSpace::SyngSyncmerNode.as_str() {
            return invalid(format!("pack feature_space '{space}' does not fit a SYNG index"));
        }
    }
    let nodes = syng_index.num_syncmer_nodes() as u64;
    if let Some(n) = coverage.universe_nodes.filter(|&n| n != nodes) {
        return invalid(format!("'{}' is the pack of another SYNG index: {n} nodes, this index has {nodes}", config.pack_path));
    }
    // As in `impg query` and with a GFA, a wrong name or end is an error, not a NO_CALL row
    let names = &syng_index.name_map;
    for t in &targets {
        let length = names.name_to_path.get(&t.chrom).map_or(0, |&path| names.path_to_length[path as usize]);
        if t.end as u64 > length {
            return invalid(format!("region {}:{}-{} is not in the SYNG index", t.chrom, t.start, t.end));
        }
    }
    if let Some(gaf_path) = config.gaf_path {
        info!("Using read-walk projection from {}", gaf_path);
    }

    let sample_edges = match (config.edge_features, config.gaf_path) {
        (false, _) => None,
        (true, None) => {
            warn!("No --gaf: edge features off, scoring syncmer nodes only");
            None
        }
        (true, Some(gaf)) => Some(genotype::read_gaf_edges(gaf, &|n: &str| n.parse::<i64>().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("GAF node '{n}': {e}"))), false)?),
    };
    let mut call_sets = compute_local_call_sets(&syng_index, &coverage, &targets, config, sample_edges.as_ref())?;
    write_local_infer_output(out, &call_sets, config)?;

    if config.stitches() {
        // A phase goes along each chromosome, in any order of the regions
        call_sets.sort_by(|a, b| (&a.target.chrom, a.target.start).cmp(&(&b.target.chrom, b.target.start)));
        let read_evidence = if let Some(gaf_path) = config.gaf_path {
            let evidence = build_read_walk_evidence(
                &call_sets,
                gaf_path,
                config.min_read_link_anchors,
                config
                    .read_resync_bp
                    .unwrap_or(syng_index.syncmer_length_bp() as u64),
            )?;
            info!(
                "Loaded read-walk evidence from {}: {} GAF records, {} records with candidate hits, {} candidate hits, {} local candidate scores, {} linked candidate pairs, {} scored transitions",
                gaf_path,
                evidence.records,
                evidence.records_with_candidate_hits,
                evidence.candidate_hits,
                evidence.candidate_support.len(),
                evidence.linked_read_pairs,
                evidence.links.len()
            );
            Some(evidence)
        } else {
            None
        };
        let mosaic = stitch_mosaic(&call_sets, config, read_evidence.as_ref())?.unwrap_or_else(|| {
            warn!("No PASS local call among {} target(s): the mosaic is empty", call_sets.len());
            MosaicPath { score: 0.0, steps: Vec::new() }
        });
        if let Some(path) = config.emit_mosaic {
            write_mosaic_tsv(path, &mosaic, &call_sets, config, read_evidence.as_ref())?;
        }
        if config.emit_fasta.is_some() || config.emit_gfa.is_some() {
            let sequence_index = config.sequence_index.ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--emit-fasta and --emit-gfa require --sequence-files or --sequence-list",
                )
            })?;
            let records = stitched_records(&mosaic, &call_sets, sequence_index, config.strict_stitch)?;
            if let Some(path) = config.emit_fasta {
                write_mosaic_fasta(path, &records)?;
            }
            if let Some(path) = config.emit_gfa {
                write_mosaic_gfa(path, &records)?;
            }
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partition_targets_join_nearby_rows_on_the_first_rows_haplotype() {
        let dir = tempfile::tempdir().unwrap();
        let bed = dir.path().join("partitions.bed");
        let rows = "S#0#A\t100173\t135808\t1\nS#0#A\t136111\t200165\t1\nS#0#A\t431998\t455026\t1\n";
        std::fs::write(&bed, format!("{rows}T#1#A\t0\t9\t1\nS#0#B\t5\t9\t1\n")).unwrap();
        let spans = |gap| -> Vec<(String, i32, i32)> {
            let targets = parse_partitions(bed.to_str().unwrap(), gap).unwrap();
            targets
                .into_iter()
                .map(|t| (t.partition, t.start, t.end))
                .collect()
        };
        let joined = [
            ("1#part0".into(), 100173, 200165),
            ("1#part1".into(), 431998, 455026),
            ("1#part2".into(), 5, 9),
        ];
        assert_eq!(spans(20_000), joined);
        assert_eq!(spans(0).len(), 4);
    }

    #[test]
    fn phase_transition_treats_large_backward_jump_as_uncertain() {
        let prev = genotype::HaplotypeCandidate::new_for_test("hap1", 5_000, 6_000, '+');
        let overlap = genotype::HaplotypeCandidate::new_for_test("hap1", 5_500, 6_500, '+');
        let backward_far = genotype::HaplotypeCandidate::new_for_test("hap1", 100, 500, '+');
        assert_eq!(
            phase_transition(&prev, &overlap, 10.0, 1_000),
            (TransitionKind::Continue, 0.0)
        );
        assert_eq!(
            phase_transition(&prev, &backward_far, 10.0, 1_000),
            (TransitionKind::Uncertain, 5.0)
        );
    }

    #[test]
    fn consistent_overlap_skips_errors_and_rejects_other_copies() {
        // Nodes start every 20 bp; one error removes the syncmers within 63 bp
        let walk = |nodes: &[i32], start: u64| -> Vec<syng::SyngWalkStep> {
            nodes
                .iter()
                .enumerate()
                .map(|(k, &signed_node)| syng::SyngWalkStep {
                    signed_node,
                    bp_pos: start + 20 * k as u64,
                })
                .collect()
        };
        let mut matched = Vec::new();
        let cand = walk(&[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], 0);
        // An error removes 4, 5, 6 (starts 60-100 bp, span 40 bp): 7 lines up again
        let read = walk(&[2, 3, 7, 8, 9], 20);
        assert_eq!(
            consistent_overlap(&read, &cand, 0, 1, 63, &mut matched),
            Some(5)
        );
        assert_eq!(
            consistent_overlap(&read, &cand, 0, 1, 20, &mut matched),
            None
        );
        // The read runs past the candidate end: the overlap just ends
        let past_end = walk(&[10, 11, 12, 13, 14], 180);
        assert_eq!(
            consistent_overlap(&past_end, &cand, 0, 9, 63, &mut matched),
            Some(3)
        );
        // Same stretch 4-5-6 in another context (a paralog): no evidence
        let paralog = walk(&[40, 41, 42, 43, 4, 5, 6, 60, 61, 62, 63, 64, 65], 0);
        assert_eq!(
            consistent_overlap(&paralog, &cand, 4, 3, 63, &mut matched),
            None
        );
        // Divergence within one error span of the read end stays consistent
        let tail = walk(&[3, 4, 5, 70], 40);
        assert_eq!(
            consistent_overlap(&tail, &cand, 0, 2, 63, &mut matched),
            Some(3)
        );
    }

    #[test]
    fn read_supports_only_candidates_without_extra_read_skips() {
        let key = |call_idx, candidate_idx| CandidateKey {
            call_idx,
            candidate_idx,
        };
        let found = |shared, read_skips| ReadMatch { shared, read_skips };
        // Call 0: candidate 1 lacks 2 of the read's nodes (a SNP haplotype),
        // candidates 0 and 2 lack none; call 1: one candidate below min anchors
        let counts: FxHashMap<CandidateKey, ReadMatch> = [
            (key(0, 0), found(10, 0)),
            (key(0, 1), found(8, 2)),
            (key(0, 2), found(4, 0)),
            (key(1, 0), found(1, 0)),
            (key(1, 1), found(6, 3)),
        ]
        .into_iter()
        .collect();
        assert_eq!(
            sorted_candidate_hits(&counts, 2),
            [(0, vec![(0, 10), (2, 4)]), (1, vec![(1, 6)])]
        );
    }

    #[test]
    fn stitch_mosaic_rejects_zero_beam() {
        let config = InferConfig {
            syng_prefix: "",
            pack_path: "",
            targets: Vec::new(),
            discovery: None,
            phase_block_size: 0,
            candidate_mode: genotype::CandidateMode::Spanning,
            ploidy: 2,
            top_n: 5,
            candidate_top_k: 0,
            max_combinations: 10_000,
            syng_padding: 0,
            syng_extension: 0,
            min_anchors: 1,
            min_span_fraction: 0.0,
            min_anchor_ratio: 0.0,
            keep_shared_nodes: false,
            node_weight: genotype::GraphNodeWeight::None,
            gaf_path: None,
            edge_features: false,
            min_read_link_anchors: 1,
            read_resync_bp: None,
            read_link_weight: 0.0,
            stitch: StitchMode::Beam,
            switch_penalty: 10.0,
            stitch_gap: 1_000,
            stitch_beam: 0,
            strict_stitch: false,
            emit_report: None,
            emit_mosaic: None,
            emit_fasta: None,
            emit_gfa: None,
            sequence_index: None,
        };
        let err = stitch_mosaic(&[], &config, None).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
}
