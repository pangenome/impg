use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use crate::commands::genotype::{parse_normalized_gfa, GraphContributionModel, GraphFeatureIdMode};
use crate::commands::with_path;
use crate::genotyping::FeatureSpace;

use super::{PROJECTION_FORMAT, PROJECTION_VERSION};

pub const GFA_PROJECTION_METHOD: &str = "gaf-to-gfa";
pub const DEFAULT_PACK_NAME: &str = "sample.pack.tsv";
pub const DEFAULT_GAF_NAME: &str = "alignments.gaf";
pub const DEFAULT_READ_CONTRIBUTIONS_NAME: &str = "read-contributions.tsv";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GfaProjectionOutputFormat {
    ProjectionBundle,
    PackTsv,
    /// gafpack's coverage row (`#sample node.1 ...`)
    Gafpack,
    /// gafpack --coverage-column
    GafpackColumn,
}

impl GfaProjectionOutputFormat {
    pub fn parse(raw: &str) -> io::Result<Self> {
        match raw {
            "proj" | "projection" | "projection-bundle" | "bundle" => Ok(Self::ProjectionBundle),
            "pack" | "pack-tsv" | "pack-text" | "packtsv" => Ok(Self::PackTsv),
            "gafpack" => Ok(Self::Gafpack),
            "gafpack-column" => Ok(Self::GafpackColumn),
            other => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "unsupported project output format '{}'; expected 'proj', 'pack-tsv', 'gafpack' or 'gafpack-column'",
                    other
                ),
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::ProjectionBundle => "proj",
            Self::PackTsv => "pack-tsv",
            Self::Gafpack => "gafpack",
            Self::GafpackColumn => "gafpack-column",
        }
    }
}

pub struct GfaProjectionConfig<'a> {
    pub gfa_path: &'a Path,
    pub gaf_path: &'a Path,
    pub output_path: &'a Path,
    pub output_format: GfaProjectionOutputFormat,
    pub feature_id_mode: GraphFeatureIdMode,
    pub contribution_model: GraphContributionModel,
    pub read_contributions_path: Option<&'a Path>,
    /// Divide each record's aligned bases on each segment by the number of records
    /// with the same query name, start and end, as gafpack --weight-queries does
    pub weight_queries: bool,
    /// gafpack outputs: divide each node's bases by its length (gafpack --len-scale)
    pub len_scale: bool,
}

#[derive(Debug, Clone)]
pub struct GfaProjectionSummary {
    pub output_path: PathBuf,
    pub pack_path: PathBuf,
    pub read_contributions_path: Option<PathBuf>,
    pub feature_space: String,
    pub graph_id: String,
    pub feature_id_mode: String,
    pub contribution_model: String,
    pub total_records: u64,
    pub retained_records: u64,
    pub contributed_steps: u64,
    pub nonzero_features: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GfaProjectionManifest {
    pub format: String,
    pub version: u32,
    pub projection_method: String,
    pub graph: String,
    pub gaf: String,
    pub pack: String,
    pub read_contributions: Option<String>,
    pub feature_space: String,
    pub graph_id: String,
    pub feature_id_mode: String,
    pub contribution_model: String,
    pub read_space: String,
}

#[derive(Debug, Clone)]
pub struct GfaProjectionPaths {
    pub root: PathBuf,
    pub graph_path: PathBuf,
    pub gaf_path: PathBuf,
    pub pack_path: PathBuf,
    pub read_contributions_path: Option<PathBuf>,
    pub feature_space: String,
    pub graph_id: String,
    pub feature_id_mode: String,
    pub contribution_model: String,
}

#[derive(Debug, Clone)]
struct SegmentInfo {
    feature_id: u32,
    length: u64,
}

#[derive(Debug, Clone)]
pub(crate) struct GafWalkStep {
    pub(crate) segment_name: String,
    pub(crate) orientation: char,
}

#[derive(Debug, Default)]
struct ProjectionCounts {
    counts: FxHashMap<u32, u64>,
    weighted_bp: Option<FxHashMap<u32, f64>>,
    total_records: u64,
    retained_records: u64,
    contributed_steps: u64,
}

fn create_parent_dir(path: &Path) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).map_err(with_path(parent))?;
        }
    }
    Ok(())
}

fn path_string(path: &Path) -> String {
    path.to_string_lossy().to_string()
}

fn parse_u64_field(value: &str, field_name: &str, line_no: usize) -> io::Result<u64> {
    value.parse::<u64>().map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid GAF {} on line {}: {}", field_name, line_no, e),
        )
    })
}

fn parse_p_token(token: &str, line_no: usize) -> io::Result<GafWalkStep> {
    let (segment_name, orientation) =
        crate::commands::genotype::parse_p_step_token(token, line_no).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "GAF line {} has invalid comma-walk token '{}'",
                    line_no, token
                ),
            )
        })?;
    Ok(GafWalkStep {
        segment_name,
        orientation,
    })
}

pub(crate) fn parse_gaf_walk(path_field: &str, line_no: usize) -> io::Result<Vec<GafWalkStep>> {
    if path_field.is_empty() || path_field == "*" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("GAF line {} does not contain a graph walk path", line_no),
        ));
    }

    if path_field.starts_with('>') || path_field.starts_with('<') {
        let parsed = crate::commands::genotype::parse_w_walk(path_field, line_no).map_err(|e| {
            io::Error::new(e.kind(), format!("GAF line {} invalid walk: {}", line_no, e))
        })?;
        return Ok(parsed
            .into_iter()
            .map(|(segment_name, orientation)| GafWalkStep {
                segment_name,
                orientation,
            })
            .collect());
    }

    if path_field.contains(',') {
        let steps = path_field
            .split(',')
            .map(|token| parse_p_token(token, line_no))
            .collect::<io::Result<Vec<_>>>()?;
        if !steps.is_empty() {
            return Ok(steps);
        }
    }

    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "GAF line {} path field '{}' is not an oriented graph walk over GFA segment names",
            line_no, path_field
        ),
    ))
}

/// Count the GFA segments each GAF record walks. The per-step contribution rows
/// go to `contributions` when asked for: they used to be kept in memory for
/// every step even when no file was written (226 MiB for 1,000,000 records).
/// Number of GAF records per (query name, query start, query end), the key of gafpack --weight-queries.
fn count_query_keys(gaf_path: &Path) -> io::Result<FxHashMap<(String, String, String), u32>> {
    let mut keys = FxHashMap::default();
    let reader = crate::fasta::open_reads(gaf_path).map_err(|e| {
        io::Error::new(e.kind(), format!("failed to open GAF '{}': {}", gaf_path.display(), e))
    })?;
    for line in reader.lines() {
        let line = line?;
        let line = line.trim();
        // '@' = header lines of vg giraffe GAFs
        if line.is_empty() || line.starts_with('#') || line.starts_with('@') {
            continue;
        }
        let mut fields = line.split('\t');
        if let (Some(name), Some(_), Some(start), Some(end)) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        {
            *keys
                .entry((name.to_string(), start.to_string(), end.to_string()))
                .or_insert(0) += 1;
        }
    }
    Ok(keys)
}

fn project_gaf_records(
    gaf_path: &Path,
    segment_by_name: &FxHashMap<String, SegmentInfo>,
    mut contributions: Option<&mut dyn Write>,
    weight_queries: bool,
    bases: bool,
) -> io::Result<ProjectionCounts> {
    let query_keys = if weight_queries {
        let keys = count_query_keys(gaf_path)?;
        log::info!(
            "--weight-queries: {} distinct (query name, start, end) keys, {} of them on more than one GAF record",
            keys.len(),
            keys.values().filter(|&&n| n > 1).count()
        );
        Some(keys)
    } else {
        None
    };
    let mut reader = crate::fasta::open_reads(gaf_path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("failed to open GAF '{}': {}", gaf_path.display(), e),
        )
    })?;
    let mut raw_line = String::new();
    let mut line_no = 0usize;
    let mut unmapped = 0u64;
    let mut projection = ProjectionCounts {
        weighted_bp: (weight_queries || bases).then(FxHashMap::default),
        ..Default::default()
    };
    let mut field_bounds: Vec<(usize, usize)> = Vec::with_capacity(16);
    let mut segment_visits: FxHashMap<u32, u64> = FxHashMap::default();

    loop {
        raw_line.clear();
        if reader.read_line(&mut raw_line)? == 0 {
            break;
        }
        line_no += 1;
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('@') {
            continue;
        }
        field_bounds.clear();
        let bytes = line.as_bytes();
        let mut start = 0usize;
        for (idx, &b) in bytes.iter().enumerate() {
            if b == b'\t' {
                field_bounds.push((start, idx));
                start = idx + 1;
            }
        }
        field_bounds.push((start, bytes.len()));
        if field_bounds.len() < 12 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "GAF line {} has {} field(s); expected at least 12",
                    line_no,
                    field_bounds.len()
                ),
            ));
        }

        let path_field = &line[field_bounds[5].0..field_bounds[5].1];
        if path_field == "*" {
            unmapped += 1;
            continue;
        }
        projection.total_records += 1;
        let read_ordinal = projection.total_records;
        let read_name = &line[field_bounds[0].0..field_bounds[0].1];
        let path_start = parse_u64_field(
            &line[field_bounds[7].0..field_bounds[7].1],
            "path_start",
            line_no,
        )?;
        let path_end = parse_u64_field(
            &line[field_bounds[8].0..field_bounds[8].1],
            "path_end",
            line_no,
        )?;
        if path_end <= path_start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "GAF line {} has empty path interval {}-{}",
                    line_no, path_start, path_end
                ),
            ));
        }

        let records_with_key = match &query_keys {
            Some(keys) => {
                let key = (
                    read_name.to_string(),
                    line[field_bounds[2].0..field_bounds[2].1].to_string(),
                    line[field_bounds[3].0..field_bounds[3].1].to_string(),
                );
                keys.get(&key).copied().ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("GAF line {line_no} has a query key the first pass did not see: the GAF changed while it was read"),
                    )
                })? as f64
            }
            None => 1.0,
        };
        let walk = parse_gaf_walk(path_field, line_no)?;
        let mut cursor = 0u64;
        let mut retained = false;
        segment_visits.clear();
        for (step_offset, step) in walk.iter().enumerate() {
            let segment = segment_by_name.get(&step.segment_name).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "GAF line {} references unknown GFA segment '{}'",
                        line_no, step.segment_name
                    ),
                )
            })?;
            let step_start = cursor;
            let step_end = step_start.checked_add(segment.length).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("GAF line {} walk length overflows u64", line_no),
                )
            })?;
            cursor = step_end;
            let overlap_start = step_start.max(path_start);
            let overlap_end = step_end.min(path_end);
            if overlap_end <= overlap_start {
                continue;
            }

            retained = true;
            projection.contributed_steps += 1;
            *projection.counts.entry(segment.feature_id).or_insert(0) += 1;
            if let Some(weighted) = projection.weighted_bp.as_mut() {
                *weighted.entry(segment.feature_id).or_insert(0.0) +=
                    (overlap_end - overlap_start) as f64 / records_with_key;
            }
            let visit = segment_visits.entry(segment.feature_id).or_insert(0);
            *visit += 1;
            if let Some(out) = contributions.as_mut() {
                write!(
                    out,
                    "{read_name}\t{read_ordinal}\t{}\t{}\t{}\t{}\t{}\t1\t",
                    step_offset + 1,
                    step.segment_name,
                    step.orientation,
                    segment.feature_id,
                    *visit
                )?;
                if *visit == 1 {
                    writeln!(out, "first visit to segment in read; counted")?;
                } else {
                    writeln!(out, "repeated visit {} to segment in read; counted again", *visit)?;
                }
            }
        }

        if path_end > cursor {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "GAF line {} path_end {} exceeds graph-walk length {}",
                    line_no, path_end, cursor
                ),
            ));
        }
        if retained {
            projection.retained_records += 1;
        }
    }
    log::info!("GAF '{}': {} records, {unmapped} unmapped records skipped", gaf_path.display(), projection.total_records);

    Ok(projection)
}

/// gafpack's output: one value per node ID from the smallest to the largest, `-` = stdout.
fn write_gafpack(
    config: &GfaProjectionConfig<'_>,
    graph: &crate::commands::genotype::NormalizedGraph,
    bases: &FxHashMap<u32, f64>,
) -> io::Result<usize> {
    let mut nodes = Vec::with_capacity(graph.segments.len());
    for s in &graph.segments {
        let id = s.name.parse::<usize>().map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("gafpack outputs need numeric segment names, got '{}'", s.name),
            )
        })?;
        nodes.push((id, s.length, bases.get(&s.feature_id).copied().unwrap_or(0.0)));
    }
    let min = nodes.iter().map(|n| n.0).min().ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidData, "the GFA has no segments")
    })?;
    let max = nodes.iter().map(|n| n.0).max().unwrap_or(min);
    let (mut len, mut cov) = (vec![0u64; max - min + 1], vec![0.0f64; max - min + 1]);
    for (id, l, c) in nodes {
        len[id - min] = l;
        cov[id - min] = c;
    }
    if config.len_scale {
        for (c, &l) in cov.iter_mut().zip(&len) {
            *c /= l as f64;
        }
    }
    let mut out: Box<dyn Write> = if config.output_path == Path::new("-") {
        Box::new(BufWriter::new(io::stdout().lock()))
    } else {
        create_parent_dir(config.output_path)?;
        Box::new(BufWriter::new(File::create(config.output_path).map_err(with_path(config.output_path))?))
    };
    let sample = config.gaf_path.display();
    if config.output_format == GfaProjectionOutputFormat::GafpackColumn {
        write!(out, "##sample: {sample}\n#coverage\n")?;
        for v in &cov {
            writeln!(out, "{v}")?;
        }
    } else {
        write!(out, "#sample")?;
        for id in min..=max {
            write!(out, "\tnode.{id}")?;
        }
        write!(out, "\n{sample}")?;
        for v in &cov {
            write!(out, "\t{v}")?;
        }
        writeln!(out)?;
    }
    out.flush()?;
    Ok(cov.iter().filter(|&&v| v != 0.0).count())
}

fn sorted_counts(counts: &FxHashMap<u32, u64>) -> BTreeMap<u32, u64> {
    counts
        .iter()
        .filter_map(|(&feature_id, &count)| (count > 0).then_some((feature_id, count)))
        .collect()
}

fn write_typed_pack_tsv(
    path: &Path,
    counts: &FxHashMap<u32, u64>,
    weighted_bp: Option<&FxHashMap<u32, f64>>,
    weight_queries: bool,
    graph_id: &str,
    feature_id_mode: &str,
    contribution_model: GraphContributionModel,
) -> io::Result<usize> {
    create_parent_dir(path)?;
    let mut out = BufWriter::new(File::create(path).map_err(with_path(path))?);
    writeln!(out, "#feature_space\t{}", FeatureSpace::GfaSegment.as_str())?;
    writeln!(out, "#graph_id\t{}", graph_id)?;
    writeln!(out, "#feature_id_mode\t{}", feature_id_mode)?;
    writeln!(
        out,
        "#graph_contribution_model\t{}",
        contribution_model.as_str()
    )?;
    writeln!(out, "#projection_method\t{}", GFA_PROJECTION_METHOD)?;
    let sorted = sorted_counts(counts);
    match weighted_bp {
        None => {
            writeln!(out, "#node_id\tcount")?;
            for (feature_id, count) in &sorted {
                writeln!(out, "{feature_id}\t{count}")?;
            }
        }
        Some(weighted) => {
            writeln!(out, "#weight_queries\t{weight_queries}")?;
            writeln!(out, "#node_id\tcount\tweighted_bp")?;
            for (feature_id, count) in &sorted {
                writeln!(out, "{feature_id}\t{count}\t{}", weighted[feature_id])?;
            }
        }
    }
    out.flush()?;
    Ok(sorted.len())
}

/// Open a temporary file next to the read-contributions table `path` and write
/// the header. A table that would replace an existing file of the run's inputs
/// is an error.
fn create_read_contributions(path: &Path, inputs: &[&Path]) -> io::Result<BufWriter<tempfile::NamedTempFile>> {
    if let Ok(table) = fs::canonicalize(path) {
        if inputs.iter().any(|input| fs::canonicalize(input).is_ok_and(|i| i == table)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("the read-contributions table {} is an input of this run", path.display()),
            ));
        }
    }
    create_parent_dir(path)?;
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    let tmp = tempfile::Builder::new().prefix(".read-contributions.").suffix(".tmp").tempfile_in(dir)?;
    let mut out = BufWriter::new(tmp);
    writeln!(
        out,
        "read_name\tread_ordinal\tstep_index\tsegment_name\torientation\tfeature_id\tsegment_visit_in_read\tcount_delta\texplanation"
    )?;
    Ok(out)
}

/// Move the finished temporary table to its name.
fn publish_read_contributions(tmp: Option<tempfile::NamedTempFile>, path: Option<&Path>) -> io::Result<()> {
    match (tmp, path) {
        (Some(tmp), Some(path)) => tmp.persist(path).map(drop).map_err(|e| e.error),
        _ => Ok(()),
    }
}

fn write_manifest(path: &Path, manifest: &GfaProjectionManifest) -> io::Result<()> {
    create_parent_dir(path)?;
    let file = File::create(path).map_err(with_path(path))?;
    serde_json::to_writer_pretty(file, manifest).map_err(io::Error::other)
}

pub fn load_gfa_projection_bundle(path: impl AsRef<Path>) -> io::Result<GfaProjectionPaths> {
    let root = path.as_ref();
    let (manifest, parent) = super::read_manifest_json::<GfaProjectionManifest>(
        root,
        "GFA projection manifest",
        |m| (m.format.as_str(), m.version),
    )?;
    if manifest.projection_method != GFA_PROJECTION_METHOD {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "projection method '{}' is not a GFA GAF projection",
                manifest.projection_method
            ),
        ));
    }
    if !matches!(
        manifest.feature_space.as_str(),
        "gfa-segment" | "variation-graph-node"
    ) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "projection feature_space '{}' is not a graph-node feature space",
                manifest.feature_space
            ),
        ));
    }

    Ok(GfaProjectionPaths {
        root: root.to_path_buf(),
        graph_path: super::resolve_relative(&parent, &manifest.graph),
        gaf_path: super::resolve_relative(&parent, &manifest.gaf),
        pack_path: super::resolve_relative(&parent, &manifest.pack),
        read_contributions_path: manifest
            .read_contributions
            .as_deref()
            .map(|p| super::resolve_relative(&parent, p)),
        feature_space: manifest.feature_space,
        graph_id: manifest.graph_id,
        feature_id_mode: manifest.feature_id_mode,
        contribution_model: manifest.contribution_model,
    })
}

pub fn project_gaf_to_gfa(config: &GfaProjectionConfig<'_>) -> io::Result<GfaProjectionSummary> {
    let mut gfa_text = String::new();
    crate::fasta::open_reader(config.gfa_path)
        .and_then(|mut r| r.read_to_string(&mut gfa_text))
        .map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("failed to read GFA '{}': {}", config.gfa_path.display(), e),
            )
        })?;
    let graph = parse_normalized_gfa(
        &gfa_text,
        "gfa",
        Some(config.gfa_path.to_path_buf()),
        None,
        FeatureSpace::GfaSegment.as_str(),
        config.feature_id_mode,
    )?;

    let mut segment_by_name = FxHashMap::default();
    for segment in &graph.segments {
        segment_by_name.insert(
            segment.name.clone(),
            SegmentInfo {
                feature_id: segment.feature_id,
                length: segment.length,
            },
        );
    }

    let debug_path = match config.output_format {
        GfaProjectionOutputFormat::ProjectionBundle => {
            fs::create_dir_all(config.output_path).map_err(with_path(config.output_path))?;
            Some(config.output_path.join(DEFAULT_READ_CONTRIBUTIONS_NAME))
        }
        GfaProjectionOutputFormat::PackTsv => config.read_contributions_path.map(Path::to_path_buf),
        GfaProjectionOutputFormat::Gafpack | GfaProjectionOutputFormat::GafpackColumn => None,
    };
    let gafpack = matches!(
        config.output_format,
        GfaProjectionOutputFormat::Gafpack | GfaProjectionOutputFormat::GafpackColumn
    );
    if config.len_scale && !gafpack {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--len-scale applies to -o gafpack and -o gafpack-column",
        ));
    }
    // Rows go to a new temporary file next to the table, published after the
    // pack: a failed run leaves no table. A fixed `<path>.tmp` could be the
    // input GAF itself, truncated before it was read.
    let inputs = [config.gaf_path, config.gfa_path];
    let mut debug_out = debug_path
        .as_deref()
        .map(|path| create_read_contributions(path, &inputs))
        .transpose()?;
    if config.weight_queries && !gafpack && config.contribution_model != GraphContributionModel::LengthNormalized {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--weight-queries counts aligned bases, which genotyping divides by segment length: use it with --graph-contribution-model length-normalized",
        ));
    }
    let projection = project_gaf_records(
        config.gaf_path,
        &segment_by_name,
        debug_out.as_mut().map(|out| out as &mut dyn Write),
        config.weight_queries,
        gafpack || config.contribution_model == GraphContributionModel::LengthNormalized,
    )?;
    let debug_tmp = debug_out
        .map(|out| out.into_inner().map_err(io::IntoInnerError::into_error))
        .transpose()?;
    let feature_id_mode = graph.effective_feature_id_mode.as_str().to_string();
    let contribution_model = config.contribution_model.as_str().to_string();

    match config.output_format {
        GfaProjectionOutputFormat::Gafpack | GfaProjectionOutputFormat::GafpackColumn => {
            let weighted = projection.weighted_bp.as_ref().expect("bases are tracked for gafpack outputs");
            let nonzero_features = write_gafpack(config, &graph, weighted)?;
            Ok(GfaProjectionSummary {
                output_path: config.output_path.to_path_buf(),
                pack_path: config.output_path.to_path_buf(),
                read_contributions_path: None,
                feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
                graph_id: graph.graph_id,
                feature_id_mode,
                contribution_model,
                total_records: projection.total_records,
                retained_records: projection.retained_records,
                contributed_steps: projection.contributed_steps,
                nonzero_features,
            })
        }
        GfaProjectionOutputFormat::ProjectionBundle => {
            let pack_path = config.output_path.join(DEFAULT_PACK_NAME);
            let gaf_copy_path = config.output_path.join(DEFAULT_GAF_NAME);
            let nonzero_features = write_typed_pack_tsv(
                &pack_path,
                &projection.counts,
                projection.weighted_bp.as_ref(),
                config.weight_queries,
                &graph.graph_id,
                &feature_id_mode,
                config.contribution_model,
            )?;
            fs::copy(config.gaf_path, &gaf_copy_path).map_err(|e| {
                io::Error::new(
                    e.kind(),
                    format!(
                        "failed to copy GAF '{}' to '{}': {}",
                        config.gaf_path.display(),
                        gaf_copy_path.display(),
                        e
                    ),
                )
            })?;
            let manifest = GfaProjectionManifest {
                format: PROJECTION_FORMAT.to_string(),
                version: PROJECTION_VERSION,
                projection_method: GFA_PROJECTION_METHOD.to_string(),
                graph: path_string(config.gfa_path),
                gaf: DEFAULT_GAF_NAME.to_string(),
                pack: DEFAULT_PACK_NAME.to_string(),
                read_contributions: Some(DEFAULT_READ_CONTRIBUTIONS_NAME.to_string()),
                feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
                graph_id: graph.graph_id.clone(),
                feature_id_mode: feature_id_mode.clone(),
                contribution_model: contribution_model.clone(),
                read_space: "gaf-graph-walk".to_string(),
            };
            write_manifest(&config.output_path.join("manifest.json"), &manifest)?;
            publish_read_contributions(debug_tmp, debug_path.as_deref())?;
            Ok(GfaProjectionSummary {
                output_path: config.output_path.to_path_buf(),
                pack_path,
                read_contributions_path: debug_path,
                feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
                graph_id: graph.graph_id,
                feature_id_mode,
                contribution_model,
                total_records: projection.total_records,
                retained_records: projection.retained_records,
                contributed_steps: projection.contributed_steps,
                nonzero_features,
            })
        }
        GfaProjectionOutputFormat::PackTsv => {
            let nonzero_features = write_typed_pack_tsv(
                config.output_path,
                &projection.counts,
                projection.weighted_bp.as_ref(),
                config.weight_queries,
                &graph.graph_id,
                &feature_id_mode,
                config.contribution_model,
            )?;
            publish_read_contributions(debug_tmp, debug_path.as_deref())?;
            Ok(GfaProjectionSummary {
                output_path: config.output_path.to_path_buf(),
                pack_path: config.output_path.to_path_buf(),
                read_contributions_path: debug_path,
                feature_space: FeatureSpace::GfaSegment.as_str().to_string(),
                graph_id: graph.graph_id,
                feature_id_mode,
                contribution_model,
                total_records: projection.total_records,
                retained_records: projection.retained_records,
                contributed_steps: projection.contributed_steps,
                nonzero_features,
            })
        }
    }
}
