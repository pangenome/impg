#![allow(clippy::too_many_arguments)]
#![allow(clippy::type_complexity)]
use clap::{CommandFactory, FromArgMatches, Parser, Subcommand};
use coitrees::{Interval, IntervalTree};
use crossbeam_channel as channel;
use impg::alignment_record::{AlignmentFormat, AlignmentRecord};
use impg::commands::{
    depth, ensure_parent_dir, genotype, graph, infer, lace, partition,
    read_text_from_path_or_stdin, refine, render, similarity, untangle,
    write_text_to_path_or_stdout,
};
use impg::impg::{push_cigar_run, AdjustedInterval, CigarOp, Impg};
use impg::impg_index::{ImpgIndex, ImpgWrapper};
use impg::multi_impg::MultiImpg;
use impg::onealn::OneAlnParser;
use impg::seqidx::SequenceIndex;
use impg::sequence_index::{SequenceIndex as SeqIndexTrait, UnifiedSequenceIndex};
use impg::subset_filter::{apply_subset_filter, load_subset_filter, SubsetFilter};
use impg::tpa_parser::TpaParser;
use log::{debug, error, info, warn};
use rayon::prelude::*;
use rayon::ThreadPoolBuilder;
use rustc_hash::FxHashMap;
use std::collections::{hash_map::DefaultHasher, BTreeMap};
use std::fs::{self, File};
use std::hash::{Hash, Hasher};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::num::NonZeroUsize;
#[cfg(unix)]
use std::os::fd::{AsRawFd, RawFd};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{
    atomic::{AtomicU64, AtomicUsize, Ordering},
    Arc,
};
use std::time::{Duration, Instant};

/// Parse a size value with optional k/m/g suffix (case-insensitive).
///
/// Delegates to sweepga's metric parser so impg and sweepga interpret
/// user-facing distance/size suffixes the same way.
fn parse_size(s: &str) -> Result<u64, String> {
    sweepga::parse_metric_number(s.trim())
}

/// Parse a non-negative bp distance with optional metric suffix.
///
/// Internal merge distance code still uses `i32`, so reject values that do
/// not fit instead of silently wrapping or truncating.
fn parse_merge_distance(s: &str) -> Result<i32, String> {
    let value = sweepga::parse_metric_number(s.trim())?;
    i32::try_from(value).map_err(|_| {
        format!(
            "merge distance {value} exceeds maximum supported value {}",
            i32::MAX
        )
    })
}

/// Parse a partition window size: at least 1 bp and at most `i32::MAX` bp,
/// because window boundaries are stored as `i32` and a 0 bp window never advances.
fn parse_window_size(s: &str) -> Result<usize, String> {
    let value = parse_usize_size(s)?;
    // parse_metric_number truncates fractions; refuse them
    let t = s.trim();
    let (num, mult) = match t.chars().last() {
        Some('k' | 'K') => (&t[..t.len() - 1], 1e3),
        Some('m' | 'M') => (&t[..t.len() - 1], 1e6),
        Some('g' | 'G') => (&t[..t.len() - 1], 1e9),
        _ => (t, 1.0),
    };
    let exact = num
        .parse::<f64>()
        .map_err(|e| format!("invalid window size '{s}': {e}"))?
        * mult;
    if (exact - exact.round()).abs() > 1e-6 {
        return Err(format!(
            "window size '{s}' is {exact} bp: it must be a whole number of bp"
        ));
    }
    if value == 0 {
        return Err(
            "window size must be at least 1 bp: a window of 0 bp never advances".to_string(),
        );
    }
    if value > i32::MAX as usize {
        return Err(format!(
            "window size {value} exceeds the maximum supported value {}",
            i32::MAX
        ));
    }
    Ok(value)
}

fn parse_usize_size(s: &str) -> Result<usize, String> {
    let value = parse_size(s)?;
    usize::try_from(value).map_err(|_| format!("size {value} exceeds usize::MAX"))
}

fn parse_round_count(s: &str) -> Result<usize, String> {
    match s.trim().to_ascii_lowercase().as_str() {
        "until-done" | "done" | "exhaustive" | "all" | "inf" | "infinite" => Ok(usize::MAX),
        _ => parse_usize_size(s),
    }
}

fn resolve_syng_syncmer_params(
    legacy_syncmer_k: Option<u32>,
    smer_length: Option<u32>,
    legacy_syncmer_w: Option<u32>,
    syncmer_length: Option<u32>,
    seed: u32,
) -> io::Result<impg::syng::SyncmerParams> {
    let s = smer_length.or(legacy_syncmer_k).unwrap_or(8);
    if s == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "syng smer length must be greater than 0",
        ));
    }

    let total_k = match (syncmer_length, legacy_syncmer_w) {
        (Some(total), None) => total,
        (None, Some(w)) => s.checked_add(w).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "syng syncmer length overflowed u32",
            )
        })?,
        (None, None) => 63,
        (Some(_), Some(_)) => unreachable!("clap conflicts_with prevents this"),
    };

    if total_k == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "syng syncmer length must be greater than 0",
        ));
    }
    if total_k % 2 == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("syng syncmer length must be odd, got {}", total_k),
        ));
    }
    if total_k <= s {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "syng syncmer length ({}) must be greater than smer length ({})",
                total_k, s
            ),
        ));
    }

    Ok(impg::syng::SyncmerParams {
        k: s,
        w: total_k - s,
        seed,
    })
}

fn parse_render_engine_spec(raw: &str) -> io::Result<(String, SyngGfaMode)> {
    let mut parts = raw.split(',').map(str::trim).filter(|p| !p.is_empty());
    let head = parts.next().unwrap_or("syng");
    if parts.next().is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "render --engine currently accepts syng:raw or syng:blunt; syncmer parameter assertions are supported on --gfa-engine",
        ));
    }

    let (name, suffix) = head
        .split_once(':')
        .map_or((head, None), |(name, suffix)| (name, Some(suffix)));
    let name = name.trim().replace('_', "-").to_ascii_lowercase();
    match name.as_str() {
        "syng" | "syng-native" => {
            let mode = if let Some(suffix) = suffix {
                SyngGfaMode::parse(&format!("syng:{suffix}"))?
            } else {
                SyngGfaMode::Blunt
            };
            Ok(("syng-native".to_string(), mode))
        }
        "poa" | "seqwish" | "pggb" => {
            if suffix.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("render --engine '{}' does not accept a ':' mode", raw),
                ));
            }
            Ok((name, SyngGfaMode::Blunt))
        }
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unsupported render engine '{other}'; expected syng, poa, seqwish, or pggb"),
        )),
    }
}

fn apply_gfa_output_engine_shorthand(
    output_format: String,
    engine_cli: &mut EngineCliOpts,
) -> io::Result<String> {
    let (graph_format, raw_engine_spec) =
        if let Some(raw_engine_spec) = output_format.strip_prefix("gfa:") {
            ("gfa", raw_engine_spec)
        } else if let Some(raw_engine_spec) = output_format.strip_prefix("vcf:") {
            ("vcf", raw_engine_spec)
        } else {
            return Ok(output_format);
        };
    let output_example = if graph_format == "vcf" {
        "-o vcf:syng:blunt"
    } else {
        "-o gfa:syng:blunt"
    };
    let engine_spec = raw_engine_spec.trim();
    if engine_spec.trim().is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("-o {graph_format}:<engine> requires an engine spec, e.g. {output_example}"),
        ));
    }

    let pipeline = GraphPipelineSpec::parse(engine_spec).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid -o {graph_format}:{}: {}", engine_spec, e),
        )
    })?;
    let mut engine_start = 0usize;

    if pipeline
        .stages
        .get(engine_start)
        .is_some_and(|stage| stage.name == "sweepga")
    {
        if !pipeline.stages[engine_start].params.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "-o {graph_format}:{} sweepga stage does not accept comma parameters yet",
                    engine_spec
                ),
            ));
        }
        engine_start += 1;
    }
    if let Some(stage) = pipeline.stages.get(engine_start) {
        if matches!(stage.name.as_str(), "wfmash" | "fastga") {
            if !stage.params.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "-o {graph_format}:{} aligner stage '{}' does not accept comma parameters yet",
                        engine_spec, stage.name
                    ),
                ));
            }
            engine_cli.aln.sw.aligner = stage.name.clone();
            engine_start += 1;
        }
    }

    if engine_start >= pipeline.stages.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "-o {graph_format}:{} is missing a graph engine after the alignment prefix",
                engine_spec
            ),
        ));
    }
    engine_cli.engine_raw = pipeline.stages_from(engine_start).to_spec();
    Ok(graph_format.to_string())
}

#[derive(Debug, Clone)]
struct SyngAgcRecord {
    sample: String,
    contig: String,
    name: String,
    length: usize,
}

fn primary_fasta_name(header: &str) -> &str {
    header.split_whitespace().next().unwrap_or("")
}

fn syng_sequence_name(sample: &str, contig: &str) -> String {
    let primary = primary_fasta_name(contig);
    if primary.contains('#') {
        primary.to_string()
    } else {
        format!("{}@{}", primary, sample)
    }
}

fn read_syng_fasta_sequences(fasta_path: &str) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut sequences = Vec::new();
    impg::fasta::for_each_record(Path::new(fasta_path), |name, seq| {
        if !name.is_empty() && !seq.is_empty() {
            sequences.push((name, seq));
        }
        Ok(())
    })?;
    Ok(sequences)
}

fn collect_syng_agc_records(agc_path: &str) -> io::Result<Vec<SyngAgcRecord>> {
    let config = ragc_core::DecompressorConfig { verbosity: 0 };
    let mut decompressor = ragc_core::Decompressor::open(agc_path, config).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Failed to open AGC file '{}': {}", agc_path, e),
        )
    })?;

    let samples = decompressor.list_samples();
    let mut records = Vec::new();
    for sample in samples {
        let contigs = decompressor.list_contigs_names_only(&sample).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Failed to list contigs of AGC sample '{}': {}", sample, e),
            )
        })?;
        for contig in contigs {
            let length = decompressor
                .get_contig_length(&sample, &contig)
                .map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Failed to get length for contig '{}@{}': {}",
                            contig, sample, e
                        ),
                    )
                })?;
            records.push(SyngAgcRecord {
                name: syng_sequence_name(&sample, &contig),
                sample: sample.clone(),
                contig,
                length,
            });
        }
    }
    Ok(records)
}

fn read_syng_agc_record(
    decompressor: &mut ragc_core::Decompressor,
    record: &SyngAgcRecord,
) -> io::Result<Vec<u8>> {
    let contig_data = decompressor
        .get_contig_range(&record.sample, &record.contig, 0, record.length)
        .map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Failed to decompress contig '{}@{}': {}",
                    record.contig, record.sample, e
                ),
            )
        })?;
    Ok(impg::agc_index::numeric_to_ascii(&contig_data))
}

fn format_duration(duration: Duration) -> String {
    if duration.as_secs() >= 60 {
        let mins = duration.as_secs() / 60;
        let secs = duration.as_secs_f64() - (mins * 60) as f64;
        format!("{}m{:.3}s", mins, secs)
    } else if duration.as_secs() > 0 {
        format!("{:.3}s", duration.as_secs_f64())
    } else if duration.as_millis() > 0 {
        format!("{:.3}ms", duration.as_secs_f64() * 1_000.0)
    } else {
        format!("{}us", duration.as_micros())
    }
}

fn parse_sequence_record_name(line: &str, marker: char) -> String {
    line.strip_prefix(marker)
        .unwrap_or("")
        .split_whitespace()
        .next()
        .unwrap_or("")
        .to_string()
}

fn sequence_record_name_bytes(line: &[u8], marker: u8) -> &[u8] {
    let start = usize::from(line.first() == Some(&marker));
    let end = line[start..]
        .iter()
        .position(|b| b.is_ascii_whitespace())
        .map(|pos| start + pos)
        .unwrap_or(line.len());
    &line[start..end]
}

fn strip_line_ending_bytes(line: &mut Vec<u8>) {
    if line.ends_with(b"\n") {
        line.pop();
        if line.ends_with(b"\r") {
            line.pop();
        }
    }
}

fn is_blank_line_bytes(line: &[u8]) -> bool {
    line.iter().all(|b| b.is_ascii_whitespace())
}

fn read_query_sequences(path: &str) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut reader = impg::fasta::open_reader_with_capacity(Path::new(path), 8 * 1024 * 1024)?;

    let mut first_line = String::new();
    loop {
        first_line.clear();
        if reader.read_line(&mut first_line)? == 0 {
            return Ok(Vec::new());
        }
        if !first_line.trim().is_empty() {
            break;
        }
    }

    if first_line.starts_with('>') {
        read_fasta_records(reader, first_line)
    } else if first_line.starts_with('@') {
        read_fastq_records(reader, first_line)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("query file '{}' is not FASTA or FASTQ", path),
        ))
    }
}

fn read_fasta_records<R: BufRead>(
    reader: R,
    first_line: String,
) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut sequences = Vec::new();
    let mut current_name = parse_sequence_record_name(&first_line, '>');
    let mut current_seq = Vec::new();
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('>') {
            sequences.push((
                std::mem::take(&mut current_name),
                std::mem::take(&mut current_seq),
            ));
            current_name = parse_sequence_record_name(&line, '>');
            current_seq.clear();
        } else {
            current_seq.extend(line.trim().as_bytes());
        }
    }
    sequences.push((current_name, current_seq));
    Ok(sequences)
}

fn read_fastq_records<R: BufRead>(
    mut reader: R,
    mut header: String,
) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut sequences = Vec::new();
    loop {
        if !header.starts_with('@') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ record header must start with '@'",
            ));
        }
        let name = parse_sequence_record_name(&header, '@');

        let mut seq = String::new();
        let mut plus = String::new();
        let mut qual = String::new();
        if reader.read_line(&mut seq)? == 0
            || reader.read_line(&mut plus)? == 0
            || reader.read_line(&mut qual)? == 0
        {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record",
            ));
        }
        if !plus.starts_with('+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ separator line must start with '+'",
            ));
        }
        sequences.push((name, seq.trim().as_bytes().to_vec()));

        header.clear();
        loop {
            if reader.read_line(&mut header)? == 0 {
                return Ok(sequences);
            }
            if !header.trim().is_empty() {
                break;
            }
            header.clear();
        }
    }
}

fn write_syng_map_gaf<W: Write>(
    out: &mut W,
    query_name: &[u8],
    query_len: u64,
    syncmer_len: u64,
    syncmers: &[impg::syng::SyngQuerySyncmer],
) -> io::Result<()> {
    if syncmers.is_empty() {
        return Ok(());
    }
    let qstart = syncmers.iter().map(|s| s.query_pos).min().unwrap_or(0);
    let qend = syncmers
        .iter()
        .map(|s| s.query_pos.saturating_add(syncmer_len))
        .max()
        .unwrap_or(qstart)
        .min(query_len);
    let mut path = String::new();
    for sm in syncmers {
        let orient = if sm.signed_node >= 0 { '>' } else { '<' };
        path.push(orient);
        path.push_str(&sm.node_id.to_string());
    }
    let mut query_positions = String::from("qp:B:I");
    for sm in syncmers {
        query_positions.push(',');
        query_positions.push_str(&sm.query_pos.to_string());
    }
    let path_len = (syncmers.len() as u64).saturating_mul(syncmer_len);
    let matches = path_len.min(qend.saturating_sub(qstart));
    let block_len = qend.saturating_sub(qstart);
    out.write_all(query_name)?;
    writeln!(
        out,
        "\t{}\t{}\t{}\t+\t{}\t{}\t0\t{}\t{}\t{}\t0\tan:i:{}\tsk:i:{}\t{}",
        query_len,
        qstart,
        qend,
        path,
        path_len,
        path_len,
        matches,
        block_len,
        syncmers.len(),
        syncmer_len,
        query_positions
    )
}

fn write_syng_map_paf<W: Write>(
    out: &mut W,
    hit: &impg::syng::SyngMapHit,
    syncmer_len: u64,
) -> io::Result<()> {
    let matches = (hit.anchors as u64).saturating_mul(syncmer_len);
    let block_len = hit
        .query_end
        .saturating_sub(hit.query_start)
        .max(hit.target_end.saturating_sub(hit.target_start));
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t0\tan:i:{}\tsk:i:{}",
        hit.query_name,
        hit.query_len,
        hit.query_start,
        hit.query_end,
        hit.strand,
        hit.target_name,
        hit.target_len,
        hit.target_start,
        hit.target_end,
        matches,
        block_len,
        hit.anchors,
        syncmer_len
    )
}

const SYNG_GAF_MAP_CHUNK_READS: usize = 4096;
const SYNG_GAF_MAP_AVG_NAME_LEN: usize = 32;
const SYNG_GAF_MAP_AVG_SEQ_LEN: usize = 256;

struct SyngGafQueryRecord {
    name_start: usize,
    name_end: usize,
    seq_start: usize,
    seq_end: usize,
}

struct SyngGafQueryChunk {
    names: Vec<u8>,
    seqs: Vec<u8>,
    records: Vec<SyngGafQueryRecord>,
}

impl SyngGafQueryChunk {
    fn with_capacity() -> Self {
        Self {
            names: Vec::with_capacity(SYNG_GAF_MAP_CHUNK_READS * SYNG_GAF_MAP_AVG_NAME_LEN),
            seqs: Vec::with_capacity(SYNG_GAF_MAP_CHUNK_READS * SYNG_GAF_MAP_AVG_SEQ_LEN),
            records: Vec::with_capacity(SYNG_GAF_MAP_CHUNK_READS),
        }
    }

    fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    fn len(&self) -> usize {
        self.records.len()
    }

    fn push(&mut self, name: &[u8], seq: &[u8]) {
        let name_start = self.names.len();
        self.names.extend_from_slice(name);
        let name_end = self.names.len();
        let seq_start = self.seqs.len();
        self.seqs.extend_from_slice(seq);
        let seq_end = self.seqs.len();
        self.records.push(SyngGafQueryRecord {
            name_start,
            name_end,
            seq_start,
            seq_end,
        });
    }
}

struct SyngGafMapChunk {
    bytes: Vec<u8>,
    queries: usize,
    records: usize,
    anchors: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct SyngGafMapStats {
    queries: usize,
    records: usize,
    anchors: usize,
}

#[derive(Default)]
struct SyngGafMapProfile {
    reader_total_ns: AtomicU64,
    reader_send_wait_ns: AtomicU64,
    worker_recv_wait_ns: AtomicU64,
    worker_compute_ns: AtomicU64,
    worker_send_wait_ns: AtomicU64,
    writer_recv_wait_ns: AtomicU64,
    writer_write_ns: AtomicU64,
    query_chunks: AtomicUsize,
    worker_chunks: AtomicUsize,
    writer_chunks: AtomicUsize,
    output_bytes: AtomicU64,
}

fn add_profile_duration(counter: &AtomicU64, duration: Duration) {
    counter.fetch_add(
        duration.as_nanos().min(u128::from(u64::MAX)) as u64,
        Ordering::Relaxed,
    );
}

fn add_profile_len(counter: &AtomicU64, len: usize) {
    counter.fetch_add(len.min(u64::MAX as usize) as u64, Ordering::Relaxed);
}

fn profile_duration(counter: &AtomicU64) -> Duration {
    Duration::from_nanos(counter.load(Ordering::Relaxed))
}

fn create_map_output_writer(path: &str) -> io::Result<Box<dyn Write + Send>> {
    let file = File::create(path)?;
    let writer: Box<dyn Write + Send> = Box::new(BufWriter::with_capacity(1024 * 1024, file));
    if path.ends_with(".zst") || path.ends_with(".zstd") {
        niffler::send::get_writer(
            writer,
            niffler::send::compression::Format::Zstd,
            niffler::Level::Six,
        )
        .map_err(io::Error::other)
    } else {
        Ok(writer)
    }
}

fn create_plain_map_output_writer(path: &str) -> io::Result<Box<dyn Write + Send>> {
    let file = File::create(path)?;
    Ok(Box::new(BufWriter::with_capacity(1024 * 1024, file)))
}

fn emit_syng_map<W: Write>(
    out: &mut W,
    syng_index: &impg::syng::SyngIndex,
    queries: Vec<(String, Vec<u8>)>,
    output_format: &str,
    min_anchors: usize,
    chain_budget: u64,
    max_hits: usize,
    seed_filter: impg::syng::SyngSeedFilter,
) -> io::Result<()> {
    let syncmer_len = (syng_index.params.k + syng_index.params.w) as u64;
    match output_format {
        "gaf" => {
            for (query_name, query_seq) in queries {
                let mut syncmers = syng_index.matched_syncmers_in_sequence(&query_seq);
                if syncmers.len() < min_anchors {
                    continue;
                }
                syncmers.sort_by(|a, b| {
                    a.query_pos
                        .cmp(&b.query_pos)
                        .then(a.node_id.cmp(&b.node_id))
                });
                write_syng_map_gaf(
                    out,
                    query_name.as_bytes(),
                    query_seq.len() as u64,
                    syncmer_len,
                    &syncmers,
                )?;
            }
        }
        "paf" => {
            for (query_name, query_seq) in queries {
                let mut hits = syng_index.map_sequence(
                    &query_name,
                    &query_seq,
                    min_anchors,
                    chain_budget,
                    seed_filter,
                )?;
                if max_hits > 0 && hits.len() > max_hits {
                    hits.truncate(max_hits);
                }
                for hit in hits {
                    write_syng_map_paf(out, &hit, syncmer_len)?;
                }
            }
        }
        other => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "unsupported map output format '{}'; expected 'gaf', 'paf', or 'pack'",
                    other
                ),
            ));
        }
    }
    Ok(())
}

fn build_syng_map_gaf_chunk(
    syng_matcher: &mut impg::syng::SyngMatcherWorker<'_>,
    chunk: &SyngGafQueryChunk,
    min_anchors: usize,
    syncmer_len: u64,
) -> SyngGafMapChunk {
    let mut bytes = Vec::new();
    let mut records = 0usize;
    let mut anchors = 0usize;
    let mut syncmers = Vec::new();
    for record in &chunk.records {
        let query_name = &chunk.names[record.name_start..record.name_end];
        let query_seq = &chunk.seqs[record.seq_start..record.seq_end];
        syng_matcher.matched_syncmers_in_sequence_into(query_seq, &mut syncmers);
        if syncmers.len() < min_anchors {
            continue;
        }
        syncmers.sort_by(|a, b| {
            a.query_pos
                .cmp(&b.query_pos)
                .then(a.node_id.cmp(&b.node_id))
        });
        anchors += syncmers.len();
        records += 1;
        write_syng_map_gaf(
            &mut bytes,
            query_name,
            query_seq.len() as u64,
            syncmer_len,
            &syncmers,
        )
        .expect("writing GAF to a Vec should not fail");
    }
    SyngGafMapChunk {
        bytes,
        queries: chunk.len(),
        records,
        anchors,
    }
}

fn write_ordered_syng_gaf_chunks<W: Write>(
    out: &mut W,
    rx: channel::Receiver<(usize, SyngGafMapChunk)>,
    profile: Option<Arc<SyngGafMapProfile>>,
) -> io::Result<SyngGafMapStats> {
    let mut pending: BTreeMap<usize, SyngGafMapChunk> = BTreeMap::new();
    let mut next_chunk = 0usize;
    let mut stats = SyngGafMapStats::default();

    loop {
        let recv_start = Instant::now();
        let Ok((idx, chunk)) = rx.recv() else {
            break;
        };
        if let Some(profile) = &profile {
            add_profile_duration(&profile.writer_recv_wait_ns, recv_start.elapsed());
        }
        pending.insert(idx, chunk);
        while let Some(chunk) = pending.remove(&next_chunk) {
            let write_start = Instant::now();
            out.write_all(&chunk.bytes)?;
            if let Some(profile) = &profile {
                add_profile_duration(&profile.writer_write_ns, write_start.elapsed());
                profile.writer_chunks.fetch_add(1, Ordering::Relaxed);
                add_profile_len(&profile.output_bytes, chunk.bytes.len());
            }
            stats.queries += chunk.queries;
            stats.records += chunk.records;
            stats.anchors += chunk.anchors;
            next_chunk += 1;
        }
    }

    if !pending.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!(
                "GAF worker channel closed before chunk {} was written",
                next_chunk
            ),
        ));
    }

    Ok(stats)
}

fn flush_query_chunk<F>(
    chunk_idx: &mut usize,
    chunk: &mut SyngGafQueryChunk,
    on_chunk: &mut F,
) -> io::Result<()>
where
    F: FnMut(usize, SyngGafQueryChunk) -> io::Result<()>,
{
    if chunk.is_empty() {
        return Ok(());
    }
    let to_send = std::mem::replace(chunk, SyngGafQueryChunk::with_capacity());
    on_chunk(*chunk_idx, to_send)?;
    *chunk_idx += 1;
    Ok(())
}

fn stream_fasta_query_chunks<R, F>(
    reader: R,
    first_line: String,
    on_chunk: &mut F,
) -> io::Result<()>
where
    R: BufRead,
    F: FnMut(usize, SyngGafQueryChunk) -> io::Result<()>,
{
    let mut chunk_idx = 0usize;
    let mut chunk = SyngGafQueryChunk::with_capacity();
    let mut current_name = parse_sequence_record_name(&first_line, '>');
    let mut current_seq = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('>') {
            chunk.push(current_name.as_bytes(), &current_seq);
            if chunk.len() >= SYNG_GAF_MAP_CHUNK_READS {
                flush_query_chunk(&mut chunk_idx, &mut chunk, on_chunk)?;
            }
            current_name = parse_sequence_record_name(&line, '>');
            current_seq.clear();
        } else {
            current_seq.extend(line.trim().as_bytes());
        }
    }

    chunk.push(current_name.as_bytes(), &current_seq);
    flush_query_chunk(&mut chunk_idx, &mut chunk, on_chunk)
}

fn stream_fastq_query_chunks<R, F>(
    mut reader: R,
    mut header: Vec<u8>,
    on_chunk: &mut F,
) -> io::Result<()>
where
    R: BufRead,
    F: FnMut(usize, SyngGafQueryChunk) -> io::Result<()>,
{
    let mut chunk_idx = 0usize;
    let mut chunk = SyngGafQueryChunk::with_capacity();
    let mut seq = Vec::with_capacity(512);
    let mut plus = Vec::with_capacity(128);
    let mut qual = Vec::with_capacity(512);

    loop {
        if !header.starts_with(b"@") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ record header must start with '@'",
            ));
        }
        let name = sequence_record_name_bytes(&header, b'@');

        seq.clear();
        plus.clear();
        qual.clear();
        if reader.read_until(b'\n', &mut seq)? == 0
            || reader.read_until(b'\n', &mut plus)? == 0
            || reader.read_until(b'\n', &mut qual)? == 0
        {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ record",
            ));
        }
        if !plus.starts_with(b"+") {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ separator line must start with '+'",
            ));
        }
        strip_line_ending_bytes(&mut seq);

        chunk.push(name, &seq);
        if chunk.len() >= SYNG_GAF_MAP_CHUNK_READS {
            flush_query_chunk(&mut chunk_idx, &mut chunk, on_chunk)?;
        }

        header.clear();
        loop {
            if reader.read_until(b'\n', &mut header)? == 0 {
                return flush_query_chunk(&mut chunk_idx, &mut chunk, on_chunk);
            }
            if !is_blank_line_bytes(&header) {
                break;
            }
            header.clear();
        }
    }
}

fn stream_query_chunks_with<F>(path: &str, mut on_chunk: F) -> io::Result<()>
where
    F: FnMut(usize, SyngGafQueryChunk) -> io::Result<()>,
{
    let mut reader = impg::fasta::open_reader_with_capacity(Path::new(path), 8 * 1024 * 1024)?;

    let mut first_line = Vec::new();
    loop {
        first_line.clear();
        if reader.read_until(b'\n', &mut first_line)? == 0 {
            return Ok(());
        }
        if !is_blank_line_bytes(&first_line) {
            break;
        }
    }

    if first_line.starts_with(b">") {
        let first_line = String::from_utf8(first_line).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("FASTA header in '{}' is not valid UTF-8: {}", path, e),
            )
        })?;
        stream_fasta_query_chunks(reader, first_line, &mut on_chunk)
    } else if first_line.starts_with(b"@") {
        stream_fastq_query_chunks(reader, first_line, &mut on_chunk)
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("query file '{}' is not FASTA or FASTQ", path),
        ))
    }
}

fn stream_query_chunks(
    path: &str,
    tx: &channel::Sender<(usize, SyngGafQueryChunk)>,
    profile: Option<&Arc<SyngGafMapProfile>>,
) -> io::Result<()> {
    let reader_start = Instant::now();
    let result = stream_query_chunks_with(path, |idx, chunk| {
        if let Some(profile) = profile {
            profile.query_chunks.fetch_add(1, Ordering::Relaxed);
        }
        let send_start = Instant::now();
        let result = tx.send((idx, chunk)).map_err(|_| {
            io::Error::new(
                io::ErrorKind::BrokenPipe,
                "failed to send query chunk to GAF workers",
            )
        });
        if let Some(profile) = profile {
            add_profile_duration(&profile.reader_send_wait_ns, send_start.elapsed());
        }
        result
    });
    if let Some(profile) = profile {
        add_profile_duration(&profile.reader_total_ns, reader_start.elapsed());
    }
    result
}

fn emit_syng_map_gaf_sequential<W: Write>(
    out: &mut W,
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
    syncmer_len: u64,
) -> io::Result<SyngGafMapStats> {
    let mut worker = syng_matcher
        .worker()
        .map_err(|e| io::Error::new(e.kind(), format!("failed to create syng GAF worker: {e}")))?;
    let mut stats = SyngGafMapStats::default();

    stream_query_chunks_with(query_path, |_, chunk| {
        let mapped = build_syng_map_gaf_chunk(&mut worker, &chunk, min_anchors, syncmer_len);
        out.write_all(&mapped.bytes)?;
        stats.queries += mapped.queries;
        stats.records += mapped.records;
        stats.anchors += mapped.anchors;
        Ok(())
    })?;

    Ok(stats)
}

fn emit_syng_map_gaf<W: Write + Send>(
    out: &mut W,
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
) -> io::Result<()> {
    let syncmer_len = (syng_matcher.params.k + syng_matcher.params.w) as u64;
    let start = Instant::now();
    let threads = rayon::current_num_threads();

    if threads <= 1 {
        let stats =
            emit_syng_map_gaf_sequential(out, syng_matcher, query_path, min_anchors, syncmer_len)?;
        info!(
            "Mapped {} query sequences to {} GAF records ({} syncmer anchors) in {:.3}s using {} thread",
            stats.queries,
            stats.records,
            stats.anchors,
            start.elapsed().as_secs_f64(),
            threads
        );
        return Ok(());
    }

    let queue_capacity = threads.saturating_mul(4).max(1);
    let (query_tx, query_rx) = channel::bounded::<(usize, SyngGafQueryChunk)>(queue_capacity);
    let (result_tx, result_rx) = channel::bounded::<(usize, SyngGafMapChunk)>(queue_capacity);
    let profile =
        std::env::var_os("IMPG_PROFILE_MAP").map(|_| Arc::new(SyngGafMapProfile::default()));

    let stats = std::thread::scope(|scope| {
        let writer_profile = profile.clone();
        let writer =
            scope.spawn(move || write_ordered_syng_gaf_chunks(out, result_rx, writer_profile));

        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let query_rx = query_rx.clone();
            let result_tx = result_tx.clone();
            let worker_profile = profile.clone();
            workers.push(scope.spawn(move || -> io::Result<()> {
                let mut worker = syng_matcher.worker().map_err(|e| {
                    io::Error::new(e.kind(), format!("failed to create syng GAF worker: {e}"))
                })?;
                loop {
                    let recv_start = Instant::now();
                    let Ok((idx, chunk)) = query_rx.recv() else {
                        break;
                    };
                    if let Some(profile) = &worker_profile {
                        add_profile_duration(&profile.worker_recv_wait_ns, recv_start.elapsed());
                    }
                    let compute_start = Instant::now();
                    let chunk =
                        build_syng_map_gaf_chunk(&mut worker, &chunk, min_anchors, syncmer_len);
                    if let Some(profile) = &worker_profile {
                        add_profile_duration(&profile.worker_compute_ns, compute_start.elapsed());
                        profile.worker_chunks.fetch_add(1, Ordering::Relaxed);
                    }
                    let send_start = Instant::now();
                    let result = result_tx.send((idx, chunk)).map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::BrokenPipe,
                            "failed to send GAF chunk to writer",
                        )
                    });
                    if let Some(profile) = &worker_profile {
                        add_profile_duration(&profile.worker_send_wait_ns, send_start.elapsed());
                    }
                    result?;
                }
                Ok(())
            }));
        }
        drop(query_rx);
        drop(result_tx);

        let reader_result = stream_query_chunks(query_path, &query_tx, profile.as_ref());
        drop(query_tx);

        let mut worker_errors = Vec::new();
        for worker in workers {
            match worker.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) => worker_errors.push(e.to_string()),
                Err(_) => worker_errors.push("GAF worker thread panicked".to_string()),
            }
        }

        let writer_result = writer
            .join()
            .map_err(|_| io::Error::other("GAF writer thread panicked"))?;
        reader_result?;
        if !worker_errors.is_empty() {
            return Err(io::Error::other(worker_errors.join("; ")));
        }
        writer_result
    })?;

    info!(
        "Mapped {} query sequences to {} GAF records ({} syncmer anchors) in {:.3}s using {} threads",
        stats.queries,
        stats.records,
        stats.anchors,
        start.elapsed().as_secs_f64(),
        threads
    );
    if let Some(profile) = &profile {
        let reader_total = profile_duration(&profile.reader_total_ns);
        let reader_send_wait = profile_duration(&profile.reader_send_wait_ns);
        let reader_scan = reader_total.saturating_sub(reader_send_wait);
        info!(
            "Syng GAF pipeline profile: query_chunks={}, worker_chunks={}, writer_chunks={}, output_bytes={}, reader_total={}, reader_scan={}, reader_send_wait={}, worker_recv_wait_sum={}, worker_compute_sum={}, worker_send_wait_sum={}, writer_recv_wait={}, writer_write={}",
            profile.query_chunks.load(Ordering::Relaxed),
            profile.worker_chunks.load(Ordering::Relaxed),
            profile.writer_chunks.load(Ordering::Relaxed),
            profile.output_bytes.load(Ordering::Relaxed),
            format_duration(reader_total),
            format_duration(reader_scan),
            format_duration(reader_send_wait),
            format_duration(profile_duration(&profile.worker_recv_wait_ns)),
            format_duration(profile_duration(&profile.worker_compute_ns)),
            format_duration(profile_duration(&profile.worker_send_wait_ns)),
            format_duration(profile_duration(&profile.writer_recv_wait_ns)),
            format_duration(profile_duration(&profile.writer_write_ns)),
        );
    }
    Ok(())
}

struct SyngPackMapChunk {
    counts: FxHashMap<u32, u64>,
    queries: usize,
    records: usize,
    anchors: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct SyngPackMapStats {
    queries: usize,
    records: usize,
    anchors: usize,
}

fn build_syng_map_pack_chunk(
    syng_matcher: &mut impg::syng::SyngMatcherWorker<'_>,
    chunk: &SyngGafQueryChunk,
    min_anchors: usize,
) -> SyngPackMapChunk {
    let mut counts = FxHashMap::default();
    let mut records = 0usize;
    let mut anchors = 0usize;
    let mut syncmers = Vec::new();
    let mut node_ids = Vec::new();

    for record in &chunk.records {
        let query_seq = &chunk.seqs[record.seq_start..record.seq_end];
        syng_matcher.matched_syncmers_in_sequence_into(query_seq, &mut syncmers);

        node_ids.clear();
        node_ids.extend(syncmers.iter().map(|syncmer| syncmer.node_id));
        node_ids.sort_unstable();
        node_ids.dedup();
        if node_ids.len() < min_anchors {
            continue;
        }

        for &node_id in &node_ids {
            *counts.entry(node_id).or_insert(0) += 1;
        }
        anchors += syncmers.len();
        records += 1;
    }

    SyngPackMapChunk {
        counts,
        queries: chunk.len(),
        records,
        anchors,
    }
}

fn merge_syng_pack_counts(dst: &mut FxHashMap<u32, u64>, src: FxHashMap<u32, u64>) {
    for (node_id, count) in src {
        *dst.entry(node_id).or_insert(0) += count;
    }
}

fn write_syng_map_pack<W: Write>(out: &mut W, counts: FxHashMap<u32, u64>) -> io::Result<usize> {
    impg::pack::write_tsv(out, counts)
}

fn write_syng_map_pack_binary<W: Write>(
    out: &mut W,
    counts: FxHashMap<u32, u64>,
    stats: SyngPackMapStats,
    universe_nodes: usize,
    compression_level: i32,
    block_size: usize,
) -> io::Result<usize> {
    impg::pack::write_binary(
        out,
        &counts,
        impg::pack::WriteStats {
            retained_records: stats.records as u64,
            syncmer_anchors: stats.anchors as u64,
        },
        universe_nodes,
        compression_level,
        block_size,
    )
}

fn collect_syng_map_pack_counts_sequential(
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
) -> io::Result<(FxHashMap<u32, u64>, SyngPackMapStats)> {
    let mut worker = syng_matcher
        .worker()
        .map_err(|e| io::Error::new(e.kind(), format!("failed to create syng pack worker: {e}")))?;
    let mut counts = FxHashMap::default();
    let mut stats = SyngPackMapStats::default();

    stream_query_chunks_with(query_path, |_, chunk| {
        let packed = build_syng_map_pack_chunk(&mut worker, &chunk, min_anchors);
        stats.queries += packed.queries;
        stats.records += packed.records;
        stats.anchors += packed.anchors;
        merge_syng_pack_counts(&mut counts, packed.counts);
        Ok(())
    })?;

    Ok((counts, stats))
}

fn collect_syng_map_pack_counts(
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
) -> io::Result<(FxHashMap<u32, u64>, SyngPackMapStats)> {
    let threads = rayon::current_num_threads();

    if threads <= 1 {
        return collect_syng_map_pack_counts_sequential(syng_matcher, query_path, min_anchors);
    }

    let queue_capacity = threads.saturating_mul(4).max(1);
    let (query_tx, query_rx) = channel::bounded::<(usize, SyngGafQueryChunk)>(queue_capacity);
    let (result_tx, result_rx) = channel::bounded::<SyngPackMapChunk>(queue_capacity);

    std::thread::scope(|scope| {
        let collector = scope.spawn(
            move || -> io::Result<(FxHashMap<u32, u64>, SyngPackMapStats)> {
                let mut counts = FxHashMap::default();
                let mut stats = SyngPackMapStats::default();
                while let Ok(chunk) = result_rx.recv() {
                    stats.queries += chunk.queries;
                    stats.records += chunk.records;
                    stats.anchors += chunk.anchors;
                    merge_syng_pack_counts(&mut counts, chunk.counts);
                }
                Ok((counts, stats))
            },
        );

        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let query_rx = query_rx.clone();
            let result_tx = result_tx.clone();
            workers.push(scope.spawn(move || -> io::Result<()> {
                let mut worker = syng_matcher.worker().map_err(|e| {
                    io::Error::new(e.kind(), format!("failed to create syng pack worker: {e}"))
                })?;
                while let Ok((_, chunk)) = query_rx.recv() {
                    let packed = build_syng_map_pack_chunk(&mut worker, &chunk, min_anchors);
                    result_tx.send(packed).map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::BrokenPipe,
                            "failed to send pack chunk to collector",
                        )
                    })?;
                }
                Ok(())
            }));
        }
        drop(query_rx);
        drop(result_tx);

        let reader_result = stream_query_chunks_with(query_path, |idx, chunk| {
            query_tx.send((idx, chunk)).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::BrokenPipe,
                    "failed to send query chunk to pack workers",
                )
            })
        });
        drop(query_tx);

        let mut worker_errors = Vec::new();
        for worker in workers {
            match worker.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) => worker_errors.push(e.to_string()),
                Err(_) => worker_errors.push("pack worker thread panicked".to_string()),
            }
        }

        let collector_result = collector
            .join()
            .map_err(|_| io::Error::other("pack collector thread panicked"))?;
        reader_result?;
        if !worker_errors.is_empty() {
            return Err(io::Error::other(worker_errors.join("; ")));
        }
        collector_result
    })
}

fn emit_syng_map_pack<W: Write + Send>(
    out: &mut W,
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
) -> io::Result<()> {
    let start = Instant::now();
    let threads = rayon::current_num_threads();
    let (counts, stats) = collect_syng_map_pack_counts(syng_matcher, query_path, min_anchors)?;
    let nodes = write_syng_map_pack(out, counts)?;
    info!(
        "Mapped {} query sequences to pack coverage over {} nodes ({} retained reads, {} syncmer anchors) in {:.3}s using {} threads",
        stats.queries,
        nodes,
        stats.records,
        stats.anchors,
        start.elapsed().as_secs_f64(),
        threads
    );
    Ok(())
}

fn emit_syng_map_pack_binary<W: Write + Send>(
    out: &mut W,
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
    compression_level: i32,
    block_size: usize,
) -> io::Result<()> {
    let start = Instant::now();
    let threads = rayon::current_num_threads();
    let universe_nodes = syng_matcher.num_syncmer_nodes();
    let (counts, stats) = collect_syng_map_pack_counts(syng_matcher, query_path, min_anchors)?;
    let nodes = write_syng_map_pack_binary(
        out,
        counts,
        stats,
        universe_nodes,
        compression_level,
        block_size,
    )?;
    info!(
        "Mapped {} query sequences to binary pack coverage over {} nodes in {}-node universe ({} retained reads, {} syncmer anchors) in {:.3}s using {} threads; zstd level {}, block_size {}",
        stats.queries,
        nodes,
        universe_nodes,
        stats.records,
        stats.anchors,
        start.elapsed().as_secs_f64(),
        threads,
        compression_level,
        block_size
    );
    Ok(())
}

fn emit_syng_map_projection(
    output_dir: &str,
    syng_prefix: &str,
    syng_matcher: &impg::syng::SyngMatcher,
    query_path: &str,
    min_anchors: usize,
    compression_level: i32,
    block_size: usize,
) -> io::Result<()> {
    let root = PathBuf::from(output_dir);
    std::fs::create_dir_all(&root)?;
    let pack_name = "sample.pack";
    let gaf_name = "reads.gaf.zst";
    let pack_path = root.join(pack_name);
    let gaf_path = root.join(gaf_name);

    info!(
        "Writing sample projection to {} (pack + GAF walks)",
        root.display()
    );
    {
        let mut pack_out =
            create_plain_map_output_writer(pack_path.to_str().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "projection pack path is not UTF-8",
                )
            })?)?;
        emit_syng_map_pack_binary(
            &mut pack_out,
            syng_matcher,
            query_path,
            min_anchors,
            compression_level,
            block_size,
        )?;
        pack_out.flush()?;
    }
    {
        let mut gaf_out = create_map_output_writer(gaf_path.to_str().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "projection GAF path is not UTF-8",
            )
        })?)?;
        emit_syng_map_gaf(&mut gaf_out, syng_matcher, query_path, min_anchors)?;
        gaf_out.flush()?;
    }
    impg::projection::write_manifest(&root, syng_prefix, pack_name, Some(gaf_name))?;
    Ok(())
}

const READ_SYNCMER_INDEX_VERSION: u32 = 1;

#[derive(Debug, Default, Clone, Copy)]
struct ReadSyncmerIndexStats {
    reads: u64,
    retained_reads: u64,
    matched_syncmers: u64,
    postings: u64,
    chunks: u64,
    nodes: u64,
    post_bytes: u64,
    samples: u64,
    sample_bytes: u64,
}

impl ReadSyncmerIndexStats {
    fn add(&mut self, other: Self) {
        self.reads += other.reads;
        self.retained_reads += other.retained_reads;
        self.matched_syncmers += other.matched_syncmers;
        self.postings += other.postings;
        self.chunks += other.chunks;
        self.nodes += other.nodes;
        self.post_bytes += other.post_bytes;
        self.samples += other.samples;
        self.sample_bytes += other.sample_bytes;
    }
}

struct ReadSyncmerPairChunk {
    pairs: Vec<u64>,
    stats: ReadSyncmerIndexStats,
}

fn read_syncmer_index_base(prefix: &str) -> &str {
    prefix.strip_suffix(".r2s").unwrap_or(prefix)
}

fn read_syncmer_index_path(prefix: &str, extension: &str) -> String {
    format!("{}.r2s.{}", read_syncmer_index_base(prefix), extension)
}

fn pack_read_syncmer_pair(node_id: u32, read_ordinal: u64) -> io::Result<u64> {
    if read_ordinal > u64::from(u32::MAX) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "read-index currently supports at most 2^32 reads",
        ));
    }
    Ok((u64::from(node_id) << 32) | read_ordinal)
}

fn packed_read_syncmer_node(pair: u64) -> u32 {
    (pair >> 32) as u32
}

fn packed_read_syncmer_read(pair: u64) -> u64 {
    pair & u64::from(u32::MAX)
}

fn write_varint<W: Write>(out: &mut W, mut value: u64) -> io::Result<u64> {
    let mut written = 0u64;
    loop {
        let mut byte = (value & 0x7f) as u8;
        value >>= 7;
        if value != 0 {
            byte |= 0x80;
        }
        out.write_all(&[byte])?;
        written += 1;
        if value == 0 {
            return Ok(written);
        }
    }
}

fn write_node_sample_entry<W: Write>(
    out: &mut W,
    first_node_id: u32,
    previous_node_id: u32,
    offset: u64,
) -> io::Result<()> {
    out.write_all(&first_node_id.to_le_bytes())?;
    out.write_all(&previous_node_id.to_le_bytes())?;
    out.write_all(&offset.to_le_bytes())?;
    Ok(())
}

fn build_read_syncmer_pair_chunk(
    syng_matcher: &mut impg::syng::SyngMatcherWorker<'_>,
    base_read_ordinal: u64,
    chunk: &SyngGafQueryChunk,
    min_syncmers: usize,
) -> io::Result<ReadSyncmerPairChunk> {
    let mut stats = ReadSyncmerIndexStats {
        reads: chunk.len() as u64,
        chunks: 1,
        ..ReadSyncmerIndexStats::default()
    };
    let mut pairs = Vec::with_capacity(chunk.len().saturating_mul(4));
    let mut syncmers = Vec::new();
    let mut node_ids = Vec::new();

    for (read_offset, record) in chunk.records.iter().enumerate() {
        let query_seq = &chunk.seqs[record.seq_start..record.seq_end];
        syng_matcher.matched_syncmers_in_sequence_into(query_seq, &mut syncmers);
        stats.matched_syncmers += syncmers.len() as u64;

        node_ids.clear();
        node_ids.extend(syncmers.iter().map(|syncmer| syncmer.node_id));
        node_ids.sort_unstable();
        node_ids.dedup();
        if node_ids.len() < min_syncmers {
            continue;
        }

        let read_ordinal = base_read_ordinal + read_offset as u64;
        for &node_id in &node_ids {
            pairs.push(pack_read_syncmer_pair(node_id, read_ordinal)?);
        }
        stats.retained_reads += 1;
        stats.postings += node_ids.len() as u64;
    }

    Ok(ReadSyncmerPairChunk { pairs, stats })
}

fn stream_read_syncmer_index_query_paths(
    paths: &[String],
    tx: &channel::Sender<(u64, SyngGafQueryChunk)>,
) -> io::Result<u64> {
    let mut next_read_ordinal = 0u64;
    for path in paths {
        let file_start = Instant::now();
        let start_read_ordinal = next_read_ordinal;
        info!("Streaming read-index query file: {}", path);
        stream_query_chunks_with(path, |_, chunk| {
            let base_read_ordinal = next_read_ordinal;
            next_read_ordinal = next_read_ordinal
                .checked_add(chunk.len() as u64)
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "read count overflow")
                })?;
            tx.send((base_read_ordinal, chunk)).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::BrokenPipe,
                    "failed to send query chunk to read-index workers",
                )
            })
        })?;
        info!(
            "Streamed {} reads from {} in {:.3}s",
            next_read_ordinal - start_read_ordinal,
            path,
            file_start.elapsed().as_secs_f64()
        );
    }
    Ok(next_read_ordinal)
}

fn write_read_syncmer_index_files(
    output_prefix: &str,
    syng_prefix: &str,
    query_paths: &[String],
    params: impg::syng::SyncmerParams,
    min_syncmers: usize,
    node_sample_rate: u32,
    pairs: &[u64],
    mut stats: ReadSyncmerIndexStats,
    build_seconds: f64,
) -> io::Result<ReadSyncmerIndexStats> {
    let sample_path = read_syncmer_index_path(output_prefix, "sample");
    let post_path = read_syncmer_index_path(output_prefix, "post");
    let meta_path = read_syncmer_index_path(output_prefix, "meta");

    let write_start = Instant::now();
    let mut sample_out = BufWriter::new(File::create(&sample_path)?);
    let mut post_out = BufWriter::new(File::create(&post_path)?);
    let mut post_offset = 0u64;
    let mut i = 0usize;
    let mut previous_node_id = 0u32;

    while i < pairs.len() {
        let node_id = packed_read_syncmer_node(pairs[i]);
        if stats.nodes % u64::from(node_sample_rate) == 0 {
            write_node_sample_entry(&mut sample_out, node_id, previous_node_id, post_offset)?;
            stats.samples += 1;
        }

        let node_delta = node_id
            .checked_sub(previous_node_id)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "node ids are not sorted"))?;
        let group_start = i;
        while i < pairs.len() && packed_read_syncmer_node(pairs[i]) == node_id {
            i += 1;
        }
        let count = (i - group_start) as u64;
        post_offset += write_varint(&mut post_out, u64::from(node_delta))?;
        post_offset += write_varint(&mut post_out, count)?;

        let mut prev_read = 0u64;
        let mut first_read = true;
        for &pair in &pairs[group_start..i] {
            let read_ordinal = packed_read_syncmer_read(pair);
            let delta = if first_read {
                read_ordinal
            } else {
                read_ordinal.checked_sub(prev_read).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "read ordinals are not sorted")
                })?
            };
            post_offset += write_varint(&mut post_out, delta)?;
            prev_read = read_ordinal;
            first_read = false;
        }
        stats.nodes += 1;
        previous_node_id = node_id;
    }

    sample_out.flush()?;
    post_out.flush()?;
    stats.post_bytes = post_offset;
    stats.sample_bytes = stats.samples * 16;

    let meta = serde_json::json!({
        "format": "impg-r2s",
        "version": READ_SYNCMER_INDEX_VERSION,
        "description": "sampled node-major read-to-syncmer postings; read ordinals follow query file order",
        "syng_prefix": syng_prefix,
        "query_files": query_paths,
        "syncmer": {
            "smer_length": params.k,
            "syncmer_length": params.k + params.w,
            "seed": params.seed,
        },
        "min_distinct_syncmers_per_read": min_syncmers,
        "node_sample_rate": node_sample_rate,
        "read_ordinal_bits": 32,
        "reads": stats.reads,
        "retained_reads": stats.retained_reads,
        "matched_syncmers": stats.matched_syncmers,
        "postings": stats.postings,
        "nodes": stats.nodes,
        "samples": stats.samples,
        "post_bytes": stats.post_bytes,
        "sample_bytes": stats.sample_bytes,
        "build_seconds": build_seconds,
        "write_seconds": write_start.elapsed().as_secs_f64(),
        "files": {
            "sample": sample_path,
            "post": post_path,
        }
    });
    let mut meta_out = BufWriter::new(File::create(&meta_path)?);
    serde_json::to_writer_pretty(&mut meta_out, &meta).map_err(io::Error::other)?;
    meta_out.write_all(b"\n")?;
    meta_out.flush()?;

    Ok(stats)
}

fn build_read_syncmer_index(
    syng_prefix: &str,
    syng_matcher: &impg::syng::SyngMatcher,
    query_paths: &[String],
    output_prefix: &str,
    min_syncmers: usize,
    node_sample_rate: u32,
) -> io::Result<ReadSyncmerIndexStats> {
    if min_syncmers == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--min-syncmers must be greater than 0",
        ));
    }
    if node_sample_rate == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--node-sample-rate must be greater than 0",
        ));
    }

    let start = Instant::now();
    let threads = rayon::current_num_threads();
    let queue_capacity = threads.saturating_mul(4).max(1);
    let (query_tx, query_rx) = channel::bounded::<(u64, SyngGafQueryChunk)>(queue_capacity);
    let (pair_tx, pair_rx) = channel::bounded::<ReadSyncmerPairChunk>(queue_capacity);

    let (mut pairs, mut stats) = std::thread::scope(|scope| {
        let collector = scope.spawn(move || -> io::Result<(Vec<u64>, ReadSyncmerIndexStats)> {
            let mut pairs = Vec::new();
            let mut stats = ReadSyncmerIndexStats::default();
            let mut next_log_reads = 10_000_000u64;
            while let Ok(chunk) = pair_rx.recv() {
                stats.add(chunk.stats);
                pairs.extend(chunk.pairs);
                if stats.reads >= next_log_reads {
                    info!(
                        "Read-index matched {} reads, retained {}, postings {}",
                        stats.reads, stats.retained_reads, stats.postings
                    );
                    while next_log_reads <= stats.reads {
                        next_log_reads += 10_000_000;
                    }
                }
            }
            Ok((pairs, stats))
        });

        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let query_rx = query_rx.clone();
            let pair_tx = pair_tx.clone();
            workers.push(scope.spawn(move || -> io::Result<()> {
                let mut worker = syng_matcher.worker().map_err(|e| {
                    io::Error::new(
                        e.kind(),
                        format!("failed to create read-index syng worker: {e}"),
                    )
                })?;
                while let Ok((base_read_ordinal, chunk)) = query_rx.recv() {
                    let pair_chunk = build_read_syncmer_pair_chunk(
                        &mut worker,
                        base_read_ordinal,
                        &chunk,
                        min_syncmers,
                    )?;
                    pair_tx.send(pair_chunk).map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::BrokenPipe,
                            "failed to send read-index pair chunk to collector",
                        )
                    })?;
                }
                Ok(())
            }));
        }
        drop(query_rx);
        drop(pair_tx);

        let reader_result = stream_read_syncmer_index_query_paths(query_paths, &query_tx);
        drop(query_tx);

        let mut worker_errors = Vec::new();
        for worker in workers {
            match worker.join() {
                Ok(Ok(())) => {}
                Ok(Err(e)) => worker_errors.push(e.to_string()),
                Err(_) => worker_errors.push("read-index worker thread panicked".to_string()),
            }
        }

        let collector_result = collector
            .join()
            .map_err(|_| io::Error::other("read-index collector thread panicked"))?;
        reader_result?;
        if !worker_errors.is_empty() {
            return Err(io::Error::other(worker_errors.join("; ")));
        }
        collector_result
    })?;

    info!(
        "Sorting {} read-index postings across {} retained reads",
        pairs.len(),
        stats.retained_reads
    );
    let sort_start = Instant::now();
    pairs.par_sort_unstable();
    pairs.dedup();
    stats.postings = pairs.len() as u64;
    info!(
        "Sorted and deduplicated read-index postings in {:.3}s",
        sort_start.elapsed().as_secs_f64()
    );

    let build_seconds = start.elapsed().as_secs_f64();
    let stats = write_read_syncmer_index_files(
        output_prefix,
        syng_prefix,
        query_paths,
        syng_matcher.params,
        min_syncmers,
        node_sample_rate,
        &pairs,
        stats,
        build_seconds,
    )?;
    info!(
        "Built read-index for {} reads: retained {}, nodes {}, samples {}, postings {}, post_bytes {}, sample_bytes {} in {:.3}s",
        stats.reads,
        stats.retained_reads,
        stats.nodes,
        stats.samples,
        stats.postings,
        stats.post_bytes,
        stats.sample_bytes,
        start.elapsed().as_secs_f64()
    );
    Ok(stats)
}

#[cfg(unix)]
fn silence_stdout_for_process() -> io::Result<RawFd> {
    io::stdout().flush()?;
    unsafe {
        libc::fflush(std::ptr::null_mut());
    }
    let saved_stdout = unsafe { libc::dup(libc::STDOUT_FILENO) };
    if saved_stdout < 0 {
        return Err(io::Error::last_os_error());
    }
    let devnull = std::fs::OpenOptions::new().write(true).open("/dev/null")?;
    if unsafe { libc::dup2(devnull.as_raw_fd(), libc::STDOUT_FILENO) } < 0 {
        let e = io::Error::last_os_error();
        unsafe {
            libc::close(saved_stdout);
        }
        return Err(e);
    }
    Ok(saved_stdout)
}

#[cfg(unix)]
fn write_all_to_fd(fd: RawFd, mut buf: &[u8]) -> io::Result<()> {
    while !buf.is_empty() {
        let written = unsafe { libc::write(fd, buf.as_ptr() as *const libc::c_void, buf.len()) };
        if written < 0 {
            let e = io::Error::last_os_error();
            if e.kind() == io::ErrorKind::Interrupted {
                continue;
            }
            return Err(e);
        }
        if written == 0 {
            return Err(io::Error::new(
                io::ErrorKind::WriteZero,
                "failed to write mapper output to stdout",
            ));
        }
        buf = &buf[written as usize..];
    }
    Ok(())
}

#[cfg(not(unix))]
fn silence_stdout_for_process() -> io::Result<()> {
    Ok(())
}

/// Resolve the `--temp-dir` value to an absolute path.
///
/// - `None` → current working directory (absolute).
/// - `Some("ramdisk")` → `/dev/shm` if available, else cwd.
/// - `Some(path)` → `path` (created if it doesn't exist), canonicalized to absolute.
///
/// The returned path is guaranteed to exist and to be absolute, so downstream
/// code can treat it as a stable, process-wide temp root.
fn resolve_temp_dir(temp_dir: Option<String>) -> io::Result<String> {
    let raw = match temp_dir.as_deref() {
        Some("ramdisk") => {
            let dev_shm = std::path::Path::new("/dev/shm");
            if dev_shm.is_dir() {
                "/dev/shm".to_string()
            } else {
                log::warn!(
                    "--temp-dir ramdisk requested but /dev/shm is not available, using current directory"
                );
                std::env::current_dir()?.to_string_lossy().into_owned()
            }
        }
        Some(other) => other.to_string(),
        // As the --temp-dir help says: $TMPDIR, then the current directory
        None => match std::env::var("TMPDIR") {
            Ok(dir) if !dir.is_empty() => dir,
            _ => std::env::current_dir()?.to_string_lossy().into_owned(),
        },
    };

    // Ensure the directory exists before canonicalizing.
    let p = std::path::Path::new(&raw);
    if !p.exists() {
        std::fs::create_dir_all(p).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("failed to create --temp-dir '{}': {}", raw, e),
            )
        })?;
    } else if !p.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--temp-dir '{}' exists but is not a directory", raw),
        ));
    }

    let abs = std::fs::canonicalize(p).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("failed to canonicalize --temp-dir '{}': {}", raw, e),
        )
    })?;
    Ok(abs.to_string_lossy().into_owned())
}

/// Install `temp_dir` as the process-wide temp root for every tool that
/// reads `TMPDIR` (FastGA/GIXmake via fastga-rs, wfmash, gfaffix, Rust's
/// `tempfile` crate) **and** for seqwish's internal tempfile state.
fn setup_temp_dir(temp_dir: &str) -> io::Result<()> {
    // Sanity check
    let p = std::path::Path::new(temp_dir);
    if !p.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "setup_temp_dir: '{}' does not exist or is not a directory",
                temp_dir
            ),
        ));
    }

    // 1. Environment: picked up by Rust's tempfile crate, FastGA-rs
    //    (which calls tempfile::Builder::new().tempdir() when no explicit
    //    temp_dir is passed), wfmash, and anything else that honors TMPDIR.
    std::env::set_var("TMPDIR", temp_dir);

    // 2. Seqwish has its own process-wide tempfile directory that must be
    //    configured separately — setting TMPDIR alone is not sufficient.
    seqwish::tempfile::set_dir(temp_dir);

    log::info!("[temp] Using temp directory: {}", temp_dir);
    Ok(())
}

use impg::commands::align::AlnOpts;
use impg::commands::syng2gfa::{SyngGfaFrequencyMask, SyngGfaMode};
use impg::graph_pipeline::{GraphPipelineSpec, GraphPipelineStage};
use impg::{EngineOpts, GfaEngine};
use sweepga::knn_graph::SparsificationStrategy;

/// Index mode.
#[derive(Clone, Debug, Default, clap::ValueEnum)]
enum IndexMode {
    /// Auto-select based on file count
    #[default]
    Auto,
    /// Single combined index
    Single,
    /// One index per alignment file
    PerFile,
}

/// Basic common options shared between all commands
#[derive(Parser, Debug)]
#[command(next_help_heading = "General options")]
struct CommonOpts {
    /// Number of threads for parallel processing.
    #[clap(short = 't', long, value_parser, default_value_t = NonZeroUsize::new(4).unwrap())]
    threads: NonZeroUsize,

    /// Verbosity level (0 = error, 1 = info, 2 = debug)
    #[clap(short, long, default_value = "1")]
    verbose: u8,

    /// Sort graphs with path SGD in fixed-order batches, so the GFA is
    /// identical across runs and thread counts
    #[clap(long, action)]
    deterministic: bool,
}

/// Seqwish graph induction options shared by the `graph`, `query`, and `partition` commands.
#[derive(Parser, Debug, Clone)]
#[command(next_help_heading = "Graph induction (seqwish)")]
struct SeqwishOpts {
    /// Maximum repeat count for transitive closure (0 = no limit)
    #[clap(long, value_parser, default_value_t = 0)]
    repeat_max: u64,

    /// Minimum distance between repeats
    #[clap(long, value_parser, default_value_t = 0)]
    min_repeat_dist: u64,

    /// Minimum match length filter for alignments
    #[clap(long, value_parser, default_value_t = 23)]
    min_match_len: u64,

    /// Sparse factor for input matches (0.0 = keep all)
    #[clap(long, value_parser, default_value_t = 0.0)]
    sparse_factor: f32,

    /// Batch size for transitive closure computation
    #[clap(long, value_parser, default_value_t = 10_000_000)]
    transclose_batch: u64,

    /// Use disk-backed interval trees (slower but lower memory)
    #[clap(long, action)]
    disk_backed: bool,
}

/// Smoothxg-style graph smoothing options shared by the `graph`, `query`, and `partition` commands.
#[derive(Parser, Debug, Clone)]
#[command(next_help_heading = "Graph smoothing (pggb engine)")]
struct SmoothOpts {
    /// Comma-separated target POA block lengths in bp, one per smoothing pass
    /// (default: "700,1100" matching pggb's `-G 700,1100`)
    #[clap(long, value_parser, default_value = "700,1100")]
    target_poa_length: String,

    /// Maximum node length before chopping (default: 100)
    #[clap(long, value_parser, default_value_t = 100)]
    max_node_length: usize,

    /// Fraction of avg block length to use as POA padding (default: 0.001)
    #[clap(long, value_parser, default_value_t = 0.001)]
    poa_padding_fraction: f64,
}

impl SmoothOpts {
    /// Parse `--target-poa-length` into a `Vec<usize>`.
    fn parse_target_poa_lengths(&self) -> io::Result<Vec<usize>> {
        self.target_poa_length
            .split(',')
            .map(|s| {
                s.trim().parse::<usize>().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "--target-poa-length: '{}' is not a valid positive integer",
                            s.trim()
                        ),
                    )
                })
            })
            .collect()
    }
}

/// Engine + graph-building options shared by query, partition, similarity, and graph.
#[derive(Parser, Debug)]
struct EngineCliOpts {
    /// GFA engine: 'pggb' (default), 'seqwish', 'poa', 'syng', or 'syng-local'.
    /// Append ':WINDOW' to pggb/seqwish/poa for partitioned mode, e.g. 'pggb:10000'.
    /// Syng modes are 'syng'/'syng:blunt' (default blunt output), 'syng:raw',
    /// or 'syng-local'; comma parameters assert global syng params for 'syng'
    /// and select rebuild params for 'syng-local', e.g. 'syng-local,k=127,s=16'.
    #[arg(help_heading = "Output options")]
    #[clap(
        long = "gfa-engine",
        default_value = "pggb",
        value_name = "ENGINE[:MODE|WINDOW][,key=value...]"
    )]
    engine_raw: String,

    /// POA alignment scores as match,mismatch,gap_open1,gap_extend1,gap_open2,gap_extend2
    /// [default: 2,4,6,2,24,1; a :crush stage keeps its own 1,4,6,2,26,1 unless this is set]
    #[arg(help_heading = "Alignment options")]
    #[clap(long, value_parser)]
    poa_scoring: Option<String>,

    #[clap(flatten)]
    aln: AlnOpts,

    #[clap(flatten)]
    seqwish: SeqwishOpts,

    #[clap(flatten)]
    smooth: SmoothOpts,

    /// Save intermediate debug files (PAFs, FASTAs, sub-GFAs, chunk info) to this directory.
    #[clap(long, value_parser)]
    debug_dir: Option<String>,
}

/// Optional 1D graph rendering for query GFA/VCF outputs.
#[derive(Parser, Debug, Clone)]
#[command(next_help_heading = "Graph rendering")]
struct GraphRenderOpts {
    /// Render the final query graph with gfalook. Defaults to PNG beside the
    /// graph output when -O is set; use --render-graph-output to override.
    #[clap(long, action)]
    render_graph: bool,

    /// Output image file or, for BED graph output, output directory. Extension
    /// selects png/svg; extensionless paths use --render-graph-format.
    #[clap(long, value_parser)]
    render_graph_output: Option<String>,

    /// Default render image format when the render path has no .png/.svg extension.
    #[clap(long, value_parser = parse_graph_render_format, default_value = "png")]
    render_graph_format: String,

    /// Render width in pixels.
    #[clap(long, value_parser, default_value_t = 3200)]
    render_graph_width: u32,

    /// Render height in pixels.
    #[clap(long, value_parser, default_value_t = 1800)]
    render_graph_height: u32,

    /// Pixel height for each path row.
    #[clap(long, value_parser, default_value_t = 3)]
    render_graph_path_height: u32,

    /// Pass -m to gfalook, coloring the 1D graph by mean path depth.
    #[clap(long, alias = "render-graph-depth", action)]
    render_graph_mean_depth: bool,
}

impl GraphRenderOpts {
    fn requested(&self) -> bool {
        self.render_graph || self.render_graph_output.is_some()
    }
}

/// Optional graph characterization report for query GFA/VCF outputs.
#[derive(Parser, Debug, Clone)]
#[command(next_help_heading = "Graph characterization")]
struct GraphReportCliOpts {
    /// Write an LLM-readable graph characterization report beside each graph output.
    #[clap(long, action)]
    describe_graph: bool,

    /// Output report file or, for BED graph output, output directory. Extension
    /// selects md/json/tsv; extensionless paths use --graph-report-format.
    #[clap(long, value_parser)]
    graph_report_output: Option<String>,

    /// Report format for --describe-graph.
    #[clap(long, value_parser = parse_graph_report_format, default_value = "markdown")]
    graph_report_format: String,

    /// Number of long links, path jumps, depth runs, and POVU sites to list.
    #[clap(long, value_parser, default_value_t = 10)]
    graph_report_top: usize,

    /// Include POVU flubble/site decomposition in the graph report.
    #[clap(long, action)]
    graph_report_povu: bool,

    /// Reference path/name hint for the POVU decomposition. May be repeated.
    #[clap(
        long = "graph-report-reference-name",
        alias = "graph-report-ref",
        value_parser
    )]
    graph_report_reference_names: Vec<String>,
}

impl GraphReportCliOpts {
    fn requested(&self) -> bool {
        self.describe_graph || self.graph_report_output.is_some()
    }

    fn options(
        &self,
        fallback_reference_names: &[String],
    ) -> impg::graph_report::GraphReportOptions {
        let mut options = impg::graph_report::GraphReportOptions::default();
        options.top_n = self.graph_report_top.max(1);
        options.include_povu = self.graph_report_povu;
        options.povu_reference_names = if self.graph_report_reference_names.is_empty() {
            fallback_reference_names.to_vec()
        } else {
            self.graph_report_reference_names.clone()
        };
        options
    }
}

fn parse_graph_render_format(value: &str) -> Result<String, String> {
    let value = value.trim().to_ascii_lowercase();
    match value.as_str() {
        "png" | "svg" => Ok(value),
        _ => Err(format!(
            "invalid graph render format '{value}' (expected png or svg)"
        )),
    }
}

fn parse_graph_report_format(value: &str) -> Result<String, String> {
    let value = value.trim().to_ascii_lowercase();
    match value.as_str() {
        "markdown" | "md" => Ok("markdown".to_string()),
        "json" | "tsv" => Ok(value),
        _ => Err(format!(
            "invalid graph report format '{value}' (expected markdown, json, or tsv)"
        )),
    }
}

fn parse_flubble_path_embedding_mode(
    value: &str,
) -> Result<impg::graph_report::FlubblePathEmbeddingMode, String> {
    let value = value.trim().to_ascii_lowercase();
    match value.as_str() {
        "dominant" | "dom" => Ok(impg::graph_report::FlubblePathEmbeddingMode::Dominant),
        "per-path" | "perpath" | "path" | "paths" | "all-paths" | "all" => {
            Ok(impg::graph_report::FlubblePathEmbeddingMode::PerPath)
        }
        _ => Err(format!(
            "invalid flubble path mode '{value}' (expected dominant or per-path)"
        )),
    }
}

#[derive(Debug, Clone)]
struct ParsedGfaEngine {
    engine: GfaEngine,
    partition_size: Option<usize>,
    syng_gfa_mode: Option<SyngGfaMode>,
    syng_params: Option<impg::syng::SyncmerParams>,
    syng_gfa_frequency_mask: SyngGfaFrequencyMask,
    terminal_n_clip: Option<impg::graph::TerminalNRunClip>,
    crush_config: Option<impg::resolution::ResolutionConfig>,
    smooth_after_crush: Option<impg::SmoothPipelineConfig>,
    graph_sort_pipeline: Option<String>,
}

fn set_syng_gfa_mode(
    raw: &str,
    current: &mut Option<SyngGfaMode>,
    next: SyngGfaMode,
) -> io::Result<()> {
    if let Some(existing) = *current {
        if existing != next {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Invalid --gfa-engine '{}': conflicting syng modes '{}' and '{}'",
                    raw,
                    existing.label(),
                    next.label()
                ),
            ));
        }
    }
    *current = Some(next);
    Ok(())
}

fn parse_u32_engine_param(raw: &str, key: &str, value: &str) -> io::Result<u32> {
    value.parse::<u32>().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': {}='{}' is not a u32",
                raw, key, value
            ),
        )
    })
}

fn parse_usize_size_engine_param(raw: &str, key: &str, value: &str) -> io::Result<usize> {
    let parsed = parse_size(value).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': {}='{}': {}", raw, key, value, e),
        )
    })?;
    usize::try_from(parsed).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': {}='{}' is too large",
                raw, key, value
            ),
        )
    })
}

fn parse_replacement_min_match_len_policy(
    value: &str,
) -> Result<impg::resolution::ReplacementMinMatchLenPolicy, String> {
    let trimmed = value.trim();
    if trimmed.eq_ignore_ascii_case("adaptive") {
        return Ok(impg::resolution::ReplacementMinMatchLenPolicy::Adaptive);
    }
    if matches!(
        trimmed.to_ascii_lowercase().as_str(),
        "off" | "none" | "disabled" | "disable"
    ) {
        return Ok(impg::resolution::ReplacementMinMatchLenPolicy::Fixed(1));
    }
    parse_usize_size(trimmed)
        .map(|value| impg::resolution::ReplacementMinMatchLenPolicy::Fixed(value as u64))
}

fn parse_replacement_min_match_len_policy_engine_param(
    raw: &str,
    key: &str,
    value: &str,
) -> io::Result<impg::resolution::ReplacementMinMatchLenPolicy> {
    parse_replacement_min_match_len_policy(value).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': {}='{}': {}", raw, key, value, e),
        )
    })
}

fn parse_round_count_engine_param(raw: &str, key: &str, value: &str) -> io::Result<usize> {
    parse_round_count(value).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': {}='{}': {}", raw, key, value, e),
        )
    })
}

fn parse_bool_engine_param(raw: &str, key: &str, value: &str) -> io::Result<bool> {
    match value.trim().to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "on" => Ok(true),
        "0" | "false" | "no" | "off" => Ok(false),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': {}='{}' is not a boolean",
                raw, key, value
            ),
        )),
    }
}

fn normalize_filter_limit(part: &str) -> Option<&str> {
    match part.trim().to_ascii_lowercase().as_str() {
        "1" | "one" => Some("1"),
        "many" | "n" | "inf" | "infinite" | "all" => Some("many"),
        value if value.parse::<usize>().ok().is_some_and(|n| n > 0) => Some(part.trim()),
        _ => None,
    }
}

fn normalize_filter_mode_value(value: &str) -> Option<String> {
    let normalized = value.trim().replace("-to-", ":");
    let delimiter = if normalized.contains(':') { ':' } else { '-' };
    let mut parts = normalized.split(delimiter);
    let query = normalize_filter_limit(parts.next()?)?;
    let target = normalize_filter_limit(parts.next()?)?;
    if parts.next().is_some() {
        return None;
    }
    Some(format!("{query}:{target}"))
}

fn parse_filter_mode_engine_param(raw: &str, key: &str, value: &str) -> io::Result<String> {
    normalize_filter_mode_value(value).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': {}='{}' is not a filter mode like 1:1, 1:many, 1-many, 1-to-many, or many:many",
                raw, key, value
            ),
        )
    })
}

fn parse_f64_engine_param(raw: &str, key: &str, value: &str) -> io::Result<f64> {
    value.parse::<f64>().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': {}='{}' is not a number",
                raw, key, value
            ),
        )
    })
}

fn terminal_n_clip_stage_assignment(name: &str) -> Option<(&str, &str)> {
    let (key, value) = name.split_once('=')?;
    if matches!(
        key,
        "cut-n" | "clip-n" | "terminal-n" | "terminal-n-clip" | "clip-terminal-n"
    ) {
        Some((key, value))
    } else {
        None
    }
}

fn parse_terminal_n_clip_stage(
    raw: &str,
    stage: &GraphPipelineStage,
) -> io::Result<Option<impg::graph::TerminalNRunClip>> {
    let Some((key, value)) = terminal_n_clip_stage_assignment(&stage.name) else {
        return Ok(None);
    };
    if !stage.params.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': terminal N clipping stage '{}' uses cut-n=<threshold> and does not accept comma parameters",
                raw, stage.name
            ),
        ));
    }
    let min_run = parse_usize_size_engine_param(raw, key, value)?;
    if min_run == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': terminal N clipping threshold must be > 0",
                raw
            ),
        ));
    }
    Ok(Some(impg::graph::TerminalNRunClip { min_run }))
}

fn set_terminal_n_clip(
    raw: &str,
    current: &mut Option<impg::graph::TerminalNRunClip>,
    next: impg::graph::TerminalNRunClip,
) -> io::Result<()> {
    if current.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': duplicate terminal N clipping stage",
                raw
            ),
        ));
    }
    *current = Some(next);
    Ok(())
}

fn apply_common_syng_mask_param(
    raw: &str,
    key: &str,
    value: &str,
    mask: &mut SyngGfaFrequencyMask,
) -> io::Result<bool> {
    match key {
        "freq-run"
        | "frequency-run"
        | "freq-min-run"
        | "high-freq-run"
        | "high-frequency-run"
        | "high-freq-min-run"
        | "high-frequency-min-run" => {
            mask.high_freq_min_run = parse_usize_size_engine_param(raw, key, value)?;
        }
        "freq-span"
        | "frequency-span"
        | "freq-sequence-span"
        | "freq-seq-span"
        | "freq-seq-k"
        | "high-freq-span"
        | "high-frequency-span"
        | "high-freq-sequence-span"
        | "high-frequency-sequence-span"
        | "high-freq-seq-k" => {
            mask.high_freq_min_sequence_span_bp = parse_usize_size_engine_param(raw, key, value)?;
        }
        "freq-run-aware"
        | "frequency-run-aware"
        | "high-freq-run-aware"
        | "high-frequency-run-aware"
        | "run-aware-freq"
        | "run-aware-frequency"
        | "freq-occurrence"
        | "frequency-occurrence"
        | "high-freq-occurrence"
        | "high-frequency-occurrence" => {
            mask.run_aware_frequency_mask = parse_bool_engine_param(raw, key, value)?;
        }
        "legacy-freq-mask" | "legacy-frequency-mask" | "node-freq-mask" | "node-frequency-mask" => {
            mask.run_aware_frequency_mask = !parse_bool_engine_param(raw, key, value)?;
        }
        "min-shared-run" | "min-run" | "shared-run" | "mask-min-shared-run" | "mask-min-run" => {
            mask.min_shared_run = parse_usize_size_engine_param(raw, key, value)?;
        }
        "sequence-k"
        | "seq-k"
        | "sequence-span"
        | "sequence-context"
        | "min-sequence-span"
        | "min-sequence-context"
        | "min-sequence-bp"
        | "mask-sequence-k"
        | "mask-seq-k" => {
            mask.min_sequence_span_bp = parse_usize_size_engine_param(raw, key, value)?;
        }
        "cut-ns" | "cut-n" | "break-ns" | "break-n" | "cut-n-gaps" | "break-n-gaps" => {
            mask.cut_n_gaps = parse_bool_engine_param(raw, key, value)?;
        }
        "cut-n-min-run" | "cut-n-min-len" | "n-cut-min-run" | "n-cut-min-len" => {
            mask.cut_n_min_run = parse_usize_size_engine_param(raw, key, value)?;
        }
        _ => return Ok(false),
    }
    Ok(true)
}

fn validate_syng_mask(raw: &str, mask: &SyngGfaFrequencyMask) -> io::Result<()> {
    if !mask.drop_top_fraction.is_finite() || !(0.0..1.0).contains(&mask.drop_top_fraction) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': syng mask top fraction must be finite and in [0, 1)",
                raw
            ),
        ));
    }
    if !mask.local_repeat_min_dominant_fraction.is_finite()
        || !(0.0..=1.0).contains(&mask.local_repeat_min_dominant_fraction)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': syng local repeat dominance must be finite and in [0, 1]",
                raw
            ),
        ));
    }
    if mask.min_shared_run == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': syng mask min-shared-run must be > 0",
                raw
            ),
        ));
    }
    if mask.cut_n_min_run == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': syng N-cut minimum run length must be > 0",
                raw
            ),
        ));
    }
    Ok(())
}

fn parse_syng_mask_stage(
    raw: &str,
    stage: &GraphPipelineStage,
    mut mask: SyngGfaFrequencyMask,
) -> io::Result<SyngGfaFrequencyMask> {
    if stage.params.is_empty()
        && matches!(
            stage.name.as_str(),
            "nomask" | "no-mask" | "unmask" | "nofilter" | "no-filter" | "unfilter"
        )
    {
        return Ok(SyngGfaFrequencyMask::disabled());
    }
    if matches!(
        stage.name.as_str(),
        "mask" | "frequency-mask" | "freq-mask" | "filter" | "frequency-filter" | "freq-filter"
    ) && !mask.enabled()
    {
        mask = SyngGfaFrequencyMask::local_default();
    }
    if stage.params.is_empty() {
        return Ok(mask);
    }
    for param in &stage.params {
        if apply_common_syng_mask_param(raw, &param.key, &param.value, &mut mask)? {
            continue;
        }
        match param.key.as_str() {
            "top" | "drop-top" | "drop-top-fraction" | "top-fraction" | "fraction" => {
                mask.drop_top_fraction = parse_f64_engine_param(raw, &param.key, &param.value)?;
            }
            "max-occurrences" | "max-occurrence" | "max-occ" => {
                let value = parse_u32_engine_param(raw, &param.key, &param.value)?;
                mask.max_occurrences = (value > 0).then_some(value);
            }
            "run" => {
                mask.min_shared_run = parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "repeat-minor"
            | "repeat-max-minor"
            | "local-repeat-minor"
            | "local-repeat-max-minor"
            | "context-minor"
            | "context-max-minor" => {
                mask.local_repeat_max_minor =
                    parse_u32_engine_param(raw, &param.key, &param.value)?;
            }
            "repeat-dominance"
            | "local-repeat-dominance"
            | "context-dominance"
            | "min-dominance" => {
                mask.local_repeat_min_dominant_fraction =
                    parse_f64_engine_param(raw, &param.key, &param.value)?;
            }
            "enabled" | "enable" => {
                if parse_bool_engine_param(raw, &param.key, &param.value)? {
                    if !mask.enabled() {
                        mask = SyngGfaFrequencyMask::local_default();
                    }
                } else {
                    mask = SyngGfaFrequencyMask::disabled();
                }
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': unknown syng mask parameter '{}'",
                        raw, other
                    ),
                ));
            }
        }
    }
    validate_syng_mask(raw, &mask)?;
    Ok(mask)
}

fn parse_crush_stage(
    raw: &str,
    stage: &GraphPipelineStage,
) -> io::Result<impg::resolution::ResolutionConfig> {
    let mut config = impg::resolution::ResolutionConfig::default();
    for param in &stage.params {
        match param.key.as_str() {
            "max-iterations" | "iterations" | "max-rounds" | "rounds" => {
                config.max_iterations =
                    parse_round_count_engine_param(raw, &param.key, &param.value)?;
            }
            "max-span" | "max-bubble-span" | "span" => {
                config.max_bubble_span =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-traversal-len" | "max-traversal-length" | "max-traversal" => {
                config.max_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "min-traversal-len"
            | "min-traversal-length"
            | "min-max-traversal-len"
            | "min-max-traversal-length" => {
                config.min_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-median-traversal-len"
            | "max-median-traversal-length"
            | "median-traversal-len"
            | "median-traversal-length"
            | "poa-median-traversal-len"
            | "poa-median-traversal-length" => {
                config.max_median_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-total-sequence" | "max-total-seq" | "max-sequence" => {
                config.max_total_sequence =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-traversals" => {
                config.max_traversals =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "auto-spoa-max-traversal-len"
            | "auto-spoa-max-traversal-length"
            | "auto-spoa-max-len"
            | "small-spoa-max-traversal-len"
            | "small-spoa-max-len" => {
                config.auto_spoa_max_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "auto-2tier" | "auto-two-tier" | "skip-spoa" => {
                // Shorthand for the 2-tier auto-routing scheme tested in
                // docs/crush-exp-hybrid-sweepga-poasta.md: skip sPOA entirely
                // (POASTA handles <10kb, sweepga handles >=10kb). Equivalent
                // to setting auto-spoa-max-traversal-len=0.
                if parse_bool_engine_param(raw, &param.key, &param.value)? {
                    config.auto_spoa_max_traversal_len = 0;
                }
            }
            "auto-poasta-max-traversal-len"
            | "auto-poasta-max-traversal-length"
            | "auto-poasta-max-len" => {
                config.auto_poasta_max_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "abpoa-bin" | "abpoa-path" | "abpoa" => {
                config.abpoa_bin = param.value.clone();
            }
            "auto-allwave-max-total-sequence"
            | "auto-allwave-max-total-seq"
            | "auto-allwave-max-sequence"
            | "auto-allwave-max-seq" => {
                config.auto_allwave_max_total_sequence =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "auto-allwave-max-traversals" | "auto-allwave-max-travs" => {
                config.auto_allwave_max_traversals =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-rounds" | "polish-iterations" => {
                config.polish_iterations =
                    parse_round_count_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-max-traversal-len" | "polish-max-traversal-length" => {
                config.polish_max_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-max-median-traversal-len" | "polish-max-median-traversal-length" => {
                config.polish_max_median_traversal_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-max-total-sequence" | "polish-max-total-seq" | "polish-max-sequence" => {
                config.polish_max_total_sequence =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-max-traversals" => {
                config.polish_max_traversals =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "polish-method" | "polish" => {
                let Some(method) =
                    impg::resolution::ResolutionPolishMethod::parse_name(&param.value)
                else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': polish method '{}' is unsupported (expected poa, poasta, or smooth)",
                            raw, param.value
                        ),
                    ));
                };
                config.polish_method = method;
            }
            "k-nearest" | "k-near" | "near" | "tree-near" => {
                config.pair_k_nearest =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "k-farthest" | "k-far" | "far" | "tree-far" => {
                config.pair_k_farthest =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "pair-trees" | "tree-count" | "k-trees" | "trees" => {
                config.pair_tree_count =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "random-fraction" | "random" | "tree-random" => {
                config.pair_random_fraction = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}' is not a valid fraction",
                            raw, param.key, param.value
                        ),
                    )
                })?;
            }
            "mash-k" | "mash-kmer" | "kmer-size" => {
                config.pair_mash_k = parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "seqwish-k"
            | "seqwish-min-match-len"
            | "seqwish-min-match-length"
            | "replacement-seqwish-k"
            | "replacement-min-match-len"
            | "replacement-min-match-length" => {
                config.replacement_seqwish_min_match_len =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)? as u64;
            }
            "min-match-length"
            | "min-match-len"
            | "local-min-match-length"
            | "local-min-match-len" => {
                config.replacement_min_match_len_policy =
                    parse_replacement_min_match_len_policy_engine_param(
                        raw,
                        &param.key,
                        &param.value,
                    )?;
            }
            "replacement-min-map-length"
            | "replacement-min-map-len"
            | "min-map-length"
            | "min-map-len" => {
                config.replacement_min_map_length =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)? as u64;
            }
            "replacement-min-identity" | "min-identity" | "min-id" => {
                config.replacement_min_identity = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}' is not a valid identity fraction",
                            raw, param.key, param.value
                        ),
                    )
                })?;
            }
            "replacement-num-mappings" | "replacement-mappings" | "num-mappings" => {
                config.replacement_num_mappings =
                    parse_filter_mode_engine_param(raw, &param.key, &param.value)?;
            }
            "replacement-scaffold-filter" | "scaffold-filter" => {
                config.replacement_scaffold_filter =
                    parse_filter_mode_engine_param(raw, &param.key, &param.value)?;
            }
            "replacement-scaffold-mass" | "scaffold-mass" => {
                config.replacement_scaffold_mass =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)? as u64;
            }
            "poa-scoring" | "spoa-scoring" | "poasta-scoring" | "scoring" => {
                config.scoring_params = parse_poa_scoring_string(&param.value).map_err(|err| {
                    io::Error::new(
                        err.kind(),
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}': {}",
                            raw, param.key, param.value, err
                        ),
                    )
                })?;
            }
            "sweepga-aligner" | "aligner" => {
                config.sweepga_aligner = param.value.clone();
            }
            "sweepga-kmer-frequency" | "kmer-frequency" | "fastga-frequency" => {
                config.sweepga_kmer_frequency =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "sweepga-min-aln-length" | "min-aln-length" => {
                config.sweepga_min_aln_length =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)? as u64;
            }
            "sweepga-map-pct-identity" | "map-pct-identity" => {
                config.sweepga_map_pct_identity = Some(param.value.clone());
            }
            "max-pair-alignments" | "max-pairs" | "max-alignments" => {
                config.max_pair_alignments =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-replacement-paf-bytes" | "max-paf-bytes" | "max-paf" => {
                config.max_replacement_paf_bytes =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "sweepga-no-filter" | "no-filter" => {
                config.sweepga_no_filter = parse_bool_engine_param(raw, &param.key, &param.value)?;
            }
            "sweepga-sparse-pairs" | "sparse-pairs" => {
                config.sweepga_sparse_pairs =
                    parse_bool_engine_param(raw, &param.key, &param.value)?;
            }
            "flank" | "flank-bp" | "replacement-flank" | "replacement-flank-bp" => {
                config.replacement_flank_bp =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "chain-target-bp"
            | "chain-target-len"
            | "chain-target-length"
            | "chain-target-size"
            | "target-chain-bp"
            | "chain-size"
            | "chain-bp"
            | "greedy-chain-target-bp" => {
                config.chain_greedy_target_bp =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "window-mode"
            | "multi-level-window-mode"
            | "multi-window-mode"
            | "multi-bubble-window-mode" => {
                let Some(mode) = impg::resolution::MultiLevelWindowMode::parse_name(&param.value)
                else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': multi-level window mode '{}' is unsupported (expected largest, parent, sibling, sliding, outward, motif, or combined)",
                            raw, param.value
                        ),
                    ));
                };
                config.multi_level_window_mode = mode;
            }
            "motif-max-sparse-paths" | "motif-sparse-paths" | "max-sparse-paths" => {
                config.motif_max_sparse_paths =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "motif-min-flank-paths" | "motif-flank-paths" | "min-flank-paths" => {
                config.motif_min_flank_paths =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "motif-min-order-jump" | "min-order-jump" => {
                config.motif_min_order_jump =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "motif-max-window-bp" | "motif-window-bp" | "motif-max-window-len" => {
                config.motif_max_window_bp =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "window-target-bp"
            | "window-target-len"
            | "multi-level-window-target-bp"
            | "multi-window-target-bp" => {
                config.multi_level_window_target_bp =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-window-sites"
            | "window-sites"
            | "multi-level-max-window-sites"
            | "wide-window-sites"
            | "multi-bubble-window-sites"
            | "max-multi-bubble-window-sites" => {
                config.multi_level_max_window_sites =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "candidate-limit" | "window-candidate-limit" | "multi-level-candidate-limit" => {
                config.multi_level_candidate_limit =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "admission-only" | "admit-only" | "dry-run" | "outward-dry-run" => {
                config.multi_level_admission_only =
                    parse_bool_engine_param(raw, &param.key, &param.value)?;
            }
            "max-transclosure-cells"
            | "build-max-transclosure-cells"
            | "multi-level-max-transclosure-cells"
            | "max-build-transclosure-cells" => {
                config.multi_level_max_transclosure_cells =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "max-poasta-cells"
            | "build-max-poasta-cells"
            | "multi-level-max-poasta-cells"
            | "max-build-poasta-cells" => {
                config.multi_level_max_poasta_cells =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "min-objective-delta" | "window-min-objective-delta" => {
                config.multi_level_min_objective_delta = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}' is not a valid integer objective delta",
                            raw, param.key, param.value
                        ),
                    )
                })?;
            }
            "objective" | "window-objective" | "multi-level-objective" => {
                let Some(objective) =
                    impg::resolution::MultiLevelObjectiveMode::parse_name(&param.value)
                else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': multi-level objective '{}' is unsupported (expected size or coverage)",
                            raw, param.value
                        ),
                    ));
                };
                config.multi_level_objective = objective;
            }
            "repeat-aware"
            | "repeat-aware-boundaries"
            | "repeat-boundaries"
            | "coverage-repeat-aware" => {
                config.multi_level_repeat_aware_boundaries =
                    parse_bool_engine_param(raw, &param.key, &param.value)?;
            }
            "method" => {
                let Some(method) = impg::resolution::ResolutionMethod::parse_name(&param.value)
                else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': crush method '{}' is unsupported (expected auto, allwave, poa, poasta, abpoa, star-biwfa, sweepga, wfmash, hierarchical, chain-greedy, chain-povu, top-flubble-sweepga, iterative-multi-level/multi-bubble, coverage-multi-bubble, or motif-local)",
                            raw, param.value
                        ),
                    ));
                };
                config.method = method;
            }
            "retry-min-compression-ratio"
            | "retry-ratio"
            | "min-compression-ratio"
            | "compression-retry-ratio" => {
                config.retry_min_compression_ratio = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}' is not a valid f64 ratio",
                            raw, param.key, param.value
                        ),
                    )
                })?;
                if config.retry_min_compression_ratio < 0.0
                    || !config.retry_min_compression_ratio.is_finite()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': {}='{}' must be a non-negative finite f64",
                            raw, param.key, param.value
                        ),
                    ));
                }
            }
            "retry-min-input-bp" | "retry-min-input" => {
                config.retry_min_input_bp =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': unknown crush parameter '{}'",
                        raw, other
                    ),
                ));
            }
        }
    }

    if config.max_iterations == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': crush rounds must be > 0", raw),
        ));
    }
    if config.max_traversals == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': crush max-traversals must be > 0",
                raw
            ),
        ));
    }
    if config.pair_k_nearest == 0
        && config.pair_k_farthest == 0
        && config.pair_random_fraction <= 0.0
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': crush pair sampling would select no pairs",
                raw
            ),
        ));
    }
    if config.pair_tree_count == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': pair-trees must be > 0", raw),
        ));
    }
    if !(0.0..=1.0).contains(&config.pair_random_fraction) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': random-fraction must be between 0 and 1",
                raw
            ),
        ));
    }
    if !(3..=31).contains(&config.pair_mash_k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': mash-k must be between 3 and 31",
                raw
            ),
        ));
    }
    if config.replacement_seqwish_min_match_len == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': seqwish minimum match length must be > 0",
                raw
            ),
        ));
    }
    if !(0.0..=1.0).contains(&config.replacement_min_identity) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': replacement minimum identity must be between 0 and 1",
                raw
            ),
        ));
    }
    if config.chain_greedy_target_bp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': chain-greedy target bp must be > 0",
                raw
            ),
        ));
    }
    if config.multi_level_max_window_sites == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': multi-level max-window-sites must be > 0",
                raw
            ),
        ));
    }
    if config.motif_max_sparse_paths == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': motif-max-sparse-paths must be > 0",
                raw
            ),
        ));
    }
    if config.motif_max_window_bp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': motif-max-window-bp must be > 0",
                raw
            ),
        ));
    }
    Ok(config)
}

fn engine_raw_has_crush_scoring_param(raw: &str) -> bool {
    GraphPipelineSpec::parse(raw).is_ok_and(|spec| {
        spec.stages.iter().any(|stage| {
            stage.name.eq_ignore_ascii_case("crush")
                && stage.params.iter().any(|param| {
                    matches!(
                        param.key.as_str(),
                        "poa-scoring" | "spoa-scoring" | "poasta-scoring" | "scoring"
                    )
                })
        })
    })
}

fn parse_smooth_stage(
    raw: &str,
    stage: &GraphPipelineStage,
) -> io::Result<impg::SmoothPipelineConfig> {
    let mut config = impg::SmoothPipelineConfig::default();
    if matches!(
        stage.name.as_str(),
        "flubble-smooth" | "flubble-guided-smooth" | "povu-smooth"
    ) {
        config.block_source = impg::smooth::SmoothBlockSource::Flubble;
    } else if matches!(
        stage.name.as_str(),
        "neighbor-merge-poasta" | "neighbor-merge" | "bubble-neighbor-merge"
    ) {
        config.block_source = impg::smooth::SmoothBlockSource::NeighborMergePoasta;
        config.target_poa_lengths = vec![10_000, 10_000, 10_000];
    }
    for param in &stage.params {
        match param.key.as_str() {
            "target-poa-length" | "target-poa-lengths" | "poa-length" | "g" => {
                // `,` is the pipeline stage parameter separator, so multi-pass
                // length lists use `/` or `+` (e.g. `target-poa-length=700/1100`,
                // analogous to pggb's `-G 700,1100`).
                let lengths: Result<Vec<usize>, _> = param
                    .value
                    .split(|c| c == '/' || c == '+')
                    .map(|s| s.trim().parse::<usize>())
                    .collect();
                let lengths = lengths.map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' is not a `/`-separated list of positive integers",
                            raw, param.key, param.value
                        ),
                    )
                })?;
                if lengths.is_empty() || lengths.iter().any(|&n| n == 0) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' must be a non-empty list of positive integers",
                            raw, param.key, param.value
                        ),
                    ));
                }
                config.target_poa_lengths = lengths;
            }
            "target-length" | "target-len" | "max-block-length" | "max-block-len"
            | "block-size-cap" | "block-cap" => {
                let value = parse_usize_size_engine_param(raw, &param.key, &param.value)?;
                if value == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' must be > 0",
                            raw, param.key, param.value
                        ),
                    ));
                }
                for length in &mut config.target_poa_lengths {
                    *length = value;
                }
            }
            "iterations" | "iteration" | "passes" | "rounds" => {
                let iterations: usize = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' is not a positive integer",
                            raw, param.key, param.value
                        ),
                    )
                })?;
                if iterations == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' must be > 0",
                            raw, param.key, param.value
                        ),
                    ));
                }
                let target = config.target_poa_lengths.first().copied().unwrap_or(10_000);
                config.target_poa_lengths = vec![target; iterations];
            }
            "max-node-length" | "node-length" | "k" => {
                config.max_node_length =
                    parse_usize_size_engine_param(raw, &param.key, &param.value)?;
            }
            "poa-padding-fraction" | "padding-fraction" | "pad" => {
                let f: f64 = param.value.parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' is not a valid float",
                            raw, param.key, param.value
                        ),
                    )
                })?;
                if !(0.0..=1.0).contains(&f) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' must be in [0.0, 1.0]",
                            raw, param.key, param.value
                        ),
                    ));
                }
                config.poa_padding_fraction = f;
            }
            "block-source" | "blocks" | "block-placement" | "placement" => {
                config.block_source = parse_smooth_block_source(raw, &param.key, &param.value)?;
            }
            "reference" | "ref" | "reference-name" | "povu-reference" => {
                let refs = param
                    .value
                    .split(|c| c == '/' || c == '+')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToString::to_string)
                    .collect::<Vec<_>>();
                if refs.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': smooth {}='{}' must name at least one reference path/sample",
                            raw, param.key, param.value
                        ),
                    ));
                }
                config.flubble_reference_names = refs;
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': unknown smooth parameter '{}'",
                        raw, other
                    ),
                ));
            }
        }
    }
    Ok(config)
}

fn parse_smooth_block_source(
    raw: &str,
    key: &str,
    value: &str,
) -> io::Result<impg::smooth::SmoothBlockSource> {
    match value.trim().to_ascii_lowercase().as_str() {
        "path-overlap" | "overlap" | "default" | "smoothxg" => {
            Ok(impg::smooth::SmoothBlockSource::PathOverlap)
        }
        "flubble" | "flubbles" | "povu" | "povu-flubble" | "flubble-guided" => {
            Ok(impg::smooth::SmoothBlockSource::Flubble)
        }
        "neighbor-merge" | "neighbor-merge-poasta" | "bubble-neighbor-merge"
        | "neighbors" => Ok(impg::smooth::SmoothBlockSource::NeighborMergePoasta),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid --gfa-engine '{}': smooth {}='{}' is unsupported (expected path-overlap, flubble, or neighbor-merge-poasta)",
                raw, key, other
            ),
        )),
    }
}

fn parse_graph_sort_stage(raw: &str, stage: &GraphPipelineStage) -> io::Result<Option<String>> {
    let mut pipeline = Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE.to_string());
    for param in &stage.params {
        match param.key.as_str() {
            "mode" | "pipeline" => {
                let value = param.value.trim();
                if matches!(
                    value.to_ascii_lowercase().as_str(),
                    "none" | "no" | "off" | "false" | "unsorted" | "nosort" | "no-sort"
                ) {
                    pipeline = None;
                } else {
                    validate_gfasort_pipeline_param(raw, value)?;
                    pipeline = Some(value.to_string());
                };
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': unknown sort parameter '{}'",
                        raw, other
                    ),
                ));
            }
        }
    }
    Ok(pipeline)
}

fn validate_gfasort_pipeline_param(raw: &str, value: &str) -> io::Result<()> {
    if value.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Invalid --gfa-engine '{}': sort pipeline is empty", raw),
        ));
    }
    for c in value.chars() {
        if !matches!(c, 'Y' | 'g' | 's' | 'S' | 'u') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Invalid --gfa-engine '{}': unsupported sort pipeline step '{}' in '{}' (expected any of: Y, g, s, S, u)",
                    raw, c, value
                ),
            ));
        }
    }
    Ok(())
}

fn parse_syng_assertion_params(
    raw: &str,
    stage: &GraphPipelineStage,
    syncmer_length: &mut Option<u32>,
    smer_length: &mut Option<u32>,
    syncmer_seed: &mut Option<u32>,
    saw_syng_param: &mut bool,
) -> io::Result<()> {
    for param in &stage.params {
        match param.key.as_str() {
            "k" | "syncmer" | "syncmer-length" => {
                *saw_syng_param = true;
                *syncmer_length = Some(parse_u32_engine_param(raw, &param.key, &param.value)?);
            }
            "s" | "smer" | "smer-length" => {
                *saw_syng_param = true;
                *smer_length = Some(parse_u32_engine_param(raw, &param.key, &param.value)?);
            }
            "seed" => {
                *saw_syng_param = true;
                *syncmer_seed = Some(parse_u32_engine_param(raw, &param.key, &param.value)?);
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': unknown syng parameter '{}' on stage '{}'",
                        raw, other, stage.name
                    ),
                ));
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn parse_engine_stage_params<F>(
    raw: &str,
    stage: &GraphPipelineStage,
    is_syng: bool,
    parse_window: &F,
    partition_size: &mut Option<usize>,
    syng_gfa_mode: &mut Option<SyngGfaMode>,
    syncmer_length: &mut Option<u32>,
    smer_length: &mut Option<u32>,
    syncmer_seed: &mut Option<u32>,
    syng_gfa_frequency_mask: &mut SyngGfaFrequencyMask,
    saw_syng_param: &mut bool,
) -> io::Result<()>
where
    F: Fn(&str) -> io::Result<usize>,
{
    if is_syng {
        let mut assertion_stage = GraphPipelineStage {
            name: stage.name.clone(),
            params: Vec::new(),
        };
        for param in &stage.params {
            if apply_common_syng_mask_param(raw, &param.key, &param.value, syng_gfa_frequency_mask)?
            {
                continue;
            }
            match param.key.as_str() {
                "mode" => {
                    set_syng_gfa_mode(raw, syng_gfa_mode, SyngGfaMode::parse(&param.value)?)?;
                }
                "k" | "syncmer" | "syncmer-length" | "s" | "smer" | "smer-length" | "seed" => {
                    assertion_stage.params.push(param.clone())
                }
                "mask-top" | "mask-drop-top" | "mask-drop-top-fraction" => {
                    syng_gfa_frequency_mask.drop_top_fraction =
                        parse_f64_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-max-occurrences" | "mask-max-occurrence" | "mask-max-occ" => {
                    let value = parse_u32_engine_param(raw, &param.key, &param.value)?;
                    syng_gfa_frequency_mask.max_occurrences = (value > 0).then_some(value);
                }
                "mask-freq-run"
                | "mask-frequency-run"
                | "mask-freq-min-run"
                | "mask-high-freq-run"
                | "mask-high-frequency-run"
                | "mask-high-freq-min-run"
                | "mask-high-frequency-min-run" => {
                    syng_gfa_frequency_mask.high_freq_min_run =
                        parse_usize_size_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-freq-span"
                | "mask-frequency-span"
                | "mask-freq-sequence-span"
                | "mask-freq-seq-span"
                | "mask-freq-seq-k"
                | "mask-high-freq-span"
                | "mask-high-frequency-span"
                | "mask-high-freq-sequence-span"
                | "mask-high-frequency-sequence-span"
                | "mask-high-freq-seq-k" => {
                    syng_gfa_frequency_mask.high_freq_min_sequence_span_bp =
                        parse_usize_size_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-freq-run-aware"
                | "mask-frequency-run-aware"
                | "mask-high-freq-run-aware"
                | "mask-high-frequency-run-aware"
                | "mask-run-aware-freq"
                | "mask-run-aware-frequency"
                | "mask-freq-occurrence"
                | "mask-frequency-occurrence"
                | "mask-high-freq-occurrence"
                | "mask-high-frequency-occurrence" => {
                    syng_gfa_frequency_mask.run_aware_frequency_mask =
                        parse_bool_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-legacy-freq-mask"
                | "mask-legacy-frequency-mask"
                | "mask-node-freq-mask"
                | "mask-node-frequency-mask" => {
                    syng_gfa_frequency_mask.run_aware_frequency_mask =
                        !parse_bool_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-repeat-minor"
                | "mask-repeat-max-minor"
                | "mask-local-repeat-minor"
                | "mask-local-repeat-max-minor"
                | "mask-context-minor"
                | "mask-context-max-minor" => {
                    syng_gfa_frequency_mask.local_repeat_max_minor =
                        parse_u32_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-repeat-dominance"
                | "mask-local-repeat-dominance"
                | "mask-context-dominance"
                | "mask-min-dominance" => {
                    syng_gfa_frequency_mask.local_repeat_min_dominant_fraction =
                        parse_f64_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-cut-ns" | "mask-cut-n" | "filter-cut-ns" => {
                    syng_gfa_frequency_mask.cut_n_gaps =
                        parse_bool_engine_param(raw, &param.key, &param.value)?;
                }
                "mask-cut-n-min-run" | "filter-cut-n-min-run" => {
                    syng_gfa_frequency_mask.cut_n_min_run =
                        parse_usize_size_engine_param(raw, &param.key, &param.value)?;
                }
                "mask" | "frequency-mask" | "filter" | "frequency-filter" => {
                    if !parse_bool_engine_param(raw, &param.key, &param.value)? {
                        *syng_gfa_frequency_mask = SyngGfaFrequencyMask::disabled();
                    } else if !syng_gfa_frequency_mask.enabled() {
                        *syng_gfa_frequency_mask = SyngGfaFrequencyMask::local_default();
                    }
                }
                "window" | "window-size" => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': syng GFA modes do not use window",
                            raw
                        ),
                    ));
                }
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': unknown syng parameter '{}'",
                            raw, other
                        ),
                    ));
                }
            }
        }
        parse_syng_assertion_params(
            raw,
            &assertion_stage,
            syncmer_length,
            smer_length,
            syncmer_seed,
            saw_syng_param,
        )?;
        validate_syng_mask(raw, syng_gfa_frequency_mask)?;
        Ok(())
    } else {
        for param in &stage.params {
            match param.key.as_str() {
                "window" | "window-size" => {
                    *partition_size = Some(parse_window(&param.value)?);
                }
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': unknown parameter '{}' for engine '{}'",
                            raw, other, stage.name
                        ),
                    ));
                }
            }
        }
        Ok(())
    }
}

impl EngineCliOpts {
    /// Parse `--gfa-engine`.
    ///
    /// Accepted forms include:
    /// - `pggb`, `seqwish`, `poa`
    /// - `pggb:10000` or `pggb,window=10k`
    /// - `syng`, `syng:blunt`, `syng:raw`
    /// - `syng:blunt,k=63,s=8,seed=7` as an assertion about the input syng index.
    fn parse_engine(&self) -> io::Result<ParsedGfaEngine> {
        let raw = self.engine_raw.trim();
        let pipeline = GraphPipelineSpec::parse(raw).map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("Invalid --gfa-engine '{}': {}", raw, e),
            )
        })?;
        let mut terminal_n_clip = None;
        let mut engine_idx = 0usize;
        while let Some(stage) = pipeline.stages.get(engine_idx) {
            let Some(clip) = parse_terminal_n_clip_stage(raw, stage)? else {
                break;
            };
            set_terminal_n_clip(raw, &mut terminal_n_clip, clip)?;
            engine_idx += 1;
        }

        let engine_stage = pipeline.stages.get(engine_idx).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("Invalid --gfa-engine '{}': missing graph engine", raw),
            )
        })?;
        let engine_name = engine_stage.name.as_str();

        let parse_window = |value: &str| -> io::Result<usize> {
            let parsed = parse_size(value).map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("Invalid --gfa-engine '{}': {e}", raw),
                )
            })?;
            let ps = usize::try_from(parsed).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("Invalid --gfa-engine '{}': window size is too large", raw),
                )
            })?;
            if ps < 1_000 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid --gfa-engine '{}': window size must be at least 1000 bp",
                        raw
                    ),
                ));
            }
            Ok(ps)
        };

        let is_syng = matches!(
            engine_name,
            "syng" | "syng-native" | "syng-local" | "local-syng"
        );
        let mut partition_size = None;
        let mut syng_gfa_mode = None;

        let engine = match engine_name {
            "pggb" => GfaEngine::Pggb,
            "seqwish" => GfaEngine::Seqwish,
            "poa" => GfaEngine::Poa,
            "syng" | "syng-native" => GfaEngine::SyngNative,
            "syng-local" | "local-syng" => GfaEngine::SyngLocal,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Unknown GFA engine '{}'. Valid engines: pggb, seqwish, poa, syng, syng-local",
                        engine_stage.name
                    ),
                ));
            }
        };

        let mut syncmer_length: Option<u32> = None;
        let mut smer_length: Option<u32> = None;
        let mut syncmer_seed: Option<u32> = None;
        let mut saw_syng_param = false;
        let mut crush_config = None;
        let mut smooth_after_crush: Option<impg::SmoothPipelineConfig> = None;
        let mut syng_gfa_frequency_mask = match engine {
            GfaEngine::SyngNative | GfaEngine::SyngLocal => SyngGfaFrequencyMask::local_default(),
            GfaEngine::Pggb | GfaEngine::Seqwish | GfaEngine::Poa => {
                SyngGfaFrequencyMask::disabled()
            }
        };
        let mut graph_sort_pipeline = if is_syng {
            Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE.to_string())
        } else {
            None
        };

        parse_engine_stage_params(
            raw,
            engine_stage,
            is_syng,
            &parse_window,
            &mut partition_size,
            &mut syng_gfa_mode,
            &mut syncmer_length,
            &mut smer_length,
            &mut syncmer_seed,
            &mut syng_gfa_frequency_mask,
            &mut saw_syng_param,
        )?;

        for stage in pipeline.stages.iter().skip(engine_idx + 1) {
            if let Some(clip) = parse_terminal_n_clip_stage(raw, stage)? {
                set_terminal_n_clip(raw, &mut terminal_n_clip, clip)?;
                continue;
            }
            match stage.name.as_str() {
                "raw" | "blunt" | "bluntg" if is_syng => {
                    set_syng_gfa_mode(raw, &mut syng_gfa_mode, SyngGfaMode::parse(&stage.name)?)?;
                    parse_syng_assertion_params(
                        raw,
                        stage,
                        &mut syncmer_length,
                        &mut smer_length,
                        &mut syncmer_seed,
                        &mut saw_syng_param,
                    )?;
                }
                "crush" => {
                    if crush_config.is_some() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("Invalid --gfa-engine '{}': duplicate crush stage", raw),
                        ));
                    }
                    crush_config = Some(parse_crush_stage(raw, stage)?);
                }
                "smooth"
                | "smoothxg"
                | "flubble-smooth"
                | "flubble-guided-smooth"
                | "povu-smooth"
                | "neighbor-merge-poasta"
                | "neighbor-merge"
                | "bubble-neighbor-merge" => {
                    if smooth_after_crush.is_some() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("Invalid --gfa-engine '{}': duplicate smooth stage", raw),
                        ));
                    }
                    smooth_after_crush = Some(parse_smooth_stage(raw, stage)?);
                }
                "sort" if is_syng => {
                    graph_sort_pipeline = parse_graph_sort_stage(raw, stage)?;
                }
                "mask" | "frequency-mask" | "freq-mask" | "filter" | "frequency-filter"
                | "freq-filter"
                    if is_syng =>
                {
                    syng_gfa_frequency_mask =
                        parse_syng_mask_stage(raw, stage, syng_gfa_frequency_mask)?;
                }
                "cut-ns" | "cut-n" | "break-ns" | "break-n" if is_syng => {
                    syng_gfa_frequency_mask.cut_n_gaps = true;
                    syng_gfa_frequency_mask =
                        parse_syng_mask_stage(raw, stage, syng_gfa_frequency_mask)?;
                }
                "nomask" | "no-mask" | "unmask" | "nofilter" | "no-filter" | "unfilter"
                    if is_syng =>
                {
                    syng_gfa_frequency_mask =
                        parse_syng_mask_stage(raw, stage, syng_gfa_frequency_mask)?;
                }
                "nosort" | "no-sort" | "unsorted" if is_syng => {
                    if !stage.params.is_empty() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!(
                                "Invalid --gfa-engine '{}': '{}' does not take parameters",
                                raw, stage.name
                            ),
                        ));
                    }
                    graph_sort_pipeline = None;
                }
                stage_name if !is_syng && stage.params.is_empty() => {
                    partition_size = Some(parse_window(stage_name)?);
                }
                other => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid --gfa-engine '{}': unsupported pipeline stage '{}'",
                            raw, other
                        ),
                    ));
                }
            }
        }
        if is_syng && syng_gfa_mode.is_none() {
            syng_gfa_mode = Some(SyngGfaMode::Blunt);
        }
        if is_syng && crush_config.is_some() && matches!(syng_gfa_mode, Some(SyngGfaMode::Raw)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Invalid --gfa-engine '{}': crush requires blunt syng GFA; use syng:crush, syng:blunt:crush, or syng-local:crush",
                    raw
                ),
            ));
        }
        // :crush and :smooth rebuild the graph, so sort it again
        if !is_syng && (crush_config.is_some() || smooth_after_crush.is_some()) {
            graph_sort_pipeline = Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE.to_string());
        }

        let syng_params = if saw_syng_param {
            Some(resolve_syng_syncmer_params(
                None,
                smer_length,
                None,
                syncmer_length,
                syncmer_seed.unwrap_or(7),
            )?)
        } else {
            None
        };

        Ok(ParsedGfaEngine {
            engine,
            partition_size,
            syng_gfa_mode,
            syng_params,
            syng_gfa_frequency_mask,
            terminal_n_clip,
            crush_config,
            smooth_after_crush,
            graph_sort_pipeline,
        })
    }

    /// Parse POA scoring parameters.
    fn parse_poa_scoring(&self) -> io::Result<(u8, u8, u8, u8, u8, u8)> {
        parse_poa_scoring_string(self.poa_scoring_str())
    }

    /// --poa-scoring, or the POA graph default
    fn poa_scoring_str(&self) -> &str {
        self.poa_scoring.as_deref().unwrap_or(POA_SCORING_DEFAULT)
    }

    /// Validate that CLI options are compatible with the selected engine.
    fn validate_engine_params(&self, engine: GfaEngine) -> io::Result<()> {
        match engine {
            GfaEngine::Poa => {
                // The POA engine builds the graph directly from input
                // sequences withoyut calling an external pairwise aligner
                // (FastGA/wfmash), so it has no plane-sweep/scaffold filter stage.

                if self.aln.sw.sparsify != SparsificationStrategy::None {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--sparsify controls external-aligner pair selection; \
                         --gfa-engine poa has no pair-selection step",
                    ));
                }
                if self.aln.sw.no_filter {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--no-filter disables the post-alignment PAF filter; \
                         --gfa-engine poa has no filtering step",
                    ));
                }
            }
            GfaEngine::Seqwish | GfaEngine::Pggb => {}
            GfaEngine::SyngNative | GfaEngine::SyngLocal => {
                // Syng-native will generate its own alignments internally
                // from syncmer anchors + BiWFA. Sparsification is driven by
                // syng anchor density and sweepga::knn_graph, not --sparsify.
                // The generated PAF still flows through the shared SweepGA
                // filter unless --no-filter is supplied.
                if self.aln.sw.sparsify != SparsificationStrategy::None {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--sparsify controls external-aligner pair selection; \
                         --gfa-engine syng/syng-local selects pairs from syng anchor counts",
                    ));
                }
            }
        }
        Ok(())
    }

    /// Resolve and build an `EngineOpts`.
    fn build(&self, num_threads: usize) -> io::Result<EngineOpts> {
        let mut parsed = self.parse_engine()?;
        let engine = parsed.engine;
        self.validate_engine_params(engine)?;
        let crush_has_stage_scoring = engine_raw_has_crush_scoring_param(&self.engine_raw);
        if let Some(config) = parsed.crush_config.as_mut() {
            if let (false, Some(scoring)) = (crush_has_stage_scoring, &self.poa_scoring) {
                config.scoring_params = parse_poa_scoring_string(scoring)?;
            }
        }

        if let Some(dir) = &self.debug_dir {
            std::fs::create_dir_all(dir)?;
        }
        build_engine_opts(
            engine,
            aln_config(&self.aln, num_threads)?,
            &self.seqwish,
            &self.smooth,
            self.debug_dir.clone(),
            parsed.partition_size,
            parsed.syng_gfa_mode,
            parsed.syng_params,
            parsed.syng_gfa_frequency_mask,
            parsed.terminal_n_clip,
            parsed.crush_config,
            parsed.smooth_after_crush,
            parsed.graph_sort_pipeline,
        )
    }
}

/// Alignment file and index options for commands that work with alignments
#[derive(Parser, Debug)]
struct AlignmentOpts {
    /// Path to the alignment files (PAF, 1ALN, or TPA format).
    #[arg(help_heading = "Alignment input")]
    #[clap(short = 'a', long, value_parser, required = false, num_args = 1.., conflicts_with = "alignment_list")]
    alignment_files: Vec<String>,

    /// Path to a text file containing paths to alignment files (one per line, PAF, 1ALN, or TPA format).
    #[arg(help_heading = "Alignment input")]
    #[clap(
        long,
        value_parser,
        required = false,
        conflicts_with = "alignment_files"
    )]
    alignment_list: Option<String>,

    /// Path to the IMPG index file (implies single-index mode).
    #[arg(help_heading = "Index options")]
    #[clap(short = 'i', long, value_parser)]
    index: Option<String>,

    /// Force the regeneration of the index, even if it already exists.
    #[arg(help_heading = "Index options")]
    #[clap(short = 'f', long, action)]
    force_reindex: bool,

    /// Index mode: single, per-file or auto (single, but per-file if >= 100 files).
    #[arg(help_heading = "Index options")]
    #[clap(long, value_enum, default_value_t = IndexMode::Auto)]
    index_mode: IndexMode,

    /// Trace spacing for .1aln alignment files (used when converting tracepoints to CIGAR)
    #[arg(help_heading = "Alignment options")]
    #[clap(long, value_parser, default_value = "100")]
    trace_spacing: u32,

    /// Disable bidirectional alignment interpretation (default: bidirectional enabled).
    /// By default, every alignment A->B creates implicit reverse mapping B->A,
    /// guaranteeing all genomes are bridges for transitive queries.
    #[arg(help_heading = "Index options")]
    #[clap(long)]
    unidirectional: bool,
}

/// Sequence file options for commands that need FASTA/AGC files
#[derive(Parser, Debug)]
#[command(next_help_heading = "Sequence input")]
struct SequenceOpts {
    /// List of sequence file paths (FASTA or AGC) (required for 'gfa', 'maf', and 'fasta')
    #[clap(long, value_parser, num_args = 1.., value_delimiter = ' ', conflicts_with_all = &["sequence_list"])]
    sequence_files: Option<Vec<String>>,

    /// Path to a text file containing paths to sequence files (FASTA or AGC) (required for 'gfa', 'maf', and 'fasta')
    #[clap(long, value_parser, conflicts_with_all = &["sequence_files"])]
    sequence_list: Option<String>,
}

impl SequenceOpts {
    /// Resolve sequence files from either --sequence-files or --sequence-list
    fn resolve_sequence_files(&self) -> io::Result<Vec<String>> {
        match (&self.sequence_files, &self.sequence_list) {
            // Handle --sequence-files option
            (Some(files), None) => Ok(files.clone()),
            // Handle --sequence-list option
            (None, Some(list_file)) => impg::commands::read_list_file(list_file),
            (None, None) => Ok(Vec::new()),
            (Some(_), Some(_)) => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "Cannot specify both --sequence-files and --sequence-list",
            )),
        }
    }

    /// Build sequence index if files are provided
    fn build_sequence_index(&self) -> io::Result<Option<UnifiedSequenceIndex>> {
        let seq_files = self.resolve_sequence_files()?;

        if seq_files.is_empty() {
            Ok(None)
        } else {
            let file_type = if seq_files.iter().any(|f| f.ends_with(".agc")) {
                "AGC"
            } else {
                "FASTA"
            };
            let num_files = seq_files.len();
            info!(
                "Building {file_type} index for {num_files} file{}",
                if num_files == 1 { "" } else { "s" }
            );

            match UnifiedSequenceIndex::from_files(&seq_files) {
                Ok(index) => Ok(Some(index)),
                Err(e) => Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Failed to build sequence index: {e}"),
                )),
            }
        }
    }
}

/// Common sequence and output options for GFA/MAF/FASTA output formats
#[derive(Parser, Debug)]
struct GfaMafFastaOpts {
    #[clap(flatten)]
    sequence: SequenceOpts,

    /// Reverse complement reverse strand sequences (for 'fasta' output)
    #[arg(help_heading = "Output options")]
    #[clap(long, action)]
    reverse_complement: bool,

    /// Force processing of large regions (>10kbp) with maf/gfa output formats
    #[arg(help_heading = "Output options")]
    #[clap(long, action)]
    force_large_region: bool,
}

impl GfaMafFastaOpts {
    /// Helper to validate and setup POA/sequence resources for a given output format, including sequence index for PAF with original coordinates or for 1aln files
    fn setup_output_resources(
        self,
        output_format: &str,
        original_sequence_coordinates: bool,
        alignment_files: &[String],
        approximate_mode: bool,
        poa_scoring: &str,
    ) -> io::Result<(
        Option<UnifiedSequenceIndex>,
        Option<(u8, u8, u8, u8, u8, u8)>,
    )> {
        // Check if any of the alignment files are tracepoint-based (.1aln/.tpa, which require sequence data for tracepoint conversion)
        let has_tracepoint_files = alignment_files
            .iter()
            .any(|f| f.ends_with(".1aln") || f.ends_with(".tpa"));

        // In approximate mode with bed/bedpe output, tracepoint files don't need sequences
        let tracepoint_needs_sequences = has_tracepoint_files
            && !(approximate_mode && (output_format == "bed" || output_format == "bedpe"));

        let needs_sequence_mandatory = matches!(
            output_format,
            "gfa" | "vcf" | "maf" | "fasta" | "fasta-aln" | "fasta+paf" | "gbwt"
        ) || tracepoint_needs_sequences;
        // PAF with original coordinates reads the original sequence lengths
        let needs_sequence_lengths = output_format == "paf" && original_sequence_coordinates;
        // POA scoring is needed for gfa (all engines may use it), maf, and fasta-aln
        let needs_poa = matches!(output_format, "gfa" | "vcf" | "maf" | "fasta-aln");

        let scoring_params = if needs_poa {
            Some(parse_poa_scoring_string(poa_scoring)?)
        } else {
            None
        };

        let sequence_index = if needs_sequence_mandatory || needs_sequence_lengths {
            let index = self.sequence.build_sequence_index()?;
            if index.is_none() {
                let file_types = "FASTA/AGC";

                let msg = if !needs_sequence_mandatory {
                    format!("Sequence files ({file_types}) are required for 'paf' output with --original-sequence-coordinates, to read the original sequence lengths. Use --sequence-files or --sequence-list")
                } else if has_tracepoint_files {
                    format!("Sequence files ({file_types}) are required for tracepoint alignment files (.1aln/.tpa) to convert tracepoints to CIGAR strings. Use --sequence-files or --sequence-list")
                } else {
                    format!("Sequence files ({file_types}) are required for '{output_format}' output format. Use --sequence-files or --sequence-list")
                };

                return Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
            }
            index
        } else {
            None
        };

        Ok((sequence_index, scoring_params))
    }
}

/// Transitive query options
#[derive(Parser, Debug, Clone)]
struct TransitiveOpts {
    /// Use Depth-First Search instead of BFS for transitive queries (slower, but returns fewer overlapping results)
    #[arg(help_heading = "Transitive query options")]
    #[clap(long, action)]
    transitive_dfs: bool,

    /// Maximum recursion depth for transitive overlaps (0 for no limit)
    #[arg(help_heading = "Transitive query options")]
    #[clap(short = 'm', long, value_parser, default_value_t = 2)]
    max_depth: u16,

    /// Minimum region size to consider for transitive queries (default: 101; for fastga --approximate, set > trace_spacing)
    #[arg(help_heading = "Transitive query options")]
    #[clap(long, value_parser)]
    min_transitive_len: Option<i32>,

    /// Minimum distance to an already-visited transitive range boundary below which the boundary is
    /// snapped onto the new range, absorbing alignment boundary jitter while keeping novel territory
    #[arg(help_heading = "Transitive query options")]
    #[clap(long, value_parser, default_value_t = 10)]
    min_distance_between_ranges: i32,
}

impl TransitiveOpts {
    /// Get the effective min_transitive_len value (default: 101)
    fn effective_min_transitive_len(&self) -> i32 {
        self.min_transitive_len.unwrap_or(101)
    }
}

const MERGE_DISTANCE_REQUIRED_TEXT: &str = "\
-d/--merge-distance is required. It merges ranges gathered during query before \
output or partitioning: ranges separated by at most D bp are treated as one \
range. D is also the largest internal gap/SV that a one-hop query can absorb \
inside one reported interval; larger gaps remain split. Pick D for your locus \
(use 0 for only overlapping/touching ranges). D accepts metric suffixes such \
as 50k or 1m.";

fn missing_merge_distance_error(command: &str, allow_no_merge: bool) -> io::Error {
    let mut msg =
        format!("{MERGE_DISTANCE_REQUIRED_TEXT}\n\nFor `impg {command}`, pass `-d <bp>`.");
    if allow_no_merge {
        msg.push_str(" Use `--no-merge` to explicitly disable merging.");
    }
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

fn require_merge_distance(
    command: &str,
    merge_distance: Option<i32>,
    no_merge: bool,
) -> io::Result<i32> {
    if no_merge {
        Ok(-1)
    } else {
        merge_distance.ok_or_else(|| missing_merge_distance_error(command, true))
    }
}

/// Common query and filtering options
#[derive(Parser, Debug, Clone)]
struct QueryOpts {
    /// Target range in the format `seq_name:start-end`
    #[arg(help_heading = "Query region")]
    #[clap(short = 'r', long, value_parser, conflicts_with = "target_bed")]
    target_range: Option<String>,

    /// Path to the BED file containing target regions
    #[arg(help_heading = "Query region")]
    #[clap(short = 'b', long, value_parser, conflicts_with = "target_range")]
    target_bed: Option<String>,

    /// Required. Merge query-gathered ranges separated by at most this many bp.
    /// Accepts k/m/g suffixes, e.g. 50k or 1m.
    /// This also sets the largest internal gap/SV one query hop can absorb into
    /// one reported interval; larger gaps stay split. Use 0 for only
    /// overlapping/touching ranges, or --no-merge to disable merging.
    #[arg(help_heading = "Filtering and merging")]
    #[clap(short = 'd', long, value_parser = parse_merge_distance, conflicts_with = "no_merge")]
    merge_distance: Option<i32>,

    /// Explicitly disable merging for all output formats
    #[arg(help_heading = "Filtering and merging")]
    #[clap(long, action, conflicts_with = "merge_distance")]
    no_merge: bool,

    /// Minimum gap-compressed identity threshold (0.0-1.0)
    #[arg(help_heading = "Filtering and merging")]
    #[clap(long = "min-result-identity", value_parser)]
    min_result_identity: Option<f64>,

    /// Minimum output length: filter results shorter than this (bp)
    #[arg(help_heading = "Filtering and merging")]
    #[clap(short = 'l', long, value_parser)]
    min_output_length: Option<i32>,

    /// Path to a file listing sequence names to include (one per line)
    #[arg(help_heading = "Filtering and merging")]
    #[clap(long, value_parser)]
    subset_sequence_list: Option<String>,

    /// Enable transitive queries (uses BFS by default, or DFS with --transitive-dfs)
    #[arg(help_heading = "Transitive queries")]
    #[clap(short = 'x', long, action)]
    transitive: bool,

    #[clap(flatten)]
    transitive_opts: TransitiveOpts,

    /// Update coordinates to original sequences when input sequences are subsequences (seq_name:start-end) for 'bed', 'bedpe', and 'paf'
    #[arg(help_heading = "Coordinate options")]
    #[clap(long, action)]
    original_sequence_coordinates: bool,

    /// Use approximate mode for faster queries with tracepoint files (.1aln or .tpa).
    /// The projection interpolates from tracepoint boundaries instead of reading CIGARs, so
    /// --sequence-files is not needed. In `query` it works with bed and bedpe output; `refine`
    /// accepts it too. Intervals are close to the CIGAR path, not identical,
    /// and the reported identity is a lower bound from the trace spacing.
    #[arg(help_heading = "Performance")]
    #[clap(long, action)]
    approximate: bool,

    /// Consider strandness when merging output intervals (defaults: merge strands for bed/gfa/maf; keep separate for fasta/fasta-aln)
    #[arg(help_heading = "Filtering and merging")]
    #[clap(long, action)]
    consider_strandness: bool,
}

/// COSIGT's region filter, applied in this order (alignment input, needs --no-merge)
#[derive(Parser, Debug, Clone)]
struct RegionFilterOpts {
    /// Drop results whose sequence range overlaps a range of this BED (e.g. a Flagger blacklist)
    #[arg(help_heading = "Region filter")]
    #[clap(long, value_parser)]
    exclude_bed: Option<String>,

    /// Merge results of the same sequence pair when the next starts at most this many bp after the current end
    #[arg(help_heading = "Region filter")]
    #[clap(long, value_parser = parse_merge_distance)]
    pair_merge: Option<i32>,

    /// Keep results whose target range covers both N-bp ends of the query region
    #[arg(help_heading = "Region filter")]
    #[clap(long, value_parser)]
    span_flanks: Option<i32>,
}

impl RegionFilterOpts {
    fn requested(&self) -> bool {
        self.exclude_bed.is_some() || self.pair_merge.is_some() || self.span_flanks.is_some()
    }
}

impl QueryOpts {
    fn validate_merge_distance(&self, command: &str) -> io::Result<()> {
        require_merge_distance(command, self.merge_distance, self.no_merge).map(|_| ())
    }

    /// Get effective merge distance (-1 if merging is disabled)
    fn effective_merge_distance(&self) -> i32 {
        require_merge_distance("query", self.merge_distance, self.no_merge)
            .expect("merge distance should be validated before use")
    }

    /// Whether merged intervals should collapse opposite strands for a given output format
    fn merge_strands_for_output(&self, output_format: &str) -> bool {
        // Default behavior per output format
        let default = match output_format {
            "fasta" | "fasta-aln" => false,
            "maf" | "gfa" | "vcf" | "bed" => true,
            _ => true,
        };

        if self.consider_strandness {
            // When considering strandness, keep strands separate
            false
        } else {
            default
        }
    }
}

/// Options of the syng query on a SYNG index (`query`, `refine`)
#[derive(Parser, Debug, Clone)]
struct SyngQueryOpts {
    /// Boundary padding in bp for syng queries (default: 120 = 2× syncmer length)
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 120)]
    syng_padding: u64,

    /// Source-side window extension (bp) for syncmer lookup. Widens the
    /// query interval during syncmer discovery only; boundaries remain
    /// clipped by BiWFA refinement. Helps when the query lands just past
    /// the end of a conserved syncmer block (default: 0)
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 0)]
    syng_extension: u64,

    /// Boundary-extension budget (bp) per cluster in syng queries.
    /// `refine_homolog_by_alignment` expands the anchor-supported
    /// sub-query and the refinement target window outward by this
    /// amount on each side before BiWFA. Target extension clips to
    /// neighbor-cluster bounds on the same `(genome, strand)`;
    /// source extension clips to the user's query region and to
    /// half the clipped target span (keeps BiWFA's two inputs
    /// similarly-sized, avoiding the O(s²) pathology of a wide
    /// query forced into a narrow target). The default 1 kb
    /// recovers most indel-bounded block boundaries (typical
    /// intra-homology indels are &lt; 500 bp) while staying
    /// tractable on repeat-dense queries with tens of thousands
    /// of clusters. Raise for sparser pangenomes with longer
    /// conserved blocks.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 1_000)]
    syng_extend_budget: u64,

    /// Maximum gap (bp), on the query and on the target, between
    /// syncmer blocks joined into one syng chain. Without this cap
    /// the gap grows with the query length, so on long queries
    /// dispersed repeat copies (Ty elements, subtelomeric Y'
    /// elements) hundreds of kb apart join into one chain that
    /// spans all the sequence between them. Raise it above the
    /// largest insertion or deletion expected between the query and
    /// its homologs to keep large CNV/SV alleles, such as C4 copy
    /// number variants, in one chain. Must be at least 1. Ignored with
    /// --syng-raw: only boundary realignment applies it.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = impg::syng_transitive::DEFAULT_MAX_CHAIN_GAP_BP)]
    syng_max_chain_gap: u64,

    /// Maximum adaptive minimum anchor count for a syng scaffold chain
    /// to be emitted. The effective threshold is estimated from query
    /// span, syncmer density, and 95% identity, then capped by this
    /// value. The default keeps short queries proportional while avoiding
    /// dropout in large CNV/SV loci whose valid scaffold chains are local.
    /// Set 0 to disable anchor-count filtering.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = impg::syng_transitive::DEFAULT_MIN_CHAIN_ANCHORS)]
    syng_min_chain_anchors: usize,

    /// Drop a syng chain with fewer than this fraction (0.0 to 1.0) of the
    /// anchors of the best chain of the same haplotype, when it spans less
    /// than 5 kb of the query and better chains of the haplotype cover that
    /// part. It removes dispersed repeat copies and keeps the copies of a
    /// multi-copy gene and the pieces of a split homolog. 0 disables it.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = impg::syng_transitive::DEFAULT_MIN_CHAIN_RATIO)]
    syng_min_chain_ratio: f64,

    /// Minimum chain query-extent as a fraction of the queried
    /// range (0.0 to 1.0). Chains whose anchor span on the query
    /// axis covers less than `fraction × query_range_len` are
    /// dropped. Default 0.0 leaves short-hit suppression to the
    /// SweepGA scaffold filter, which is safer for large CNV and
    /// multi-bubble loci. Raise for strict locus-scale projection.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 0.0)]
    syng_min_chain_fraction: f64,

    /// Drop this fraction of the query syncmer seed nodes with the
    /// highest GBWT occurrence counts before locating hits. Default
    /// 0.0005 drops the top 0.05% most repetitive query-local
    /// seeds, minimizer-style, without making frequency filtering
    /// carry the query algorithm.
    /// Set to 0 to disable.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 0.0005)]
    syng_seed_drop_top_fraction: f64,

    /// Drop syncmer seed nodes occurring more than this many times
    /// across both GBWT orientations before locating hits. Default
    /// 0 disables the absolute cap; use this only when you want a
    /// hard occurrence ceiling for a specific panel size.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = 0)]
    syng_seed_max_occurrences: u32,

    /// Consecutive syncmers per bounded exact GBWT walk seed. The default
    /// prevents isolated high-copy syncmers from seeding ranges, but a
    /// seed then needs that many adjacent identical syncmers. Set 3, or 1
    /// with a shorter syncmer length, for divergent homologs, at the cost
    /// of more off-target ranges.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = impg::syng::DEFAULT_WALK_SEED_ANCHORS)]
    syng_seed_walk_anchors: usize,

    /// Further searches with one syncmer less per seed each, down to this
    /// many, only for the haplotypes without a homolog so far. No effect
    /// unless smaller than --syng-seed-walk-anchors. 0 disables them.
    #[arg(help_heading = "Syng input")]
    #[clap(long, value_parser, default_value_t = impg::syng::DEFAULT_RESCUE_WALK_SEED_ANCHORS)]
    syng_seed_rescue_anchors: usize,
}

/// Seed filter from the `--syng-seed-*` options of `impg query` and `impg map`.
fn syng_seed_filter(
    drop_top_fraction: f64,
    max_occurrences: u32,
    walk_anchors: usize,
) -> io::Result<impg::syng::SyngSeedFilter> {
    if !drop_top_fraction.is_finite() || !(0.0..1.0).contains(&drop_top_fraction) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--syng-seed-drop-top-fraction must be finite and in [0, 1)",
        ));
    }
    Ok(impg::syng::SyngSeedFilter {
        max_occurrences: (max_occurrences > 0).then_some(max_occurrences),
        drop_top_fraction,
        walk_anchors: walk_anchors.max(1),
        rescue_walk_anchors: 0,
    })
}

impl SyngQueryOpts {
    fn seed_filter(&self) -> io::Result<impg::syng::SyngSeedFilter> {
        syng_seed_filter(
            self.syng_seed_drop_top_fraction,
            self.syng_seed_max_occurrences,
            self.syng_seed_walk_anchors,
        )
        .map(|f| impg::syng::SyngSeedFilter {
            rescue_walk_anchors: self.syng_seed_rescue_anchors,
            ..f
        })
    }

    /// The SYNG index at `prefix` queried with the one-hop query of `impg
    /// query`, realigning homologs with the sequences of `sequence_index`.
    fn load_one_hop<'a>(
        &self,
        prefix: &str,
        sequence_index: &'a UnifiedSequenceIndex,
    ) -> io::Result<(impg::SyngImpgWrapper, refine::SyngRefine<'a>)> {
        let seed_filter = self.seed_filter()?;
        info!("Loading syng index from prefix: {prefix}");
        let syng_index = impg::syng::SyngIndex::load(prefix, impg::syng::SyncmerParams::default())?;
        let seq_index = syng_index.build_seq_index();
        Ok((
            impg::SyngImpgWrapper::new(syng_index, seq_index, self.syng_padding),
            refine::SyngRefine {
                sequence_index,
                padding: self.syng_padding,
                extension: self.syng_extension,
                extend_budget: self.syng_extend_budget,
                min_chain_anchors: self.syng_min_chain_anchors,
                min_chain_fraction: self.syng_min_chain_fraction,
                seed_filter,
                max_chain_gap: self.syng_max_chain_gap,
                min_chain_ratio: self.syng_min_chain_ratio,
            },
        ))
    }
}

/// Refinement-specific options
#[derive(Parser, Debug)]
#[command(next_help_heading = "Refinement options")]
struct RefineOpts {
    #[clap(flatten)]
    query: QueryOpts,

    #[clap(flatten)]
    sequence: SequenceOpts,

    /// Minimum number of bases that supporting samples must span at each region boundary
    #[arg(help_heading = "Refinement options")]
    #[clap(long, value_parser, default_value_t = 1000)]
    span_bp: i32,

    /// Maximum per-side extension explored when maximizing boundary support.
    /// Values <= 1 are treated as fractions of the locus length; values > 1 as absolute bp.
    #[arg(help_heading = "Refinement options")]
    #[clap(long, value_parser, default_value_t = 0.5)]
    max_extension: f64,

    /// PanSN aggregation mode when counting support (sample/haplotype)
    #[arg(help_heading = "Refinement options")]
    #[clap(long, value_enum)]
    pansn_mode: Option<sweepga::pansn::PanSnLevel>,

    /// Step size for expanding flanks (bp)
    #[arg(help_heading = "Refinement options")]
    #[clap(long, value_parser, default_value_t = 1000)]
    extension_step: i32,

    /// Optional BED file capturing the entities that span the refined region
    #[arg(help_heading = "Output options")]
    #[clap(long, value_parser)]
    support_output: Option<String>,

    /// BED file with ranges to blacklist when counting maximum possible entities
    #[arg(help_heading = "Refinement options")]
    #[clap(long, value_parser)]
    blacklist_bed: Option<String>,
}

impl RefineOpts {
    fn validate(&self) -> io::Result<()> {
        if self.span_bp < 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--span-bp must be >= 0",
            ));
        }
        if self.max_extension < 0.0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--max-extension must be >= 0",
            ));
        }
        if self.extension_step <= 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--extension-step must be > 0",
            ));
        }

        if self.query.approximate {
            validate_approximate_mode_min_length(
                self.query.transitive_opts.min_transitive_len,
                self.query.transitive || self.query.transitive_opts.transitive_dfs,
            )?;
        }

        Ok(())
    }
}

/// Segmentation of `impg untangle`: fixed windows of SIZE bp (at most `i32::MAX`), or `auto`.
fn parse_untangle_window(s: &str) -> Result<untangle::Window, String> {
    if s.trim().eq_ignore_ascii_case("auto") {
        Ok(untangle::Window::Auto)
    } else {
        parse_window_size(s).map(|w| untangle::Window::Fixed(w as i32))
    }
}

/// Options of `impg untangle`
#[derive(Parser, Debug)]
#[command(group(clap::ArgGroup::new("segmentation").required(true).args(["window", "cut_points_input"])))]
struct UntangleOpts {
    /// Untangle this query sequence [default: all indexed sequences]
    #[arg(help_heading = "Query and target sequences")]
    #[clap(short = 'q', long, value_parser, conflicts_with = "query_list")]
    query_name: Option<String>,

    /// Untangle the query sequences listed in FILE (one name per line)
    #[arg(help_heading = "Query and target sequences")]
    #[clap(short = 'Q', long, value_parser, conflicts_with = "query_name")]
    query_list: Option<String>,

    /// Use this target (reference) sequence [default: all indexed sequences]
    #[arg(help_heading = "Query and target sequences")]
    #[clap(short = 'r', long, value_parser, conflicts_with = "target_list")]
    target_name: Option<String>,

    /// Use the target (reference) sequences listed in FILE (one name per line)
    #[arg(help_heading = "Query and target sequences")]
    #[clap(short = 'R', long, value_parser, conflicts_with = "target_name")]
    target_list: Option<String>,

    /// Segment each query in fixed windows of SIZE bp from position 0 (k/m suffixes), or
    /// 'auto' to cut where alignment records to the targets start or end, plus the cuts of
    /// the targets projected onto the queries (see below)
    #[arg(help_heading = "Segmentation")]
    #[clap(short = 'w', long, value_name = "SIZE|auto", value_parser = parse_untangle_window, conflicts_with = "cut_points_input")]
    window: Option<untangle::Window>,

    /// Merge segments shorter than this (bp, k/m suffixes): into the previous segment with
    /// -w SIZE, keeping the most supported cut of each cluster with -w auto (see below)
    #[arg(help_heading = "Segmentation")]
    #[clap(short = 'm', long, value_parser = parse_merge_distance, default_value = "0", conflicts_with = "cut_points_input")]
    merge_dist: i32,

    /// Read the segment boundaries from FILE (sequence<TAB>position per line, as written by
    /// --cut-points-output) instead of computing them; every query needs at least one line
    #[arg(help_heading = "Segmentation")]
    #[clap(long, value_parser)]
    cut_points_input: Option<String>,

    /// Write the segment boundaries of every query to FILE (sequence<TAB>position per line)
    #[arg(help_heading = "Segmentation")]
    #[clap(long, value_parser)]
    cut_points_output: Option<String>,

    /// Report up to the N-th best target interval for each query segment (0: all)
    #[arg(help_heading = "Scoring and reporting")]
    #[clap(short = 'n', long, value_parser, default_value_t = 1)]
    n_best: usize,

    /// Report target intervals with Jaccard >= this value (0.0-1.0)
    #[arg(help_heading = "Scoring and reporting")]
    #[clap(short = 'j', long, value_parser, default_value_t = 0.0)]
    min_jaccard: f64,

    /// Drop alignment records below this gap-compressed identity (0.0-1.0), as in `impg query`
    #[arg(help_heading = "Scoring and reporting")]
    #[clap(long = "min-result-identity", value_parser)]
    min_result_identity: Option<f64>,

    /// Drop alignment records whose target side is shorter than this (bp), as in `impg query`
    #[arg(help_heading = "Scoring and reporting")]
    #[clap(short = 'l', long, value_parser = parse_merge_distance, default_value = "0")]
    min_output_length: i32,

    /// Skip query segments whose self coverage (self.cov) is above N (0: off), as odgi untangle -s
    #[arg(help_heading = "Scoring and reporting")]
    #[clap(short = 's', long, value_name = "N", default_value_t = 0.0)]
    max_self_coverage: f64,

    /// Output format: bedpe (as odgi untangle) or paf (as odgi untangle -p)
    #[arg(help_heading = "Output options")]
    #[clap(short = 'o', long, value_parser = ["bedpe", "paf"], default_value = "bedpe")]
    output_format: String,

    /// Write each query as a series of target ranges, query<TAB>target:start-end,... (as odgi
    /// untangle -G) instead of BEDPE
    #[arg(help_heading = "Output options")]
    #[clap(short = 'G', long, action, conflicts_with_all = ["output_format", "gggenes_output"])]
    gene_order: bool,

    /// Write a gggenes table, molecule gene start end strand (as odgi untangle -g), instead of
    /// BEDPE
    #[arg(help_heading = "Output options")]
    #[clap(short = 'g', long, action, conflicts_with = "output_format")]
    gggenes_output: bool,
}

impl UntangleOpts {
    fn config(&self) -> io::Result<untangle::UntangleConfig> {
        let config = untangle::UntangleConfig {
            n_best: self.n_best,
            min_jaccard: self.min_jaccard,
            min_result_identity: self.min_result_identity,
            min_output_length: self.min_output_length,
            max_self_coverage: self.max_self_coverage,
        };
        config.validate()?;
        Ok(config)
    }

    fn output_format(&self) -> untangle::OutputFormat {
        match (
            self.gene_order,
            self.gggenes_output,
            self.output_format.as_str(),
        ) {
            (true, _, _) => untangle::OutputFormat::GeneOrder,
            (_, true, _) => untangle::OutputFormat::Gggenes,
            (_, _, "paf") => untangle::OutputFormat::Paf,
            _ => untangle::OutputFormat::Bedpe,
        }
    }
}

#[derive(Subcommand, Debug)]
enum GenotypeCommand {
    /// Genotype a locus by cosine similarity over graph-feature coverage
    #[command(alias = "cosigt")]
    Cos {
        /// Syng index prefix or .1khash/.1gbwt/.spos/.pstep/.names/.meta path
        #[clap(short = 'a', long, value_parser)]
        index: Option<String>,

        /// Prebuilt local GFA graph to genotype with gfa-segment features
        #[clap(
            long = "graph",
            alias = "gfa",
            value_parser,
            conflicts_with = "render_bundle"
        )]
        graph: Option<String>,

        /// Render bundle directory produced by `impg render --engine syng-native`
        #[clap(long = "render-bundle", value_parser, conflicts_with = "graph")]
        render_bundle: Option<String>,

        /// Sample support vector produced by `impg map -o pack`
        #[clap(short = 'p', long, value_parser)]
        pack: Option<String>,

        /// Sample projection bundle produced by `impg map -o proj`
        #[clap(long, value_parser, conflicts_with = "pack")]
        proj: Option<String>,

        /// Reference path range to genotype, in the format `seq_name:start-end`
        #[clap(short = 'r', long, value_parser)]
        target_range: Option<String>,

        /// Target graph path, `PATH[:start-end]`: a P-line name (also one ending in `:start-end`), or a path with an interval that labels the region; every candidate is scored on its whole path
        #[clap(long = "target-path", value_parser)]
        target_path: Option<String>,

        /// Declare the feature space of an untyped graph pack (gfa-segment or variation-graph-node)
        #[clap(long = "pack-feature-space", value_parser)]
        pack_feature_space: Option<String>,

        /// Optional graph ID assertion for graph packs
        #[clap(long = "pack-graph-id", value_parser)]
        pack_graph_id: Option<String>,

        /// How GFA S-line names map to integer pack feature IDs
        #[clap(long = "graph-feature-id-mode", value_enum, default_value_t = genotype::GraphFeatureIdMode::Auto)]
        graph_feature_id_mode: genotype::GraphFeatureIdMode,

        /// Contribution model for graph-node evidence
        #[clap(long = "graph-contribution-model", value_enum, default_value_t = genotype::GraphContributionModel::Raw)]
        graph_contribution_model: genotype::GraphContributionModel,

        /// Graph nodes left out of the cosine (graph backend)
        #[clap(long = "node-mask", value_enum, default_value_t = genotype::GraphNodeMask::Cosigt)]
        node_mask: genotype::GraphNodeMask,

        /// Node weight in the cosine: sqrt-idf favours nodes that few candidate paths carry
        #[clap(long = "node-weight", value_enum, default_value_t = genotype::GraphNodeWeight::SqrtIdf)]
        node_weight: genotype::GraphNodeWeight,

        /// GAF of the reads on the graph: adds adjacent node pairs (edges) to the cosine features (graph backend)
        #[clap(long, value_parser)]
        gaf: Option<String>,

        /// Score nodes only, without the edge features of --gaf
        #[clap(long, action)]
        no_edge_features: bool,

        /// Candidate extraction mode
        #[clap(long, value_enum, default_value_t = genotype::CandidateMode::Spanning)]
        candidate_mode: genotype::CandidateMode,

        /// Ploidy for genotype combinations
        #[clap(long, value_parser, default_value_t = 2)]
        ploidy: usize,

        /// Number of genotype combinations to emit
        #[clap(long, value_parser, default_value_t = 20)]
        top_n: usize,

        /// Keep only the best N single-haplotype candidates (0 = all) [default: 0 with a graph, 200 with syng]
        #[clap(long, value_parser)]
        candidate_top_k: Option<usize>,

        /// Maximum haplotype combinations to score
        #[clap(long, value_parser, default_value_t = 1_000_000)]
        max_combinations: u64,

        /// Target-side padding in bp for syng candidate discovery
        #[clap(long, value_parser, default_value_t = 0)]
        syng_padding: u64,

        /// Source-side extension in bp for syng candidate discovery
        #[clap(long, value_parser, default_value_t = 0)]
        syng_extension: u64,

        /// Minimum shared syncmer anchors required for a candidate
        #[clap(long, value_parser, default_value_t = 2)]
        min_anchors: usize,

        /// For spanning mode, minimum fraction of the requested reference range covered by shared anchors
        #[clap(long, value_parser, default_value_t = 0.3)]
        min_span_fraction: f64,

        /// Minimum shared syncmer anchors of a candidate as a fraction of the best-anchored candidate of the region (0 = no minimum)
        #[clap(long, value_parser, default_value_t = 0.02)]
        min_anchor_ratio: f64,

        /// Keep in the cosine the candidate nodes that the panel also carries outside the candidates (default: left out, as their reads come from every copy in the genome)
        #[clap(long, action)]
        keep_shared_nodes: bool,

        /// Optional human-readable evidence report path for debugging candidate vectors and score decomposition
        #[clap(long = "emit-report", alias = "debug-report", value_parser)]
        emit_report: Option<String>,

        #[clap(flatten)]
        sequence: SequenceOpts,

        #[clap(flatten)]
        engine_cli: EngineCliOpts,

        /// Output file path (default: stdout; .zst/.zstd enables zstd compression)
        #[clap(short = 'O', long, value_parser)]
        output: Option<String>,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
}

/// Parse sequence name to extract subsequence coordinates and original sequence name
/// Format: `seq_name:start-end` -> (original_seq_name, start_offset)
/// Detect whether a path points to a syng index. Returns the syng
/// prefix (base name before `.1khash` / `.1gbwt`) if one is found.
///
/// Accepts:
///   - Explicit file path ending in `.1khash`, `.1gbwt`, `.spos`, `.pstep`, `.names`, or `.meta` → strip suffix
///   - Bare prefix with sibling `.1khash` on disk → return prefix as-is
fn detect_syng_prefix(path: &str) -> Option<String> {
    if let Some(stem) = path.strip_suffix(".1khash") {
        return Some(stem.to_string());
    }
    if let Some(stem) = path.strip_suffix(".1gbwt") {
        return Some(stem.to_string());
    }
    for suffix in [".spos", ".pstep", ".names", ".meta"] {
        if let Some(stem) = path.strip_suffix(suffix) {
            if std::path::Path::new(&format!("{stem}.1khash")).exists() {
                return Some(stem.to_string());
            }
        }
    }
    for suffix in [".syng.spos", ".syng.pstep", ".syng.names", ".syng.meta"] {
        if let Some(stem) = path.strip_suffix(suffix) {
            if std::path::Path::new(&format!("{stem}.1khash")).exists() {
                return Some(stem.to_string());
            }
            return Some(stem.to_string());
        }
    }
    if std::path::Path::new(&format!("{path}.1khash")).exists() {
        return Some(path.to_string());
    }
    None
}

/// Resolve the effective syng prefix for a command: if the single
/// alignment argument looks like a syng index path, use that.
fn resolve_syng_prefix(alignment: &AlignmentOpts) -> Option<String> {
    if alignment.alignment_files.len() == 1 {
        detect_syng_prefix(&alignment.alignment_files[0])
    } else {
        None
    }
}

fn parse_subsequence_coordinates(seq_name: &str) -> Option<(String, i32)> {
    // Find the last colon to handle formats like "sample#hap#chr:start-end"
    if let Some(colon_pos) = seq_name.rfind(':') {
        let (base_name, range_part) = seq_name.split_at(colon_pos);
        let range_part = &range_part[1..]; // Remove the colon

        // Check if the range part contains a dash
        if let Some(dash_pos) = range_part.find('-') {
            let (start_str, _end_str) = range_part.split_at(dash_pos);

            // Parse the start coordinate
            if let Ok(start_offset) = start_str.parse::<i32>() {
                return Some((base_name.to_string(), start_offset));
            }
        }
    }
    None
}

/// Transform coordinates from subsequence space to original sequence space
fn transform_coordinates_to_original(
    seq_name: &str,
    start: u32,
    end: u32,
    original_coordinates: bool,
) -> (String, u32, u32) {
    if !original_coordinates {
        return (seq_name.to_string(), start, end);
    }

    if let Some((original_name, offset)) = parse_subsequence_coordinates(seq_name) {
        let offset = offset as u32;
        (original_name, start + offset, end + offset)
    } else {
        (seq_name.to_string(), start, end)
    }
}

/// Get the original sequence length when using original_sequence_coordinates
fn get_original_sequence_length(
    original_seq_name: &str,
    external_seq_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<usize> {
    let ext_index = external_seq_index.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("No sequence index for the original length of '{original_seq_name}'"),
        )
    })?;
    ext_index.get_sequence_length(original_seq_name).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("Original sequence '{original_seq_name}' not in the sequence index: {e}"),
        )
    })
}

/// Command-line tool for querying pangenome alignment
#[derive(Parser, Debug)]
#[command(author, version, about, disable_help_subcommand = true)]
enum Args {
    /// Create an IMPG index
    Index {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        sequence: SequenceOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// Lace files together
    Lace {
        /// List of input files (space-separated)
        #[clap(short = 'f', long, value_parser, num_args = 1.., value_delimiter = ' ', conflicts_with = "file_list")]
        files: Option<Vec<String>>,

        /// Text file containing input file paths (one per line)
        #[clap(short = 'l', long, value_parser, conflicts_with = "files")]
        file_list: Option<String>,

        /// Input file format (gfa, vcf, auto)
        #[clap(long, value_parser, default_value = "auto")]
        format: String,

        #[clap(flatten)]
        sequence: SequenceOpts,

        /// Reference (FASTA or AGC) file for validating contig lengths in VCF files
        #[clap(long, value_parser)]
        reference: Option<String>,

        /// Output file path
        #[clap(short, long, value_parser)]
        output: String,

        /// Output compression format (none, gzip, bgzip, zstd, auto)
        #[clap(long, value_parser, default_value = "auto")]
        compress: String,

        /// Gap filling mode: 0=none, 1=middle gaps only, 2=all gaps (requires --sequence-files or --sequence-list for end gaps, GFA mode only)
        #[clap(long, default_value = "0")]
        fill_gaps: u8,

        /// Skip path range length validation (faster but may miss data integrity issues)
        #[clap(long, default_value = "false")]
        skip_validation: bool,

        /// Directory for temporary files [default: $TMPDIR or cwd; use "ramdisk" for /dev/shm]
        #[clap(long, value_parser)]
        temp_dir: Option<String>,

        #[clap(flatten)]
        common: CommonOpts,
    },
    /// Partition the alignment
    Partition {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        /// Boundary padding in bp for syng queries (default: 120 = 2× syncmer length)
        #[arg(help_heading = "Syng input")]
        #[clap(long, value_parser, default_value_t = 120)]
        syng_padding: u64,

        /// Minimum anchor count required for a syng chain to become a
        /// partition edge. Raising this drops weak/paralog-noise chains
        /// before partition's union-find closes over them, preventing the
        /// transitive-collapse catch-all on TE/subtelomere-rich regions.
        /// 0 disables chain filtering (raw per-syncmer intervals).
        #[arg(help_heading = "Syng input")]
        #[clap(long, value_parser, default_value_t = 0)]
        syng_min_chain_anchors: usize,

        /// Minimum fraction of the query window a syng chain must cover to
        /// become a partition edge. 0.0 disables the extent filter.
        #[arg(help_heading = "Syng input")]
        #[clap(long, value_parser, default_value_t = 0.0)]
        syng_min_chain_fraction: f64,

        /// Disable post-partition sliver rehoming. By default, singleton
        /// partitions (slivers created by greedy masking) are iteratively
        /// reassigned to their flank partitions — the partition that owns
        /// the biologically contiguous context. This is source-agnostic and
        /// runs for both syng- and alignment-backed partitioning.
        #[arg(help_heading = "Partition options")]
        #[clap(long, action)]
        no_rehome_singletons: bool,

        // --- Partition-specific ---
        /// Window size for partitioning (at least 1 bp)
        #[arg(help_heading = "Partition options")]
        #[clap(short = 'w', long, value_parser = parse_window_size)]
        window_size: usize,

        /// Path to the file with sequence names to start with (one per line)
        #[arg(help_heading = "Partition options")]
        #[clap(long, value_parser)]
        starting_sequences_file: Option<String>,

        #[arg(help_heading = "Partition options")]
        #[clap(
            long,
            value_parser,
            default_value = "longest",
            help = "Selection mode for next sequence:\n\
                - \"longest\": sequence with longest single missing region\n\
                - \"total\": sequence with highest total missing regions\n\
                - \"sample[,separator]\": sample with highest total missing regions\n\
                - \"haplotype[,separator]\": haplotype highest total missing regions\n\
                The sample/haplotype modes assume PanSN naming; '#' is the default separator."
        )]
        selection_mode: String,

        /// Minimum region size for missing regions
        #[arg(help_heading = "Partition options")]
        #[clap(long, value_parser, default_value_t = 3000)]
        min_missing_size: i32,

        /// Minimum distance from sequence start/end - closer regions will be extended to the boundaries
        #[arg(help_heading = "Partition options")]
        #[clap(long, value_parser, default_value_t = 3000)]
        min_boundary_distance: i32,

        /// Output separate files for each partition when 'bed'
        #[arg(help_heading = "Partition options")]
        #[clap(long, action)]
        separate_files: bool,

        // --- Filtering and merging ---
        /// Required. Merge query-gathered ranges separated by at most this many bp
        /// (accepts k/m/g suffixes, e.g. 50k or 1m)
        /// before partition assignment. This sets the largest internal gap/SV a
        /// one-hop query can absorb into one partition interval; larger gaps stay
        /// split. Use 0 for only overlapping/touching ranges, or --no-merge to
        /// disable merging.
        #[arg(help_heading = "Filtering and merging")]
        #[clap(short = 'd', long, value_parser = parse_merge_distance, conflicts_with = "no_merge")]
        merge_distance: Option<i32>,

        /// Explicitly disable merging before partition assignment
        #[arg(help_heading = "Filtering and merging")]
        #[clap(long, action, conflicts_with = "merge_distance")]
        no_merge: bool,

        /// Minimum gap-compressed identity threshold (0.0-1.0)
        #[arg(help_heading = "Filtering and merging")]
        #[clap(long = "min-result-identity", value_parser)]
        min_result_identity: Option<f64>,

        #[clap(flatten)]
        transitive_opts: TransitiveOpts,

        // --- Performance ---
        /// Use approximate mode with tracepoint files (.1aln or .tpa), bed output only.
        /// The projection interpolates from tracepoint boundaries instead of reading CIGARs, so
        /// --sequence-files is not needed. Intervals are close to the CIGAR path, not identical.
        #[arg(help_heading = "Performance")]
        #[clap(long, action)]
        approximate: bool,

        // --- Output ---
        /// Output format: 'bed', 'gfa' (v1.0), 'vcf', 'maf', or 'fasta' ('gfa', 'vcf', 'maf', and 'fasta' require --sequence-files or --sequence-list)
        #[arg(help_heading = "Output options")]
        #[clap(short = 'o', long, value_parser, default_value = "bed")]
        output_format: String,

        /// Output folder for partition files (default: current directory)
        #[arg(help_heading = "Output options")]
        #[clap(long, value_parser)]
        output_folder: Option<String>,

        #[clap(flatten)]
        gfa_maf_fasta: GfaMafFastaOpts,

        #[clap(flatten)]
        engine_cli: EngineCliOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// Query overlaps in the alignment
    #[command(after_help = "\
Output formats:
  auto       bed for -r/--target-range; bedpe for -b/--target-bed
  bed        merged homologous intervals as BED rows
  bedpe      paired query/result intervals; useful for batch queries and CIGAR-aware output
  paf        PAF-like projected interval matches
  gfa        local sequence graph built from query-selected intervals using --gfa-engine
  vcf        POVU VCF calls from the local sequence graph selected by --gfa-engine
  maf        multiple-alignment output for query-selected intervals
  fasta      FASTA sequences for query-selected intervals
  fasta+paf  FASTA sequences plus PAF-like interval mappings
  fasta-aln  FASTA alignment output from the local POA/MAF path
  gbwt       region-specific syng GBWT/khash output; requires -O and sequence files

For BED graph output (`-b regions.bed -o gfa|vcf|gbwt`), `-O` is an output
directory and each BED row is written to its own file named from BED column 4.
Use `--render-graph` with `-o gfa|vcf` to also write a gfalook 1D rendering
of the final graph. PNG is the default; use `--render-graph-format svg` or a
`.svg` output path for SVG. With BED graph output the render output is a
directory and receives one image per BED row. Add `--render-graph-depth` to
pass `-m` to gfalook and color the 1D rendering by mean path depth.
Use `--describe-graph` with `-o gfa|vcf` to also write a Markdown/JSON/TSV
graph characterization report. The report summarizes topology, layout stress,
path-depth architecture, repeat-glue signals, and optional POVU flubbles
(`--graph-report-povu`). With BED graph output the report output is a directory
and receives one report per BED row.

Syng notes:
  With -a/--alignment pointing to a syng index, supported query outputs are
  bed, bedpe, gfa, vcf, fasta, and gbwt. Use -o gfa for a local sequence GFA from
  query-selected intervals. `--gfa-engine syng` emits a syng syncmer GFA and
  defaults to syng:blunt plus gfasort pipeline Ygs; use syng:raw to preserve
  native overlaps and `:nosort` to skip final ordering. `--gfa-engine syng-local`
  rebuilds a fresh regional syng index from query-selected sequences; its
  k/s/seed parameters select the local rebuild scheme rather than asserting the
  global index. Syng and syng-local GFA extraction
  selects the top 0.05% high-frequency local syncmer nodes and private-splits
  unsupported occurrences before bluntification, while rescuing supported
  high-frequency runs by `freq-run` (default 10 syncmers) or exact spans by
  `freq-span` (default 1k bp). Spectrum-selected dispersed scaffold glue uses
  the same `freq-run` / `freq-span` rescue before any private split. They also
  require other shared syncmer support to appear in a short consecutive run by
  default, and clone rare repeated-copy local syncmer contexts so repeats seed
  ranges but do not glue unrelated copies;
  use `:nomask` or `:nofilter` to disable this or
  `:mask,top=0.001,max-occ=500,freq-run=10,freq-span=1k,sequence-k=191,min-run=3`
  to tune it. Add `:mask,freq-run-aware=false` or
  `:mask,legacy-freq-mask=true` to reproduce legacy node-level frequency
  removal. The
  explicit `sequence-k` filter splits weak shared syncmer topology into
  private per-occurrence segments unless it is supported by an exact repeated
  consecutive-syncmer span of that many bp or by the configured `min-run`
  anchor run. Blunt output pins private copies to the shared syncmer's blunt
  trim coordinates so splitting cannot change post-blunt path spellings. Add
  `:cut-ns` to drop ambiguous N-runs from fetched gap DNA and split emitted
  graph paths at those breaks.
  The compact forms
  `-o gfa:syng:blunt,k=63,s=8,seed=7`, `-o gfa:syng:crush`,
  `-o gfa:syng-local:blunt,k=127,s=16,seed=7:crush`,
  `-o gfa:syng:crush:sort,pipeline=Ygs`, and `-o vcf:syng` are accepted
  as shorthand. Use
  `impg syng2gfa` to dump the whole syng syncmer graph instead.

GFA engine shorthand:
  `-o gfa:pggb`, `-o gfa:seqwish`, `-o gfa:poa`, `-o gfa:syng`, and the
  matching `-o vcf:<engine>` forms are equivalent to
  `-o <format> --gfa-engine <engine>`. Alignment-backed graph builds can also
  name the aligner prefix, e.g. `-o gfa:wfmash:seqwish`,
  `-o gfa:fastga:pggb`, or `-o gfa:sweepga:seqwish`. Add `:crush` to run
  exact path-preserving blunt-graph resolution and default final cleanup, e.g.
  `-o gfa:pggb:crush`, `-o gfa:seqwish:crush`, or `-o gfa:syng:crush`.
  Add `cut-n=<bp>` before the engine, e.g. `-o gfa:cut-n=100:pggb`, to clip
  terminal N-runs of at least that length from extracted query sequences before
  graph construction; internal N-runs and shorter terminal runs are preserved.
  Crush methods include allwave, poa, poasta, abpoa, star-biwfa, sweepga,
  wfmash, hierarchical, chain-povu, top-flubble-sweepga, motif-local; e.g.
  `-o gfa:syng:crush,method=allwave,k-nearest=5,k-farthest=2`.
")]
    Query {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        syng: SyngQueryOpts,

        /// Debug-only: skip boundary realignment and emit raw syncmer-resolution
        /// intervals from syng's query_region. The default syng path runs
        /// BiWFA boundary realignment for base-pair-precise edges (and iterates
        /// under --transitive). Use --syng-raw to inspect the underlying syng
        /// hits without refinement.
        #[arg(help_heading = "Syng input")]
        #[clap(long, default_value_t = false)]
        syng_raw: bool,

        // --- Query-specific ---
        #[clap(flatten)]
        query: QueryOpts,

        #[clap(flatten)]
        region_filter: RegionFilterOpts,

        // --- Output ---
        #[arg(help_heading = "Output options")]
        #[clap(
            short = 'o',
            long,
            value_parser,
            default_value = "auto",
            help = "Output format; see Output formats below"
        )]
        output_format: String,

        /// Prefix for output file (automatically appends the extension based on format; required for 'gbwt' output)
        #[clap(short = 'O', long, value_parser, default_value = None)]
        output_prefix: Option<String>,

        #[clap(flatten)]
        gfa_maf_fasta: GfaMafFastaOpts,

        #[clap(flatten)]
        engine_cli: EngineCliOpts,

        #[clap(flatten)]
        graph_render: GraphRenderOpts,

        #[clap(flatten)]
        graph_report: GraphReportCliOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// Refine loci to maximize the number of samples that span both ends of the region
    Refine {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        syng: SyngQueryOpts,

        // --- Refine-specific ---
        #[clap(flatten)]
        refine: RefineOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// Untangle query sequences against targets: score each query segment by its alignments
    #[command(after_help = "\
impg untangle is the alignment-based analogue of odgi untangle. It cuts every
query sequence into segments, projects each segment onto the target sequences
through the direct alignments of the index (no transitive hops), and reports
the best target intervals of each segment in a BEDPE (default) or PAF file on
stdout.

Segments: -w SIZE cuts fixed windows of SIZE bp from position 0 (the last one
is shorter). -w auto shares the boundaries between homologous positions, as
the node boundaries of odgi untangle: (1) each target is cut at 0, its end, and
every start and end on the target of its alignment records to the queries;
(2) each query is cut at 0, its end, every start and end on the query of its
records to the targets, and the projection onto the query, through the CIGAR
of each such record, of every target cut inside the record. So queries
aligned to the same target position get a boundary at the homologous
position, and query stretches with no record to any target keep only their
own cuts (the record ends around them). Records count if they pass
--min-result-identity and --min-output-length. With -w SIZE, walking from
position 0, a boundary is kept only if it lies at least -m bp after the last
kept one, and a final segment shorter than -m is merged into the previous one.
With -w auto, -m merges by support, on the targets before projecting and then
on the queries: a record start or end counts 1, a projected target cut counts
the support of the target cut; boundaries are taken by decreasing support
(ties: smaller position first) and kept if they lie at least -m bp from every
boundary kept so far, 0 and the sequence end included. So each cluster of
cuts closer than -m keeps its most supported position. --cut-points-output
writes the boundaries, --cut-points-input reads them back as they are, so
several runs (for example one per target) share the same segments.

Names: a -q, -Q, -r or -R name without alignment records is skipped with a
warning if it is in the sequence files (--sequence-files or --sequence-list),
and is an error otherwise. A name list whose names are all skipped is an error.

Target intervals: the records of a segment on one target sequence whose
target-side spans overlap or touch form one target interval, on either strand
(as impg query -d 0 merges BED output); disjoint projections onto the same
target are separate intervals and are ranked separately, as the target
segments of odgi untangle. Records mapping a query onto itself in place are
dropped; other self-alignments count as targets if the query is a target.

Score (Jaccard): matches / (segment length + interval length - matches), with
matches = segment bases aligned as matches (= and M) to the interval, each
segment base and each interval base counted once. Intervals are ranked by
score, then target name, start, end and strand; up to -n are kept and those
below -j are dropped (the rank still counts them, as in odgi untangle).

BEDPE columns: query.name, query.start, query.end, ref.name, ref.start,
ref.end, score (Jaccard), inv (strand of most matched bases), self.cov (1 +
mean depth of the query's alignments to itself over the segment), nth.best
(rank), identity (gap-compressed, over the interval's records), coverage
(fraction of the segment aligned to the interval), matches. The first 10
columns are those of odgi untangle. Output is sorted by query name, segment
start and rank, and does not depend on the number of threads.")]
    Untangle {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        sequence: SequenceOpts,

        #[clap(flatten)]
        syng: SyngQueryOpts,

        // --- Untangle-specific ---
        #[clap(flatten)]
        untangle: UntangleOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// (experimental) Compute pairwise similarity between sequences in a region
    Similarity {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        syng: SyngQueryOpts,

        // --- Query-specific ---
        #[clap(flatten)]
        query: QueryOpts,

        // --- Output ---
        /// Output distances instead of similarities
        #[arg(help_heading = "Output options")]
        #[clap(long, action)]
        distances: bool,

        /// Emit entries for all pairs of groups, including those with zero intersection
        #[arg(help_heading = "Output options")]
        #[clap(long, action, default_value_t = false)]
        all: bool,

        /// The part of each path name before this delimiter is a group identifier
        #[arg(help_heading = "Output options")]
        #[clap(long, value_parser)]
        delim: Option<char>,

        /// Consider the N-th occurrence of the delimiter (1-indexed, default: 1)
        #[arg(help_heading = "Output options")]
        #[clap(long, value_parser, default_value_t = 1)]
        delim_pos: u16,

        #[clap(flatten)]
        gfa_maf_fasta: GfaMafFastaOpts,

        #[clap(flatten)]
        engine_cli: EngineCliOpts,

        /// Use MinHash sketching instead of POA-based MSA (much faster, approximate).
        #[arg(help_heading = "Fast mode options")]
        #[clap(long, action, conflicts_with = "engine_raw")]
        fast: bool,

        /// K-mer size for --fast (default: 15)
        #[arg(help_heading = "Fast mode options")]
        #[clap(long = "fast-kmer-size", value_parser, default_value_t = 15)]
        fast_kmer_size: usize,

        /// Sketch size cap for --fast (adaptive down from this based on median region length; default: 1000)
        #[arg(help_heading = "Fast mode options")]
        #[clap(long = "fast-sketch-size", value_parser, default_value_t = 1000)]
        fast_sketch_size: usize,

        // --- PCA ---
        /// Perform PCA/MDS dimensionality reduction on the distance matrix
        #[arg(help_heading = "PCA options")]
        #[clap(long, action)]
        pca: bool,

        /// Number of PCA components to output (default: 2)
        #[arg(help_heading = "PCA options")]
        #[clap(long, value_parser, requires = "pca", default_value_t = 2)]
        pca_components: usize,

        /// Number of previous regions to use for adaptive polarization (0 to disable)
        #[arg(help_heading = "PCA options")]
        #[clap(
            long,
            value_parser,
            requires = "pca",
            conflicts_with = "polarize_guide_samples",
            default_value_t = 3
        )]
        polarize_n_prev: usize,

        /// Comma-separated names of the samples to use for adaptive polarization
        #[arg(help_heading = "PCA options")]
        #[clap(
            long,
            value_parser,
            conflicts_with = "polarize_n_prev",
            value_delimiter = ','
        )]
        polarize_guide_samples: Option<Vec<String>>,

        /// Similarity measure to use for PCA distance matrix ("jaccard", "cosine", or "dice")
        #[arg(help_heading = "PCA options")]
        #[clap(long, value_parser, requires = "pca", default_value = "jaccard")]
        pca_measure: String,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// (experimental) Genotype a locus from graph-derived sample evidence
    #[command(alias = "gt")]
    Genotype {
        #[command(subcommand)]
        command: GenotypeCommand,
    },

    /// (experimental) Project graph alignments into typed GFA genotype evidence
    #[command(alias = "projection")]
    /// Recruit reads of each region as COSIGT: aligned to it, or unmapped with a k-mer of its sequences absent from the reference
    Recruit {
        /// Read alignments (BAM or CRAM, indexed)
        #[clap(short = 'a', long, value_parser)]
        alignment: String,

        /// Reference FASTA of the alignments (also the source of k-mers to exclude)
        #[clap(short = 'r', long, value_parser)]
        reference: String,

        /// BED of the regions: chrom, start, end, region name
        #[clap(short = 'b', long, value_parser)]
        regions: String,

        /// TSV: region name, FASTA of the region's sequences
        #[clap(short = 's', long, value_parser)]
        sequences: String,

        /// Output directory: NAME.mapped.fa.gz and NAME.unmapped.fa.gz per region
        #[clap(short = 'O', long, value_parser)]
        out_dir: String,

        /// k-mer length
        #[clap(short = 'k', long, default_value_t = 31)]
        kmer: usize,

        /// Region k-mers an unmapped read (or pair) needs to be kept
        #[clap(short = 'n', long, default_value_t = 1)]
        min_matches: usize,

        #[clap(flatten)]
        common: CommonOpts,
    },
    Project {
        /// GFA graph whose S-line segment names appear in the GAF path walks
        #[clap(long = "gfa", alias = "graph", value_parser)]
        gfa: String,

        /// GAF alignments with path fields like >segA<segB over GFA segment names
        #[clap(long, value_parser)]
        gaf: String,

        /// Output format: proj (projection bundle), pack-tsv, gafpack or gafpack-column (as gafpack -c)
        #[clap(short = 'o', long, value_parser, default_value = "proj")]
        output_format: String,

        /// Output projection directory or file (`-` = stdout for gafpack formats)
        #[clap(short = 'O', long, value_parser)]
        output: String,

        /// Optional read-contribution table path for -o pack-tsv output; proj bundles always include one
        #[clap(long = "read-contributions", value_parser)]
        read_contributions: Option<String>,

        /// How GFA S-line names map to integer pack feature IDs
        #[clap(long = "graph-feature-id-mode", value_enum, default_value_t = genotype::GraphFeatureIdMode::Auto)]
        graph_feature_id_mode: genotype::GraphFeatureIdMode,

        /// Contribution model declared for graph-node evidence
        #[clap(long = "graph-contribution-model", value_enum, default_value_t = genotype::GraphContributionModel::Raw)]
        graph_contribution_model: genotype::GraphContributionModel,

        /// Also write each node's aligned bases with every GAF record divided by the number of records with its query
        /// name, start and end (gafpack --weight-queries); genotyping then uses them. Needs --graph-contribution-model length-normalized
        #[clap(long = "weight-queries", action)]
        weight_queries: bool,

        /// gafpack outputs: divide each node's bases by its length (gafpack --len-scale)
        #[clap(long = "len-scale", action)]
        len_scale: bool,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// (experimental) Genotype from a syncmer panel in three steps: partition the panel, map each
    /// sample onto it, then call a diplotype per locus. The subcommand descriptions are internal
    /// working notes. Needs a syng panel and is not ready for third-party use.
    #[command(name = "infer", alias = "genome-infer")]
    GenomeInfer {
        #[command(subcommand)]
        command: impg::commands::genome_infer::Command,
    },

    /// (experimental) Infer allele calls across ranges or partitions from graph-derived evidence
    /// (the graph-evidence path; the syncmer-panel pipeline is `impg infer`)
    #[command(name = "genotype-infer")]
    Infer {
        /// Syng index prefix or .1khash/.1gbwt/.spos/.pstep/.names/.meta path
        #[clap(
            short = 'a',
            long,
            value_parser,
            required_unless_present = "render_bundle"
        )]
        index: Option<String>,

        /// Render bundle directory produced by `impg render --engine syng-native`
        #[clap(long = "render-bundle", value_parser, conflicts_with = "index")]
        render_bundle: Option<String>,

        /// Sample support vector produced by `impg map -o pack`
        #[clap(short = 'p', long, value_parser)]
        pack: Option<String>,

        /// Sample projection bundle produced by `impg map -o proj`
        #[clap(long, value_parser, conflicts_with = "pack")]
        proj: Option<String>,

        /// Per-read GAF syncmer walks produced by `impg map -o gaf`
        #[clap(long, value_parser)]
        gaf: Option<String>,

        /// Type exactly one target range, in the format `seq_name:start-end`
        #[clap(short = 'r', long, value_parser, conflicts_with_all = ["target_bed", "partitions"])]
        target_range: Option<String>,

        /// BED-like target ranges to type independently
        #[clap(long, alias = "regions", value_parser, conflicts_with_all = ["target_range", "partitions"])]
        target_bed: Option<String>,

        /// BED-like partitions from `impg partition`; each partition is typed on all rows of its first row's haplotype (PanSN sample#haplotype), rows within -d merged per sequence
        #[clap(long, value_parser, conflicts_with_all = ["target_range", "target_bed"])]
        partitions: Option<String>,

        /// Window size for internal partition discovery when no target input is provided
        #[clap(short = 'w', long, value_parser, default_value_t = 1_000_000)]
        window_size: usize,

        /// Required for internal partition discovery. Merge query-gathered ranges separated by at most this many bp
        /// (accepts k/m/g suffixes, e.g. 50k or 1m)
        #[clap(short = 'd', long, value_parser = parse_merge_distance)]
        merge_distance: Option<i32>,

        /// Path to sequence names used to seed internal partition discovery
        #[clap(long, value_parser)]
        starting_sequences_file: Option<String>,

        /// Selection mode for internal partition discovery
        #[clap(long, value_parser, default_value = "longest")]
        selection_mode: String,

        /// Minimum region size for missing regions during internal partition discovery
        #[clap(long, value_parser, default_value_t = 3000)]
        min_missing_size: i32,

        /// Minimum distance from sequence start/end during internal partition discovery
        #[clap(long, value_parser, default_value_t = 3000)]
        min_boundary_distance: i32,

        /// Boundary padding in bp for syng queries during internal partition discovery
        #[clap(long, value_parser, default_value_t = 120)]
        partition_syng_padding: u64,

        /// Minimum anchor count for syng chains during internal partition discovery
        #[clap(long, value_parser, default_value_t = 0)]
        partition_syng_min_chain_anchors: usize,

        /// Minimum query-span fraction for syng chains during internal partition discovery
        #[clap(long, value_parser, default_value_t = 0.0)]
        partition_syng_min_chain_fraction: f64,

        /// Disable post-partition singleton sliver rehoming during internal partition discovery
        #[clap(long, action)]
        no_rehome_singletons: bool,

        /// Scoring method
        #[clap(long, value_parser, default_value = "cos")]
        score: String,

        /// Candidate extraction mode
        #[clap(long, value_enum, default_value_t = genotype::CandidateMode::Spanning)]
        candidate_mode: genotype::CandidateMode,

        /// Ploidy for genotype combinations
        #[clap(long, value_parser, default_value_t = 2)]
        ploidy: usize,

        /// Number of genotype combinations to emit per target
        #[clap(long, value_parser, default_value_t = 1)]
        top_n: usize,

        /// Keep only the best N single-haplotype candidates before combination search (0 = keep all)
        #[clap(long, value_parser, default_value_t = 200)]
        candidate_top_k: usize,

        /// Maximum haplotype combinations to score per target
        #[clap(long, value_parser, default_value_t = 1_000_000)]
        max_combinations: u64,

        /// Target-side padding in bp for syng candidate discovery during local typing
        #[clap(long, value_parser, default_value_t = 0)]
        syng_padding: u64,

        /// Source-side extension in bp for syng candidate discovery during local typing
        #[clap(long, value_parser, default_value_t = 0)]
        syng_extension: u64,

        /// Minimum shared syncmer anchors required for a candidate
        #[clap(long, value_parser, default_value_t = 2)]
        min_anchors: usize,

        /// For spanning mode, minimum fraction of the requested reference range covered by shared anchors
        #[clap(long, value_parser, default_value_t = 0.3)]
        min_span_fraction: f64,

        /// Minimum shared syncmer anchors of a candidate as a fraction of the best-anchored candidate of the region (0 = no minimum)
        #[clap(long, value_parser, default_value_t = 0.02)]
        min_anchor_ratio: f64,

        /// Keep in the cosine the candidate nodes that the panel also carries outside the candidates (default: left out, as their reads come from every copy in the genome)
        #[clap(long, action)]
        keep_shared_nodes: bool,

        /// Syncmer node weight in the cosine: sqrt-idf favours syncmers that few candidates carry
        #[clap(long = "node-weight", value_enum, default_value_t = genotype::GraphNodeWeight::SqrtIdf)]
        node_weight: genotype::GraphNodeWeight,

        /// Score syncmer nodes only, without adjacent syncmer pairs (edges) of the --gaf read walks
        #[clap(long, action)]
        no_edge_features: bool,

        /// Output file path (default: stdout; .zst/.zstd enables zstd compression)
        #[clap(short = 'O', long, value_parser)]
        output: Option<String>,

        /// Stitch local calls into phased mosaic paths
        #[clap(long, value_enum, default_value_t = infer::StitchMode::None)]
        stitch: infer::StitchMode,

        /// Split each target into fixed-size phase blocks before stitching (0 disables)
        #[clap(long, value_parser, default_value_t = 0)]
        phase_block_size: usize,

        /// Number of partial mosaics retained during beam stitching
        #[clap(long, value_parser, default_value_t = 200)]
        stitch_beam: usize,

        /// Cost of switching panel haplotypes in the stitched mosaic
        #[clap(long, value_parser, default_value_t = 20.0)]
        switch_penalty: f64,

        /// Maximum same-path adjacency gap before marking a stitch uncertain
        #[clap(long, value_parser, default_value_t = 1000)]
        stitch_gap: u64,

        /// Weight for read-walk evidence when scoring stitched phase transitions
        #[clap(long, value_parser, default_value_t = 1.0)]
        read_link_weight: f64,

        /// Minimum read syncmer anchors a candidate must share before it contributes read-link evidence
        #[clap(long, value_parser, default_value_t = 2)]
        min_read_link_anchors: usize,

        /// After a mismatch between a read walk and a candidate walk, the skipped syncmer nodes on each walk must start within this many bp (what one sequencing error removes) before the two line up again; a read that diverges further inside the overlap comes from another copy and is no evidence for that candidate [default: one syncmer length of the index, 63 bp for k=8, w=55]
        #[clap(long, value_parser)]
        read_resync_bp: Option<u64>,

        /// Reject uncertain FASTA/GFA sequence joins instead of labeling or padding them
        #[clap(long, action)]
        strict_stitch: bool,

        /// Write stitched mosaic segments as TSV
        #[clap(long, value_parser)]
        emit_mosaic: Option<String>,

        /// Write inferred haplotype sequences as FASTA; requires --sequence-files or --sequence-list
        #[clap(long, value_parser)]
        emit_fasta: Option<String>,

        /// Write inferred haplotype paths as GFA; requires --sequence-files or --sequence-list
        #[clap(long, value_parser)]
        emit_gfa: Option<String>,

        #[clap(flatten)]
        sequence: SequenceOpts,

        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Print alignment statistics
    Stats {
        // --- Input ---
        #[clap(flatten)]
        alignment: AlignmentOpts,

        #[clap(flatten)]
        sequence: SequenceOpts,

        // --- Stats-specific ---
        /// List sequence names and lengths (skip overlap statistics)
        #[clap(long)]
        list_sequences: bool,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Compute pangenome coverage depth: how many samples have a homolog at each position.
    ///
    /// Modes:
    ///   (default)     Whole-pangenome depth, each base reported in one row
    ///   --ref SAMPLE  Ref-anchored: prioritize SAMPLE as coordinate-system anchor
    ///   --ref + --ref-only  Ref-only: output only the ref sample's anchored regions
    ///   -r / -b       Region query: depth for specific genomic regions
    ///
    /// Add-on:
    ///   --stats       Produce summary statistics and per-depth BED files
    #[command(group(clap::ArgGroup::new("depth_region").args(["target_range", "target_bed"])))]
    Depth {
        #[clap(flatten)]
        alignment: AlignmentOpts,

        // Required with a SYNG index, for the realignment of homolog edges, and
        // for --use-BFS on .1aln/.tpa
        #[clap(flatten)]
        sequence: SequenceOpts,

        #[clap(flatten)]
        syng: SyngQueryOpts,

        /// Enable transitive queries (with Breadth-First Search)
        #[arg(help_heading = "Transitive queries")]
        #[clap(short = 'x', long, action, conflicts_with = "transitive_dfs")]
        transitive: bool,

        #[clap(flatten)]
        transitive_opts: TransitiveOpts,

        /// Text file listing FAI files (one per line): their sequences absent from
        /// the alignments are reported with depth 1
        #[arg(help_heading = "Sequence input")]
        #[clap(long, value_parser, conflicts_with = "depth_region")]
        fai_list: Option<String>,

        /// Ref-anchored mode: anchor this sample's sequences first, so that every
        /// region it covers is reported in its coordinates. All sequences are still
        /// output unless --ref-only is also given
        #[arg(help_heading = "Mode selection")]
        #[clap(long = "ref", value_parser, conflicts_with = "depth_region")]
        ref_sample: Option<String>,

        /// Ref-only mode: output only the regions anchored on the --ref sample
        #[arg(help_heading = "Mode selection")]
        #[clap(long, action, requires = "ref_sample")]
        ref_only: bool,

        /// Exclude sequences shorter than this, as anchors and as homologs.
        /// Accepts k/m/g suffixes (e.g., 1M, 500k)
        #[arg(help_heading = "Sequence filtering")]
        #[clap(long, value_parser = parse_size, default_value = "0", conflicts_with = "depth_region")]
        min_seq_length: u64,

        /// Region mode: merge adjacent windows with the same depth
        #[arg(help_heading = "Output options")]
        #[clap(long, action, requires = "depth_region")]
        merge_adjacent: bool,

        /// Use CIGAR-precise queries (and BFS with -x): slower, base-level precision.
        /// By default, raw alignment extents are projected by linear interpolation
        #[arg(help_heading = "Performance")]
        #[clap(long = "use-BFS", action)]
        use_bfs: bool,

        /// Separator for PanSN sequence names (the sample is the text before the first one)
        #[arg(help_heading = "Output options")]
        #[clap(long, value_parser, default_value = "#")]
        separator: String,

        /// Prefix for output files (TSV to stdout if not given; --stats defaults to "depth_stats")
        #[arg(help_heading = "Output options")]
        #[clap(short = 'O', long, value_parser)]
        output_prefix: Option<String>,

        /// Split output intervals at multiples of this window size (bp)
        #[arg(help_heading = "Output options")]
        #[clap(long, value_parser, conflicts_with = "depth_region")]
        window_size: Option<i64>,

        /// Region mode: comma-separated list of samples to report
        #[arg(help_heading = "Sample filtering")]
        #[clap(
            long,
            value_parser,
            value_delimiter = ',',
            conflicts_with = "samples_file",
            requires = "depth_region"
        )]
        samples: Option<Vec<String>>,

        /// Region mode: file listing samples to report (one per line)
        #[arg(help_heading = "Sample filtering")]
        #[clap(
            long,
            value_parser,
            conflicts_with = "samples",
            requires = "depth_region"
        )]
        samples_file: Option<String>,

        /// Add-on: write a depth summary ({prefix}.summary.txt, also printed) and
        /// one BED file per depth ({prefix}.depth{N}.bed)
        #[arg(help_heading = "Statistics add-on")]
        #[clap(long, action, conflicts_with = "depth_region")]
        stats: bool,

        /// Add-on: write one BED file with the samples of each interval
        /// ({prefix}.combined.bed) instead of the per-depth BED files
        #[arg(help_heading = "Statistics add-on")]
        #[clap(long, action, requires = "stats")]
        combined_output: bool,

        /// Merge adjacent intervals whose depths stay within this fraction:
        /// (max_depth - min_depth) / max_depth <= tolerance; the merged interval has
        /// the max depth and the union of samples. 0 disables merging
        #[arg(help_heading = "Output options")]
        #[clap(
            long,
            value_parser,
            default_value = "0.05",
            conflicts_with = "depth_region"
        )]
        merge_tolerance: f64,

        /// Region mode: target range in the format `seq_name:start-end`
        #[arg(help_heading = "Mode selection")]
        #[clap(short = 'r', long, value_parser, conflicts_with = "target_bed")]
        target_range: Option<String>,

        /// Region mode: BED file of target regions
        #[arg(help_heading = "Mode selection")]
        #[clap(short = 'b', long, value_parser, conflicts_with = "target_range")]
        target_bed: Option<String>,

        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Build a pangenome graph from FASTA sequences using sweepga+seqwish
    Graph {
        // --- Input ---
        #[clap(flatten)]
        fasta_input: SequenceOpts,

        /// Input PAF file (skip alignment step if provided)
        #[clap(short = 'a', long, value_parser)]
        paf_file: Option<String>,

        // --- Output ---
        /// Output GFA file path (use "-" for stdout)
        #[clap(short = 'g', long, value_parser, default_value = "-")]
        output: String,

        /// Partitioned mode (`--gfa-engine ENGINE:WINDOW`): merge ranges
        /// separated by at most this many bp before partition assignment, as
        /// `impg partition -d` (accepts k/m/g suffixes). Required with a window.
        /// Use 0 for only overlapping/touching ranges, or --no-merge.
        #[arg(help_heading = "Filtering and merging")]
        #[clap(short = 'd', long, value_parser = parse_merge_distance, conflicts_with = "no_merge")]
        merge_distance: Option<i32>,

        /// Partitioned mode: explicitly disable merging before partition assignment
        #[arg(help_heading = "Filtering and merging")]
        #[clap(long, action, conflicts_with = "merge_distance")]
        no_merge: bool,

        #[clap(flatten)]
        engine_cli: EngineCliOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Collapse path-local repeat-unit self-loop runs in a blunt GFA
    NormalizeSelfLoops {
        /// Input blunt GFA path, or '-' for stdin
        #[clap(short = 'g', long, value_parser)]
        gfa: String,

        /// Output normalized GFA path, or '-' for stdout
        #[clap(short = 'o', long, value_parser, default_value = "-")]
        output: String,

        /// Maximum self-loop segment length to normalize; 0 means unlimited
        #[clap(long, value_parser = parse_usize_size, default_value = "0")]
        max_unit_len: usize,

        /// Optional JSON report path for normalization counts
        #[clap(long, value_parser)]
        report: Option<String>,
    },

    /// (experimental) Resolve bounded bubbles in an existing blunt GFA
    Crush {
        /// Input blunt GFA path, or '-' for stdin
        #[clap(short = 'g', long, value_parser)]
        gfa: String,

        /// Output GFA path, or '-' for stdout
        #[clap(short = 'o', long, value_parser, default_value = "-")]
        output: String,

        /// Maximum frontier replacement rounds
        #[clap(
            long,
            alias = "iterations",
            alias = "max-rounds",
            value_parser = parse_round_count,
            default_value = "1"
        )]
        max_iterations: usize,

        /// Maximum root-path span in bp for a candidate bubble; 0 disables this guard
        #[clap(long, alias = "max-bubble-span", value_parser = parse_usize_size, default_value = "0")]
        max_span: usize,

        /// Maximum traversal length for direct single-bubble candidates; iterative multi-bubble reports this as a diagnostic only
        #[clap(long, alias = "max-traversal-length", value_parser = parse_usize_size, default_value = "10k")]
        max_traversal_len: usize,

        /// Minimum longest-traversal length for a candidate; useful for large-first passes
        #[clap(long, alias = "min-traversal-length", alias = "min-max-traversal-len", value_parser = parse_usize_size, default_value = "0")]
        min_traversal_len: usize,

        /// Maximum median traversal length for direct single-bubble candidates; iterative multi-bubble reports this as a diagnostic only
        #[clap(long, alias = "max-median-traversal-length", value_parser = parse_usize_size, default_value = "1k")]
        max_median_traversal_len: usize,

        /// Maximum total sequence across all traversals for direct single-bubble candidates; iterative multi-bubble reports this as a diagnostic only
        #[clap(long, alias = "max-total-seq", value_parser = parse_usize_size, default_value = "1m")]
        max_total_sequence: usize,

        /// Maximum number of path-supported traversals through one direct candidate
        #[clap(long, value_parser = parse_usize_size, default_value = "10k")]
        max_traversals: usize,

        /// Median traversal-length upper bound (exclusive) for auto-mode sPOA routing; 0 disables
        #[clap(long, alias = "small-spoa-max-len", value_parser = parse_usize_size, default_value = "1k")]
        auto_spoa_max_traversal_len: usize,

        /// Median traversal-length upper bound (exclusive) for auto-mode POASTA routing; bubbles at or above this go to sweepga. 0 disables
        #[clap(long, alias = "auto-poasta-max-len", value_parser = parse_usize_size, default_value = "10k")]
        auto_poasta_max_traversal_len: usize,

        /// Legacy auto-routing knob retained for CLI compatibility
        #[clap(long, alias = "auto-allwave-max-total-seq", value_parser = parse_usize_size, default_value = "200k")]
        auto_allwave_max_total_sequence: usize,

        /// Legacy auto-routing knob retained for CLI compatibility
        #[clap(long, alias = "auto-allwave-max-travs", value_parser = parse_usize_size, default_value = "128")]
        auto_allwave_max_traversals: usize,

        /// Small-tangle polish rounds after pairwise induction; use until-done to exhaust
        #[clap(long, alias = "polish-iterations", value_parser = parse_round_count, default_value = "until-done")]
        polish_rounds: usize,

        /// Polish method after pairwise induction: poa, poasta, or smooth
        #[clap(long, value_parser, default_value = "poa")]
        polish_method: String,

        /// Maximum traversal length for the small-tangle polish pass
        #[clap(long, alias = "polish-max-traversal-length", value_parser = parse_usize_size, default_value = "10k")]
        polish_max_traversal_len: usize,

        /// Maximum median traversal length for the small-tangle polish pass
        #[clap(long, alias = "polish-max-median-traversal-length", value_parser = parse_usize_size, default_value = "1k")]
        polish_max_median_traversal_len: usize,

        /// Maximum total sequence across all traversals in one polish candidate
        #[clap(long, alias = "polish-max-total-seq", value_parser = parse_usize_size, default_value = "1m")]
        polish_max_total_sequence: usize,

        /// Maximum number of path-supported traversals through one polish candidate
        #[clap(long, value_parser = parse_usize_size, default_value = "10k")]
        polish_max_traversals: usize,

        /// Resolver method: auto, allwave, poa, poasta, abpoa, star-biwfa, sweepga, wfmash, hierarchical, chain-greedy, chain-povu, top-flubble-sweepga, iterative-multi-level/multi-bubble, coverage-multi-bubble, or motif-local
        #[clap(long, value_parser, default_value = "auto")]
        method: String,

        /// abPOA executable for --method abpoa
        #[clap(
            long = "abpoa-bin",
            alias = "abpoa-path",
            value_parser,
            default_value = "abpoa"
        )]
        abpoa_bin: String,

        /// POA/SPOA/POASTA scoring as match,mismatch,gap_open1,gap_extend1,gap_open2,gap_extend2
        #[clap(long = "poa-scoring", value_parser, default_value = "1,4,6,2,26,1")]
        poa_scoring: String,

        /// Pair-sampling nearest-neighbor count for allwave/sweepga crush
        #[clap(long, value_parser = parse_usize_size, default_value = "3")]
        k_nearest: usize,

        /// Pair-sampling farthest-neighbor count for allwave/sweepga crush
        #[clap(long, value_parser = parse_usize_size, default_value = "1")]
        k_farthest: usize,

        /// Independent tree-sampling passes to union for allwave/sweepga crush
        #[clap(long = "pair-trees", alias = "k-trees", value_parser = parse_usize_size, default_value = "1")]
        pair_tree_count: usize,

        /// Deterministic random pair fraction for allwave/sweepga crush
        #[clap(long, value_parser, default_value = "0.01")]
        random_fraction: f64,

        /// Mash k-mer size for allwave/sweepga pair selection
        #[clap(long, value_parser = parse_usize_size, default_value = "15")]
        mash_k: usize,

        /// Legacy adaptive base for local replacement seqwish min-match; exact-run filtering defaults off unless --min-match-length opts in
        #[clap(
            long = "seqwish-k",
            alias = "seqwish-min-match-len",
            alias = "replacement-seqwish-k",
            value_parser = parse_usize_size,
            default_value = "311"
        )]
        replacement_seqwish_min_match_len: usize,

        /// Local replacement exact-run floor: off, adaptive, 0/1, or a fixed bp length
        #[clap(
            long = "min-match-length",
            alias = "min-match-len",
            alias = "local-min-match-length",
            default_value = "off"
        )]
        replacement_min_match_length: String,

        /// Minimum pairwise mapping length kept before replacement seqwish induction; 0 follows the effective min-match length
        #[clap(
            long = "replacement-min-map-length",
            alias = "replacement-min-map-len",
            alias = "min-map-length",
            value_parser = parse_usize_size,
            default_value = "0"
        )]
        replacement_min_map_length: usize,

        /// Minimum pairwise mapping identity kept before replacement seqwish induction; 0 disables
        #[clap(
            long = "replacement-min-identity",
            alias = "min-identity",
            value_parser,
            default_value = "0.0"
        )]
        replacement_min_identity: f64,

        /// Plane-sweep mapping filter before replacement seqwish induction; accepts 1:1, 1-many, one-to-many, many:many
        #[clap(long, value_parser, default_value = "1:1")]
        replacement_num_mappings: String,

        /// Scaffold-chain filter before replacement seqwish induction; accepts 1:1, 1-many, one-to-many, many:many
        #[clap(long, value_parser, default_value = "1:1")]
        replacement_scaffold_filter: String,

        /// SweepGA aligner backend for --method sweepga: fastga or wfmash
        #[clap(long, value_parser, default_value = "fastga")]
        sweepga_aligner: String,

        /// SweepGA/FastGA k-mer frequency for --method sweepga; 0 auto-scales for bubble-local repeats
        #[clap(long, value_parser = parse_usize_size, default_value = "0")]
        sweepga_kmer_frequency: usize,

        /// SweepGA minimum alignment length for --method sweepga
        #[clap(long, value_parser = parse_usize_size, default_value = "0")]
        sweepga_min_aln_length: usize,

        /// SweepGA wfmash percent identity for --method sweepga
        #[clap(long, value_parser)]
        sweepga_map_pct_identity: Option<String>,

        /// Maximum selected/produced pair alignments for diagnostics; iterative multi-bubble does not skip candidates on this limit
        #[clap(long, value_parser = parse_usize_size, default_value = "10k")]
        max_pair_alignments: usize,

        /// Maximum estimated PAF bytes for diagnostics; iterative multi-bubble does not skip candidates on this limit
        #[clap(long, value_parser = parse_usize_size, default_value = "67108864")]
        max_replacement_paf_bytes: usize,

        /// Skip SweepGA post-alignment filtering for --method sweepga
        #[clap(
            long,
            value_parser = clap::value_parser!(bool),
            default_value_t = false,
            default_missing_value = "true",
            num_args = 0..=1
        )]
        sweepga_no_filter: bool,

        /// Deprecated for crush: SweepGA replacement induction always uses one all-vs-all self-alignment batch
        #[clap(
            long,
            value_parser = clap::value_parser!(bool),
            default_value_t = false,
            default_missing_value = "true",
            num_args = 0..=1
        )]
        sweepga_sparse_pairs: bool,

        /// Bubble-flanking context in bp added on each side of the bubble interior when feeding the replacement aligner; 0 disables. Clipped from the aligner output before integration. See docs/crush-wider-context-bubbles.md
        #[clap(
            long = "replacement-flank-bp",
            alias = "flank-bp",
            alias = "flank",
            value_parser = parse_usize_size,
            default_value = "0"
        )]
        replacement_flank_bp: usize,

        /// Target root-path span for --method chain-greedy chain blocks
        #[clap(
            long = "chain-target-bp",
            alias = "chain-target-len",
            alias = "chain-target-size",
            alias = "target-chain-bp",
            alias = "chain-size",
            alias = "chain-bp",
            value_parser = parse_usize_size,
            default_value = "10k"
        )]
        chain_greedy_target_bp: usize,

        /// Candidate source set for --method iterative-multi-level: largest, parent, sibling, sliding, outward, motif, or combined
        #[clap(
            long = "window-mode",
            alias = "multi-level-window-mode",
            alias = "multi-bubble-window-mode",
            value_parser,
            default_value = "combined"
        )]
        multi_level_window_mode: String,

        /// Maximum paths supporting a sparse motif-local offshoot core
        #[clap(long = "motif-max-sparse-paths", value_parser = parse_usize_size, default_value = "5")]
        motif_max_sparse_paths: usize,

        /// Minimum paths supporting motif-local anchor flanks; 0 auto-scales to path count
        #[clap(long = "motif-min-flank-paths", value_parser = parse_usize_size, default_value = "0")]
        motif_min_flank_paths: usize,

        /// Minimum graph-order jump for motif-local sparse offshoot discovery
        #[clap(long = "motif-min-order-jump", value_parser = parse_usize_size, default_value = "1k")]
        motif_min_order_jump: usize,

        /// Maximum bp length for one motif-local anchor-pair window
        #[clap(long = "motif-max-window-bp", value_parser = parse_usize_size, default_value = "10k")]
        motif_max_window_bp: usize,

        /// Maximum root-path span for generated iterative-multi-level windows; 0 reuses --chain-target-bp
        #[clap(long = "window-target-bp", alias = "multi-level-window-target-bp", value_parser = parse_usize_size, default_value = "0")]
        multi_level_window_target_bp: usize,

        /// Maximum discovered flubble sites to merge into one iterative-multi-level window
        #[clap(
            long = "max-window-sites",
            alias = "multi-level-max-window-sites",
            alias = "wide-window-sites",
            alias = "multi-bubble-window-sites",
            alias = "max-multi-bubble-window-sites",
            value_parser = parse_usize_size,
            default_value = "8"
        )]
        multi_level_max_window_sites: usize,

        /// Maximum generated iterative-multi-level candidates to build per round; 0 disables
        #[clap(long = "candidate-limit", alias = "window-candidate-limit", value_parser = parse_usize_size, default_value = "192")]
        multi_level_candidate_limit: usize,

        /// Report iterative multi-level/outward candidate admission and exit without building replacements
        #[clap(
            long = "admission-only",
            alias = "admit-only",
            alias = "dry-run",
            alias = "outward-dry-run",
            value_parser = clap::value_parser!(bool),
            default_value_t = false,
            default_missing_value = "true",
            num_args = 0..=1
        )]
        multi_level_admission_only: bool,

        /// Maximum estimated transitive-closure cells for outward residual diagnostics; 0 disables the warning
        #[clap(long = "max-transclosure-cells", alias = "build-max-transclosure-cells", value_parser = parse_usize_size, default_value = "0")]
        multi_level_max_transclosure_cells: usize,

        /// Maximum estimated POASTA cells for outward residual diagnostics; 0 disables the warning
        #[clap(long = "max-poasta-cells", alias = "build-max-poasta-cells", value_parser = parse_usize_size, default_value = "0")]
        multi_level_max_poasta_cells: usize,

        /// Minimum positive local objective score required for iterative-multi-level candidate acceptance
        #[clap(long = "min-objective-delta", value_parser, default_value = "1")]
        multi_level_min_objective_delta: i128,

        /// Objective for iterative multi-bubble candidate acceptance: size or coverage
        #[clap(
            long = "objective",
            alias = "window-objective",
            value_parser,
            default_value = "size"
        )]
        multi_level_objective: String,

        /// Avoid tiny high-frequency low-complexity anchors as multi-bubble window boundaries
        #[clap(
            long = "repeat-aware-boundaries",
            alias = "repeat-aware",
            value_parser = clap::value_parser!(bool),
            default_value_t = false,
            default_missing_value = "true",
            num_args = 0..=1
        )]
        multi_level_repeat_aware_boundaries: bool,

        /// Skip the final Ygs sort (the :crush pipeline stage sorts too;
        /// --admission-only never sorts)
        #[clap(long)]
        no_sort: bool,

        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Call VCF variants from an existing GFA using POVU
    #[command(alias = "gfa-to-vcf", alias = "povu")]
    Gfa2vcf {
        /// Input GFA path, or '-' for stdin
        #[clap(short = 'g', long, value_parser)]
        gfa: String,

        /// Output VCF path, or '-' for stdout
        #[clap(short = 'o', long, value_parser, default_value = "-")]
        output: String,

        /// Reference path/name hint for POVU. May be repeated; if omitted,
        /// POVU uses its default reference selection.
        #[clap(short = 'r', long = "reference-name", alias = "ref", value_parser)]
        reference_names: Vec<String>,

        /// Treat all-N path stretches (assembly gaps) as missing data, not as variants
        #[clap(long)]
        n_gaps_as_missing: bool,

        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Describe GFA topology, layout stress, repeats, and optional POVU flubbles
    #[command(alias = "describe-graph", alias = "describe-gfa")]
    GraphReport {
        /// Input GFA path, or '-' for stdin
        #[clap(short = 'g', long, value_parser)]
        gfa: String,

        /// Output report path, or '-' for stdout
        #[clap(short = 'o', long, value_parser, default_value = "-")]
        output: String,

        /// Report format: markdown, json, or tsv
        #[clap(long, value_parser = parse_graph_report_format, default_value = "markdown")]
        format: String,

        /// Number of long links, path jumps, depth runs, and POVU sites to list
        #[clap(long, value_parser, default_value_t = 10)]
        top: usize,

        /// Include POVU flubble/site decomposition
        #[clap(long, action)]
        povu: bool,

        /// Write a GFA copy with diagnostic POVU flubble traversal P-lines
        #[clap(
            long = "flubble-path-gfa",
            alias = "povu-flubble-path-gfa",
            value_parser
        )]
        flubble_path_gfa: Option<String>,

        /// Traversals to write with --flubble-path-gfa: dominant or per-path
        #[clap(long, value_parser = parse_flubble_path_embedding_mode, default_value = "dominant")]
        flubble_path_mode: impg::graph_report::FlubblePathEmbeddingMode,

        /// Reference path/name hint for POVU. May be repeated.
        #[clap(short = 'r', long = "reference-name", alias = "ref", value_parser)]
        reference_names: Vec<String>,

        #[clap(flatten)]
        common: CommonOpts,
    },

    /// (experimental) Render a syng-backed source-coordinate region into a GBZ-style bundle
    Render {
        /// Syng index prefix or .1khash/.1gbwt/.spos/.pstep/.names/.meta path
        #[clap(short = 'a', long, value_parser)]
        index: String,

        /// Source coordinate range to render, in the format `seq_name:start-end`
        #[clap(short = 'r', long, value_parser)]
        target_range: String,

        /// Output render bundle directory
        #[clap(short = 'O', long, value_parser)]
        output: String,

        /// Render engine. `syng` defaults to `syng:blunt`; use `syng:raw` to keep native overlaps
        #[clap(long, value_parser, default_value = "syng")]
        engine: String,

        /// Boundary padding in bp for syng candidate discovery
        #[clap(long, value_parser, default_value_t = 120)]
        syng_padding: u64,

        /// Source-side extension in bp for syng candidate discovery
        #[clap(long, value_parser, default_value_t = 0)]
        syng_extension: u64,

        /// Do not emit an explicit GFA view of the rendered syng region
        #[clap(long, action)]
        no_gfa: bool,

        /// Write into an existing output directory
        #[clap(long, action)]
        keep_existing: bool,

        #[clap(flatten)]
        sequence: SequenceOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Generate alignment pairs with sparsification strategies
    Align {
        // --- Input ---
        #[clap(flatten)]
        fasta_input: SequenceOpts,

        // --- Output ---
        /// Output directory for alignments
        #[clap(short = 'o', long, value_parser, default_value = "alignments")]
        output_dir: String,

        /// Output format: paf, 1aln, tpa (alignments.<format>, the same alignments in each), or joblist
        #[clap(long, value_parser, default_value = "joblist")]
        format: String,

        /// Execute an existing joblist file (one shell command per line)
        /// in parallel with progress/ETA logging. When set, sparsification
        /// and sequence inputs are ignored.
        #[clap(long, value_parser)]
        run_joblist: Option<String>,

        /// Parallel slots for `--run-joblist`. Each slot runs one command
        /// at a time; per-command thread count is whatever the joblist line
        /// already specifies. Defaults to `--threads`.
        #[clap(long, value_parser)]
        jobs: Option<usize>,

        // --- Alignment ---
        #[clap(flatten)]
        aln: AlnOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Audit exact junction words and longer same-path placements on assembled SYNG panel paths
    JunctionQuery {
        /// Immutable SYNG prefix; coordinate authority only (no patient inference)
        #[arg(short = 'a', long)]
        index: String,
        /// Source AGC with the same named paths and lengths
        #[arg(long)]
        assemblies: String,
        /// JSONL: id, end1/end2 [PanSN path, interbase cut, L/R], insert (null if unknown), coupled cut pairs
        #[arg(long)]
        models: String,
        /// Private output directory; hash-bound, resumable haplotype checkpoints
        #[arg(long)]
        out: std::path::PathBuf,
        /// Limit to complete PanSN sample#haplotype groups. Default: all groups in the index
        #[arg(long, value_delimiter = ',')]
        sets: Vec<String>,
        /// Maximum displayed same-path examples per model (never limits search or counts)
        #[arg(long, default_value_t = 4)]
        examples: usize,
        #[clap(flatten)]
        common: CommonOpts,
    },
    /// (experimental) Map sequences to a syng index using exact shared syncmers
    Map {
        /// Syng index prefix or .1khash/.1gbwt/.spos/.pstep/.names/.meta path
        #[clap(short = 'a', long, value_parser)]
        index: String,

        /// Query FASTA or FASTQ file
        #[clap(short = 'q', long, value_parser)]
        query: String,

        /// Output format: gaf (read syncmer walks), paf (projected coordinates), pack (compact support vector), pack-tsv (text support vector), or proj (projection bundle)
        #[clap(short = 'o', long, value_parser, default_value = "gaf")]
        output_format: String,

        /// Output file path (default: stdout; .zst/.zstd enables zstd compression)
        #[clap(short = 'O', long, value_parser)]
        output: Option<String>,

        /// Minimum shared syncmer anchors required to emit a mapping
        #[clap(long, value_parser, default_value_t = 1)]
        min_anchors: usize,

        /// Anchor chaining budget for PAF projection
        #[clap(long, value_parser, default_value_t = 10000)]
        chain_budget: u64,

        /// Maximum PAF hits to emit per query (0 = no limit)
        #[clap(long, value_parser, default_value_t = 0)]
        max_hits: usize,

        /// PAF only: drop this fraction of the query syncmer seed nodes with the highest GBWT occurrence counts (0 = off)
        #[clap(long, value_parser, default_value_t = 0.0)]
        syng_seed_drop_top_fraction: f64,

        /// PAF only: drop syncmer seed nodes occurring more than this many times across both GBWT orientations (0 = no cap)
        #[clap(long, value_parser, default_value_t = 0)]
        syng_seed_max_occurrences: u32,

        /// Zstd compression level for binary pack output (1..=22; 19 is compact but slower)
        #[clap(long, value_parser, default_value_t = 12)]
        pack_compression_level: i32,

        /// Dense node-count block size for binary pack random access
        #[clap(long, value_parser, default_value_t = impg::pack::DEFAULT_BINARY_BLOCK_SIZE)]
        pack_block_size: usize,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// (experimental) Build a compact read-to-syncmer inverted index
    ReadIndex {
        /// Syng index prefix or .1khash/.meta path
        #[clap(short = 'a', long, value_parser)]
        index: String,

        /// Query FASTA/FASTQ file(s). Repeat -q or pass multiple paths after one -q.
        #[clap(short = 'q', long, value_parser, required = true, num_args = 1..)]
        query: Vec<String>,

        /// Output prefix (produces .r2s.meta, .r2s.sample, .r2s.post)
        #[clap(short = 'o', long, value_parser)]
        output: String,

        /// Minimum distinct syng syncmer nodes required to keep a read
        #[clap(long, value_parser, default_value_t = 1)]
        min_syncmers: usize,

        /// Sample every N observed syncmer nodes for random-access lookup
        #[clap(long, value_parser, default_value_t = 256)]
        node_sample_rate: u32,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Build a GBWT syncmer index from sequences
    Syng {
        // --- Input (one required) ---
        /// AGC archive input
        #[clap(long, value_parser, conflicts_with = "fasta")]
        agc: Option<String>,

        /// FASTA input file
        #[clap(short = 'f', long, value_parser, conflicts_with = "agc")]
        fasta: Option<String>,

        // --- Output ---
        /// Output file prefix (produces .1khash, .1gbwt, and syng sidecars; avoids .syng.syng.* if prefix ends in .syng)
        #[clap(short = 'o', long, value_parser)]
        output: String,

        /// Sample every N syncmer steps plus each path's terminal syncmer.
        #[arg(help_heading = "Position sampling")]
        #[clap(long, value_parser, default_value_t = impg::syng::DEFAULT_POSITION_SAMPLE_RATE)]
        position_sample_rate: u32,

        /// Build a deterministic global syncmer dictionary in a parallel prepass, then replay paths through it.
        #[arg(help_heading = "Construction")]
        #[clap(long, action)]
        parallel_dictionary: bool,

        // --- Syncmer parameters ---
        /// Inner k-mer length for syncmer extraction
        #[arg(help_heading = "Syncmer parameters")]
        #[clap(long, value_parser, conflicts_with = "smer_length")]
        syncmer_k: Option<u32>,

        /// Inner smer length for syncmer extraction (`s` in the syng paper; default 8)
        #[arg(help_heading = "Syncmer parameters")]
        #[clap(long, value_parser, conflicts_with = "syncmer_k")]
        smer_length: Option<u32>,

        /// Window length for syncmer extraction (total syncmer length = w + k)
        #[arg(help_heading = "Syncmer parameters")]
        #[clap(long, value_parser, conflicts_with = "syncmer_length")]
        syncmer_w: Option<u32>,

        /// Total syncmer length (`k` in the syng paper; must be odd; default 63)
        #[arg(help_heading = "Syncmer parameters")]
        #[clap(long, value_parser, conflicts_with = "syncmer_w")]
        syncmer_length: Option<u32>,

        /// Hash function seed for syncmer extraction
        #[arg(help_heading = "Syncmer parameters")]
        #[clap(long, value_parser, default_value_t = 7)]
        syncmer_seed: u32,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// (experimental) Dump a syng index to GFA (S = syncmer, L = adjacency, P/W = path).
    ///
    /// Loads `<prefix>.1khash`, `<prefix>.1gbwt`, `<prefix>.syng.names`,
    /// `<prefix>.syng.meta` (and `.syng.spos`) and writes a GFA with one
    /// segment per syncmer plus one segment per inter-syncmer gap. Gaps
    /// are filled with real DNA when `--sequence-files` is provided
    /// (sequence names must match the syng path names); otherwise they
    /// are filled with `N`s and a warning is emitted. Default mode is
    /// `blunt`, a zero-overlap graph written by impg; use `--gfa-mode raw` to keep
    /// native syng link overlaps.
    Syng2gfa {
        /// Syng index prefix (the same prefix passed to `impg syng -o`).
        #[clap(short = 'a', long = "syng-prefix", value_parser)]
        syng_prefix: String,

        /// Output GFA path (default: stdout; use "-" for stdout)
        #[clap(short = 'o', long, value_parser, default_value = "-")]
        output: String,

        /// GFA spec version: `1.0` (P lines, default) or `1.1` (W lines, PanSN-parsed).
        #[clap(long, value_parser, default_value = "1.0")]
        gfa_version: String,

        /// Syng GFA mode: `blunt` (default; zero-overlap blunt graph) or `raw`
        #[clap(long, value_parser, default_value = "blunt")]
        gfa_mode: String,

        /// Sequence input for gap filling. Without these, gaps are filled with `N`s.
        #[clap(flatten)]
        sequence: SequenceOpts,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },

    /// Repair or create sampled positional sidecars for an existing syng index
    SyngRepair {
        /// Syng index prefix or .1khash/.1gbwt/.spos/.pstep/.names/.meta path
        #[clap(short = 'a', long, value_parser)]
        index: String,

        /// Resample and overwrite existing position sidecars.
        #[clap(long, action)]
        force: bool,

        /// Sample every N syncmer steps plus each path's terminal syncmer.
        #[arg(help_heading = "Position sampling")]
        #[clap(long, value_parser, default_value_t = impg::syng::DEFAULT_POSITION_SAMPLE_RATE)]
        position_sample_rate: u32,

        /// Rebuild sidecars serially instead of walking paths in parallel.
        #[arg(help_heading = "Position sampling")]
        #[clap(long, action)]
        serial_position_sampling: bool,

        /// Log positional repair progress after this many completed paths (0 disables).
        #[arg(help_heading = "Position sampling")]
        #[clap(long, value_parser, default_value_t = 1)]
        position_progress_interval: usize,

        // --- General ---
        #[clap(flatten)]
        common: CommonOpts,
    },
}

#[cfg(test)]
impl Args {
    fn try_parse_from<I, T>(itr: I) -> Result<Self, clap::Error>
    where
        I: IntoIterator<Item = T>,
        T: Into<std::ffi::OsString>,
    {
        let args: Vec<std::ffi::OsString> = itr.into_iter().map(Into::into).collect();
        std::thread::Builder::new()
            .name("impg-clap-parse".to_string())
            .stack_size(8 * 1024 * 1024)
            .spawn(move || <Self as Parser>::try_parse_from(args))
            .expect("failed to spawn clap parser thread")
            .join()
            .expect("clap parser thread panicked")
    }
}

#[cfg(test)]
fn args_command_for_test() -> clap::Command {
    std::thread::Builder::new()
        .name("impg-clap-command".to_string())
        .stack_size(8 * 1024 * 1024)
        .spawn(<Args as clap::CommandFactory>::command)
        .expect("failed to spawn clap command thread")
        .join()
        .expect("clap command thread panicked")
}

fn main() {
    if let Err(e) = run() {
        error!("{}", e);
        std::process::exit(1);
    }
}

/// sweepga options (flattened from `sweepga::AlnArgs`) that no impg
/// command reads: hidden from help, and an error when given.
const UNUSED_SWEEPGA_ARGS: &[&str] = &[
    "all_pairs",
    "batch_size",
    "max_disk",
    "scoring",
    "keep_self",
    "group_by",
    "scaffold_overlap",
    "min_scaffold_identity",
    "scaffolds_only",
    "no_adaptive_scaffolds",
    "joblist",
    "joblist_output_dir",
    "ani_method",
    "agc_prefix",
    "agc_samples",
    "agc_queries",
    "agc_targets",
    "agc_tempdir",
    "agc_extract_dir",
    "pairs_file",
    "pairs_done",
    "pairs_remaining",
    "list_pairs",
    "shuffle_pairs",
    "shuffle_seed",
    "max_pairs",
    "pair_start",
    "sparsify_pairs",
];

impl Args {
    /// The alignment options of the commands that have them.
    fn aln_opts_mut(&mut self) -> Option<&mut AlnOpts> {
        match self {
            Args::Partition { engine_cli, .. }
            | Args::Query { engine_cli, .. }
            | Args::Similarity { engine_cli, .. }
            | Args::Graph { engine_cli, .. } => Some(&mut engine_cli.aln),
            Args::Genotype {
                command: GenotypeCommand::Cos { engine_cli, .. },
            } => Some(&mut engine_cli.aln),
            Args::Align { aln, .. } => Some(aln),
            _ => None,
        }
    }
}

/// --fastga / --wfmash set --aligner, as in sweepga's own CLI.
fn resolve_aligner_shorthand(sw: &mut sweepga::AlnArgs) -> Result<(), &'static str> {
    match (sw.use_fastga, sw.use_wfmash) {
        (true, true) => Err("Cannot specify both --wfmash and --fastga"),
        (_, true) => {
            sw.aligner = "wfmash".to_string();
            Ok(())
        }
        (true, _) => {
            sw.aligner = "fastga".to_string();
            Ok(())
        }
        _ => Ok(()),
    }
}

/// --sparsify help for every command that aligns: FastGA cannot align a subset.
const SPARSIFY_HELP: &str = "Pair selection: none/all (every pair), auto (every pair up to 10 \
    samples, giant:0.99 up to 50, then tree:5:2:0.05), <frac>/random:<frac>, \
    giant:<prob>/connectivity:<prob>, tree:<near>[:<far>[:<random>]]/knn:..., \
    wfmash:auto/wfmash:<frac>. FastGA aligns all pairs in one run, so --aligner fastga accepts \
    only none, all and auto (every pair); use --aligner wfmash to align a subset";

/// Hide the sweepga options impg does not use and set impg's --sparsify help.
fn adapt_sweepga_args(mut cmd: clap::Command) -> clap::Command {
    for id in UNUSED_SWEEPGA_ARGS {
        if cmd.get_arguments().any(|a| a.get_id() == id) {
            cmd = cmd.mut_arg(id, |a| a.hide(true));
        }
    }
    if cmd.get_arguments().any(|a| a.get_id() == "sparsify") {
        cmd = cmd.mut_arg("sparsify", |a| a.help(SPARSIFY_HELP));
    }
    let names: Vec<String> = cmd
        .get_subcommands()
        .map(|s| s.get_name().to_string())
        .collect();
    for name in names {
        cmd = cmd.mut_subcommand(name, adapt_sweepga_args);
    }
    cmd
}

fn reject_unused_sweepga_args(cmd: &mut clap::Command, matches: &clap::ArgMatches) {
    for id in UNUSED_SWEEPGA_ARGS {
        if matches.try_contains_id(id).unwrap_or(false)
            && matches.value_source(id) == Some(clap::parser::ValueSource::CommandLine)
        {
            let flag = cmd
                .get_arguments()
                .find(|a| a.get_id() == id)
                .and_then(|a| a.get_long())
                .unwrap_or(id)
                .to_string();
            cmd.error(
                clap::error::ErrorKind::ArgumentConflict,
                format!("--{flag} is a sweepga option that impg does not use"),
            )
            .exit();
        }
    }
    if let Some((name, sub)) = matches.subcommand() {
        if let Some(sub_cmd) = cmd.find_subcommand_mut(name) {
            reject_unused_sweepga_args(sub_cmd, sub);
        }
    }
}

/// Alignment options that every command ignores on a SYNG index.
const ALIGNMENT_INDEX_ARGS: &[&str] = &[
    "index",
    "force_reindex",
    "index_mode",
    "trace_spacing",
    "unidirectional",
];

/// Alignment options that `command` ignores on a SYNG index.
fn alignment_only_args(command: &str) -> &'static [&'static str] {
    match command {
        "query" => &[
            "transitive_dfs",
            "min_transitive_len",
            "min_distance_between_ranges",
            "min_result_identity",
            "min_output_length",
            "subset_sequence_list",
            "approximate",
        ],
        "partition" => &[
            "transitive_dfs",
            "max_depth",
            "min_transitive_len",
            "min_distance_between_ranges",
            "min_result_identity",
            "approximate",
        ],
        "refine" | "similarity" => &[
            "transitive_dfs",
            "min_transitive_len",
            "min_distance_between_ranges",
        ],
        _ => &[],
    }
}

/// Error for the options of the other input type: `--syng-*` on alignments,
/// alignment-only options on a SYNG index. Both would have no effect.
fn reject_other_input_args(cmd: &mut clap::Command, matches: &clap::ArgMatches) {
    let Some((name, matches)) = matches.subcommand() else {
        return;
    };
    let cmd = cmd.find_subcommand_mut(name).expect("parsed subcommand");
    if !cmd.get_arguments().any(|a| a.get_id() == "alignment_files") {
        return;
    }
    let files: Vec<&String> = matches.get_many("alignment_files").into_iter().flatten().collect();
    let syng = files.len() == 1 && detect_syng_prefix(files[0]).is_some();
    let flags: Vec<String> = cmd
        .get_arguments()
        .filter(|a| {
            let id = a.get_id().as_str();
            matches.value_source(id) == Some(clap::parser::ValueSource::CommandLine)
                && if syng {
                    ALIGNMENT_INDEX_ARGS.contains(&id) || alignment_only_args(name).contains(&id)
                } else {
                    id.starts_with("syng_")
                }
        })
        .map(|a| format!("--{}", a.get_long().unwrap_or(a.get_id().as_str())))
        .collect();
    if !flags.is_empty() {
        let (needs, input) = if syng {
            ("alignments (PAF, .1aln or .tpa)", "a SYNG index")
        } else {
            ("a SYNG index", "alignments")
        };
        cmd.error(
            clap::error::ErrorKind::ArgumentConflict,
            format!("only for {needs}, but the input is {input}: {}", flags.join(", ")),
        )
        .exit();
    }
}

fn run() -> io::Result<()> {
    let mut cmd = adapt_sweepga_args(Args::command());
    cmd.build();
    let matches = cmd.clone().get_matches();
    reject_unused_sweepga_args(&mut cmd, &matches);
    reject_other_input_args(&mut cmd, &matches);
    let mut args = Args::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    if let Some(aln) = args.aln_opts_mut() {
        if let Err(e) = resolve_aligner_shorthand(&mut aln.sw) {
            cmd.error(clap::error::ErrorKind::ArgumentConflict, e)
                .exit();
        }
    }

    match args {
        Args::GenomeInfer { command } => {
            env_logger::init();
            impg::commands::genome_infer::run(command)?;
        }
        Args::Index {
            common,
            alignment,
            sequence,
        } => {
            initialize_threads_and_log(&common);
            let alignment_files = resolve_alignment_files(&alignment)?;
            let sequence_files = sequence.resolve_sequence_files()?;
            let _ = initialize_index(
                &common,
                &alignment,
                alignment_files.as_slice(),
                sequence_files,
                false,
            )?;

            info!("Index created successfully");
        }
        Args::Lace {
            common,
            sequence,
            files,
            file_list,
            format,
            output,
            compress,
            fill_gaps,
            skip_validation,
            temp_dir,
            reference,
        } => {
            initialize_threads_and_log(&common);
            let temp_dir = resolve_temp_dir(temp_dir)?;
            setup_temp_dir(&temp_dir)?;

            // Check that at least one input is provided
            if files.is_none() && file_list.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Either --files or --file-list must be provided",
                ));
            }

            // Validate gap filling mode
            if fill_gaps > 2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "fill_gaps must be 0, 1, or 2",
                ));
            }

            // Validate format
            let valid_formats = ["gfa", "vcf", "auto"];
            if !valid_formats.contains(&format.as_str()) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid format '{}'. Must be one of: {}",
                        format,
                        valid_formats.join(", ")
                    ),
                ));
            }

            // Validate compression format
            let valid_compress = ["none", "gzip", "bgzip", "zstd", "auto"];
            if !valid_compress.contains(&compress.as_str()) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Invalid compression format '{}'. Must be one of: {}",
                        compress,
                        valid_compress.join(", ")
                    ),
                ));
            }

            // Determine the actual format (auto-detect if needed)
            let actual_format = determine_file_format(&format, &files, &file_list)?;

            if actual_format == "vcf" {
                // Build reference sequence index if provided
                let reference_index = if let Some(ref_file) = reference {
                    Some(UnifiedSequenceIndex::from_files(&[ref_file])?)
                } else {
                    None
                };

                // VCF lacing mode
                lace::run_vcf_lace(
                    files,
                    file_list,
                    &output,
                    &compress,
                    common.threads.get(),
                    common.verbose,
                    reference_index.as_ref(),
                )?;
            } else {
                // GFA lacing mode (existing functionality)
                // Build sequence index for sequence fetching (always build if sequence files provided)
                let sequence_index = sequence.build_sequence_index()?;

                lace::run_gfa_lace(
                    files,
                    file_list,
                    &output,
                    &compress,
                    fill_gaps,
                    skip_validation,
                    Some(temp_dir),
                    sequence_index.as_ref(),
                    common.verbose,
                )?;
            }
        }
        Args::Partition {
            common,
            alignment,
            syng_padding,
            syng_min_chain_anchors,
            syng_min_chain_fraction,
            no_rehome_singletons,
            window_size,
            output_format,
            output_folder,
            gfa_maf_fasta,
            engine_cli,
            merge_distance,
            no_merge,
            min_result_identity,
            transitive_opts,
            starting_sequences_file,
            selection_mode,
            min_missing_size,
            min_boundary_distance,
            separate_files,
            approximate,
        } => {
            initialize_threads_and_log(&common);
            let mut engine_cli = engine_cli;
            let output_format = apply_gfa_output_engine_shorthand(output_format, &mut engine_cli)?;

            let merge_distance = require_merge_distance("partition", merge_distance, no_merge)?;

            validate_selection_mode(&selection_mode)?;
            validate_output_format(&output_format, &["bed", "gfa", "vcf", "maf", "fasta"])?;

            // Validate --approximate mode compatibility
            if approximate {
                if output_format != "bed" {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "--approximate mode is only compatible with 'bed' output format for partition, not '{}'",
                            output_format
                        ),
                    ));
                }
                validate_approximate_mode_min_length(transitive_opts.min_transitive_len, true)?;
                // Partition always uses transitive queries
            }

            // Parse engine spec early (engine + optional partition size)
            let parsed_gfa_engine = engine_cli.parse_engine()?;
            let parsed_engine = parsed_gfa_engine.engine;
            let parsed_partition_size = parsed_gfa_engine.partition_size;

            // Validate partitioned mode + --separate-files are mutually exclusive
            if parsed_partition_size.is_some() && separate_files {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Partitioned --gfa-engine (e.g. 'pggb:10000') and --separate-files are mutually exclusive",
                ));
            }

            // For size validation, flat POA on "gfa" needs the same limit as "gfa-poa"
            let size_check_format = if matches!(output_format.as_str(), "gfa" | "vcf")
                && parsed_engine == GfaEngine::Poa
            {
                "gfa-poa"
            } else {
                &output_format
            };
            // Skip region size validation when partitioned mode is active
            if parsed_partition_size.is_none() {
                validate_region_size(
                    0,
                    window_size as i32,
                    size_check_format,
                    merge_distance,
                    gfa_maf_fasta.force_large_region,
                )?;
            }

            // Validate single-file output compatibility
            // When partitioned mode is active, single-file GFA output is allowed (laced together)
            if !separate_files && output_format != "bed" && parsed_partition_size.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "Single-file output is only supported for BED format. Use --separate-files for {} format.",
                        output_format.to_uppercase()
                    ),
                ));
            }

            // Allow `-a <prefix>` or `-a <prefix>.1khash` to route to syng.
            let effective_syng = resolve_syng_prefix(&alignment);

            // ─── Syng-based partition path ──────────────────────────────────
            if let Some(ref syng_prefix) = effective_syng {
                if approximate {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--approximate mode is not supported with syng index input",
                    ));
                }

                info!("Loading syng index from prefix: {}", syng_prefix);
                let syng_index =
                    impg::syng::SyngIndex::load(syng_prefix, impg::syng::SyncmerParams::default())?;
                let seq_index = syng_index.build_seq_index();

                let reverse_complement = gfa_maf_fasta.reverse_complement;
                let needs_sequences =
                    matches!(output_format.as_str(), "gfa" | "vcf" | "maf" | "fasta");
                let sequence_index = if needs_sequences {
                    let si = gfa_maf_fasta.sequence.build_sequence_index()?;
                    if si.is_none() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("Sequence files are required for '{}' output with syng index input. Use --sequence-files or --sequence-list", output_format),
                        ));
                    }
                    si
                } else {
                    None
                };

                let scoring_params = if matches!(output_format.as_str(), "gfa" | "vcf" | "maf") {
                    Some(engine_cli.parse_poa_scoring()?)
                } else {
                    None
                };

                let mut engine_config = engine_cli.build(common.threads.get())?;
                if output_format != "gfa" {
                    engine_config.graph_sort_pipeline = None;
                }
                let wrapper = {
                    let base = impg::SyngImpgWrapper::new(syng_index, seq_index, syng_padding);
                    if syng_min_chain_anchors > 0 {
                        base.with_chain_filter(syng_min_chain_anchors, syng_min_chain_fraction)
                    } else {
                        base
                    }
                };

                partition::partition_alignments(
                    &wrapper,
                    window_size,
                    starting_sequences_file.as_deref(),
                    &selection_mode,
                    merge_distance,
                    min_result_identity,
                    min_missing_size,
                    min_boundary_distance,
                    transitive_opts.transitive_dfs,
                    transitive_opts.max_depth,
                    transitive_opts.effective_min_transitive_len(),
                    transitive_opts.min_distance_between_ranges,
                    &output_format,
                    output_folder.as_deref(),
                    sequence_index.as_ref(),
                    scoring_params,
                    reverse_complement,
                    common.verbose > 1,
                    separate_files,
                    false, // approximate always false for syng
                    &engine_config,
                    !no_rehome_singletons,
                )?;
            } else {
                // ─── Normal (alignment-based) partition path ────────────────────

                // Resolve alignment files once (supports process substitution inputs)
                let alignment_files = resolve_alignment_files(&alignment)?;

                // Extract fields and resolve sequence files before moving gfa_maf_fasta
                let reverse_complement = gfa_maf_fasta.reverse_complement;
                let sequence_files_for_impg = gfa_maf_fasta.sequence.resolve_sequence_files()?;

                // Setup POA/sequence resources
                let (sequence_index, scoring_params) = gfa_maf_fasta.setup_output_resources(
                    &output_format,
                    false,
                    alignment_files.as_slice(),
                    approximate,
                    engine_cli.poa_scoring_str(),
                )?;

                // Build engine config (resolves temp_dir and sparsify internally)
                let mut engine_config = engine_cli.build(common.threads.get())?;
                if output_format != "gfa" {
                    engine_config.graph_sort_pipeline = None;
                }

                // Initialize impg after validation
                let impg = initialize_index(
                    &common,
                    &alignment,
                    alignment_files.as_slice(),
                    sequence_files_for_impg,
                    approximate,
                )?;

                partition::partition_alignments(
                    &impg,
                    window_size,
                    starting_sequences_file.as_deref(),
                    &selection_mode,
                    merge_distance,
                    min_result_identity,
                    min_missing_size,
                    min_boundary_distance,
                    transitive_opts.transitive_dfs,
                    transitive_opts.max_depth,
                    transitive_opts.effective_min_transitive_len(),
                    transitive_opts.min_distance_between_ranges,
                    &output_format,
                    output_folder.as_deref(),
                    sequence_index.as_ref(),
                    scoring_params,
                    reverse_complement,
                    common.verbose > 1,
                    separate_files,
                    approximate,
                    &engine_config,
                    !no_rehome_singletons,
                )?;
            }
        }
        Args::Query {
            common,
            alignment,
            syng,
            syng_raw,
            query,
            region_filter,
            output_format,
            output_prefix,
            gfa_maf_fasta,
            engine_cli,
            graph_render,
            graph_report,
        } => {
            initialize_threads_and_log(&common);
            let mut engine_cli = engine_cli;
            let output_format = apply_gfa_output_engine_shorthand(output_format, &mut engine_cli)?;
            query.validate_merge_distance("query")?;
            let syng_seed_filter = syng.seed_filter()?;
            let SyngQueryOpts {
                syng_padding,
                syng_extension,
                syng_extend_budget,
                syng_max_chain_gap,
                syng_min_chain_anchors,
                syng_min_chain_fraction,
                syng_min_chain_ratio,
                ..
            } = syng;

            // Migration errors for removed format strings
            if output_format == "gfa-poa" {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Format 'gfa-poa' has been removed. Use '-o gfa --gfa-engine poa' instead.",
                ));
            }
            if output_format == "gfa-seqwish" {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Format 'gfa-seqwish' has been removed. Use '-o gfa --gfa-engine seqwish' instead.",
                ));
            }

            validate_output_format(
                &output_format,
                &[
                    "auto",
                    "bed",
                    "bedpe",
                    "paf",
                    "gfa",
                    "vcf",
                    "maf",
                    "fasta",
                    "fasta+paf",
                    "fasta-aln",
                    "gbwt",
                ],
            )?;

            // Check that either --target-range or --target-bed is provided (cheap validation)
            if query.target_range.is_none() && query.target_bed.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Either --target-range or --target-bed must be provided",
                ));
            }

            // Allow `-a <prefix>` or `-a <prefix>.1khash` to auto-route
            // to the syng backend.
            let effective_syng = resolve_syng_prefix(&alignment);

            // ─── Syng query path ──────────────────────────────────────────
            if region_filter.requested() && !query.no_merge {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--exclude-bed, --pair-merge and --span-flanks need --no-merge (--pair-merge replaces -d)",
                ));
            }
            if effective_syng.is_some() && region_filter.requested() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--exclude-bed, --pair-merge and --span-flanks need alignment input, not a syng index",
                ));
            }
            let exclude_bed = region_filter
                .exclude_bed
                .as_deref()
                .map(|p| impg::region_filter::ExcludeBed::load(Path::new(p)))
                .transpose()?;
            if let Some(bed) = &exclude_bed {
                info!("Exclude BED {}: {} ranges", region_filter.exclude_bed.as_deref().unwrap(), bed.len());
            }
            if let Some(ref syng_prefix) = effective_syng {
                // Validate that alignment files are NOT also provided
                // (conflicts_with_all handles this at clap level, but be explicit)

                // Only bed, bedpe, gfa, vcf, fasta, and gbwt output are supported for syng queries
                let resolved_format = if output_format == "auto" {
                    "bed"
                } else {
                    output_format.as_str()
                };
                if !matches!(
                    resolved_format,
                    "bed" | "bedpe" | "gfa" | "vcf" | "fasta" | "gbwt"
                ) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "syng index queries currently support 'bed', 'bedpe', 'gfa', 'vcf', 'fasta', and 'gbwt' output formats, not '{}'",
                            resolved_format
                        ),
                    ));
                }
                if graph_render.requested() && !matches!(resolved_format, "gfa" | "vcf") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--render-graph is only supported with query graph output (-o gfa or -o vcf)",
                    ));
                }
                if graph_report.requested() && !matches!(resolved_format, "gfa" | "vcf") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--describe-graph is only supported with query graph output (-o gfa or -o vcf)",
                    ));
                }

                info!("Loading syng index from prefix: {}", syng_prefix);
                let syng_index =
                    impg::syng::SyngIndex::load(syng_prefix, impg::syng::SyncmerParams::default())?;
                let seq_index_built = syng_index.build_seq_index();
                // Wrap once; wrapper owns syng_index and seq_index for the rest of the path.
                let wrapper = impg::SyngImpgWrapper::new(syng_index, seq_index_built, syng_padding);

                // Parse target ranges
                let target_ranges: Vec<(String, (i32, i32), String)> =
                    if let Some(ref target_range_str) = query.target_range {
                        if target_range_str.contains(':') {
                            vec![partition::parse_target_range(target_range_str)?]
                        } else {
                            // Whole sequence
                            let seq_name = target_range_str.as_str();
                            let seq_len = wrapper
                                .seq_index()
                                .get_id(seq_name)
                                .and_then(|id| wrapper.seq_index().get_len_from_id(id))
                                .ok_or_else(|| {
                                    io::Error::new(
                                        io::ErrorKind::NotFound,
                                        format!("Sequence '{}' not found in syng index", seq_name),
                                    )
                                })? as i32;
                            let name = format!("{}:{}-{}", seq_name, 0, seq_len);
                            vec![(seq_name.to_string(), (0, seq_len), name)]
                        }
                    } else if let Some(ref target_bed) = query.target_bed {
                        partition::parse_bed_file(target_bed)?
                    } else {
                        unreachable!();
                    };

                // Boundary-realignment default path: needs a UnifiedSequenceIndex to
                // fetch small windows around each fuzzy edge. --syng-raw opts out and
                // uses the current syncmer-resolution pass-through. All output
                // formats (bed, fasta, gbwt, gfa) route through realignment by
                // default — fragmented raw intervals would otherwise feed straight
                // into the GFA partitioning pipeline and produce a fragmented graph.
                let use_boundary_realign = !syng_raw;
                let syng_max_depth = if query.transitive {
                    query.transitive_opts.max_depth.max(1)
                } else {
                    1
                };
                // `-d` reaches `query_transitive_ext_with_seed_filter`, which
                // widens the chain gap by it (`query_scaled_chain_limits`) and
                // merges same-path hits within it (`merge_nearby_on_same_path`);
                // the BED/BEDPE writers then merge rows within it.
                // Setup output resources for graph/FASTA/GBWT output (need sequence files).
                // Boundary realignment also needs them for edge-window fetches.
                let sequence_files_supplied =
                    !gfa_maf_fasta.sequence.resolve_sequence_files()?.is_empty();
                let needs_sequences = matches!(resolved_format, "gfa" | "vcf" | "fasta" | "gbwt")
                    || use_boundary_realign
                    || sequence_files_supplied;
                let sequence_index = if needs_sequences {
                    let si = gfa_maf_fasta.sequence.build_sequence_index()?;
                    if si.is_none() {
                        let reason = if use_boundary_realign && resolved_format == "bed" {
                            "boundary realignment (default syng behavior). Use --syng-raw for the syncmer-resolution pass-through, or".to_string()
                        } else {
                            format!("'{}' output with syng index input.", resolved_format)
                        };
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("Sequence files are required for {} Use --sequence-files or --sequence-list", reason),
                        ));
                    }
                    si
                } else {
                    None
                };

                // Validate that -O is provided for gbwt output
                if resolved_format == "gbwt" && output_prefix.is_none() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Output prefix (-O) is required for 'gbwt' output format",
                    ));
                }
                let bed_graph_dir =
                    bed_graph_output_dir(&output_prefix, resolved_format, &query.target_bed)?;
                if let Some(dir) = &bed_graph_dir {
                    info!(
                        "BED graph output: writing one {} per BED row under {} using BED column 4 names",
                        resolved_format,
                        dir.display()
                    );
                }

                let scoring_params = if matches!(resolved_format, "gfa" | "vcf") {
                    Some(engine_cli.parse_poa_scoring()?)
                } else {
                    None
                };

                let query_raw_syng =
                    |target_name: &str,
                     range_start: i32,
                     range_end: i32,
                     padding: u64,
                     extension: u64|
                     -> io::Result<Vec<impg::syng::HomologousInterval>> {
                        let start = range_start.max(0) as u64;
                        let end = range_end.max(range_start).max(0) as u64;
                        wrapper.syng_index().query_region_ext_with_seed_filter(
                            target_name,
                            start,
                            end,
                            padding,
                            extension,
                            syng_seed_filter,
                        )
                    };

                // Process each target range. Serial outer — the
                // per-tile query already uses the rayon pool
                // internally (anchor emission + chain projection);
                // an outer par_iter over tiles oversubscribes and
                // actually slowed things down in measurement.
                let mut streams: FxHashMap<&'static str, Box<dyn Write>> = FxHashMap::default();
                for (target_name, (range_start, range_end), name) in &target_ranges {
                    let target_query_start = Instant::now();
                    let target_output_prefix =
                        output_prefix_for_target(&output_prefix, bed_graph_dir.as_deref(), name);
                    info!(
                        "Syng query: {} ({}:{}-{})",
                        name, target_name, range_start, range_end
                    );

                    match resolved_format {
                        "bed" | "bedpe" => {
                            let intervals = if use_boundary_realign {
                                impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                    wrapper.syng_index(),
                                    target_name,
                                    *range_start as u64,
                                    *range_end as u64,
                                    syng_padding,
                                    syng_max_depth,
                                    syng_extension,
                                    syng_extend_budget,
                                    syng_min_chain_anchors,
                                    syng_min_chain_fraction,
                                    syng_seed_filter,
                                    query.effective_merge_distance(),
                                    syng_max_chain_gap,
                                    syng_min_chain_ratio,
                                    sequence_index.as_ref().unwrap(),
                                )?
                            } else {
                                query_raw_syng(
                                    target_name,
                                    *range_start,
                                    *range_end,
                                    syng_padding,
                                    syng_extension,
                                )?
                            };
                            // Unified path: convert syng output to AdjustedInterval,
                            // flow through the shared merge + emit pipeline so `-d`
                            // honors gap-tolerant 2D chaining.
                            let mut results = syng_intervals_to_adjusted(
                                &intervals,
                                target_name,
                                *range_start,
                                *range_end,
                                wrapper.seq_index(),
                            );
                            let ext = if resolved_format == "bedpe" {
                                "bedpe"
                            } else {
                                "bed"
                            };
                            let out = output_stream(&mut streams, &target_output_prefix, ext)?;
                            if resolved_format == "bedpe" {
                                output_results_bedpe(
                                    &wrapper,
                                    &mut results,
                                    out,
                                    &name,
                                    query.effective_merge_distance(),
                                    query.original_sequence_coordinates,
                                )?;
                            } else {
                                output_results_bed(
                                    &wrapper,
                                    &mut results,
                                    out,
                                    &name,
                                    query.effective_merge_distance(),
                                    query.merge_strands_for_output("bed"),
                                    query.original_sequence_coordinates,
                                )?;
                            }
                        }
                        "gfa" | "vcf" => {
                            let mut engine_opts = engine_cli.build(common.threads.get())?;
                            if resolved_format != "gfa" {
                                engine_opts.graph_sort_pipeline = None;
                            }
                            let output_ext = graph_output_extension(resolved_format);
                            let reference_names = vcf_reference_names(name, target_name);

                            if engine_opts.engine == GfaEngine::SyngNative {
                                if engine_opts.partition_size.is_some() {
                                    return Err(io::Error::new(
                                        io::ErrorKind::InvalidInput,
                                        "--gfa-engine syng does not support partition windows; use syng:raw or syng:blunt",
                                    ));
                                }
                                let seq_idx = sequence_index.as_ref().unwrap();
                                let intervals = if use_boundary_realign {
                                    impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                        wrapper.syng_index(),
                                        target_name,
                                        *range_start as u64,
                                        *range_end as u64,
                                        syng_padding,
                                        syng_max_depth,
                                        syng_extension,
                                        syng_extend_budget,
                                        syng_min_chain_anchors,
                                        syng_min_chain_fraction,
                                        syng_seed_filter,
                                        query.effective_merge_distance(),
                                        syng_max_chain_gap,
                                        syng_min_chain_ratio,
                                        seq_idx,
                                    )?
                                } else {
                                    query_raw_syng(
                                        target_name,
                                        *range_start,
                                        *range_end,
                                        syng_padding,
                                        syng_extension,
                                    )?
                                };
                                let query_intervals = syng_intervals_to_merged_query_intervals(
                                    &intervals,
                                    target_name,
                                    *range_start,
                                    *range_end,
                                    wrapper.seq_index(),
                                    query.effective_merge_distance(),
                                    query.merge_strands_for_output(resolved_format),
                                );

                                if query_intervals.is_empty() {
                                    write_graph_output_and_render(
                                        "H\tVN:Z:1.0\n",
                                        resolved_format,
                                        &target_output_prefix,
                                        output_ext,
                                        &reference_names,
                                        &graph_render,
                                        &graph_report,
                                        bed_graph_dir.as_deref(),
                                        name,
                                        common.threads.get(),
                                    )?;
                                    info!(
                                        "Syng query complete: {} ({}:{}-{}) in {}",
                                        name,
                                        target_name,
                                        range_start,
                                        range_end,
                                        format_duration(target_query_start.elapsed())
                                    );
                                    continue;
                                }

                                let gfa_output = impg::dispatch_gfa_engine(
                                    &wrapper,
                                    &query_intervals,
                                    seq_idx,
                                    scoring_params,
                                    &engine_opts,
                                )?;
                                write_graph_output_and_render(
                                    &gfa_output,
                                    resolved_format,
                                    &target_output_prefix,
                                    output_ext,
                                    &reference_names,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    name,
                                    common.threads.get(),
                                )?;
                            } else if let Some(partition_size) = engine_opts.partition_size {
                                // ─── Sub-windowed path: syng-at-the-outer-level ───
                                //
                                // Split the query range into `partition_size`-bp
                                // sub-windows, call `query_region` per sub-window
                                // (which returns tight, small-scale intervals),
                                // collect per-window query intervals, then run the
                                // partitioned GFA pipeline which does a fresh local
                                // alignment + graph induction per partition and
                                // laces them together with a single final
                                // gfaffix. Structurally mirrors the alignment
                                // path's `output_results_gfa_partitioned`.
                                let mut window_idx = 0usize;
                                let partitions = query_windows(
                                    (*range_start, *range_end),
                                    partition_size,
                                    |window_start, window_end| {
                                        let intervals = if use_boundary_realign {
                                            impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                            wrapper.syng_index(),
                                            target_name,
                                            window_start as u64,
                                            window_end as u64,
                                            syng_padding,
                                            syng_max_depth,
                                            syng_extension,
                                            syng_extend_budget,
                                            syng_min_chain_anchors,
                                            syng_min_chain_fraction,
                                            syng_seed_filter,
                                            query.effective_merge_distance(),
                                            syng_max_chain_gap,
                                            syng_min_chain_ratio,
                                            sequence_index.as_ref().unwrap(),
                                        )?
                                        } else {
                                            query_raw_syng(
                                                target_name,
                                                window_start,
                                                window_end,
                                                syng_padding,
                                                syng_extension,
                                            )?
                                        };
                                        let window_intervals =
                                            syng_intervals_to_merged_query_intervals(
                                                &intervals,
                                                target_name,
                                                window_start,
                                                window_end,
                                                wrapper.seq_index(),
                                                query.effective_merge_distance(),
                                                query.merge_strands_for_output(resolved_format),
                                            );
                                        info!(
                                            "  [syng sub-window {}] {}:{}-{} → {} intervals",
                                            window_idx,
                                            target_name,
                                            window_start,
                                            window_end,
                                            window_intervals.len()
                                        );
                                        window_idx += 1;
                                        Ok(window_intervals)
                                    },
                                )?;

                                if partitions.is_empty() {
                                    write_graph_output_and_render(
                                        "H\tVN:Z:1.0\n",
                                        resolved_format,
                                        &target_output_prefix,
                                        output_ext,
                                        &reference_names,
                                        &graph_render,
                                        &graph_report,
                                        bed_graph_dir.as_deref(),
                                        name,
                                        common.threads.get(),
                                    )?;
                                    info!(
                                        "Syng query complete: {} ({}:{}-{}) in {}",
                                        name,
                                        target_name,
                                        range_start,
                                        range_end,
                                        format_duration(target_query_start.elapsed())
                                    );
                                    continue;
                                }

                                let gfa_output = impg::partitioned_gfa_pipeline(
                                    &partitions,
                                    &wrapper,
                                    sequence_index.as_ref().unwrap(),
                                    scoring_params,
                                    &engine_opts,
                                )?;
                                write_graph_output_and_render(
                                    &gfa_output,
                                    resolved_format,
                                    &target_output_prefix,
                                    output_ext,
                                    &reference_names,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    name,
                                    common.threads.get(),
                                )?;
                            } else {
                                // ─── Flat path: one query_region, one engine run ───
                                let intervals = if use_boundary_realign {
                                    impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                        wrapper.syng_index(),
                                        target_name,
                                        *range_start as u64,
                                        *range_end as u64,
                                        syng_padding,
                                        syng_max_depth,
                                        syng_extension,
                                        syng_extend_budget,
                                        syng_min_chain_anchors,
                                        syng_min_chain_fraction,
                                        syng_seed_filter,
                                        query.effective_merge_distance(),
                                        syng_max_chain_gap,
                                        syng_min_chain_ratio,
                                        sequence_index.as_ref().unwrap(),
                                    )?
                                } else {
                                    query_raw_syng(
                                        target_name,
                                        *range_start,
                                        *range_end,
                                        syng_padding,
                                        syng_extension,
                                    )?
                                };
                                let query_intervals = syng_intervals_to_merged_query_intervals(
                                    &intervals,
                                    target_name,
                                    *range_start,
                                    *range_end,
                                    wrapper.seq_index(),
                                    query.effective_merge_distance(),
                                    query.merge_strands_for_output(resolved_format),
                                );

                                if query_intervals.is_empty() {
                                    write_graph_output_and_render(
                                        "H\tVN:Z:1.0\n",
                                        resolved_format,
                                        &target_output_prefix,
                                        output_ext,
                                        &reference_names,
                                        &graph_render,
                                        &graph_report,
                                        bed_graph_dir.as_deref(),
                                        name,
                                        common.threads.get(),
                                    )?;
                                    info!(
                                        "Syng query complete: {} ({}:{}-{}) in {}",
                                        name,
                                        target_name,
                                        range_start,
                                        range_end,
                                        format_duration(target_query_start.elapsed())
                                    );
                                    continue;
                                }

                                let gfa_output = impg::dispatch_gfa_engine(
                                    &wrapper,
                                    &query_intervals,
                                    sequence_index.as_ref().unwrap(),
                                    scoring_params,
                                    &engine_opts,
                                )?;
                                write_graph_output_and_render(
                                    &gfa_output,
                                    resolved_format,
                                    &target_output_prefix,
                                    output_ext,
                                    &reference_names,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    name,
                                    common.threads.get(),
                                )?;
                            }
                        }
                        "fasta" => {
                            let seq_idx = sequence_index.as_ref().unwrap();
                            let intervals = if use_boundary_realign {
                                impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                    wrapper.syng_index(),
                                    target_name,
                                    *range_start as u64,
                                    *range_end as u64,
                                    syng_padding,
                                    syng_max_depth,
                                    syng_extension,
                                    syng_extend_budget,
                                    syng_min_chain_anchors,
                                    syng_min_chain_fraction,
                                    syng_seed_filter,
                                    query.effective_merge_distance(),
                                    syng_max_chain_gap,
                                    syng_min_chain_ratio,
                                    seq_idx,
                                )?
                            } else {
                                query_raw_syng(
                                    target_name,
                                    *range_start,
                                    *range_end,
                                    syng_padding,
                                    syng_extension,
                                )?
                            };
                            // Same merge, header and wrapping as the alignment backend
                            let mut results = syng_intervals_to_adjusted(
                                &intervals,
                                target_name,
                                *range_start,
                                *range_end,
                                wrapper.seq_index(),
                            );
                            output_results_fasta(
                                &wrapper,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "fa")?,
                                seq_idx,
                                &name,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("fasta"),
                                gfa_maf_fasta.reverse_complement,
                            )?;
                        }
                        "gbwt" => {
                            let seq_idx = sequence_index.as_ref().unwrap();
                            let intervals = if use_boundary_realign {
                                impg::syng_transitive::query_transitive_ext_with_seed_filter(
                                    wrapper.syng_index(),
                                    target_name,
                                    *range_start as u64,
                                    *range_end as u64,
                                    syng_padding,
                                    syng_max_depth,
                                    syng_extension,
                                    syng_extend_budget,
                                    syng_min_chain_anchors,
                                    syng_min_chain_fraction,
                                    syng_seed_filter,
                                    query.effective_merge_distance(),
                                    syng_max_chain_gap,
                                    syng_min_chain_ratio,
                                    seq_idx,
                                )?
                            } else {
                                query_raw_syng(
                                    target_name,
                                    *range_start,
                                    *range_end,
                                    syng_padding,
                                    syng_extension,
                                )?
                            };
                            let gbwt_prefix = target_output_prefix.as_ref().unwrap();

                            // Fetch sequences for all intervals
                            let fetched: Vec<(String, Vec<u8>)> = intervals
                                .iter()
                                .map(|iv| {
                                    let sequence = seq_idx.fetch_sequence(
                                        &iv.genome,
                                        iv.start as i32,
                                        iv.end as i32,
                                    )?;
                                    let seq_name = format!(
                                        "{}:{}-{}({})",
                                        iv.genome, iv.start, iv.end, iv.strand
                                    );
                                    Ok((seq_name, sequence))
                                })
                                .collect::<io::Result<Vec<_>>>()?;

                            let seq_refs: Vec<(String, &[u8])> = fetched
                                .iter()
                                .map(|(name, seq)| (name.clone(), seq.as_slice()))
                                .collect();

                            wrapper
                                .syng_index()
                                .build_region_gbwt(&seq_refs, gbwt_prefix)?;
                            info!(
                                "Wrote region GBWT: {}.1gbwt + {}.1khash",
                                gbwt_prefix, gbwt_prefix
                            );
                        }
                        _ => unreachable!(),
                    }
                    info!(
                        "Syng query complete: {} ({}:{}-{}) in {}",
                        name,
                        target_name,
                        range_start,
                        range_end,
                        format_duration(target_query_start.elapsed())
                    );
                }
                flush_streams(streams)?;
                // Skip the rest of the normal query path
            } else {
                // ─── Normal (alignment-based) query path ──────────────────────

                // Resolve alignment files once (handles process substitution inputs)
                let alignment_files = resolve_alignment_files(&alignment)?;

                // Early validation for approximate mode (before expensive operations)
                if query.approximate {
                    // Check that all alignment files are tracepoint-based (.1aln or .tpa)
                    let non_tracepoint_files: Vec<&String> = alignment_files
                        .iter()
                        .filter(|f| !f.ends_with(".1aln") && !f.ends_with(".tpa"))
                        .collect();

                    if !non_tracepoint_files.is_empty() {
                        return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "--approximate mode only works with tracepoint alignment files (.1aln or .tpa), found {} incompatible files.",
                            non_tracepoint_files.len()
                        ),
                    ));
                    }

                    validate_approximate_mode_min_length(
                        query.transitive_opts.min_transitive_len,
                        query.transitive,
                    )?;
                }

                // Extract sequence files before consuming gfa_maf_fasta
                let sequence_files_for_impg = gfa_maf_fasta.sequence.resolve_sequence_files()?;

                // Load subset filter if provided
                let subset_filter = load_subset_filter_if_provided(&query.subset_sequence_list)?;

                // Initialize impg after validation but before target range validation (which needs seq_index)
                let impg = initialize_index(
                    &common,
                    &alignment,
                    alignment_files.as_slice(),
                    sequence_files_for_impg,
                    query.approximate,
                )?;

                // Parse engine spec early (engine + optional partition size)
                let parsed_gfa_engine = engine_cli.parse_engine()?;
                let parsed_engine = parsed_gfa_engine.engine;
                let parsed_partition_size = parsed_gfa_engine.partition_size;

                // For size validation, flat POA on "gfa" needs the same limit as the old "gfa-poa"
                let size_check_format = if matches!(output_format.as_str(), "gfa" | "vcf")
                    && parsed_engine == GfaEngine::Poa
                {
                    "gfa-poa"
                } else {
                    &output_format
                };

                // Parse and validate all target ranges, tracking which parameter was used
                let (target_ranges, from_range_param) = if let Some(target_range_str) =
                    &query.target_range
                {
                    let (target_name, target_range, name) = if target_range_str.contains(':') {
                        partition::parse_target_range(target_range_str)?
                    } else {
                        // No interval specified: use the whole sequence [0, len)
                        let seq_name = target_range_str;
                        let seq_id = impg.seq_index().get_id(seq_name).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::NotFound,
                                format!("Sequence '{seq_name}' not found in index"),
                            )
                        })?;
                        let seq_len = impg.seq_index().get_len_from_id(seq_id).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("Could not get length for sequence '{seq_name}'"),
                            )
                        })? as i32;
                        let name = format!("{}:{}-{}", seq_name, 0, seq_len);
                        (seq_name.to_string(), (0, seq_len), name)
                    };
                    // Validate sequence exists and range is within bounds
                    validate_sequence_range(
                        &target_name,
                        target_range.0,
                        target_range.1,
                        impg.seq_index(),
                    )?;
                    validate_range_min_length(
                        target_range.0,
                        target_range.1,
                        &name,
                        query.transitive_opts.effective_min_transitive_len(),
                    )?;
                    // Skip region size validation when --partition-size is set (each sub-window is within limits)
                    if parsed_partition_size.is_none() {
                        validate_region_size(
                            target_range.0,
                            target_range.1,
                            size_check_format,
                            query.effective_merge_distance(),
                            gfa_maf_fasta.force_large_region,
                        )?;
                    }
                    (vec![(target_name, target_range, name)], true)
                } else if let Some(target_bed) = &query.target_bed {
                    let targets = partition::parse_bed_file(target_bed)?;
                    // Validate all entries in the BED file
                    for (seq_name, (start, end), name) in &targets {
                        validate_sequence_range(seq_name, *start, *end, impg.seq_index())?;
                        validate_range_min_length(
                            *start,
                            *end,
                            name,
                            query.transitive_opts.effective_min_transitive_len(),
                        )?;
                        // Skip region size validation when --partition-size is set
                        if parsed_partition_size.is_none() {
                            validate_region_size(
                                *start,
                                *end,
                                size_check_format,
                                query.effective_merge_distance(),
                                gfa_maf_fasta.force_large_region,
                            )?;
                        }
                    }
                    (targets, false)
                } else {
                    unreachable!(
                        "Already validated that either target_range or target_bed is present"
                    );
                };

                // Resolve output format based on 'auto' and parameter used
                let resolved_output_format = if output_format == "auto" {
                    if from_range_param {
                        "bed"
                    } else {
                        "bedpe"
                    }
                } else {
                    output_format.as_str()
                };
                if graph_render.requested() && !matches!(resolved_output_format, "gfa" | "vcf") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--render-graph is only supported with query graph output (-o gfa or -o vcf)",
                    ));
                }
                if graph_report.requested() && !matches!(resolved_output_format, "gfa" | "vcf") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--describe-graph is only supported with query graph output (-o gfa or -o vcf)",
                    ));
                }

                // Validate --approximate mode output format compatibility
                if query.approximate
                    && resolved_output_format != "bed"
                    && resolved_output_format != "bedpe"
                {
                    return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "--approximate mode is only compatible with 'bed' and 'bedpe' output formats, not '{}'",
                        resolved_output_format
                    ),
                ));
                }

                // Validate gbwt output requires -O prefix
                if resolved_output_format == "gbwt" && output_prefix.is_none() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Output prefix (-O) is required for 'gbwt' output format",
                    ));
                }
                let bed_graph_dir = bed_graph_output_dir(
                    &output_prefix,
                    resolved_output_format,
                    &query.target_bed,
                )?;
                if let Some(dir) = &bed_graph_dir {
                    info!(
                    "BED graph output: writing one {} per BED row under {} using BED column 4 names",
                    resolved_output_format,
                    dir.display()
                );
                }

                // Extract reverse_complement before moving gfa_maf_fasta
                let reverse_complement = gfa_maf_fasta.reverse_complement;

                // Setup POA/sequence resources
                let (sequence_index, scoring_params) = gfa_maf_fasta.setup_output_resources(
                    resolved_output_format,
                    query.original_sequence_coordinates,
                    alignment_files.as_slice(),
                    query.approximate,
                    engine_cli.poa_scoring_str(),
                )?;

                // Process all target ranges in a unified loop. Text outputs
                // keep one stream per extension, so every BED row lands in it.
                if region_filter.pair_merge.is_some() && matches!(resolved_output_format, "paf" | "fasta+paf") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--pair-merge rows have no single alignment, so they cannot be written as PAF",
                    ));
                }
                info!("Querying target ranges");
                let mut streams: FxHashMap<&'static str, Box<dyn Write>> = FxHashMap::default();
                for (target_name, target_range, name) in target_ranges {
                    let target_query_start = Instant::now();
                    let target_output_prefix =
                        output_prefix_for_target(&output_prefix, bed_graph_dir.as_deref(), &name);
                    info!(
                        "Query: {} ({}:{}-{})",
                        name, target_name, target_range.0, target_range.1
                    );
                    let mut results = perform_query(
                        &impg,
                        &target_name,
                        target_range,
                        matches!(resolved_output_format, "paf" | "bedpe" | "fasta+paf"), // Store CIGAR for PAF output
                        query.min_result_identity,
                        query.min_output_length,
                        query.transitive,
                        query.transitive_opts.transitive_dfs,
                        &query.transitive_opts,
                        sequence_index.as_ref(),
                        query.approximate,
                        subset_filter.as_ref(),
                        output_composes_strand(resolved_output_format),
                    )?;
                    if region_filter.requested() {
                        let c = impg::region_filter::filter_region(
                            &mut results,
                            |id| impg.seq_index().get_name(id).unwrap_or_default().to_string(),
                            target_range,
                            exclude_bed.as_ref(),
                            region_filter.pair_merge,
                            region_filter.span_flanks,
                        );
                        info!(
                            "Region filter {}: {} results, {} excluded, {} merged into others, {} not spanning both ends, {} kept",
                            name, c.input, c.excluded, c.merged, c.not_spanning, c.kept
                        );
                    }

                    // Output results based on the resolved format
                    match resolved_output_format {
                        "bed" => {
                            // BED format - include the first element
                            output_results_bed(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "bed")?,
                                &name,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("bed"),
                                query.original_sequence_coordinates,
                            )?;
                        }
                        "bedpe" => {
                            // Skip the first element (the input range) for BEDPE output
                            results.remove(0);
                            output_results_bedpe(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "bedpe")?,
                                &name,
                                query.effective_merge_distance(),
                                query.original_sequence_coordinates,
                            )?;
                        }
                        "paf" => {
                            // Skip the first element (the input range) for PAF output
                            results.remove(0);
                            output_results_paf(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "paf")?,
                                &name,
                                query.effective_merge_distance(),
                                query.original_sequence_coordinates,
                                sequence_index.as_ref(),
                            )?;
                        }
                        "gfa" => {
                            let engine_opts = engine_cli.build(common.threads.get())?;
                            if engine_opts.partition_size.is_some() && region_filter.requested() {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    "the region filter options do not support partition windows",
                                ));
                            }
                            if let Some(ps) = engine_opts.partition_size {
                                // Partitioned mode: split query region into sub-windows
                                output_results_graph_partitioned(
                                    &impg,
                                    &target_output_prefix,
                                    sequence_index.as_ref().unwrap(),
                                    scoring_params,
                                    &engine_opts,
                                    &target_name,
                                    target_range,
                                    ps,
                                    &query,
                                    subset_filter.as_ref(),
                                    "gfa",
                                    &[],
                                    &name,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    common.threads.get(),
                                )?;
                            } else {
                                output_results_graph(
                                    &impg,
                                    &mut results,
                                    &target_output_prefix,
                                    sequence_index.as_ref().unwrap(),
                                    "gfa",
                                    &[],
                                    &name,
                                    query.effective_merge_distance(),
                                    query.merge_strands_for_output("gfa"),
                                    scoring_params,
                                    &engine_opts,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    common.threads.get(),
                                )?;
                            }
                        }
                        "vcf" => {
                            let engine_opts = engine_cli.build(common.threads.get())?;
                            let reference_names = vcf_reference_names(&name, &target_name);
                            if engine_opts.partition_size.is_some() && region_filter.requested() {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    "the region filter options do not support partition windows",
                                ));
                            }
                            if let Some(ps) = engine_opts.partition_size {
                                output_results_graph_partitioned(
                                    &impg,
                                    &target_output_prefix,
                                    sequence_index.as_ref().unwrap(),
                                    scoring_params,
                                    &engine_opts,
                                    &target_name,
                                    target_range,
                                    ps,
                                    &query,
                                    subset_filter.as_ref(),
                                    "vcf",
                                    &reference_names,
                                    &name,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    common.threads.get(),
                                )?;
                            } else {
                                output_results_graph(
                                    &impg,
                                    &mut results,
                                    &target_output_prefix,
                                    sequence_index.as_ref().unwrap(),
                                    "vcf",
                                    &reference_names,
                                    &name,
                                    query.effective_merge_distance(),
                                    query.merge_strands_for_output("vcf"),
                                    scoring_params,
                                    &engine_opts,
                                    &graph_render,
                                    &graph_report,
                                    bed_graph_dir.as_deref(),
                                    common.threads.get(),
                                )?;
                            }
                        }
                        "maf" => {
                            output_results_maf(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "maf")?,
                                sequence_index.as_ref().unwrap(),
                                &name,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("maf"),
                                scoring_params.unwrap(),
                            )?;
                        }
                        "fasta" => {
                            output_results_fasta(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "fa")?,
                                sequence_index.as_ref().unwrap(),
                                &name,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("fasta"),
                                reverse_complement,
                            )?;
                        }
                        "fasta+paf" => {
                            // The PAF takes the homologs before the FASTA
                            // merge reorders `results` in place.
                            let mut paf_results = results[1..].to_vec();
                            output_results_fasta(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "fa")?,
                                sequence_index.as_ref().unwrap(),
                                &name,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("fasta"),
                                reverse_complement,
                            )?;
                            output_results_paf(
                                &impg,
                                &mut paf_results,
                                output_stream(&mut streams, &target_output_prefix, "paf")?,
                                &name,
                                query.effective_merge_distance(),
                                query.original_sequence_coordinates,
                                sequence_index.as_ref(),
                            )?;
                        }
                        "fasta-aln" => {
                            output_results_fasta_aln(
                                &impg,
                                &mut results,
                                output_stream(&mut streams, &target_output_prefix, "fa")?,
                                sequence_index.as_ref().unwrap(),
                                name.clone(),
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("fasta-aln"),
                                scoring_params.unwrap(),
                            )?;
                        }
                        "gbwt" => {
                            let seq_idx = sequence_index.as_ref().unwrap();
                            let gbwt_prefix = target_output_prefix.as_ref().ok_or_else(|| {
                                io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    "Output prefix (-O) is required for 'gbwt' output format",
                                )
                            })?;

                            // Merge intervals before fetching
                            merge_query_adjusted_intervals(
                                &mut results,
                                query.effective_merge_distance(),
                                query.merge_strands_for_output("gbwt"),
                            );

                            // Fetch sequences for all result intervals
                            let fetched: Vec<(String, Vec<u8>)> = results
                                .iter()
                                .map(|(qi, _, _)| {
                                    let qname = impg.seq_index().get_name(qi.metadata).unwrap();
                                    let (start, end, strand) = if qi.first <= qi.last {
                                        (qi.first, qi.last, '+')
                                    } else {
                                        (qi.last, qi.first, '-')
                                    };
                                    let sequence = seq_idx.fetch_sequence(qname, start, end)?;
                                    let seq_name =
                                        format!("{}:{}-{}({})", qname, start, end, strand);
                                    Ok((seq_name, sequence))
                                })
                                .collect::<io::Result<Vec<_>>>()?;

                            let seq_refs: Vec<(String, &[u8])> = fetched
                                .iter()
                                .map(|(name, seq)| (name.clone(), seq.as_slice()))
                                .collect();

                            // Build region GBWT using default syncmer params
                            let region_index =
                                impg::syng::SyngIndex::new(impg::syng::SyncmerParams::default());
                            region_index.build_region_gbwt(&seq_refs, gbwt_prefix)?;
                            info!(
                                "Wrote region GBWT: {}.1gbwt + {}.1khash",
                                gbwt_prefix, gbwt_prefix
                            );
                        }
                        _ => {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!("Invalid output format: {resolved_output_format}"),
                            ));
                        }
                    }
                    info!(
                        "Query complete: {} ({}:{}-{}) in {}",
                        name,
                        target_name,
                        target_range.0,
                        target_range.1,
                        format_duration(target_query_start.elapsed())
                    );
                }
                flush_streams(streams)?;
            } // end of else (normal query path)
        }
        Args::Refine {
            alignment,
            syng,
            refine,
            common,
        } => {
            initialize_threads_and_log(&common);
            refine.validate()?;
            refine.query.validate_merge_distance("refine")?;

            if let Some(syng_prefix) = resolve_syng_prefix(&alignment) {
                // The one-hop syng query of `impg query` gives each homolog
                // with the span of the region it covers; options of the
                // alignment backend have no meaning on it.
                let unsupported: Vec<&str> = [
                    (refine.query.approximate, "--approximate"),
                    (refine.query.transitive, "-x/--transitive"),
                    (
                        refine.query.transitive_opts.transitive_dfs,
                        "--transitive-dfs",
                    ),
                    (
                        refine.query.min_result_identity.is_some(),
                        "--min-result-identity",
                    ),
                ]
                .into_iter()
                .filter_map(|(set, name)| set.then_some(name))
                .collect();
                if !unsupported.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "refine on a SYNG index does not support {}",
                            unsupported.join(", ")
                        ),
                    ));
                }
                let seed_filter = syng.seed_filter()?;
                let sequence_index = refine.sequence.build_sequence_index()?.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Sequence files are required for refine on a SYNG index (boundary realignment of each homolog). Use --sequence-files or --sequence-list",
                    )
                })?;
                info!("Loading syng index from prefix: {}", syng_prefix);
                let syng_index = impg::syng::SyngIndex::load(
                    &syng_prefix,
                    impg::syng::SyncmerParams::default(),
                )?;
                let seq_index = syng_index.build_seq_index();
                let wrapper = impg::SyngImpgWrapper::new(syng_index, seq_index, syng.syng_padding);
                let syng_refine = refine::SyngRefine {
                    sequence_index: &sequence_index,
                    padding: syng.syng_padding,
                    extension: syng.syng_extension,
                    extend_budget: syng.syng_extend_budget,
                    min_chain_anchors: syng.syng_min_chain_anchors,
                    min_chain_fraction: syng.syng_min_chain_fraction,
                    seed_filter,
                    max_chain_gap: syng.syng_max_chain_gap,
                    min_chain_ratio: syng.syng_min_chain_ratio,
                };
                run_refine_command(&wrapper, &refine, Some(syng_refine))?;
            } else {
                let alignment_files = resolve_alignment_files(&alignment)?;
                let sequence_files = refine.sequence.resolve_sequence_files()?;

                if refine.query.approximate {
                    // Approximate mode interpolates from the tracepoint boundaries
                    // and never reads a CIGAR, so it needs tracepoint input and no
                    // sequence files.
                    let non_tracepoint_files: Vec<&String> = alignment_files
                        .iter()
                        .filter(|f| !f.ends_with(".1aln") && !f.ends_with(".tpa"))
                        .collect();
                    if !non_tracepoint_files.is_empty() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!(
                                "--approximate mode only works with tracepoint alignment files (.1aln or .tpa), found {} incompatible files in refine.",
                                non_tracepoint_files.len()
                            ),
                        ));
                    }
                } else {
                    // Check if we have .1aln files and validate sequence files are provided
                    let has_onealn_files = alignment_files.iter().any(|f| f.ends_with(".1aln"));
                    if has_onealn_files && sequence_files.is_empty() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "Sequence files (FASTA or AGC) are required for the 'refine' command with .1aln alignment files to convert tracepoints to CIGAR strings. Use --sequence-files or --sequence-list"
                                .to_string(),
                        ));
                    }
                }

                let impg = initialize_index(
                    &common,
                    &alignment,
                    alignment_files.as_slice(),
                    sequence_files,
                    refine.query.approximate,
                )?;
                run_refine_command(&impg, &refine, None)?;
            }
        }
        Args::Similarity {
            common,
            alignment,
            syng,
            query,
            gfa_maf_fasta,
            distances,
            all,
            delim,
            delim_pos,
            pca,
            pca_components,
            pca_measure,
            polarize_n_prev,
            polarize_guide_samples,
            engine_cli,
            fast,
            fast_kmer_size,
            fast_sketch_size,
        } => {
            initialize_threads_and_log(&common);
            query.validate_merge_distance("similarity")?;

            // Validate delim_pos
            if delim_pos < 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--delim-pos must be greater than 0",
                ));
            }

            if pca {
                // Validate components
                if pca_components == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Number of components must be greater than 0",
                    ));
                }

                // Validate pca_measure
                if !["jaccard", "cosine", "dice"].contains(&pca_measure.as_str()) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "Invalid PCA similarity measure '{pca_measure}'. Must be one of: jaccard, cosine, dice"
                        ),
                    ));
                }
            }

            // Check that either --target-range or --target-bed is provided
            if query.target_range.is_none() && query.target_bed.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Either --target-range or --target-bed must be provided",
                ));
            }

            // Validate --fast-specific parameters before doing any expensive work
            if fast {
                if fast_kmer_size == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--fast-kmer-size must be greater than 0",
                    ));
                }
                if fast_sketch_size == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--fast-sketch-size must be greater than 0",
                    ));
                }
            }

            // Parse engine spec early
            let parsed_gfa_engine = engine_cli.parse_engine()?;
            let parsed_engine = parsed_gfa_engine.engine;
            let parsed_partition_size = parsed_gfa_engine.partition_size;

            if parsed_partition_size.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Partitioned mode is not yet supported for the similarity command",
                ));
            }

            if !fast {
                if parsed_engine == GfaEngine::Seqwish || parsed_engine == GfaEngine::Pggb {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "The 'seqwish' and 'pggb' engines are not yet implemented for the similarity command. Use 'poa' or --fast.",
                    ));
                }
                engine_cli.validate_engine_params(parsed_engine)?;
            }

            // Resolve alignment files once (supports process substitution inputs)
            let alignment_files = resolve_alignment_files(&alignment)?;

            // Extract fields and resolve sequence files before moving gfa_maf_fasta
            let force_large_region = gfa_maf_fasta.force_large_region;
            let sequence_files_for_impg = gfa_maf_fasta.sequence.resolve_sequence_files()?;

            // Setup sequence resources (always needed).
            // POA scoring is parsed regardless; it's dropped in --fast mode.
            let (sequence_index, scoring_params) = gfa_maf_fasta.setup_output_resources(
                "gfa",
                false,
                alignment_files.as_slice(),
                false,
                engine_cli.poa_scoring_str(),
            )?;
            let sequence_index = sequence_index.unwrap(); // Safe since "gfa" always requires sequence files
            let scoring_params = scoring_params.unwrap(); // Safe since "gfa" always requires POA scoring

            // Build the similarity engine descriptor.
            let similarity_engine = if fast {
                similarity::SimilarityEngine::Mash {
                    kmer_k: fast_kmer_size,
                    sketch_cap: fast_sketch_size,
                }
            } else {
                similarity::SimilarityEngine::Poa {
                    scoring: scoring_params,
                }
            };

            let subset_filter = load_subset_filter_if_provided(&query.subset_sequence_list)?;

            let output = SimilarityOutput {
                engine: similarity_engine,
                distances,
                all,
                delim,
                delim_pos,
                pca,
                pca_components,
                pca_measure,
                polarize_n_prev,
                polarize_guide_samples,
            };
            if let Some(syng_prefix) = resolve_syng_prefix(&alignment) {
                // The homologs of `impg query` on the SYNG index (one-hop,
                // or its transitive query with -x)
                if query.approximate {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--approximate needs tracepoint alignments (.1aln or .tpa), not a SYNG index",
                    ));
                }
                let (wrapper, params) = syng.load_one_hop(&syng_prefix, &sequence_index)?;
                let index = impg::syng_one_hop::SyngOneHopIndex::new(
                    &wrapper,
                    params,
                    query.effective_merge_distance(),
                );
                run_similarity_command(
                    &index,
                    &query,
                    force_large_region,
                    &sequence_index,
                    subset_filter.as_ref(),
                    output,
                )?;
            } else {
                // Initialize impg after validation but before target range validation (which needs seq_index)
                let impg = initialize_index(
                    &common,
                    &alignment,
                    alignment_files.as_slice(),
                    sequence_files_for_impg,
                    false,
                )?;
                run_similarity_command(
                    &impg,
                    &query,
                    force_large_region,
                    &sequence_index,
                    subset_filter.as_ref(),
                    output,
                )?;
            }
        }
        Args::Genotype { command } => match command {
            GenotypeCommand::Cos {
                index,
                graph,
                render_bundle,
                pack,
                proj,
                target_range,
                target_path,
                pack_feature_space,
                pack_graph_id,
                graph_feature_id_mode,
                graph_contribution_model,
                node_mask,
                node_weight,
                gaf,
                no_edge_features,
                candidate_mode,
                ploidy,
                top_n,
                candidate_top_k,
                max_combinations,
                syng_padding,
                syng_extension,
                min_anchors,
                min_span_fraction,
                min_anchor_ratio,
                keep_shared_nodes,
                emit_report,
                sequence,
                engine_cli,
                output,
                common,
            } => {
                initialize_threads_and_log(&common);
                let loaded_render_bundle = render_bundle
                    .as_deref()
                    .map(impg::render_bundle::load_bundle)
                    .transpose()?;
                let sequence_files_supplied = !sequence.resolve_sequence_files()?.is_empty();
                let render_feature_space = loaded_render_bundle
                    .as_ref()
                    .map(|bundle| bundle.manifest.feature_space.as_str());
                let render_is_graph = render_feature_space
                    .is_some_and(|space| matches!(space, "gfa-segment" | "variation-graph-node"));
                let dynamic_query_graph =
                    graph.is_none() && render_bundle.is_none() && sequence_files_supplied;
                let use_graph_backend = graph.is_some() || render_is_graph || dynamic_query_graph;

                enum CosBackend<'a> {
                    Syng(genotype::SyngCosigtConfig<'a>),
                    Graph(genotype::GraphCosigtConfig<'a>),
                }

                let query_gfa_storage: String;
                let query_build_command_storage: String;
                let syng_prefix_storage: String;
                let syng_target_range_storage: String;

                let pack_path: String;
                let backend = if use_graph_backend {
                    let graph_projection = if let Some(path) = proj.as_deref() {
                        Some(impg::projection::converter::load_gfa_projection_bundle(
                            path,
                        )?)
                    } else {
                        None
                    };
                    if let Some(projection) = &graph_projection {
                        if !matches!(
                            projection.feature_space.as_str(),
                            "gfa-segment" | "variation-graph-node"
                        ) {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!(
                                    "projection feature_space '{}' is not a graph genotype feature space",
                                    projection.feature_space
                                ),
                            ));
                        }
                        if projection.contribution_model != graph_contribution_model.as_str() {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidInput,
                                format!(
                                    "projection contribution_model '{}' does not match requested --graph-contribution-model '{}'",
                                    projection.contribution_model,
                                    graph_contribution_model.as_str()
                                ),
                            ));
                        }
                    }
                    pack_path = if let Some(pack) = pack {
                        pack
                    } else if let Some(projection) = &graph_projection {
                        projection.pack_path.to_string_lossy().to_string()
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "GFA graph genotype requires --pack or --proj",
                        ));
                    };

                    let graph_source = if let Some(graph_path) = graph.as_deref() {
                        genotype::GraphSource::Gfa { path: graph_path }
                    } else if let Some(render_path) = render_bundle.as_deref() {
                        genotype::GraphSource::RenderBundle { path: render_path }
                    } else {
                        let index_path = index.as_deref().ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                "dynamic graph genotype requires --index",
                            )
                        })?;
                        let target = target_range.as_deref().ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidInput,
                                "dynamic graph genotype requires --target-range",
                            )
                        })?;
                        let (gfa, build_command) = build_genotype_query_gfa(
                            index_path,
                            target,
                            &sequence,
                            &engine_cli,
                            common.threads.get(),
                            syng_padding,
                            syng_extension,
                        )?;
                        query_gfa_storage = gfa;
                        query_build_command_storage = build_command;
                        genotype::GraphSource::Query {
                            gfa: query_gfa_storage.as_str(),
                            description: "syng",
                            build_command: Some(query_build_command_storage.as_str()),
                            default_target_path: Some(target),
                        }
                    };
                    let effective_target_path = target_path.as_deref().or(target_range.as_deref());
                    CosBackend::Graph(genotype::GraphCosigtConfig {
                        graph_source,
                        pack_path: &pack_path,
                        target_path: effective_target_path,
                        pack_feature_space: pack_feature_space.as_deref(),
                        pack_graph_id: pack_graph_id.as_deref(),
                        feature_id_mode: graph_feature_id_mode,
                        contribution_model: graph_contribution_model,
                        node_mask,
                        node_weight,
                        edge_gaf: if no_edge_features { None } else { gaf.as_deref() },
                        emit_report_path: emit_report.as_deref(),
                        ploidy,
                        top_n,
                        candidate_top_k: candidate_top_k.unwrap_or(0),
                        max_combinations,
                    })
                } else {
                    if gaf.is_some() {
                        return Err(io::Error::new(io::ErrorKind::InvalidInput, "--gaf needs the graph backend (--graph)"));
                    }
                    let (syng_prefix, resolved_target_range) = if let Some(bundle) =
                        &loaded_render_bundle
                    {
                        if bundle.manifest.feature_space != "syng-syncmer-node" {
                            return Err(io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    format!(
                                        "impg genotype cos can consume syng-native render bundles and gfa-segment render bundles; bundle feature_space is '{}'",
                                        bundle.manifest.feature_space
                                    ),
                                ));
                        }
                        (
                            bundle.syng_prefix_path()?.to_string_lossy().to_string(),
                            bundle.rendered_target_range(target_range.as_deref())?,
                        )
                    } else {
                        let index = index.ok_or_else(|| {
                                io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    "impg genotype cos requires --index, --graph, --render-bundle, or --sequence-files for dynamic graph construction",
                                )
                            })?;
                        let target_range = target_range.ok_or_else(|| {
                                io::Error::new(
                                    io::ErrorKind::InvalidInput,
                                    "impg genotype cos requires --target-range, --target-path, or --render-bundle",
                                )
                            })?;
                        (detect_syng_prefix(&index).unwrap_or(index), target_range)
                    };
                    syng_prefix_storage = syng_prefix;
                    syng_target_range_storage = resolved_target_range;
                    let syng_prefix = syng_prefix_storage.as_str();
                    let resolved_target_range = syng_target_range_storage.as_str();
                    let projection = if let Some(path) = proj.as_deref() {
                        Some(impg::projection::load(path)?)
                    } else {
                        None
                    };
                    if let Some(projection) = &projection {
                        if projection.syng_prefix != syng_prefix {
                            warn!(
                                "Projection was built against syng prefix '{}', current index is '{}'",
                                projection.syng_prefix, syng_prefix
                            );
                        }
                    }
                    pack_path = if let Some(pack) = pack.as_deref() {
                        pack.to_string()
                    } else if let Some(projection) = &projection {
                        projection.pack_path.to_string_lossy().to_string()
                    } else {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "impg genotype cos requires --pack or --proj",
                        ));
                    };
                    CosBackend::Syng(genotype::SyngCosigtConfig {
                        syng_prefix,
                        pack_path: &pack_path,
                        target_range: resolved_target_range,
                        emit_report_path: emit_report.as_deref(),
                        candidate_mode,
                        ploidy,
                        top_n,
                        candidate_top_k: candidate_top_k.unwrap_or(200),
                        max_combinations,
                        syng_padding,
                        syng_extension,
                        min_anchors,
                        min_span_fraction,
                        min_anchor_ratio,
                        keep_shared_nodes,
                        node_weight,
                    })
                };

                #[cfg(unix)]
                let saved_stdout = silence_stdout_for_process()?;
                #[cfg(not(unix))]
                silence_stdout_for_process()?;

                if let Some(path) = output {
                    let mut out = create_map_output_writer(&path)?;
                    match &backend {
                        CosBackend::Syng(config) => genotype::run_syng_cosigt(&mut out, config)?,
                        CosBackend::Graph(config) => genotype::run_graph_cosigt(&mut out, config)?,
                    }
                    out.flush()?;
                    #[cfg(unix)]
                    unsafe {
                        libc::close(saved_stdout);
                    }
                } else {
                    let mut out = Vec::new();
                    match &backend {
                        CosBackend::Syng(config) => genotype::run_syng_cosigt(&mut out, config)?,
                        CosBackend::Graph(config) => genotype::run_graph_cosigt(&mut out, config)?,
                    }
                    #[cfg(unix)]
                    {
                        write_all_to_fd(saved_stdout, &out)?;
                        unsafe {
                            libc::close(saved_stdout);
                        }
                    }
                    #[cfg(not(unix))]
                    {
                        let mut stdout = io::stdout();
                        stdout.write_all(&out)?;
                        stdout.flush()?;
                    }
                }
            }
        },
        Args::Recruit {
            alignment,
            reference,
            regions,
            sequences,
            out_dir,
            kmer,
            min_matches,
            common,
        } => {
            initialize_threads_and_log(&common);
            impg::commands::recruit::recruit(&impg::commands::recruit::RecruitConfig {
                alignment: Path::new(&alignment),
                reference: Path::new(&reference),
                regions: Path::new(&regions),
                sequences: Path::new(&sequences),
                out_dir: Path::new(&out_dir),
                kmer,
                min_matches,
                threads: common.threads.get(),
            })?;
        }
        Args::Project {
            gfa,
            gaf,
            output_format,
            output,
            read_contributions,
            graph_feature_id_mode,
            graph_contribution_model,
            weight_queries,
            len_scale,
            common,
        } => {
            initialize_threads_and_log(&common);
            let output_format =
                impg::projection::converter::GfaProjectionOutputFormat::parse(&output_format)?;
            if output_format
                == impg::projection::converter::GfaProjectionOutputFormat::ProjectionBundle
                && read_contributions.is_some()
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--read-contributions is only used with -o pack-tsv; projection bundles write read-contributions.tsv inside the bundle",
                ));
            }
            let summary = impg::projection::converter::project_gaf_to_gfa(
                &impg::projection::converter::GfaProjectionConfig {
                    gfa_path: Path::new(&gfa),
                    gaf_path: Path::new(&gaf),
                    output_path: Path::new(&output),
                    output_format,
                    feature_id_mode: graph_feature_id_mode,
                    contribution_model: graph_contribution_model,
                    read_contributions_path: read_contributions.as_deref().map(Path::new),
                    weight_queries,
                    len_scale,
                },
            )?;
            info!(
                "Projected {} GAF record(s) ({} retained, {} contributed step(s)) into {} graph feature(s); pack={} graph_id={} feature_id_mode={} contribution_model={}",
                summary.total_records,
                summary.retained_records,
                summary.contributed_steps,
                summary.nonzero_features,
                summary.pack_path.display(),
                summary.graph_id,
                summary.feature_id_mode,
                summary.contribution_model
            );
        }
        Args::Infer {
            index,
            render_bundle,
            pack,
            proj,
            gaf,
            target_range,
            target_bed,
            partitions,
            window_size,
            merge_distance,
            starting_sequences_file,
            selection_mode,
            min_missing_size,
            min_boundary_distance,
            partition_syng_padding,
            partition_syng_min_chain_anchors,
            partition_syng_min_chain_fraction,
            no_rehome_singletons,
            score,
            candidate_mode,
            ploidy,
            top_n,
            candidate_top_k,
            max_combinations,
            syng_padding,
            syng_extension,
            min_anchors,
            min_span_fraction,
            min_anchor_ratio,
            keep_shared_nodes,
            node_weight,
            no_edge_features,
            output,
            stitch,
            phase_block_size,
            stitch_beam,
            switch_penalty,
            stitch_gap,
            read_link_weight,
            min_read_link_anchors,
            read_resync_bp,
            strict_stitch,
            emit_mosaic,
            emit_fasta,
            emit_gfa,
            sequence,
            common,
        } => {
            initialize_threads_and_log(&common);
            let loaded_render_bundle = render_bundle
                .as_deref()
                .map(impg::render_bundle::load_bundle)
                .transpose()?;
            if score != "cos" {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "unsupported infer --score '{}'; currently only 'cos' is supported",
                        score
                    ),
                ));
            }
            if window_size == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--window-size must be greater than 0",
                ));
            }

            let targets = if let Some(bundle) = &loaded_render_bundle {
                if bundle.manifest.feature_space != "syng-syncmer-node" {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "impg infer can consume syng-native render bundles; bundle feature_space is '{}'",
                            bundle.manifest.feature_space
                        ),
                    ));
                }
                if target_bed.is_some() || partitions.is_some() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "impg infer --render-bundle currently supports one source target range; omit -r to use the bundle target or provide -r",
                    ));
                }
                if emit_fasta.is_some() || emit_gfa.is_some() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "impg infer --render-bundle does not yet support --emit-fasta/--emit-gfa",
                    ));
                }
                let local_range = bundle.rendered_target_range(target_range.as_deref())?;
                vec![infer::parse_target_range(&local_range)?]
            } else if let Some(range) = target_range {
                vec![infer::parse_target_range(&range)?]
            } else if let Some(path) = target_bed {
                infer::parse_target_bed(&path)?
            } else if let Some(path) = partitions {
                infer::parse_partitions(&path, merge_distance.unwrap_or(0).max(0) as u64)?
            } else {
                Vec::new()
            };

            let discovery = if targets.is_empty() {
                let merge_distance = merge_distance.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "impg infer discovery mode requires -d/--merge-distance; provide --target-range, --target-bed, or --partitions to type explicit ranges",
                    )
                })?;
                if merge_distance < 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--merge-distance must be >= 0",
                    ));
                }
                validate_selection_mode(&selection_mode)?;
                Some(infer::PartitionDiscoveryConfig {
                    window_size,
                    merge_distance,
                    starting_sequences_file: starting_sequences_file.as_deref(),
                    selection_mode: &selection_mode,
                    min_missing_size,
                    min_boundary_distance,
                    syng_padding: partition_syng_padding,
                    syng_min_chain_anchors: partition_syng_min_chain_anchors,
                    syng_min_chain_fraction: partition_syng_min_chain_fraction,
                    rehome_singletons: !no_rehome_singletons,
                })
            } else {
                None
            };

            let syng_prefix = if let Some(bundle) = &loaded_render_bundle {
                bundle.syng_prefix_path()?.to_string_lossy().to_string()
            } else {
                let index = index.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "impg infer requires --index or --render-bundle",
                    )
                })?;
                detect_syng_prefix(&index).unwrap_or(index)
            };
            let projection = if let Some(path) = proj.as_deref() {
                Some(impg::projection::load(path)?)
            } else {
                None
            };
            if let Some(projection) = &projection {
                if projection.syng_prefix != syng_prefix {
                    warn!(
                        "Projection was built against syng prefix '{}', current index is '{}'",
                        projection.syng_prefix, syng_prefix
                    );
                }
            }
            let pack_path = if let Some(pack) = pack.as_deref() {
                pack.to_string()
            } else if let Some(projection) = &projection {
                projection.pack_path.to_string_lossy().to_string()
            } else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "impg infer requires --pack or --proj",
                ));
            };
            let gaf_path = gaf.or_else(|| {
                projection
                    .as_ref()
                    .and_then(|projection| projection.gaf_path.as_ref())
                    .map(|path| path.to_string_lossy().to_string())
            });
            if stitch_beam == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--stitch-beam must be greater than 0",
                ));
            }
            if phase_block_size > i32::MAX as usize {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--phase-block-size must fit in signed 32-bit coordinates",
                ));
            }
            if switch_penalty < 0.0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--switch-penalty must be >= 0",
                ));
            }
            if read_link_weight < 0.0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--read-link-weight must be >= 0",
                ));
            }
            if min_read_link_anchors == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--min-read-link-anchors must be greater than 0",
                ));
            }
            let sequence_index = if emit_fasta.is_some() || emit_gfa.is_some() {
                Some(sequence.build_sequence_index()?.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--emit-fasta/--emit-gfa require --sequence-files or --sequence-list",
                    )
                })?)
            } else {
                None
            };
            let config = infer::InferConfig {
                syng_prefix: &syng_prefix,
                pack_path: &pack_path,
                targets,
                discovery,
                candidate_mode,
                ploidy,
                top_n,
                candidate_top_k,
                max_combinations,
                syng_padding,
                syng_extension,
                min_anchors,
                min_span_fraction,
                min_anchor_ratio,
                keep_shared_nodes,
                node_weight,
                gaf_path: gaf_path.as_deref(),
                edge_features: !no_edge_features,
                stitch,
                phase_block_size,
                stitch_beam,
                switch_penalty,
                stitch_gap,
                read_link_weight,
                min_read_link_anchors,
                read_resync_bp,
                strict_stitch,
                emit_mosaic: emit_mosaic.as_deref(),
                emit_fasta: emit_fasta.as_deref(),
                emit_gfa: emit_gfa.as_deref(),
                sequence_index: sequence_index.as_ref(),
            };

            #[cfg(unix)]
            let saved_stdout = silence_stdout_for_process()?;
            #[cfg(not(unix))]
            silence_stdout_for_process()?;

            if let Some(path) = output {
                let mut out = create_map_output_writer(&path)?;
                infer::run_syng_pack_infer(&mut out, &config)?;
                out.flush()?;
                #[cfg(unix)]
                unsafe {
                    libc::close(saved_stdout);
                }
            } else {
                let mut out = Vec::new();
                infer::run_syng_pack_infer(&mut out, &config)?;
                #[cfg(unix)]
                {
                    write_all_to_fd(saved_stdout, &out)?;
                    unsafe {
                        libc::close(saved_stdout);
                    }
                }
                #[cfg(not(unix))]
                {
                    let mut stdout = io::stdout();
                    stdout.write_all(&out)?;
                    stdout.flush()?;
                }
            }
        }
        Args::Untangle {
            alignment,
            sequence,
            syng,
            untangle: opts,
            common,
        } => {
            initialize_threads_and_log(&common);
            let config = opts.config()?;
            let format = opts.output_format();
            info!(
                "Untangle: segmentation {}, -n {}{}, -j {}, --min-result-identity {}, --min-output-length {} bp, --max-self-coverage {}{}, output {}",
                match (&opts.cut_points_input, opts.window) {
                    (Some(path), _) => format!("from cut points file {path}"),
                    (None, Some(untangle::Window::Fixed(w))) => format!("fixed windows of {w} bp, -m {} bp", opts.merge_dist),
                    (None, Some(untangle::Window::Auto)) => format!("auto, -m {} bp", opts.merge_dist),
                    (None, None) => unreachable!("clap requires --window or --cut-points-input"),
                },
                config.n_best,
                if config.n_best == 0 { " (all)" } else { "" },
                config.min_jaccard,
                config
                    .min_result_identity
                    .map_or("none".to_string(), |v| v.to_string()),
                config.min_output_length,
                config.max_self_coverage,
                if config.max_self_coverage == 0.0 { " (off)" } else { "" },
                format.name()
            );

            let sequence_index = sequence.build_sequence_index()?;
            if let Some(syng_prefix) = resolve_syng_prefix(&alignment) {
                // Each homolog of the one-hop syng query is realigned to the
                // segment span it covers for the CIGAR that untangle scores.
                let sequence_index = sequence_index.as_ref().ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Sequence files are required for untangle on a SYNG index (realignment of each homolog). Use --sequence-files or --sequence-list",
                    )
                })?;
                let (wrapper, params) = syng.load_one_hop(&syng_prefix, sequence_index)?;
                let index = impg::syng_one_hop::SyngOneHopIndex::new(&wrapper, params, 0);
                run_untangle_command(&index, &opts, config, Some(sequence_index))?;
            } else {
                let alignment_files = resolve_alignment_files(&alignment)?;
                let sequence_files = sequence.resolve_sequence_files()?;
                if alignment_files
                    .iter()
                    .any(|f| f.ends_with(".1aln") || f.ends_with(".tpa"))
                    && sequence_files.is_empty()
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "Sequence files (FASTA or AGC) are required for 'untangle' with .1aln/.tpa alignment files to convert tracepoints to CIGAR strings. Use --sequence-files or --sequence-list",
                    ));
                }
                let impg = initialize_index(
                    &common,
                    &alignment,
                    alignment_files.as_slice(),
                    sequence_files,
                    false,
                )?;
                run_untangle_command(&impg, &opts, config, sequence_index.as_ref())?;
            }
        }
        Args::Stats {
            common,
            alignment,
            sequence,
            list_sequences,
        } => {
            initialize_threads_and_log(&common);
            let alignment_files = resolve_alignment_files(&alignment)?;
            let sequence_files = sequence.resolve_sequence_files()?;
            let impg = initialize_index(
                &common,
                &alignment,
                alignment_files.as_slice(),
                sequence_files,
                false,
            )?;

            if list_sequences {
                print_list_sequences(&impg);
            } else {
                print_stats(&impg);
            }
        }
        Args::Depth {
            alignment,
            sequence,
            syng,
            transitive,
            transitive_opts,
            fai_list,
            ref_sample,
            ref_only,
            min_seq_length,
            merge_adjacent,
            use_bfs,
            separator,
            output_prefix,
            window_size,
            samples,
            samples_file,
            stats,
            combined_output,
            merge_tolerance,
            target_range,
            target_bed,
            common,
        } => {
            initialize_threads_and_log(&common);
            let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidInput, msg);
            if separator.is_empty() {
                return Err(invalid("--separator must not be empty".to_string()));
            }
            if let Some(size) = window_size.filter(|&size| size <= 0) {
                return Err(invalid(format!(
                    "--window-size must be positive, got {size}"
                )));
            }
            let syng_prefix = resolve_syng_prefix(&alignment);
            let mut config = depth::DepthConfig {
                transitive,
                transitive_dfs: transitive_opts.transitive_dfs,
                max_depth: transitive_opts.max_depth,
                min_transitive_len: transitive_opts.effective_min_transitive_len(),
                min_distance_between_ranges: transitive_opts.min_distance_between_ranges,
                merge_adjacent,
                use_cigar_bfs: use_bfs,
                sequence_index: None,
                // A SYNG query finds the homologs of any sequence
                bidirectional_index: syng_prefix.is_some() || !alignment.unidirectional,
            };

            let regions = match (&target_range, &target_bed) {
                (Some(range), _) => Some(vec![partition::parse_target_range(range)?]),
                (None, Some(bed)) => Some(partition::parse_bed_file(bed)?),
                (None, None) => None,
            };
            let regions: Option<Vec<(String, (i32, i32))>> = regions.map(|regions| {
                regions
                    .into_iter()
                    .map(|(name, range, _)| (name, range))
                    .collect()
            });
            if regions.as_ref().is_some_and(|r| r.is_empty()) {
                return Err(invalid("No regions found in the BED file".to_string()));
            }
            let sample_filter = match (samples, samples_file) {
                (Some(list), _) => Some(list),
                (None, Some(path)) => Some(impg::commands::read_list_file(&path)?),
                (None, None) => None,
            };
            let sample_filter: Option<rustc_hash::FxHashSet<String>> = match sample_filter {
                Some(list) if list.is_empty() => {
                    return Err(invalid("The sample filter lists no samples".to_string()))
                }
                Some(list) => Some(list.into_iter().collect()),
                None => None,
            };
            if let (Some(filter), Some(_)) = (&sample_filter, &regions) {
                info!("Sample filter active: {} samples", filter.len());
            }
            let global = depth::GlobalDepthOptions {
                separator: &separator,
                output_prefix: output_prefix.as_deref(),
                fai_list: fai_list.as_deref(),
                window_size,
                merge_tolerance,
                ref_sample: ref_sample.as_deref(),
                ref_only,
                min_seq_length: min_seq_length as i64,
                stats,
                combined_output,
            };
            if let Some(syng_prefix) = syng_prefix {
                let sequence_index = sequence.build_sequence_index()?.ok_or_else(|| {
                    invalid(
                        "Sequence files are required for depth on a SYNG index (realignment of homolog edges). Use --sequence-files or --sequence-list"
                            .to_string(),
                    )
                })?;
                let (wrapper, params) = syng.load_one_hop(&syng_prefix, &sequence_index)?;
                let index = impg::syng_one_hop::SyngOneHopIndex::new(&wrapper, params, 0);
                run_depth_command(
                    &index,
                    &config,
                    regions.as_deref(),
                    sample_filter.as_ref(),
                    &global,
                )?;
            } else {
                let alignment_files = resolve_alignment_files(&alignment)?;
                let has_tracepoints = alignment_files
                    .iter()
                    .any(|f| f.ends_with(".1aln") || f.ends_with(".tpa"));
                let sequence_index = if use_bfs && has_tracepoints {
                    Some(sequence.build_sequence_index()?.ok_or_else(|| {
                        invalid("Sequence files are required for depth --use-BFS on tracepoint alignment files (.1aln/.tpa). Use --sequence-files or --sequence-list".to_string())
                    })?)
                } else {
                    None
                };
                config.sequence_index = sequence_index.as_ref();
                let impg = initialize_index(&common, &alignment, &alignment_files, Vec::new(), false)?;
                run_depth_command(
                    &impg,
                    &config,
                    regions.as_deref(),
                    sample_filter.as_ref(),
                    &global,
                )?;
            }
        }
        Args::Graph {
            fasta_input,
            paf_file,
            output,
            merge_distance,
            no_merge,
            mut engine_cli,
            common,
        } => {
            initialize_threads_and_log(&common);
            // Given alignments keep many:many: auto's 1:1 is for FastGA's own alignments
            if paf_file.is_some() && engine_cli.aln.sw.num_mappings == "auto" {
                engine_cli.aln.sw.num_mappings = "many:many".into();
            }
            let parsed_engine = engine_cli.parse_engine()?.engine;
            // Same EngineOpts as query/partition, so pipeline stages run
            let engine_opts = engine_cli.build(common.threads.get())?;
            let graph_config = graph::GraphBuildConfig {
                show_progress: common.verbose > 0,
                input_paf: paf_file,
                ..engine_opts.pipeline.clone()
            };
            let temp_dir = graph_config
                .aln
                .temp_dir
                .clone()
                .expect("aln_config sets the temp directory");

            let fasta_files = fasta_input.resolve_sequence_files()?;
            if fasta_files.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "No sequence files specified. Use --sequence-files or --sequence-list",
                ));
            }
            // AGC input: every sequence goes to a temp FASTA first
            let agc_fasta = if fasta_files.iter().any(|f| f.ends_with(".agc")) {
                Some(graph::agc_to_temp_fasta(&fasta_files, &temp_dir)?)
            } else {
                None
            };
            let fasta_files = match &agc_fasta {
                Some(fasta) => vec![fasta.path().to_string_lossy().into_owned()],
                None => fasta_files,
            };
            let poa_scoring = engine_cli.parse_poa_scoring()?;

            if let Some(ps) = engine_opts.partition_size {
                // Partitioned mode: align → IMPG → partition → per-partition engine → lace → gfaffix
                let merge_distance = require_merge_distance("graph", merge_distance, no_merge)?;
                graph::run_graph_build_partitioned(
                    fasta_files,
                    &output,
                    &graph_config,
                    &engine_opts,
                    Some(poa_scoring),
                    ps,
                    merge_distance,
                )?;
            } else {
                if engine_opts.pipeline.terminal_n_clip.is_some() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "cut-n= clips query intervals: use a window (ENGINE:WINDOW) or impg query/partition -o gfa",
                    ));
                }
                let gfa = match parsed_engine {
                    GfaEngine::Poa => {
                        graph::run_graph_build_poa(&fasta_files, poa_scoring, &graph_config)?
                    }
                    GfaEngine::Seqwish => graph::run_graph_build(&fasta_files, &graph_config)?,
                    GfaEngine::Pggb => graph::run_graph_build_pggb(
                        &fasta_files,
                        &graph_config,
                        &engine_opts.target_poa_lengths,
                        engine_opts.max_node_length,
                        engine_opts.poa_padding_fraction,
                        poa_scoring,
                    )?,
                    GfaEngine::SyngNative | GfaEngine::SyngLocal => {
                        // Syng-native only has a meaning on selected intervals
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "--gfa-engine syng/syng-local is only available under `query`/`partition` with selected intervals; use `seqwish` or `pggb` here",
                        ));
                    }
                };
                let gfa = impg::apply_graph_transforms(gfa, &engine_opts)?;
                write_text_to_path_or_stdout(&output, &gfa, false)?;
            }
        }
        Args::NormalizeSelfLoops {
            gfa,
            output,
            max_unit_len,
            report,
        } => {
            let gfa_text = read_text_from_path_or_stdin(&gfa)?;
            let result = impg::gfa_self_loops::normalize_repeat_self_loops(
                &gfa_text,
                &impg::gfa_self_loops::NormalizeSelfLoopsConfig { max_unit_len },
            )?;
            info!(
                "normalize-self-loops: direct self-loop edges {} -> {}, adjacent same-step repeats {} -> {}, collapsed {} run(s), created {} segment(s)",
                result.stats.input_direct_self_loop_edges,
                result.stats.output_direct_self_loop_edges,
                result.stats.input_adjacent_same_step_path_steps,
                result.stats.output_adjacent_same_step_path_steps,
                result.stats.collapsed_runs,
                result.stats.created_segments
            );

            if let Some(report) = report {
                let json = serde_json::to_string_pretty(&result.stats).map_err(|err| {
                    io::Error::other(format!("failed to serialize report: {err}"))
                })?;
                let mut out = BufWriter::with_capacity(64 * 1024, File::create(report)?);
                out.write_all(json.as_bytes())?;
                out.write_all(b"\n")?;
                out.flush()?;
            }

            write_text_to_path_or_stdout(&output, &result.gfa, false)?;
        }
        Args::Crush {
            gfa,
            output,
            max_iterations,
            max_span,
            max_traversal_len,
            min_traversal_len,
            max_median_traversal_len,
            max_total_sequence,
            max_traversals,
            auto_spoa_max_traversal_len,
            auto_poasta_max_traversal_len,
            auto_allwave_max_total_sequence,
            auto_allwave_max_traversals,
            polish_rounds,
            polish_method,
            polish_max_traversal_len,
            polish_max_median_traversal_len,
            polish_max_total_sequence,
            polish_max_traversals,
            method,
            abpoa_bin,
            poa_scoring,
            k_nearest,
            k_farthest,
            pair_tree_count,
            random_fraction,
            mash_k,
            replacement_seqwish_min_match_len,
            replacement_min_match_length,
            replacement_min_map_length,
            replacement_min_identity,
            replacement_num_mappings,
            replacement_scaffold_filter,
            sweepga_aligner,
            sweepga_kmer_frequency,
            sweepga_min_aln_length,
            sweepga_map_pct_identity,
            max_pair_alignments,
            max_replacement_paf_bytes,
            sweepga_no_filter,
            sweepga_sparse_pairs,
            replacement_flank_bp,
            chain_greedy_target_bp,
            multi_level_window_mode,
            motif_max_sparse_paths,
            motif_min_flank_paths,
            motif_min_order_jump,
            motif_max_window_bp,
            multi_level_window_target_bp,
            multi_level_max_window_sites,
            multi_level_candidate_limit,
            multi_level_admission_only,
            multi_level_max_transclosure_cells,
            multi_level_max_poasta_cells,
            multi_level_min_objective_delta,
            multi_level_objective,
            multi_level_repeat_aware_boundaries,
            no_sort,
            common,
        } => {
            initialize_threads_and_log(&common);
            if max_iterations == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--max-iterations/--max-rounds must be > 0",
                ));
            }
            if max_traversals == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--max-traversals must be > 0",
                ));
            }
            if polish_max_traversals == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--polish-max-traversals must be > 0",
                ));
            }
            let Some(method) = impg::resolution::ResolutionMethod::parse_name(&method) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--method must be one of: auto, allwave, poa, poasta, abpoa, star-biwfa, sweepga, wfmash, hierarchical, chain-greedy, chain-povu, top-flubble-sweepga, iterative-multi-level/multi-bubble, coverage-multi-bubble, motif-local",
                ));
            };
            let Some(multi_level_window_mode) =
                impg::resolution::MultiLevelWindowMode::parse_name(&multi_level_window_mode)
            else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--window-mode must be one of: largest, parent, sibling, sliding, outward, motif, combined",
                ));
            };
            let Some(multi_level_objective) =
                impg::resolution::MultiLevelObjectiveMode::parse_name(&multi_level_objective)
            else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--objective must be one of: size, coverage",
                ));
            };
            let Some(polish_method) =
                impg::resolution::ResolutionPolishMethod::parse_name(&polish_method)
            else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--polish-method must be one of: poa, poasta, smooth",
                ));
            };
            let poa_scoring = parse_poa_scoring_string(&poa_scoring)?;
            if k_nearest == 0 && k_farthest == 0 && random_fraction <= 0.0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--k-nearest/--k-farthest/--random-fraction would select no pairs",
                ));
            }
            if !(0.0..=1.0).contains(&random_fraction) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--random-fraction must be between 0 and 1",
                ));
            }
            if pair_tree_count == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--pair-trees/--k-trees must be > 0",
                ));
            }
            if !(3..=31).contains(&mash_k) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--mash-k must be between 3 and 31",
                ));
            }
            if replacement_seqwish_min_match_len == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--seqwish-k/--seqwish-min-match-len must be > 0",
                ));
            }
            let replacement_min_match_len_policy = parse_replacement_min_match_len_policy(
                &replacement_min_match_length,
            )
            .map_err(|err| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "--min-match-length must be off, adaptive, 0/1, or a fixed bp length: {err}"
                    ),
                )
            })?;
            if !(0.0..=1.0).contains(&replacement_min_identity) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--replacement-min-identity/--min-identity must be between 0 and 1",
                ));
            }
            if chain_greedy_target_bp == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--chain-target-bp must be > 0",
                ));
            }
            if multi_level_max_window_sites == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--max-window-sites must be > 0",
                ));
            }
            if motif_max_sparse_paths == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--motif-max-sparse-paths must be > 0",
                ));
            }
            if motif_max_window_bp == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--motif-max-window-bp must be > 0",
                ));
            }
            let replacement_num_mappings = normalize_filter_mode_value(&replacement_num_mappings)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--replacement-num-mappings must be like 1:1, 1:many, 1-many, 1-to-many, or many:many",
                    )
                })?;
            let replacement_scaffold_filter =
                normalize_filter_mode_value(&replacement_scaffold_filter).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--replacement-scaffold-filter must be like 1:1, 1:many, 1-many, 1-to-many, or many:many",
                    )
                })?;
            let gfa_text = read_text_from_path_or_stdin(&gfa)?;

            let config = impg::resolution::ResolutionConfig {
                max_iterations,
                method,
                max_bubble_span: max_span,
                max_traversal_len,
                min_traversal_len,
                max_median_traversal_len,
                max_total_sequence,
                max_traversals,
                auto_spoa_max_traversal_len,
                auto_poasta_max_traversal_len,
                auto_allwave_max_total_sequence,
                auto_allwave_max_traversals,
                polish_iterations: polish_rounds,
                polish_method,
                polish_max_traversal_len,
                polish_max_median_traversal_len,
                polish_max_total_sequence,
                polish_max_traversals,
                abpoa_bin,
                pair_k_nearest: k_nearest,
                pair_k_farthest: k_farthest,
                pair_tree_count,
                pair_random_fraction: random_fraction,
                pair_mash_k: mash_k,
                replacement_seqwish_min_match_len: replacement_seqwish_min_match_len as u64,
                replacement_min_match_len_policy,
                replacement_min_map_length: replacement_min_map_length as u64,
                replacement_min_identity,
                replacement_num_mappings,
                replacement_scaffold_filter,
                sweepga_aligner,
                sweepga_kmer_frequency,
                sweepga_min_aln_length: sweepga_min_aln_length as u64,
                sweepga_map_pct_identity,
                max_pair_alignments,
                max_replacement_paf_bytes,
                sweepga_no_filter,
                sweepga_sparse_pairs,
                replacement_flank_bp,
                chain_greedy_target_bp,
                multi_level_window_mode,
                motif_max_sparse_paths,
                motif_min_flank_paths,
                motif_min_order_jump,
                motif_max_window_bp,
                multi_level_window_target_bp,
                multi_level_max_window_sites,
                multi_level_candidate_limit,
                multi_level_admission_only,
                multi_level_max_transclosure_cells,
                multi_level_max_poasta_cells,
                multi_level_min_objective_delta,
                multi_level_objective,
                multi_level_repeat_aware_boundaries,
                scoring_params: poa_scoring,
                ..Default::default()
            };
            let resolved = impg::resolution::resolve_gfa_bubbles(&gfa_text, &config)?;
            info!(
                "crush: {} resolved, {} bailed, {} candidates seen across {} rounds",
                resolved.stats.resolved,
                resolved.stats.bailed,
                resolved.stats.candidates_seen,
                resolved.stats.iterations
            );
            let mut gfa = impg::graph::normalize_self_loop_runs(resolved.gfa)?;
            if !no_sort && !multi_level_admission_only {
                info!(
                    "crush: sorting with {}",
                    impg::DEFAULT_SYNG_GFA_SORT_PIPELINE
                );
                gfa = impg::graph::sort_gfa_pipeline(
                    &gfa,
                    impg::DEFAULT_SYNG_GFA_SORT_PIPELINE,
                    common.threads.get(),
                )?;
            }

            write_text_to_path_or_stdout(&output, &gfa, false)?;
        }
        Args::Gfa2vcf {
            gfa,
            output,
            reference_names,
            n_gaps_as_missing,
            common,
        } => {
            initialize_threads_and_log(&common);
            let gfa_text = read_text_from_path_or_stdin(&gfa)?;

            let vcf = impg::gfa_to_vcf_string(&gfa_text, &reference_names, n_gaps_as_missing)?;
            write_text_to_path_or_stdout(&output, &vcf, true)?;
        }
        Args::GraphReport {
            gfa,
            output,
            format,
            top,
            povu,
            flubble_path_gfa,
            flubble_path_mode,
            reference_names,
            common,
        } => {
            initialize_threads_and_log(&common);
            let gfa_text = read_text_from_path_or_stdin(&gfa)?;
            let options = impg::graph_report::GraphReportOptions {
                top_n: top.max(1),
                include_povu: povu,
                povu_reference_names: reference_names,
                ..Default::default()
            };
            let report = impg::graph_report::describe_gfa(&gfa, &gfa_text, &options)?;
            let text = impg::graph_report::format_report(&report, &format)?;
            write_text_to_path_or_stdout(&output, &text, true)?;
            if let Some(flubble_path_gfa) = flubble_path_gfa {
                let (annotated_gfa, stats) = impg::graph_report::gfa_with_flubble_paths(
                    &gfa_text,
                    &options.povu_reference_names,
                    flubble_path_mode,
                )?;
                let output_path = Path::new(&flubble_path_gfa);
                ensure_parent_dir(output_path)?;
                let mut out = BufWriter::with_capacity(1024 * 1024, File::create(output_path)?);
                out.write_all(annotated_gfa.as_bytes())?;
                out.flush()?;
                info!(
                    "Wrote {:?} flubble traversal GFA {} ({} site(s), {} path(s) added, {} without traversal)",
                    flubble_path_mode,
                    flubble_path_gfa,
                    stats.sites,
                    stats.paths_added,
                    stats.sites_without_traversal
                );
            }
        }
        Args::Render {
            index,
            target_range,
            output,
            engine,
            syng_padding,
            syng_extension,
            no_gfa,
            keep_existing,
            sequence,
            common,
        } => {
            initialize_threads_and_log(&common);
            let syng_prefix = detect_syng_prefix(&index).unwrap_or(index);
            let sequence_files = sequence.resolve_sequence_files()?;
            let (render_engine, syng_gfa_mode) = parse_render_engine_spec(&engine)?;
            // Local graphs use impg graph's CLI defaults
            let defaults = EngineCliOpts::parse_from(["impg"]);
            let mut local_graph = graph::GraphBuildConfig {
                show_progress: false,
                ..graph::GraphBuildConfig::default()
            };
            local_graph.aln.num_threads = common.threads.get();
            let config = render::RenderConfig {
                syng_prefix: &syng_prefix,
                target_range: &target_range,
                output: &output,
                sequence_files: &sequence_files,
                engine: &render_engine,
                syng_gfa_mode,
                syng_padding,
                syng_extension,
                emit_gfa: !no_gfa,
                keep_existing,
                threads: common.threads.get(),
                local_graph,
                poa_scoring: defaults.parse_poa_scoring()?,
                target_poa_lengths: defaults.smooth.parse_target_poa_lengths()?,
                max_node_length: defaults.smooth.max_node_length,
                poa_padding_fraction: defaults.smooth.poa_padding_fraction,
            };
            render::run(&config)?;
        }
        Args::Align {
            fasta_input,
            output_dir,
            format,
            run_joblist,
            jobs,
            aln,
            common,
        } => {
            initialize_threads_and_log(&common);

            // Short-circuit: execute a pre-generated joblist and exit.
            if let Some(joblist_path) = run_joblist {
                let jobs = jobs.unwrap_or_else(|| common.threads.get());
                impg::commands::align::run_joblist(std::path::Path::new(&joblist_path), jobs)?;
                return Ok(());
            }

            let sweepga = aln_config(&aln, common.threads.get())?;
            let fasta_files = fasta_input.resolve_sequence_files()?;
            if fasta_files.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "No sequence files specified. Use --sequence-files or --sequence-list",
                ));
            }

            let output_format = match format.to_lowercase().as_str() {
                "joblist" | "jobs" => impg::commands::align::AlignOutputFormat::JobList,
                f => impg::commands::align::AlignOutputFormat::Alignments(
                    sweepga::align_pipeline::AlignFormat::parse(f).map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidInput, format!("{e}, or joblist"))
                    })?,
                ),
            };

            let config = impg::commands::align::AlignConfig {
                sweepga,
                output_format,
                show_progress: common.verbose > 0,
            };

            impg::commands::align::run_align(fasta_files, &output_dir, config)?;
        }
        Args::JunctionQuery {
            index,
            assemblies,
            models,
            out,
            sets,
            examples,
            common,
        } => {
            initialize_threads_and_log(&common);
            let prefix = detect_syng_prefix(&index).unwrap_or(index);
            impg::commands::junction_query::run(
                &prefix,
                &assemblies,
                &models,
                &out,
                &sets,
                examples,
            )?;
        }
        Args::Map {
            index,
            query,
            output_format,
            output,
            min_anchors,
            chain_budget,
            max_hits,
            syng_seed_drop_top_fraction,
            syng_seed_max_occurrences,
            pack_compression_level,
            pack_block_size,
            common,
        } => {
            initialize_threads_and_log(&common);
            let seed_filter =
                syng_seed_filter(syng_seed_drop_top_fraction, syng_seed_max_occurrences, 1)?;

            let syng_prefix = detect_syng_prefix(&index).unwrap_or(index);
            if !matches!(output_format.as_str(), "gaf" | "paf" | "proj")
                && !impg::pack::is_binary_format(&output_format)
                && !impg::pack::is_tsv_format(&output_format)
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "unsupported map output format '{}'; expected 'gaf', 'paf', 'pack', 'pack-tsv', or 'proj'",
                        output_format
                    ),
                ));
            }
            if output_format == "proj" && output.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "impg map -o proj requires -O/--output with a projection directory path",
                ));
            }
            if impg::pack::is_binary_format(&output_format) || output_format == "proj" {
                if !(1..=22).contains(&pack_compression_level) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "--pack-compression-level must be in 1..=22, got {}",
                            pack_compression_level
                        ),
                    ));
                }
                if pack_block_size == 0 || pack_block_size > u32::MAX as usize {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "--pack-block-size must be in 1..=4294967295",
                    ));
                }
            }
            #[cfg(unix)]
            let saved_stdout = silence_stdout_for_process()?;
            #[cfg(not(unix))]
            silence_stdout_for_process()?;

            if let Some(path) = output {
                let mut out = if impg::pack::is_binary_format(&output_format) {
                    create_plain_map_output_writer(&path)?
                } else if output_format == "proj" {
                    Box::new(io::sink()) as Box<dyn Write + Send>
                } else {
                    create_map_output_writer(&path)?
                };
                match output_format.as_str() {
                    "gaf" => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_gaf(&mut out, &syng_matcher, &query, min_anchors)?;
                    }
                    format if impg::pack::is_tsv_format(format) => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_pack(&mut out, &syng_matcher, &query, min_anchors)?;
                    }
                    format if impg::pack::is_binary_format(format) => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_pack_binary(
                            &mut out,
                            &syng_matcher,
                            &query,
                            min_anchors,
                            pack_compression_level,
                            pack_block_size,
                        )?;
                    }
                    "proj" => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_projection(
                            &path,
                            &syng_prefix,
                            &syng_matcher,
                            &query,
                            min_anchors,
                            pack_compression_level,
                            pack_block_size,
                        )?;
                    }
                    "paf" => {
                        info!("Loading syng index from prefix: {}", syng_prefix);
                        let syng_index = impg::syng::SyngIndex::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        let queries = read_query_sequences(&query)?;
                        emit_syng_map(
                            &mut out,
                            &syng_index,
                            queries,
                            &output_format,
                            min_anchors,
                            chain_budget,
                            max_hits,
                            seed_filter,
                        )?;
                    }
                    _ => unreachable!(),
                }
                out.flush()?;
                #[cfg(unix)]
                unsafe {
                    libc::close(saved_stdout);
                }
            } else {
                let mut out = Vec::new();
                match output_format.as_str() {
                    "gaf" => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_gaf(&mut out, &syng_matcher, &query, min_anchors)?;
                    }
                    format if impg::pack::is_tsv_format(format) => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_pack(&mut out, &syng_matcher, &query, min_anchors)?;
                    }
                    format if impg::pack::is_binary_format(format) => {
                        info!(
                            "Loading syng syncmer dictionary from prefix: {}",
                            syng_prefix
                        );
                        let syng_matcher = impg::syng::SyngMatcher::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        emit_syng_map_pack_binary(
                            &mut out,
                            &syng_matcher,
                            &query,
                            min_anchors,
                            pack_compression_level,
                            pack_block_size,
                        )?;
                    }
                    "paf" => {
                        info!("Loading syng index from prefix: {}", syng_prefix);
                        let syng_index = impg::syng::SyngIndex::load(
                            &syng_prefix,
                            impg::syng::SyncmerParams::default(),
                        )?;
                        let queries = read_query_sequences(&query)?;
                        emit_syng_map(
                            &mut out,
                            &syng_index,
                            queries,
                            &output_format,
                            min_anchors,
                            chain_budget,
                            max_hits,
                            seed_filter,
                        )?;
                    }
                    _ => unreachable!(),
                }
                #[cfg(unix)]
                {
                    write_all_to_fd(saved_stdout, &out)?;
                    unsafe {
                        libc::close(saved_stdout);
                    }
                }
                #[cfg(not(unix))]
                {
                    let mut stdout = io::stdout();
                    stdout.write_all(&out)?;
                    stdout.flush()?;
                }
            }
        }
        Args::ReadIndex {
            index,
            query,
            output,
            min_syncmers,
            node_sample_rate,
            common,
        } => {
            initialize_threads_and_log(&common);

            let syng_prefix = detect_syng_prefix(&index).unwrap_or(index);
            info!(
                "Loading syng syncmer dictionary from prefix: {}",
                syng_prefix
            );
            let syng_matcher =
                impg::syng::SyngMatcher::load(&syng_prefix, impg::syng::SyncmerParams::default())?;
            build_read_syncmer_index(
                &syng_prefix,
                &syng_matcher,
                &query,
                &output,
                min_syncmers,
                node_sample_rate,
            )?;
        }
        Args::Syng {
            agc,
            fasta,
            output,
            syncmer_k,
            smer_length,
            syncmer_w,
            syncmer_length,
            syncmer_seed,
            position_sample_rate,
            parallel_dictionary,
            common,
        } => {
            initialize_threads_and_log(&common);

            if agc.is_none() && fasta.is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Either --agc or --fasta must be provided",
                ));
            }

            let params = resolve_syng_syncmer_params(
                syncmer_k,
                smer_length,
                syncmer_w,
                syncmer_length,
                syncmer_seed,
            )?;
            let paper_k = params.k + params.w;
            let paper_s = params.k;

            info!(
                "Building syng index with syncmer params: paper k={}, paper s={}, internal k={}, w={}, seed={}, threads={}",
                paper_k,
                paper_s,
                params.k,
                params.w,
                syncmer_seed,
                common.threads.get(),
            );
            if position_sample_rate == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--position-sample-rate must be greater than zero",
                ));
            }
            let configure_position_sampling =
                |index: &mut impg::syng::SyngIndex| -> io::Result<()> {
                    index.enable_online_sampled_positions(position_sample_rate)?;
                    info!(
                        "Online regular sampled position sidecars enabled: every {} syncmer steps per path",
                        position_sample_rate,
                    );
                    Ok(())
                };
            let total_start = Instant::now();

            let mut index = if let Some(agc_path) = agc {
                if parallel_dictionary {
                    let input_start = Instant::now();
                    info!(
                        "Reading AGC sequence catalog for parallel dictionary build: {} at +{}",
                        agc_path,
                        format_duration(total_start.elapsed())
                    );
                    let records = collect_syng_agc_records(&agc_path)?;
                    let total_bp: u64 = records.iter().map(|record| record.length as u64).sum();
                    info!(
                        "Found {} AGC sequences ({} bp) for dictionary prepass",
                        records.len(),
                        total_bp
                    );

                    let dictionary_start = Instant::now();
                    let agc_path_for_threads = agc_path.clone();
                    let packed_syncmers = records
                        .par_iter()
                        .map_init(
                            move || {
                                let config = ragc_core::DecompressorConfig { verbosity: 0 };
                                ragc_core::Decompressor::open(&agc_path_for_threads, config)
                                    .map_err(|e| {
                                        io::Error::new(
                                            io::ErrorKind::InvalidData,
                                            format!(
                                                "Failed to open AGC file '{}': {}",
                                                agc_path_for_threads, e
                                            ),
                                        )
                                    })
                            },
                            |decompressor, record| {
                                let decompressor = match decompressor {
                                    Ok(decompressor) => decompressor,
                                    Err(e) => {
                                        return Err(io::Error::new(e.kind(), e.to_string()));
                                    }
                                };
                                let seq = read_syng_agc_record(decompressor, record)?;
                                impg::syng_parallel::extract_packed_syncmers(params, &seq)
                            },
                        )
                        .try_reduce(Vec::new, |mut acc, mut part| {
                            acc.append(&mut part);
                            Ok(acc)
                        })?;
                    let raw_syncmers = packed_syncmers.len();
                    let dictionary =
                        impg::syng_parallel::sort_dedup_packed_syncmers(packed_syncmers);
                    info!(
                        "Built packed syncmer dictionary in {}: {} raw syncmers, {} unique syncmer nodes at +{}",
                        format_duration(dictionary_start.elapsed()),
                        raw_syncmers,
                        dictionary.len(),
                        format_duration(total_start.elapsed())
                    );

                    let preload_start = Instant::now();
                    let mut index = impg::syng::SyngIndex::new_with_packed_syncmer_dictionary(
                        params,
                        &dictionary,
                    )?;
                    configure_position_sampling(&mut index)?;
                    info!(
                        "Preloaded {} syncmer nodes into KmerHash in {}",
                        dictionary.len(),
                        format_duration(preload_start.elapsed())
                    );

                    let config = ragc_core::DecompressorConfig { verbosity: 0 };
                    let mut decompressor = ragc_core::Decompressor::open(&agc_path, config)
                        .map_err(|e| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("Failed to open AGC file '{}': {}", agc_path, e),
                            )
                        })?;
                    let mut sequence_count = 0usize;
                    let mut indexed_bp = 0u64;
                    let mut total_syncmers = 0usize;
                    for (record_idx, record) in records.iter().enumerate() {
                        let contig_start = Instant::now();
                        let seq = read_syng_agc_record(&mut decompressor, record)?;
                        info!("  Processing {} ({} bp)", record.name, seq.len());
                        let stats =
                            index.add_sequence_with_existing_syncmers(record.name.clone(), seq)?;
                        sequence_count += 1;
                        indexed_bp += stats.sequence_len as u64;
                        total_syncmers += stats.syncmers;
                        info!(
                            "  Indexed contig {}/{} {}: {} bp, {} syncmers, indexed={}, elapsed {}, total {} sequences / {} bp / {} syncmers at +{}",
                            record_idx + 1,
                            records.len(),
                            record.name,
                            stats.sequence_len,
                            stats.syncmers,
                            stats.indexed,
                            format_duration(contig_start.elapsed()),
                            sequence_count,
                            indexed_bp,
                            total_syncmers,
                            format_duration(total_start.elapsed())
                        );
                    }

                    info!(
                        "Built syng paths from {} sequences ({} bp, {} syncmers) in {}",
                        sequence_count,
                        indexed_bp,
                        total_syncmers,
                        format_duration(input_start.elapsed())
                    );
                    index
                } else {
                    // Stream sequences from AGC
                    let input_start = Instant::now();
                    info!(
                        "Reading sequences from AGC: {} at +{}",
                        agc_path,
                        format_duration(total_start.elapsed())
                    );
                    let config = ragc_core::DecompressorConfig { verbosity: 0 };
                    let mut decompressor = ragc_core::Decompressor::open(&agc_path, config)
                        .map_err(|e| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("Failed to open AGC file '{}': {}", agc_path, e),
                            )
                        })?;

                    let samples = decompressor.list_samples();
                    info!("Found {} AGC samples", samples.len());
                    let mut index = impg::syng::SyngIndex::new(params);
                    configure_position_sampling(&mut index)?;
                    let mut sequence_count = 0usize;
                    let mut total_bp = 0u64;
                    let mut total_syncmers = 0usize;
                    for (sample_idx, sample) in samples.iter().enumerate() {
                        let sample_start = Instant::now();
                        let contigs =
                            decompressor.list_contigs_names_only(sample).map_err(|e| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!(
                                        "Failed to list contigs of AGC sample '{}': {}",
                                        sample, e
                                    ),
                                )
                            })?;
                        info!(
                            "Including sample {}/{}: {} ({} contigs) at +{}",
                            sample_idx + 1,
                            samples.len(),
                            sample,
                            contigs.len(),
                            format_duration(total_start.elapsed())
                        );
                        let mut sample_sequences = 0usize;
                        let mut sample_bp = 0u64;
                        let mut sample_syncmers = 0usize;
                        for (contig_idx, contig) in contigs.iter().enumerate() {
                            let contig_start = Instant::now();
                            // NOTE: Do NOT use `decompressor.get_contig()` here — it has a
                            // bug in ragc-core where it skips the detail-reload after a
                            // `list_contigs_names_only()` call (it checks contig count, which
                            // is populated, instead of `are_details_loaded()`), and silently
                            // returns an empty Vec. Use get_contig_length + get_contig_range
                            // instead — both correctly reload details. Same pattern as
                            // src/agc_index.rs.
                            let length =
                                decompressor
                                    .get_contig_length(sample, contig)
                                    .map_err(|e| {
                                        io::Error::new(
                                            io::ErrorKind::InvalidData,
                                            format!(
                                                "Failed to get length for contig '{}@{}': {}",
                                                contig, sample, e
                                            ),
                                        )
                                    })?;
                            let contig_data = decompressor
                                .get_contig_range(sample, contig, 0, length)
                                .map_err(|e| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        format!(
                                            "Failed to decompress contig '{}@{}': {}",
                                            contig, sample, e
                                        ),
                                    )
                                })?;

                            let seq = impg::agc_index::numeric_to_ascii(&contig_data);

                            // Use the primary FASTA/AGC contig token as the syng
                            // path name. AGC may retain the full FASTA defline
                            // (`name description`), but queries should address the
                            // stable primary name only.
                            let name = syng_sequence_name(sample, contig);
                            let seq_len = seq.len();
                            info!("  Processing {} ({} bp)", name, seq_len);
                            let stats = index.add_sequence(name.clone(), seq);
                            sequence_count += 1;
                            total_bp += stats.sequence_len as u64;
                            total_syncmers += stats.syncmers;
                            sample_sequences += 1;
                            sample_bp += stats.sequence_len as u64;
                            sample_syncmers += stats.syncmers;
                            info!(
                            "  Indexed contig {}/{} {}: {} bp, {} syncmers, indexed={}, elapsed {}, total {} sequences / {} bp / {} syncmers at +{}",
                            contig_idx + 1,
                            contigs.len(),
                            name,
                            stats.sequence_len,
                            stats.syncmers,
                            stats.indexed,
                            format_duration(contig_start.elapsed()),
                            sequence_count,
                            total_bp,
                            total_syncmers,
                            format_duration(total_start.elapsed())
                        );
                        }
                        info!(
                        "Finished sample {}/{}: {} ({} sequences, {} bp, {} syncmers) in {} at +{}",
                        sample_idx + 1,
                        samples.len(),
                        sample,
                        sample_sequences,
                        sample_bp,
                        sample_syncmers,
                        format_duration(sample_start.elapsed()),
                        format_duration(total_start.elapsed())
                    );
                    }

                    info!(
                        "Built syng paths from {} sequences ({} bp, {} syncmers) in {}",
                        sequence_count,
                        total_bp,
                        total_syncmers,
                        format_duration(input_start.elapsed())
                    );
                    index
                }
            } else if let Some(fasta_path) = fasta {
                if parallel_dictionary {
                    let input_start = Instant::now();
                    info!(
                        "Reading sequences from FASTA for parallel dictionary build: {} at +{}",
                        fasta_path,
                        format_duration(total_start.elapsed())
                    );
                    let sequences = read_syng_fasta_sequences(&fasta_path)?;
                    let total_sequences = sequences.len();
                    let total_bp: u64 = sequences.iter().map(|(_, seq)| seq.len() as u64).sum();
                    info!(
                        "Read {} FASTA sequences ({} bp) for dictionary prepass",
                        sequences.len(),
                        total_bp
                    );

                    let dictionary_start = Instant::now();
                    let dictionary =
                        impg::syng_parallel::build_packed_syncmer_dictionary(params, &sequences)?;
                    info!(
                        "Built packed syncmer dictionary in {}: {} unique syncmer nodes at +{}",
                        format_duration(dictionary_start.elapsed()),
                        dictionary.len(),
                        format_duration(total_start.elapsed())
                    );

                    let preload_start = Instant::now();
                    let mut index = impg::syng::SyngIndex::new_with_packed_syncmer_dictionary(
                        params,
                        &dictionary,
                    )?;
                    configure_position_sampling(&mut index)?;
                    info!(
                        "Preloaded {} syncmer nodes into KmerHash in {}",
                        dictionary.len(),
                        format_duration(preload_start.elapsed())
                    );

                    let mut sequence_count = 0usize;
                    let mut total_syncmers = 0usize;
                    for (seq_idx, (name, seq)) in sequences.into_iter().enumerate() {
                        let seq_start = Instant::now();
                        let seq_len = seq.len();
                        info!("  Processing {} ({} bp)", name, seq_len);
                        let stats = index.add_sequence_with_existing_syncmers(name.clone(), seq)?;
                        sequence_count += 1;
                        total_syncmers += stats.syncmers;
                        info!(
                            "  Indexed sequence {}/{} {}: {} bp, {} syncmers, indexed={}, elapsed {}, total {} sequences / {} bp / {} syncmers at +{}",
                            seq_idx + 1,
                            total_sequences,
                            name,
                            stats.sequence_len,
                            stats.syncmers,
                            stats.indexed,
                            format_duration(seq_start.elapsed()),
                            sequence_count,
                            total_bp,
                            total_syncmers,
                            format_duration(total_start.elapsed())
                        );
                    }

                    info!(
                        "Built syng paths from {} sequences ({} bp, {} syncmers) in {}",
                        sequence_count,
                        total_bp,
                        total_syncmers,
                        format_duration(input_start.elapsed())
                    );
                    index
                } else {
                    // Read sequences from FASTA
                    let input_start = Instant::now();
                    info!(
                        "Reading sequences from FASTA: {} at +{}",
                        fasta_path,
                        format_duration(total_start.elapsed())
                    );

                    let reader = impg::fasta::open_reader(Path::new(&fasta_path))?;

                    let mut index = impg::syng::SyngIndex::new(params);
                    configure_position_sampling(&mut index)?;
                    let mut current_name = String::new();
                    let mut current_seq = Vec::new();
                    let mut sequence_count = 0usize;
                    let mut total_bp = 0u64;
                    let mut total_syncmers = 0usize;

                    for line in reader.lines() {
                        let line = line?;
                        if line.starts_with('>') {
                            if !current_name.is_empty() && !current_seq.is_empty() {
                                let seq_start = Instant::now();
                                let seq_len = current_seq.len();
                                info!("  Processing {} ({} bp)", current_name, seq_len);
                                let name = std::mem::take(&mut current_name);
                                let stats = index
                                    .add_sequence(name.clone(), std::mem::take(&mut current_seq));
                                sequence_count += 1;
                                total_bp += stats.sequence_len as u64;
                                total_syncmers += stats.syncmers;
                                info!(
                                "  Indexed {}: {} bp, {} syncmers, indexed={}, elapsed {}, total {} sequences / {} bp / {} syncmers at +{}",
                                name,
                                stats.sequence_len,
                                stats.syncmers,
                                stats.indexed,
                                format_duration(seq_start.elapsed()),
                                sequence_count,
                                total_bp,
                                total_syncmers,
                                format_duration(total_start.elapsed())
                            );
                            }
                            current_name = line
                                .strip_prefix('>')
                                .unwrap_or("")
                                .split_whitespace()
                                .next()
                                .unwrap_or("")
                                .to_string();
                            current_seq.clear();
                        } else {
                            current_seq.extend(line.trim().as_bytes());
                        }
                    }
                    if !current_name.is_empty() && !current_seq.is_empty() {
                        let seq_start = Instant::now();
                        let seq_len = current_seq.len();
                        info!("  Processing {} ({} bp)", current_name, seq_len);
                        let stats = index.add_sequence(current_name.clone(), current_seq);
                        sequence_count += 1;
                        total_bp += stats.sequence_len as u64;
                        total_syncmers += stats.syncmers;
                        info!(
                        "  Indexed {}: {} bp, {} syncmers, indexed={}, elapsed {}, total {} sequences / {} bp / {} syncmers at +{}",
                        current_name,
                        stats.sequence_len,
                        stats.syncmers,
                        stats.indexed,
                        format_duration(seq_start.elapsed()),
                        sequence_count,
                        total_bp,
                        total_syncmers,
                        format_duration(total_start.elapsed())
                    );
                    }

                    info!(
                        "Built syng paths from {} sequences ({} bp, {} syncmers) in {}",
                        sequence_count,
                        total_bp,
                        total_syncmers,
                        format_duration(input_start.elapsed())
                    );
                    index
                }
            } else {
                unreachable!()
            };

            let position_start = Instant::now();
            if let Some(stats) = index.finalize_online_sampled_positions()? {
                info!(
                    "Regular sampled path-step grid compacted in {}: {} checkpoints across {} paths from {} walked paths (sample_rate={} syncmer steps) at +{}",
                    format_duration(position_start.elapsed()),
                    stats.sampled_path_steps,
                    stats.sampled_step_paths,
                    stats.walked_paths,
                    stats.sample_rate,
                    format_duration(total_start.elapsed()),
                );
            }

            let save_start = Instant::now();
            info!("Saving index to prefix: {}", output);
            index.save(&output)?;
            info!(
                "Index saved in {}: {}.1khash, {}.1gbwt, {}, {}, {}, {}",
                format_duration(save_start.elapsed()),
                output,
                output,
                impg::syng::syng_names_path(&output),
                impg::syng::syng_spos_path(&output),
                impg::syng::syng_pstep_path(&output),
                impg::syng::syng_meta_path(&output),
            );
            info!(
                "Name map contains {} sequences",
                index.name_map.path_to_name.len()
            );
            info!(
                "Total syng build time: {}",
                format_duration(total_start.elapsed())
            );
        }
        Args::Syng2gfa {
            syng_prefix,
            output,
            gfa_version,
            gfa_mode,
            sequence,
            common,
        } => {
            initialize_threads_and_log(&common);
            let version = impg::commands::syng2gfa::GfaVersion::parse(&gfa_version)?;
            let mode = SyngGfaMode::parse(&gfa_mode)?;
            let sequence_files = sequence.resolve_sequence_files()?;
            impg::commands::syng2gfa::run(&syng_prefix, &output, version, &sequence_files, mode)?;
        }
        Args::SyngRepair {
            index,
            force,
            position_sample_rate,
            serial_position_sampling,
            position_progress_interval,
            common,
        } => {
            initialize_threads_and_log(&common);
            let prefix = detect_syng_prefix(&index).unwrap_or(index);
            let spos_path = impg::syng::syng_spos_path(&prefix);
            let pstep_path = impg::syng::syng_pstep_path(&prefix);

            let total_start = Instant::now();
            info!(
                "Loading syng index for positional sidecar repair from prefix: {}",
                prefix
            );
            #[cfg(unix)]
            let saved_stdout = silence_stdout_for_process()?;
            #[cfg(not(unix))]
            silence_stdout_for_process()?;
            let mut syng_index = impg::syng::SyngIndex::load_for_repair(
                &prefix,
                impg::syng::SyncmerParams::default(),
            )?;
            #[cfg(unix)]
            {
                if unsafe { libc::dup2(saved_stdout, libc::STDOUT_FILENO) } < 0 {
                    let e = io::Error::last_os_error();
                    unsafe {
                        libc::close(saved_stdout);
                    }
                    return Err(e);
                }
                unsafe {
                    libc::close(saved_stdout);
                }
            }

            let rebuild_start = Instant::now();
            if position_sample_rate == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "--position-sample-rate must be greater than zero",
                ));
            }
            let have_requested_spos =
                syng_index.sampled_positions_rate() == Some(position_sample_rate);
            let have_requested_pstep =
                syng_index.sampled_path_steps_rate() == Some(position_sample_rate);
            if !force && have_requested_spos && have_requested_pstep {
                info!(
                    "Syng position sidecars already exist at sample rate {}: {}, {}. Use --force to rebuild.",
                    position_sample_rate, spos_path, pstep_path
                );
                return Ok(());
            }

            if !force && have_requested_pstep {
                info!(
                    "Building occurrence-major syncmer-position sidecar from existing .pstep: {}",
                    spos_path
                );
                let save_start = Instant::now();
                syng_index.save_checkpoint_sidecar(&prefix)?;
                info!(
                    "Saved syncmer-position sidecar in {}: {}",
                    format_duration(save_start.elapsed()),
                    spos_path
                );
            } else {
                info!(
                    "Rebuilding regular sampled path-step sidecar: every {} syncmer steps per path",
                    position_sample_rate,
                );
                let stats = if serial_position_sampling {
                    syng_index.rebuild_sampled_path_steps_from_gbwt(position_sample_rate)?
                } else {
                    syng_index.rebuild_sampled_path_steps_from_gbwt_parallel(
                        position_sample_rate,
                        position_progress_interval,
                    )?
                };
                info!(
                    "Rebuilt sampled path-step sidecar in {}: {} checkpoints across {} paths from {} walked paths",
                    format_duration(rebuild_start.elapsed()),
                    stats.sampled_path_steps,
                    stats.sampled_step_paths,
                    stats.walked_paths
                );
                let save_start = Instant::now();
                syng_index.save_path_step_sidecar(&prefix)?;
                info!(
                    "Saved position sidecars in {}: {}, {}",
                    format_duration(save_start.elapsed()),
                    impg::syng::syng_pstep_path(&prefix),
                    impg::syng::syng_spos_path(&prefix)
                );
            }
            info!(
                "Total syng sidecar repair time: {}",
                format_duration(total_start.elapsed())
            );
        }
    }

    Ok(())
}

/// impg::graph::POA_SCORING_DEFAULT as a flag value
const POA_SCORING_DEFAULT: &str = "2,4,6,2,24,1";

/// The alignment settings of `aln`, with its temp directory resolved and set up.
fn aln_config(
    aln: &AlnOpts,
    num_threads: usize,
) -> io::Result<sweepga::library_api::SweepgaAlignConfig> {
    let temp_dir = resolve_temp_dir(aln.sw.tempdir.clone())?;
    setup_temp_dir(&temp_dir)?;
    aln.sweepga_config(num_threads, Some(temp_dir))
}

fn build_engine_opts(
    engine: GfaEngine,
    aln: sweepga::library_api::SweepgaAlignConfig,
    seqwish: &SeqwishOpts,
    smooth: &SmoothOpts,
    debug_dir: Option<String>,
    partition_size: Option<usize>,
    syng_gfa_mode: Option<SyngGfaMode>,
    syng_params: Option<impg::syng::SyncmerParams>,
    syng_gfa_frequency_mask: SyngGfaFrequencyMask,
    terminal_n_clip: Option<impg::graph::TerminalNRunClip>,
    crush_config: Option<impg::resolution::ResolutionConfig>,
    smooth_after_crush: Option<impg::SmoothPipelineConfig>,
    graph_sort_pipeline: Option<String>,
) -> io::Result<EngineOpts> {
    let pipeline = graph::GraphBuildConfig {
        aln,
        repeat_max: seqwish.repeat_max,
        min_repeat_dist: seqwish.min_repeat_dist,
        min_match_len: seqwish.min_match_len,
        adaptive_min_match_len: false,
        sparse_factor: seqwish.sparse_factor,
        transclose_batch: seqwish.transclose_batch,
        disk_backed: seqwish.disk_backed,
        // The partitioned pipeline already logs its own progress
        show_progress: false,
        input_paf: None,
        debug_dir,
        terminal_n_clip,
    };

    Ok(EngineOpts {
        engine,
        syng_gfa_mode,
        syng_params,
        syng_gfa_frequency_mask,
        pipeline,
        partition_size,
        crush_config,
        smooth_after_crush,
        graph_sort_pipeline,
        target_poa_lengths: smooth.parse_target_poa_lengths()?,
        max_node_length: smooth.max_node_length,
        poa_padding_fraction: smooth.poa_padding_fraction,
    })
}

fn validate_approximate_mode_min_length(
    min_transitive_len_opt: Option<i32>,
    is_transitive: bool,
) -> io::Result<()> {
    // For transitive queries in approximate mode, warn if min-transitive-len is not set
    // (coordinates are coarse-grained from tracepoint boundaries)
    if is_transitive && min_transitive_len_opt.is_none() {
        log::warn!(
            "--approximate mode with transitive queries uses default --min-transitive-len=101. \
            For fastga tracepoints, consider setting it greater than your trace_spacing."
        );
    }

    Ok(())
}

/// Validate that a range meets the minimum length requirement
fn validate_range_min_length(
    start: i32,
    end: i32,
    range_name: &str,
    min_transitive_len: i32,
) -> io::Result<()> {
    let length = end - start;
    if length < min_transitive_len {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Range '{range_name}' ({length} bp) is below minimum of {min_transitive_len} bp. Lower --min-transitive-len or use a longer range"
            ),
        ));
    }
    Ok(())
}

fn validate_selection_mode(mode: &str) -> io::Result<()> {
    match mode {
        "longest" | "total" => Ok(()),
        mode if mode == "sample" || mode == "haplotype"
            || mode.starts_with("sample,") || mode.starts_with("haplotype,") => Ok(()),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Invalid selection mode. Must be 'longest', 'total', 'sample[,sep]', or 'haplotype[,sep]'."
        ))
    }
}

/// Parse POA scoring string "match,mismatch,gap_open1,gap_extend1,gap_open2,gap_extend2"
fn parse_poa_scoring_string(s: &str) -> io::Result<(u8, u8, u8, u8, u8, u8)> {
    let separator = if s.contains(',') { ',' } else { '/' };
    let parts: Vec<&str> = s.split(separator).collect();
    if parts.len() != 6 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "POA scoring format should be 'match,mismatch,gap_open1,gap_extend1,gap_open2,gap_extend2' (or slash-separated inside --gfa-engine)",
        ));
    }
    let parse_u8 = |s: &str, name: &str| {
        s.parse::<u8>().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("Invalid {name} value"))
        })
    };
    Ok((
        parse_u8(parts[0], "match score")?,
        parse_u8(parts[1], "mismatch cost")?,
        parse_u8(parts[2], "gap opening 1 cost")?,
        parse_u8(parts[3], "gap extension 1 cost")?,
        parse_u8(parts[4], "gap opening 2 cost")?,
        parse_u8(parts[5], "gap extension 2 cost")?,
    ))
}

fn validate_output_format(format: &str, valid_formats: &[&str]) -> io::Result<()> {
    if valid_formats.contains(&format) {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Invalid output format '{}'. Must be one of: {}",
                format,
                valid_formats.join(", ")
            ),
        ))
    }
}

/// Validates that a sequence name exists in the index and the range is within bounds
fn validate_sequence_range(
    seq_name: &str,
    start: i32,
    end: i32,
    seq_index: &SequenceIndex,
) -> io::Result<()> {
    // Check if sequence exists in index
    let seq_id = seq_index.get_id(seq_name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("Sequence '{seq_name}' not found in index"),
        )
    })?;

    // Get sequence length
    let seq_len = seq_index.get_len_from_id(seq_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Could not get length for sequence '{seq_name}'"),
        )
    })? as i32;

    // Validate range bounds
    if start < 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Start position {start} cannot be negative"),
        ));
    }

    if end < 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("End position {end} cannot be negative"),
        ));
    }

    if start >= end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Start position {start} must be less than end position {end}"),
        ));
    }

    if end > seq_len {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "End position {end} exceeds sequence length {seq_len} for sequence '{seq_name}'"
            ),
        ));
    }

    Ok(())
}

/// Validate region size
fn validate_region_size(
    start: i32,
    end: i32,
    output_format: &str,
    merge_distance: i32,
    force_large_region: bool,
) -> io::Result<()> {
    let region_size = (end - start).unsigned_abs() as u64;
    const SIZE_LIMIT: u64 = 10_000; // 10kbp limit
    const MERGE_DISTANCE_LIMIT: i32 = 1000; // 1k limit

    // Check if this is a format that uses flat single-pass SPOA (may be slow/OOM on large regions)
    let uses_spoa = matches!(output_format, "maf" | "gfa-poa" | "fasta-aln");

    if uses_spoa && !force_large_region {
        if region_size > SIZE_LIMIT {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Region size ({region_size} bp) exceeds 10kbp for '{output_format}' output format, which may require large time and memory. Use --force-large-region to proceed anyway."
                ),
            ));
        }

        if merge_distance > MERGE_DISTANCE_LIMIT {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Merge distance ({merge_distance} bp) exceeds 1kbp for '{output_format}' output format, which may require large time and memory. Use --force-large-region to proceed anyway."
                ),
            ));
        }
    }

    Ok(())
}

/// Initialize thread pool and logger with the specified number of threads and verbosity
fn initialize_threads_and_log(common: &CommonOpts) {
    // Initialize logger based on verbosity
    env_logger::Builder::new()
        .filter_level(match common.verbose {
            0 => log::LevelFilter::Error,
            1 => log::LevelFilter::Info,
            _ => log::LevelFilter::Debug,
        })
        .init();

    // Configure thread pool
    ThreadPoolBuilder::new()
        .num_threads(common.threads.into())
        // The partitioned GFA pipeline runs whole partitions on pool threads:
        // the seqwish + BiWFA call graph overflowed the default stack on yeast235.
        .stack_size(16 * 1024 * 1024)
        .build_global()
        .unwrap();
    impg::graph::set_deterministic_sort(common.deterministic);
}

/// Determine file format from explicit format or auto-detection
fn determine_file_format(
    format: &str,
    files: &Option<Vec<String>>,
    file_list: &Option<String>,
) -> io::Result<String> {
    if format != "auto" {
        return Ok(format.to_string());
    }

    // Auto-detect from first file
    let first_file = match (files, file_list) {
        (Some(files), _) if !files.is_empty() => files[0].clone(),
        (_, Some(list_file)) => impg::commands::read_list_file(list_file)?
            .into_iter()
            .next()
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "No valid files found in list file",
                )
            })?,
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "No input files provided",
            ))
        }
    };

    // Auto-detect based on file extension
    if first_file.ends_with(".vcf")
        || first_file.ends_with(".vcf.gz")
        || first_file.ends_with(".vcf.zst")
        || first_file.ends_with(".vcf.bgz")
    {
        Ok("vcf".to_string())
    } else if first_file.ends_with(".gfa")
        || first_file.ends_with(".gfa.gz")
        || first_file.ends_with(".gfa.zst")
        || first_file.ends_with(".gfa.bgz")
    {
        Ok("gfa".to_string())
    } else {
        // Try to detect by reading first few lines through decompression
        let reader = get_auto_reader(&first_file)?;

        for line in reader.lines().take(10) {
            let line = line?;
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }

            // Check for VCF header
            if line.starts_with("#CHROM") {
                return Ok("vcf".to_string());
            }

            // Check for GFA segments, links, or paths
            if line.starts_with('S')
                || line.starts_with('L')
                || line.starts_with('P')
                || line.starts_with('H')
            {
                return Ok("gfa".to_string());
            }
        }

        // Default to GFA if we can't determine
        warn!("Could not auto-detect file format for '{first_file}', defaulting to GFA");
        Ok("gfa".to_string())
    }
}

// Helper function for auto-detection with compression support
fn get_auto_reader(path: &str) -> io::Result<Box<dyn BufRead>> {
    Ok(Box::new(impg::fasta::open_reader(Path::new(path))?))
}

fn output_path_for_basename(basename: &Option<String>, extension: &str) -> Option<PathBuf> {
    basename.as_ref().map(|name| {
        let path = PathBuf::from(name);
        let wanted = extension.trim_start_matches('.');
        if path
            .extension()
            .and_then(|ext| ext.to_str())
            .is_some_and(|ext| ext.eq_ignore_ascii_case(wanted))
        {
            path
        } else {
            PathBuf::from(format!("{}.{}", name, wanted))
        }
    })
}

/// The stream for `extension`, opened on first use and then reused, so a
/// multi-row query (`-b`) appends every row instead of truncating the file.
fn output_stream<'a>(
    streams: &'a mut FxHashMap<&'static str, Box<dyn Write>>,
    basename: &Option<String>,
    extension: &'static str,
) -> io::Result<&'a mut Box<dyn Write>> {
    match streams.entry(extension) {
        std::collections::hash_map::Entry::Occupied(e) => Ok(e.into_mut()),
        std::collections::hash_map::Entry::Vacant(e) => {
            Ok(e.insert(find_output_stream(basename, extension)?))
        }
    }
}

fn flush_streams(streams: FxHashMap<&'static str, Box<dyn Write>>) -> io::Result<()> {
    for (_, mut stream) in streams {
        stream.flush()?;
    }
    Ok(())
}

/// Helper function to return a Write implementer that is either standard output or a file with the
/// appropriate basename and extension. When no basename is provided, uses standard output.
fn find_output_stream(basename: &Option<String>, extension: &str) -> io::Result<Box<dyn Write>> {
    match output_path_for_basename(basename, extension) {
        Some(path) => {
            ensure_parent_dir(&path)?;
            let file = File::create(path)?;
            Ok(Box::new(BufWriter::new(file)))
        }
        None => Ok(Box::new(BufWriter::new(io::stdout()))),
    }
}

fn sanitize_output_stem(name: &str) -> String {
    let mut stem = String::with_capacity(name.len());
    for c in name.trim().chars() {
        if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
            stem.push(c);
        } else {
            stem.push('_');
        }
    }
    let stem = stem.trim_matches('_');
    if stem.is_empty() || stem == "." || stem == ".." {
        "region".to_string()
    } else {
        stem.to_string()
    }
}

fn bed_graph_output_dir(
    output_prefix: &Option<String>,
    output_format: &str,
    target_bed: &Option<String>,
) -> io::Result<Option<PathBuf>> {
    if target_bed.is_none() || !matches!(output_format, "gfa" | "vcf" | "gbwt") {
        return Ok(None);
    }
    let dir = output_prefix.as_ref().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "-O/--output-prefix is required for `query -b ... -o {output_format}`; \
                 with BED graph output it is treated as an output directory and files \
                 are named from BED column 4"
            ),
        )
    })?;
    let dir = PathBuf::from(dir);
    if dir.exists() && !dir.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "BED graph output path '{}' exists and is not a directory",
                dir.display()
            ),
        ));
    }
    fs::create_dir_all(&dir)?;
    Ok(Some(dir))
}

fn output_prefix_for_target(
    output_prefix: &Option<String>,
    bed_graph_dir: Option<&Path>,
    range_name: &str,
) -> Option<String> {
    if let Some(dir) = bed_graph_dir {
        Some(
            dir.join(sanitize_output_stem(range_name))
                .to_string_lossy()
                .into_owned(),
        )
    } else {
        output_prefix.clone()
    }
}

fn graph_output_extension(output_format: &str) -> &'static str {
    match output_format {
        "vcf" => "vcf",
        _ => "gfa",
    }
}

fn vcf_reference_names(range_name: &str, target_name: &str) -> Vec<String> {
    let mut names = vec![range_name.to_string()];
    if target_name != range_name {
        names.push(target_name.to_string());
    }
    names
}

fn write_graph_output(
    gfa_output: &str,
    output_format: &str,
    out: &mut dyn Write,
    reference_names: &[String],
) -> io::Result<()> {
    if output_format == "vcf" {
        let vcf_output = impg::gfa_to_vcf_string(gfa_output, reference_names, false)?;
        out.write_all(vcf_output.as_bytes())
    } else {
        out.write_all(gfa_output.as_bytes())
    }
}

fn write_graph_output_and_render(
    gfa_output: &str,
    output_format: &str,
    target_output_prefix: &Option<String>,
    output_ext: &str,
    reference_names: &[String],
    graph_render: &GraphRenderOpts,
    graph_report: &GraphReportCliOpts,
    bed_graph_dir: Option<&Path>,
    range_name: &str,
    threads: usize,
) -> io::Result<()> {
    let output_path = output_path_for_basename(target_output_prefix, output_ext);
    {
        let mut out = find_output_stream(target_output_prefix, output_ext)?;
        write_graph_output(gfa_output, output_format, &mut out, reference_names)?;
        out.flush()?;
    }

    if let Some(render_path) = graph_render_path_for_target(
        graph_render,
        target_output_prefix,
        bed_graph_dir,
        range_name,
    )? {
        let gfa_input_path = if output_format == "gfa" {
            output_path.as_deref()
        } else {
            None
        };
        render_graph_image(
            gfa_output,
            gfa_input_path,
            &render_path,
            graph_render,
            threads,
        )?;
    }
    if let Some(report_path) = graph_report_path_for_target(
        graph_report,
        target_output_prefix,
        bed_graph_dir,
        range_name,
    )? {
        write_graph_characterization_report(
            gfa_output,
            reference_names,
            graph_report,
            &report_path,
            range_name,
        )?;
    }
    Ok(())
}

fn graph_render_path_for_target(
    graph_render: &GraphRenderOpts,
    output_prefix: &Option<String>,
    bed_graph_dir: Option<&Path>,
    range_name: &str,
) -> io::Result<Option<PathBuf>> {
    if !graph_render.requested() {
        return Ok(None);
    }

    let mut path = if let Some(raw) = &graph_render.render_graph_output {
        let raw_path = PathBuf::from(raw);
        if bed_graph_dir.is_some() || raw_path.is_dir() || raw.ends_with(std::path::MAIN_SEPARATOR)
        {
            raw_path.join(sanitize_output_stem(range_name))
        } else {
            raw_path
        }
    } else if let Some(prefix) = output_prefix_for_target(output_prefix, bed_graph_dir, range_name)
    {
        PathBuf::from(prefix)
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--render-graph needs -O/--output-prefix or --render-graph-output",
        ));
    };

    match path.extension().and_then(|ext| ext.to_str()) {
        Some(ext) if ext.eq_ignore_ascii_case("png") || ext.eq_ignore_ascii_case("svg") => {}
        _ => {
            path.set_extension(&graph_render.render_graph_format);
        }
    }
    ensure_parent_dir(&path)?;
    Ok(Some(path))
}

fn graph_report_extension(format: &str) -> &'static str {
    match format {
        "json" => "json",
        "tsv" => "tsv",
        _ => "report.md",
    }
}

fn graph_report_path_for_target(
    graph_report: &GraphReportCliOpts,
    output_prefix: &Option<String>,
    bed_graph_dir: Option<&Path>,
    range_name: &str,
) -> io::Result<Option<PathBuf>> {
    if !graph_report.requested() {
        return Ok(None);
    }

    let mut path = if let Some(raw) = &graph_report.graph_report_output {
        if raw == "-" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "--graph-report-output '-' is not supported from `query`; use `impg graph-report -g -` for stdin/stdout reports",
            ));
        }
        let raw_path = PathBuf::from(raw);
        if bed_graph_dir.is_some() || raw_path.is_dir() || raw.ends_with(std::path::MAIN_SEPARATOR)
        {
            raw_path.join(sanitize_output_stem(range_name))
        } else {
            raw_path
        }
    } else if let Some(prefix) = output_prefix_for_target(output_prefix, bed_graph_dir, range_name)
    {
        PathBuf::from(prefix)
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--describe-graph needs -O/--output-prefix or --graph-report-output",
        ));
    };

    let desired = graph_report_extension(&graph_report.graph_report_format);
    match path.extension().and_then(|ext| ext.to_str()) {
        Some(ext)
            if ext.eq_ignore_ascii_case("md")
                || ext.eq_ignore_ascii_case("markdown")
                || ext.eq_ignore_ascii_case("json")
                || ext.eq_ignore_ascii_case("tsv") => {}
        _ => {
            if desired == "report.md" {
                path.set_extension("report.md");
            } else {
                path.set_extension(desired);
            }
        }
    }
    ensure_parent_dir(&path)?;
    Ok(Some(path))
}

fn write_graph_characterization_report(
    gfa_output: &str,
    reference_names: &[String],
    graph_report: &GraphReportCliOpts,
    report_path: &Path,
    range_name: &str,
) -> io::Result<()> {
    let mut options = graph_report.options(reference_names);
    if options.povu_reference_names.is_empty() && !range_name.is_empty() {
        options.povu_reference_names.push(range_name.to_string());
    }
    let report =
        impg::graph_report::describe_gfa(report_path.display().to_string(), gfa_output, &options)?;
    let text = impg::graph_report::format_report(&report, &graph_report.graph_report_format)?;
    ensure_parent_dir(report_path)?;
    let mut out = BufWriter::new(File::create(report_path)?);
    out.write_all(text.as_bytes())?;
    out.flush()?;
    info!(
        "Wrote graph characterization report {}",
        report_path.display()
    );
    Ok(())
}

fn render_graph_image(
    gfa_output: &str,
    gfa_input_path: Option<&Path>,
    render_path: &Path,
    graph_render: &GraphRenderOpts,
    threads: usize,
) -> io::Result<()> {
    if !gfa_output.lines().any(|line| line.starts_with("S\t")) {
        warn!(
            "Skipping graph render to {} because the query graph has no segment records",
            render_path.display()
        );
        return Ok(());
    }

    let mut temp_gfa = None;
    let input_path = if let Some(path) = gfa_input_path {
        path.to_path_buf()
    } else {
        let mut temp = tempfile::Builder::new()
            .prefix("impg-render-")
            .suffix(".gfa")
            .tempfile()?;
        temp.write_all(gfa_output.as_bytes())?;
        temp.flush()?;
        let path = temp.path().to_path_buf();
        temp_gfa = Some(temp);
        path
    };

    let t0 = Instant::now();
    let mut command = Command::new("gfalook");
    command
        .arg("-i")
        .arg(&input_path)
        .arg("-o")
        .arg(render_path)
        .arg("-x")
        .arg(graph_render.render_graph_width.to_string())
        .arg("-y")
        .arg(graph_render.render_graph_height.to_string())
        .arg("-a")
        .arg(graph_render.render_graph_path_height.to_string())
        .arg("-t")
        .arg(threads.max(1).to_string());
    if graph_render.render_graph_mean_depth {
        command.arg("-m");
    }
    let status = command.status().map_err(|e| {
        if e.kind() == io::ErrorKind::NotFound {
            io::Error::new(
                io::ErrorKind::NotFound,
                "Could not run gfalook for --render-graph; install gfalook or omit --render-graph",
            )
        } else {
            io::Error::other(format!("Failed to run gfalook: {e}"))
        }
    })?;
    drop(temp_gfa);
    if !status.success() {
        return Err(io::Error::other(format!(
            "gfalook failed while rendering {}",
            render_path.display()
        )));
    }
    info!(
        "Rendered query graph image {} in {}",
        render_path.display(),
        format_duration(t0.elapsed())
    );
    Ok(())
}

/// Load/generate index based on common and alignment options
/// Output settings of `impg similarity`.
struct SimilarityOutput {
    engine: similarity::SimilarityEngine,
    distances: bool,
    all: bool,
    delim: Option<char>,
    delim_pos: u16,
    pca: bool,
    pca_components: usize,
    pca_measure: String,
    polarize_n_prev: usize,
    polarize_guide_samples: Option<Vec<String>>,
}

/// Query the regions of `query` on `impg` and write the similarities (or
/// the PCA) of `impg similarity`.
fn run_similarity_command(
    impg: &impl ImpgIndex,
    query: &QueryOpts,
    force_large_region: bool,
    sequence_index: &UnifiedSequenceIndex,
    subset_filter: Option<&SubsetFilter>,
    output: SimilarityOutput,
) -> io::Result<()> {
    // Validate target_range and target_bed before any expensive operations
    let target_ranges = {
        let mut targets = Vec::new();

        if let Some(target_range_str) = &query.target_range {
            let (target_name, target_range, name) = if target_range_str.contains(':') {
                partition::parse_target_range(target_range_str)?
            } else {
                // No interval specified: use the whole sequence [0, len)
                let seq_name = target_range_str;
                let seq_id = impg.seq_index().get_id(seq_name).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::NotFound,
                        format!("Sequence '{seq_name}' not found in index"),
                    )
                })?;
                let seq_len = impg.seq_index().get_len_from_id(seq_id).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("Could not get length for sequence '{seq_name}'"),
                    )
                })? as i32;
                let name = format!("{}:{}-{}", seq_name, 0, seq_len);
                (seq_name.to_string(), (0, seq_len), name)
            };
            validate_sequence_range(
                &target_name,
                target_range.0,
                target_range.1,
                impg.seq_index(),
            )?;
            validate_region_size(
                target_range.0,
                target_range.1,
                "gfa",
                query.effective_merge_distance(),
                force_large_region,
            )?;
            targets.push((target_name, target_range, name));
        }

        if let Some(target_bed) = &query.target_bed {
            let bed_targets = partition::parse_bed_file(target_bed)?;
            for (target_name, target_range, name) in bed_targets {
                validate_sequence_range(
                    &target_name,
                    target_range.0,
                    target_range.1,
                    impg.seq_index(),
                )?;
                validate_region_size(
                    target_range.0,
                    target_range.1,
                    "gfa",
                    query.effective_merge_distance(),
                    force_large_region,
                )?;
                targets.push((target_name, target_range, name));
            }
        }

        targets
    };
    // Note: Already validated that either target_range or target_bed is present

    info!("Parsed {} target ranges from BED file", target_ranges.len());

    // Query all regions serially (already parallelized internally)
    let mut all_query_data = Vec::new();
    for (target_name, target_range, _name) in target_ranges.into_iter() {
        let mut results = perform_query(
            impg,
            &target_name,
            target_range,
            false, // Don't need CIGAR for similarity
            query.min_result_identity,
            query.min_output_length,
            query.transitive,
            query.transitive_opts.transitive_dfs,
            &query.transitive_opts,
            Some(sequence_index),
            query.approximate,
            subset_filter,
            true, // Similarity compares homologs of the region in its orientation
        )?;

        let region_label = format!("{}:{}-{}", target_name, target_range.0, target_range.1);

        // Merge intervals if needed
        merge_query_adjusted_intervals(
            &mut results,
            query.effective_merge_distance(),
            query.merge_strands_for_output("similarity"),
        );

        // Extract query intervals
        let query_intervals: Vec<Interval<u32>> = results
            .iter()
            .map(|(query_interval, _, _)| *query_interval)
            .collect();

        all_query_data.push((query_intervals, region_label));
    }

    // Process all regions in parallel
    similarity::compute_and_output_similarities(
        impg,
        all_query_data,
        sequence_index,
        output.engine,
        output.distances,
        output.all,
        output.delim,
        output.delim_pos,
        output.pca,
        output.pca_components,
        &output.pca_measure,
        output.polarize_n_prev,
        output.polarize_guide_samples.as_deref(),
    )?;
    Ok(())
}

/// Depth of the regions (with `-r`/`-b`) or of the whole pangenome on `impg`.
fn run_depth_command(
    impg: &impl ImpgIndex,
    config: &depth::DepthConfig,
    regions: Option<&[(String, (i32, i32))]>,
    sample_filter: Option<&rustc_hash::FxHashSet<String>>,
    global: &depth::GlobalDepthOptions,
) -> io::Result<()> {
    match regions {
        Some(regions) => depth::compute_depth_regions(
            impg,
            config,
            regions,
            global.separator,
            sample_filter,
            global.output_prefix,
        ),
        None => depth::compute_depth_global(impg, config, global),
    }
}

/// Untangle the queries of `opts` on `impg` and write the output (and the cut
/// points) of `impg untangle`.
fn run_untangle_command(
    impg: &impl ImpgIndex,
    opts: &UntangleOpts,
    config: untangle::UntangleConfig,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<()> {
    let format = opts.output_format();
    let seq_index = impg.seq_index();
    let queries = untangle::sequence_ids(
        seq_index,
        sequence_index,
        opts.query_name.as_deref(),
        opts.query_list.as_deref(),
        "query",
    )?;
    let target_ids = untangle::sequence_ids(
        seq_index,
        sequence_index,
        opts.target_name.as_deref(),
        opts.target_list.as_deref(),
        "target",
    )?;
    let mut targets = vec![false; seq_index.len()];
    for &t in &target_ids {
        targets[t as usize] = true;
    }
    info!(
        "Index: {} sequences; {} queries, {} targets",
        seq_index.len(),
        queries.len(),
        target_ids.len()
    );

    let cut_points = match &opts.cut_points_input {
        Some(path) => Some(untangle::read_cut_points(path, seq_index, &queries)?),
        None => None,
    };
    let segmentation = match (&cut_points, opts.window) {
        (Some(cuts), _) => untangle::Segmentation::CutPoints(cuts),
        (None, Some(window)) => untangle::Segmentation::Window {
            window,
            merge_dist: opts.merge_dist,
        },
        (None, None) => unreachable!("clap requires --window or --cut-points-input"),
    };
    let result = untangle::run_untangle(
        impg,
        &queries,
        &targets,
        &segmentation,
        &config,
        sequence_index,
    )?;

    if let Some(path) = &opts.cut_points_output {
        let mut out =
            BufWriter::new(File::create(path).map_err(|e| {
                io::Error::new(e.kind(), format!("failed to create '{path}': {e}"))
            })?);
        let n = untangle::write_cut_points(&mut out, &result.cut_points, seq_index)?;
        out.flush()?;
        info!("Wrote {n} cut points to {path}");
    }
    let mut out = BufWriter::new(io::stdout());
    let rows = untangle::write_output(&mut out, format, &result, seq_index)?;
    out.flush()?;
    info!("Wrote {rows} {} lines to stdout", format.name());
    Ok(())
}

/// Refine the regions of `refine` on `impg` and write the table (and the
/// support BED) of `impg refine`.
fn run_refine_command(
    impg: &impl ImpgIndex,
    refine: &RefineOpts,
    syng: Option<refine::SyngRefine<'_>>,
) -> io::Result<()> {
    let subset_filter = load_subset_filter_if_provided(&refine.query.subset_sequence_list)?;

    let target_ranges = if let Some(target_range_str) = &refine.query.target_range {
        let (target_name, target_range, name) = partition::parse_target_range(target_range_str)?;
        validate_sequence_range(
            &target_name,
            target_range.0,
            target_range.1,
            impg.seq_index(),
        )?;
        validate_range_min_length(
            target_range.0,
            target_range.1,
            &name,
            refine.query.transitive_opts.effective_min_transitive_len(),
        )?;
        vec![(target_name, target_range, name)]
    } else if let Some(target_bed) = &refine.query.target_bed {
        let targets = partition::parse_bed_file(target_bed)?;
        let mut validated = Vec::with_capacity(targets.len());
        for (seq_name, (start, end), name) in targets {
            validate_sequence_range(&seq_name, start, end, impg.seq_index())?;
            validate_range_min_length(
                start,
                end,
                &name,
                refine.query.transitive_opts.effective_min_transitive_len(),
            )?;
            validated.push((seq_name, (start, end), name));
        }
        validated
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Either --target-range or --target-bed must be provided",
        ));
    };

    // Parse blacklist BED file if provided
    let blacklist = if let Some(ref blacklist_path) = refine.blacklist_bed {
        Some(refine::parse_blacklist_bed(blacklist_path)?)
    } else {
        None
    };

    let support_level = refine
        .pansn_mode
        .unwrap_or(sweepga::pansn::PanSnLevel::Sequence);

    let config = refine::RefineConfig {
        span_bp: refine.span_bp,
        max_extension: refine.max_extension,
        extension_step: refine.extension_step,
        support_level,
        merge_distance: refine.query.effective_merge_distance(),
        min_identity: refine.query.min_result_identity,
        use_transitive_bfs: refine.query.transitive,
        use_transitive_dfs: refine.query.transitive_opts.transitive_dfs,
        max_transitive_depth: refine.query.transitive_opts.max_depth,
        min_transitive_len: refine.query.transitive_opts.effective_min_transitive_len(),
        min_distance_between_ranges: refine.query.transitive_opts.min_distance_between_ranges,
        subset_filter: subset_filter.as_ref(),
        blacklist: blacklist.as_ref(),
        approximate_mode: refine.query.approximate,
        syng,
    };

    let mut records = refine::run_refine(impg, &target_ranges, config)?;
    info!(
        "Refining {} targets with max_extension={} (level: {:?})",
        target_ranges.len(),
        refine.max_extension,
        support_level
    );
    let mut writer = BufWriter::new(io::stdout());
    let mut support_writer = if let Some(path) = &refine.support_output {
        let support_path = Path::new(path);
        if let Some(parent) = support_path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        Some(BufWriter::new(File::create(support_path)?))
    } else {
        None
    };

    // Write header
    writeln!(
        writer,
        "#chrom\tstart\tend\tname\toriginal.support\tnew.support\tleft.extension.bp\tright.extension.bp"
    )?;

    for record in records.drain(..) {
        let original_range = format!(
            "{}:{}-{}",
            record.chrom, record.original_start, record.original_end
        );
        let mut name_field = record.label.clone();
        if name_field.trim().is_empty() || name_field == "." {
            name_field = original_range.clone();
        }

        // Emit an informative BED-like row: chrom start end name new_support old_support left_extension right_extension.
        // Maximizing the sample count while minimizing the expansion helps avoid loci that start or end inside SVs.
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            record.chrom,
            record.refined_start,
            record.refined_end,
            name_field,
            record.original_support_count,
            record.support_count,
            record.applied_left_extension,
            record.applied_right_extension
        )?;

        if let Some(ref mut support_out) = support_writer {
            for entity in &record.support_entities {
                writeln!(
                    support_out,
                    "{}\t{}\t{}\t{}",
                    entity.sequence, entity.start, entity.end, name_field
                )?;
            }
        }
    }
    writer.flush()?;
    if let Some(mut support_out) = support_writer {
        support_out.flush()?;
    }

    Ok(())
}

fn initialize_index(
    common: &CommonOpts,
    alignment: &AlignmentOpts,
    alignment_files: &[String],
    sequence_files: Vec<String>,
    approximate: bool,
) -> io::Result<ImpgWrapper> {
    // The list of alignment files (PAF, 1ALN, or TPA) is pre-resolved
    info!("Found {} alignment file(s)", alignment_files.len());

    let seq_files_opt = if sequence_files.is_empty() {
        None
    } else {
        Some(sequence_files.as_slice())
    };

    // Determine index mode: explicit mode takes priority, then auto threshold
    let use_per_file = match alignment.index_mode {
        IndexMode::PerFile => {
            if alignment.index.is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Cannot use -i/--index with --index-mode per-file",
                ));
            }
            true
        }
        IndexMode::Single => false,
        IndexMode::Auto => {
            if alignment.index.is_some() {
                // Explicit -i path implies single index
                false
            } else if alignment_files.len() >= 100 {
                warn!(
                    "Auto-switching to per-file indexing ({} files >= 100). \
                     Override with --index-mode single or --index-mode per-file.",
                    alignment_files.len(),
                );
                true
            } else {
                false
            }
        }
    };

    let impg = if use_per_file {
        load_or_build_per_file_index(
            alignment_files,
            common.threads,
            alignment.force_reindex,
            seq_files_opt,
            alignment.alignment_list.as_deref(),
            !alignment.unidirectional,
        )?
    } else {
        ImpgWrapper::from_single(load_or_build_single_index(
            alignment_files,
            common.threads,
            alignment.index.as_deref(),
            seq_files_opt,
            alignment.force_reindex,
            !alignment.unidirectional,
        )?)
    };
    if approximate {
        info!("--approximate reads no sequences: not checking the sequence files against the tracepoint alignments");
    } else {
        check_tracepoint_sequences(&impg, alignment_files, &sequence_files)?;
    }
    Ok(impg)
}

/// Refuse sequence files that lack sequences of tracepoint alignments (.1aln/.tpa). Rebuilding a
/// CIGAR from tracepoints fetches both sequences of every record a query touches, so a missing
/// sequence would otherwise stop the run in the middle of a query.
fn check_tracepoint_sequences(
    impg: &ImpgWrapper,
    alignment_files: &[String],
    sequence_files: &[String],
) -> io::Result<()> {
    if sequence_files.is_empty()
        || !alignment_files.iter().any(|f| f.ends_with(".1aln") || f.ends_with(".tpa"))
    {
        return Ok(());
    }
    let index = UnifiedSequenceIndex::from_files(sequence_files)?;
    let mut missing = Vec::new();
    for name in impg.seq_index().name_to_id.keys() {
        match index.get_sequence_length(name) {
            Ok(_) => {}
            Err(e) if e.kind() == io::ErrorKind::NotFound => missing.push(name.as_str()),
            Err(e) => return Err(e),
        }
    }
    missing.sort_unstable();
    info!(
        "Checked the {} sequences of the tracepoint alignments against {} sequence file(s): {} missing",
        impg.seq_index().len(),
        sequence_files.len(),
        missing.len()
    );
    if missing.is_empty() {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        format!(
            "{} of the {} sequences of the tracepoint alignments are not in the sequence files ({}): {}{}. Tracepoint alignments need every sequence they align, to rebuild CIGARs",
            missing.len(),
            impg.seq_index().len(),
            sequence_files.join(", "),
            missing[..missing.len().min(5)].join(", "),
            if missing.len() > 5 { format!(" and {} more", missing.len() - 5) } else { String::new() }
        ),
    ))
}

/// Initialize MultiImpg from per-file indices
fn load_or_build_per_file_index(
    alignment_files: &[String],
    threads: NonZeroUsize,
    force_reindex: bool,
    sequence_files: Option<&[String]>,
    alignment_list: Option<&str>,
    bidirectional: bool,
) -> io::Result<ImpgWrapper> {
    use indicatif::{ProgressBar, ProgressStyle};
    use std::path::{Path, PathBuf};
    use std::sync::atomic::{AtomicUsize, Ordering};

    // Generate per-file index paths
    let index_paths: Vec<PathBuf> = alignment_files
        .iter()
        .map(|f| PathBuf::from(format!("{}.impg", f)))
        .collect();

    // Check which indices need to be built
    let indices_to_build: Vec<usize> = if force_reindex {
        (0..alignment_files.len()).collect()
    } else {
        index_paths
            .iter()
            .enumerate()
            .filter(|(_, path)| !path.exists())
            .map(|(i, _)| i)
            .collect()
    };

    let direction = if bidirectional {
        "bidirectional"
    } else {
        "unidirectional"
    };
    let total = alignment_files.len();
    let to_build = indices_to_build.len();
    if to_build == 0 {
        info!(
            "Using per-file indexing mode ({} {} index file(s) up to date)",
            total, direction
        );
    } else if force_reindex {
        info!("Using per-file indexing mode (force rebuild)");
        info!(
            "Building {} of {} {} index file(s)...",
            to_build, total, direction
        );
    } else {
        info!("Using per-file indexing mode");
        info!(
            "Building {} of {} {} index file(s) ({} already up to date)...",
            to_build,
            total,
            direction,
            total - to_build
        );
    }

    if !indices_to_build.is_empty() {
        // Create progress bar at info level (not at error-only or debug level)
        let pb = if log::log_enabled!(log::Level::Info) && !log::log_enabled!(log::Level::Debug) {
            let progress_bar = ProgressBar::new(indices_to_build.len() as u64);
            progress_bar.set_style(
                ProgressStyle::default_bar()
                    .template("{spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} ({eta})")
                    .unwrap()
                    .progress_chars("#>-")
            );
            Some(progress_bar)
        } else {
            None
        };

        let completed = AtomicUsize::new(0);
        // Indices build at once: each gets its share of the threads, so the
        // PAF text held stays about 1 MiB per thread in total
        let index_threads =
            NonZeroUsize::new(threads.get() / indices_to_build.len().clamp(1, threads.get()))
                .expect("threads >= indices in parallel");

        // Build indices in parallel
        let build_results: Vec<io::Result<()>> = indices_to_build
            .par_iter()
            .map(|&i| {
                let aln_file = &alignment_files[i];
                let index_path = &index_paths[i];

                debug!("Building index for {}", aln_file);

                // Build index for this single alignment file (no progress bar, tracked at per-file level)
                let single_file = vec![aln_file.clone()];
                let impg = build_single_index(
                    &single_file,
                    index_threads,
                    Some(index_path.to_string_lossy().as_ref()),
                    sequence_files,
                    false,
                    bidirectional,
                )?;

                // Save the index
                let file = File::create(index_path)?;
                let mut writer = BufWriter::new(file);
                impg.serialize_with_forest_map(&mut writer)?;

                debug!("Built index: {:?}", index_path);

                // Update progress
                completed.fetch_add(1, Ordering::Relaxed);
                if let Some(ref progress_bar) = pb {
                    progress_bar.inc(1);
                }

                Ok(())
            })
            .collect();

        if let Some(progress_bar) = pb {
            progress_bar.finish_with_message("Completed building indices");
        }

        // Check for errors
        for result in build_results {
            result?;
        }
    }

    index_paths
        .par_iter()
        .try_for_each(|path| check_index_direction(&path.to_string_lossy(), bidirectional))?;

    // Load MultiImpg from all per-file indices
    let multi = if let Some(list_path) = alignment_list {
        // Use cache when alignment list file is available
        MultiImpg::load_with_cache(
            &index_paths,
            alignment_files,
            sequence_files,
            Path::new(list_path),
        )?
    } else {
        // No list file, can't use cache (e.g., --alignment-files mode)
        MultiImpg::load_from_files(&index_paths, alignment_files, sequence_files)?
    };

    Ok(ImpgWrapper::from_multi(multi))
}

/// Resolve the list of alignment files (PAF, 1ALN, or TPA) from either --alignment-files or --alignment-list
fn resolve_alignment_files(alignment: &AlignmentOpts) -> io::Result<Vec<String>> {
    let alignment_files = if !alignment.alignment_files.is_empty() {
        alignment.alignment_files.clone()
    } else if let Some(alignment_list_file) = &alignment.alignment_list {
        let files = impg::commands::read_list_file(alignment_list_file)?;
        if files.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("No valid alignment files found in list file: {alignment_list_file}"),
            ));
        }

        files
    } else {
        // Neither alignment_files nor alignment_list provided
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Either --alignment-files or --alignment-list must be provided",
        ));
    };

    // Check if the number of PAF files exceeds u32::MAX
    if alignment_files.len() > u32::MAX as usize {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Too many PAF files specified: {} (maximum allowed: {})",
                alignment_files.len(),
                u32::MAX
            ),
        ));
    }

    Ok(alignment_files)
}

fn load_or_build_single_index(
    alignment_files: &[String],
    threads: NonZeroUsize,
    custom_index: Option<&str>,
    sequence_files: Option<&[String]>,
    force_reindex: bool,
    bidirectional: bool,
) -> io::Result<Impg> {
    let index_file = get_combined_index_filename(alignment_files, custom_index);

    let direction = if bidirectional {
        "bidirectional"
    } else {
        "unidirectional"
    };
    let per_file_hint = if custom_index.is_some() && alignment_files.len() >= 100 {
        format!(
            " (drop -i or use --index-mode per-file for per-file indexing with {} files)",
            alignment_files.len()
        )
    } else {
        String::new()
    };

    if force_reindex {
        info!(
            "Using single indexing mode (force rebuild){}",
            per_file_hint
        );
        info!(
            "Building 1 {} index file processing {} alignment file(s)...",
            direction,
            alignment_files.len()
        );
        return build_single_index(
            alignment_files,
            threads,
            custom_index,
            sequence_files,
            true,
            bidirectional,
        );
    }

    if !std::path::Path::new(&index_file).exists() {
        info!("Using single indexing mode{}", per_file_hint);
        info!(
            "Building 1 {} index file processing {} alignment file(s)...",
            direction,
            alignment_files.len()
        );
        return build_single_index(
            alignment_files,
            threads,
            custom_index,
            sequence_files,
            true,
            bidirectional,
        );
    }

    // Load existing index
    info!("Reading IMPG index from {index_file}");
    check_index_direction(&index_file, bidirectional)?;

    // Check if all alignment files are newer than the index
    let index_file_metadata = std::fs::metadata(&index_file)?;
    let index_file_ts = index_file_metadata.modified().ok();

    if let Some(index_ts) = index_file_ts {
        alignment_files.par_iter().for_each(|alignment_file| {
            if let Ok(alignment_file_metadata) = std::fs::metadata(alignment_file) {
                if let Ok(alignment_file_ts) = alignment_file_metadata.modified() {
                    if alignment_file_ts > index_ts {
                        warn!(
                            "WARNING:\tAlignment file {alignment_file} has been modified since impg index creation."
                        );
                    }
                }
            }
        });
    }

    // Load from embedded format
    let file = File::open(&index_file)?;
    let reader = BufReader::new(file);

    Impg::load_from_file(reader, alignment_files, index_file, sequence_files)
}

/// Refuse an index built in the other direction than the one this run asks for:
/// an existing bidirectional index answered `--unidirectional` with reverse edges.
fn check_index_direction(index_file: &str, bidirectional: bool) -> io::Result<()> {
    let built = impg::impg::index_built_bidirectional(index_file)?;
    if built == bidirectional {
        return Ok(());
    }
    let name = |b: bool| if b { "bidirectional" } else { "unidirectional" };
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        format!(
            "The index '{index_file}' is {}, but this run asks for a {} index. \
             Rebuild it with --force-reindex, or run with the direction it was built in.",
            name(built),
            name(bidirectional)
        ),
    ))
}

fn build_single_index(
    alignment_files: &[String],
    threads: NonZeroUsize,
    custom_index: Option<&str>,
    sequence_files: Option<&[String]>,
    show_progress: bool,
    bidirectional: bool,
) -> io::Result<Impg> {
    use indicatif::{ProgressBar, ProgressStyle};

    let index_file = get_combined_index_filename(alignment_files, custom_index);
    debug!("Creating index: {index_file}");

    if bidirectional {
        debug!("Building bidirectional index");
    } else {
        debug!("Building unidirectional index");
    }

    let num_alignment_files = alignment_files.len();

    // Create progress bar at info level (not at error-only or debug level)
    let pb = if show_progress
        && log::log_enabled!(log::Level::Info)
        && !log::log_enabled!(log::Level::Debug)
    {
        let progress_bar = ProgressBar::new(num_alignment_files as u64);
        progress_bar.set_style(
            ProgressStyle::default_bar()
                .template("{spinner:.green} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} ({eta})")
                .unwrap()
                .progress_chars("#>-")
        );
        Some(progress_bar)
    } else {
        None
    };

    // Files parse at once: each gets its share of the threads (PAF parse
    // blocks, BGZF workers), so the total stays about one per thread
    let file_threads =
        NonZeroUsize::new(threads.get() / num_alignment_files.clamp(1, threads.get()))
            .expect("threads >= files in parallel");
    // Process alignment files in parallel, using a per-file local SequenceIndex to avoid global locking
    // We will merge names after parsing and remap IDs in a parallel pass.
    let mut records_by_file_with_local_index: Vec<(Vec<AlignmentRecord>, String, SequenceIndex)> =
        (0..alignment_files.len())
            .into_par_iter()
            .map(
                |file_index| -> io::Result<(Vec<AlignmentRecord>, String, SequenceIndex)> {
                    let aln_file = &alignment_files[file_index];

                    debug!(
                        "Processing alignment file ({}/{num_alignment_files}): {aln_file}",
                        file_index + 1
                    );

                    // Local sequence index for this file only
                    let mut local_seq_index = SequenceIndex::new();

                    // Detect file format and parse accordingly
                    let format = AlignmentFormat::from_path(aln_file).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            format!("Unsupported alignment format: {aln_file}"),
                        )
                    })?;

                    let records = match format {
                        AlignmentFormat::Paf => {
                            let file = File::open(aln_file).map_err(|e| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("Failed to open PAF file: {}", e),
                                )
                            })?;
                            impg::paf::parse_paf_file(
                                aln_file,
                                file,
                                file_threads,
                                &mut local_seq_index,
                            )
                            .map_err(|e| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("Failed to parse PAF records: {}", e),
                                )
                            })?
                        }
                        AlignmentFormat::OneAln => {
                            let parser = OneAlnParser::new(aln_file.clone(), sequence_files)
                                .map_err(|e| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        format!("Failed to create 1aln parser: {}", e),
                                    )
                                })?;
                            parser.parse_alignments(&mut local_seq_index).map_err(|e| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("Failed to parse 1aln records: {}", e),
                                )
                            })?
                        }
                        AlignmentFormat::Tpa => {
                            let parser = TpaParser::new(aln_file.clone()).map_err(|e| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("Failed to create TPA parser: {}", e),
                                )
                            })?;
                            parser
                                .parse_alignments(&mut local_seq_index, threads.get())
                                .map_err(|e| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        format!("Failed to parse TPA records: {}", e),
                                    )
                                })?
                        }
                    };
                    debug!(
                        "Parsed {} alignment records from file: {aln_file}",
                        records.len()
                    );

                    // Update progress bar
                    if let Some(ref progress_bar) = pb {
                        progress_bar.inc(1);
                    }

                    Ok((records, aln_file.clone(), local_seq_index))
                },
            )
            .collect::<Result<Vec<_>, _>>()?; // Propagate any errors

    if let Some(progress_bar) = pb {
        progress_bar.finish_with_message("Completed parsing alignment files");
    }

    // Build a temporary union of all sequence names and lengths from local indices
    let mut tmp_union_index = SequenceIndex::new();
    for (_, aln_file, local_idx) in &records_by_file_with_local_index {
        for (name, id) in &local_idx.name_to_id {
            let length = local_idx.get_len_from_id(*id).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{aln_file}: sequence '{name}' has no length"),
                )
            })?;
            tmp_union_index
                .get_or_insert_id_checked(name, length)
                .map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{aln_file} and an earlier alignment file disagree: {e}"),
                    )
                })?;
        }
    }

    // Sort sequence names to ensure deterministic order
    let mut sequence_names = tmp_union_index
        .name_to_id
        .keys()
        .cloned()
        .collect::<Vec<String>>();
    sequence_names.par_sort_unstable(); // Order of identical sequence names is irrelevant

    // Create a deterministic global SequenceIndex
    let mut seq_index = SequenceIndex::new();
    for name in &sequence_names {
        let length = tmp_union_index
            .get_id(name)
            .and_then(|id| tmp_union_index.get_len_from_id(id))
            .unwrap_or(0);
        seq_index.get_or_insert_id(name, Some(length));
    }

    // Update query and target IDs with the new SequenceIndex
    records_by_file_with_local_index
        .par_iter_mut()
        .for_each(|(records, _path, local_idx)| {
            for record in records.iter_mut() {
                let query_name = local_idx.get_name(record.query_id).unwrap();
                record.query_id = seq_index.get_id(query_name).unwrap();

                let target_name = local_idx.get_name(record.target_id).unwrap();
                record.target_id = seq_index.get_id(target_name).unwrap();
            }
        });

    // Drop local indices and keep only (records, path)
    let records_by_file: Vec<(Vec<AlignmentRecord>, String)> = records_by_file_with_local_index
        .into_iter()
        .map(|(records, path, _)| (records, path))
        .collect();

    let impg = Impg::from_multi_alignment_records(
        &records_by_file,
        seq_index,
        sequence_files,
        bidirectional,
    )
    .map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Failed to create index: {e}"),
        )
    })?;

    // Serialize the index with embedded forest map
    let index_file_path = index_file.clone();
    let file = File::create(&index_file_path)?;
    let mut writer = BufWriter::new(file);
    impg.serialize_with_forest_map(&mut writer)?;

    Ok(impg)
}

fn get_combined_index_filename(alignment_files: &[String], custom_index: Option<&str>) -> String {
    if let Some(index) = custom_index {
        return index.to_string();
    }

    if alignment_files.len() == 1 {
        format!("{}.impg", alignment_files[0])
    } else {
        // For multiple files, create a hash of the sorted filenames

        let mut file_refs: Vec<&str> = alignment_files.iter().map(|s| s.as_str()).collect();
        file_refs.sort();

        let mut hasher = DefaultHasher::new();
        for file in &file_refs {
            file.hash(&mut hasher);
        }

        format!("combined_{:016x}.impg", hasher.finish())
    }
}

/// Whether an output format reports each result's strand relative to the
/// queried region (homologs of the region), as opposed to pairwise records whose
/// strand must stay consistent with the CIGAR of one alignment hop.
fn output_composes_strand(output_format: &str) -> bool {
    match output_format {
        "bed" | "gfa" | "vcf" | "maf" | "fasta" | "fasta-aln" | "gbwt" => true,
        // Pairwise records: strand is that of the alignment the CIGAR comes from.
        // `fasta+paf` shares one result set with its PAF, so it stays pairwise.
        "bedpe" | "paf" | "fasta+paf" => false,
        // Formats are validated against the list in the query command first.
        other => unreachable!("output format '{other}' passed validation but has no strand rule"),
    }
}

fn perform_query(
    impg: &impl ImpgIndex,
    target_name: &str,
    target_range: (i32, i32),
    store_cigar: bool,
    min_result_identity: Option<f64>,
    min_output_length: Option<i32>,
    transitive: bool,
    transitive_dfs: bool,
    transitive_opts: &TransitiveOpts,
    sequence_index: Option<&UnifiedSequenceIndex>,
    approximate_mode: bool,
    subset_filter: Option<&SubsetFilter>,
    compose_strand: bool,
) -> io::Result<Vec<AdjustedInterval>> {
    let (target_start, target_end) = target_range;
    let target_id = impg.seq_index().get_id(target_name).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("Target sequence '{target_name}' not found in index"),
        )
    })?;
    let target_length = impg.seq_index().get_len_from_id(target_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Target sequence '{target_name}' length not found in index"),
        )
    })?;
    if target_end > target_length as i32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Target range end ({target_end}) exceeds the target sequence length ({target_length})"
            ),
        ));
    }

    let results = if transitive {
        if transitive_dfs {
            impg.query_transitive_dfs(
                target_id,
                target_start,
                target_end,
                None,
                transitive_opts.max_depth,
                transitive_opts.effective_min_transitive_len(),
                transitive_opts.min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_result_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            )?
        } else {
            impg.query_transitive_bfs(
                target_id,
                target_start,
                target_end,
                None,
                transitive_opts.max_depth,
                transitive_opts.effective_min_transitive_len(),
                transitive_opts.min_distance_between_ranges,
                min_output_length,
                store_cigar,
                min_result_identity,
                sequence_index,
                approximate_mode,
                subset_filter,
                compose_strand,
            )?
        }
    } else {
        let mut res = impg.query(
            target_id,
            target_start,
            target_end,
            store_cigar,
            min_result_identity,
            sequence_index,
            approximate_mode,
        )?;
        // Filter by minimum output length for regular queries
        // (the input range at index 0 stays, as in transitive queries)
        if let Some(min_len) = min_output_length {
            let mut index = 0usize;
            res.retain(|(query_interval, _, _)| {
                index += 1;
                index == 1 || (query_interval.last - query_interval.first).abs() >= min_len
            });
        }

        // Apply subset filter for non-transitive queries (transitive queries filter during exploration)
        if let Some(filter) = subset_filter {
            apply_subset_filter(impg, target_id, &mut res, Some(filter));
        }

        res
    };

    info!(
        "Collected {} results (excluding input range)",
        results.len().saturating_sub(1)
    ); // Exclude the first element (the input range itself)

    Ok(results)
}

/// Load subset filter if path is provided
fn load_subset_filter_if_provided(path: &Option<String>) -> io::Result<Option<SubsetFilter>> {
    if let Some(ref list_path) = path {
        let filter = load_subset_filter(list_path)?;
        info!(
            "Loaded {} sequence names from subset list {}",
            filter.entry_count(),
            list_path
        );
        Ok(Some(filter))
    } else {
        Ok(None)
    }
}

/// Convert syng `HomologousInterval`s into `AdjustedInterval`s so syng output
/// can flow through the common merge + emit pipeline (output_results_bed,
/// output_results_bedpe). CIGAR is always empty — syng has no per-base
/// alignment. The first interval is the homologous result interval, matching
/// the alignment-backed path's BED/BEDPE emitters.
fn syng_intervals_to_adjusted(
    intervals: &[impg::syng::HomologousInterval],
    query_name: &str,
    range_start: i32,
    range_end: i32,
    seq_index: &SequenceIndex,
) -> Vec<AdjustedInterval> {
    let Some(query_id) = seq_index.get_id(query_name) else {
        return Vec::new();
    };
    let target = Interval::new(range_start, range_end, query_id);
    let mut adjusted: Vec<AdjustedInterval> = intervals
        .iter()
        .filter_map(|iv| {
            let homolog_id = seq_index.get_id(&iv.genome)?;
            let homolog = if iv.strand == '-' {
                Interval::new(iv.end as i32, iv.start as i32, homolog_id)
            } else {
                Interval::new(iv.start as i32, iv.end as i32, homolog_id)
            };
            Some((homolog, Vec::<CigarOp>::new(), target))
        })
        .collect();
    // The transitive walk marks the query range visited and never returns
    // it; the alignment backend reports it first, so add it when missing.
    let covered = adjusted.iter().any(|(h, _, _)| {
        h.metadata == query_id
            && h.first.min(h.last) < range_end
            && h.first.max(h.last) > range_start
    });
    if !covered {
        adjusted.insert(0, (target, Vec::new(), target));
    }
    adjusted
}

fn syng_intervals_to_merged_query_intervals(
    intervals: &[impg::syng::HomologousInterval],
    query_name: &str,
    range_start: i32,
    range_end: i32,
    seq_index: &SequenceIndex,
    merge_distance: i32,
    merge_strands: bool,
) -> Vec<Interval<u32>> {
    let mut adjusted =
        syng_intervals_to_adjusted(intervals, query_name, range_start, range_end, seq_index);
    merge_query_adjusted_intervals(&mut adjusted, merge_distance, merge_strands);
    adjusted
        .into_iter()
        .map(|(query_interval, _, _)| query_interval)
        .collect()
}

fn build_genotype_query_gfa(
    index_path: &str,
    target_range: &str,
    sequence: &SequenceOpts,
    engine_cli: &EngineCliOpts,
    threads: usize,
    syng_padding: u64,
    syng_extension: u64,
) -> io::Result<(String, String)> {
    let syng_prefix = detect_syng_prefix(index_path).unwrap_or_else(|| index_path.to_string());
    let (target_name, (range_start, range_end), _region_name) =
        partition::parse_target_range(target_range)?;
    if range_start < 0 || range_end <= range_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("target range must be non-empty with non-negative coordinates: {target_range}"),
        ));
    }

    info!(
        "Loading syng index from prefix for dynamic graph: {}",
        syng_prefix
    );
    let syng_index =
        impg::syng::SyngIndex::load(&syng_prefix, impg::syng::SyncmerParams::default())?;
    let seq_index_built = syng_index.build_seq_index();
    let wrapper = impg::SyngImpgWrapper::new(syng_index, seq_index_built, syng_padding);
    let sequence_index = sequence.build_sequence_index()?.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "dynamic genotype graph construction requires --sequence-files or --sequence-list",
        )
    })?;

    let intervals = wrapper.syng_index().query_region_ext(
        &target_name,
        range_start as u64,
        range_end as u64,
        syng_padding,
        syng_extension,
    )?;
    let mut query_intervals = syng_intervals_to_merged_query_intervals(
        &intervals,
        &target_name,
        range_start,
        range_end,
        wrapper.seq_index(),
        0,
        true,
    );
    if query_intervals.is_empty() {
        let target_id = wrapper.seq_index().get_id(&target_name).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("Sequence '{}' not found in syng index", target_name),
            )
        })?;
        query_intervals.push(Interval::new(range_start, range_end, target_id));
    }

    let engine_opts = engine_cli.build(threads)?;
    let scoring_params = Some(engine_cli.parse_poa_scoring()?);
    let gfa_output = impg::dispatch_gfa_engine(
        &wrapper,
        &query_intervals,
        &sequence_index,
        scoring_params,
        &engine_opts,
    )?;
    let sequence_files = sequence.resolve_sequence_files()?.join(",");
    let build_command = format!(
        "impg query -a {index_path} -r {target_range} -o gfa --sequence-files {sequence_files} --gfa-engine {}",
        engine_cli.engine_raw
    );
    Ok((gfa_output, build_command))
}

fn output_results_bed(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    name: &str,
    merge_distance: i32,
    merge_strands: bool,
    original_coordinates: bool,
) -> io::Result<()> {
    let any_empty_cigar = results.iter().any(|(_, c, _)| c.is_empty());
    if any_empty_cigar {
        // 2D merge first — collapses fragmented chains on each target, then
        // falls through to the query-axis merge so downstream BED dedupe
        // across targets still works.
        merge_adjusted_intervals_gap_2d(results, merge_distance);
    }
    merge_query_adjusted_intervals(results, merge_distance, merge_strands);

    for (query_interval, _, _) in results {
        let query_name = impg.seq_index().get_name(query_interval.metadata).unwrap();
        let (first, last, strand) = if query_interval.first <= query_interval.last {
            (query_interval.first, query_interval.last, '+')
        } else {
            (query_interval.last, query_interval.first, '-')
        };

        // Transform coordinates to original sequence space if requested
        let (transformed_name, transformed_first, transformed_last) =
            transform_coordinates_to_original(
                query_name,
                first as u32,
                last as u32,
                original_coordinates,
            );

        writeln!(
            out,
            "{}\t{}\t{}\t{}\t.\t{}",
            transformed_name, transformed_first, transformed_last, name, strand
        )?;
    }

    Ok(())
}

fn output_results_bedpe(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    name: &str,
    merge_distance: i32,
    original_coordinates: bool,
) -> io::Result<()> {
    // If any row lacks a CIGAR (syng output), use the gap-tolerant 2D merge
    // so fragmented chains on the same (query, target, strand) collapse into
    // one alignment. Otherwise keep the existing CIGAR-faithful merge.
    let any_empty_cigar = results.iter().any(|(_, c, _)| c.is_empty());
    if any_empty_cigar {
        merge_adjusted_intervals_gap_2d(results, merge_distance);
    } else {
        merge_adjusted_intervals(results, merge_distance);
    }

    for (overlap_query, cigar, overlap_target) in results {
        let query_name = impg.seq_index().get_name(overlap_query.metadata).unwrap();
        let target_name = impg.seq_index().get_name(overlap_target.metadata).unwrap();
        let (first, last, strand) = if overlap_query.first <= overlap_query.last {
            (overlap_query.first, overlap_query.last, '+')
        } else {
            (overlap_query.last, overlap_query.first, '-')
        };

        // Transform coordinates to original sequence space if requested
        let (transformed_query_name, transformed_first, transformed_last) =
            transform_coordinates_to_original(
                query_name,
                first as u32,
                last as u32,
                original_coordinates,
            );
        let (transformed_target_name, transformed_target_first, transformed_target_last) =
            transform_coordinates_to_original(
                target_name,
                overlap_target.first as u32,
                overlap_target.last as u32,
                original_coordinates,
            );

        // Calculate gap-compressed-identity and block-identity from CIGAR
        let impg::impg::CigarCounts {
            matches,
            mismatches,
            insertions,
            inserted_bp,
            deletions,
            deleted_bp,
            ..
        } = impg::impg::cigar_counts(cigar);
        let gap_compressed_identity =
            (matches as f32) / (matches + mismatches + insertions + deletions) as f32;

        let edit_distance = mismatches + inserted_bp + deleted_bp;
        let block_identity = (matches as f32) / (matches + edit_distance) as f32;

        // Format gi and bi fields without trailing zeros
        let gi_str = format!("{gap_compressed_identity:.6}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string();
        let bi_str = format!("{block_identity:.6}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string();

        // A record without a CIGAR (syng) has no identity: omit both tags.
        let tags = if cigar.is_empty() {
            String::new()
        } else {
            format!("\tgi:f:{gi_str}\tbi:f:{bi_str}")
        };

        // BEDPE supports any number of additional, fields after the standard 10 fields.
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t0\t{}\t+{}",
            transformed_query_name,
            transformed_first,
            transformed_last,
            transformed_target_name,
            transformed_target_first,
            transformed_target_last,
            name,
            strand,
            tags
        )?;
    }

    Ok(())
}

fn output_results_paf(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    name: &str,
    merge_distance: i32,
    original_coordinates: bool,
    sequence_index: Option<&UnifiedSequenceIndex>,
) -> io::Result<()> {
    use std::fmt::Write as _;
    merge_adjusted_intervals(results, merge_distance);

    // Reused across output lines: formatting integers/ops into these avoids a
    // temporary String allocation per CIGAR op (the previous map(format!).collect()).
    let mut cigar_str = String::new();

    for (overlap_query, cigar, overlap_target) in results {
        let query_name = impg.seq_index().get_name(overlap_query.metadata).unwrap();
        let target_name = impg.seq_index().get_name(overlap_target.metadata).unwrap();
        let (first, last, strand) = if overlap_query.first <= overlap_query.last {
            (overlap_query.first, overlap_query.last, '+')
        } else {
            (overlap_query.last, overlap_query.first, '-')
        };

        // Transform coordinates to original sequence space if requested
        let (transformed_query_name, transformed_first, transformed_last) =
            transform_coordinates_to_original(
                query_name,
                first as u32,
                last as u32,
                original_coordinates,
            );
        let (transformed_target_name, transformed_target_first, transformed_target_last) =
            transform_coordinates_to_original(
                target_name,
                overlap_target.first as u32,
                overlap_target.last as u32,
                original_coordinates,
            );

        // Get original sequence lengths when original_sequence_coordinates is enabled
        let query_length = if original_coordinates {
            get_original_sequence_length(&transformed_query_name, sequence_index)?
        } else {
            impg.seq_index()
                .get_len_from_id(overlap_query.metadata)
                .unwrap()
        };

        let target_length = if original_coordinates {
            get_original_sequence_length(&transformed_target_name, sequence_index)?
        } else {
            impg.seq_index()
                .get_len_from_id(overlap_target.metadata)
                .unwrap()
        };

        let impg::impg::CigarCounts {
            matches,
            mismatches,
            insertions,
            inserted_bp,
            deletions,
            deleted_bp,
            block_len,
        } = impg::impg::cigar_counts(cigar);
        let gap_compressed_identity =
            (matches as f32) / (matches + mismatches + insertions + deletions) as f32;

        let edit_distance = mismatches + inserted_bp + deleted_bp;
        let block_identity = (matches as f32) / (matches + edit_distance) as f32;

        // Format bi and gi fields without trailing zeros. Bind the formatted
        // Strings and pass the trimmed &str slices directly (no extra to_string alloc).
        let gi_full = format!("{gap_compressed_identity:.6}");
        let gi_str = gi_full.trim_end_matches('0').trim_end_matches('.');
        let bi_full = format!("{block_identity:.6}");
        let bi_str = bi_full.trim_end_matches('0').trim_end_matches('.');

        cigar_str.clear();
        for op in cigar.iter() {
            let _ = write!(cigar_str, "{}{}", op.len(), op.op());
        }

        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tgi:f:{}\tbi:f:{}\tcg:Z:{}\tan:Z:{}",
            transformed_query_name,
            query_length,
            transformed_first,
            transformed_last,
            strand,
            transformed_target_name,
            target_length,
            transformed_target_first,
            transformed_target_last,
            matches,
            block_len,
            255,
            gi_str,
            bi_str,
            cigar_str,
            name
        )?;
    }

    Ok(())
}

fn output_results_graph(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    target_output_prefix: &Option<String>,
    sequence_index: &UnifiedSequenceIndex,
    output_format: &str,
    reference_names: &[String],
    range_name: &str,
    merge_distance: i32,
    merge_strands: bool,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
    graph_render: &GraphRenderOpts,
    graph_report: &GraphReportCliOpts,
    bed_graph_dir: Option<&Path>,
    threads: usize,
) -> io::Result<()> {
    // Merge intervals if needed
    merge_query_adjusted_intervals(results, merge_distance, merge_strands);

    // Extract query intervals by consuming results - no cloning
    let query_intervals: Vec<Interval<u32>> = results
        .drain(..)
        .map(|(query_interval, _, _)| query_interval)
        .collect();

    let gfa_output = impg::dispatch_gfa_engine(
        impg,
        &query_intervals,
        sequence_index,
        scoring_params,
        engine_opts,
    )?;
    write_graph_output_and_render(
        &gfa_output,
        output_format,
        target_output_prefix,
        output_format,
        reference_names,
        graph_render,
        graph_report,
        bed_graph_dir,
        range_name,
        threads,
    )
}

/// Run `query_window` on each `partition_size` bp window of `range`.
fn query_windows(
    (start, end): (i32, i32),
    partition_size: usize,
    mut query_window: impl FnMut(i32, i32) -> io::Result<Vec<Interval<u32>>>,
) -> io::Result<Vec<Vec<Interval<u32>>>> {
    let mut partitions = Vec::new();
    let mut window_start = start;
    while window_start < end {
        let window_end = (window_start + partition_size as i32).min(end);
        let intervals = query_window(window_start, window_end)?;
        if !intervals.is_empty() {
            partitions.push(intervals);
        }
        window_start = window_end;
    }
    Ok(partitions)
}

/// Partitioned GFA or VCF output for the query command: queries each
/// sub-window, then runs the partitioned GFA pipeline (per-partition
/// engine, lace, gfaffix).
fn output_results_graph_partitioned(
    impg: &impl ImpgIndex,
    target_output_prefix: &Option<String>,
    sequence_index: &UnifiedSequenceIndex,
    scoring_params: Option<(u8, u8, u8, u8, u8, u8)>,
    engine_opts: &EngineOpts,
    target_name: &str,
    target_range: (i32, i32),
    partition_size: usize,
    query: &QueryOpts,
    subset_filter: Option<&SubsetFilter>,
    output_format: &str,
    reference_names: &[String],
    range_name: &str,
    graph_render: &GraphRenderOpts,
    graph_report: &GraphReportCliOpts,
    bed_graph_dir: Option<&Path>,
    threads: usize,
) -> io::Result<()> {
    let partitions = query_windows(target_range, partition_size, |window_start, window_end| {
        let mut results = perform_query(
            impg,
            target_name,
            (window_start, window_end),
            false, // no CIGAR needed for GFA
            query.min_result_identity,
            query.min_output_length,
            query.transitive,
            query.transitive_opts.transitive_dfs,
            &query.transitive_opts,
            Some(sequence_index),
            query.approximate,
            subset_filter,
            output_composes_strand(output_format),
        )?;
        if !results.is_empty() {
            merge_query_adjusted_intervals(
                &mut results,
                query.effective_merge_distance(),
                query.merge_strands_for_output("gfa"),
            );
        }
        Ok(results.into_iter().map(|(qi, _, _)| qi).collect())
    })?;

    let gfa_output = impg::partitioned_gfa_pipeline(
        &partitions,
        impg,
        sequence_index,
        scoring_params,
        engine_opts,
    )?;
    write_graph_output_and_render(
        &gfa_output,
        output_format,
        target_output_prefix,
        output_format,
        reference_names,
        graph_render,
        graph_report,
        bed_graph_dir,
        range_name,
        threads,
    )
}

fn output_results_fasta(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    sequence_index: &UnifiedSequenceIndex,
    _name: &str,
    merge_distance: i32,
    merge_strands: bool,
    reverse_complement: bool,
) -> io::Result<()> {
    merge_query_adjusted_intervals(results, merge_distance, merge_strands);
    let intervals: Vec<Interval<u32>> = results.iter().map(|(qi, _, _)| *qi).collect();
    impg::graph::write_intervals_fasta(out, impg, &intervals, sequence_index, reverse_complement)
}

fn output_results_maf(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    sequence_index: &UnifiedSequenceIndex,
    _name: &str,
    merge_distance: i32,
    merge_strands: bool,
    scoring_params: (u8, u8, u8, u8, u8, u8),
) -> io::Result<()> {
    // Merge intervals if needed
    merge_query_adjusted_intervals(results, merge_distance, merge_strands);

    let query_intervals: Vec<Interval<u32>> = results
        .drain(..)
        .map(|(query_interval, _, _)| query_interval)
        .collect();

    let maf_output = impg::graph::generate_maf_from_intervals(
        impg,
        &query_intervals,
        sequence_index,
        scoring_params,
    );
    writeln!(out, "{maf_output}")?;

    Ok(())
}

fn output_results_fasta_aln(
    impg: &impl ImpgIndex,
    results: &mut Vec<AdjustedInterval>,
    out: &mut dyn Write,
    sequence_index: &UnifiedSequenceIndex,
    _name: String,
    merge_distance: i32,
    merge_strands: bool,
    scoring_params: (u8, u8, u8, u8, u8, u8),
) -> io::Result<()> {
    // Merge intervals as for MAF/GFA (collapse per-query coords, merge strands)
    merge_query_adjusted_intervals(results, merge_distance, merge_strands);

    // Drain query intervals
    let query_intervals: Vec<coitrees::Interval<u32>> =
        results.drain(..).map(|(q, _, _)| q).collect();

    // Ask graph layer to generate aligned FASTA from SPOA's MSA
    let fasta_aln = impg::graph::generate_fasta_alignment_from_intervals(
        impg,
        &query_intervals,
        sequence_index,
        scoring_params,
    );
    out.write_all(fasta_aln.as_bytes())
}

// Merge adjusted intervals by ignoring the target intervals (optimized for simple genomic interval merging in BED and GFA formats)
fn merge_query_adjusted_intervals(
    results: &mut Vec<AdjustedInterval>,
    merge_distance: i32,
    merge_strands: bool,
) {
    if results.len() > 1 && (merge_distance >= 0 || merge_strands) {
        // Sort by sequence ID, start position, and strand (forward first)
        results.par_sort_by_key(|(query_interval, _, _)| {
            let is_forward = query_interval.first <= query_interval.last;
            let start = if is_forward {
                query_interval.first
            } else {
                query_interval.last
            };

            (
                query_interval.metadata, // First sort by sequence ID
                start,                   // Then by actual start position
                !is_forward,             // Finally by strand orientation (forward first)
            )
        });

        let mut write_idx = 0;
        for read_idx in 1..results.len() {
            let (curr_interval, _, _) = &results[write_idx];
            let (next_interval, _, _) = &results[read_idx];

            // Orientation flags
            let curr_is_forward = curr_interval.first <= curr_interval.last;
            let next_is_forward = next_interval.first <= next_interval.last;

            // Extract actual start/end positions based on orientation
            let (curr_start, curr_end) = if curr_is_forward {
                (curr_interval.first, curr_interval.last)
            } else {
                (curr_interval.last, curr_interval.first)
            };

            let (next_start, next_end) = if next_is_forward {
                (next_interval.first, next_interval.last)
            } else {
                (next_interval.last, next_interval.first)
            };

            // Only merge if same sequence and within merge distance (if merge_distance >= 0),
            // and orientation is compatible with merge_strands choice.
            if merge_distance < 0
                || curr_interval.metadata != next_interval.metadata
                || (!merge_strands && curr_is_forward != next_is_forward)
                || next_start > curr_end + merge_distance
            {
                write_idx += 1;
                if write_idx != read_idx {
                    results.swap(write_idx, read_idx);
                }
            } else {
                // Merge intervals, possibly across strands.
                let merged_start = curr_start.min(next_start);
                let merged_end = curr_end.max(next_end);

                // When merging across strands, choose the orientation with the larger span; on ties, keep existing.
                let merged_is_forward = if merge_strands && curr_is_forward != next_is_forward {
                    let curr_len = curr_end.saturating_sub(curr_start);
                    let next_len = next_end.saturating_sub(next_start);
                    if next_len > curr_len {
                        next_is_forward
                    } else {
                        curr_is_forward
                    }
                } else {
                    curr_is_forward
                };

                if merged_is_forward {
                    results[write_idx].0.first = merged_start;
                    results[write_idx].0.last = merged_end;
                } else {
                    results[write_idx].0.first = merged_end;
                    results[write_idx].0.last = merged_start;
                }
            }
        }
        results.truncate(write_idx + 1);

        info!("Collected {} merged intervals", results.len());
    }
}

// Merge adjusted intervals by considering both query and target intervals and the corresponding CIGAR operations
fn merge_adjusted_intervals(results: &mut Vec<AdjustedInterval>, merge_distance: i32) {
    if results.len() > 1 && merge_distance >= 0 {
        // Sort by query ID, query position, target ID, target position
        results.par_sort_by_key(|(query_interval, _, target_interval)| {
            let query_forward = query_interval.first < query_interval.last;

            (
                query_interval.metadata, // Group by query sequence ID
                query_forward,           // Group by orientation (keep same orientations together)
                if query_forward {
                    // Use appropriate position based on orientation
                    query_interval.first // Forward: use start position
                } else {
                    query_interval.last // Reverse: use end position
                },
                target_interval.metadata, // Group by target sequence ID
                target_interval.first,    // Target always forward
            )
        });

        let num_results = results.len();

        // Drain off all entries, taking ownership
        let mut results_iter = results.drain(..);

        // Take the first as the current "in-progress" interval
        if let Some((mut current_query, mut current_cigar, mut current_target)) =
            results_iter.next()
        {
            // Create a new vector to store merged results
            let mut merged_results = Vec::with_capacity(num_results);

            // Iterate through remaining elements
            for (next_query, next_cigar, next_target) in results_iter {
                // Determine orientations
                let query_forward = current_query.first <= current_query.last;
                let next_query_forward = next_query.first <= next_query.last;

                let target_forward = current_target.first <= current_target.last;
                let next_target_forward = next_target.first <= next_target.last;
                if !target_forward || !next_target_forward {
                    panic!("Target intervals should always be in forward!");
                }

                // Check if sequences match and orientations are the same
                if current_query.metadata != next_query.metadata
                    || current_target.metadata != next_target.metadata
                    || query_forward != next_query_forward
                {
                    // Store current interval
                    merged_results.push((current_query, current_cigar, current_target));
                    // Clone the next as the new current
                    (current_query, current_cigar, current_target) =
                        (next_query, next_cigar, next_target);
                    continue;
                }

                // Check contiguity or overlap
                let (query_contiguous, target_contiguous, query_overlap, target_overlap) =
                    if query_forward {
                        let q_contig = current_query.last == next_query.first;
                        let t_contig = current_target.last == next_target.first;
                        let q_overlap = current_query.last > next_query.first;
                        let t_overlap = current_target.last > next_target.first;
                        (q_contig, t_contig, q_overlap, t_overlap)
                    } else {
                        // Reverse orientation (remember that first > last in reverse, so we swap first/last)
                        let q_contig = current_query.first == next_query.last;
                        let t_contig = current_target.first == next_target.last;
                        let q_overlap = current_query.first > next_query.last;
                        let t_overlap = current_target.first < next_target.last;
                        (q_contig, t_contig, q_overlap, t_overlap)
                    };

                // Handle perfect contiguity (existing logic)
                if query_contiguous && target_contiguous {
                    // debug!(
                    //     "Merge contiguous! Query: current {}:{}-{}({}), next {}:{}-{}({}); Target: current {}:{}-{}({}), next {}:{}-{}({})",
                    //     current_query.metadata,
                    //     current_query.first,
                    //     current_query.last,
                    //     if query_forward { "+" } else { "-" },
                    //     next_query.metadata,
                    //     next_query.first,
                    //     next_query.last,
                    //     if next_query_forward { "+" } else { "-" },
                    //     current_target.metadata,
                    //     current_target.first,
                    //     current_target.last,
                    //     if target_forward { "+" } else { "-" },
                    //     next_target.metadata,
                    //     next_target.first,
                    //     next_target.last,
                    //     if next_target_forward { "+" } else { "-" },
                    // );

                    // Merge intervals and CIGAR operations
                    if query_forward {
                        current_query.last = next_query.last;
                        current_target.last = next_target.last;
                        current_cigar.extend_from_slice(&next_cigar);
                    } else {
                        current_query.first = next_query.first;
                        current_target.first = next_target.first;

                        let mut new_cigar =
                            Vec::with_capacity(current_cigar.len() + next_cigar.len());
                        new_cigar.extend_from_slice(&next_cigar);
                        new_cigar.extend_from_slice(&current_cigar);
                        current_cigar = new_cigar;
                    }
                    merge_consecutive_cigar_ops(&mut current_cigar);
                    continue;
                }

                // Handle overlap case: merge two projections of one alignment
                // path. The overlap lengths had the wrong sign on both strands,
                // so this branch never merged anything.
                if query_overlap && target_overlap {
                    // The CIGAR runs along the target; on the reverse strand
                    // `next` comes first there. Query offsets run from `first`
                    // towards `last` on both strands.
                    let (a_q, a_t, a_cigar, b_q, b_t, b_cigar) = if query_forward {
                        (
                            &current_query,
                            &current_target,
                            &current_cigar,
                            &next_query,
                            &next_target,
                            &next_cigar,
                        )
                    } else {
                        (
                            &next_query,
                            &next_target,
                            &next_cigar,
                            &current_query,
                            &current_target,
                            &current_cigar,
                        )
                    };
                    let along = |x: i32, origin: i32| {
                        if query_forward {
                            x - origin
                        } else {
                            origin - x
                        }
                    };
                    if let Some(merged_cigar) = merge_overlapping_cigars(
                        a_cigar,
                        b_cigar,
                        (along(b_q.first, a_q.first), b_t.first - a_t.first),
                        (along(a_q.last, a_q.first), a_t.last - a_t.first),
                    ) {
                        if query_forward {
                            current_query.last = next_query.last;
                            current_target.last = next_target.last;
                        } else {
                            current_query.first = next_query.first;
                            current_target.first = next_target.first;
                        }
                        current_cigar = merged_cigar;
                        continue;
                    }
                }

                // Handle gaps within merge distance
                if !query_overlap && !target_overlap {
                    let (query_gap, target_gap) = if query_forward {
                        (
                            next_query.first - current_query.last,
                            next_target.first - current_target.last,
                        )
                    } else {
                        // Reverse: `next` follows `current` on the query and
                        // precedes it on the target.
                        (
                            next_query.last - current_query.first,
                            current_target.first - next_target.last,
                        )
                    };

                    // Check if gaps are within merge distance and at least one gap exists
                    if query_gap >= 0
                        && target_gap >= 0
                        && (query_gap > 0 || target_gap > 0)
                        && query_gap <= merge_distance
                        && target_gap <= merge_distance
                    {
                        // debug!(
                        //     "Merge gaps! Query gap: {}, Target gap: {}, Query: current {}:{}-{}({}), next {}:{}-{}({}); Target: current {}:{}-{}({}), next {}:{}-{}({})",
                        //     query_gap,
                        //     target_gap,
                        //     current_query.metadata,
                        //     current_query.first,
                        //     current_query.last,
                        //     if query_forward { "+" } else { "-" },
                        //     next_query.metadata,
                        //     next_query.first,
                        //     next_query.last,
                        //     if next_query_forward { "+" } else { "-" },
                        //     current_target.metadata,
                        //     current_target.first,
                        //     current_target.last,
                        //     if target_forward { "+" } else { "-" },
                        //     next_target.metadata,
                        //     next_target.first,
                        //     next_target.last,
                        //     if next_target_forward { "+" } else { "-" },
                        // );

                        // Create gap-filling CIGAR operations
                        let mut gap_cigar = Vec::new();

                        push_cigar_run(&mut gap_cigar, i64::from(query_gap), 'I');
                        push_cigar_run(&mut gap_cigar, i64::from(target_gap), 'D');

                        // Merge intervals and CIGAR
                        if query_forward {
                            current_query.last = next_query.last;
                            current_target.last = next_target.last;
                            current_cigar.extend(gap_cigar);
                            current_cigar.extend_from_slice(&next_cigar);
                        } else {
                            current_query.first = next_query.first;
                            current_target.first = next_target.first;

                            let mut new_cigar = Vec::with_capacity(
                                current_cigar.len() + gap_cigar.len() + next_cigar.len(),
                            );
                            new_cigar.extend_from_slice(&next_cigar);
                            new_cigar.extend(gap_cigar);
                            new_cigar.extend_from_slice(&current_cigar);
                            current_cigar = new_cigar;
                        }
                        merge_consecutive_cigar_ops(&mut current_cigar);
                        continue;
                    }
                }

                // No merge possible - store current and move to next
                merged_results.push((current_query, current_cigar, current_target));
                (current_query, current_cigar, current_target) =
                    (next_query, next_cigar, next_target);
            }

            // Don't forget to add the last current element
            merged_results.push((current_query, current_cigar, current_target));

            // Replace original results with merged results
            *results = merged_results;

            info!("Collected {} merged intervals", results.len());
        }
    }
}

/// Gap-tolerant 2D merge for adjusted intervals.
///
/// Groups by `(query_id, target_id, query_strand)` and runs a forward-progress
/// union-find: two intervals i,j with `i.q_start < j.q_start` merge iff
/// `q_gap ≤ d AND t_gap ≤ d` on the strand-appropriate axes, with overlap
/// allowed (negative gaps pass). Union-find makes merging transitive.
///
/// Safe on empty CIGARs (syng) — merged intervals keep an empty CIGAR.
/// Non-empty CIGARs are concatenated in query order; the concatenation is
/// only semantically meaningful when the merged chunks were contiguous, so
/// PAF output should keep using `merge_adjusted_intervals`.
fn merge_adjusted_intervals_gap_2d(results: &mut Vec<AdjustedInterval>, merge_distance: i32) {
    if results.len() <= 1 || merge_distance < 0 {
        return;
    }
    let d = merge_distance as i64;
    use rustc_hash::FxHashMap as Map;

    let mut groups: Map<(u32, u32, bool), Vec<usize>> = Map::default();
    for (i, (q, _, t)) in results.iter().enumerate() {
        let strand_fwd = q.first <= q.last;
        groups
            .entry((q.metadata, t.metadata, strand_fwd))
            .or_default()
            .push(i);
    }

    let n = results.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }

    for ((_, _, strand_fwd), mut indices) in groups {
        indices.sort_by_key(|&i| {
            let q = &results[i].0;
            if strand_fwd {
                q.first
            } else {
                -q.first
            }
        });
        for a_pos in 0..indices.len() {
            let ia = indices[a_pos];
            let qa = results[ia].0;
            let ta = results[ia].2;
            let (qa_start, qa_end) = if strand_fwd {
                (qa.first as i64, qa.last as i64)
            } else {
                (qa.last as i64, qa.first as i64)
            };
            let (ta_start, ta_end) = (ta.first as i64, ta.last as i64);
            for b_pos in (a_pos + 1)..indices.len() {
                let ib = indices[b_pos];
                let qb = results[ib].0;
                let tb = results[ib].2;
                let qb_start = if strand_fwd {
                    qb.first as i64
                } else {
                    qb.last as i64
                };
                // Reject strictly-backward starts only. Equal starts are fine
                // (syng: every row shares the full query tile). Forward progress
                // on the target axis below does the real work of ordering.
                if qb_start < qa_start {
                    continue;
                }
                let q_gap = qb_start - qa_end;
                if q_gap > d {
                    break;
                }
                let (tb_start, tb_end) = (tb.first as i64, tb.last as i64);
                let (t_gap, t_forward) = if strand_fwd {
                    (tb_start - ta_end, tb_start > ta_start)
                } else {
                    (ta_start - tb_end, tb_end < ta_end)
                };
                if !t_forward || t_gap > d {
                    continue;
                }
                let ra = uf_find(&mut parent, ia);
                let rb = uf_find(&mut parent, ib);
                if ra != rb {
                    parent[ra] = rb;
                }
            }
        }
    }

    let mut buckets: Map<usize, Vec<usize>> = Map::default();
    for i in 0..n {
        let r = uf_find(&mut parent, i);
        buckets.entry(r).or_default().push(i);
    }

    let mut merged: Vec<AdjustedInterval> = Vec::with_capacity(buckets.len());
    let mut taken = vec![false; n];
    for i in 0..n {
        if taken[i] {
            continue;
        }
        let r = uf_find(&mut parent, i);
        let Some(members) = buckets.remove(&r) else {
            continue;
        };
        for &m in &members {
            taken[m] = true;
        }
        let strand_fwd = {
            let q = &results[members[0]].0;
            q.first <= q.last
        };
        let mut ordered = members.clone();
        ordered.sort_by_key(|&idx| {
            let q = &results[idx].0;
            if strand_fwd {
                q.first
            } else {
                -q.first
            }
        });
        let first = &results[ordered[0]];
        let (mut q_lo, mut q_hi) = (first.0.first, first.0.last);
        let (mut t_lo, mut t_hi) = (first.2.first, first.2.last);
        let q_meta = first.0.metadata;
        let t_meta = first.2.metadata;
        let mut cigar: Vec<CigarOp> = Vec::new();
        for &idx in &ordered {
            let (q, c, t) = &results[idx];
            if strand_fwd {
                q_lo = q_lo.min(q.first);
                q_hi = q_hi.max(q.last);
            } else {
                q_lo = q_lo.max(q.first);
                q_hi = q_hi.min(q.last);
            }
            t_lo = t_lo.min(t.first);
            t_hi = t_hi.max(t.last);
            cigar.extend_from_slice(c);
        }
        merge_consecutive_cigar_ops(&mut cigar);
        let q_iv = coitrees::Interval {
            first: q_lo,
            last: q_hi,
            metadata: q_meta,
        };
        let t_iv = coitrees::Interval {
            first: t_lo,
            last: t_hi,
            metadata: t_meta,
        };
        merged.push((q_iv, cigar, t_iv));
    }

    let count = merged.len();
    *results = merged;
    info!(
        "Collected {} merged intervals (gap-2d, d={})",
        count, merge_distance
    );
}

// Merge consecutive operations of the same type
fn merge_consecutive_cigar_ops(cigar: &mut Vec<CigarOp>) {
    if cigar.len() <= 1 {
        return;
    }

    let mut write_idx = 0;
    for read_idx in 1..cigar.len() {
        let op = cigar[read_idx].op();
        let room = CigarOp::MAX_LEN - cigar[write_idx].len();
        if cigar[write_idx].op() == op && room > 0 {
            // Same operation type: add lengths up to the packed maximum, and
            // start a new operation with the rest
            let len = cigar[read_idx].len();
            cigar[write_idx] = CigarOp::new(cigar[write_idx].len() + len.min(room), op);
            if len > room {
                write_idx += 1;
                cigar[write_idx] = CigarOp::new(len - room, op);
            }
        } else {
            // Different operation types - keep separate
            write_idx += 1;
            if write_idx != read_idx {
                cigar[write_idx] = cigar[read_idx].clone();
            }
        }
    }
    cigar.truncate(write_idx + 1);
}

/// Merge two projections that overlap on one alignment path. `a` starts first
/// along the CIGAR, `b` starts `b_start` (query, target) bases into `a`, and `a`
/// spans `a_span` bases. None unless `b` starts on the path of `a` and both
/// CIGARs agree up to the end of `a`.
fn merge_overlapping_cigars(
    a: &[CigarOp],
    b: &[CigarOp],
    b_start: (i32, i32),
    a_span: (i32, i32),
) -> Option<Vec<CigarOp>> {
    let (_, mut a_tail) = split_cigar_at(a, b_start)?;
    let (mut b_head, b_tail) = split_cigar_at(b, (a_span.0 - b_start.0, a_span.1 - b_start.1))?;
    merge_consecutive_cigar_ops(&mut a_tail);
    merge_consecutive_cigar_ops(&mut b_head);
    if a_tail != b_head {
        return None;
    }
    let mut merged = a.to_vec();
    merged.extend(b_tail);
    merge_consecutive_cigar_ops(&mut merged);
    Some(merged)
}

/// Split a CIGAR at the point `(q, t)` bases from its start, or None when its
/// path does not pass through that point.
fn split_cigar_at(cigar: &[CigarOp], (q, t): (i32, i32)) -> Option<(Vec<CigarOp>, Vec<CigarOp>)> {
    let (mut qc, mut tc) = (0, 0);
    for (i, op) in cigar.iter().enumerate() {
        if (qc, tc) == (q, t) {
            return Some((cigar[..i].to_vec(), cigar[i..].to_vec()));
        }
        let (dq, dt) = match op.op() {
            'I' => (1, 0),
            'D' => (0, 1),
            _ => (1, 1),
        };
        // The point lies k bases into this operation
        let k = if dq == 1 { q - qc } else { t - tc };
        if k > 0 && k <= op.len() && (qc + k * dq, tc + k * dt) == (q, t) {
            let mut head = cigar[..i].to_vec();
            head.push(CigarOp::new(k, op.op()));
            let mut tail = Vec::with_capacity(cigar.len() - i);
            if k < op.len() {
                tail.push(CigarOp::new(op.len() - k, op.op()));
            }
            tail.extend_from_slice(&cigar[i + 1..]);
            return Some((head, tail));
        }
        qc += dq * op.len();
        tc += dt * op.len();
    }
    ((qc, tc) == (q, t)).then(|| (cigar.to_vec(), Vec::new()))
}

fn print_list_sequences(impg: &impl ImpgIndex) {
    let seq_index = impg.seq_index();
    let num_sequences = seq_index.len();

    println!("Sequence\tLength");
    for i in 0..num_sequences as u32 {
        if let (Some(name), Some(len)) = (seq_index.get_name(i), seq_index.get_len_from_id(i)) {
            println!("{}\t{}", name, len);
        }
    }
}

fn print_stats(impg: &impl ImpgIndex) {
    // Basic stats
    let num_sequences = impg.seq_index().len();
    let total_sequence_length: usize = (0..num_sequences as u32)
        .into_par_iter()
        .filter_map(|id| impg.seq_index().get_len_from_id(id))
        .sum();

    // Compute overlap stats
    let num_targets = impg.num_targets();

    info!("Computing statistics for {} trees...", num_targets);

    // Collect target IDs to process
    let target_ids: Vec<u32> = impg.target_ids();

    // Process trees in parallel, computing stats without keeping them in memory
    // when the index can load them back. One walk collects the count and the
    // distinct query ids: a second walk for the bridge statistics loaded every
    // evicted tree from disk again.
    let results: Vec<(u32, usize, Vec<u32>)> = target_ids
        .par_iter()
        .map(|&target_id| match impg.get_or_load_tree(target_id) {
            Some(tree) => {
                let mut ids: Vec<u32> = tree.iter().map(|iv| iv.metadata.query_id()).collect();
                ids.sort_unstable();
                ids.dedup();
                if impg.can_reload_tree(target_id) {
                    impg.remove_cached_tree(target_id);
                }
                (target_id, tree.len(), ids)
            }
            None => (target_id, 0, Vec::new()),
        })
        .collect();

    // Collect results
    let mut num_overlaps = 0;
    let mut overlaps_per_seq = FxHashMap::default();

    let mut query_ids_set = std::collections::HashSet::new();
    for (target_id, count, ids) in results {
        num_overlaps += count;
        overlaps_per_seq.insert(target_id, count);
        query_ids_set.extend(ids);
    }

    info!(
        "Processed {} trees, total overlaps: {}",
        target_ids.len(),
        num_overlaps
    );

    println!("Number of query+target sequences: {num_sequences}");
    println!("Total query+target sequence length: {total_sequence_length} bp");
    println!("Number of overlaps: {num_overlaps}");

    let mut entries: Vec<(u32, usize)> = overlaps_per_seq.into_iter().collect();
    if !entries.is_empty() {
        entries.par_sort_by(|a, b| b.1.cmp(&a.1));

        // Calculate mean and median overlaps
        let sum: usize = entries.par_iter().map(|(_, count)| count).sum();
        let mean = sum as f64 / entries.len() as f64;

        let median = if entries.is_empty() {
            0.0
        } else if entries.len().is_multiple_of(2) {
            let mid = entries.len() / 2;
            (entries[mid - 1].1 + entries[mid].1) as f64 / 2.0
        } else {
            entries[entries.len() / 2].1 as f64
        };
        println!("\nMean overlaps per sequence: {mean:.2}");
        println!("Median overlaps per sequence: {median:.2}");

        println!("\nTop target sequences by number of overlaps:");
        for (idx, (seq_id, count)) in entries.iter().take(5).enumerate() {
            if let Some(name) = impg.seq_index().get_name(*seq_id) {
                println!("{}. {}: {} overlaps", idx + 1, name, count);
            }
        }
    }

    // Bridge genome statistics
    info!("Computing bridge genome statistics...");

    use std::collections::HashSet;
    let target_ids_set: HashSet<u32> = impg.target_ids().into_iter().collect();

    let bridges: HashSet<u32> = target_ids_set
        .intersection(&query_ids_set)
        .copied()
        .collect();
    let target_only = target_ids_set.len() - bridges.len();
    let query_only = query_ids_set.len() - bridges.len();

    println!("\nBridge genome coverage:");
    println!("  Total sequences: {}", num_sequences);
    println!("  Target sequences: {}", target_ids_set.len());
    println!("  Query sequences: {}", query_ids_set.len());
    println!(
        "  Bridge sequences (both): {} ({:.1}%)",
        bridges.len(),
        100.0 * bridges.len() as f64 / num_sequences as f64
    );
    println!("  Target-only: {}", target_only);
    println!("  Query-only: {}", query_only);

    if bridges.len() < target_ids_set.len() / 2 {
        warn!(
            "Low bridge coverage ({:.1}%) may limit transitive query reach. \
             Rebuild without --unidirectional for better coverage (bidirectional mode is default).",
            100.0 * bridges.len() as f64 / target_ids_set.len() as f64
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cigar_of(ops: &[(i32, char)]) -> Vec<CigarOp> {
        ops.iter().map(|&(len, op)| CigarOp::new(len, op)).collect()
    }

    /// Merge `(query first, query last, CIGAR, target first, target last)` rows of query 1 on target 2
    fn merged(
        rows: &[(i32, i32, &[(i32, char)], i32, i32)],
    ) -> Vec<(i32, i32, Vec<(i32, char)>, i32, i32)> {
        let mut results: Vec<AdjustedInterval> = rows
            .iter()
            .map(|&(qf, ql, ops, tf, tl)| {
                (
                    Interval::new(qf, ql, 1),
                    cigar_of(ops),
                    Interval::new(tf, tl, 2),
                )
            })
            .collect();
        merge_adjusted_intervals(&mut results, 0);
        results
            .iter()
            .map(|(q, c, t)| {
                (
                    q.first,
                    q.last,
                    c.iter().map(|op| (op.len(), op.op())).collect(),
                    t.first,
                    t.last,
                )
            })
            .collect()
    }

    #[test]
    fn test_merge_adjusted_intervals_merges_overlaps_on_one_path() {
        // Collinear 0-200 and 100-300, both 200=, stayed two rows with -d 0
        let fwd = merged(&[
            (0, 200, &[(200, '=')], 0, 200),
            (100, 300, &[(200, '=')], 100, 300),
        ]);
        assert_eq!(fwd, vec![(0, 300, vec![(300, '=')], 0, 300)]);
        // The same on the reverse strand: query 1000->800 on 0-200, 900->700 on 100-300
        let rev = merged(&[
            (1000, 800, &[(200, '=')], 0, 200),
            (900, 700, &[(200, '=')], 100, 300),
        ]);
        assert_eq!(rev, vec![(1000, 700, vec![(300, '=')], 0, 300)]);
        // An insertion before the overlap: b starts on the path of a, 40 bases into its second =
        let ins = merged(&[
            (0, 210, &[(100, '='), (10, 'I'), (100, '=')], 0, 200),
            (150, 310, &[(160, '=')], 140, 300),
        ]);
        assert_eq!(
            ins,
            vec![(0, 310, vec![(100, '='), (10, 'I'), (200, '=')], 0, 300)]
        );
    }

    #[test]
    fn test_merge_adjusted_intervals_keeps_overlaps_off_the_path() {
        // b starts at (100, 120), a passes through (100, 100): another diagonal
        let shifted = merged(&[
            (0, 200, &[(200, '=')], 0, 200),
            (100, 300, &[(200, '=')], 120, 320),
        ]);
        assert_eq!(shifted.len(), 2, "{shifted:?}");
        // Same endpoints of the overlap, indels placed differently inside it
        let indels = merged(&[
            (
                0,
                200,
                &[(100, '='), (10, 'I'), (10, 'D'), (90, '=')],
                0,
                200,
            ),
            (50, 250, &[(200, '=')], 50, 250),
        ]);
        assert_eq!(indels.len(), 2, "{indels:?}");
    }

    #[test]
    fn test_merge_consecutive_cigar_ops_splits_at_the_packed_maximum() {
        // Two contiguous 300,000,000= blocks overflowed the 29 length bits into 63,129,088X
        let mut cigar = vec![
            CigarOp::new(300_000_000, '='),
            CigarOp::new(300_000_000, '='),
            CigarOp::new(5, 'X'),
            CigarOp::new(7, 'X'),
        ];
        merge_consecutive_cigar_ops(&mut cigar);
        let got: Vec<(i32, char)> = cigar.iter().map(|op| (op.len(), op.op())).collect();
        let rest = 600_000_000 - CigarOp::MAX_LEN;
        assert_eq!(got, vec![(CigarOp::MAX_LEN, '='), (rest, '='), (12, 'X')]);
    }

    #[test]
    fn test_a_split_gap_counts_as_one_gap_event() {
        // 2= and one 600 Mb insertion, split at the packed limit: gi 2/3, not 2/4
        let mut cigar = vec![CigarOp::new(2, '=')];
        push_cigar_run(&mut cigar, 600_000_000, 'I');
        let counts = impg::impg::cigar_counts(&cigar);
        assert_eq!(
            (counts.matches, counts.insertions, counts.inserted_bp),
            (2, 1, 600_000_000)
        );
        let gi = counts.matches as f64
            / (counts.matches + counts.mismatches + counts.insertions + counts.deletions) as f64;
        assert_eq!(format!("{gi:.6}"), "0.666667");
    }

    #[test]
    fn test_push_cigar_run_splits_long_runs() {
        let mut cigar = Vec::new();
        push_cigar_run(&mut cigar, 600_000_000, '=');
        push_cigar_run(&mut cigar, 0, 'I');
        let got: Vec<(i32, char)> = cigar.iter().map(|op| (op.len(), op.op())).collect();
        assert_eq!(
            got,
            vec![
                (CigarOp::MAX_LEN, '='),
                (600_000_000 - CigarOp::MAX_LEN, '=')
            ]
        );
    }

    #[test]
    #[should_panic(expected = "outside")]
    fn test_cigar_op_refuses_a_length_beyond_the_packed_bits() {
        CigarOp::new(CigarOp::MAX_LEN + 1, '=');
    }

    #[test]
    fn test_parse_subsequence_coordinates() {
        // Test parsing subsequence coordinates
        let result = parse_subsequence_coordinates("HG002#1#chr1:5116130-6116563");
        assert_eq!(result, Some(("HG002#1#chr1".to_string(), 5116130)));

        let result = parse_subsequence_coordinates("GRCh38#0#chr1:5477602-6474357");
        assert_eq!(result, Some(("GRCh38#0#chr1".to_string(), 5477602)));

        // Test with no subsequence coordinates
        let result = parse_subsequence_coordinates("chr1");
        assert_eq!(result, None);

        // Test with invalid format
        let result = parse_subsequence_coordinates("chr1:invalid");
        assert_eq!(result, None);
    }

    #[test]
    fn test_resolve_syng_syncmer_params_defaults_match_paper() {
        let params = resolve_syng_syncmer_params(None, None, None, None, 7).unwrap();
        assert_eq!(params.k, 8);
        assert_eq!(params.w, 55);
        assert_eq!(params.k + params.w, 63);
        assert_eq!(params.seed, 7);
    }

    #[test]
    fn test_resolve_syng_syncmer_params_paper_names() {
        let params = resolve_syng_syncmer_params(None, Some(8), None, Some(63), 7).unwrap();
        assert_eq!(params.k, 8);
        assert_eq!(params.w, 55);
        assert_eq!(params.k + params.w, 63);
    }

    #[test]
    fn test_resolve_syng_syncmer_params_legacy_names() {
        let params = resolve_syng_syncmer_params(Some(8), None, Some(55), None, 7).unwrap();
        assert_eq!(params.k, 8);
        assert_eq!(params.w, 55);
        assert_eq!(params.k + params.w, 63);
    }

    #[test]
    fn test_resolve_syng_syncmer_params_rejects_even_total_length() {
        let err = resolve_syng_syncmer_params(None, Some(8), None, Some(64), 7).unwrap_err();
        assert!(err.to_string().contains("must be odd"));
    }

    fn minimal_query_opts(merge_distance: Option<i32>, no_merge: bool) -> QueryOpts {
        QueryOpts {
            target_range: Some("chr1:0-100".to_string()),
            target_bed: None,
            merge_distance,
            no_merge,
            min_result_identity: None,
            min_output_length: None,
            subset_sequence_list: None,
            transitive: false,
            transitive_opts: TransitiveOpts {
                transitive_dfs: false,
                max_depth: 2,
                min_transitive_len: None,
                min_distance_between_ranges: 10,
            },
            original_sequence_coordinates: false,
            approximate: false,
            consider_strandness: false,
        }
    }

    #[test]
    fn test_query_merge_distance_requires_explicit_choice() {
        let err = minimal_query_opts(None, false)
            .validate_merge_distance("query")
            .unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("-d/--merge-distance is required"));
        assert!(msg.contains("largest internal gap/SV"));
    }

    #[test]
    fn test_query_no_merge_is_explicit_choice() {
        let opts = minimal_query_opts(None, true);
        opts.validate_merge_distance("query").unwrap();
        assert_eq!(opts.effective_merge_distance(), -1);
    }

    #[test]
    fn test_bed_graph_output_uses_bed_name_as_file_stem() {
        assert_eq!(sanitize_output_stem("AMY1A"), "AMY1A");
        assert_eq!(sanitize_output_stem("C4A/C4B locus"), "C4A_C4B_locus");
        assert_eq!(sanitize_output_stem(".."), "region");

        let dir = tempfile::tempdir().unwrap();
        let output_root = dir.path().join("graphs");
        let output_prefix = Some(output_root.to_string_lossy().to_string());
        let target_bed = Some("regions.bed".to_string());
        let graph_dir = bed_graph_output_dir(&output_prefix, "gfa", &target_bed)
            .unwrap()
            .unwrap();
        assert_eq!(graph_dir, output_root);
        assert!(graph_dir.is_dir());

        let target_prefix =
            output_prefix_for_target(&output_prefix, Some(&graph_dir), "C4A/C4B locus").unwrap();
        assert!(target_prefix.ends_with("graphs/C4A_C4B_locus"));
    }

    #[test]
    fn test_bed_graph_output_requires_directory_prefix_for_graph_formats() {
        let target_bed = Some("regions.bed".to_string());
        let err = bed_graph_output_dir(&None, "gfa", &target_bed).unwrap_err();
        assert!(err.to_string().contains("-O/--output-prefix is required"));

        assert!(bed_graph_output_dir(&None, "bed", &target_bed)
            .unwrap()
            .is_none());
    }

    fn test_graph_render_opts() -> GraphRenderOpts {
        GraphRenderOpts {
            render_graph: true,
            render_graph_output: None,
            render_graph_format: "png".to_string(),
            render_graph_width: 800,
            render_graph_height: 300,
            render_graph_path_height: 4,
            render_graph_mean_depth: false,
        }
    }

    fn test_graph_report_opts() -> GraphReportCliOpts {
        GraphReportCliOpts {
            describe_graph: true,
            graph_report_output: None,
            graph_report_format: "markdown".to_string(),
            graph_report_top: 10,
            graph_report_povu: false,
            graph_report_reference_names: Vec::new(),
        }
    }

    #[test]
    fn test_graph_render_path_defaults_beside_output_prefix() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = Some(dir.path().join("amy").to_string_lossy().to_string());
        let render = test_graph_render_opts();
        let path = graph_render_path_for_target(&render, &prefix, None, "AMY locus")
            .unwrap()
            .unwrap();
        assert_eq!(path, dir.path().join("amy.png"));
    }

    #[test]
    fn test_graph_render_path_uses_bed_row_stems_under_render_dir() {
        let out_dir = tempfile::tempdir().unwrap();
        let graph_dir = tempfile::tempdir().unwrap();
        let mut render = test_graph_render_opts();
        render.render_graph = false;
        render.render_graph_output = Some(out_dir.path().to_string_lossy().to_string());
        let path = graph_render_path_for_target(
            &render,
            &Some("ignored".to_string()),
            Some(graph_dir.path()),
            "C4A/C4B locus",
        )
        .unwrap()
        .unwrap();
        assert_eq!(path, out_dir.path().join("C4A_C4B_locus.png"));
    }

    #[test]
    fn test_graph_render_path_svg_extension_wins() {
        let dir = tempfile::tempdir().unwrap();
        let mut render = test_graph_render_opts();
        render.render_graph_output =
            Some(dir.path().join("view.svg").to_string_lossy().to_string());
        let path = graph_render_path_for_target(&render, &None, None, "x")
            .unwrap()
            .unwrap();
        assert_eq!(path, dir.path().join("view.svg"));
    }

    #[test]
    fn test_graph_report_path_defaults_beside_output_prefix() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = Some(dir.path().join("amy").to_string_lossy().to_string());
        let report = test_graph_report_opts();
        let path = graph_report_path_for_target(&report, &prefix, None, "AMY locus")
            .unwrap()
            .unwrap();
        assert_eq!(path, dir.path().join("amy.report.md"));
    }

    #[test]
    fn test_graph_report_path_uses_bed_row_stems_under_report_dir() {
        let out_dir = tempfile::tempdir().unwrap();
        let graph_dir = tempfile::tempdir().unwrap();
        let mut report = test_graph_report_opts();
        report.describe_graph = false;
        report.graph_report_output = Some(out_dir.path().to_string_lossy().to_string());
        let path = graph_report_path_for_target(
            &report,
            &Some("ignored".to_string()),
            Some(graph_dir.path()),
            "C4A/C4B locus",
        )
        .unwrap()
        .unwrap();
        assert_eq!(path, out_dir.path().join("C4A_C4B_locus.report.md"));
    }

    #[test]
    fn test_graph_report_cli_parse() {
        let args = Args::try_parse_from([
            "impg",
            "graph-report",
            "-g",
            "x.gfa",
            "--format",
            "json",
            "--povu",
            "--flubble-path-gfa",
            "annotated.gfa",
            "--flubble-path-mode",
            "per-path",
            "-r",
            "ref",
        ])
        .unwrap();
        match args {
            Args::GraphReport {
                gfa,
                format,
                povu,
                flubble_path_gfa,
                flubble_path_mode,
                reference_names,
                ..
            } => {
                assert_eq!(gfa, "x.gfa");
                assert_eq!(format, "json");
                assert!(povu);
                assert_eq!(flubble_path_gfa.as_deref(), Some("annotated.gfa"));
                assert_eq!(
                    flubble_path_mode,
                    impg::graph_report::FlubblePathEmbeddingMode::PerPath
                );
                assert_eq!(reference_names, vec!["ref"]);
            }
            _ => panic!("expected graph-report command"),
        }
    }

    #[test]
    fn test_normalize_self_loops_cli_parse() {
        let args = Args::try_parse_from([
            "impg",
            "normalize-self-loops",
            "-g",
            "in.gfa",
            "-o",
            "out.gfa",
            "--max-unit-len",
            "2",
            "--report",
            "stats.json",
        ])
        .unwrap();
        match args {
            Args::NormalizeSelfLoops {
                gfa,
                output,
                max_unit_len,
                report,
            } => {
                assert_eq!(gfa, "in.gfa");
                assert_eq!(output, "out.gfa");
                assert_eq!(max_unit_len, 2);
                assert_eq!(report.as_deref(), Some("stats.json"));
            }
            _ => panic!("expected normalize-self-loops command"),
        }
    }

    #[test]
    fn test_find_output_stream_creates_parent_directories() {
        let dir = tempfile::tempdir().unwrap();
        let prefix = Some(dir.path().join("nested/out").to_string_lossy().to_string());
        {
            let mut out = find_output_stream(&prefix, "bed").unwrap();
            writeln!(out, "chr1\t0\t1").unwrap();
        }
        assert!(dir.path().join("nested/out.bed").exists());
    }

    #[test]
    fn test_output_path_respects_explicit_extension() {
        let prefix = Some("graph".to_string());
        assert_eq!(
            output_path_for_basename(&prefix, "gfa").unwrap(),
            PathBuf::from("graph.gfa")
        );

        let explicit = Some("graph.gfa".to_string());
        assert_eq!(
            output_path_for_basename(&explicit, "gfa").unwrap(),
            PathBuf::from("graph.gfa")
        );
    }

    #[test]
    #[ignore = "needs gfalook on PATH"]
    fn test_render_graph_image_with_gfalook_when_available() {
        Command::new("gfalook")
            .arg("--help")
            .output()
            .expect("gfalook is not on PATH");
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("tiny.png");
        let render = test_graph_render_opts();
        let gfa = "H\tVN:Z:1.0\nS\t1\tACGT\nP\tpath\t1+\t*\n";
        render_graph_image(gfa, None, &out, &render, 1).unwrap();
        assert!(out.metadata().unwrap().len() > 0);
    }

    #[test]
    fn test_syng_gfa_intervals_are_merged_before_graph_build() {
        let mut seq_index = SequenceIndex::new();
        seq_index.get_or_insert_id("GRCh38#0#chr1", Some(1_000));
        seq_index.get_or_insert_id("sample#1#ctg", Some(1_000));
        let intervals = vec![
            impg::syng::HomologousInterval {
                genome: "sample#1#ctg".to_string(),
                start: 10,
                end: 100,
                strand: '+',
                cigar: None,
            },
            impg::syng::HomologousInterval {
                genome: "sample#1#ctg".to_string(),
                start: 150,
                end: 220,
                strand: '+',
                cigar: None,
            },
        ];

        let merged = syng_intervals_to_merged_query_intervals(
            &intervals,
            "GRCh38#0#chr1",
            0,
            300,
            &seq_index,
            100,
            true,
        );
        // The query range comes first, then the merged homolog
        assert_eq!(merged.len(), 2);
        assert_eq!((merged[0].first, merged[0].last), (0, 300));
        assert_eq!((merged[1].first, merged[1].last), (10, 220));

        let unmerged = syng_intervals_to_merged_query_intervals(
            &intervals,
            "GRCh38#0#chr1",
            0,
            300,
            &seq_index,
            10,
            true,
        );
        assert_eq!(unmerged.len(), 3);
    }

    #[test]
    fn test_parse_merge_distance_accepts_metric_suffixes() {
        assert_eq!(parse_merge_distance("50000").unwrap(), 50_000);
        assert_eq!(parse_merge_distance("50k").unwrap(), 50_000);
        assert_eq!(parse_merge_distance("1m").unwrap(), 1_000_000);
        assert_eq!(parse_merge_distance("1M").unwrap(), 1_000_000);
        assert_eq!(parse_merge_distance("1.5k").unwrap(), 1_500);
    }

    #[test]
    fn test_parse_merge_distance_rejects_invalid_or_too_large_values() {
        assert!(parse_merge_distance("10kb").is_err());
        assert!(parse_merge_distance("3g").is_err());
    }

    #[test]
    fn test_query_cli_merge_distance_accepts_metric_suffix() {
        let args = Args::try_parse_from(["impg", "query", "-d", "50k"]).unwrap();
        match args {
            Args::Query { query, .. } => {
                assert_eq!(query.merge_distance, Some(50_000));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_query_help_explains_output_formats() {
        let mut cmd = args_command_for_test();
        let query_cmd = cmd.find_subcommand_mut("query").unwrap();
        let mut help = Vec::new();
        query_cmd.write_help(&mut help).unwrap();
        let help = String::from_utf8(help).unwrap();

        for expected in [
            "Output formats:",
            "auto       bed for -r/--target-range; bedpe for -b/--target-bed",
            "bed        merged homologous intervals as BED rows",
            "bedpe      paired query/result intervals",
            "paf        PAF-like projected interval matches",
            "gfa        local sequence graph built from query-selected intervals",
            "vcf        POVU VCF calls from the local sequence graph",
            "maf        multiple-alignment output for query-selected intervals",
            "fasta      FASTA sequences for query-selected intervals",
            "fasta+paf  FASTA sequences plus PAF-like interval mappings",
            "fasta-aln  FASTA alignment output",
            "gbwt       region-specific syng GBWT/khash output",
            "For BED graph output (`-b regions.bed -o gfa|vcf|gbwt`)",
            "named from BED column 4",
            "`--gfa-engine syng` emits a syng syncmer GFA",
            "defaults to syng:blunt plus gfasort pipeline Ygs",
            "`:nosort` to skip final ordering",
            "selects the top 0.05% high-frequency local syncmer nodes",
            "private-splits",
            "`freq-run`",
            "`freq-span`",
            "`:nomask` or `:nofilter`",
            "rare repeated-copy",
            ":mask,top=0.001,max-occ=500,freq-run=10,freq-span=1k,sequence-k=191,min-run=3",
            ":mask,freq-run-aware=false",
            ":mask,legacy-freq-mask=true",
            "private per-occurrence segments",
            "consecutive-syncmer span",
            "`:cut-ns`",
            "`--render-graph-depth`",
            "-o gfa:syng:blunt,k=63,s=8,seed=7",
            "-o gfa:syng:crush",
            "-o gfa:pggb:crush",
            "-o gfa:seqwish:crush",
            "-o gfa:syng:crush:sort,pipeline=Ygs",
            "-o vcf:syng",
            "-o gfa:wfmash:seqwish",
            "-o gfa:cut-n=100:pggb",
            "terminal N-runs of at least that length",
            "internal N-runs and shorter terminal runs are preserved",
            "Crush methods include allwave, poa, poasta, abpoa, star-biwfa, sweepga,",
            "chain-povu",
            "top-flubble-sweepga",
            "`impg syng2gfa` to dump the whole syng syncmer graph",
            "syng-local",
            "rebuilds a fresh regional syng index",
            "-o gfa:syng-local:blunt,k=127,s=16,seed=7:crush",
        ] {
            assert!(
                help.contains(expected),
                "query help missing expected text: {expected}"
            );
        }
    }

    #[test]
    fn test_gfa_engine_syng_defaults_to_blunt() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa",
            "--gfa-engine",
            "syng",
        ])
        .unwrap();
        match args {
            Args::Query { engine_cli, .. } => {
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngNative);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(parsed.syng_params, None);
                assert_eq!(parsed.syng_gfa_frequency_mask.min_sequence_span_bp, 0);
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_engine_syng_mode_and_param_assertions() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa",
            "--gfa-engine",
            "syng:raw,k=63,s=8,seed=7",
        ])
        .unwrap();
        match args {
            Args::Query { engine_cli, .. } => {
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngNative);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Raw));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                assert_eq!(
                    parsed.syng_params,
                    Some(impg::syng::SyncmerParams {
                        k: 8,
                        w: 55,
                        seed: 7
                    })
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_engine_syng_local_mode_and_rebuild_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa",
            "--gfa-engine",
            "syng-local:blunt,k=127,s=16,seed=11:crush,max-rounds=1",
        ])
        .unwrap();
        match args {
            Args::Query { engine_cli, .. } => {
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngLocal);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                assert_eq!(
                    parsed.syng_params,
                    Some(impg::syng::SyncmerParams {
                        k: 16,
                        w: 111,
                        seed: 11
                    })
                );
                assert!(parsed.crush_config.is_some());
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    impg::commands::syng2gfa::SyngGfaFrequencyMask::local_default()
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_engine_syng_local_rejects_even_total_length() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa",
            "--gfa-engine",
            "syng-local,k=128,s=16",
        ])
        .unwrap();
        match args {
            Args::Query { engine_cli, .. } => {
                let err = engine_cli.parse_engine().unwrap_err();
                assert!(err.to_string().contains("must be odd"));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_can_carry_engine_spec() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:blunt,k=63,s=8,seed=7",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                assert_eq!(
                    parsed.syng_params,
                    Some(impg::syng::SyncmerParams {
                        k: 8,
                        w: 55,
                        seed: 7
                    })
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_terminal_n_clip_stage() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:cut-n=100:pggb"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(engine_cli.engine_raw, "cut-n=100:pggb");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::Pggb);
                assert_eq!(
                    parsed.terminal_n_clip,
                    Some(impg::graph::TerminalNRunClip { min_run: 100 })
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_stage_local_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng,k=63,s=8,seed=7:blunt",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(engine_cli.engine_raw, "syng,k=63,s=8,seed=7:blunt");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                assert_eq!(
                    parsed.syng_params,
                    Some(impg::syng::SyncmerParams {
                        k: 8,
                        w: 55,
                        seed: 7
                    })
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_crush_stage() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=star-biwfa,min-traversal-len=2k,max-median-traversal-len=10k,max-traversals=64,max-rounds=7,auto-spoa-max-len=0,auto-allwave-max-total-seq=250k,auto-allwave-max-traversals=96,polish-max-median-traversal-len=128,polish-rounds=1",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(
                    engine_cli.engine_raw,
                    "syng:crush,method=star-biwfa,min-traversal-len=2k,max-median-traversal-len=10k,max-traversals=64,max-rounds=7,auto-spoa-max-len=0,auto-allwave-max-total-seq=250k,auto-allwave-max-traversals=96,polish-max-median-traversal-len=128,polish-rounds=1"
                );
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngNative);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    SyngGfaFrequencyMask::local_default()
                );
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::StarBiwfa);
                assert_eq!(crush.max_bubble_span, 0);
                assert_eq!(crush.min_traversal_len, 2_000);
                assert_eq!(crush.max_median_traversal_len, 10_000);
                assert_eq!(crush.max_traversals, 64);
                assert_eq!(crush.max_iterations, 7);
                assert_eq!(crush.auto_spoa_max_traversal_len, 0);
                assert_eq!(crush.auto_allwave_max_total_sequence, 250_000);
                assert_eq!(crush.auto_allwave_max_traversals, 96);
                assert_eq!(crush.polish_max_median_traversal_len, 128);
                assert_eq!(crush.polish_iterations, 1);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_alignment_crush_stage_with_finalization() {
        for (spec, expected_engine) in [
            ("gfa:pggb:crush", GfaEngine::Pggb),
            ("gfa:seqwish:crush", GfaEngine::Seqwish),
        ] {
            let args = Args::try_parse_from(["impg", "query", "-d", "0", "-o", spec]).unwrap();
            match args {
                Args::Query {
                    output_format,
                    mut engine_cli,
                    ..
                } => {
                    let output_format =
                        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                    assert_eq!(output_format, "gfa");
                    assert_eq!(engine_cli.engine_raw, spec.strip_prefix("gfa:").unwrap());
                    let parsed = engine_cli.parse_engine().unwrap();
                    assert_eq!(parsed.engine, expected_engine);
                    assert!(parsed.crush_config.is_some());
                    assert_eq!(
                        parsed.graph_sort_pipeline.as_deref(),
                        Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE),
                        "{spec} should run default self-loop normalization and Ygs sorting after crush"
                    );
                    assert_eq!(
                        parsed.syng_gfa_frequency_mask,
                        SyngGfaFrequencyMask::disabled()
                    );
                }
                _ => panic!("expected query command"),
            }
        }
    }

    #[test]
    fn test_crush_stage_allows_large_pairwise_pass_above_direct_budget() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=sweepga,min-traversal-len=20k,max-traversal-len=10k",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Sweepga);
                assert_eq!(crush.min_traversal_len, 20_000);
                assert_eq!(crush.max_traversal_len, 10_000);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_chain_greedy_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=chain-greedy,chain-target-bp=8k,max-rounds=3",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::ChainGreedy
                );
                assert_eq!(crush.chain_greedy_target_bp, 8_000);
                assert_eq!(crush.max_iterations, 3);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_iterative_multi_level_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=iterative-multi-level,window-mode=sliding,window-target-bp=12k,max-window-sites=5,candidate-limit=17,admission-only=true,max-transclosure-cells=2m,max-poasta-cells=3m,min-objective-delta=3,max-rounds=4",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::IterativeMultiLevel
                );
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Sliding
                );
                assert_eq!(crush.multi_level_window_target_bp, 12_000);
                assert_eq!(crush.multi_level_max_window_sites, 5);
                assert_eq!(crush.multi_level_candidate_limit, 17);
                assert!(crush.multi_level_admission_only);
                assert_eq!(crush.multi_level_max_transclosure_cells, 2_000_000);
                assert_eq!(crush.multi_level_max_poasta_cells, 3_000_000);
                assert_eq!(crush.multi_level_min_objective_delta, 3);
                assert_eq!(crush.max_iterations, 4);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_wide_multi_bubble_window_aliases() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=multi-bubble,multi-bubble-window-mode=combined,wide-window-sites=12,candidate-limit=0",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::IterativeMultiLevel
                );
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Combined
                );
                assert_eq!(crush.multi_level_max_window_sites, 12);
                assert_eq!(crush.multi_level_candidate_limit, 0);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_c4_multi_bubble_command_shape() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:mask,top=0.001,freq-run=10,freq-span=1000:crush,method=multi-bubble,window-mode=combined,max-window-sites=8,window-target-bp=30k,candidate-limit=192,max-rounds=1,min-match-length=off,max-pair-alignments=0,max-replacement-paf-bytes=0,sweepga-no-filter=true,polish-rounds=0:nosort",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(parsed.graph_sort_pipeline, None);
                assert_eq!(parsed.syng_gfa_frequency_mask.drop_top_fraction, 0.001);
                assert_eq!(parsed.syng_gfa_frequency_mask.high_freq_min_run, 10);
                assert_eq!(
                    parsed
                        .syng_gfa_frequency_mask
                        .high_freq_min_sequence_span_bp,
                    1_000
                );
                assert!(parsed.syng_gfa_frequency_mask.run_aware_frequency_mask);

                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::IterativeMultiLevel
                );
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Combined
                );
                assert_eq!(crush.multi_level_max_window_sites, 8);
                assert_eq!(crush.multi_level_window_target_bp, 30_000);
                assert_eq!(crush.multi_level_candidate_limit, 192);
                assert_eq!(crush.max_iterations, 1);
                assert_eq!(
                    crush.replacement_min_match_len_policy,
                    impg::resolution::ReplacementMinMatchLenPolicy::Fixed(1)
                );
                assert_eq!(crush.max_pair_alignments, 0);
                assert_eq!(crush.max_replacement_paf_bytes, 0);
                assert!(crush.sweepga_no_filter);
                assert_eq!(crush.polish_iterations, 0);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_outward_window_mode() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=iterative-multi-level,window-mode=outward,max-window-sites=10",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Outward
                );
                assert_eq!(crush.multi_level_max_window_sites, 10);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_parent_window_mode() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=iterative-multi-level,window-mode=parent,max-window-sites=10",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Parent
                );
                assert_eq!(crush.multi_level_max_window_sites, 10);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_largest_window_mode() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=iterative-multi-level,window-mode=largest,max-rounds=12,candidate-limit=99",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Largest
                );
                assert_eq!(crush.max_iterations, 12);
                assert_eq!(crush.multi_level_candidate_limit, 99);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_coverage_multi_bubble_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=coverage-multi-bubble,objective=coverage,repeat-aware-boundaries=true,window-mode=combined,max-window-sites=12,max-rounds=3",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::CoverageMultiBubble
                );
                assert_eq!(
                    crush.multi_level_objective,
                    impg::resolution::MultiLevelObjectiveMode::Coverage
                );
                assert!(crush.multi_level_repeat_aware_boundaries);
                assert_eq!(crush.multi_level_max_window_sites, 12);
                assert_eq!(crush.max_iterations, 3);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_motif_local_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=motif-local,motif-max-sparse-paths=3,motif-min-flank-paths=12,motif-min-order-jump=2k,motif-max-window-bp=9k,max-rounds=2",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::MotifLocal);
                assert_eq!(
                    crush.multi_level_window_mode,
                    impg::resolution::MultiLevelWindowMode::Combined
                );
                assert_eq!(crush.motif_max_sparse_paths, 3);
                assert_eq!(crush.motif_min_flank_paths, 12);
                assert_eq!(crush.motif_min_order_jump, 2_000);
                assert_eq!(crush.motif_max_window_bp, 9_000);
                assert_eq!(crush.max_iterations, 2);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_allwave_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=allwave,k-nearest=5,k-farthest=2,pair-trees=3,random-fraction=0.05,mash-k=17,seqwish-k=79,min-match-length=63,min-map-length=500,min-identity=0.97,max-pair-alignments=20k,max-paf-bytes=128m,max-rounds=until-done,polish-rounds=until-done,polish-method=smooth,poa-scoring=2/3/5/4/25/1",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Allwave);
                assert_eq!(crush.pair_k_nearest, 5);
                assert_eq!(crush.pair_k_farthest, 2);
                assert_eq!(crush.pair_tree_count, 3);
                assert!((crush.pair_random_fraction - 0.05).abs() < f64::EPSILON);
                assert_eq!(crush.pair_mash_k, 17);
                assert_eq!(crush.replacement_seqwish_min_match_len, 79);
                assert_eq!(
                    crush.replacement_min_match_len_policy,
                    impg::resolution::ReplacementMinMatchLenPolicy::Fixed(63)
                );
                assert_eq!(crush.replacement_min_map_length, 500);
                assert!((crush.replacement_min_identity - 0.97).abs() < f64::EPSILON);
                assert_eq!(crush.max_pair_alignments, 20_000);
                assert_eq!(crush.max_replacement_paf_bytes, 128_000_000);
                assert_eq!(crush.max_iterations, usize::MAX);
                assert_eq!(crush.polish_iterations, usize::MAX);
                assert_eq!(
                    crush.polish_method,
                    impg::resolution::ResolutionPolishMethod::Smooth
                );
                assert_eq!(crush.scoring_params, (2, 3, 5, 4, 25, 1));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_frequency_mask_stage() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:mask,top=0.001,max-occ=500,freq-run=10,high-freq-span=1k,min-run=3,sequence-k=191:crush",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    SyngGfaFrequencyMask {
                        drop_top_fraction: 0.001,
                        max_occurrences: Some(500),
                        high_freq_min_run: 10,
                        high_freq_min_sequence_span_bp: 1_000,
                        run_aware_frequency_mask: true,
                        min_shared_run: 3,
                        min_sequence_span_bp: 191,
                        local_repeat_max_minor:
                            impg::commands::syng2gfa::DEFAULT_GFA_LOCAL_REPEAT_MAX_MINOR,
                        local_repeat_min_dominant_fraction:
                            impg::commands::syng2gfa::DEFAULT_GFA_LOCAL_REPEAT_MIN_DOMINANT_FRACTION,
                        cut_n_gaps: false,
                        cut_n_min_run: impg::commands::syng2gfa::DEFAULT_GFA_CUT_N_MIN_RUN,
                    }
                );
                assert!(parsed.crush_config.is_some());
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_nomask_stage() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:syng:nomask"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    SyngGfaFrequencyMask::disabled()
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_filter_aliases() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:filter,top=0.002",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_frequency_mask.drop_top_fraction, 0.002);
            }
            _ => panic!("expected query command"),
        }

        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:syng:nofilter"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    SyngGfaFrequencyMask::disabled()
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_syng_local_mask_defaults_and_reenable() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng-local:nomask:mask",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngLocal);
                assert_eq!(
                    parsed.syng_gfa_frequency_mask,
                    SyngGfaFrequencyMask::local_default()
                );
                assert_eq!(
                    parsed.syng_gfa_frequency_mask.min_shared_run,
                    impg::commands::syng2gfa::DEFAULT_GFA_MIN_SHARED_RUN
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_cut_ns_stage() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:cut-ns,cut-n-min-run=10:crush",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert!(parsed.syng_gfa_frequency_mask.cut_n_gaps);
                assert_eq!(parsed.syng_gfa_frequency_mask.cut_n_min_run, 10);
                assert!(parsed.crush_config.is_some());
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_sequence_k_alias() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:syng:mask,seq-k=311"])
                .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_frequency_mask.min_sequence_span_bp, 311);
                assert_eq!(
                    parsed.syng_gfa_frequency_mask.min_shared_run,
                    impg::commands::syng2gfa::DEFAULT_GFA_MIN_SHARED_RUN
                );
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_high_frequency_mask_aliases() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:mask,high-freq-run=12,freq-span=2k,freq-run-aware=false",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.syng_gfa_frequency_mask.high_freq_min_run, 12);
                assert_eq!(
                    parsed
                        .syng_gfa_frequency_mask
                        .high_freq_min_sequence_span_bp,
                    2_000
                );
                assert!(!parsed.syng_gfa_frequency_mask.run_aware_frequency_mask);
            }
            _ => panic!("expected query command"),
        }

        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:mask,legacy-freq-mask=true",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert!(!parsed.syng_gfa_frequency_mask.run_aware_frequency_mask);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_query_render_graph_mean_depth_cli_parse() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "--render-graph",
            "--render-graph-depth",
        ])
        .unwrap();
        match args {
            Args::Query { graph_render, .. } => {
                assert!(graph_render.render_graph);
                assert!(graph_render.render_graph_mean_depth);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_sweepga_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=sweepga,aligner=wfmash,kmer-frequency=42,min-aln-length=1k,map-pct-identity=90,replacement-num-mappings=one-to-many,replacement-scaffold-filter=1-many,no-filter=false,sparse-pairs=true",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Sweepga);
                assert_eq!(crush.sweepga_aligner, "wfmash");
                assert_eq!(crush.sweepga_kmer_frequency, 42);
                assert_eq!(crush.sweepga_min_aln_length, 1_000);
                assert_eq!(crush.sweepga_map_pct_identity.as_deref(), Some("90"));
                assert_eq!(crush.replacement_num_mappings, "1:many");
                assert_eq!(crush.replacement_scaffold_filter, "1:many");
                assert!(!crush.sweepga_no_filter);
                assert!(crush.sweepga_sparse_pairs);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_abpoa_crush_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=abpoa,abpoa-bin=/tmp/abpoa",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Abpoa);
                assert_eq!(crush.abpoa_bin, "/tmp/abpoa");
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_method_wfmash_routes_through_sweepga_with_wfmash_aligner() {
        // `method=wfmash` is the dedicated method variant for the
        // wfmash-backed pair-induction path. It dispatches to the same
        // sweepga+seqwish induction tail as `method=sweepga`, but pins
        // the aligner to `wfmash` regardless of the `sweepga_aligner`
        // config default ("fastga"). See `docs/crush-wfmash-replacement.md`.
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=wfmash",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Wfmash);
                // The aligner config field is left at its default ("fastga"); the
                // dispatch shim in `build_wfmash_seqwish_replacement` clones the
                // config and overrides this at the call site so the wfmash backend
                // is invariant under any future default change.
                assert_eq!(crush.sweepga_aligner, "fastga");
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_method_chain_povu_parses() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=chain-povu,max-rounds=3",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::ChainPovu);
                assert_eq!(crush.max_iterations, 3);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_method_top_flubble_sweepga_parses() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=chain-povu-sweepga,no-filter=true,max-rounds=3",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(
                    crush.method,
                    impg::resolution::ResolutionMethod::TopFlubbleSweepga
                );
                assert!(crush.sweepga_no_filter);
                assert_eq!(crush.max_iterations, 3);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_sweepga_crush_defaults_to_auto_frequency() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,method=sweepga",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Sweepga);
                assert_eq!(crush.sweepga_kmer_frequency, 0);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_crush_command_accepts_poa_scoring() {
        let args = Args::try_parse_from([
            "impg",
            "crush",
            "-g",
            "in.gfa",
            "--poa-scoring",
            "2,3,5,4,25,1",
        ])
        .unwrap();
        match args {
            Args::Crush { poa_scoring, .. } => {
                assert_eq!(
                    parse_poa_scoring_string(&poa_scoring).unwrap(),
                    (2, 3, 5, 4, 25, 1)
                );
            }
            _ => panic!("expected crush command"),
        }
    }

    #[test]
    fn test_gfa_output_format_rejects_invalid_replacement_filter_mode() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush,replacement-scaffold-filter=nearby",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let err = engine_cli.parse_engine().unwrap_err();
                assert!(err.to_string().contains("replacement-scaffold-filter"));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_syng_crush_uses_safe_defaults() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:syng:crush"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(engine_cli.engine_raw, "syng:crush");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngNative);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
                assert_eq!(
                    parsed.graph_sort_pipeline.as_deref(),
                    Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE)
                );
                let crush = parsed.crush_config.unwrap();
                assert_eq!(crush.method, impg::resolution::ResolutionMethod::Auto);
                assert_eq!(crush.max_bubble_span, 0);
                assert_eq!(crush.min_traversal_len, 0);
                assert_eq!(crush.max_median_traversal_len, 1_000);
                assert_eq!(crush.max_traversal_len, 10_000);
                assert_eq!(crush.max_traversals, 10_000);
                assert_eq!(crush.auto_spoa_max_traversal_len, 1_000);
                assert_eq!(crush.auto_poasta_max_traversal_len, 10_000);
                assert_eq!(crush.auto_allwave_max_total_sequence, 200_000);
                assert_eq!(crush.auto_allwave_max_traversals, 128);
                assert_eq!(crush.max_iterations, 1);
                assert_eq!(crush.polish_iterations, usize::MAX);
                assert_eq!(
                    crush.polish_method,
                    impg::resolution::ResolutionPolishMethod::Poa
                );
                assert_eq!(crush.polish_max_traversal_len, 10_000);
                assert_eq!(crush.polish_max_median_traversal_len, 1_000);
                assert_eq!(crush.pair_tree_count, 1);
                assert_eq!(crush.replacement_seqwish_min_match_len, 311);
                assert_eq!(crush.replacement_min_map_length, 0);
                assert_eq!(crush.replacement_min_identity, 0.0);
                assert_eq!(crush.replacement_num_mappings, "1:1");
                assert_eq!(crush.replacement_scaffold_filter, "1:1");
                assert_eq!(crush.max_pair_alignments, 10_000);
                assert_eq!(crush.max_replacement_paf_bytes, 64 * 1024 * 1024);
                assert!(!crush.sweepga_no_filter);
                assert!(!crush.sweepga_sparse_pairs);
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_accepts_syng_sort_stage() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:sort,pipeline=sYgs",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.graph_sort_pipeline.as_deref(), Some("sYgs"));
                assert!(parsed.crush_config.is_some());
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_non_syng_smooth_stage_sorts_like_crush() {
        for spec in ["gfa:pggb:smooth", "gfa:seqwish:smooth", "gfa:pggb:crush"] {
            let args = Args::try_parse_from(["impg", "query", "-d", "0", "-o", spec]).unwrap();
            let Args::Query {
                output_format,
                mut engine_cli,
                ..
            } = args
            else {
                panic!("expected query command")
            };
            apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
            let parsed = engine_cli.parse_engine().unwrap();
            assert_eq!(
                parsed.graph_sort_pipeline.as_deref(),
                Some(impg::DEFAULT_SYNG_GFA_SORT_PIPELINE),
                "{spec}"
            );
        }
    }

    #[test]
    fn test_resolve_temp_dir_defaults_to_tmpdir() {
        let dir = tempfile::tempdir().unwrap();
        let old = std::env::var_os("TMPDIR");
        std::env::set_var("TMPDIR", dir.path());
        let got = resolve_temp_dir(None);
        match old {
            Some(v) => std::env::set_var("TMPDIR", v),
            None => std::env::remove_var("TMPDIR"),
        }
        assert_eq!(
            std::path::PathBuf::from(got.unwrap()),
            dir.path().canonicalize().unwrap()
        );
    }

    #[test]
    fn test_poa_scoring_default_matches_lib() {
        assert_eq!(
            parse_poa_scoring_string(POA_SCORING_DEFAULT).unwrap(),
            impg::graph::POA_SCORING_DEFAULT
        );
    }

    #[test]
    fn test_gfa_engine_smooth_stage_parses_defaults() {
        // Canonical post-crush smoothxg integration: syng:crush:smooth:nosort.
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:smooth:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        assert_eq!(parsed.engine, GfaEngine::SyngNative);
        let smooth = parsed
            .smooth_after_crush
            .expect(":smooth stage should populate smooth_after_crush");
        // Defaults match pggb's `-G 700,1100`.
        assert_eq!(smooth.target_poa_lengths, vec![700, 1100]);
        assert_eq!(smooth.max_node_length, 100);
        assert!((smooth.poa_padding_fraction - 0.001).abs() < 1e-12);
        assert_eq!(
            smooth.block_source,
            impg::smooth::SmoothBlockSource::PathOverlap
        );
        // :nosort wins; final graph_sort_pipeline is None.
        assert!(parsed.graph_sort_pipeline.is_none());
    }

    #[test]
    fn test_gfa_engine_smooth_stage_parses_target_poa_length_override() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:smooth,target-poa-length=500/1000/1500:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        let smooth = parsed.smooth_after_crush.unwrap();
        assert_eq!(smooth.target_poa_lengths, vec![500, 1000, 1500]);
    }

    #[test]
    fn test_gfa_engine_smooth_stage_rejects_duplicate() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:smooth:smooth",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let err = engine_cli.parse_engine().unwrap_err();
        assert!(err.to_string().contains("duplicate smooth stage"));
    }

    #[test]
    fn test_gfa_engine_smooth_stage_rejects_unknown_param() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:smooth,unknown=1",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let err = engine_cli.parse_engine().unwrap_err();
        assert!(err.to_string().contains("unknown smooth parameter"));
    }

    #[test]
    fn test_gfa_engine_smooth_stage_parses_flubble_block_source() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:smooth,blocks=flubble,reference=GRCh38#0#chr6:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        let smooth = parsed.smooth_after_crush.unwrap();
        assert_eq!(
            smooth.block_source,
            impg::smooth::SmoothBlockSource::Flubble
        );
        assert_eq!(smooth.flubble_reference_names, vec!["GRCh38#0#chr6"]);
    }

    #[test]
    fn test_gfa_engine_flubble_smooth_stage_alias_sets_block_source() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:flubble-smooth:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        let smooth = parsed.smooth_after_crush.unwrap();
        assert_eq!(
            smooth.block_source,
            impg::smooth::SmoothBlockSource::Flubble
        );
    }

    #[test]
    fn test_gfa_engine_neighbor_merge_poasta_stage_parses_defaults() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:neighbor-merge-poasta:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        let smooth = parsed.smooth_after_crush.unwrap();
        assert_eq!(
            smooth.block_source,
            impg::smooth::SmoothBlockSource::NeighborMergePoasta
        );
        assert_eq!(smooth.target_poa_lengths, vec![10_000, 10_000, 10_000]);
    }

    #[test]
    fn test_gfa_engine_neighbor_merge_poasta_stage_parses_iterations_and_cap() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:syng:crush:neighbor-merge-poasta,iterations=2,target-length=8k:nosort",
        ])
        .unwrap();
        let Args::Query {
            output_format,
            mut engine_cli,
            ..
        } = args
        else {
            panic!("expected query command");
        };
        apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
        let parsed = engine_cli.parse_engine().unwrap();
        let smooth = parsed.smooth_after_crush.unwrap();
        assert_eq!(
            smooth.block_source,
            impg::smooth::SmoothBlockSource::NeighborMergePoasta
        );
        assert_eq!(smooth.target_poa_lengths, vec![8_000, 8_000]);
    }

    #[test]
    fn test_gfa_output_format_rejects_raw_syng_crush() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:syng:raw:crush"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                let err = engine_cli.parse_engine().unwrap_err();
                assert!(err.to_string().contains("crush requires blunt syng GFA"));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_can_carry_alignment_pipeline_spec() {
        let args =
            Args::try_parse_from(["impg", "query", "-d", "0", "-o", "gfa:wfmash:seqwish:10k"])
                .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(engine_cli.aln.sw.aligner, "wfmash");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::Seqwish);
                assert_eq!(parsed.partition_size, Some(10_000));
            }
            _ => panic!("expected query command"),
        }

        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:sweepga:fastga:pggb,window=20k",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "gfa");
                assert_eq!(engine_cli.aln.sw.aligner, "fastga");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::Pggb);
                assert_eq!(parsed.partition_size, Some(20_000));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa_output_format_rejects_unsupported_alignment_stage_params() {
        let args = Args::try_parse_from([
            "impg",
            "query",
            "-d",
            "0",
            "-o",
            "gfa:sweepga,foo=bar:seqwish",
        ])
        .unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let err =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap_err();
                assert!(err.to_string().contains("sweepga"));
                assert!(err.to_string().contains("does not accept comma parameters"));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_vcf_output_format_can_carry_engine_spec() {
        let args = Args::try_parse_from(["impg", "query", "-d", "0", "-o", "vcf:syng"]).unwrap();
        match args {
            Args::Query {
                output_format,
                mut engine_cli,
                ..
            } => {
                let output_format =
                    apply_gfa_output_engine_shorthand(output_format, &mut engine_cli).unwrap();
                assert_eq!(output_format, "vcf");
                let parsed = engine_cli.parse_engine().unwrap();
                assert_eq!(parsed.engine, GfaEngine::SyngNative);
                assert_eq!(parsed.syng_gfa_mode, Some(SyngGfaMode::Blunt));
            }
            _ => panic!("expected query command"),
        }
    }

    #[test]
    fn test_gfa2vcf_cli_accepts_reference_names() {
        let args = Args::try_parse_from([
            "impg",
            "gfa2vcf",
            "-g",
            "graph.gfa",
            "-o",
            "calls.vcf",
            "-r",
            "ref",
            "--reference-name",
            "GRCh38#0#chr1",
        ])
        .unwrap();
        match args {
            Args::Gfa2vcf {
                gfa,
                output,
                reference_names,
                ..
            } => {
                assert_eq!(gfa, "graph.gfa");
                assert_eq!(output, "calls.vcf");
                assert_eq!(reference_names, vec!["ref", "GRCh38#0#chr1"]);
            }
            _ => panic!("expected gfa2vcf command"),
        }
    }

    #[test]
    fn test_gfa_to_vcf_alias_parses() {
        let args = Args::try_parse_from(["impg", "gfa-to-vcf", "-g", "-", "-o", "-"]).unwrap();
        assert!(matches!(args, Args::Gfa2vcf { .. }));
    }

    #[test]
    fn test_povu_gfa_to_vcf_string_simple_substitution() {
        let gfa = concat!(
            "H\tVN:Z:1.0\n",
            "S\t0\tA\n",
            "S\t1\tC\n",
            "S\t2\tG\n",
            "S\t3\tT\n",
            "L\t0\t+\t1\t+\t0M\n",
            "L\t1\t+\t3\t+\t0M\n",
            "L\t0\t+\t2\t+\t0M\n",
            "L\t2\t+\t3\t+\t0M\n",
            "P\tref\t0+,1+,3+\t*\n",
            "P\talt\t0+,2+,3+\t*\n",
        );
        let refs = vec!["ref".to_string()];
        let vcf = impg::gfa_to_vcf_string(gfa, &refs, false).unwrap();
        assert!(vcf.contains("#CHROM\tPOS\tID\tREF\tALT"));
        assert!(vcf.contains("ref\t2\t>0>3\tC\tG"));
    }

    #[test]
    fn test_partition_cli_merge_distance_accepts_metric_suffix() {
        let args =
            Args::try_parse_from(["impg", "partition", "-w", "1000000", "-d", "50k"]).unwrap();
        match args {
            Args::Partition {
                window_size,
                merge_distance,
                ..
            } => {
                assert_eq!(window_size, 1_000_000);
                assert_eq!(merge_distance, Some(50_000));
            }
            _ => panic!("expected partition command"),
        }
    }

    #[test]
    fn test_partition_cli_rejects_zero_window_size() {
        // A 0 bp window never advances the window loop, so it must be rejected
        // at parse time instead of hanging the run.
        let err = Args::try_parse_from(["impg", "partition", "-w", "0", "-d", "0"])
            .expect_err("partition -w 0 must be rejected");
        assert!(
            err.to_string().contains("at least 1 bp"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn test_partition_cli_window_size_fractions() {
        // A fraction of a bp used to be truncated without a message
        for bad in ["2000.7", "0.5", "1.0001k"] {
            let err = Args::try_parse_from(["impg", "partition", "-w", bad, "-d", "0"])
                .expect_err("a fractional window size must be rejected");
            assert!(err.to_string().contains("whole number"), "{bad}: {err}");
        }
        for (ok, bp) in [
            ("1.5k", 1500usize),
            ("1.1k", 1100),
            ("2000", 2000),
            ("2000.0", 2000),
        ] {
            assert_eq!(parse_window_size(ok), Ok(bp), "{ok}");
        }
    }

    #[test]
    fn test_partition_cli_rejects_window_size_above_i32() {
        let too_big = (i32::MAX as u64 + 1).to_string();
        let err = Args::try_parse_from(["impg", "partition", "-w", &too_big, "-d", "0"])
            .expect_err("partition -w above i32::MAX must be rejected");
        assert!(
            err.to_string()
                .contains("exceeds the maximum supported value"),
            "unexpected error: {err}"
        );
    }

    #[test]
    fn test_refine_cli_accepts_approximate_without_transitive() {
        // The non-transitive path projects tracepoints itself, so
        // --approximate works without --transitive.
        let args = Args::try_parse_from([
            "impg",
            "refine",
            "-a",
            "idx.impg",
            "-r",
            "A:1-1000",
            "-d",
            "0",
            "--approximate",
        ])
        .unwrap();
        match args {
            Args::Refine { refine, .. } => refine
                .validate()
                .expect("--approximate without --transitive must be accepted"),
            _ => panic!("expected refine command"),
        }
    }

    #[test]
    fn test_refine_cli_accepts_approximate_with_transitive() {
        for transitive_flag in ["--transitive", "--transitive-dfs"] {
            let args = Args::try_parse_from([
                "impg",
                "refine",
                "-a",
                "idx.impg",
                "-r",
                "A:1-1000",
                "-d",
                "0",
                "--approximate",
                transitive_flag,
            ])
            .unwrap();
            match args {
                Args::Refine { refine, .. } => {
                    refine.validate().unwrap_or_else(|e| {
                        panic!("--approximate with {transitive_flag} must be accepted: {e}")
                    });
                }
                _ => panic!("expected refine command"),
            }
        }
    }

    #[test]
    fn test_infer_cli_merge_distance_accepts_metric_suffix() {
        // (The graph-evidence path is `genotype-infer` since `infer` became the
        // syncmer-panel pipeline's umbrella; the flag surface is unchanged.)
        let args =
            Args::try_parse_from(["impg", "genotype-infer", "-a", "idx", "-d", "1m"]).unwrap();
        match args {
            Args::Infer { merge_distance, .. } => {
                assert_eq!(merge_distance, Some(1_000_000));
            }
            _ => panic!("expected infer command"),
        }
    }

    fn decode_test_varints(bytes: &[u8]) -> Vec<u64> {
        let mut values = Vec::new();
        let mut value = 0u64;
        let mut shift = 0u32;
        for &byte in bytes {
            value |= u64::from(byte & 0x7f) << shift;
            if byte & 0x80 == 0 {
                values.push(value);
                value = 0;
                shift = 0;
            } else {
                shift += 7;
            }
        }
        assert_eq!(shift, 0, "unterminated test varint");
        values
    }

    fn read_test_u32_le(bytes: &[u8], offset: &mut usize) -> u32 {
        let end = *offset + 4;
        let value = u32::from_le_bytes(bytes[*offset..end].try_into().unwrap());
        *offset = end;
        value
    }

    fn read_test_u64_le(bytes: &[u8], offset: &mut usize) -> u64 {
        let end = *offset + 8;
        let value = u64::from_le_bytes(bytes[*offset..end].try_into().unwrap());
        *offset = end;
        value
    }

    #[test]
    fn test_read_syncmer_index_path_avoids_double_suffix() {
        assert_eq!(read_syncmer_index_path("sample", "post"), "sample.r2s.post");
        assert_eq!(
            read_syncmer_index_path("sample.r2s", "post"),
            "sample.r2s.post"
        );
    }

    #[test]
    fn test_syng_sequence_name_uses_primary_defline_token() {
        assert_eq!(
            syng_sequence_name("GRCh38", "GRCh38#0#chr6  AC:CM000668.2  LN:170805979"),
            "GRCh38#0#chr6"
        );
        assert_eq!(
            syng_sequence_name("sampleA", "chr6  AC:CM000668.2"),
            "chr6@sampleA"
        );
    }

    #[test]
    fn test_read_syncmer_varint_roundtrip() {
        let values = [0, 1, 127, 128, 16_384, u64::from(u32::MAX)];
        let mut bytes = Vec::new();
        for value in values {
            write_varint(&mut bytes, value).unwrap();
        }
        assert_eq!(decode_test_varints(&bytes), values);
    }

    #[test]
    fn test_write_read_syncmer_index_files_encodes_postings() {
        let dir = tempfile::tempdir().unwrap();
        let output = dir.path().join("tiny.r2s");
        let output = output.to_string_lossy().to_string();
        let pairs = vec![
            pack_read_syncmer_pair(10, 0).unwrap(),
            pack_read_syncmer_pair(10, 5).unwrap(),
            pack_read_syncmer_pair(11, 2).unwrap(),
        ];
        let stats = ReadSyncmerIndexStats {
            reads: 6,
            retained_reads: 3,
            matched_syncmers: 3,
            postings: pairs.len() as u64,
            ..ReadSyncmerIndexStats::default()
        };

        let stats = write_read_syncmer_index_files(
            &output,
            "tiny.syng",
            &["reads.fq".to_string()],
            impg::syng::SyncmerParams {
                k: 8,
                w: 55,
                seed: 7,
            },
            2,
            1,
            &pairs,
            stats,
            0.25,
        )
        .unwrap();
        assert_eq!(stats.nodes, 2);
        assert_eq!(stats.samples, 2);
        assert_eq!(stats.postings, 3);
        assert_eq!(stats.post_bytes, 7);
        assert_eq!(stats.sample_bytes, 32);

        let samples = std::fs::read(read_syncmer_index_path(&output, "sample")).unwrap();
        assert_eq!(samples.len(), 32);
        let mut offset = 0usize;
        assert_eq!(read_test_u32_le(&samples, &mut offset), 10);
        assert_eq!(read_test_u32_le(&samples, &mut offset), 0);
        assert_eq!(read_test_u64_le(&samples, &mut offset), 0);
        assert_eq!(read_test_u32_le(&samples, &mut offset), 11);
        assert_eq!(read_test_u32_le(&samples, &mut offset), 10);
        assert_eq!(read_test_u64_le(&samples, &mut offset), 4);

        let post = std::fs::read(read_syncmer_index_path(&output, "post")).unwrap();
        assert_eq!(decode_test_varints(&post), vec![10, 2, 0, 5, 1, 1, 2]);
        let meta = std::fs::read_to_string(read_syncmer_index_path(&output, "meta")).unwrap();
        assert!(meta.contains("\"format\": \"impg-r2s\""));
        assert!(meta.contains("\"postings\": 3"));
    }

    #[test]
    fn test_transform_coordinates_to_original() {
        // Test with original coordinates enabled
        let (name, start, end) =
            transform_coordinates_to_original("HG002#1#chr1:5116130-6116563", 45803, 45861, true);
        assert_eq!(name, "HG002#1#chr1");
        assert_eq!(start, 5116130 + 45803);
        assert_eq!(end, 5116130 + 45861);

        // Test with original coordinates disabled
        let (name, start, end) =
            transform_coordinates_to_original("HG002#1#chr1:5116130-6116563", 45803, 45861, false);
        assert_eq!(name, "HG002#1#chr1:5116130-6116563");
        assert_eq!(start, 45803);
        assert_eq!(end, 45861);

        // Test with sequence name that doesn't contain subsequence coordinates
        let (name, start, end) = transform_coordinates_to_original("chr1", 45803, 45861, true);
        assert_eq!(name, "chr1");
        assert_eq!(start, 45803);
        assert_eq!(end, 45861);
    }
}
