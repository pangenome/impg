// Alignment command for setting up pangenome alignments with sweepga
//
// This module provides functionality to generate alignment pairs from input sequences,
// with various sparsification strategies to reduce the number of alignments needed.

use log::info;
use rayon::prelude::*;
use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;
use std::time::Instant;

// Import sweepga for direct alignment execution
use sweepga::aligner::Aligner;

use sweepga::library_api::create_aligner_adaptive;

pub use sweepga::knn_graph::SparsificationStrategy;

/// Configuration for alignment command
pub struct AlignConfig {
    pub num_threads: usize,
    pub sparsify: SparsificationStrategy,
    pub mash_params: sweepga::knn_graph::MashParams,
    pub frequency_multiplier: usize,
    pub frequency: Option<usize>,
    pub min_aln_length: u64,
    pub output_format: AlignOutputFormat,
    pub show_progress: bool,
    /// Aligner backend: "wfmash" or "fastga"
    pub aligner: String,
    /// Directory for temporary files
    pub temp_dir: Option<String>,
    /// Batch alignment: max resource usage per batch (e.g., "2G", "500M")
    pub batch_bytes: Option<String>,
    // Sweepga filtering options
    pub no_filter: bool,
    pub num_mappings: String,
    pub scaffold_jump: u64,
    pub scaffold_mass: u64,
    pub scaffold_filter: String,
    pub overlap: f64,
    pub min_identity: f64,
    pub scaffold_dist: u64,
    pub min_map_length: u64,
    /// wfmash -p value
    pub map_pct_identity: Option<String>,
}

impl Default for AlignConfig {
    fn default() -> Self {
        AlignConfig {
            num_threads: 4,
            sparsify: SparsificationStrategy::Connectivity(0.99),
            mash_params: sweepga::knn_graph::MashParams::default(),
            frequency_multiplier: 10,
            frequency: None,
            min_aln_length: 0,
            output_format: AlignOutputFormat::Paf,
            show_progress: true,
            aligner: "wfmash".to_string(),
            temp_dir: None,
            batch_bytes: None,
            // Filtering defaults - must match GraphBuildConfig and CLI defaults
            no_filter: false,
            num_mappings: "many:many".to_string(),
            scaffold_jump: 50_000,
            scaffold_mass: 10_000,
            scaffold_filter: "many:many".to_string(),
            overlap: 0.95,
            min_identity: 0.0,
            scaffold_dist: 0,
            min_map_length: 0,
            map_pct_identity: Some("90".to_string()),
        }
    }
}

/// Output format for alignments
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AlignOutputFormat {
    /// PAF format (standard)
    Paf,
    /// 1aln format (compact, for impg)
    OneAln,
    /// Job list (commands only, for cluster execution)
    JobList,
}

/// Sequence info for distance computation (used by align command for file-based pair selection)
struct SequenceInfo {
    name: String,
    path: String,
    /// Mash sketch; `None` when the strategy does not use distances.
    sketch: Option<sweepga::mash::KmerSketch>,
}

/// The pair-selection strategy `run_align` uses for `aligner`.
///
/// FastGA aligns all pairs of its input in one run and cannot restrict that run
/// to selected pairs. With `fastga`, `none`/`all` and `auto` mean all pairs, and a
/// strategy that selects a subset is rejected.
pub fn resolve_sparsify(
    aligner: &str,
    sparsify: &SparsificationStrategy,
) -> io::Result<SparsificationStrategy> {
    match (aligner, sparsify) {
        ("fastga", SparsificationStrategy::None | SparsificationStrategy::Auto) => {
            Ok(SparsificationStrategy::None)
        }
        ("fastga", s) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--sparsify {s} selects a subset of pairs, but FastGA aligns all pairs in one run; \
                 use --aligner wfmash to align a subset, or --sparsify none"
            ),
        )),
        _ => Ok(sparsify.clone()),
    }
}

/// Whether `strategy` selects pairs from Mash distances (and so needs sketches).
fn needs_sketches(strategy: &SparsificationStrategy) -> bool {
    !matches!(
        strategy,
        SparsificationStrategy::None
            | SparsificationStrategy::Random(_)
            | SparsificationStrategy::WfmashDensity(_)
    )
}

/// PanSN `SAMPLE#HAPLOTYPE` of a sequence name, or the whole name for non-PanSN names.
fn haplotype_key(name: &str) -> String {
    sweepga::pansn::extract_pansn_key(name, sweepga::pansn::PanSnLevel::Haplotype)
        .unwrap_or_else(|| name.to_string())
}

/// Generate alignment pairs from named in-memory sequences.
///
/// Thin wrapper over [`sweepga::knn_graph::select_pairs_haplotype_aware`]
/// (distance-based strategies) and
/// [`sweepga::knn_graph::select_pairs_haplotype_aware_no_sketch`] (the
/// `None` / `Random(_)` / `WfmashDensity(_)` strategies) — both group by
/// PanSN `SAMPLE#HAPLOTYPE` prefix and fall back transparently to
/// contig-level selection for non-PanSN inputs.
pub fn generate_pairs_for_sequences(
    sequences: &[(String, &[u8])],
    strategy: &SparsificationStrategy,
    mash_params: &sweepga::knn_graph::MashParams,
) -> Vec<(usize, usize)> {
    let n = sequences.len();
    if n <= 1 {
        return vec![];
    }
    let names: Vec<&str> = sequences.iter().map(|(name, _)| name.as_str()).collect();

    match strategy {
        SparsificationStrategy::None
        | SparsificationStrategy::Random(_)
        | SparsificationStrategy::WfmashDensity(_) => {
            sweepga::knn_graph::select_pairs_haplotype_aware_no_sketch(
                &names,
                strategy,
                mash_params,
            )
        }
        _ => {
            let raw_seqs: Vec<Vec<u8>> = sequences.iter().map(|(_, s)| s.to_vec()).collect();
            let sketches = sweepga::mash::compute_sketches_parallel(
                &raw_seqs,
                mash_params.kmer_size,
                mash_params.sketch_size,
            );
            sweepga::knn_graph::select_pairs_haplotype_aware(
                &names,
                &sketches,
                strategy,
                mash_params.sketch_size,
            )
        }
    }
}

/// Generate pairs from pre-loaded `SequenceInfo` (with pre-computed sketches),
/// routed through sweepga's haplotype-aware selection.
fn generate_pairs(
    sequences: &[SequenceInfo],
    strategy: &SparsificationStrategy,
    mash_params: &sweepga::knn_graph::MashParams,
) -> Vec<(usize, usize)> {
    let n = sequences.len();
    if n <= 1 {
        return vec![];
    }
    let names: Vec<&str> = sequences.iter().map(|s| s.name.as_str()).collect();

    match strategy {
        SparsificationStrategy::None
        | SparsificationStrategy::Random(_)
        | SparsificationStrategy::WfmashDensity(_) => {
            sweepga::knn_graph::select_pairs_haplotype_aware_no_sketch(
                &names,
                strategy,
                mash_params,
            )
        }
        _ => {
            let sketches: Vec<sweepga::mash::KmerSketch> = sequences
                .iter()
                .map(|s| {
                    s.sketch
                        .clone()
                        .expect("load_sequences sketches when the strategy needs it")
                })
                .collect();
            sweepga::knn_graph::select_pairs_haplotype_aware(
                &names,
                &sketches,
                strategy,
                mash_params.sketch_size,
            )
        }
    }
}

/// Load sequence names from FASTA files, with Mash sketches when `sketch` is set
fn load_sequences(
    fasta_files: &[String],
    show_progress: bool,
    mash_params: &sweepga::knn_graph::MashParams,
    sketch: bool,
) -> io::Result<Vec<SequenceInfo>> {
    let sequences = Mutex::new(Vec::new());

    fasta_files
        .par_iter()
        .try_for_each(|path| -> io::Result<()> {
            crate::fasta::for_each_record(Path::new(path), |name, seq| {
                let sketch = sketch.then(|| {
                    sweepga::mash::KmerSketch::from_sequence(
                        &seq,
                        mash_params.kmer_size,
                        mash_params.sketch_size,
                    )
                });
                sequences.lock().unwrap().push(SequenceInfo {
                    name,
                    path: path.clone(),
                    sketch,
                });
                Ok(())
            })?;
            Ok(())
        })?;

    let mut result = sequences.into_inner().unwrap();

    if show_progress {
        info!(
            "Loaded {} sequences from {} files",
            result.len(),
            fasta_files.len()
        );
    }

    // Sort by name for reproducibility
    result.sort_by(|a, b| a.name.cmp(&b.name));

    Ok(result)
}

/// Write job list for cluster execution.
///
/// For `wfmash`: emits one `wfmash -T <target_hap> -Q <query_hap> …`
/// command per PanSN haplotype pair, using sweepga's upstream
/// [`sweepga::joblist::write_wfmash_pansn_commands`] helper. Single-FASTA
/// PanSN input is the common pangenome case; the same physical FASTA is
/// passed on both sides and wfmash filters by prefix.
///
/// For `fastga`: FastGA has no PanSN prefix filter, so we emit one
/// command per unique `(target_file, query_file)` pair (collapses
/// single-file PanSN inputs to one self-alignment line).
fn write_job_list<W: Write>(
    pairs: &[(usize, usize)],
    sequences: &[SequenceInfo],
    output_dir: &str,
    writer: &mut W,
    config: &AlignConfig,
) -> io::Result<usize> {
    match config.aligner.as_str() {
        "wfmash" => write_wfmash_joblist(pairs, sequences, output_dir, writer, config),
        _ => write_fastga_joblist(pairs, sequences, output_dir, writer, config),
    }
}

/// Emit one `wfmash` command per unique haplotype pair, backed by
/// sweepga's upstream emitter. Supports both single-FASTA PanSN inputs
/// (all haplotypes in one file; self-map form) and multi-FASTA inputs
/// (per-haplotype FASTAs or mixed; each job points at the FASTA that
/// owns its haplotype's contigs).
fn write_wfmash_joblist<W: Write>(
    pairs: &[(usize, usize)],
    sequences: &[SequenceInfo],
    output_dir: &str,
    writer: &mut W,
    config: &AlignConfig,
) -> io::Result<usize> {
    use std::collections::BTreeMap;
    use std::path::PathBuf;
    use sweepga::pansn::{extract_pansn_key, PanSnLevel};

    // Contig index → haplotype key.
    let hap_of: Vec<String> = sequences
        .iter()
        .map(|s| {
            extract_pansn_key(&s.name, PanSnLevel::Haplotype).unwrap_or_else(|| s.name.clone())
        })
        .collect();

    // Haplotype key → representative FASTA path (first-seen wins if a
    // haplotype somehow spans multiple files).
    let mut hap_file: BTreeMap<String, PathBuf> = BTreeMap::new();
    for (i, s) in sequences.iter().enumerate() {
        hap_file
            .entry(hap_of[i].clone())
            .or_insert_with(|| PathBuf::from(&s.path));
    }

    // Collapse selected contig pairs to unique (target_hap, query_hap)
    // keys. Sort order is (target, query) so output is reproducible.
    let mut seen: std::collections::BTreeSet<(String, String)> = std::collections::BTreeSet::new();
    for &(i, j) in pairs {
        let (a, b) = (&hap_of[i], &hap_of[j]);
        let pair = if a <= b {
            (a.clone(), b.clone())
        } else {
            (b.clone(), a.clone())
        };
        seen.insert(pair);
    }

    // Build per-job target/query FASTA paths.
    let mut jobs: Vec<sweepga::joblist::WfmashPansnJob> = Vec::with_capacity(seen.len());
    for (target_hap, query_hap) in seen {
        let target_fasta = hap_file
            .get(&target_hap)
            .cloned()
            .unwrap_or_else(|| PathBuf::from(&sequences[0].path));
        let query_fasta = hap_file
            .get(&query_hap)
            .cloned()
            .unwrap_or_else(|| target_fasta.clone());
        jobs.push(sweepga::joblist::WfmashPansnJob {
            target_hap,
            query_hap,
            target_fasta,
            query_fasta,
        });
    }

    let out_dir = std::path::Path::new(output_dir);
    let cfg = sweepga::joblist::WfmashPansnEmitConfig {
        output_dir: out_dir,
        threads: config.num_threads,
        block_length: config.min_aln_length,
    };
    sweepga::joblist::write_wfmash_pansn_commands(&jobs, &cfg, writer)
        .map_err(|e| io::Error::other(format!("wfmash joblist emit failed: {e}")))?;
    Ok(jobs.len())
}

/// Emit one `FastGA` command per unique `(target_file, query_file)` pair.
fn write_fastga_joblist<W: Write>(
    pairs: &[(usize, usize)],
    sequences: &[SequenceInfo],
    output_dir: &str,
    writer: &mut W,
    config: &AlignConfig,
) -> io::Result<usize> {
    // Haplotypes, not sequences, as in the PAF path
    let haplotypes = sweepga::pansn::count_pansn_keys(
        sequences.iter().map(|s| s.name.as_str()),
        sweepga::pansn::PanSnLevel::Haplotype,
    );
    let freq_arg = format!(
        "-f{}",
        config.frequency.unwrap_or(
            (haplotypes * config.frequency_multiplier).max(super::MIN_FASTGA_FREQUENCY)
        )
    );

    let mut count = 0usize;
    for (file_i, file_j) in collect_file_pairs(pairs, sequences) {
        let stem_i = Path::new(&file_i)
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let stem_j = Path::new(&file_j)
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        // FastGA's joblist is indexed by file stems, which come from
        // Path::file_stem() and so contain no path separators or PanSN `#`.
        // No sanitization needed here; wfmash's joblist (which does use
        // `SAMPLE#HAPLOTYPE` keys) goes through sweepga::joblist instead.
        let output_name = format!("{}_vs_{}.paf", stem_i, stem_j);
        let output_path = format!("{}/{}", output_dir, output_name);

        writeln!(
            writer,
            "FastGA {} -T{} -l{} {} {} > {}",
            freq_arg, config.num_threads, config.min_aln_length, file_i, file_j, output_path,
        )?;
        count += 1;
    }

    Ok(count)
}

/// Collect unique file pairs from sequence pairs.
/// Returns deduplicated (path_i, path_j) pairs where path_i < path_j lexicographically,
/// plus self-pairs where path_i == path_j (for multi-sequence FASTA files).
fn collect_file_pairs(
    pairs: &[(usize, usize)],
    sequences: &[SequenceInfo],
) -> Vec<(String, String)> {
    let mut file_pairs = HashSet::new();
    for &(i, j) in pairs {
        let path_i = &sequences[i].path;
        let path_j = &sequences[j].path;
        // Normalize ordering for deduplication
        let pair = if path_i <= path_j {
            (path_i.clone(), path_j.clone())
        } else {
            (path_j.clone(), path_i.clone())
        };
        file_pairs.insert(pair);
    }
    let mut result: Vec<_> = file_pairs.into_iter().collect();
    result.sort();
    result
}

/// Run sweepga alignments for selected pairs and write output.
///
/// For each unique file pair, runs FastGA alignment, applies filtering (unless --no-filter),
/// and writes results to the output directory. For PAF format, produces a combined
/// output.paf file. For 1aln format, produces individual .1aln files per pair.
fn run_alignments(
    pairs: &[(usize, usize)],
    sequences: &[SequenceInfo],
    output_dir: &str,
    config: &AlignConfig,
) -> io::Result<()> {
    let start_time = Instant::now();

    // Collect unique FASTA file paths for genome counting
    let unique_files: Vec<String> = {
        let mut files: HashSet<String> = HashSet::new();
        for seq in sequences {
            files.insert(seq.path.clone());
        }
        files.into_iter().collect()
    };

    // Determine k-mer frequency
    let (_num_sequences, num_genomes) = crate::commands::count_sequences_and_genomes(&unique_files)?;
    let kmer_frequency = config
        .frequency
        .unwrap_or((num_genomes * config.frequency_multiplier).max(super::MIN_FASTGA_FREQUENCY));

    if config.show_progress {
        info!(
            "[align] {:.3}s {} genomes, using k-mer frequency {}",
            start_time.elapsed().as_secs_f64(),
            num_genomes,
            kmer_frequency
        );
    }

    // Check if pairs are a proper subset (sparsified) vs all-vs-all
    let total_possible = total_unique_pairs(sequences.len());
    let is_sparsified = pairs.len() < total_possible;

    // Collect unique file pairs
    let file_pairs = collect_file_pairs(pairs, sequences);

    // Compute average sequence length for adaptive wfmash parameters
    let avg_len: Option<u64> = {
        let mut total_len: u64 = 0;
        let mut count: u64 = 0;
        for path in unique_files.iter() {
            if let Ok(fai) = crate::faidx::open_reader(path) {
                let n = fai.n_seqs();
                for i in 0..n {
                    if let Ok(name) = fai.seq_name(i as i32) {
                        total_len += fai.fetch_seq_len(&name);
                        count += 1;
                    }
                }
            }
        }
        if count > 0 {
            Some(total_len / count)
        } else {
            None
        }
    };

    // Resolve wfmash mapping density from the strategy
    // Density scales with haplotypes, as in impg graph
    let wfmash_density =
        sweepga::orchestrator::resolve_wfmash_density(&config.sparsify, num_genomes);

    // When sparsified and using wfmash, write a pairs TSV so wfmash filters at L1
    // instead of running unfiltered all-vs-all per file pair.
    let pairs_file: Option<tempfile::NamedTempFile> = if is_sparsified && config.aligner == "wfmash"
    {
        let mut pairs_tsv = tempfile::Builder::new().suffix(".pairs.tsv").tempfile()?;
        {
            let mut writer = BufWriter::new(&mut pairs_tsv);
            writeln!(writer, "# query_name\ttarget_name")?;
            for &(i, j) in pairs {
                writeln!(writer, "{}\t{}", sequences[i].name, sequences[j].name)?;
                writeln!(writer, "{}\t{}", sequences[j].name, sequences[i].name)?;
            }
            writer.flush()?;
        }
        Some(pairs_tsv)
    } else {
        None
    };

    let pairs_file_path = pairs_file.as_ref().map(|f| f.path().to_path_buf());

    if config.show_progress {
        info!(
            "[align] {:.3}s Running {} pairwise alignments ({} unique file pairs{})",
            start_time.elapsed().as_secs_f64(),
            pairs.len(),
            file_pairs.len(),
            if pairs_file.is_some() {
                ", using --pairs-file"
            } else {
                ""
            },
        );
    }

    // Create aligner with adaptive parameters
    let aligner: Box<dyn Aligner> = create_aligner_adaptive(
        &config.aligner,
        kmer_frequency,
        config.num_threads,
        config.min_aln_length,
        config.map_pct_identity.clone(),
        config.temp_dir.clone(),
        None, // segment_length: let sweepga adapt from avg_len
        avg_len,
        wfmash_density,
        None, // num_mappings: use wfmash default
        pairs_file_path.clone(),
    )
    .map_err(io::Error::other)?;

    // Run alignments for each unique file pair
    let paf_output_path = format!("{}/alignments.paf", output_dir);
    let paf_output = matches!(config.output_format, AlignOutputFormat::Paf);
    let mut combined_writer = if paf_output {
        Some(BufWriter::new(File::create(&paf_output_path)?))
    } else {
        None
    };

    // PAF self-alignment (single file pair, query==target): delegate entirely to
    // sweepga::align_self_paf() which handles both batched and unbatched paths.
    // A .1aln self-alignment goes through the per-pair loop below.
    let is_self_alignment =
        paf_output && file_pairs.len() == 1 && file_pairs[0].0 == file_pairs[0].1;

    if is_self_alignment {
        let fasta_path = Path::new(&file_pairs[0].0);
        if config.show_progress {
            info!(
                "[align] {:.3}s Self-aligning {}",
                start_time.elapsed().as_secs_f64(),
                fasta_path.file_name().unwrap_or_default().to_string_lossy(),
            );
        }

        let paf_temp = match config.batch_bytes.as_deref() {
            None => sweepga::align_self_paf_direct(aligner.as_ref(), fasta_path),
            Some(batch_bytes) => sweepga::align_self_paf_batched(
                fasta_path,
                &config.aligner,
                kmer_frequency,
                config.num_threads,
                config.min_aln_length,
                config.map_pct_identity.clone(),
                config.temp_dir.clone(),
                wfmash_density,
                pairs_file_path.clone(),
                batch_bytes,
                !config.show_progress,
            ),
        }
        .map_err(|e| io::Error::other(format!("{} alignment failed: {}", config.aligner, e)))?;

        // Apply filtering unless --no-filter and stream to combined output
        let writer = combined_writer.as_mut().expect("PAF output has a writer");
        append_filtered_paf(paf_temp, config, avg_len, writer)?;
    } else {
        for (pair_idx, (query_path, target_path)) in file_pairs.iter().enumerate() {
            if config.show_progress {
                info!(
                    "[align] {:.3}s Aligning pair {}/{}: {} vs {}",
                    start_time.elapsed().as_secs_f64(),
                    pair_idx + 1,
                    file_pairs.len(),
                    Path::new(query_path)
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy(),
                    Path::new(target_path)
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy(),
                );
            }

            match config.output_format {
                AlignOutputFormat::OneAln => {
                    // For 1aln format, use align_to_temp_1aln and copy to output
                    let temp_aln = aligner
                        .align_to_temp_1aln(Path::new(query_path), Path::new(target_path))
                        .map_err(|e| {
                            io::Error::other(format!(
                                "{} alignment failed for {} vs {}: {}",
                                config.aligner, query_path, target_path, e
                            ))
                        })?;

                    let query_stem = Path::new(query_path)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy();
                    let target_stem = Path::new(target_path)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy();
                    let output_name = format!("{}_vs_{}.1aln", query_stem, target_stem);
                    let output_path = format!("{}/{}", output_dir, output_name);
                    std::fs::copy(temp_aln.path(), &output_path)?;
                }
                AlignOutputFormat::Paf => {
                    // Run alignment to temp PAF
                    let paf_temp = aligner
                        .align_to_temp_paf(Path::new(query_path), Path::new(target_path))
                        .map_err(|e| {
                            io::Error::other(format!(
                                "{} alignment failed for {} vs {}: {}",
                                config.aligner, query_path, target_path, e
                            ))
                        })?;

                    // Apply filtering unless --no-filter and stream to combined output
                    let writer = combined_writer.as_mut().expect("PAF output has a writer");
                    append_filtered_paf(paf_temp, config, avg_len, writer)?;
                }
                AlignOutputFormat::JobList => unreachable!(),
            }
        }

        // Keep pairs_file alive until all alignments are done
        drop(pairs_file);
    }

    if let Some(mut writer) = combined_writer {
        writer.flush()?;
    }

    if config.show_progress {
        match config.output_format {
            AlignOutputFormat::Paf => {
                info!(
                    "[align] {:.3}s Alignments complete, wrote {}",
                    start_time.elapsed().as_secs_f64(),
                    paf_output_path,
                );
            }
            AlignOutputFormat::OneAln => {
                info!(
                    "[align] {:.3}s Alignments complete, wrote {} .1aln files to {}",
                    start_time.elapsed().as_secs_f64(),
                    file_pairs.len(),
                    output_dir,
                );
            }
            AlignOutputFormat::JobList => unreachable!(),
        }
    }

    Ok(())
}

#[inline]
fn total_unique_pairs(n: usize) -> usize {
    n.saturating_mul(n.saturating_sub(1)) / 2
}

fn append_filtered_paf(
    paf_temp: tempfile::NamedTempFile,
    config: &AlignConfig,
    avg_len: Option<u64>,
    combined_writer: &mut impl Write,
) -> io::Result<()> {
    let result_paf = if config.no_filter {
        paf_temp
    } else {
        apply_paf_filter(paf_temp, config, avg_len.unwrap_or(0))?
    };
    let mut reader = File::open(result_paf.path())?;
    io::copy(&mut reader, combined_writer)?;
    Ok(())
}

/// Apply the sweepga PAF filter, as impg graph does.
fn apply_paf_filter(
    paf_temp: tempfile::NamedTempFile,
    config: &AlignConfig,
    avg_seq_len: u64,
) -> io::Result<tempfile::NamedTempFile> {
    let cfg = sweepga::library_api::SweepgaAlignConfig {
        num_mappings: config.num_mappings.clone(),
        scaffold_jump: config.scaffold_jump,
        scaffold_mass: config.scaffold_mass,
        scaffold_filter: config.scaffold_filter.clone(),
        overlap: config.overlap,
        min_identity: config.min_identity,
        scaffold_dist: config.scaffold_dist,
        min_map_length: config.min_map_length,
        ..Default::default()
    };
    let filter_config = sweepga::library_api::filter_config_from_align_cfg(&cfg, avg_seq_len);
    sweepga::library_api::apply_paf_filter(paf_temp, filter_config).map_err(io::Error::other)
}

/// Run alignment command
pub fn run_align(
    fasta_files: Vec<String>,
    output_dir: &str,
    config: AlignConfig,
) -> io::Result<()> {
    if fasta_files.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "No sequence files specified. Use --sequence-files or --sequence-list",
        ));
    }

    // Absolute paths: FastGA runs in the input's directory
    let fasta_files = fasta_files
        .iter()
        .map(|f| std::path::absolute(f).map(|p| p.to_string_lossy().into_owned()))
        .collect::<io::Result<Vec<_>>>()?;

    let config = AlignConfig {
        sparsify: resolve_sparsify(&config.aligner, &config.sparsify)?,
        ..config
    };

    // Create output directory
    std::fs::create_dir_all(output_dir)?;

    let sketch = needs_sketches(&config.sparsify);
    if config.show_progress {
        info!(
            "Loading sequences{}...",
            if sketch {
                " and computing sketches"
            } else {
                ""
            }
        );
    }
    let sequences = load_sequences(
        &fasta_files,
        config.show_progress,
        &config.mash_params,
        sketch,
    )?;

    let n = sequences.len();
    let total_pairs = total_unique_pairs(n);

    // Generate pairs
    if config.show_progress {
        info!(
            "Generating alignment pairs using {}...",
            config.sparsify.description()
        );
    }
    let pairs = generate_pairs(&sequences, &config.sparsify, &config.mash_params);

    if config.show_progress {
        let haps: Vec<String> = sequences.iter().map(|s| haplotype_key(&s.name)).collect();
        let n_haps = haps.iter().collect::<HashSet<_>>().len();
        let hap_pairs: HashSet<(&str, &str)> = pairs
            .iter()
            .filter(|&&(i, j)| haps[i] != haps[j])
            .map(|&(i, j)| {
                let (a, b) = (haps[i].as_str(), haps[j].as_str());
                if a < b {
                    (a, b)
                } else {
                    (b, a)
                }
            })
            .collect();
        let pct = |k: usize, n: usize| {
            if n > 0 {
                100.0 * k as f64 / n as f64
            } else {
                0.0
            }
        };
        let total_hap_pairs = total_unique_pairs(n_haps);
        info!(
            "Selected {} of {} haplotype pairs ({:.1}%), {} of {} contig pairs ({:.1}%)",
            hap_pairs.len(),
            total_hap_pairs,
            pct(hap_pairs.len(), total_hap_pairs),
            pairs.len(),
            total_pairs,
            pct(pairs.len(), total_pairs)
        );
    }

    // Write output based on format
    match config.output_format {
        AlignOutputFormat::JobList => {
            let job_file = format!("{}/align_jobs.txt", output_dir);
            let mut writer = BufWriter::new(File::create(&job_file)?);
            let written = write_job_list(&pairs, &sequences, output_dir, &mut writer, &config)?;
            info!("Wrote {} alignment jobs to {}", written, job_file);
        }
        AlignOutputFormat::Paf | AlignOutputFormat::OneAln => {
            run_alignments(&pairs, &sequences, output_dir, &config)?;
        }
    }

    Ok(())
}

/// Execute a joblist file (one shell command per line, `#`-comments and
/// blank lines skipped) with `jobs`-way parallelism. Each command runs via
/// `bash -c`. Progress — completion count, throughput, and ETA — is logged
/// to stderr every ~2 seconds.
///
/// Returns an error listing failure counts if any individual job exits
/// non-zero; successful jobs still ran and their output files are left in
/// place (failures are reported, not rolled back).
pub fn run_joblist(joblist_path: &Path, jobs: usize) -> io::Result<()> {
    use std::process::Command;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    use std::time::Instant;

    let file = File::open(joblist_path)?;
    let reader = BufReader::new(file);
    let mut commands = Vec::new();
    for line_result in reader.lines() {
        let line = line_result?;
        let t = line.trim();
        if !t.is_empty() && !t.starts_with('#') {
            commands.push(line);
        }
    }

    let total = commands.len();
    if total == 0 {
        info!("Joblist {} is empty", joblist_path.display());
        return Ok(());
    }

    let jobs = jobs.max(1);
    info!(
        "[joblist] running {} jobs from {} with {}-way parallelism",
        total,
        joblist_path.display(),
        jobs,
    );

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build()
        .map_err(|e| io::Error::other(format!("Failed to build joblist pool: {}", e)))?;

    let start = Instant::now();
    let completed = AtomicUsize::new(0);
    let failures: Mutex<Vec<(usize, i32)>> = Mutex::new(Vec::new());
    let last_log = Mutex::new(Instant::now() - std::time::Duration::from_secs(3));

    pool.install(|| {
        commands.par_iter().enumerate().for_each(|(i, cmd)| {
            let status = Command::new("bash").args(["-c", cmd]).status();
            let done = completed.fetch_add(1, Ordering::Relaxed) + 1;

            match status {
                Ok(s) if s.success() => {}
                Ok(s) => {
                    let code = s.code().unwrap_or(-1);
                    failures.lock().unwrap().push((i, code));
                }
                Err(e) => {
                    failures.lock().unwrap().push((i, -1));
                    log::warn!("[joblist] spawn failed for line {}: {}", i + 1, e);
                }
            }

            let should_log = {
                let mut last = last_log.lock().unwrap();
                if last.elapsed().as_secs_f64() >= 2.0 || done == total {
                    *last = Instant::now();
                    true
                } else {
                    false
                }
            };
            if should_log {
                let elapsed = start.elapsed().as_secs_f64();
                let rate = done as f64 / elapsed.max(1e-9);
                let remaining = total.saturating_sub(done);
                let eta = if rate > 0.0 {
                    remaining as f64 / rate
                } else {
                    0.0
                };
                info!(
                    "[joblist] {}/{} ({:.1}%) elapsed={:.0}s rate={:.2} jobs/s eta={}m{:02}s",
                    done,
                    total,
                    (done as f64 / total as f64) * 100.0,
                    elapsed,
                    rate,
                    (eta / 60.0) as u64,
                    (eta % 60.0) as u64,
                );
            }
        });
    });

    let fails = failures.into_inner().unwrap();
    let elapsed = start.elapsed().as_secs_f64();
    if !fails.is_empty() {
        let sample: Vec<String> = fails
            .iter()
            .take(5)
            .map(|(i, code)| format!("line {} exit {}", i + 1, code))
            .collect();
        return Err(io::Error::other(format!(
            "[joblist] {} of {} jobs failed (e.g. {}) after {:.1}s",
            fails.len(),
            total,
            sample.join(", "),
            elapsed,
        )));
    }

    info!(
        "[joblist] completed {} jobs in {:.1}s ({:.2} jobs/s)",
        total,
        elapsed,
        total as f64 / elapsed.max(1e-9),
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    // The haplotype-grouping / sketch-merging / pair-expansion unit tests
    // moved upstream with the helpers themselves (sweepga:
    // knn_graph::{merge_sketches, expand_haplotype_pairs,
    // select_pairs_haplotype_aware*} and pansn::group_indices_by_pansn).

    #[test]
    fn resolve_sparsify_fastga_keeps_all_pairs() {
        use SparsificationStrategy as S;
        assert_eq!(resolve_sparsify("fastga", &S::None).unwrap(), S::None);
        assert_eq!(resolve_sparsify("fastga", &S::Auto).unwrap(), S::None);
        for s in [
            S::Random(0.5),
            S::Connectivity(0.99),
            S::TreeSampling(2, 0, 0.0),
            S::WfmashDensity(None),
        ] {
            let err = resolve_sparsify("fastga", &s).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{s}");
        }
        assert_eq!(resolve_sparsify("wfmash", &S::Auto).unwrap(), S::Auto);
        assert_eq!(
            resolve_sparsify("wfmash", &S::Connectivity(0.99)).unwrap(),
            S::Connectivity(0.99)
        );
    }

    #[test]
    fn test_total_unique_pairs_no_underflow() {
        assert_eq!(total_unique_pairs(0), 0);
        assert_eq!(total_unique_pairs(1), 0);
        assert_eq!(total_unique_pairs(2), 1);
        assert_eq!(total_unique_pairs(5), 10);
    }

    #[test]
    fn test_run_joblist_empty_and_missing_file() {
        let temp = tempfile::TempDir::new().unwrap();
        let joblist = temp.path().join("jobs.txt");
        std::fs::write(&joblist, "# comment only\n\n  # indented comment\n").unwrap();
        assert!(run_joblist(&joblist, 1).is_ok());

        let missing = temp.path().join("does_not_exist.txt");
        assert!(run_joblist(&missing, 1).is_err());
    }
}
