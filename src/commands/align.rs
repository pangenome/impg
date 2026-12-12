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

use sweepga::align_pipeline::AlignFormat;
pub use sweepga::knn_graph::SparsificationStrategy;
use sweepga::library_api::SweepgaAlignConfig;

/// Alignment options of every impg command that aligns: sweepga's `AlnArgs`
/// plus `--min-map-length`, a post-alignment drop threshold.
/// [`AlnOpts::sweepga_config`] is the one place they become alignment
/// settings, so `align`, `graph`, `query`/`partition -o gfa` and the library
/// defaults ([`AlnOpts::default`]) cannot disagree.
#[derive(clap::Parser, Debug, Clone)]
// impg's --num-mappings default depends on the aligner (sweepga's own default is 1:many),
// FastGA uses haplotype seeds, and wfmash runs at -p90
#[command(mut_arg("num_mappings", |a| a.default_value("auto").help(
    "n:m-best mappings kept in query:target dimensions. 1:1 (orthogonal), use ∞/many for \
     unbounded. Default auto: 1:1 with FastGA (haplotype seeds also align repeat copies \
     across chromosomes), many:many with wfmash or given alignments (graph -a). A bounded n:m also sets wfmash -n to the \
     larger side; else wfmash keeps its default -n 1"
)))]
#[command(mut_arg("fastga_haplotype_seeds", |a| a.help(
    "FastGA seeds per target haplotype (FastGA -H), with --fastga-frequency 2 per haplotype \
     unless given. The default with --aligner fastga; --fastga-global-seeds turns it off"
)))]
#[command(mut_arg("map_pct_identity", |a| a.default_value("90")))]
pub struct AlnOpts {
    #[clap(flatten)]
    pub sw: sweepga::AlnArgs,

    /// Drop mappings shorter than this before plane-sweep / scaffold filtering. Accepts k/m/g suffixes.
    #[clap(long = "min-map-length", value_parser = |s: &str| sweepga::parse_metric_number(s.trim()),
           default_value = "0", help_heading = "Basic filtering")]
    pub min_map_length: u64,

    /// FastGA seeds counted over all haplotypes together (no FastGA -H), with --fastga-frequency
    /// = haplotypes x --fastga-frequency-multiplier unless given: impg's FastGA default before
    /// haplotype seeds. A k-mer present once in every haplotype then reaches the cutoff, so a
    /// distant haplotype loses most of its seeds. The old default is this with
    /// `--num-mappings many:many`.
    #[clap(
        long = "fastga-global-seeds",
        conflicts_with = "fastga_haplotype_seeds",
        help_heading = "Alignment options"
    )]
    pub fastga_global_seeds: bool,
}

impl Default for AlnOpts {
    /// The CLI defaults.
    fn default() -> Self {
        <Self as clap::Parser>::parse_from(["impg"])
    }
}

impl AlnOpts {
    /// The alignment settings of these options, after rejecting options the
    /// selected aligner ignores. FastGA's k-mer frequency and wfmash -n are
    /// resolved by sweepga's pipeline from the input sequences.
    pub fn sweepga_config(
        &self,
        num_threads: usize,
        temp_dir: Option<String>,
    ) -> io::Result<SweepgaAlignConfig> {
        let sw = &self.sw;
        let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidInput, msg);
        let fastga = sw.aligner == "fastga";
        if !fastga && (sw.fastga_haplotype_seeds || self.fastga_global_seeds) {
            return Err(invalid(
                "--fastga-haplotype-seeds and --fastga-global-seeds are only supported with --aligner fastga".into(),
            ));
        }
        let haplotype_seeds = fastga && !self.fastga_global_seeds;
        if haplotype_seeds && sw.frequency.is_some_and(|f| f < 2) {
            return Err(invalid(
                "--fastga-frequency must be at least 2 with haplotype seeds (the FastGA default; --fastga-global-seeds turns them off): FastGA -H keeps seeds that occur fewer than this many times per haplotype, so 1 keeps none and writes no alignment".into(),
            ));
        }
        if sw.aligner == "wfmash" && sw.frequency.is_some() {
            return Err(invalid(
                "--fastga-frequency is only supported with --aligner fastga; wfmash uses its own frequency estimation".into(),
            ));
        }
        Ok(SweepgaAlignConfig {
            num_threads,
            kmer_frequency: if haplotype_seeds {
                sw.frequency.or(Some(2))
            } else {
                sw.frequency
            },
            kmer_frequency_multiplier: sw.fastga_frequency_multiplier,
            min_aln_length: sw.block_length.unwrap_or(0),
            no_filter: sw.no_filter,
            num_mappings: match sw.num_mappings.as_str() {
                "auto" if fastga => "1:1".into(),
                "auto" => "many:many".into(),
                n => n.into(),
            },
            scaffold_jump: sw.scaffold_jump,
            scaffold_mass: sw.scaffold_mass,
            scaffold_filter: sw.scaffold_filter.clone(),
            overlap: sw.overlap,
            // "90" is 0.9; ANI presets need alignments
            min_identity: sweepga::parse_identity_value(&sw.min_identity, None)
                .map_err(|e| invalid(format!("--min-aln-identity: {e}")))?,
            scaffold_dist: sw.scaffold_dist,
            min_map_length: self.min_map_length,
            temp_dir,
            sparsify: resolve_sparsify(&sw.aligner, &sw.sparsify)?,
            mash_params: sweepga::knn_graph::MashParams {
                kmer_size: sw.mash_kmer_size,
                sketch_size: sw.mash_sketch_size,
            },
            aligner: sw.aligner.clone(),
            map_pct_identity: sw.map_pct_identity.clone(),
            batch_bytes: sw.batch_bytes.clone(),
            fastga_haplotype_seeds: haplotype_seeds,
        })
    }
}

/// Configuration for alignment command
pub struct AlignConfig {
    /// Aligner, pair selection and filter settings, passed to sweepga unchanged.
    pub sweepga: SweepgaAlignConfig,
    pub output_format: AlignOutputFormat,
    pub show_progress: bool,
}

/// Output format for alignments
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AlignOutputFormat {
    /// PAF, .1aln or TPA, written by sweepga's alignment pipeline
    Alignments(AlignFormat),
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

/// PanSN `SAMPLE#HAPLOTYPE` of a sequence name, or the whole name for non-PanSN names.
fn haplotype_key(name: &str) -> String {
    sweepga::pansn::extract_pansn_key(name, sweepga::pansn::PanSnLevel::Haplotype)
        .unwrap_or_else(|| name.to_string())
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
    match config.sweepga.aligner.as_str() {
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
        threads: config.sweepga.num_threads,
        block_length: config.sweepga.min_aln_length,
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
        sweepga::pansn::fastga_frequency(
            config.sweepga.kmer_frequency,
            config.sweepga.kmer_frequency_multiplier,
            haplotypes
        )
    );
    let hap_seeds = config.sweepga.fastga_haplotype_seeds;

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

        // With -H, a file against itself runs FastGA's self mode (the file given once), as in
        // the PAF path
        let target = if hap_seeds && file_i == file_j {
            String::new()
        } else {
            format!(" {file_j}")
        };
        writeln!(
            writer,
            "FastGA {}{} -T{} -l{} {}{} > {}",
            freq_arg,
            if hap_seeds { " -H" } else { "" },
            config.sweepga.num_threads,
            config.sweepga.min_aln_length,
            file_i,
            target,
            output_path,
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

#[inline]
fn total_unique_pairs(n: usize) -> usize {
    n.saturating_mul(n.saturating_sub(1)) / 2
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

    std::fs::create_dir_all(output_dir)?;

    let format = match config.output_format {
        AlignOutputFormat::JobList => return write_joblist(&fasta_files, output_dir, &config),
        AlignOutputFormat::Alignments(format) => format,
    };
    let output = Path::new(output_dir).join(format!("alignments.{format}"));
    info!(
        "[align] {} file(s), writing {}",
        fasta_files.len(),
        output.display()
    );
    let paths: Vec<std::path::PathBuf> = fasta_files.iter().map(std::path::PathBuf::from).collect();
    let report = sweepga::library_api::align_files(&paths, &config.sweepga, format, &output, None)
        .map_err(|e| {
            io::Error::other(format!(
                "{} alignment failed: {e:#}",
                config.sweepga.aligner
            ))
        })?;
    info!(
        "[align] kept {} of {} {} records, wrote {}",
        report.kept_records,
        report.raw_records,
        report.native,
        output.display()
    );
    Ok(())
}

/// Write the job list of `--format joblist`.
fn write_joblist(fasta_files: &[String], output_dir: &str, config: &AlignConfig) -> io::Result<()> {
    let sparsify = &config.sweepga.sparsify;
    let mash_params = &config.sweepga.mash_params;

    let sketch = sweepga::align_pipeline::needs_sketches(sparsify);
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
    let sequences = load_sequences(fasta_files, config.show_progress, mash_params, sketch)?;

    let n = sequences.len();
    let total_pairs = total_unique_pairs(n);

    // Generate pairs
    if config.show_progress {
        info!(
            "Generating alignment pairs using {}...",
            sparsify.description()
        );
    }
    let pairs = generate_pairs(&sequences, sparsify, mash_params);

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

    let job_file = format!("{}/align_jobs.txt", output_dir);
    let mut writer = BufWriter::new(File::create(&job_file)?);
    let written = write_job_list(&pairs, &sequences, output_dir, &mut writer, config)?;
    info!("Wrote {} alignment jobs to {}", written, job_file);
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
