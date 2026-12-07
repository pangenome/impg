//! `impg untangle` end to end: segmentation, scoring, cut point files and
//! output independent of the thread count.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use tempfile::TempDir;

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(PathBuf::from(env!("CARGO_BIN_EXE_impg")))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap_or_else(|e| panic!("failed to run impg {args:?}: {e}"))
}

fn run_ok(dir: &Path, args: &[&str]) -> String {
    let out = run(dir, args);
    assert!(
        out.status.success(),
        "impg {args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

/// A, B and C of 10 kb. A[0,6k) = B[0,6k); A[6k,10k) = B[6k,10k) with 10
/// mismatches; A[2k,8k) = C[2k,8k) on the reverse strand.
fn write_small(dir: &Path) {
    let paf = "\
A\t10000\t0\t6000\t+\tB\t10000\t0\t6000\t6000\t6000\t60\tcg:Z:6000=
A\t10000\t6000\t10000\t+\tB\t10000\t6000\t10000\t3990\t4000\t60\tcg:Z:2000=10X1990=
A\t10000\t2000\t8000\t-\tC\t10000\t2000\t8000\t6000\t6000\t60\tcg:Z:6000=
";
    fs::write(dir.join("small.paf"), paf).unwrap();
}

fn rows(bedpe: &str) -> Vec<&str> {
    let mut lines = bedpe.lines();
    assert_eq!(
        lines.next(),
        Some(impg::commands::untangle::BEDPE_HEADER),
        "BEDPE header"
    );
    lines.collect()
}

#[test]
fn fixed_windows_score_every_target_interval() {
    let tmp = TempDir::new().unwrap();
    write_small(tmp.path());
    let out = run_ok(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "-q",
            "A",
            "-w",
            "5k",
            "-n",
            "0",
        ],
    );
    assert_eq!(
        rows(&out),
        [
            "A\t0\t5000\tB\t0\t5000\t1.000000\t+\t1.000000\t1\t1.000000\t1.000000\t5000",
            "A\t0\t5000\tC\t5000\t8000\t0.600000\t-\t1.000000\t2\t1.000000\t0.600000\t3000",
            // two touching records on B form one interval: 4990 matches / (5000 + 5000 - 4990)
            "A\t5000\t10000\tB\t5000\t10000\t0.996008\t+\t1.000000\t1\t0.998000\t1.000000\t4990",
            "A\t5000\t10000\tC\t2000\t5000\t0.600000\t-\t1.000000\t2\t1.000000\t0.600000\t3000",
        ]
    );

    // -n 1 keeps the best; -j 0.7 drops C
    let best = run_ok(
        tmp.path(),
        &["untangle", "-a", "small.paf", "-q", "A", "-w", "5000"],
    );
    assert_eq!(rows(&best).len(), 2);
    assert!(rows(&best)
        .iter()
        .all(|r| r.split('\t').nth(3) == Some("B")));
    let j = run_ok(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "-q",
            "A",
            "-w",
            "5000",
            "-n",
            "0",
            "-j",
            "0.7",
        ],
    );
    assert_eq!(rows(&j), rows(&best));
    // -l 3500 drops the 3 kb projections on C and the 1 kb piece of the first B record in
    // the second window, so B there is the second record alone: 3990 / (5000 + 4000 - 3990)
    let l = run_ok(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "-q",
            "A",
            "-w",
            "5000",
            "-n",
            "0",
            "-l",
            "3500",
        ],
    );
    assert_eq!(
        rows(&l)[1],
        "A\t5000\t10000\tB\t6000\t10000\t0.796407\t+\t1.000000\t1\t0.997500\t0.800000\t3990"
    );
    assert_eq!(rows(&l).len(), 2);

    // PAF output: matches, longer span, tags
    let paf = run_ok(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "-q",
            "A",
            "-w",
            "5000",
            "-o",
            "paf",
        ],
    );
    assert_eq!(
        paf.lines().next().unwrap(),
        "A\t10000\t0\t5000\t+\tB\t10000\t0\t5000\t5000\t5000\t255\tid:f:100.000000\tjc:f:1.000000\tsc:f:1.000000\tnb:i:1\tcv:f:1.000000"
    );
}

#[test]
fn auto_cut_points_merge_and_round_trip() {
    let tmp = TempDir::new().unwrap();
    write_small(tmp.path());
    let args = |extra: &[&'static str]| {
        let mut a = vec!["untangle", "-a", "small.paf", "-q", "A", "-n", "0"];
        a.extend_from_slice(extra);
        a
    };
    // records on A start or end at 0, 2k, 6k, 8k, 10k
    let out = run_ok(
        tmp.path(),
        &args(&["-w", "auto", "--cut-points-output", "cuts0.tsv"]),
    );
    let segments: Vec<(String, String)> = rows(&out)
        .iter()
        .map(|r| {
            let f: Vec<&str> = r.split('\t').collect();
            (f[1].to_string(), f[2].to_string())
        })
        .collect();
    assert!(segments.contains(&("0".into(), "2000".into())));
    assert!(segments.contains(&("8000".into(), "10000".into())));
    assert_eq!(
        fs::read_to_string(tmp.path().join("cuts0.tsv")).unwrap(),
        "#query.name\tposition\nA\t0\nA\t2000\nA\t6000\nA\t8000\nA\t10000\n"
    );
    // -m 2500: 2k is too close to 0, 8k too close to 6k
    run_ok(
        tmp.path(),
        &args(&[
            "-w",
            "auto",
            "-m",
            "2500",
            "--cut-points-output",
            "cuts.tsv",
        ]),
    );
    assert_eq!(
        fs::read_to_string(tmp.path().join("cuts.tsv")).unwrap(),
        "#query.name\tposition\nA\t0\nA\t6000\nA\t10000\n"
    );
    // only the records to the targets cut: with -r C, 6k is not a cut point
    run_ok(
        tmp.path(),
        &args(&["-w", "auto", "-r", "C", "--cut-points-output", "cuts_c.tsv"]),
    );
    assert_eq!(
        fs::read_to_string(tmp.path().join("cuts_c.tsv")).unwrap(),
        "#query.name\tposition\nA\t0\nA\t2000\nA\t8000\nA\t10000\n"
    );
    // reading the cut points back gives the same segments
    let auto = run_ok(tmp.path(), &args(&["-w", "auto", "-m", "2500"]));
    let again = run_ok(tmp.path(), &args(&["--cut-points-input", "cuts.tsv"]));
    assert_eq!(auto, again);
    // ... also for one target at a time, as in the 2023 workflow
    let one = run_ok(
        tmp.path(),
        &args(&["--cut-points-input", "cuts.tsv", "-r", "C"]),
    );
    assert!(rows(&one).iter().all(|r| r.split('\t').nth(3) == Some("C")));
    assert_eq!(rows(&one).len(), 2);
}

/// Target T of 10 kb and three queries: Q1[0,9900) = T[0,10k) with a 100 bp
/// deletion at Q1 5000 (T 5000-5100); Q2[2k,12k) = T[0,10k) on the reverse
/// strand; Q3[0,3k) = T[3k,6k).
#[test]
fn auto_cut_points_of_a_target_are_projected_onto_every_query() {
    let tmp = TempDir::new().unwrap();
    let paf = "\
Q1\t9900\t0\t9900\t+\tT\t10000\t0\t10000\t9900\t10000\t60\tcg:Z:5000=100D4900=
Q2\t12000\t2000\t12000\t-\tT\t10000\t0\t10000\t10000\t10000\t60\tcg:Z:10000=
Q3\t3000\t0\t3000\t+\tT\t10000\t3000\t6000\t3000\t3000\t60\tcg:Z:3000=
";
    fs::write(tmp.path().join("t.paf"), paf).unwrap();
    fs::write(tmp.path().join("queries.txt"), "Q1\nQ2\nQ3\n").unwrap();
    let out = run_ok(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "t.paf",
            "-Q",
            "queries.txt",
            "-r",
            "T",
            "-w",
            "auto",
            "--cut-points-output",
            "cuts.tsv",
        ],
    );
    // Q3 cuts T at 3k and 6k: Q1 gets them at 3000 and 5900 (after the
    // deletion), Q2 at 12000 - 3000 and 12000 - 6000 (reverse strand)
    assert_eq!(
        fs::read_to_string(tmp.path().join("cuts.tsv")).unwrap(),
        "#query.name\tposition\nQ1\t0\nQ1\t3000\nQ1\t5900\nQ1\t9900\n\
         Q2\t0\nQ2\t2000\nQ2\t6000\nQ2\t9000\nQ2\t12000\nQ3\t0\nQ3\t3000\n"
    );
    // so the homologous segments of the three queries reach the same target interval
    // (Q1: 2900 matches / (2900 + 3000 - 2900) with the 100 bp deletion)
    for (q, s, e, jaccard) in [
        ("Q1", 3000, 5900, "0.966667"),
        ("Q2", 6000, 9000, "1.000000"),
        ("Q3", 0, 3000, "1.000000"),
    ] {
        let row = rows(&out)
            .into_iter()
            .find(|r| r.starts_with(&format!("{q}\t{s}\t{e}\t")))
            .unwrap_or_else(|| panic!("no row for {q}:{s}-{e} in\n{out}"));
        assert_eq!(row.split('\t').nth(4), Some("3000"), "{row}");
        assert_eq!(row.split('\t').nth(5), Some("6000"), "{row}");
        assert_eq!(row.split('\t').nth(6), Some(jaccard), "{row}");
    }
}

/// odgi untangle -G: target ranges in segment and rank order, a range
/// extended while segments continue on the same target and strand.
#[test]
fn gene_order_merges_contiguous_ranges() {
    let tmp = TempDir::new().unwrap();
    write_small(tmp.path());
    let base = ["untangle", "-a", "small.paf", "-w", "5k", "-G"];
    let run_with = |extra: &[&str]| run_ok(tmp.path(), &[&base[..], extra].concat());
    // every interval: B and C alternate, so no range continues the previous one
    assert_eq!(
        run_with(&["-q", "A", "-n", "0"]),
        "A\tB:0-5000,C:5000-8000,B:5000-10000,C:2000-5000\n"
    );
    // best only: A's two segments continue on B; C's reverse ranges do not
    // continue (A 5000-8000 then 2000-5000), as in odgi
    assert_eq!(
        run_with(&[]),
        "A\tB:0-10000\nB\tA:0-10000\nC\tA:5000-8000,A:2000-5000\n"
    );
    // a query without reported intervals still gets its line
    assert_eq!(run_with(&["-q", "C", "-r", "B"]), "C\t\n");
}

/// odgi untangle -g: molecule, gene, query start, query end, strand (1/0).
#[test]
fn gggenes_writes_query_ranges_and_strand() {
    let tmp = TempDir::new().unwrap();
    write_small(tmp.path());
    assert_eq!(
        run_ok(
            tmp.path(),
            &["untangle", "-a", "small.paf", "-w", "5k", "-g"]
        ),
        "molecule\tgene\tstart\tend\tstrand\n\
         A\tB\t0\t10000\t1\nB\tA\t0\t10000\t1\n\
         C\tA\t0\t5000\t0\nC\tA\t5000\t10000\t0\n"
    );
    let out = run(
        tmp.path(),
        &["untangle", "-a", "small.paf", "-w", "5k", "-g", "-G"],
    );
    assert!(!out.status.success(), "-g with -G must fail");
}

/// odgi untangle -s: segments with self.cov above N are skipped (0: off).
#[test]
fn max_self_coverage_skips_repetitive_segments() {
    let tmp = TempDir::new().unwrap();
    // D = E, and D[0,2000) = D[2500,4500)
    let paf = "\
D\t10000\t0\t10000\t+\tE\t10000\t0\t10000\t10000\t10000\t60\tcg:Z:10000=
D\t10000\t0\t2000\t+\tD\t10000\t2500\t4500\t2000\t2000\t60\tcg:Z:2000=
";
    fs::write(tmp.path().join("self.paf"), paf).unwrap();
    let base = [
        "untangle", "-a", "self.paf", "-q", "D", "-r", "E", "-w", "5k",
    ];
    let self_cov = |out: &str| -> Vec<(String, String)> {
        rows(out)
            .iter()
            .map(|r| {
                let f: Vec<&str> = r.split('\t').collect();
                (f[1].to_string(), f[8].to_string())
            })
            .collect()
    };
    let all = run_ok(tmp.path(), &base);
    assert_eq!(
        self_cov(&all),
        [
            ("0".to_string(), "1.400000".to_string()),
            ("5000".to_string(), "1.000000".to_string())
        ]
    );
    // -s 0 is off, -s 1.4 keeps 1.4, -s 1.2 skips the first segment
    assert_eq!(run_ok(tmp.path(), &[&base[..], &["-s", "0"]].concat()), all);
    assert_eq!(
        run_ok(tmp.path(), &[&base[..], &["-s", "1.4"]].concat()),
        all
    );
    assert_eq!(
        self_cov(&run_ok(tmp.path(), &[&base[..], &["-s", "1.2"]].concat())),
        [("5000".to_string(), "1.000000".to_string())]
    );
    let bad = run(tmp.path(), &[&base[..], &["-s=-1"]].concat());
    assert!(!bad.status.success(), "-s -1 must fail");
}

#[test]
fn errors_are_reported() {
    let tmp = TempDir::new().unwrap();
    write_small(tmp.path());
    let out = run(
        tmp.path(),
        &["untangle", "-a", "small.paf", "-q", "Z", "-w", "5k"],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr)
        .contains("query sequence 'Z' is not in the alignments"));

    let out = run(tmp.path(), &["untangle", "-a", "small.paf", "-q", "A"]);
    assert!(!out.status.success(), "a segmentation is required");

    fs::write(tmp.path().join("cuts.tsv"), "B\t5000\n").unwrap();
    let out = run(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "--cut-points-input",
            "cuts.tsv",
        ],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("has no line for 2 of 3 query sequences"));

    fs::write(tmp.path().join("cuts.tsv"), "A\t12000\n").unwrap();
    let out = run(
        tmp.path(),
        &[
            "untangle",
            "-a",
            "small.paf",
            "-q",
            "A",
            "--cut-points-input",
            "cuts.tsv",
        ],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("outside sequence 'A'"));

    let out = run(
        tmp.path(),
        &["untangle", "-a", "small.paf", "-w", "5k", "-j", "1.5"],
    );
    assert!(!out.status.success());
}

/// `small.paf` plus a FASTA of A, B, C and of D, E, F, G, H, I without records.
fn write_small_with_fasta(dir: &Path) {
    write_small(dir);
    let fasta: String = ["A", "B", "C", "D", "E", "F", "G", "H", "I"]
        .iter()
        .map(|n| format!(">{n}\n{}\n", "ACGT".repeat(2500)))
        .collect();
    fs::write(dir.join("small.fa"), fasta).unwrap();
}

#[test]
fn names_without_records_are_skipped_with_one_warning() {
    let tmp = TempDir::new().unwrap();
    write_small_with_fasta(tmp.path());
    fs::write(tmp.path().join("q.txt"), "D\nA\nE\n").unwrap();
    fs::write(tmp.path().join("r.txt"), "D\nE\nF\nB\nG\nH\nI\n").unwrap();
    let base = [
        "untangle",
        "-a",
        "small.paf",
        "--sequence-files",
        "small.fa",
        "-w",
        "5k",
    ];
    let out = run(
        tmp.path(),
        &[&base[..], &["-Q", "q.txt", "-R", "r.txt"]].concat(),
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains("Skipped 2 of 3 query sequences without alignment records: D, E\n"),
        "{stderr}"
    );
    assert!(
        stderr.contains(
            "Skipped 6 of 7 target sequences without alignment records: D, E, F, G, H, ...\n"
        ),
        "{stderr}"
    );
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        run_ok(tmp.path(), &[&base[..], &["-q", "A", "-r", "B"]].concat())
    );
}

#[test]
fn unknown_names_and_all_skipped_queries_are_errors() {
    let tmp = TempDir::new().unwrap();
    write_small_with_fasta(tmp.path());
    let base = [
        "untangle",
        "-a",
        "small.paf",
        "--sequence-files",
        "small.fa",
        "-w",
        "5k",
    ];
    let fails = |extra: &[&str], message: &str| {
        let out = run(tmp.path(), &[&base[..], extra].concat());
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{extra:?} must fail");
        assert!(stderr.contains(message), "{extra:?}: {stderr}");
    };
    // a typo is in neither the alignments nor the sequence files
    fs::write(tmp.path().join("r.txt"), "B\nD\nZ\n").unwrap();
    fails(
        &["-R", "r.txt"],
        "target sequence 'Z' is in neither the alignments nor the sequence files",
    );
    fails(
        &["-q", "Z"],
        "query sequence 'Z' is in neither the alignments nor the sequence files",
    );
    // every query skipped: nothing to do
    fs::write(tmp.path().join("q.txt"), "D\nE\n").unwrap();
    fails(
        &["-Q", "q.txt"],
        "none of the 2 query sequences has an alignment record",
    );
    fails(
        &["-q", "D"],
        "none of the 1 query sequences has an alignment record",
    );
}

/// 24 sequences of 40 kb with 300 pseudo-random records (=, X and I/D ops).
fn write_random(dir: &Path) {
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut next = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n
    };
    let mut paf = String::new();
    for _ in 0..300 {
        let (q, t) = (next(24), next(24));
        if q == t {
            continue;
        }
        let len = 2000 + next(12000) as u32;
        let (qs, ts) = (
            next(u64::from(40000 - len - 10)) as u32,
            next(u64::from(40000 - len - 10)) as u32,
        );
        // both sides consume a + 5 + c + 3 + 3 = len bases
        let a = len / 3;
        let c = len - a - 5 - 3 - 3;
        let cg = format!("{a}=5X3I{c}=3D3=");
        let strand = if next(2) == 0 { '+' } else { '-' };
        paf += &format!(
            "s{q}\t40000\t{qs}\t{}\t{strand}\ts{t}\t40000\t{ts}\t{}\t{}\t{len}\t60\tcg:Z:{cg}\n",
            qs + len,
            ts + len,
            len - 5
        );
    }
    fs::write(dir.join("random.paf"), paf).unwrap();
}

#[test]
fn output_does_not_depend_on_threads() {
    let tmp = TempDir::new().unwrap();
    write_random(tmp.path());
    for (mode, extra) in [
        ("w1k", vec!["-w", "1k", "-n", "0"]),
        (
            "auto",
            vec!["-w", "auto", "-m", "500", "-n", "3", "-o", "paf"],
        ),
        ("gene order", vec!["-w", "1k", "-n", "2", "-G"]),
        (
            "gggenes",
            vec!["-w", "auto", "-m", "500", "-n", "2", "-g", "-s", "1.5"],
        ),
    ] {
        let outs: Vec<String> = ["1", "8"]
            .iter()
            .map(|t| {
                let mut a = vec!["untangle", "-a", "random.paf", "-t", t];
                a.extend_from_slice(&extra);
                run_ok(tmp.path(), &a)
            })
            .collect();
        // -G writes one line per query (24), the others one line per target range
        assert!(
            outs[0].lines().count() >= 24 && outs[0].len() > 10_000,
            "{mode}: too little output to test"
        );
        assert_eq!(outs[0], outs[1], "{mode}: -t 1 and -t 8 differ");
    }
}
