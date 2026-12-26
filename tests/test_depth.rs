//! `impg depth` reports every base of the pangenome in exactly one row, and the
//! output does not depend on the number of threads.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;
use tempfile::TempDir;

const SEQ_LEN: i64 = 1000;

/// A aligns to B, C (forward) and D (reverse) over its whole length, and B to
/// C over its first half: A, B and C all have a high alignment degree.
fn write_star(dir: &Path) {
    let paf = [
        "B#1#c\t1000\t0\t1000\t+\tA#1#c\t1000\t0\t1000\t1000\t1000\t60\tcg:Z:1000=",
        "C#1#c\t1000\t0\t1000\t+\tA#1#c\t1000\t0\t1000\t1000\t1000\t60\tcg:Z:1000=",
        "D#1#c\t1000\t0\t1000\t-\tA#1#c\t1000\t0\t1000\t1000\t1000\t60\tcg:Z:1000=",
        "C#1#c\t1000\t0\t500\t+\tB#1#c\t1000\t0\t500\t500\t500\t60\tcg:Z:500=",
    ];
    fs::write(dir.join("star.paf"), paf.join("\n") + "\n").unwrap();
}

fn depth(dir: &Path, args: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_impg"))
        .current_dir(dir)
        .args(["depth", "-a", "star.paf"])
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "impg depth {args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

/// Ranges of every `name:start-end` cell of a depth TSV, per sequence.
fn cells(tsv: &str) -> BTreeMap<String, Vec<(i64, i64)>> {
    let mut cells: BTreeMap<String, Vec<(i64, i64)>> = BTreeMap::new();
    for line in tsv.lines().filter(|line| !line.starts_with('#')) {
        for cell in line.split('\t').skip(3).filter(|&cell| cell != "NA") {
            let (name, range) = cell.rsplit_once(':').unwrap();
            let (start, end) = range.split_once('-').unwrap();
            cells
                .entry(name.to_string())
                .or_default()
                .push((start.parse().unwrap(), end.parse().unwrap()));
        }
    }
    cells
}

#[test]
fn every_base_is_reported_once_whatever_the_thread_count() {
    let dir = TempDir::new().unwrap();
    write_star(dir.path());
    for args in [
        &[][..],
        &["--ref", "B"],
        &["-x"],
        &["--merge-tolerance", "0.05"],
    ] {
        let one_thread = depth(dir.path(), &[&["-t", "1"], args].concat());
        for threads in ["2", "4"] {
            assert_eq!(
                one_thread,
                depth(dir.path(), &[&["-t", threads], args].concat()),
                "{args:?}: output with {threads} threads differs from 1 thread"
            );
        }
        let cells = cells(&one_thread);
        assert_eq!(cells.len(), 4, "{args:?}: {one_thread}");
        for (name, mut ranges) in cells {
            ranges.sort();
            // Sorted ranges that tile [0, SEQ_LEN): no base twice, none missing
            let mut pos = 0;
            for (start, end) in ranges {
                assert_eq!(start, pos, "{args:?}: {name} gap or overlap at {pos}");
                pos = end;
            }
            assert_eq!(pos, SEQ_LEN, "{args:?}: {name} not covered to its end");
        }
    }
}

#[test]
fn stats_count_each_pangenome_base_once() {
    let dir = TempDir::new().unwrap();
    write_star(dir.path());
    let summary = depth(dir.path(), &["-t", "4", "--stats", "-O", "s"]);
    assert!(summary.contains("Total pangenome bases: 4000"), "{summary}");
    assert!(summary.contains("Total anchor bases: 1000"), "{summary}");
}

/// Region mode prints, for every sample, ranges on the sequence it names:
/// here through a reverse-strand alignment, queried from both of its sides,
/// with a bidirectional and a unidirectional index.
#[test]
fn region_ranges_are_on_the_named_sequence() {
    let dir = TempDir::new().unwrap();
    // Q 100-600 aligns to T 1000-1500 on the reverse strand: Q 100 <-> T 1500
    fs::write(
        dir.path().join("rev.paf"),
        "Q#1#c\t1000\t100\t600\t-\tT#1#c\t2000\t1000\t1500\t500\t500\t60\tcg:Z:500=\n",
    )
    .unwrap();
    for direction in [&[][..], &["--unidirectional"]] {
        for (region, expected) in [
            (
                "Q#1#c:200-300",
                "Q#1#c\t200\t300\t2\tQ#1#c:200-300\tT#1#c:1300-1400",
            ),
            (
                "T#1#c:1300-1400",
                "T#1#c\t1300\t1400\t2\tQ#1#c:200-300\tT#1#c:1300-1400",
            ),
        ] {
            let output = Command::new(env!("CARGO_BIN_EXE_impg"))
                .current_dir(dir.path())
                .args([
                    "depth",
                    "-a",
                    "rev.paf",
                    "-t",
                    "1",
                    "-r",
                    region,
                    "--force-reindex",
                ])
                .args(direction)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let stdout = String::from_utf8(output.stdout).unwrap();
            let rows: Vec<&str> = stdout.lines().skip(1).collect();
            assert_eq!(rows, [expected], "{region} {direction:?}");
        }
    }
}

/// Global mode with --window-size: each window's sample ranges are the
/// ranges aligned to the window, also through a reverse-strand alignment.
#[test]
fn windowed_ranges_follow_the_alignment_strand() {
    let dir = TempDir::new().unwrap();
    // B 100-1100 aligns to A 0-1000 on the reverse strand: B b <-> A 1100 - b
    fs::write(
        dir.path().join("star.paf"),
        "B#1#c\t1200\t100\t1100\t-\tA#1#c\t1000\t0\t1000\t1000\t1000\t60\tcg:Z:1000=\n",
    )
    .unwrap();
    for merge in ["0", "0.05"] {
        let tsv = depth(
            dir.path(),
            &[
                "-t",
                "1",
                "--window-size",
                "300",
                "--merge-tolerance",
                merge,
            ],
        );
        let mut paired = 0;
        for line in tsv.lines().skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let range = |cell: &str| {
                let (_, range) = cell.rsplit_once(':').unwrap();
                let (start, end) = range.split_once('-').unwrap();
                (start.parse::<i64>().unwrap(), end.parse::<i64>().unwrap())
            };
            if let ["NA", _] | [_, "NA"] = fields[3..] {
                continue;
            }
            let ((a_start, a_end), (b_start, b_end)) = (range(fields[3]), range(fields[4]));
            assert_eq!(
                (a_start, a_end),
                (1100 - b_end, 1100 - b_start),
                "merge {merge}: {line}"
            );
            paired += 1;
        }
        // B anchors (it is longer): windows 100-300, 300-600, 600-900, 900-1100
        let expected = if merge == "0" { 4 } else { 1 };
        assert_eq!(paired, expected, "merge {merge}: {tsv}");
    }
}
