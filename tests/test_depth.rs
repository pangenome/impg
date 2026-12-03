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
        &["--merge-tolerance", "0"],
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
