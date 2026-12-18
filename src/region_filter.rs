//! Region filter of COSIGT: drop excluded ranges, merge by sequence pair, keep rows spanning both region ends.

use crate::impg::AdjustedInterval;
use rustc_hash::FxHashMap;
use std::io::{self, BufRead};
use std::path::Path;

/// BED ranges per sequence, sorted and merged.
#[derive(Debug, Default)]
pub struct ExcludeBed(FxHashMap<String, Vec<(i32, i32)>>);

impl ExcludeBed {
    pub fn load(path: &Path) -> io::Result<Self> {
        let mut map: FxHashMap<String, Vec<(i32, i32)>> = FxHashMap::default();
        for (i, line) in crate::fasta::open_reader(path)?.lines().enumerate() {
            let line = line?;
            if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            let parse = |s: Option<&&str>| s.and_then(|v| v.trim().parse::<i32>().ok());
            match (f.first(), parse(f.get(1)), parse(f.get(2))) {
                (Some(name), Some(s), Some(e)) if s <= e => map.entry(name.to_string()).or_default().push((s, e)),
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{}:{}: expected name, start, end with start <= end", path.display(), i + 1),
                    ))
                }
            }
        }
        for v in map.values_mut() {
            v.sort_unstable();
            let mut merged: Vec<(i32, i32)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            *v = merged;
        }
        Ok(Self(map))
    }

    pub fn len(&self) -> usize {
        self.0.values().map(Vec::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// True if [start, end) shares at least 1 bp with an excluded range.
    pub fn overlaps(&self, name: &str, start: i32, end: i32) -> bool {
        self.0.get(name).is_some_and(|v| {
            let i = v.partition_point(|&(_, e)| e <= start);
            i < v.len() && v[i].0 < end
        })
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
pub struct RegionFilterCounts {
    pub input: usize,
    pub excluded: usize,
    pub merged: usize,
    pub not_spanning: usize,
    pub kept: usize,
}

fn span(i: &coitrees::Interval<u32>) -> (i32, i32) {
    (i.first.min(i.last), i.first.max(i.last))
}

/// Filters `results` (all rows but the input range at index 0) in COSIGT's order: exclude, pair merge, flank span.
pub fn filter_region(
    results: &mut Vec<AdjustedInterval>,
    name_of: impl Fn(u32) -> String,
    target_range: (i32, i32),
    exclude: Option<&ExcludeBed>,
    pair_merge: Option<i32>,
    span_flanks: Option<i32>,
) -> RegionFilterCounts {
    if results.is_empty() {
        return RegionFilterCounts::default();
    }
    let mut rows = results.split_off(1);
    let mut counts = RegionFilterCounts { input: rows.len(), ..Default::default() };
    if let Some(bed) = exclude {
        rows.retain(|(q, _, _)| {
            let (s, e) = span(q);
            !bed.overlaps(&name_of(q.metadata), s, e)
        });
        counts.excluded = counts.input - rows.len();
    }
    if let Some(d) = pair_merge {
        rows.sort_by_key(|(q, _, _)| (name_of(q.metadata), span(q)));
        let before = rows.len();
        let mut merged: Vec<AdjustedInterval> = Vec::with_capacity(before);
        for (q, cigar, t) in rows {
            if let Some((cq, ccigar, ct)) = merged.last_mut() {
                let ((cs, ce), (s, e)) = (span(cq), span(&q));
                if cq.metadata == q.metadata && ct.metadata == t.metadata && s <= ce + d {
                    let (ns, ne) = (cs.min(s), ce.max(e));
                    (cq.first, cq.last) = if cq.first <= cq.last { (ns, ne) } else { (ne, ns) };
                    let (ts, te) = span(ct);
                    (ct.first, ct.last) = (ts.min(t.first.min(t.last)), te.max(t.first.max(t.last)));
                    ccigar.clear(); // a merged row has no single alignment
                    continue;
                }
            }
            merged.push((q, cigar, t));
        }
        counts.merged = before - merged.len();
        rows = merged;
    }
    if let Some(n) = span_flanks {
        let (rs, re) = target_range;
        let before = rows.len();
        rows.retain(|(_, _, t)| {
            let (s, e) = span(t);
            s <= rs && e >= rs + n && s <= re - n && e >= re
        });
        counts.not_spanning = before - rows.len();
    }
    counts.kept = rows.len();
    results.extend(rows);
    counts
}

#[cfg(test)]
mod tests {
    use super::*;
    use coitrees::Interval;

    fn row(q: u32, qs: i32, qe: i32, ts: i32, te: i32) -> AdjustedInterval {
        let iv = |m, first, last| Interval { first, last, metadata: m };
        (iv(q, qs, qe), Vec::new(), iv(9, ts, te))
    }

    #[test]
    fn exclude_then_pair_merge_then_flanks() {
        let bed = ExcludeBed(FxHashMap::from_iter([("q2".to_string(), vec![(500, 600)])]));
        // input range; q1 in two blocks 150 bp apart; q2 hits the excluded range; q3 misses the right flank
        let mut r = vec![row(9, 1000, 2000, 1000, 2000), row(1, 1500, 1000, 1000, 1500), row(1, 1650, 2150, 1500, 2000), row(2, 0, 1000, 1000, 2000), row(3, 0, 900, 1000, 1900)];
        let c = filter_region(&mut r, |id| format!("q{id}"), (1000, 2000), Some(&bed), Some(200), Some(100));
        assert_eq!(c, RegionFilterCounts { input: 4, excluded: 1, merged: 1, not_spanning: 1, kept: 1 });
        assert_eq!((r.len(), r[1].0.first, r[1].0.last, r[1].2.first, r[1].2.last), (2, 2150, 1000, 1000, 2000));
    }
}
