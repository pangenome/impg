//! Score of diploid genotypes on read pairs: which pair of haplotypes explains every read pair, and should have given
//! as many read pairs as there are.
//!
//! 1. Every read is placed on every haplotype, with a cost in nats for mismatches, gaps and clipped ends.
//! 2. The fit S(h) of a read pair to haplotype h sums e^-(cost above the best) over the places of the two mates that
//!    face each other. The fits are divided by the best haplotype's.
//! 3. Read pairs that fit the same haplotypes form a group. Virtual pairs, cut from the haplotypes, say how many pairs
//!    of the group each haplotype should give.
//! 4. SCORE(i, j) = sum over the pairs of ln(background + S(i) + S(j)) - KAPPA * the pairs that i and j should give,
//!    with each group weighted 1 / (1 + PHI * its pairs).
//! 5. The genotypes are ranked by their expected closeness to the true one, under the probabilities e^SCORE.

use log::{info, warn};
use rayon::prelude::*;
use rust_htslib::bam::record::{Aux, Cigar, CigarString};
use rust_htslib::bam::{self, Read as _, Record};
use rustc_hash::{FxHashMap, FxHashSet};
use std::io;

const MISMATCH: f64 = 2.0;
const GAP_OPEN: f64 = 4.0;
const GAP_BASE: f64 = 0.4;
/// ln of the fit of a mate that has no place, and of two mates that do not face each other
const BROKEN: f64 = -4.0;
/// Outer distance of two mates that face each other
const DISTANCE: std::ops::RangeInclusive<i64> = 100..=1000;
/// Bases between two virtual pairs
const STEP: usize = 30;
/// Fits are stored as whole steps of ln S above LEAST
const LEAST: f64 = -9.0;
const LN_STEP: f64 = 0.05;
/// Background of a read pair of cost c: ETA * e^(ALPHA * c)
const ETA: f64 = 0.01;
const ALPHA: f64 = 0.15;
const MAX_COST: f64 = 25.5;
const KAPPA: f64 = 0.75;
const PHI: f64 = 0.2;
/// Least fit of the haplotypes that name the group of a read pair
const HOLD: f64 = 0.3;
/// Closeness of two haplotypes: e^(-CLOSE * share of different bases)
const CLOSE: f64 = 1000.0;
/// Genotypes that take part in the expected closeness: the best ones, down to this probability relative to the best
const MAX_GENOTYPES: usize = 400;
const MIN_PROBABILITY: f64 = 1e-4;
/// Read pairs in memory at a time
const BATCH: usize = 1000;

fn node(step: i64) -> u32 {
    step.unsigned_abs() as u32
}

/// Outer distance of two mates that face each other.
fn facing(a: &Place, b: &Place) -> Option<i64> {
    let distance = if a.forward { b.end - a.start } else { a.end - b.start };
    (a.hap == b.hap && a.forward != b.forward && DISTANCE.contains(&distance)).then_some(distance)
}

/// The haplotypes as walks over the graph nodes.
pub struct Haplotypes {
    names: Vec<String>,
    walks: Vec<Vec<i64>>,
    /// Start of every step, then the length
    offsets: Vec<Vec<i64>>,
    /// Steps of every node: haplotype, index in its walk
    steps: FxHashMap<u32, Vec<(usize, usize)>>,
}

/// The whole read on a haplotype, from `start` to `end`, which can lie outside it.
struct Place {
    hap: usize,
    start: i64,
    end: i64,
    forward: bool,
    cost: f64,
}

/// The places of the two mates.
type Places = [Vec<Place>; 2];

/// One alignment: read bases `qs..qe` of `len`, in the direction of the read, on the bases `start..end` of a haplotype.
struct Alignment {
    hap: usize,
    start: i64,
    end: i64,
    forward: bool,
    len: i64,
    qs: i64,
    qe: i64,
    edits: i64,
}

/// What the scores need of a read pair.
struct PairFit {
    row: Vec<u8>,
    lengths: Vec<i64>,
    distance: Option<i64>,
    bases: Vec<(u32, f64)>,
}

/// The read pairs of a sample.
#[derive(Default)]
pub struct Sample {
    /// Number of read pairs of every distinct fit: a code per haplotype, then the cost of the pair in tenths
    fits: FxHashMap<Vec<u8>, f64>,
    pub pairs: usize,
    /// Bases of the reads on every node, each alignment divided by the number of those of the same read interval
    pub bases: FxHashMap<u32, f64>,
    /// Most common length of the reads
    pub read_len: i64,
    /// Median outer distance of two mates that face each other
    pub distance: Option<i64>,
}

/// A genotype with its expected share of right haplotypes and its SCORE.
pub struct RankedPair {
    pub haplotypes: [usize; 2],
    pub right: f64,
    pub score: f64,
}

impl Haplotypes {
    /// `walks`: name and signed nodes of each haplotype.
    pub fn new(walks: Vec<(String, Vec<i64>)>, node_len: impl Fn(u32) -> i64) -> Self {
        let mut h = Haplotypes { names: Vec::new(), walks: Vec::new(), offsets: Vec::new(), steps: FxHashMap::default() };
        for (hap, (name, walk)) in walks.into_iter().enumerate() {
            let mut offsets = vec![0];
            for (i, &step) in walk.iter().enumerate() {
                offsets.push(offsets[i] + node_len(node(step)));
                h.steps.entry(node(step)).or_default().push((hap, i));
            }
            h.names.push(name);
            h.walks.push(walk);
            h.offsets.push(offsets);
        }
        h
    }

    fn len(&self, hap: usize) -> i64 {
        self.offsets[hap][self.walks[hap].len()]
    }

    /// Steps of a haplotype that `start..end` touches.
    fn span(&self, hap: usize, start: i64, end: i64) -> std::ops::Range<usize> {
        let offsets = &self.offsets[hap];
        offsets.partition_point(|&o| o <= start) - 1..offsets.partition_point(|&o| o < end)
    }

    /// Every place of the bases `start..end` of a haplotype on the haplotypes, itself included: haplotype, start, same strand.
    fn occurrences(&self, hap: usize, start: i64, end: i64) -> Vec<(usize, i64, bool)> {
        let span = self.span(hap, start, end);
        let walk = &self.walks[hap][span.clone()];
        let (skip, bases) = (start - self.offsets[hap][span.start], end - start);
        let mut found = Vec::new();
        for &(other, i) in &self.steps[&node(walk[0])] {
            let (w, offsets) = (&self.walks[other], &self.offsets[other]);
            if w[i] == walk[0] {
                if w[i..].starts_with(walk) {
                    found.push((other, offsets[i] + skip, true));
                }
            } else if i + 1 >= walk.len() && walk.iter().zip(w[..=i].iter().rev()).all(|(a, b)| *a == -b) {
                found.push((other, offsets[i + 1] - skip - bases, false));
            }
        }
        found
    }

    /// Adds the places of an alignment to those of a read, and calls `seen` for each occurrence of its path.
    fn place(&self, places: &mut Vec<Place>, a: &Alignment, mut seen: impl FnMut(usize, i64, bool)) {
        let gap = ((a.end - a.start) - (a.qe - a.qs)).abs().min(a.edits);
        let open = |bases: i64| if bases > 0 { GAP_OPEN + GAP_BASE * bases as f64 } else { 0.0 };
        let cost = MISMATCH * (a.edits - gap) as f64 + open(gap);
        let mut by_hap = vec![Vec::new(); self.walks.len()];
        places.iter().enumerate().for_each(|(i, p)| by_hap[p.hap].push(i));
        for (hap, start, same) in self.occurrences(a.hap, a.start, a.end) {
            seen(hap, start, same);
            let (forward, end) = (a.forward == same, start + a.end - a.start);
            let (left, right) = if forward { (a.qs, a.len - a.qe) } else { (a.len - a.qe, a.qs) };
            // An end of the read beyond the haplotype costs nothing
            let cost = cost + open(left.min(start)) + open(right.min(self.len(hap) - end));
            let p = Place { hap, start: start - left, end: end + right, forward, cost };
            // Two alignments that differ by a small gap give the same place
            match by_hap[hap].iter().find(|&&i| places[i].forward == forward && (places[i].start - p.start).abs() <= 2) {
                Some(&i) => places[i].cost = places[i].cost.min(cost),
                None => {
                    by_hap[hap].push(places.len());
                    places.push(p);
                }
            }
        }
    }

    /// The fit of a read pair to every haplotype, and the outer distance of its best places.
    fn fit(&self, places: &Places) -> (Vec<u8>, Option<i64>) {
        let n = self.walks.len();
        let least = BROKEN.exp();
        let best = places.each_ref().map(|m| m.iter().map(|p| p.cost).fold(f64::INFINITY, f64::min));
        let mut fit = vec![0.0f64; n];
        let mut top = 1.0;
        let mut distance = None;
        if best.iter().all(|b| b.is_finite()) {
            let mut alone = [vec![least; n], vec![least; n]];
            for m in 0..2 {
                for p in &places[m] {
                    alone[m][p.hap] = alone[m][p.hap].max((best[m] - p.cost).exp());
                }
            }
            let mut second: Vec<Vec<&Place>> = vec![Vec::new(); n];
            places[1].iter().for_each(|b| second[b.hap].push(b));
            top = 0.0f64;
            for a in &places[0] {
                for b in &second[a.hap] {
                    if let Some(d) = facing(a, b) {
                        let f = (best[0] - a.cost + best[1] - b.cost).exp();
                        fit[a.hap] += f;
                        top = top.max(f);
                        if f == 1.0 {
                            distance.get_or_insert(d);
                        }
                    }
                }
            }
            for h in 0..n {
                let broken = least * alone[0][h] * alone[1][h];
                fit[h] = fit[h].max(broken);
                top = top.max(broken);
            }
        } else {
            for m in 0..2 {
                places[m].iter().for_each(|p| fit[p.hap] += (best[m] - p.cost).exp());
            }
            fit.iter_mut().for_each(|f| *f = f.max(least));
        }
        let cost: f64 = best.iter().filter(|b| b.is_finite()).sum();
        let mut row: Vec<u8> = fit.iter().map(|f| (((f / top).ln() - LEAST) / LN_STEP).round().clamp(0.0, 255.0) as u8).collect();
        row.push((cost.min(MAX_COST) * 10.0).round() as u8);
        (row, distance)
    }

    /// Error-free read pairs from every STEP-th base of the haplotypes, also those with one mate outside: the distinct
    /// fits, and per haplotype the bases where a pair with this fit can start. Single reads without a distance.
    fn virtual_pairs(&self, read_len: i64, distance: Option<i64>) -> (Vec<Vec<u8>>, Vec<FxHashMap<usize, f64>>) {
        // Per mate: steps, and offset in the first one
        type Key = Vec<Option<(Vec<i64>, i64)>>;
        let mates: Vec<i64> = std::iter::once(0).chain(distance.map(|d| d - read_len)).collect();
        let inside = |hap: usize, start: i64| start >= 0 && start + read_len <= self.len(hap);
        let mut ids: FxHashMap<Key, usize> = FxHashMap::default();
        let mut distinct: Vec<(usize, i64)> = Vec::new();
        let mut bases: Vec<FxHashMap<usize, f64>> = vec![FxHashMap::default(); self.walks.len()];
        for (hap, bases) in bases.iter_mut().enumerate() {
            let shift = distance.map_or(0, |d| d - read_len);
            for start in ((-shift).min(0)..=self.len(hap) - read_len - shift.min(0)).step_by(STEP) {
                let steps = |s: i64| {
                    let span = self.span(hap, s, s + read_len);
                    (self.walks[hap][span.clone()].to_vec(), s - self.offsets[hap][span.start])
                };
                let key: Key = mates.iter().map(|m| inside(hap, start + m).then(|| steps(start + m))).collect();
                if key.iter().any(Option::is_some) {
                    let id = *ids.entry(key).or_insert(distinct.len());
                    if id == distinct.len() {
                        distinct.push((hap, start));
                    }
                    *bases.entry(id).or_insert(0.0) += STEP as f64;
                }
            }
        }
        let rows = distinct.par_iter().map(|&(hap, start)| {
            let mut places = Places::default();
            for (m, s) in mates.iter().map(|m| start + m).enumerate().filter(|&(_, s)| inside(hap, s)) {
                let a = Alignment { hap, start: s, end: s + read_len, forward: m == 0, len: read_len, qs: 0, qe: read_len, edits: 0 };
                self.place(&mut places[m], &a, |_, _, _| ());
            }
            self.fit(&places).0
        });
        (rows.collect(), bases)
    }

    /// The alignments of a record: itself, and its XA hits with at most as many edits.
    fn hits(&self, record: &Record, targets: &[usize], by_name: &FxHashMap<&[u8], usize>) -> Result<Vec<Alignment>, String> {
        let edits = match record.aux(b"NM") {
            Ok(Aux::I8(n)) => n as i64,
            Ok(Aux::U8(n)) => n as i64,
            Ok(Aux::I16(n)) => n as i64,
            Ok(Aux::U16(n)) => n as i64,
            Ok(Aux::I32(n)) => n as i64,
            Ok(Aux::U32(n)) => n as i64,
            other => return Err(format!("the NM tag holds no number: {other:?}")),
        };
        let mut hits = vec![alignment(targets[record.tid() as usize], record.pos(), !record.is_reverse(), &record.cigar(), edits)];
        match record.aux(b"XA") {
            Ok(Aux::String(xa)) => {
                for hit in xa.split_terminator(';') {
                    let bad = |what: &str| format!("XA hit '{hit}': {what}");
                    // Names can hold commas
                    let f: Vec<&str> = hit.rsplitn(4, ',').collect();
                    let [nm, cigar, pos, name] = f[..] else { return Err(bad("not NAME,POS,CIGAR,NM")) };
                    let nm: i64 = nm.parse().map_err(|_| bad("NM"))?;
                    if nm <= edits {
                        let hap = *by_name.get(name.as_bytes()).ok_or_else(|| bad("the sequence is not a path of the graph"))?;
                        let at: i64 = pos.parse().map_err(|_| bad("position"))?;
                        let cigar = CigarString::try_from(cigar).map_err(|_| bad("CIGAR"))?;
                        hits.push(alignment(hap, at.abs() - 1, !pos.starts_with('-'), &cigar, nm));
                    }
                }
                hits[1..].sort_by_key(|a| a.edits);
            }
            Err(rust_htslib::errors::Error::BamAuxTagNotFound) => {}
            other => return Err(format!("the XA tag is no text: {other:?}")),
        }
        match hits.iter().find(|a| a.start < 0 || a.end > self.len(a.hap) || a.end <= a.start) {
            Some(a) => Err(format!("alignment {}-{} outside of {}, {} bp", a.start, a.end, self.names[a.hap], self.len(a.hap))),
            None => Ok(hits),
        }
    }

    /// Fit, distance and bases on the nodes of the records of one read pair.
    fn read_pair(&self, records: Vec<(usize, Vec<Alignment>)>) -> PairFit {
        let mut places = Places::default();
        // Distinct alignments with their number, and the number of all those of a read interval
        let mut distinct: Vec<(usize, Alignment, f64)> = Vec::new();
        let mut per_interval: FxHashMap<(usize, i64, i64), f64> = FxHashMap::default();
        let lengths = records.iter().map(|(_, hits)| hits[0].len).collect();
        for (mate, hits) in records {
            // Hits on the same steps of the graph are one alignment
            let mut known: FxHashMap<(usize, i64, i64, bool, i64, i64, i64), usize> = FxHashMap::default();
            for a in hits {
                *per_interval.entry((mate, a.qs, a.qe)).or_insert(0.0) += 1.0;
                if let Some(&i) = known.get(&(a.hap, a.start, a.end, a.forward, a.qs, a.qe, a.edits)) {
                    distinct[i].2 += 1.0;
                    continue;
                }
                self.place(&mut places[mate], &a, |hap, start, same| {
                    known.insert((hap, start, start + a.end - a.start, a.forward == same, a.qs, a.qe, a.edits), distinct.len());
                });
                distinct.push((mate, a, 1.0));
            }
        }
        let mut bases = Vec::new();
        for (mate, a, n) in &distinct {
            let share = n / per_interval[&(*mate, a.qs, a.qe)];
            for i in self.span(a.hap, a.start, a.end) {
                let covered = self.offsets[a.hap][i + 1].min(a.end) - self.offsets[a.hap][i].max(a.start);
                bases.push((node(self.walks[a.hap][i]), covered as f64 * share));
            }
        }
        let (row, distance) = self.fit(&places);
        PairFit { row, lengths, distance, bases }
    }

    /// Reads the alignments of the sample to the haplotypes (SAM, BAM or CRAM, the records of a pair together).
    pub fn read_alignments(&self, path: &str) -> io::Result<Sample> {
        let err = |e: &dyn std::fmt::Display| io::Error::new(io::ErrorKind::InvalidData, format!("{path}: {e}"));
        let reader = if path == "-" { bam::Reader::from_stdin() } else { bam::Reader::from_path(path) };
        let mut reader = reader.map_err(|e| err(&e))?;
        let by_name: FxHashMap<&[u8], usize> = self.names.iter().enumerate().map(|(i, n)| (n.as_bytes(), i)).collect();
        let hap_of = |name: &[u8]| by_name.get(name).copied().ok_or_else(|| err(&format!("'{}' is not a path of the graph", String::from_utf8_lossy(name))));
        let targets = reader.header().target_names().into_iter().map(hap_of).collect::<io::Result<Vec<usize>>>()?;
        let mut sample = Sample::default();
        let (mut lengths, mut distances) = (FxHashMap::<i64, u64>::default(), Vec::new());
        let (mut used, mut unmapped, mut secondary, mut again) = (0u64, 0u64, 0u64, 0u64);
        let mut names: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut batch: Vec<Vec<Record>> = Vec::new();
        let mut add = |batch: &mut Vec<Vec<Record>>| -> io::Result<()> {
            let fit = |records: Vec<Record>| {
                let hits = |r: &Record| {
                    let hits = self.hits(r, &targets, &by_name).map_err(|e| err(&format!("{}: {e}", String::from_utf8_lossy(r.qname()))))?;
                    Ok((usize::from(r.is_last_in_template()), hits))
                };
                Ok(self.read_pair(records.iter().map(hits).collect::<io::Result<Vec<_>>>()?))
            };
            for p in std::mem::take(batch).into_par_iter().map(fit).collect::<io::Result<Vec<PairFit>>>()? {
                sample.pairs += 1;
                *sample.fits.entry(p.row).or_insert(0.0) += 1.0;
                p.lengths.into_iter().for_each(|l| *lengths.entry(l).or_insert(0) += 1);
                p.bases.into_iter().for_each(|(node, b)| *sample.bases.entry(node).or_insert(0.0) += b);
                distances.extend(p.distance);
            }
            Ok(())
        };
        for record in reader.records() {
            let record = record.map_err(|e| err(&e))?;
            if record.is_unmapped() || record.is_secondary() {
                *(if record.is_unmapped() { &mut unmapped } else { &mut secondary }) += 1;
                continue;
            }
            match batch.last_mut() {
                Some(pair) if pair[0].qname() == record.qname() => pair.push(record),
                // Recruited reads can hold one mate of a pair a second time, alone
                _ if names.contains(record.qname()) && !record.is_paired() => {
                    again += 1;
                    continue;
                }
                _ => {
                    if !names.insert(record.qname().to_vec()) {
                        return Err(err(&format!("the records of {} are not together, sort them by name", String::from_utf8_lossy(record.qname()))));
                    }
                    if batch.len() == BATCH {
                        add(&mut batch)?;
                    }
                    batch.push(vec![record]);
                }
            }
            used += 1;
        }
        add(&mut batch)?;
        distances.sort_unstable();
        sample.read_len = lengths.iter().max_by_key(|(&len, &n)| (n, len)).map_or(0, |(&len, _)| len);
        sample.distance = distances.get(distances.len() / 2).copied();
        info!(
            "{path}: {used} records of {} read pairs (skipped: {unmapped} unmapped records, {secondary} secondary ones, {again} of a read that comes again), {} with mates that face each other, median outer distance {:?}, read length {}, {} distinct fits",
            sample.pairs, distances.len(), sample.distance, sample.read_len, sample.fits.len()
        );
        if sample.pairs > 0 && sample.distance.is_none() {
            warn!("{path}: no two mates face each other at {DISTANCE:?} bases, the expected numbers are those of single reads");
        }
        Ok(sample)
    }

    /// Bases of every node on every haplotype.
    fn node_bases(&self) -> Vec<FxHashMap<u32, i64>> {
        let bases = |(walk, offsets): (&Vec<i64>, &Vec<i64>)| {
            let mut n = FxHashMap::default();
            for (&step, o) in walk.iter().zip(offsets.windows(2)) {
                *n.entry(node(step)).or_insert(0) += o[1] - o[0];
            }
            n
        };
        self.walks.iter().zip(&self.offsets).map(bases).collect()
    }

    /// Ranks the pairs of haplotypes, the first is the call, equal ones by `tie`. None when the reads give no depth.
    /// `masked` nodes do not count for the depth.
    pub fn rank(&self, sample: &Sample, masked: &FxHashSet<u32>, tie: impl Fn([usize; 2]) -> usize) -> Option<Vec<RankedPair>> {
        let n = self.walks.len();
        let node_bases = self.node_bases();
        let all_bases: f64 = sample.bases.values().sum();

        // Depth on the nodes that every haplotype has once, and from it the read pairs per base of one haplotype
        let once = |node: &u32| self.steps[node].len() == n && node_bases.iter().all(|h| h.contains_key(node));
        let once: Vec<u32> = node_bases[0].keys().copied().filter(once).collect();
        let unmasked: Vec<u32> = once.iter().copied().filter(|node| !masked.contains(node)).collect();
        let core = if unmasked.is_empty() { once } else { unmasked };
        let core_len: i64 = core.iter().map(|node| node_bases[0][node]).sum();
        let lengths: Vec<f64> = (0..n).map(|h| self.len(h) as f64).collect();
        let depth = if core.is_empty() {
            all_bases / (lengths.iter().sum::<f64>() / n as f64)
        } else {
            core.iter().filter_map(|node| sample.bases.get(node)).sum::<f64>() / core_len as f64
        };
        if depth == 0.0 {
            return None;
        }
        let per_base = depth / 2.0 * sample.pairs as f64 / all_bases;
        info!("depth {depth:.3} on {} nodes ({core_len} bp) that every haplotype has once, {per_base:.6} read pairs per base of a haplotype", core.len());

        // Groups: read pairs, and bases of each haplotype where one can start
        let value: Vec<f64> = (0..256).map(|code| if code == 0 { 0.0 } else { (LEAST + LN_STEP * code as f64).exp() }).collect();
        let group = |row: &[u8]| -> Vec<bool> { row[..n].iter().map(|&code| value[code as usize] >= HOLD).collect() };
        let mut groups: FxHashMap<Vec<bool>, (f64, Vec<f64>)> = FxHashMap::default();
        for (row, &pairs) in &sample.fits {
            groups.entry(group(row)).or_insert_with(|| (0.0, vec![0.0; n])).0 += pairs;
        }
        let (virtual_rows, virtual_bases) = self.virtual_pairs(sample.read_len, sample.distance);
        let mut rest = lengths;
        for (h, bases) in virtual_bases.iter().enumerate() {
            for (&id, &b) in bases {
                groups.entry(group(&virtual_rows[id])).or_insert_with(|| (0.0, vec![0.0; n])).1[h] += b;
                rest[h] -= b;
            }
        }
        // What the steps of the virtual pairs leave over
        let least = rest.iter().copied().fold(f64::INFINITY, f64::min);
        let none = groups.entry(vec![false; n]).or_insert_with(|| (0.0, vec![0.0; n]));
        none.1.iter_mut().zip(&rest).for_each(|(e, r)| *e += r - least);
        info!("{} distinct virtual pairs, {} groups", virtual_rows.len(), groups.len());
        let weight = |pairs: f64| 1.0 / (1.0 + PHI * pairs);
        let mut expected = vec![0.0; n];
        for (pairs, bases) in groups.values() {
            expected.iter_mut().zip(bases).for_each(|(e, b)| *e += weight(*pairs) * b * per_base);
        }

        // SCORE of every pair, ln(background + S(i) + S(j)) from a table
        let logs: Vec<Vec<f32>> = (0..=MAX_COST as usize)
            .into_par_iter()
            .map(|cost| {
                let background = ETA * (ALPHA * cost as f64).exp();
                value.iter().flat_map(|a| value.iter().map(move |b| (background + a + b).ln() as f32)).collect()
            })
            .collect();
        let rows: Vec<(&[u8], f64)> = sample.fits.iter().map(|(row, &pairs)| (row.as_slice(), pairs * weight(groups[&group(row)].0))).collect();
        let expected = &expected;
        let mut genotypes: Vec<([usize; 2], f64)> = (0..n)
            .into_par_iter()
            .flat_map_iter(|i| {
                let mut sums = vec![0.0f64; n - i];
                for &(row, w) in &rows {
                    let line = &logs[row[n] as usize / 10][row[i] as usize * 256..][..256];
                    sums.iter_mut().zip(&row[i..n]).for_each(|(s, &code)| *s += w * line[code as usize] as f64);
                }
                sums.into_iter().enumerate().map(move |(k, s)| ([i, i + k], s - KAPPA * (expected[i] + expected[i + k])))
            })
            .collect();
        genotypes.sort_by(|a, b| b.1.total_cmp(&a.1));
        genotypes.truncate(MAX_GENOTYPES);
        let best = genotypes[0].1;
        genotypes.retain(|g| (g.1 - best).exp() > MIN_PROBABILITY);

        // Closeness of two haplotypes from the bases of their nodes
        let involved: FxHashSet<usize> = genotypes.iter().flat_map(|g| g.0).collect();
        let only = |a: usize, b: usize| -> i64 { node_bases[a].iter().map(|(node, k)| (k - node_bases[b].get(node).unwrap_or(&0)).max(0)).sum() };
        let mut near: FxHashMap<(usize, usize), f64> = FxHashMap::default();
        for &a in &involved {
            for &b in &involved {
                near.insert((a, b), (-CLOSE * only(a, b).max(only(b, a)) as f64 / self.len(a).max(self.len(b)) as f64).exp());
            }
        }
        let total: f64 = genotypes.iter().map(|g| (g.1 - best).exp()).sum();
        let right = |[i, j]: [usize; 2]| -> f64 {
            let share = |&([a, b], score): &([usize; 2], f64)| (score - best).exp() / total * (near[&(i, a)] + near[&(j, b)]).max(near[&(i, b)] + near[&(j, a)]) / 2.0;
            genotypes.iter().map(share).sum()
        };
        // Equal: the same share in 6 decimals, and SCOREs within 0.1
        let key = |p: &RankedPair| ((p.right * 2e6).round() as i64, p.score);
        let mut ranked: Vec<RankedPair> = genotypes.iter().map(|&(haplotypes, score)| RankedPair { haplotypes, right: right(haplotypes), score }).collect();
        ranked.sort_by(|a, b| key(b).0.cmp(&key(a).0).then(b.score.total_cmp(&a.score)));
        let mut i = 0;
        while i < ranked.len() {
            let (share, score) = key(&ranked[i]);
            let equal = ranked[i..].iter().take_while(|p| key(p).0 == share && score - p.score <= 0.1).count();
            ranked[i..i + equal].sort_by_key(|p| tie(p.haplotypes));
            i += equal;
        }
        info!("{} genotypes with a probability above {MIN_PROBABILITY} of the best one, SCORE of the call {:.4}", ranked.len(), ranked[0].score);
        Some(ranked)
    }
}

fn alignment(hap: usize, pos: i64, forward: bool, cigar: &CigarString, edits: i64) -> Alignment {
    let (mut bases, mut aligned, mut clips) = (0i64, 0i64, [0i64; 2]);
    for op in cigar.iter() {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                bases += n as i64;
                aligned += n as i64;
            }
            Cigar::Ins(n) => aligned += n as i64,
            Cigar::Del(n) | Cigar::RefSkip(n) => bases += n as i64,
            Cigar::SoftClip(n) | Cigar::HardClip(n) => clips[usize::from(aligned > 0)] += n as i64,
            Cigar::Pad(_) => {}
        }
    }
    let qs = clips[usize::from(!forward)];
    Alignment { hap, start: pos, end: pos + bases, forward, len: clips[0] + aligned + clips[1], qs, qe: qs + aligned, edits }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two haplotypes of 2,001 bp that differ in base 1,000, and a sample with read pairs of one of them or of both.
    #[test]
    fn calls_the_haplotypes_of_the_read_pairs() {
        let walks = vec![("A".to_string(), vec![1, 2, 4]), ("B".to_string(), vec![1, -3, 4])];
        let haplotypes = Haplotypes::new(walks, |node| if node == 1 || node == 4 { 1000 } else { 1 });
        let call = |sources: &[&str]| {
            let mut sam = "@SQ\tSN:A\tLN:2001\n@SQ\tSN:B\tLN:2001\n".to_string();
            for (k, source) in sources.iter().enumerate() {
                let other = if *source == "A" { "B" } else { "A" };
                for start in (k as i64 * 7..1550).step_by(25) {
                    for (flag, sign, pos) in [(99, '+', start), (147, '-', start + 300)] {
                        let nm = i64::from((pos..pos + 150).contains(&1000));
                        let (record, hit) = (format!("{source}{start}\t{flag}\t{source}\t{}\t0\t150M\t=\t1\t0\t*\t*\tNM:i:0", pos + 1), format!("{other},{sign}{},150M,{nm}", pos + 1));
                        sam += &format!("{record}\tXA:Z:{hit};\n");
                    }
                }
            }
            let file = tempfile::NamedTempFile::new().unwrap();
            std::fs::write(file.path(), sam).unwrap();
            let sample = haplotypes.read_alignments(file.path().to_str().unwrap()).unwrap();
            assert_eq!((sample.read_len, sample.distance), (150, Some(450)));
            haplotypes.rank(&sample, &FxHashSet::default(), |h| h[1]).unwrap()[0].haplotypes
        };
        assert_eq!(call(&["A"]), [0, 0]);
        assert_eq!(call(&["B"]), [1, 1]);
        assert_eq!(call(&["A", "B"]), [0, 1]);
    }
}
