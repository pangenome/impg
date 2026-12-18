//! Read recruitment as COSIGT: reads aligned to each region, plus unmapped reads with a k-mer found in the
//! region's sequences and nowhere in the reference.

use crate::fasta::open_reader;
use flate2::{write::GzEncoder, Compression};
use log::info;
use rayon::prelude::*;
use rust_htslib::bam::{self, Read as _, Record};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::fs::File;
use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

pub struct RecruitConfig<'a> {
    pub alignment: &'a Path,
    pub reference: &'a Path,
    /// BED: chrom, start, end, region name
    pub regions: &'a Path,
    /// TSV: region name, FASTA of the region's sequences
    pub sequences: &'a Path,
    pub out_dir: &'a Path,
    pub kmer: usize,
    pub min_matches: usize,
    pub threads: usize,
}

struct FastaRead {
    name: Vec<u8>,
    seq: Vec<u8>,
}

fn other(msg: String) -> io::Error {
    io::Error::other(msg)
}

/// Decode CRAM slices whose reference MD5 differs, as samtools 1.23 does (htslib 1.19 stops otherwise).
fn ignore_md5(reader: &impl bam::Read) -> io::Result<()> {
    let opt = rust_htslib::htslib::hts_fmt_option_CRAM_OPT_IGNORE_MD5;
    match unsafe { rust_htslib::htslib::hts_set_opt(reader.htsfile(), opt, 1 as std::os::raw::c_int) } {
        0 => Ok(()),
        rc => Err(other(format!("hts_set_opt(CRAM_OPT_IGNORE_MD5) returned {rc}"))),
    }
}

/// samtools' natural name order (strnum_cmp).
fn strnum_cmp(a: &[u8], b: &[u8]) -> Ordering {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if !a[i].is_ascii_digit() || !b[j].is_ascii_digit() {
            if a[i] != b[j] {
                return a[i].cmp(&b[j]);
            }
            i += 1;
            j += 1;
        } else {
            while i < a.len() && a[i] == b'0' {
                i += 1;
            }
            while j < b.len() && b[j] == b'0' {
                j += 1;
            }
            while i < a.len() && j < b.len() && a[i].is_ascii_digit() && a[i] == b[j] {
                i += 1;
                j += 1;
            }
            let diff = a.get(i).copied().unwrap_or(0) as i32 - b.get(j).copied().unwrap_or(0) as i32;
            while i < a.len() && j < b.len() && a[i].is_ascii_digit() && b[j].is_ascii_digit() {
                i += 1;
                j += 1;
            }
            let (da, db) = (a.get(i).is_some_and(u8::is_ascii_digit), b.get(j).is_some_and(u8::is_ascii_digit));
            if da {
                return Ordering::Greater;
            } else if db {
                return Ordering::Less;
            } else if diff != 0 {
                return diff.cmp(&0);
            }
        }
    }
    (i < a.len()).cmp(&(j < b.len()))
}

/// samtools sort -n tie order: READ1, READ2, primary, supplementary, secondary.
fn flag_key(f: u16) -> u32 {
    let f = f as u32;
    ((f & 0xc0) << 8) | ((f & 0x100) << 3) | ((f & 0x800) >> 3)
}

/// `samtools sort -n | samtools fasta` (with `-0 /dev/null` when `drop_unpaired`): best copy per name and mate,
/// READ1, READ2, then reads with neither flag; reverse reads back to sequencing orientation.
fn to_fasta(mut records: Vec<Record>, drop_unpaired: bool) -> Vec<FastaRead> {
    records.retain(|r| r.flags() & 0x900 == 0 && r.seq_len() > 0);
    records.sort_by(|a, b| strnum_cmp(a.qname(), b.qname()).then(flag_key(a.flags()).cmp(&flag_key(b.flags()))));
    let mut out = Vec::new();
    let mut i = 0;
    while i < records.len() {
        let mut j = i;
        while j < records.len() && records[j].qname() == records[i].qname() {
            j += 1;
        }
        let mut best: [Option<(usize, u8)>; 3] = [None; 3];
        for (k, r) in records[i..j].iter().enumerate() {
            let part = match (r.flags() & 0x40 != 0, r.flags() & 0x80 != 0) {
                (true, false) => 1,
                (false, true) => 2,
                _ => 0,
            };
            let score = if r.qual().first() != Some(&0xff) { 2 } else { 1 };
            if best[part].is_none_or(|(_, s)| s < score) {
                best[part] = Some((i + k, score));
            }
        }
        for part in [1, 2, 0] {
            if part == 0 && drop_unpaired {
                continue;
            }
            if let Some((k, _)) = best[part] {
                let r = &records[k];
                let mut name = r.qname().to_vec();
                if part > 0 {
                    name.extend_from_slice(if part == 1 { b"/1" } else { b"/2" });
                }
                let mut seq = r.seq().as_bytes();
                if r.is_reverse() {
                    seq = crate::graph::reverse_complement(&seq);
                }
                out.push(FastaRead { name, seq });
            }
        }
        i = j;
    }
    out
}

fn encode(base: u8) -> Option<u64> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Calls `f` with the canonical code of every k-mer of `seq` without non-ACGT bases.
fn for_each_canonical(seq: &[u8], k: usize, mut f: impl FnMut(u64)) {
    let mask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let (mut fw, mut rc, mut len) = (0u64, 0u64, 0usize);
    for &b in seq {
        match encode(b) {
            Some(c) => {
                fw = ((fw << 2) | c) & mask;
                rc = (rc >> 2) | ((3 - c) << (2 * (k - 1)));
                len += 1;
                if len >= k {
                    f(fw.min(rc));
                }
            }
            None => len = 0,
        }
    }
}

fn read_fasta(path: &Path, mut f: impl FnMut(&[u8], &[u8])) -> io::Result<()> {
    let (mut name, mut seq) = (Vec::new(), Vec::new());
    for line in open_reader(path)?.split(b'\n') {
        let mut line = line?;
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.first() == Some(&b'>') {
            if !name.is_empty() {
                f(&name, &seq);
            }
            name = line[1..].split(|c| c.is_ascii_whitespace()).next().unwrap_or_default().to_vec();
            seq.clear();
        } else {
            seq.extend_from_slice(&line);
        }
    }
    if !name.is_empty() {
        f(&name, &seq);
    }
    Ok(())
}

fn read_regions(cfg: &RecruitConfig) -> io::Result<(Vec<String>, Vec<Vec<(String, i64, i64)>>, Vec<PathBuf>)> {
    let mut names: Vec<String> = Vec::new();
    let mut bed: Vec<Vec<(String, i64, i64)>> = Vec::new();
    for (n, line) in open_reader(cfg.regions)?.lines().enumerate() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let (Some(s), Some(e)) = (f.get(1).and_then(|v| v.parse().ok()), f.get(2).and_then(|v| v.parse().ok())) else {
            return Err(other(format!("{}:{}: expected chrom, start, end, name", cfg.regions.display(), n + 1)));
        };
        let name = f.get(3).ok_or_else(|| other(format!("{}:{}: no region name", cfg.regions.display(), n + 1)))?;
        let i = match names.iter().position(|x| x == name) {
            Some(i) => i,
            None => {
                names.push(name.to_string());
                bed.push(Vec::new());
                names.len() - 1
            }
        };
        bed[i].push((f[0].to_string(), s, e));
    }
    let mut fasta: FxHashMap<String, PathBuf> = FxHashMap::default();
    for (n, line) in open_reader(cfg.sequences)?.lines().enumerate() {
        let line = line?;
        let Some((name, path)) = line.split_once('\t') else {
            return Err(other(format!("{}:{}: expected region name and FASTA path", cfg.sequences.display(), n + 1)));
        };
        fasta.insert(name.to_string(), PathBuf::from(path));
    }
    let files = names
        .iter()
        .map(|n| fasta.remove(n).ok_or_else(|| other(format!("region {n}: no FASTA in {}", cfg.sequences.display()))))
        .collect::<io::Result<Vec<_>>>()?;
    Ok((names, bed, files))
}

fn write_fasta(path: &Path, reads: &[&FastaRead]) -> io::Result<()> {
    let mut w = GzEncoder::new(BufWriter::new(File::create(path)?), Compression::default());
    for r in reads {
        w.write_all(b">")?;
        w.write_all(&r.name)?;
        w.write_all(b"\n")?;
        w.write_all(&r.seq)?;
        w.write_all(b"\n")?;
    }
    w.finish()?.flush()
}

/// kfilt's mate rule: names equal after dropping a /1, /2, .1, .2, _1 or _2 suffix.
fn base_name(name: &[u8]) -> &[u8] {
    let id = name.split(|c| c.is_ascii_whitespace()).next().unwrap_or(name);
    for s in [b"/1", b"/2", b".1", b".2", b"_1", b"_2"] {
        if id.ends_with(s) {
            return &id[..id.len() - 2];
        }
    }
    id
}

pub fn recruit(cfg: &RecruitConfig) -> io::Result<()> {
    if !(1..=32).contains(&cfg.kmer) {
        return Err(other(format!("k-mer length {} is outside 1-32", cfg.kmer)));
    }
    let (names, bed, files) = read_regions(cfg)?;
    info!("recruit: {} regions, alignment {}, reference {}", names.len(), cfg.alignment.display(), cfg.reference.display());
    std::fs::create_dir_all(cfg.out_dir)?;

    // k-mers of each region's sequences, then those also in the reference are dropped
    let mut region_kmers: Vec<FxHashSet<u64>> = Vec::with_capacity(names.len());
    for (name, path) in names.iter().zip(&files) {
        let mut set = FxHashSet::default();
        read_fasta(path, |_, seq| for_each_canonical(seq, cfg.kmer, |c| {
            set.insert(c);
        }))?;
        info!("recruit: {name}: {} distinct {}-mers in {}", set.len(), cfg.kmer, path.display());
        region_kmers.push(set);
    }
    let union: FxHashSet<u64> = region_kmers.iter().flatten().copied().collect();
    let mut in_reference: FxHashSet<u64> = FxHashSet::default();
    read_fasta(cfg.reference, |name, seq| {
        let step = 1 << 22;
        let found: Vec<FxHashSet<u64>> = (0..seq.len().div_ceil(step))
            .into_par_iter()
            .map(|i| {
                let chunk = &seq[i * step..((i + 1) * step + cfg.kmer - 1).min(seq.len())];
                let mut s = FxHashSet::default();
                for_each_canonical(chunk, cfg.kmer, |c| {
                    if union.contains(&c) {
                        s.insert(c);
                    }
                });
                s
            })
            .collect();
        found.into_iter().for_each(|s| in_reference.extend(s));
        info!("recruit: reference {}: {} bp", String::from_utf8_lossy(name), seq.len());
    })?;
    let mut kmer_regions: FxHashMap<u64, Vec<u32>> = FxHashMap::default();
    for (i, set) in region_kmers.iter().enumerate() {
        let before = kmer_regions.len();
        let mut unique = 0usize;
        for &c in set.iter().filter(|c| !in_reference.contains(c)) {
            kmer_regions.entry(c).or_default().push(i as u32);
            unique += 1;
        }
        info!("recruit: {}: {unique} {}-mers not in the reference ({} new in the index)", names[i], cfg.kmer, kmer_regions.len() - before);
    }
    drop((region_kmers, union, in_reference));

    // reads aligned to each region (samtools view -M -L)
    let mut reader = bam::IndexedReader::from_path(cfg.alignment).map_err(|e| other(format!("{}: {e}", cfg.alignment.display())))?;
    reader.set_reference(cfg.reference).map_err(|e| other(format!("{}: {e}", cfg.reference.display())))?;
    ignore_md5(&reader)?;
    reader.set_threads(cfg.threads.max(1)).map_err(|e| other(e.to_string()))?;
    for (name, rows) in names.iter().zip(&bed) {
        let mut seen: FxHashSet<(Vec<u8>, u16, i32, i64)> = FxHashSet::default();
        let mut records = Vec::new();
        for (chrom, s, e) in rows {
            let tid = reader.header().tid(chrom.as_bytes()).ok_or_else(|| other(format!("region {name}: {chrom} not in {}", cfg.alignment.display())))?;
            reader.fetch((tid, *s, *e)).map_err(|e| other(format!("region {name}: {e}")))?;
            let mut r = Record::new();
            while let Some(res) = reader.read(&mut r) {
                res.map_err(|e| other(format!("region {name}: {e}")))?;
                if seen.insert((r.qname().to_vec(), r.flags(), r.tid(), r.pos())) {
                    records.push(r.clone());
                }
            }
        }
        let n = records.len();
        let reads = to_fasta(records, false);
        write_fasta(&cfg.out_dir.join(format!("{name}.mapped.fa.gz")), &reads.iter().collect::<Vec<_>>())?;
        info!("recruit: {name}: {n} aligned records, {} reads written", reads.len());
    }

    // unmapped reads (samtools view -f 4 | sort -n | fasta -0 /dev/null), kept with a region k-mer (kfilt)
    let mut reader = bam::Reader::from_path(cfg.alignment).map_err(|e| other(format!("{}: {e}", cfg.alignment.display())))?;
    reader.set_reference(cfg.reference).map_err(|e| other(e.to_string()))?;
    ignore_md5(&reader)?;
    reader.set_threads(cfg.threads.max(1)).map_err(|e| other(e.to_string()))?;
    let mut unmapped = Vec::new();
    let mut r = Record::new();
    while let Some(res) = reader.read(&mut r) {
        res.map_err(|e| other(format!("{}: {e}", cfg.alignment.display())))?;
        if r.flags() & 0x4 != 0 {
            unmapped.push(r.clone());
        }
    }
    let n = unmapped.len();
    let reads = to_fasta(unmapped, true);
    info!("recruit: {n} unmapped records, {} reads with READ1 or READ2", reads.len());
    let hits = |seq: &[u8]| {
        let mut h: FxHashMap<u32, usize> = FxHashMap::default();
        for_each_canonical(&seq.to_ascii_uppercase(), cfg.kmer, |c| {
            if let Some(rs) = kmer_regions.get(&c) {
                rs.iter().for_each(|&i| *h.entry(i).or_default() += 1);
            }
        });
        h
    };
    let mut groups: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < reads.len() {
        let paired = i + 1 < reads.len() && !base_name(&reads[i].name).is_empty() && base_name(&reads[i].name) == base_name(&reads[i + 1].name);
        groups.push((i, if paired { 2 } else { 1 }));
        i += if paired { 2 } else { 1 };
    }
    let kept: Vec<Vec<u32>> = groups
        .par_iter()
        .map(|&(i, len)| {
            let mut h = hits(&reads[i].seq);
            if len == 2 {
                hits(&reads[i + 1].seq).into_iter().for_each(|(k, v)| *h.entry(k).or_default() += v);
            }
            h.into_iter().filter(|&(_, v)| v >= cfg.min_matches).map(|(k, _)| k).collect()
        })
        .collect();
    let mut per_region: Vec<Vec<&FastaRead>> = vec![Vec::new(); names.len()];
    for (&(i, len), regions) in groups.iter().zip(&kept) {
        for &g in regions {
            per_region[g as usize].extend(&reads[i..i + len]);
        }
    }
    for (name, reads) in names.iter().zip(&per_region) {
        write_fasta(&cfg.out_dir.join(format!("{name}.unmapped.fa.gz")), reads)?;
        info!("recruit: {name}: {} unmapped reads with a region {}-mer", reads.len(), cfg.kmer);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn natural_name_order_and_canonical_kmers() {
        let mut v: Vec<&[u8]> = vec![b"r10", b"r9", b"r09a", b"r1:2"];
        v.sort_by(|a, b| strnum_cmp(a, b));
        assert_eq!(v, vec![b"r1:2" as &[u8], b"r9", b"r09a", b"r10"]);
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for_each_canonical(b"ACGTTGCAN", 4, |c| a.push(c));
        for_each_canonical(&crate::graph::reverse_complement(b"ACGTTGCAN"), 4, |c| b.push(c));
        b.reverse();
        assert_eq!((a.len(), a), (5, b));
    }
}
