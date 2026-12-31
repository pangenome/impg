# impg: implicit pangenome graph

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/impg/README.html)

## Why impg?

Studying variation at specific loci across populations or species usually
means either building an expensive whole-genome graph or falling back to
a single reference. `impg` takes a third path: it treats all-vs-all
pairwise alignments as an *implicit pangenome graph* and projects
target ranges through the alignment network to extract only the
homologous sequences you need. Query regions across hundreds of
genomes in seconds, walk transitive alignments, partition a cohort into
comparable loci, refine regions to maximize sample support — all
without ever materializing a graph structure.

## What does it do?

At its core, `impg` lifts ranges from a target sequence (the reference
in a given alignment) into the queries aligned onto it. It outputs
BED / BEDPE / PAF — ready to feed FASTA extraction, multiple sequence
alignment, or a graph builder like `pggb` or `minigraph-cactus` — and
can also emit GFA directly by chaining sweepga + seqwish + smoothxg-style
smoothing.

`impg` also embeds [syng](https://github.com/richarddurbin/syng) as a second backend: build a syncmer GBWT index once from a FASTA or AGC, then `query` / `partition` against it without ever running an aligner. Shared syncmers act as anchors; transitive chains define homology. Same output formats as the alignment path. `impg map` projects short reads onto a syng index in GAF or PAF form.

## How does it work?

`impg` uses [coitrees](https://github.com/dcjones/coitrees) (cache-oblivious
interval trees) for fast range lookup and stores, per alignment, the file it
came from and where the record sits in it: a byte offset for PAF and `.tpa`, a
record index for `.1aln`. No CIGAR and no sequence is copied into the index. A
projection reads the CIGARs it needs from PAF on demand; for `.1aln` and `.tpa` it
rebuilds the CIGAR by realigning the sequences between tracepoints, so those
formats need `--sequence-files` (except in `--approximate` mode). The result is
fast, memory-efficient projection of sequence ranges through alignment networks.

## Install

```bash
# Bioconda
conda install -c bioconda impg

# Source
git clone --recursive https://github.com/pangenome/impg.git
cd impg
cargo install --force --path .
```

`--recursive` is required. `vendor/gfaffix` is a git
submodule, and the build fails without it. The GitHub tag tarball does not
contain them either, so use the `impg-vX.Y.Z.tar.gz` asset attached to each
[release](https://github.com/pangenome/impg/releases) if you cannot clone.

The source install places `impg`, `gfaffix`, and the companion aligner
binaries (`wfmash`, `FastGA`) into `~/.cargo/bin/`, and the shared libraries
they need into `~/.cargo/lib/`.

### Docker

```bash
docker pull pangenome/impg
docker run pangenome/impg
```

### Troubleshooting

On older glibc systems (e.g. Debian Buster) a plain `cargo build` can
fail because wfmash needs modern CMake / GCC / glibc. Use Guix's
toolchain:

```bash
source ./env.sh
cargo build --release
```

See `.guix/` for the Guix build recipe (`guix build -L .guix/modules
--file=guix.scm`). For `libclang` link errors, set `LIBCLANG_PATH` to
your LLVM install (see `env -i … LIBCLANG_PATH=…`).

## Quick start

```bash
impg query -a cerevisiae.pan.paf.gz -r S288C#1#chrI:50000-100000 -d 1000 -x
```

- `-a` — alignment file (PAF / 1ALN / TPA). PAF must use `=`/`X` CIGAR ops
  (from `wfmash` or `minimap2 --eqx`).
- `-r` — target range, `seq:start-end`.
- `-d` — merge query-gathered ranges separated by up to this many bp.
  This is also the largest internal gap/SV one query hop can absorb into
  one reported interval.
- `-x` — walk the transitive closure: find everything aligned to the
  initial result, recursively.

Example output (BED):

```
S288C#1#chrI         50000   100000
DBVPG6044#1#chrI     35335    85288
Y12#1#chrI           36263    86288
DBVPG6765#1#chrI     36166    86150
YPS128#1#chrI        47080    97062
UWOPS034614#1#chrI   36826    86817
SK1#1#chrI           52740   102721
```

## Commands

Commands marked `(experimental)` in `impg --help` (`infer`, `crush`, `render`, `read-index`, `syng2gfa`) may change their flags and output between releases without notice; do not build a pipeline on them yet.

Alignment-backed commands accept `-a` (alignment files, mixed PAF/1ALN/TPA)
or `--alignment-list` (text file, one per line). Other commands have their own
input flags; for example, `map -a` takes a syng index. Use each command's
`--help` for its input, threading, and verbosity options. This section covers
the commonly used flags.

### `query` — project a range through alignments

```bash
# A single range
impg query -a aln.paf -r chr1:1000-2000 -d 100

# Transitive closure (depth 2 by default)
impg query -a aln.paf -r chr1:1000-2000 -d 100 -x -m 3

# Many regions from a BED, mixed PAF + 1ALN
impg query -a f1.paf f2.1aln -b regions.bed -d 100

# One local graph per BED4 row, named from column 4
impg query -a pan.syng -b regions.bed -d 100k -o gfa:syng:crush \
           --sequence-files genomes.agc -O graphs/

# Output formats: auto | bed | bedpe | paf | gfa | vcf | maf | fasta | fasta+paf | fasta-aln
impg query -a aln.paf -r chr1:1000-2000 -d 100 -o bed
impg query -a aln.paf -r chr1:1000-2000 -d 100 -o gfa --sequence-files genomes.fa
impg query -a aln.paf -r chr1:1000-2000 -d 100 -o vcf --sequence-files genomes.fa
impg query -a aln.1aln -r chr1:1000-2000 -d 100 -o fasta --sequence-files *.fa \
           --reverse-complement

# Filter / shape the result
impg query -a aln.paf -r chr1:1000-2000 --min-result-identity 0.9 -l 5000 -d 1000

# Restrict to a sequence whitelist (also filters transitive intermediates)
impg query -a aln.paf -r chr1:1000-2000 -d 100 -x --subset-sequence-list seqs.txt

# Fast approximate mode (.1aln and .tpa input; query with bed/bedpe output,
# partition with bed output, and refine). Interpolates from tracepoints instead of reading
# CIGARs, so no --sequence-files is needed. The intervals are close to the CIGAR
# path, not identical, and the identity it reports is a lower bound from the
# trace spacing.
impg query -a aln.1aln -r chr1:1000-2000 -d 100 --approximate

# Alignment-free path: -a accepts a syng index prefix (see `syng` below)
impg query -a pan.syng -r chr1:1000-2000 -d 100 --sequence-files genomes.fa
```

GFA / MAF / FASTA outputs need `--sequence-files` (FASTA or AGC
archive) or `--sequence-list`. See [GFA engines](#gfa-engines) for
engine selection and partitioned builds. With `-b` and graph-like outputs
(`gfa`, `vcf`, or `gbwt`), `-O` is treated as an output directory and
each BED row is written separately using the BED column 4 name as the
file stem.

### `graph` — build a pangenome graph from FASTA

Runs alignment + seqwish + (optional) smoothing, no pre-computed
alignment needed.

```bash
# Default pipeline: pggb (align → seqwish → smooth → gfaffix)
impg graph --sequence-files genomes.fa -g output.gfa -t 16

# Partitioned mode for large inputs (aligns once, then builds per-window)
impg graph --sequence-files genomes.fa -g output.gfa --gfa-engine pggb:10000 -d 1000

# Reuse an existing PAF instead of aligning
impg graph --sequence-files genomes.fa -g output.gfa --paf-file aln.paf

# Batch alignment to cap per-batch RAM (wfmash) or disk (FastGA)
impg graph --sequence-files genomes.fa -g output.gfa --batch-bytes 2G
```

`query -o gfa` and `graph` share the same engine code and flags — the
only difference is where the sequences come from (IMPG index +
sequence files for `query`; FASTAs directly for `graph`).

### `partition` — split the cohort into windowed loci

```bash
# 1Mb windows, single BED output
impg partition -a aln.paf -w 1000000 -d 100000

# One FASTA per partition (for downstream pipelines)
impg partition -a aln.1aln -w 1000000 -d 100000 -o fasta --sequence-files *.fa \
               --separate-files --output-folder partitions/

# Selection strategies pick the next starting sequence
impg partition -a aln.paf -w 1000000 -d 100000 --selection-mode longest     # default
impg partition -a aln.paf -w 1000000 -d 100000 --selection-mode sample      # PanSN sample
impg partition -a aln.paf -w 1000000 -d 100000 --selection-mode haplotype   # PanSN haplotype

# Start from a fixed list of sequences
impg partition -a aln.paf -w 1000000 -d 100000 --starting-sequences-file seqs.txt

# GFA output per partition; engines: pggb | seqwish | poa
impg partition -a aln.paf -w 1000000 -d 100000 -o gfa --gfa-engine pggb \
               --sequence-files *.fa --separate-files --output-folder gfas/

# Fully partitioned pipeline: build → lace → one gfaffix pass
impg partition -a aln.paf -w 100000 -d 100000 -o gfa --gfa-engine pggb:10000 \
               --sequence-files *.fa --output-folder results/
```

### `refine` — tighten a locus to maximize sample support

Explores asymmetric left/right expansions around each range, picking
the smallest window that keeps the most sequences, samples, or
haplotypes fully spanning it. Useful for anchoring loci outside
structural variants.

```bash
# -d is required: it is the largest gap a one-hop query absorbs
impg refine -a aln.paf -r chr1:1000-2000 -d 100k
impg refine -a aln.paf -b loci.bed --span-bp 2000 -d 200000

# Maximize PanSN samples / haplotypes instead of raw sequence count
impg refine -a aln.paf -r chr1:1000-2000 -d 100k --pansn-mode sample
impg refine -a aln.paf -r chr1:1000-2000 -d 100k --pansn-mode haplotype

# Cap expansion distance
impg refine -a aln.paf -r chr1:1000-2000 -d 100k --max-extension 0.90    # 90% of locus
impg refine -a aln.paf -r chr1:1000-2000 -d 100k --max-extension 50000   # 50kb absolute

# Emit the spanning-entity list alongside the refined BED
impg refine -a aln.paf -r chr1:1000-2000 -d 100k --support-output support.bed

# Approximate mode: tracepoint input, no sequence files, CIGARs never read
impg refine -a aln.1aln -r chr1:1000-2000 -d 100k --approximate

# syng index: the one-hop query of `impg query`; a homolog spans an edge
# when its chain's edge realignment reaches it (--syng-extend-budget)
impg refine -a pan.syng -r chr1:1000-2000 -d 100k --sequence-files genomes.fa
```

### `similarity` — pairwise similarity / distance within a region

```bash
impg similarity --gfa-engine poa -d 100 -a aln.paf -r chr1:1000-2000 --sequence-files *.fa
impg similarity --gfa-engine poa -d 100 -a aln.1aln -b regions.bed --sequence-files *.fa --distances

# Group by PanSN prefix
impg similarity --gfa-engine poa -d 100 -a aln.paf -r chr1:1000-2000 --sequence-files *.fa \
                --delim '#' --delim-pos 2     # sample#haplotype

# PCA / MDS on the distance matrix
impg similarity --gfa-engine poa -d 100 -a aln.paf -r chr1:1000-2000 --sequence-files *.fa \
                --pca --pca-components 3 --pca-measure cosine
```

Two engines, one of which you must select (the default `--gfa-engine pggb` is not supported here):

* **`--gfa-engine poa`**: SPOA multiple alignment per region; reports gap-compressed identity (`matches / (matches + mismatches + gap_events)`, minimap2 `de` convention). Accurate, scales poorly.
* **`--fast`**: bottom-k MinHash sketching, Mash identity `(2J/(1+J))^(1/k)`. Faster, works at Mb scale.

```bash
# MinHash-based, much faster than POA
impg similarity --fast -d 100 -a aln.paf -r chr1:1000-2000 --sequence-files *.fa
```

### `untangle` — score query segments against target sequences

The alignment-based analogue of `odgi untangle`: cut each query into segments,
project every segment onto the targets through the direct alignments, and
report the best target intervals by a Jaccard score, `matches / (segment length
+ interval length - matches)`. BEDPE output keeps the 10 columns of `odgi
untangle` and adds identity, coverage and matches; `-o paf` mirrors `odgi
untangle -p`.

```bash
# 50 kb windows, up to 5 targets per segment, against two references
impg untangle -a aln.paf -w 50k -n 5 -R references.txt > untangle.bedpe

# Cut where alignments to the targets start or end, plus the target cuts
# projected onto every query (homologous positions share boundaries), merge
# segments < 1 kb, keep the cut points, then reuse them for one target at a time
impg untangle -a aln.paf -w auto -m 1k -n 5 -R references.txt --cut-points-output cuts.tsv > all.bedpe
impg untangle -a aln.paf -r chr13 --cut-points-input cuts.tsv > chr13.bedpe

# Every target interval of 5 kb windows, filtered as impg query -l 3000 --min-result-identity 0.95
impg untangle -a aln.paf -w 5k -n 0 -l 3000 --min-result-identity 0.95 > windows.bedpe

# As odgi untangle -G / -g: each query as a mosaic of target ranges, or a gggenes
# table; -s 2 skips segments with self coverage above 2 (repeats)
impg untangle -a aln.paf -w auto -m 1k -R references.txt -G > mosaics.tsv
impg untangle -a aln.paf -w auto -m 1k -R references.txt -g -s 2 > gggenes.tsv

# syng index: each homolog of the one-hop query of `impg query` is realigned
# (BiWFA between its syncmer anchors) to the segment span it covers
impg untangle -a pan.syng -w 1k -n 5 -R references.txt --sequence-files genomes.fa > untangle.bedpe
```

### `lace` — combine many per-window graphs into one

```bash
# GFAs (auto-detected)
impg lace -f gfa1.gfa gfa2.gfa gfa3.gfa -o combined.gfa

# From a list file, fill inter-window gaps with sequence
impg lace -l gfa_list.txt -o combined.gfa --fill-gaps 1 --sequence-files ref.fa

# VCFs
impg lace -f *.vcf -o combined.vcf --reference ref.fa
```

Path names must follow `NAME:START-END` (e.g.
`HG002#1#chr20:1000-2000`); the coordinates drive reassembly. `NAME`
may contain `:` — the last `:` is the separator.

Recommended post-processing:

```bash
gfaffix combined.gfa -o combined.fix.gfa &> /dev/null
odgi unchop -i combined.fix.gfa -o - -t 16 | \
  odgi sort  -i -              -o - -p gYs -t 16 | \
  odgi view  -i -              -g > combined.final.gfa
```

### `index` — build a reusable IMPG index

```bash
# Single combined index
impg index -a aln.paf -i aln.impg

# Mixed PAF + 1ALN + TPA
impg index -a f1.paf f2.1aln f3.tpa -i all.impg

# Per-file index (faster incremental rebuilds for large cohorts)
impg index --alignment-list files.txt --index-mode per-file
```

`--index-mode auto` (default) picks per-file when ≥ 100 files are
listed, single otherwise. impg warns when the index is older than its
input alignments; `-f/--force-reindex` rebuilds.

The index records the alignment file list it was built from, in order, with each
file's size, and refuses to load with a different list or order: a reordered
list would read CIGAR offsets from the wrong file. Indexes written by impg
before this check carry no list and load with a warning. The format is
`IMPGIDX6`.

Bgzipped PAFs work natively (`impg` reads `.paf.gz`); optionally
`bgzip -r alignments.paf.gz` creates a `.gzi` sidecar to speed up the
first read.

### `stats` — summarize alignments

```bash
impg stats -a aln.paf
impg stats -a f1.paf f2.1aln
```

### Environment variables

These change behaviour outside the command line. The first two are tuning
switches. The panel switches are not: see their row.

| Variable | Effect |
| --- | --- |
| `IMPG_TREE_CACHE_MB` | Cap, in MB, for the per-target interval-tree cache of a file-backed index. Default is a quarter of the memory the process can use (physical RAM, or the cgroup limit when lower), with a 512 MB floor. In per-file index mode all sub-indices share this one budget. An index built in memory is never capped. Raising it trades memory for fewer disk reads during a transitive walk. |
| `IMPG_AGC_DECOMPRESSOR_SLOTS` | Number of shared AGC decompressor sets. Default is a fixed bound, not one per thread. |
| `IMPG_PANEL_PRECOMPUTE`, `IMPG_CLASS_SCAN_*`, `IMPG_REALIGN_*`, `IMPG_TRUTH_QV_*` | Switches of the experimental panel and genotyping paths. `IMPG_PANEL_PRECOMPUTE=off` restores the live path. Several receipts in that path need variables the CLI does not set, so a run can behave differently from the command line alone. Do not build a pipeline on them. |

To see the full list in a checkout, run:

```bash
grep -rhoE "IMPG_[A-Z_]+" src/ --include=*.rs | sort -u
```

### `syng` and `map` — alignment-free syncmer backend

`impg syng` builds a [syng](https://github.com/richarddurbin/syng) index from FASTA or AGC. Six sidecars are written under one prefix (`<prefix>.1khash` dictionary, `.1gbwt` GBWT, `.syng.names`, `.syng.pstep` sampled path-step checkpoints, `.syng.spos` sampled syncmer occurrence positions, `.syng.meta` parameters — auto-loaded on read). Any later `impg query` / `partition` / `map` can then point `-a` at the prefix (or any sidecar) and skip pairwise alignment. Exact target coordinates are located by walking GBWT occurrences forward to the next sampled checkpoint and resolving it through `.syng.spos`.

Parameters follow the syng paper: `--smer-length` (`s`, default 8) and `--syncmer-length` (`k`, must be odd, default 63). Position sidecars use a regular per-path syncmer-step grid plus the terminal syncmer: `--position-sample-rate 256` samples steps `0, 256, 512, ...` and the final step on each path. `--parallel-dictionary` adds a deterministic prepass for large inputs.

`impg map` projects FASTA/FASTQ queries onto a syng index via shared syncmers. The default output is GAF (per-read syncmer-node walks); pass `-o paf` for projected genome coordinates, `-o pack` for a compact binary node support vector, `-o pack-tsv` for a human-readable TSV support vector, or `-o proj` for a sample projection bundle containing both `sample.pack` and `reads.gaf.zst`. Text map output written with `-O` is compressed automatically when the filename ends in `.zst` or `.zstd`; `pack` uses internal block zstd compression for random access by node ID. `packbin` remains accepted as a compatibility alias for compact pack output.

Use `impg syng-repair -a <prefix> --position-sample-rate <N> --force` to rebuild or resample `.syng.pstep` and `.syng.spos` from an existing `.1gbwt` / `.1khash` syng index without re-reading the original sequences.

End-to-end walkthrough using ODGI's C4 test GFA (90 HPRC haplotypes, ~6.9 Mb total):

```bash
# 1. Get the C4 GFA from odgi/test/, dump paths to FASTA
curl -sL -O https://raw.githubusercontent.com/pangenome/odgi/master/test/chr6.C4.gfa
odgi paths -i chr6.C4.gfa -f > chr6.C4.fa
samtools faidx chr6.C4.fa

# 2. Build the syng index (~80 ms on this dataset, 4 threads)
impg syng -f chr6.C4.fa -o c4.syng \
          --syncmer-length 63 --smer-length 8 --syncmer-seed 7 \
          --position-sample-rate 256 -t 4
# writes c4.syng.1khash / .1gbwt / .syng.names / .syng.spos / .syng.pstep / .syng.meta

# 3. Query a 10 kb grch38 sub-window onto all 90 haplotypes
impg query -a c4.syng -r 'grch38#chr6:31972046-32055647:0-10000' \
           -d 150 --sequence-files chr6.C4.fa | head -3
# HG00673#1#JAHBBZ010000030.1:31835924-31919525  0  10000  grch38...:0-10000  .  +
# HG01123#2#JAGYYY010000050.1:31954985-32038586  0  10001  grch38...:0-10000  .  +
# HG01243#1#JAHEOY010000117.1:3252171-3329407    0   9999  grch38...:0-10000  .  +

# 4. Whole grch38 C4 path (length from .fai) → 36 hits, FASTA out
LEN=$(awk -F'\t' '$1=="grch38#chr6:31972046-32055647"{print $2}' chr6.C4.fa.fai)
impg query -a c4.syng -r "grch38#chr6:31972046-32055647:0-${LEN}" \
           -d 150 --sequence-files chr6.C4.fa -o fasta > c4.homologs.fa

# 5. Map a 2 kb probe back onto the index
samtools faidx chr6.C4.fa 'grch38#chr6:31972046-32055647:5000-7000' > probe.fa
impg map -a c4.syng -q probe.fa | cut -f1-6 | head -1
# grch38...:5000-7000  2001  16  1979  +  <264>265>266<267<268>...
impg map -a c4.syng -q probe.fa -o pack-tsv | head
# #node_id  count
# 264      1
# 265      1
impg map -a c4.syng -q probe.fa -o pack-tsv -O probe.pack.tsv.zst
impg map -a c4.syng -q probe.fa -o pack -O probe.pack \
         --pack-compression-level 12
impg map -a c4.syng -q probe.fa -o proj -O probe.proj
impg map -a c4.syng -q probe.fa -o paf
# grch38...:5000-7000  2001  1302  1833  +  HG02109#1#...  77232  6300  6831  126 531 0 an:i:2 sk:i:63
```

`pack` stores a dense u8 count vector over syng node IDs, zstd-compressed
in independently addressable blocks, plus a small overflow table for node
counts above 255. `--pack-compression-level` defaults to 12; level 19 is a
compact cohort/archive setting that is slower to write but just as fast to
read in practice.

A `proj` directory is the richer sample projection object:

```text
sample.proj/
  manifest.json
  sample.pack
  reads.gaf.zst
```

Use `pack` when aggregate graph support is enough or when storing many
samples. Use `proj` when inference should also have read-walk linkage evidence
available.

`impg genotype` (`impg gt`) finds the haplotypes of the panel that best explain
the reads of a sample. The command and its output table are the same for a SYNG
index and for a GFA whose paths are the haplotypes of one region:

```bash
# SYNG index: every region of a BED file (or one region with -r, or --partitions)
impg map -a hprc.syng -q reads.fq.gz -o proj -O sample.proj
impg genotype -a hprc.syng --proj sample.proj --target-bed regions.bed -O sample.tsv

# GFA of one region, with the read pairs aligned to its paths (diploid samples)
bwa-mem2 mem -p -h 10000 -c 500 paths.fa reads.fa | impg genotype -a region.gfa --sam - -O sample.tsv

# GFA of one region, with the reads aligned to the graph
impg project --gfa region.gfa --gaf reads.gaf -O sample.gfa.proj
impg genotype -a region.gfa --proj sample.gfa.proj -O sample.tsv
```

With `--sam`, impg places every read pair on every haplotype and calls the two
haplotypes that explain all the pairs (`--score read-pairs`). With `--pack` or
`--proj` it compares read counts (`--score cos`), as follows.
Each haplotype is a vector of traversal counts over the graph nodes (syncmers or
GFA segments), and each group of `--ploidy` haplotypes is ranked by the cosine
between its summed vectors and the read counts of the sample. Nodes that few
haplotypes carry count more (`--node-weight none` gives every node weight 1, as
COSIGT). `-p/--pack` gives the read counts alone. `--proj`, or `--gaf` next to `--pack`,
adds the walks of the reads, whose adjacent node pairs (edges) also enter the
cosine (`--no-edge-features` leaves them out). A region that cannot be typed gets
a `NO_CALL` row with the reason. Options that only one of the two inputs uses are
listed apart in `impg genotype --help`, and are an error with the other input.
With a SYNG index, `--gfa-engine` builds the GFA of the region from
`--sequence-files` and genotypes on it. The projection of the sample must come from
the same graph. The options of the GFA engines are only for this case.

With a SYNG index, omitting `-r`, `--target-bed` and `--partitions` finds the
regions by partitioning the panel, which requires `-d/--merge-distance`. Add
`--stitch beam --emit-mosaic out.tsv --emit-fasta haps.fa --emit-gfa diplotype.gfa
--sequence-files panel.fa-or.agc` to stitch the calls of adjacent regions into
phased mosaic paths and write their sequence. Read walks reward phase transitions
that the same reads support (`--read-link-weight`, `--min-read-link-anchors`),
while `--switch-penalty` keeps unnecessary panel crossovers expensive. Add
`--phase-block-size N` to split broad regions into phase blocks before stitching,
which lets the same model infer copied segments inside a partition. See
`docs/genotype-architecture.md` and `docs/infer-design.md`.

`-r` splits on the **last** `:`. Path names from `odgi paths -f`
already contain coordinates (`grch38#chr6:31972046-32055647`), so a
whole-sequence query still needs an explicit trailing sub-range
(`:0-${LEN}`) — otherwise impg parses `grch38#chr6` as the sequence
and the bare `31972046-32055647` as the range, and the genome lookup
fails.

Default query mode runs BiWFA boundary refinement and so requires
`--sequence-files`. Pass `--syng-raw` for the raw syncmer-resolution
pass-through. Tune via `--syng-padding`, `--syng-min-chain-anchors`
(lower -> more paralog hits; default is an adaptive cap derived from
query length, syncmer density, and expected exact-syncmer survival at
95% identity), `--syng-min-chain-fraction` (default `0.0`, which disables the extent
filter; raise it to require a chain to cover that fraction of the query
window), and the seed-frequency filters
`--syng-seed-max-occurrences` / `--syng-seed-drop-top-fraction`.
By default syng query drops the top 0.05% most frequent query-local seed
syncmers, seeds ranges from bounded exact GBWT walk seeds of four
syncmers (`--syng-seed-walk-anchors`), searches again with seeds of three
and then two for the haplotypes without a homolog (`--syng-seed-rescue-anchors`), drops
short chains with few anchors next to better ones of the same haplotype
(`--syng-min-chain-ratio`, default `0.1`),
and does not use a fixed absolute occurrence cap; set
`--syng-seed-max-occurrences` only when a hard panel-specific ceiling is
desired. High-frequency syncmers are ignored only while seeding candidate
ranges; once a range survives, downstream scoring can still recover all
syncmers by walking that path range. `query -o gbwt` emits a
region-specific sub-GBWT. The syng prefix passed to `-a` is resolved
relative to cwd, so either `cd` to the index directory or pass an absolute
path. For a focused syng-backed local GFA recipe, see
[`docs/syng-gfa-query.md`](docs/syng-gfa-query.md).

For graph outputs, `query -o gfa|vcf --render-graph` also renders the final
1D graph with `gfalook`. The default image is PNG beside the `-O` output prefix
(`<prefix>.png`); `--render-graph-output` overrides the image path, and
`--render-graph-format svg` or a `.svg` suffix emits SVG. Add
`--render-graph-depth` to pass `-m` to `gfalook` for mean-depth coloring. With
`-b regions.bed` graph output, `-O` is a directory for the graph files and the
render output is written per BED row using the sanitized BED column 4 name.

If you already have a local GFA, call variants directly with POVU via
`impg gfa2vcf -g local.gfa -o local.vcf -r ref_path`. This is the same
GFA-to-VCF conversion used internally by `query -o vcf` and `partition -o vcf`.

## GFA engines

The `graph`, `query -o gfa`, and `partition -o gfa` commands share
one set of engine implementations, selected via `--gfa-engine`:

| Engine | Pipeline | Use for |
|---|---|---|
| `pggb` (default) | sweepga + seqwish + smoothxg-style smoothing + gfaffix | smoothed variation graphs |
| `seqwish` | sweepga + seqwish + gfaffix | raw (unsmoothed) graphs |
| `poa` | single-pass SPOA | small regions, quick MSA-based output |
| `syng` / `syng:blunt` | regional syng syncmer graph with exact zero-overlap path materialization | source-spelling syng graph output from syng indexes |
| `syng:raw` | regional syng syncmer overlap graph | explicit native overlap graph for debugging or overlap-aware consumers |
| `syng-local` / `syng-local:blunt` | extract query-selected sequences, build a fresh local syng graph, then exact zero-overlap materialization | experimental regional syncmer parameter sweeps |

For syng-index queries, `--gfa-engine syng` defaults to `syng:blunt`.
The compact form `-o gfa:syng:blunt,k=63,s=8,seed=7` is accepted as
shorthand for `-o gfa --gfa-engine syng:blunt,k=63,s=8,seed=7`; the
`k/s/seed` tail is checked against the loaded syng index.
Blunt syng output is sequence-preserving when the graph can fetch source DNA
for non-syncmer spans via `--sequence-files` or the local temporary FASTA used
by `syng-local`. Without source sequence files, missing gap DNA is emitted as
`N`, and those paths are explicitly not source-preserving. Use `syng:raw` when
you want the native syng overlap graph; raw path spelling requires an
overlap-aware parser and is not the same as concatenating S-line DNA.
Use `syng-local` when the local graph should be rebuilt from the extracted
regional sequences with its own syncmer scheme, for example
`-o gfa:syng-local:blunt,k=127,s=16,seed=7:crush`; in this mode `k/s/seed`
select the local rebuild parameters rather than asserting the global index.
Unlike `syng`, `syng-local` does not apply the syng frequency mask unless
`:mask` is requested explicitly.
Syng GFA extraction selects the top 0.05% most frequent local syncmer nodes and
private-splits unsupported high-frequency occurrences before raw or blunt graph
materialization. Occurrences in supported high-frequency runs or exact spans
stay shared (`freq-run=10` and `freq-span=1k` by default). The same
run/span rescue is applied to spectrum-selected dispersed scaffold-glue nodes,
so there is no second private-split path that bypasses the high-frequency
support policy. It also splits rare repeated-copy local syncmer contexts by
default, so high-copy repeats and single-syncmer repeat loops do not become
global graph glue. Use
`-o gfa:syng:nomask` to disable this, or
`-o gfa:syng:mask,top=0.001,max-occ=500,freq-run=10,freq-span=1k:crush` to
tune it. Use `freq-run-aware=false` or `legacy-freq-mask=true` to reproduce the
older node-level frequency removal for debugging.
Add `:cut-ns`, for example `-o gfa:syng:cut-ns:crush`, to drop assembly N-runs
from fetched gap DNA and split graph paths at those breaks.

For graph builds from query-extracted sequences, add an explicit terminal
N-run clipping stage before the engine: `-o gfa:cut-n=100:pggb`. This clips
only leading and trailing `N`/`n` runs whose length is at least the requested
threshold before graph construction; internal N-runs and shorter terminal
N-runs are preserved. There is no default clipping threshold, and omitting
`cut-n=<bp>` leaves extracted sequences unchanged.

The same shorthand works for the other engines: `-o gfa:pggb`,
`-o gfa:seqwish`, `-o gfa:poa`, and `-o gfa:syng`. Alignment-backed graph
builds may also include the aligner prefix, for example
`-o gfa:wfmash:seqwish`, `-o gfa:fastga:pggb`, or
`-o gfa:sweepga:seqwish`; this is equivalent to setting `--aligner` and
`--gfa-engine` separately. Add a generic `:crush` stage to run exact
path-preserving flubble/motif crush resolution over the induced blunt GFA,
then emit the finalized graph with default self-loop normalization and `Ygs`
sorting, for example `-o gfa:pggb:crush` or `-o gfa:seqwish:crush`.

For a C4/HPRCv2-style local render where terminal assembly N blocks would
otherwise become noisy graph tips (replace `<C4-range>` with `start-end`):

```bash
impg query -a ~/hprcv2/HPRC_r2_assemblies_0.6.1.syng \
  -r 'GRCh38#0#chr6:<C4-range>' \
  --sequence-files ~/hprcv2/HPRC_r2_assemblies_0.6.1.agc \
  -d 100000 \
  -o gfa:cut-n=100:pggb \
  -O c4.cutn100.pggb.gfa
```

VCF output uses the same graph engines and then converts the resulting local
GFA through POVU. Use `-o vcf --gfa-engine <engine>` or the shorthand
`-o vcf:<engine>`, for example `-o vcf:syng`.

### Partitioned mode

Append `:WINDOW` to any engine to build per-window and lace:

```bash
impg query    -a aln.paf -r chr1:0-500000 -o gfa \
              -d 1000 --gfa-engine pggb:10000 --sequence-files *.fa -O out
impg graph    --sequence-files *.fa -g out.gfa --gfa-engine seqwish:10000 -d 1000
impg partition -a aln.paf -w 100000 -d 100000 -o gfa --gfa-engine pggb:10000 \
               --sequence-files *.fa --output-folder results/
```

Window size is in bp (≥ 1000). Partitioned mode builds up to 4 windows in
parallel (fewer with fewer threads), keeps every window graph in memory until
they are laced, and is the recommended approach for large regions, but it does
not cap peak memory:
the per-window graphs are laced, normalized and sorted as one graph, so the laced
result must fit in memory. Measure it on your data before quoting a number.

### Tuning

The flags below are available on all three GFA-producing commands.
Defaults match pggb's conventions; only tune if the default graph
doesn't meet your need.

```bash
# Seqwish induction
--min-match-len 23            # minimum transitive-match length
--transclose-batch 10000000   # batch size (reduce for lower memory)
--sparse-factor 0.0           # drop this fraction of input matches
--disk-backed                 # use disk-backed interval trees
--repeat-max / --min-repeat-dist

# Smoothxg-style smoothing (pggb only)
--target-poa-length 700,1100  # one pass per value
--max-node-length 100
--poa-padding-fraction 0.001

# Alignment filtering (sweepga, seqwish + pggb only)
--no-filter                   # skip post-alignment filtering
--num-mappings auto           # plane-sweep cardinality: 1:1 with fastga and wfmash, many:many with graph -a
--scaffold-jump 50000         # scaffold chaining gap (0 = off)
--scaffold-mass 10000         # min scaffold chain length
--overlap 0.95
--min-aln-identity 0.9

# Aligner backend
--aligner fastga              # default; alt: wfmash
--sparsify none               # default; pair selection (subsets need wfmash)
--map-pct-identity 90         # wfmash -p value
--fastga-frequency / --fastga-frequency-multiplier   # fastga-only
--fastga-global-seeds         # fastga: seeds over all haplotypes (no -H); default is
                              # seeds per haplotype (-H) at --fastga-frequency 2

# Temp files (can be large)
--temp-dir /scratch/tmp       # explicit path
--temp-dir ramdisk            # → /dev/shm on Linux
```

Combining `--aligner wfmash` with `--fastga-frequency`, or `--aligner fastga`
with a `wfmash:` density, is rejected at parse time.

FastGA counts seed frequency per target haplotype by default (FastGA `-H`,
`--fastga-frequency 2`) and keeps `--num-mappings 1:1`: with seeds counted over
all haplotypes, a k-mer present once in every haplotype reaches the cutoff, and
a distant species loses most of its alignments (on 7 S. cerevisiae, 2 S.
paradoxus and 3 S. kudriavzevii haplotypes, S. kudriavzevii covers 1.2-1.4 Mb
of the 12.2 Mb of S288C instead of 10.1 Mb). 1:1 drops the repeat copies on
other chromosomes that per-haplotype seeds also align. The previous default is
`--fastga-global-seeds --num-mappings many:many`.

`impg align`, `impg graph` and `-o gfa` resolve these settings in one place, so
with the same settings they keep the same alignments. wfmash `-n` (mappings
kept per query and target pair) is the larger side of a bounded
`--num-mappings` (1 for `1:1`), else wfmash's default, 1.

What the `--sparsify` rules do:

| Value | Behaviour |
| --- | --- |
| `none` / `all` | every pair |
| `<frac>` / `random:<frac>` | a random fraction of pairs |
| `tree:<near>[:<far>[:<rand>]]` / `knn:…` | k-nearest plus k-farthest plus a random fraction, on Mash distances |
| `giant:<prob>` / `connectivity:<prob>` | **not** an Erdős–Rényi random graph. It turns `prob` into a target edge count (`n ln n / 2 · −ln prob`) and then uses it as the `k` of a k-nearest rule, with `k ≥ 2`, plus 1 farthest neighbour and 1% random pairs (`tree:k:1:0.01`). At `prob = 0.99` this gives `k = 2` for any cohort size. Treat the "99% connected" reading as a design target, not a guarantee. |
| `auto` | all pairs up to 10 samples, `giant:0.99` up to 50, then `tree:5:2:0.05` |

In `impg graph` and `-o gfa` the rules run at contig level, and the run logs
`sweepga: sparsification selected N of M pairs (P%)`. In `impg align` with PanSN
names they select haplotype pairs and then expand each selected pair to the full
cross-product of contig pairs, plus every contig pair within a haplotype; that path
logs `Selected H of HT haplotype pairs (P%), N of M contig pairs (P%)`.

wfmash receives the selected pairs as a pairs file. FastGA aligns all pairs in
one run and cannot restrict it to selected pairs, so with `--aligner fastga`
`impg align`, `impg graph` and `-o gfa` accept only `--sparsify none`, `all` and
`auto`, and reject any other value before aligning. With FastGA all three align
every pair in one run and compute no Mash sketches. Use `--aligner wfmash` to
align a subset.

## Common options

These options apply to alignment-backed commands. Other subcommands may reuse
short flags for different inputs; consult their `--help`.

- `-a / --alignment-files` — one or more PAF/1ALN/TPA files (can be `.gz`).
- `--alignment-list` — text file, one alignment path per line.
- `-i / --index` — existing IMPG index.
- `-f / --force-reindex` — rebuild even if the index is up-to-date.
- `-t / --threads` — default `4`.
- `-d / --merge-distance` — required for query/partition/refine/similarity:
  merge query-gathered ranges within this gap (bp). This is the largest
  internal gap/SV one query hop can absorb into one reported interval.
- `--no-merge` — disable merging.
- `--consider-strandness` — keep strands separate during merge.
- `--subset-sequence-list` — restrict results to listed sequences.
- `--unidirectional` — disable bidirectional alignment interpretation.

Sequence-requiring outputs (GFA/MAF/FASTA, `similarity`, `lace
--fill-gaps`) take `--sequence-files` (FASTA or AGC) or
`--sequence-list`.

## Tutorial: yeast pangenome graph

```bash
FASTA="cerevisiae.fa.gz"
PAF="cerevisiae.paf"
THREADS=16

# 1. Index
impg index -a "$PAF" -i yeast.impg -t "$THREADS"

# 2. Partition into 100kb windows, one FASTA per window
mkdir -p partitions gfas
impg partition -i yeast.impg -w 100000 \
    -d 100000 --sequence-files "$FASTA" -o fasta \
    --separate-files --output-folder partitions -t "$THREADS"

# 3. Build per-partition GFAs in parallel
ls partitions/*.fasta | xargs -P 4 -I {} bash -c '
    f="{}"; base=$(basename "$f" .fasta)
    impg graph --sequence-files "$f" -g "gfas/${base}.gfa" -t 4
'

# 4. Lace, filling inter-window gaps with reference sequence
find gfas -name "*.gfa" -size +0 | sort -V > gfa_list.txt
impg lace --file-list gfa_list.txt --sequence-files "$FASTA" \
    -o yeast.gfa --fill-gaps 2 -t "$THREADS"

# 5. Post-process with odgi
odgi build  -g yeast.gfa          -o yeast.og       -t "$THREADS"
odgi sort   -i yeast.og           -o yeast.sort.og  -O -p Ygs -t "$THREADS"
odgi layout -i yeast.sort.og      -o yeast.lay      -t "$THREADS"
odgi viz    -i yeast.sort.og      -o yeast.viz.png  -x 4000 -y 1000 -s '#'
odgi draw   -i yeast.sort.og      -c yeast.lay      -p yeast.draw.png
```

For modern inputs, you can replace steps 1–4 with a single
`impg graph --sequence-files "$FASTA" -g yeast.gfa --gfa-engine pggb:100000 -d 1000`.

## Visualizing FASTA alignments

`scripts/faln2html.py` renders the `fasta-aln` output into an
interactive HTML MSA using [react-msa](https://github.com/GMOD/JBrowseMSA)
or [ProSeqViewer](https://github.com/BioComputingUP/ProSeqViewer).

```bash
impg query -a aln.paf -r chr1:1000-2000 -d 100 -o fasta-aln --sequence-files *.fa \
  | python scripts/faln2html.py -i - -o alignment.html [--tool proseqviewer]
```

## Authors

Andrea Guarracino <aguarra1@uthsc.edu> · Bryce Kille
<brycekille@gmail.com> · Erik Garrison <erik.garrison@gmail.com>

## License

MIT.
