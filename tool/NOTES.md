# Tracks

short

# Algorithm

`run.sh` accepts Illumina paired-end manifests and assembles every
`illumina` row.  It intentionally does not enter the ONT/HiFi long-read
track.

The assembler builds a canonical de Bruijn graph from the reads with
`k = 63`.  A rolling two-bit encoder streams each input FASTQ through
`gzip -dc` when needed, canonicalizes every forward/reverse-complement
k-mer, and filters the first observation through a Bloom filter so
most singleton sequencing errors never enter the exact table.  K-mers
that are seen again after their first Bloom-filter observation are
treated as solid by default.

Graph compaction is conservative: for each unvisited solid k-mer, the
program extends left and right only across vertices with exactly one
solid predecessor and exactly one solid successor after filtering local
side edges supported at less than one quarter of the best edge at that
vertex.  It emits the resulting unitig when it is at least 500 bp and
breaks at remaining branches instead of trying to resolve repeats or
strain-specific bubbles.  The implementation uses CPU hash tables only;
no GPU code runs.

# Commands run

```sh
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh /tmp/nbb-25728205/20260909T003939052370_assembly_codex_agent/dev/mini/manifest.tsv /tmp/nbb-25728205/20260909T003939052370_assembly_codex_agent/work/dev.optimized.fa 8
```
