# QuasarMap

QuasarMap 0.1.0 is a seed-and-cluster mapper written for this benchmark.

## Algorithm

- The reference is concatenated in memory while preserving `ctg*` contig
  intervals. `N` bases break seeds.
- For Illumina reads it indexes every 15-mer and scans every query 15-mer. For
  ONT and HiFi reads it indexes every 15-mer and scans every ninth query 15-mer.
- The index is a sorted array of packed `(kmer, position)` 64-bit words, sorted
  with a four-pass radix sort. A 20-bit high-key bucket table restricts each
  lookup to a tiny slice of that array.
- Each read is scanned on both strands. Exact seed hits above the occurrence cap
  are ignored, and the remaining hits vote for an alignment start
  `reference_position - query_position`.
- Starts are sorted and clustered in a short diagonal band. The best clusters
  become candidate primary placements.
- Paired-end Illumina reads are mapped together. Candidate pairs on the same
  contig with the expected inward-facing orientation and plausible insert size
  receive a bonus; otherwise each mate uses its best single-read cluster.
- Primary alignments use a full-read `M` CIGAR. The scorer only uses the
  primary reference span, so QuasarMap does not emit a gapped CIGAR.
- MAPQ is derived from the margin between the selected cluster or candidate
  pair and the runner-up, with a bonus for concordant pairs.
- No GPU code is used.

## Development Commands

```sh
mapper/build.sh
time mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out_final.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'out_final.sam', '../dev/mini', 0))"
time mapper/run.sh synth_ont/ref.fa synth_ont/manifest.tsv synth_ont.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('synth_ont', 'synth_ont.sam', 'synth_ont', 0))"
time mapper/run.sh synth_div/ref.fa synth_div/manifest.tsv synth_div.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('synth_div', 'synth_div.sam', 'synth_div', 0))"
```
