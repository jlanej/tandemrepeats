# tandem.py on a whole genome

`scripts/tandem.py` was run on all of T2T-CHM13v2.0 (UCSC's `hs1.fa.gz`, 3.1 billion bases in 24 sequences) on 24 December 2026, on a laptop with 10 cores.

| | |
| --- | --- |
| arrays | 895,453, of which 563,516 sharp and 331,937 loose |
| bases in arrays | 310.6 million, 10.0% of the genome |
| longest array | 4,235,677 bases at the centromere of chr18, unit 338, joined from 11 pieces |
| time | 44 minutes with other work on the machine, 16,655 core-seconds. The same run before arrays were joined took 39 minutes on an idle machine and 16,811 core-seconds |
| memory | 9.6 GB at most over all processes, 2.1 GB in the largest |

The table of arrays is 150 MB and is not in the repository. The files here are what the scripts in `scripts/genome/` printed about it.

| file | made by | what it holds |
| --- | --- | --- |
| `hs1.summary.txt` | `summary.py` | arrays, bases, longest array, time and memory for each sequence; arrays by unit length; the commonest short units |
| `hs1.checks.txt` | `checks.py` | chr21's lines against a run on chr21 alone (all 16,683 identical), and 35 gene slices against a run on the slices alone (827 of 843 arrays identical) |
| `hs1.seams.txt` | `seams.py` | arrays that overlap, arrays reported twice, and touching arrays of one family that were left apart |
| `hs1.compare.txt` | `compare_runs.py` | this run against the run before touching arrays were joined: what joined, what went, what stayed |

Arrays of one family that touch are joined only where a window on the join reads as one array. A sharp array is never joined to a loose one, and a place where the unit turns to the other strand does not read as one array. That leaves 95 touching pairs with a member of 100,000 bases or more.

## Run it again

```bash
python3 scripts/genome/run_genome.py hs1.arrays.tsv hs1.progress.log hs1.mem.tsv hs1.stats.json -- python3 scripts/tandem.py --progress hs1.fa.gz
python3 scripts/genome/summary.py hs1.arrays.tsv hs1.chrom.sizes.txt hs1.progress.log hs1.mem.tsv > hs1.summary.txt
python3 scripts/genome/checks.py hs1.arrays.tsv WORK/chr21.arrays.tsv WORK/genes.arrays.tsv WORK/genes.json > hs1.checks.txt
python3 scripts/genome/seams.py hs1.arrays.tsv > hs1.seams.txt
python3 scripts/genome/compare_runs.py earlier.arrays.tsv hs1.arrays.tsv > hs1.compare.txt
```

`WORK/chr21.arrays.tsv` is written by `scripts/tandem_check.py --chr21 WORK --whole`, and the two `genes` files by `scripts/tandem_check.py --genes WORK`. `scripts/genome/cut_piece.py` cuts one stretch of one sequence out of a FASTA file, to try a place on its own.
