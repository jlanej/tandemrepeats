# tandem.py on a whole genome

`scripts/tandem.py` was run on all of T2T-CHM13v2.0 (UCSC's `hs1.fa.gz`, 3.1 billion bases in 24 sequences) on 25 December 2026, on a laptop with 10 cores.

| | |
| --- | --- |
| arrays | 897,888, of which 565,236 sharp and 332,652 loose |
| bases in arrays | 312.3 million, 10.0% of the genome |
| longest array | 4,235,677 bases at the centromere of chr18, unit 338, joined from 12 pieces |
| time | 34 minutes |
| memory | 9.2 GB at most over all processes, 2.0 GB in the largest |

The table of arrays is 150 MB and is not in the repository. The files here are what the scripts in `scripts/genome/` printed about it.

| file | made by | what it holds |
| --- | --- | --- |
| `hs1.summary.txt` | `summary.py` | arrays, bases, longest array, time and memory for each sequence; arrays by unit length; the commonest short units |
| `hs1.checks.txt` | `checks.py` | chr21's lines against a run on chr21 alone (all 16,776 identical), and 35 gene slices against a run on the slices alone (827 of 843 arrays identical) |
| `hs1.seams.txt` | `seams.py` | arrays that overlap, arrays reported twice, and touching arrays of one family that were left apart |
| `hs1.compare.txt` | `compare_runs.py` | this run against the run of the day before, in which a reading of part of an array could still displace the whole of it: what came, what went, what stayed |

Arrays of one family that touch are joined only where a window on the join reads as one array. A sharp array is never joined to a loose one, and a place where the unit turns to the other strand does not read as one array. That leaves 101 touching pairs with a member of 100,000 bases or more.

An array is not given up to a reading of only a part of it: when the seeds are used up, an array that gave way and is mostly in no array is put back, and the shorter reading stands beside it (`look_again` in `tandem.py`). Beside the run before that was so, 891,636 arrays are the same, 3,817 went and 6,252 came, 21 of them of 100,000 bases or more, and the bases in arrays rose from 310.6 to 312.3 million.

## Run it again

```bash
python3 scripts/genome/run_genome.py hs1.arrays.tsv hs1.progress.log hs1.mem.tsv hs1.stats.json -- python3 scripts/tandem.py --progress hs1.fa.gz
python3 scripts/genome/summary.py hs1.arrays.tsv hs1.chrom.sizes.txt hs1.progress.log hs1.mem.tsv > hs1.summary.txt
python3 scripts/genome/checks.py hs1.arrays.tsv WORK/chr21.arrays.tsv WORK/genes.arrays.tsv WORK/genes.json > hs1.checks.txt
python3 scripts/genome/seams.py hs1.arrays.tsv > hs1.seams.txt
python3 scripts/genome/compare_runs.py earlier.arrays.tsv hs1.arrays.tsv > hs1.compare.txt
```

`WORK/chr21.arrays.tsv` is written by `scripts/tandem_check.py --chr21 WORK --whole`, and the two `genes` files by `scripts/tandem_check.py --genes WORK`. `scripts/genome/cut_piece.py` cuts one stretch of one sequence out of a FASTA file, to try a place on its own.
