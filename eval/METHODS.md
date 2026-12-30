# How it was counted

This belongs to [README.md](README.md).

Two kinds of statement are kept apart in the report. What the sequence settles: is a base the same as the base L further on. What another reading says: Tandem Repeats Finder, RepeatMasker and the centromere satellite annotation, as UCSC serves them, are other readings of the same bases and not the truth.

The scan behind figure 1 took 15 minutes on 6 cores (1.4 hours of work), on a machine that two other jobs were using. The rest takes seconds to minutes.

## The commands

```bash
python3 scripts/eval/check.py                                        # the loops against plain ones, on made-up sequence: seconds
python3 scripts/eval/lagscan.py GENOME.fa WORK                       # where the sequence equals itself L further on, L = 1 .. 60,000
python3 scripts/eval/gaps.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS   # the arrays beside the scan and beside three tracks
python3 scripts/eval/periods.py GENOME.fa ARRAYS.tsv WORK            # at which lengths each large array repeats
python3 scripts/eval/periods.py --planted WORK                       # the same on made-up arrays whose answer is known
python3 scripts/eval/planted.py WORK                                 # made-up arrays: copies far from their unit, and long units
python3 scripts/eval/strand.py GENOME.fa ARRAYS.tsv WORK --name chr21    # tandem.py on the reverse complement
python3 scripts/eval/long_units.py GENOME.fa ARRAYS.tsv WORK --list LONG.tsv     # tandem.py with its longest unit raised, at the known places
python3 scripts/tandem.py --max-period 10000 chr21.fa > WORK/raised/chr21.max10000.tsv   # one chromosome whole, for what that costs and changes
python3 scripts/eval/check.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS   # the numbers of gaps.py again, from intervals alone
python3 scripts/eval/figdata.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS --list LONG.tsv --map-table MAP.tsv --raised chr21:10000:WORK/raised/chr21.max10000.tsv:SECONDS:GB
Rscript scripts/eval/figures.R WORK/fig eval && python3 scripts/eval/report.py WORK/fig/numbers.json eval
```

`GENOME.fa` is the assembly with its samtools index, `ARRAYS.tsv` the table `tandem.py` wrote, `WORK` any folder with 10 GB free, `TRACKS` the folder of UCSC tracks the map fetched, `LONG.tsv` and `MAP.tsv` the map's `long.tsv` and `map.arrays.tsv`. The scripts need `numpy` and a C compiler; the figures need R with `ragg` and `jsonlite`. Nothing is fetched.

## What was counted twice

- `check.py` makes the main numbers of figure 1 and of the comparison with Tandem Repeats Finder again from the intervals alone, sorted and merged, where `gaps.py` uses one entry for every base: bases in arrays, bases the strict reading has, those within reach and in no array, those beyond reach and in no array, bases Tandem Repeats Finder has and those of them in no array. All agree to the base.
- The fast loop of the scan gives the same records as a plain loop, base by base, on pieces of the genome and on made-up sequence; the shares of `periods.py`, which come from a Fourier transform, equal a plain count.
- The bases Tandem Repeats Finder has, and those of them in no array, agree with what the map counted by its own code, to the precision it gives.
- The made-up arrays are their own check: the answer is planted.

## What is not in the report

Other genomes, reads, and whether any of the lengths found mean anything biologically. The strand was tried on chr21 only, and the whole run with a raised limit on chr21 only. The search with a known unit was tried on made-up arrays only.
