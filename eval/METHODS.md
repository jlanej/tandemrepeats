# How it was counted

This belongs to [README.md](README.md).

Two kinds of statement are kept apart in the report. What the sequence settles: is a base the same as the base L further on. What another reading says: Tandem Repeats Finder, RepeatMasker and the centromere satellite annotation, as UCSC serves them, are other readings of the same bases and not the truth.

The scan behind figure 1 took 13 minutes on 6 cores (1.1 hours of work), on a machine that other jobs were using. The rest takes seconds to minutes.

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
samtools faidx GENOME.fa chr21 > WORK/chr21.fa && mkdir -p WORK/raised      # one chromosome whole, for what a raised limit costs and changes:
python3 scripts/tandem.py --max-period 10000 --processes 5 WORK/chr21.fa > WORK/raised/chr21.max10000.tsv
python3 scripts/tandem.py WORK/chr21.fa > WORK/chr21.arrays.tsv             # the detector as it is, to set beside the rows of ARRAYS.tsv for chr21
python3 scripts/eval/figdata.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS --list LONG.tsv --map-table MAP.tsv --raised chr21:10000:WORK/raised/chr21.max10000.tsv:SECONDS:GB
python3 scripts/eval/check.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS --map-table MAP.tsv   # the main numbers again, from intervals alone
Rscript scripts/eval/figures.R WORK/fig eval && python3 scripts/eval/report.py WORK/fig/numbers.json eval
```

What the commands read, and where it comes from:

- `GENOME.fa`: T2T-CHM13v2.0 as UCSC serves it (`hs1.fa.gz`), unpacked, with its samtools index beside it (`samtools faidx`).
- `ARRAYS.tsv`: the table `tandem.py` wrote for that genome. `hs1.arrays.tsv.gz` of the repository's release, unpacked, is that table.
- `MAP.tsv`: `map.arrays.tsv.gz` of the same release, unpacked.
- `TRACKS`: the folder `tracks` that `scripts/map/tracks.py` fills from UCSC, about 115 MB.
- `LONG.tsv`: the `long.tsv` that `scripts/map/long.py` writes while the map is built. It is not in the release; [docs/repeat_map/README.md](../docs/repeat_map/README.md) has the commands that make it.
- `WORK`: any folder with 10 GB free. `SECONDS` and `GB`: the time on the clock and the largest memory of the run with the raised limit, as the system's `time` gives them.

The scripts need Python 3.10 or later with `numpy`, a C compiler and `samtools`; the figures need R with `ragg` and `jsonlite`. The scripts of `scripts/eval` fetch nothing themselves.

## The build, and which detector

The report is one build, made on 30 December 2026 by the commands above from a fresh clone of the repository: the genome unpacked anew from UCSC's file and the two tables from the release's, an empty `WORK`, the loops compiled anew, and `scripts/tandem.py` at commit `450fbf6`, a mend made that day. `TRACKS` and `LONG.tsv` came from a build of the map made before. `check.py` held.

The table of arrays is the released one, which the detector wrote before that mend. Before the mend a run stopped with an error when two seeds on its heap were alike in every part but the last, one of them what was left of a sharp array and the other not. The mend gives the two an order and changes nothing else, so a run that finished gives the same table with either file. It was seen here too: the other strand of chr21, chr21 with the raised limit and the made-up arrays had also been run with the file before the mend, and each came out the same. And chr21 read by the mended file, `WORK/chr21.arrays.tsv`, is the 16,776 rows the released table has for it, byte for byte.

## What a length means in each count

- **The strict reading (figures 1 and 2)** is taken at one L at a time, with no neighbouring length. An equal base counts +1 and an unequal one -32, so more than 32 of every 33 bases of a stretch are equal; a stretch is kept when 1.9 L bases or more are compared, 25 at the least. A base takes the shortest L of the stretches that hold it, and a run of bases in no array, or a repeat with a longer unit, is named by the L that more of its bases took than any other. In the hole on chr1, 69.9% of the bases equal the base 1,775 further on and 38.1% the base 1,776 further on; in the first 30,000 bases of the array after it, 37.2% and 55.1%. Of the 10,834 bases there that the strict reading has in no array, 9,892 lie in stretches that repeat every 1,775 and 942 only in one that repeats every 468. The 11.5 Mb at an L over 2,000 in no array lie in 81 repeats that are less than half inside arrays (8.7 Mb), 5 of them ribosomal DNA, and in 509 that are half to nine tenths inside (2.8 Mb).
- **The shares of `periods.py` (figure 3)** are taken at one L too: of the bases of a window that have a base L further on inside it, the share equal to that base. A step is a length whose share beats every shorter one by 3 points, or by three standard errors of a share of one half where that is more (under 6 points in an array of 1,000 bases), and stands 10 points above what two bases of the window share by chance.
- **The reported unit is given three allowances** in those counts, and the tables show them (columns `share_at_period`, `share_within_one_base`, `length_beside`). A last step within 3% of the unit, 2 bases at the least, counts as the unit: of the 108.1 Mb counted so, the last step is the unit to the base in 100.1 Mb, one or two bases off in 6.3 Mb and further off in 0.2 Mb. What a longer or shorter length is compared with is the best share at the unit's length or one base either side of it (for a unit under 20 bases, at its own length alone), since a unit's length is not always the commonest distance between its copies. And where another length within 5% of the unit has a share 10 points above that, it stands in for the unit, in the class and in the comparison: 371 windows, 3.5 Mb, of which 1.4 Mb then count as the last step being the unit, 0.6 Mb as a longer length, 1.3 Mb as a shorter part and 0.2 Mb as nothing said. With the share at the unit's own length and no stand-in, the 108.1 Mb is 107.4 Mb and the 56.2 Mb is 57.3 Mb.
- **The beta satellite array of the report**, chr21:571,605-963,262: the length that stands in for its unit is 1,974 in 5 and 1,973 in 2 windows. For the stretch read alone, `tandem.py` was given it with 20,000 bases either side and its usual limit; the array it gave is chr21:564,977-959,440. The table's note for the array is "long: unit and units from 5,715 bases in the middle; also repeats every 69". Over the whole array 44.5% of the bases equal the base 1,905 further on and 51.7% the base 1,974 further on, the best length within 5% of the unit. On the other strand it is 2 arrays, chr21:564,759-682,341 with a unit of 68 and chr21:682,345-963,331 with a unit of 1,973; all but 3 of its 391,658 bases are in arrays either way.
- **A shorter last step.** A unit can have a higher share than the last step and still be no step: it has to beat every shorter length by a step, and it may be ahead by less than that, or a length between the two may come close to it. Of the 33.2 Mb whose last step is a whole part of the unit, the last step has the higher share, or the same, in 31.7 Mb. In the 785 arrays too long to align whole, the last step is the unit, counted the same way, in 68.3 Mb of 154.8 Mb.
- **Beside Tandem Repeats Finder**, a base is compared with the base one unit before it, at that length alone, the unit being that of the record with the highest score there. 35% is the line drawn: where neither reading has a repeat, 27.2% of the bases equal the base that far before. With one base either side of the unit tried as well, 191 of the 211 runs stay under the line, not 195. Of the 42.2 Mb that only `tandem.py` has, 6.2 Mb are in arrays with sharp ends.
- **On the made-up arrays**, a way of reading names the set, the pair or the unit when the length it gives is within 3% of the planted one, 2 bases at the least, and a multiple of the set when it is within 1% of one (figure 4). For the long units of figure 2, a stretch of the strict reading counts when its L is within 1% of the planted unit, and an array of `tandem.py` when its unit is within 2%. On the 521 plain sets, `tandem.py`'s own note "units come in sets" fires in 4, since it asks that units be the same letter for letter, and with neighbouring lengths pooled the last step names the set in 492.
- **In the table of long units**, pieces that touch and whose units are within 5% of one another are one array, under the unit of the longest piece.
- **Two annotations of the satellites.** RepeatMasker marks each copy it can lay against the model of a family, 6.95 Mb of beta satellite; the centromere satellite annotation marks stretches, 8.61 Mb for beta satellite. So the two give different shares in arrays: by RepeatMasker 83.4% of beta satellite and 99.9% of alpha satellite, by the centromere annotation 67.5% and 97.3%. The report names the annotation wherever such a share stands. Ribosomal DNA is what the centromere satellite annotation marks as `rDNA`.
- **Arrays with a unit of one alpha satellite monomer or several** ([FIELD.md](FIELD.md)): the unit is set beside the nearest multiple of 171, k x 171 with k the unit over 171, rounded, and 1 at the least, and the array counts when the two differ by no more than 2% of that multiple: 6,726 arrays, 91.2 Mb. Alpha satellite in the satellite track is its kinds `hor`, `dhor` and `mon`, 85.67 Mb, of which 83.34 Mb are in any array and 83.29 Mb in those. Each base counts once.
- **On the other strand (figure 6)**, "the same" is the same first base, last base and unit length, to the base. An array that differs is set beside the array of the other run that shares the most bases with it, the first such in that run's table where two share as many. Of the 2,597 that differ, 766 have both ends within 5 bases of its ends, 299 more share nine tenths of both arrays, 1,454 share less, and 78 share no base with any array of the other run.

## What was counted twice

- `check.py` makes the main numbers of figure 1 and of the comparison with Tandem Repeats Finder again from the intervals alone, sorted and merged, where `gaps.py` uses one entry for every base: bases in arrays, bases the strict reading has, those within reach and in no array, those beyond reach and in no array, bases Tandem Repeats Finder has and those of them in no array. All agree to the base.
- The fast loop of the scan gives the same records as a plain loop, base by base, on pieces of the genome and on made-up sequence; the shares of `periods.py`, which come from a Fourier transform, equal a plain count, on made-up sequence and in windows of the genome: at the last step, at the unit's own length and at the best of that length and one base either side.
- The bases equal to the base one unit of Tandem Repeats Finder before, in the runs of 1,000 bases or more that only it has, are counted again from its track by other code, and come out the same in every run. The shares of the beta satellite array and of the hole on chr1 are plain counts, not the Fourier transform.
- The bases Tandem Repeats Finder has, and those of them in no array, agree with what the map counted by its own code, to the precision it gives.
- The arrays with a unit of one alpha satellite monomer or several, and the alpha satellite of the track in them and in any array, are counted base by base in `figdata.py` and again from merged intervals in `check.py`. All agree to the base.
- The table of long units is looked at again from its pieces by `check.py`: every piece lies in an array whose unit is within 5% of its own, no two arrays are left that touch and have such units, and the bases of the arrays, and those of them in no array of the table, are counted from merged intervals.
- How the table of long units stands to the strict reading (the bases beyond reach in no array that lie in its arrays), and how much of the arrays over two pieces of one kind of element Tandem Repeats Finder has not, are counted base by base in `figdata.py` and again from merged intervals in `check.py`. The bases of those 58,966 arrays are counted once, 26,965,924; their lengths add up to 27,209,358.
- The made-up arrays are their own check: the answer is planted.

## What is not in the report

Other genomes, reads, and whether any of the lengths found mean anything biologically. The strand was tried on chr21 only, and the whole run with a raised limit on chr21 only. The search with a known unit was tried on made-up arrays only.
