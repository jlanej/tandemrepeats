# tandemrepeats

Exploratory work on tandem repeats: finding arrays in any sequence whether or not their copies are exact, and seeing what a whole genome holds. It began inside [dotdot](https://github.com/jlanej/dotdot), a dot plot viewer, and moved here because it is a subject of its own. None of it is finished software. Each part says what it was checked against and where it is still weak.

Everything is Python 3.10 or later with the standard library only. A C compiler makes `tandem.py` fast.

## A detector for tandem repeat arrays

`scripts/tandem.py` reads any FASTA file, plain or gzipped, and reports each array it finds: its bounds, the length and consensus of its unit, how many copies it has and how alike they are, and the units that spell it, one letter per kind of unit.

```bash
python3 scripts/tandem.py assembly.fa.gz > arrays.tsv
```

How it works, in short:

- **Seeds.** It marks every offset at which the sequence matches itself for 8 bases in a row.
- **Units.** Around each seed it aligns the sequence to its own unit written end to end, lets bases be gained and lost, takes each column's commonest base as the unit, and repeats until the unit stops changing. A unit that is a shorter unit written twice is reported at the shorter one.
- **Ends.** A forgiving score builds the array. Tandem Repeats Finder's own score then decides whether its ends are `sharp` or only `loose`.
- **Joins.** Touching arrays of one family become one array where a window on the join reads as one, so that a satellite of megabases is one line of output.

Its two inner loops are in `scripts/tandem_core.c`, which it compiles with the system's C compiler the first time it runs and keeps in `~/.cache/tandemrepeats`. Without a compiler it runs in plain Python, ten to sixty times slower, with the same result.

`scripts/tandem_check.py` is its self-check:

```bash
python3 scripts/tandem_check.py                # 14 statements on two loci worked out by hand and a made-up array: no network, a few seconds
python3 scripts/tandem_check.py --genes WORK   # 35 genes with well-known repeats, on T2T-CHM13: 34 come out as expected
python3 scripts/tandem_check.py --chr21 WORK   # all of T2T chr21 against UCSC's track of Tandem Repeats Finder
```

`WORK` is any folder; downloads from UCSC and the detector's output are kept there.

All of T2T chr21 takes under a minute on 10 cores, and the whole T2T-CHM13 genome about 40 minutes in about 10 GB of memory: 895,453 arrays over a tenth of the genome. [docs/genome_run/](docs/genome_run/) has that run.

Still weak:

- A locus is not read identically in every context. Of 843 arrays in 35 gene slices, 16 differ between a run on the slice and the run on the whole genome.
- Its loose arrays include old duplications, such as pairs of Alu elements, that nobody wants in a catalogue of repeats.
- In satellites, whether the unit is the monomer or a set of monomers is a judgment. Alpha satellite comes out at 171, 338 or 340.
- Units over `--max-period` (2,000 by default) are not called.
- It has been set beside Tandem Repeats Finder on one chromosome only. That is a second reading of the same bases and not the truth: the check measures how far two methods agree.

## The whole genome

`scripts/genome/` holds the small scripts used to run `tandem.py` on a whole assembly and look at what came out: one runs it and samples its memory, one summarizes the arrays, one checks the run against runs on parts of the same assembly, one looks for arrays reported twice or left unjoined, and one sets two runs side by side. [docs/genome_run/](docs/genome_run/) has what they printed for T2T-CHM13.

## Two loci with the answers worked out by hand

[testdata/](testdata/) holds two tandem repeats on chr21, each in T2T-CHM13 and in both haplotypes of ten people from HPRC Release 2: a CTTT repeat in *DIP2A*, and a 36-base repeat in *COL18A1* whose alleles run from 577 to 2,659 bases. Both were read base by base before the detector was written, and `tandem_check.py` holds the detector to them.
