# tandemrepeats

Every tandem repeat in a complete human genome, found from the sequence alone, sorted into families, and laid out as a map you can explore and place new sequence on.

- **The map**: <https://jlanej.github.io/tandemrepeats/>, every array of T2T-CHM13 in three linked views.
- **Eight more haplotypes on the same map**: <https://jlanej.github.io/tandemrepeats/genomes.html>, four people beside T2T-CHM13, coloured where they hold more or less of a repeat.
- **How well the detector does, and where it falls short**: [eval/README.md](eval/README.md). Within the unit lengths it looks for, its arrays hold all but 25,445 bases of the 47.8 Mb that the strictest reading of the sequence finds; its limits are the strand, one miss on chr1 and units over 2,000 bases.

![Every distinct unit of the tandem repeat arrays of T2T-CHM13, placed by what it is made of](docs/repeat_map/map_units.png)

The pages' files are in `docs/`. To open them from a copy of this repository:

```bash
cd docs && python3 -m http.server 8000      # then open http://localhost:8000
```

A tandem repeat is a stretch of DNA in which one unit of bases comes again and again, copy after copy. This repository holds:

1. **A detector**, `scripts/tandem.py`, that finds tandem repeat arrays in any FASTA file whether or not their copies are exact.
2. **Its run on a whole genome**, T2T-CHM13v2.0: <!--map:arrays-->897,888<!--/map--> arrays over a tenth of the genome.
3. **A map of all of those arrays**: three linked views, the families the arrays fall into with real sequence drawn for each, and a second layer that sets them beside the transposable elements, segmental duplications, genes and annotated satellites of the same genome.
4. **A way to place new sequence on the map**: the page places a repeat you paste into it, and `scripts/map/place.py` finds the repeats of any sequence; both say what the map has that is like each, and how much that is worth.

It is exploratory work, not finished software. Each part says what it was checked against and where it is still weak.

## The map

[docs/repeat_map/](docs/repeat_map/) is the write-up: what the map shows, what was already known, what it cannot show, five still pictures and the commands that build it. In short:

- The <!--map:arrays-->897,888<!--/map--> arrays have <!--map:units-->339,661<!--/map--> distinct units once a unit's starting base and strand are set aside. Units that read alike, base against base, are linked, and the links sort them into <!--map:families-->4,868<!--/map--> families.
- Families of long units are tight, and match what the annotations call satellites and transposable elements although no annotation was used to make them. Families of short units are one continuum, and so are families of simple longer units: a check with units shuffled and read backwards says what a link is worth at each length.
- Two Alu elements side by side read as a repeat in three ways; a family of 84-base units is the zinc fingers of zinc-finger genes; some transposable elements carry a repeat in most of their copies, at one place along the element.
- Where the arrays and an annotation differ, the page shows the sequence and takes no side.

The page and the write-up are written by one script from the same files, so their numbers agree, and the same script writes the numbers of the map into this file. Nothing on the page is loaded from another site.

## Placing new sequence on it

<!--map:inpage-->
The page itself places what is pasted into it. A unit, or a repeat written out, is placed by the page's own script, `scripts/map/placing.js`, which goes through every one of the 339,661 units of the map as the making of the map did, so nothing is estimated. Given the same units as `place.py`, it gave the same answer and the same family for all 2,000 units of the map that were taken out and placed as new and for all 1,742 distinct units of the arrays found in long accurate reads of the map's own genome. For any sequence, the page runs `tandem.py` itself in the browser, by Python built for it (Pyodide, kept in `docs/pyodide/` so that nothing is fetched from another site), and it gave the command line's arrays line for line on all 9 test inputs. It takes up to 200,000 bases. It has no compiled part there: 4 seconds for 100,000 bases of such reads, 41 seconds for 20,000 bases of one satellite.
<!--/map-->

On the command line:

```bash
python3 scripts/map/place.py WORK new.fa --json placed.json > placed.tsv
```

`new.fa` can be a read, a contig, an insertion or a whole assembly, and `WORK` is the folder the map was built in. Each tandem array of the new sequence gets one answer: its unit is **the same unit** as arrays of the map, or **alike** to units of the map, with the family it links to, or it has **no relative**. A record with no array is told so. Every placement carries its chance level, because for a short unit a link means little: the unit is shuffled, and read backwards, and those are placed by the same steps. A unit whose backward reading lands in the same family owes that family to what it is made of. The page opens `placed.json` and shows the new arrays on the map; nothing on the map moves.

<!--map:placing-->
It was checked on real reads of the map's own genome, the one input with a known answer: of 3,423 arrays in 619 long accurate reads, 84% have the very unit of the map's own array at the place the read comes from and 12% more a unit alike to it. The same stretches cut from the assembly, with a read's ends and none of its errors, hold 3,421 arrays, and 97% of those have the very unit of the map's own array, so the method is steady and most of the difference is in the reads' own bases.

It was also tried on sequence the map never saw: two loci in both haplotypes of ten people, chr21 of GRCh38 (11,336 arrays found and placed in about 70 seconds, 92% with the very unit of an array of the map), and a stretch of mouse satellite, which comes out with no relative, as it should. It also goes wrong in ways the write-up shows with examples: a repeat whose copies are far apart is read at different unit lengths in two assemblies and then comes out with no relative; and a short unit is placed whatever it comes from. It does not name interspersed repeats.
<!--/map-->

## The detector

`scripts/tandem.py` reads any FASTA file, plain or gzipped, and reports each array it finds: its bounds, the length and consensus of its unit, how many copies it has and how alike they are, and the units that spell it, one letter per kind of unit.

```bash
python3 scripts/tandem.py assembly.fa.gz > arrays.tsv
```

How it works, in short:

- **Seeds.** It marks every offset at which the sequence matches itself for 8 bases in a row.
- **Units.** Around each seed it aligns the sequence to its own unit written end to end, lets bases be gained and lost, takes each column's commonest base as the unit, and repeats until the unit stops changing. A unit that is a shorter unit written twice is reported at the shorter one.
- **Ends.** A forgiving score builds the array. Tandem Repeats Finder's own score then decides whether its ends are `sharp` or only `loose`.
- **Joins.** Touching arrays of one family become one array where a window on the join reads as one, so that a satellite of megabases is one line of output.
- **A second look.** Where two arrays read the same bases, one is kept. An array that gave way to a reading of only a part of it is put back once the seeds are used up, and the shorter reading stands beside it.

Its two inner loops are in `scripts/tandem_core.c`, which it compiles with the system's C compiler the first time it runs and keeps in `~/.cache/tandemrepeats`. Without a compiler it runs in plain Python, ten to sixty times slower, with the same result.

`scripts/tandem_check.py` is its self-check:

```bash
python3 scripts/tandem_check.py                # 16 statements on two loci worked out by hand and two made-up arrays: no network, a few seconds
python3 scripts/tandem_check.py --genes WORK   # 35 genes with well-known repeats, on T2T-CHM13: 34 come out as expected
python3 scripts/tandem_check.py --chr21 WORK   # all of T2T chr21 against UCSC's track of Tandem Repeats Finder
```

`WORK` is any folder; downloads from UCSC and the detector's output are kept there. [testdata/](testdata/) holds the two loci, a CTTT repeat in *DIP2A* and a 36-base repeat in *COL18A1* whose alleles run from 577 to 2,659 bases, each in T2T-CHM13 and in both haplotypes of ten people from HPRC Release 2. Both were read base by base before the detector was written.

## The whole genome

All of T2T chr21 takes under a minute on 10 cores, and the whole genome about 35 minutes in about 10 GB of memory. [docs/genome_run/](docs/genome_run/) has what the run printed, and `scripts/genome/` the small scripts that ran it and looked at what came out. The table of arrays is 150 MB and is not in the repository. It is attached to [the repository's release](https://github.com/jlanej/tandemrepeats/releases) as `hs1.arrays.tsv.gz`, beside the table behind the map, `map.arrays.tsv.gz`; the first command in that folder's README makes it again.

## What it cannot show

- <!--map:beside-->Set beside Tandem Repeats Finder, 6.90 Mb of the 277.1 Mb it reports lies outside every array: 3.05 Mb in stretches that touch an array, where its records go on past the array's end, and 3.85 Mb in stretches that touch none, 3.35 Mb of that in stretches under 200 bases, which Tandem Repeats Finder reports as repeats and `tandem.py` does not. One stretch of 20,000 bases or more is among it, chr15:16,581,915-16,605,065 (23,151 bases): laid against itself it shows no repeat at any shift up to 10,000 bases, and `tandem.py` given the stretch alone reports no array.<!--/map-->
- A locus is not read identically in every context. Of 843 arrays in 35 gene slices, 16 differ between a run on the slice and the run on the whole genome.
- Units over `--max-period` (2,000 by default) are not called. The map adds <!--map:rings-->144<!--/map--> such repeats from a track of segmental duplications, each checked on the sequence; there will be others.
- Old satellite whose copies have drifted far apart, such as most of the beta satellite of chrY, is not found: the detector lays the sequence against itself, and those copies are near a consensus and far from one another.
- Its loose arrays include old duplications, such as pairs of Alu elements, that nobody wants in a catalogue of repeats. The map makes them plain and does not remove them.
- In satellites, whether the unit is the monomer or a set of monomers is a judgment. Alpha satellite comes out at 171, 338 or 340.
- Every annotation it is set beside (Tandem Repeats Finder, RepeatMasker, the centromere satellite annotation, SEDEF, RefSeq) is another reading of the same bases and not the truth. The checks measure how far two methods agree.
- Families of short units do not hold still<!--map:twice-->: the map was made a second time, from the table of arrays that `tandem.py` wrote for the same genome before one change to its code. 99.6% of that table's arrays are arrays of this map too, yet 6.4% of the units of under 20 bases parted from most of their family, against 0.8% of the units of 100 bases and over<!--/map-->. A family of short units, and its name, is one cut through a continuum.
- One genome. Nothing here says how a repeat varies between people.

## What you need

- `tandem.py` and its checks: Python 3.10 or later with the standard library only. A C compiler makes it fast.
- The map and `place.py`: also `numpy`, and R with `uwot`, `igraph`, `data.table`, `jsonlite` and `ragg`; `samtools` to index the genome. Building the map takes about 45 minutes and 10 GB of disk. The demonstration of `place.py` uses `minimap2` for two of its checks if it is installed.
- To view the map: any browser from 2023 or later. For a copy of the repository, also a web server for the folder `docs/`.
