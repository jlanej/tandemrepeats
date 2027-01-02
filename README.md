# tandemrepeats

The tandem repeats of a complete human genome, found from the sequence alone, sorted into families, and laid out as a map you can explore and place new sequence on.

- **The map**: <https://jlanej.github.io/tandemrepeats/>, every array of T2T-CHM13 in three linked views.
- **Eight more haplotypes on the same map**: <https://jlanej.github.io/tandemrepeats/genomes.html>, four people beside T2T-CHM13, coloured where they hold more or less of a repeat.
- **An evaluation of the detector**: [eval/README.md](eval/README.md), made to decide what to add to it: what it finds, what it misses, and what other methods offer. Of the 47.8 Mb where the sequence alone shows a repeat with a unit of up to 2,000 bases, all but 25,445 bases lie inside its arrays, which hold 312 Mb in all. The unit it reports for a large array is less steady, and false calls were not measured.

![Every distinct unit of the tandem repeat arrays of T2T-CHM13, units that read alike together](docs/repeat_map/map_units.png)

One mark is one distinct unit, and units that read alike lie together. The islands at the top right are Alu elements that stand side by side: two copies in a row are a tandem repeat here.

A tandem repeat is a stretch of DNA in which one unit of bases comes twice or more in a row, copy after copy. This repository holds:

1. **A detector**, `scripts/tandem.py`, that finds tandem repeat arrays in any FASTA file whether or not their copies are exact.
2. **Its run on a whole genome**, T2T-CHM13v2.0: <!--map:arrays-->897,888<!--/map--> arrays over a tenth of the genome.
3. **A map of all of those arrays**: three linked views, the families the arrays fall into with real sequence drawn for each, and a second layer that sets them beside the transposable elements, segmental duplications, genes and annotated satellites of the same genome.
4. **A way to place new sequence on the map**: the page places a repeat you paste into it, and `scripts/map/place.py` finds the repeats of any sequence; both say what the map has that is like each, and how much that is worth.
5. **Eight more haplotypes on the map**: both haplotypes of four people, each array paired with the array of T2T-CHM13 between the same neighbouring repeats, and three controls that show what is not biology.
6. **An evaluation of the detector**: its arrays beside what the sequence alone settles, beside three published annotations and on made-up arrays whose answer is known, and what other methods would add.

It is exploratory work, not finished software. Each part says what it was checked against and where it is still weak.

## What we learned

<!--map:learned-->
### The shape of repeat space

1. **Two regimes.** Long units form tight islands that match annotated satellites and transposable elements, with no annotation used: of the three largest satellites, alpha satellite in higher-order repeats lies [99.9% in one family](https://jlanej.github.io/tandemrepeats/#shows), and HSat2 (99.7%) and HSat3 (about nine tenths) lie together in another. Short units form one mass whose families shade into one another, and 43% of arrays have a unit of 6 bases or under. [Made again](https://jlanej.github.io/tandemrepeats/#twice) from the table the detector wrote before one change to its code, the map has 6.4% of units under 20 bases in another family, 0.8% of those of 100 or more.

### What a sequence-only catalogue turns up

2. **About 9% of the bases in arrays are not what people mean by a tandem repeat** but [two copies, or parts, of one kind of transposable element side by side](https://jlanej.github.io/tandemrepeats/#elements), mostly Alu. In 45% of the 26,265 arrays with half an Alu as the unit, RepeatMasker has part of an Alu, a whole Alu, then the rest of the first: [one Alu landed inside another](https://jlanej.github.io/tandemrepeats/#shows).
3. **Some repeats are part of something larger.** 91% of [LTR12](https://jlanej.github.io/tandemrepeats/#elements) pieces hold an array. One family of 84-base units is the [C2H2 zinc finger](https://jlanej.github.io/tandemrepeats/#conn-genes): 481 of its 691 arrays lie in the coding sequence of 397 genes (about 8 would at the rate of other arrays with units as long), and RepeatMasker names none.

### What eight more haplotypes of four people add

A pair is an array of T2T-CHM13 and the array at its place in one haplotype. The controls are T2T-CHM13 itself, cut in pieces, cut with half the pieces turned over, or assembled again.

4. **Place is kept, length is not.** Of T2T-CHM13's 810,320 arrays on chromosomes 1 to 22, [76.1% have an array at their place](https://jlanej.github.io/tandemrepeats/genomes.html#measured) in all eight haplotypes, and 40.1% of all 810,320 one of the same length. 29.0% of pairs differ in length, 0.5 to 4.7% in the controls.
5. **How much a repeat varies goes with what it is.** [Pairs that differ in length](https://jlanej.github.io/tandemrepeats/genomes.html#families): AC 51.5%, AT 50.1%, runs of A 42.1%. Zinc fingers (7.0%) and repeats inside Alu (3.4%) or L1 (1.3%) mostly keep their length.
6. **New amounts, not new kinds.** The eight have 200,396 [units not on the map](https://jlanej.github.io/tandemrepeats/genomes.html#measured): 94.2% are 0.8 alike or more to one that is, 11,593 are not. On chromosomes 1 to 22, T2T-CHM13 holds 73.7 Mb of HSat2 and HSat3 (its controls 73.8 to 75.7) and the eight 39.4 to 57.7; the four whose assemblies have no run of N hold 39.4 to 56.2. An assembly that collapsed a satellite or left some of it out shows no N either, and [nothing here tests that](https://jlanej.github.io/tandemrepeats/genomes.html#limits). T2T-CHM13's alpha satellite is within the eight's range.

**Pointers, not checked.** [90 zinc-finger arrays](https://jlanej.github.io/tandemrepeats/#conn-quiet) in no track, 54 of them in a gene outside its coding sequence. [161 telomere-repeat arrays](https://jlanej.github.io/tandemrepeats/#conn-away) away from chromosome ends; 599 HSat2 and HSat3 arrays outside the centromere annotation. [HSat1B](https://jlanej.github.io/tandemrepeats/#satellites) repeats about every 2,400 bases, longer than the detector looks for, so its arrays hold a part of each unit.

**How far to trust it.** The numbers of points 1 to 5 are counted by the builds and again by [`learned_check.py`](https://github.com/jlanej/tandemrepeats/blob/main/scripts/map/learned_check.py), which shares no code with them; those of point 6 it only reads off the page of eight haplotypes. A [literature search](https://jlanej.github.io/tandemrepeats/#known) of 25 December 2026 found points 1 to 3 known in part, but not a layout of all units by sequence, the half-Alu repeats as one Alu inside another, or zinc-finger arrays as one family in a repeat catalogue (PRDM9's finger array is a known minisatellite). Points 4 to 6 were not searched for: that short repeats and satellites differ in length between people is long known, and what is counted here is how much, family by family.
<!--/map-->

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

## Eight more haplotypes

[docs/genomes/](docs/genomes/) is the write-up, and <https://jlanej.github.io/tandemrepeats/genomes.html> the page. Both haplotypes of four people (HG002, YAO, I002C and PAN027) were first turned onto the strand T2T-CHM13 has them on, because `tandem.py` does not read the two strands of a sequence alike, and then read as T2T-CHM13 was. Each of their arrays was paired with the array of T2T-CHM13 that lies between the same neighbouring repeats, and a sample of the pairs was tested against the sequence around them. In short:

- Of the 810,320 arrays of T2T-CHM13 on chromosomes 1 to 22, 76.1% have an array at the same place in all eight haplotypes, and 40.1% one of the very same length in all eight.
- 29.0% of the pairs of an array of T2T-CHM13 and the array at its place in a haplotype differ in length. In the three controls, T2T-CHM13 cut in pieces, cut with half the pieces turned over, and assembled again by a program alone, it is 0.5%, 4.7% and 1.3%.
- The page shows where: family by family on the map, megabase by megabase along the chromosomes, and one array at a time in every genome, with its alleles spelled unit by unit.
- A place to start: the 25-base repeat in intron 18 of *ABCA7* is 2,263 bases long in T2T-CHM13 and from 294 to 5,547 in the eight haplotypes, between the same flanking bases in every one.

The map itself is not made again for them: a unit that T2T-CHM13 does not have is placed on it as any new sequence is.

## The detector

`scripts/tandem.py` reads any FASTA file, plain or gzipped, and reports each array it finds: its bounds, the length and consensus of its unit, how many copies it has and how alike they are, and the units that spell it, one letter per kind of unit.

```bash
python3 scripts/tandem.py assembly.fa.gz > arrays.tsv
```

What it prints, on one of the repository's own test files: the CTTT repeat in *DIP2A* in T2T-CHM13 and in one haplotype of another person, and a run of T in the sequence beside it (the first ten columns, set in line here).

```bash
python3 scripts/tandem.py testdata/chr21_44892893-44893004/flank1kb.fa | cut -f 1-10 | head -5
```

```
name          start     end       bp  period  copies  identity  score  bounds  consensus
CHM13         44892901  44892984  84  4       19.8    94.0      123    sharp   CTTT
CHM13         44893847  44893894  48  1       48.0    89.6      51     sharp   T
NA19240.hap1  39044265  39044355  91  4       21.8    95.6      146    sharp   CTTT
NA19240.hap1  39045218  39045263  46  1       46.0    89.1      67     loose   T
```

`copies` is counted along the unit as the copies are laid against it, so it need not be `bp` over `period`: a copy that gains a base, as the CTTTT among these do, adds a base and no copy.

How it works, in short:

- **Seeds.** It marks every offset at which the sequence matches itself for 8 bases in a row.
- **Units.** Around each seed it aligns the sequence to its own unit written end to end, lets bases be gained and lost, takes each column's commonest base as the unit, and repeats until the unit stops changing. A unit that is a shorter unit written twice is reported at the shorter one.
- **Ends.** A forgiving score builds the array. Tandem Repeats Finder's own score then decides whether its ends are `sharp` or only `loose`.
- **Joins.** Touching arrays of one family become one array where a window on the join reads as one, so that a satellite of megabases is one line of output.
- **A second look.** Where two arrays read the same bases, one is kept. An array that gave way to a reading of only a part of it is put back once the seeds are used up, and the shorter reading stands beside it.

Its two inner loops are in `scripts/tandem_core.c`, which it compiles with the system's C compiler the first time it runs and keeps in `~/.cache/tandemrepeats`. Without a compiler it runs in plain Python, ten to sixty times slower, with the same result.

`scripts/tandem_check.py` is its self-check:

```bash
python3 scripts/tandem_check.py                # 19 statements on two loci worked out by hand, two made-up arrays and two seeds that tie: no network, a few seconds
python3 scripts/tandem_check.py --genes WORK   # 35 genes with well-known repeats, on T2T-CHM13: 34 come out as expected, all but LPA, whose unit of 5,550 bases is over the limit
python3 scripts/tandem_check.py --chr21 WORK   # all of T2T chr21 against UCSC's track of Tandem Repeats Finder
```

`WORK` is any folder; downloads from UCSC and the detector's output are kept there. [testdata/](testdata/) holds the two loci, a CTTT repeat in *DIP2A* and a 36-base repeat in *COL18A1* whose alleles run from 577 to 2,659 bases, each in T2T-CHM13 and in both haplotypes of ten people from HPRC Release 2. Both were read base by base before the detector was written.

## The whole genome

All of T2T chr21 takes under a minute on 10 cores, and the whole genome about 35 minutes in about 10 GB of memory. [docs/genome_run/](docs/genome_run/) has what the run printed, and `scripts/genome/` the small scripts that ran it and looked at what came out. The table of arrays is 150 MB and is not in the repository. It is attached to [the repository's release](https://github.com/jlanej/tandemrepeats/releases) as `hs1.arrays.tsv.gz`, beside the table behind the map, `map.arrays.tsv.gz`; the first command in that folder's README makes it again.

## What the detector finds, and what it does not

[eval/](eval/README.md) was made to decide what to add to the detector. It sets `tandem.py` beside the sequence itself, beside Tandem Repeats Finder, RepeatMasker and the centromere satellite annotation, and beside made-up arrays whose answer is known; [eval/FIELD.md](eval/FIELD.md) has what other methods offer. Its answer: near-exact repeats with units of up to 2,000 bases are in the detector's arrays, all but 25,445 bases of 47.8 Mb, and longer units are missed; the unit and the ends it gives a large array are not steady; false calls were not measured. Nothing measured there calls for a new method to find arrays with units of up to 2,000 bases. Two additions are offered as scripts that nothing else here uses: a table of arrays with units over 2,000 and up to 10,000 bases, and the lengths at which each large array repeats.

## What it cannot show

- <!--map:beside-->Set beside Tandem Repeats Finder, 6.90 Mb of the 277.1 Mb it reports lies outside every array: 3.05 Mb in stretches that touch an array, where its records go on past the array's end, and 3.85 Mb in stretches that touch none, 3.35 Mb of that in stretches under 200 bases, which Tandem Repeats Finder reports as repeats and `tandem.py` does not. One stretch of 20,000 bases or more is among it, chr15:16,581,915-16,605,065 (23,151 bases): laid against itself it shows no repeat at any shift up to 10,000 bases, and `tandem.py` given the stretch alone reports no array.<!--/map-->
- A locus is not read identically in every context. Of 843 arrays in 35 gene slices, 16 differ between a run on the slice and the run on the whole genome.
- Nor on its other strand. Read as its reverse complement, chr21 gives the same two ends and unit length for 84.5% of its 16,776 arrays, and 99.6% of the bases in arrays are in arrays either way. Arrays are to be compared by the bases and the unit they share, not by their ends.
- Of the 25,445 bases that the sequence alone shows to repeat and no array holds, 10,834 are in one place, between two long arrays at chr1:141,732,488-141,746,170, where 9,892 of them repeat every 1,775 bases.
- For the 785 arrays too long to align whole (154.8 Mb), the unit, the identity and the spelling describe 4,000 bases or three units in the middle of the array, and the notes column says so.
- Units over `--max-period` (2,000 by default) are not called. The map adds <!--map:rings-->144<!--/map--> such repeats from a track of segmental duplications, each checked on the sequence; there will be others. By the evaluation's count, 11.5 Mb repeat almost exactly only at a longer length and are in no array.
- Old satellite whose copies have drifted far apart, such as most of the beta satellite of chrY, is not found: the detector lays the sequence against itself, and those copies are near a consensus and far from one another.
- Its loose arrays include old duplications, such as pairs of Alu elements, that many would not want in a catalogue of repeats. The map labels them and does not remove them.
- In satellites, whether the unit is the monomer or a set of monomers is a judgment, and it comes out differently from array to array. Alpha satellite is reported at one monomer (171 or 172 bases) in a third of its bases, at two (338 to 342) in two fifths, and at four to eleven in the rest.
- Every annotation it is set beside (Tandem Repeats Finder, RepeatMasker, the centromere satellite annotation, SEDEF, RefSeq) is another reading of the same bases and not the truth. The checks measure how far two methods agree.
- Families of short units do not hold still<!--map:twice-->: the map was made a second time, from the table of arrays that `tandem.py` wrote for the same genome before one change to its code. 99.6% of that table's arrays are arrays of this map too, yet 6.4% of the units of under 20 bases parted from most of their family, against 0.8% of the units of 100 bases and over<!--/map-->. A family of short units, and its name, is one cut through a continuum.
- The map is made from one genome. The page of [eight more haplotypes](https://jlanej.github.io/tandemrepeats/genomes.html) shows where four people have more or less of a repeat, and has its own list of what it cannot show.

## What you need

- `tandem.py` and its checks: Python 3.10 or later with the standard library only. A C compiler makes it fast.
- The evaluation and the eight more haplotypes: as the map, and the files their write-ups name ([eval/METHODS.md](eval/METHODS.md), [docs/genomes/](docs/genomes/)); the assemblies are ten public files, 8.7 GB, which nothing fetches unasked.
- The map and `place.py`: also `numpy`, and R with `uwot`, `igraph`, `data.table`, `jsonlite` and `ragg`; `samtools` to index the genome. Building the map takes about 45 minutes and 10 GB of disk. The demonstration of `place.py` uses `minimap2` for two of its checks if it is installed.
- To view the pages: any browser from 2023 or later. Their files are in `docs/`; from a copy of this repository, serve that folder:

  ```bash
  cd docs && python3 -m http.server 8000      # then open http://localhost:8000
  ```
