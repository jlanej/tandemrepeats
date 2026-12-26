# A map of the tandem repeats of T2T-CHM13

`scripts/tandem.py` found 897,888 tandem repeat arrays in the complete human genome T2T-CHM13v2.0, covering 312.3 Mb with each base counted once. The map lays all of them out to see whether they fall into types, says what the types are, and sets them beside the transposable elements, the segmental duplications, the genes and the annotated satellites of the same genome.

**The map is a web page: <https://jlanej.github.io/tandemrepeats/>.** Its files are in [`docs/`](../) of this repository, and a copy of the repository can serve them:

```bash
cd docs && python3 -m http.server 8000      # then open http://localhost:8000
```

This file is written by `scripts/map/page.py` together with the page, from the same files, so its numbers are the page's numbers. The page has more: every family with three of its arrays drawn base by base, the tables behind each statement, and the sequence wherever two methods differ.

![Every distinct unit of the arrays, placed by what it is made of](map_units.png)

## Three views of the same arrays

The same arrays are in all three views.

- **What the unit is made of.** One mark is one distinct unit, and stands for every array that has it: the 897,888 arrays have 339,661 units. Units that read alike, base against base, lie together. A unit that many arrays have gets a slightly larger mark, growing with the number of digits in the count and not with the count, so that no mark hides its neighbours; the 12 units with most arrays are named on the map with their count. Pointing at a mark says its unit and how many arrays have it, and a click leads on to those arrays. Only who is next to whom means anything; how far apart two islands lie does not.
- **How the array is built.** One dot is one array, placed by two things measured on it, unit length across and copies up to begin with.
- **Where the array is.** The chromosomes, each array at its place.

Highlight a family, a stretch of a chromosome, a unit you type or a loop you draw, and the same arrays light up in the other two views: on the first, the marks of their units.

![Three families in three views](map_views.png)

## What it shows

1. **Few units, many arrays.** With the starting base and the strand of a unit set aside, the 897,888 arrays have 339,661 distinct units. 576,924 arrays (64%) share their unit with another array, and 387,761 (43%) have one of only 366 units of 6 bases or under.
2. **Families.** Each unit was laid base against base along its 30 nearest units by word make-up, 8,736,056 pairs. Pairs 0.8 alike or more are linked (2,738,477 links), and a family is a community of the graph of links: units with many links among themselves and few to the rest. That gives 4,868 families, 67 of them with 100 distinct units or more. A family is not everything its units are linked to: 131,381 links (4.8%) join two families.
3. **The largest families.** By arrays: poly-A and A-rich, 145,737; AAAT, AAT and other A-and-T units, 107,361; AC, 94,286; AG, and runs of A that end in G, 68,272; HSat2 and HSat3 (units built from AATGG), 51,637. By bases, each base counted once: HSat2 and HSat3 (units built from AATGG), 91.3 Mb; alpha satellite, 79.4 Mb; Alu: a whole element as the unit, 15.0 Mb; HSat1A, 13.3 Mb; AACTATATAATATATTATATAT and other AT-rich units, 8.09 Mb. [families.md](families.md) lists the 61 that are described: the 50 with most arrays, the 30 with most bases and those named by hand.
4. **The large satellites come out of the sequence alone.** Starting from the centromere satellite annotation, which took no part: 99.9% of its 70.3 Mb of alpha satellite in higher-order repeats lies inside arrays; 99.8% of its 69.3 Mb of HSat3 lies inside arrays; 99.8% of its 28.7 Mb of HSat2 lies inside arrays; 100.0% of its 13.4 Mb of HSat1A lies inside arrays. Two methods agree there; where they differ is under "Beside the satellite annotation" below.
5. **Tight families and loose ones.** One unit of a family and one of another family are 0.46 alike in the middle, which is what "unrelated" comes to on this scale. In 33 of the 61 described families two of the family's own units are 0.75 alike or more (satellites, and repeats inside one kind of transposable element); in 10 they are under 0.65 (families of short, simple units, which are chains in which each unit is like the next).
6. **Two Alu elements side by side read as a repeat, in three ways.** 5 families whose unit is an Alu or a large part of one hold 52,800 arrays. By RepeatMasker's coordinates within each element, which were not used to make the families:
   - Alu: a whole element as the unit: 15,643 of 21,564 arrays (73%) are a whole Alu, then a whole Alu.
   - Alu: a whole element as the unit, mostly AluY: 4,267 of 4,971 arrays (86%) are a whole Alu, then a whole Alu.
   - Alu: the left half as the unit: 11,348 of 14,230 arrays (80%) are the left part of an Alu, then a whole Alu; in 6,408 of those (56%) the cut Alu goes on at the far side of the whole one.
   - Alu: the left half as the unit, mostly AluY: 1,669 of 1,847 arrays (90%) are the left part of an Alu, then a whole Alu; in 1,055 of those (63%) the cut Alu goes on at the far side of the whole one.
   - Alu: the right half as the unit: 7,952 of 10,188 arrays (78%) are a whole Alu, then the right part of an Alu; in 4,461 of those (56%) the cut Alu goes on at the far side of the whole one.

   Where the cut Alu goes on, the "repeat" is one Alu that landed in the middle of another, read at one of its two joins. For the rest nothing is claimed.
7. **Zinc fingers, found with no annotation.** 691 arrays have a unit of 84 bases, each unit coding for one C2H2 zinc finger. That such arrays exist is well known (the finger array of PRDM9 is a textbook minisatellite). What the map adds is that they come out as one family from the sequence alone and that RepeatMasker has nothing at any of them. 533 of its 656 units (81%) spell the spacing of a finger's cysteines and histidines in a frame with no stop, against 53 of 515 other 84-base units (10%); 481 of its 691 arrays share bases with the coding sequence of 397 RefSeq genes. The finger array of PRDM9 itself is in another, small family.
8. **Arrays in no family.** 95,024 arrays (10.6%, 19.7 Mb) have a unit that is not 0.8 alike to any of its 30 nearest units. Their units are longer than most (middle 36 bases), and RepeatMasker has nothing for 62% of them.

[claims.txt](claims.txt) counts again, by code the rest of the map does not use, what the names of the families say (items 6 and 7, and that the array at each chromosome end is in the AACCCT family).

## The second layer

The tracks of UCSC for this genome were read after the map was made. They place and group nothing: each array gets labels, and where a track and the arrays differ the page shows sequence.

![Where RepeatMasker has each array](map_tracks.png)

### Arrays and transposable elements

597,616 arrays (66.6%) share under 30 bases with any interspersed element that RepeatMasker has (under half of the array, if it is shorter than 60); 156,747 (17.5%) lie inside one piece of an element; 67,920 (7.6%) run over two or more pieces of one class on one strand, most of them the Alu pairs above; 75,605 (8.4%) are anything else. RepeatMasker gives each piece its place in the element's own consensus, so for the arrays inside one piece the place along the element can be read off. The page has that for 451 kinds of element.

- In some elements most pieces hold an array, at one place along the element: LTR12 (91% of 730 pieces), LTR12E (86% of 1,245 pieces), LTR12_v (77% of 754 pieces), LTR12F (65% of 579 pieces), SVA_D (63% of 1,002 pieces), SVA_C (63% of 588 pieces). There the repeat is part of the element's own sequence.
- Inside an Alu the arrays are the tail of A. The share of pieces that hold one: AluJb 4.5%, AluSx 7.7%, AluY 11.8%, AluYb8 28.0%, AluYa5 33.3%. Pieces of the older kinds are more often incomplete, so these shares are not a clean measure of the tail.

![Where arrays lie along transposable elements](map_elements.png)

### Repeats with a longer unit

`tandem.py` looks for units of up to 2,000 bases. Longer ones were read off UCSC's track of segmental duplications (pairs that lie side by side on one strand: 250 candidates) and each was checked on the sequence: of its 16-base words, what share stands again exactly one unit further on. 144 passed, 24.0 Mb, the pass mark being 15 words in 100, which is what copies about 89% alike give; 108 of them are less than half covered by arrays, 17.9 Mb that no array holds. They are the rings on the second view: the arrays of ribosomal DNA, and among others the repeats that hold BPY2B, TSPY1, NBPF1, CLEC18B, USP17L10, FCGR2A, AMY1C and TUBB8B. A repeat that the track does not report as a pair is not among them.

![Every array by unit length and copies, with the longer units as rings](map_long.png)

### Beside the satellite annotation

Starting from the centromere satellite annotation, with every base counted once:

| the annotation's kind | Mb it has | inside arrays | outside arrays and tested, Mb | stands again within 2,000 bases | stands again further on | does not |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| alpha satellite in higher-order repeats | 70.3 | 70.3 (99.9%) | 0.05 | 0.00 | 0.01 | 0.04 |
| HSat3 | 69.3 | 69.2 (99.8%) | 0.02 | 0.01 | 0.01 | 0.01 |
| HSat2 | 28.7 | 28.6 (99.8%) | 0.02 | 0.00 | 0.01 | 0.00 |
| HSat1B | 15.3 | 9.86 (64.4%) | 5.41 | 0.00 | 5.37 | 0.05 |
| alpha satellite as single monomers | 13.5 | 11.4 (84.3%) | 2.03 | 0.01 | 0.06 | 1.97 |
| HSat1A | 13.4 | 13.4 (100.0%) | 0.00 | 0.00 | 0.00 | 0.00 |
| ribosomal DNA | 9.93 | 2.65 (26.7%) | 6.36 | 0.00 | 0.44 | 5.92 |
| other centromeric satellites | 8.91 | 4.11 (46.1%) | 4.62 | 0.02 | 1.07 | 3.53 |
| beta satellite | 8.61 | 5.81 (67.5%) | 2.73 | 0.00 | 0.45 | 2.28 |
| alpha satellite in diverged higher-order repeats | 1.85 | 1.70 (91.5%) | 0.15 | 0.00 | 0.01 | 0.14 |
| gamma satellite | 0.65 | 0.61 (93.3%) | 0.02 | 0.00 | 0.00 | 0.01 |

A stretch that the annotation has and no array holds was laid against the genome 1 to 10,000 bases further on, and "stands again" means that at some shift at least 0.45 of its bases are the same as the base that far on and that this is at least 0.15 above the middle over all shifts. HSat1B is the clearest case: 5.37 Mb of it stands again about 2,400 bases on, so its unit is longer than `tandem.py` looks for, and the arrays hold only a part of each unit. Most of the beta satellite outside arrays (2.28 of 2.73 Mb) does not stand again at all: RepeatMasker reads its copies as 25% away from its consensus in the middle, too far apart for a method that lays the sequence against itself.

**Beside Tandem Repeats Finder.** 6.90 Mb of the 277.1 Mb it reports lies outside every array; most of that is the edges of arrays that the two draw a few bases apart (5.01 Mb is in stretches under 200 bases). One stretch of 20,000 bases or more is among it, chr15:16,581,915-16,605,065 (23,151 bases): laid against itself it shows no repeat at any shift up to 10,000 bases, and `tandem.py` given the stretch alone reports no array.

## Placing a new sequence

`scripts/map/place.py` puts sequence the map has never seen on it: a read, a contig, an insertion, a whole assembly. `tandem.py` finds its arrays, and each array's unit gets one of three answers: **the same unit** as arrays of the map; **alike** to units of the map (0.8 or more, by the same two steps the map was made with), with the family most of its links go to; or **no relative**. A record with no array gets the answer "no array": the map has nothing to say about sequence that does not repeat side by side, and cannot name an interspersed repeat. Each placement carries its chance level: the unit is shuffled 20 times, and read backwards, and the shuffles and the backward reading are placed the same way. Nothing on the map moves; the page can open the file `place.py --json` writes and show the new arrays on the first two views.

```bash
python3 scripts/map/place.py WORK new.fa --json placed.json > placed.tsv
python3 scripts/map/place_demo.py WORK FETCHED          # the demonstration below; fetches 25 MB
```

The page itself places what is pasted into it. A unit, or a repeat written out, is placed by the page's own script, `scripts/map/placing.js`, which goes through every one of the 339,661 units of the map as the making of the map did, so nothing is estimated. Given the same units as `place.py`, it gave the same answer and the same family for all 2,000 units of the map that were taken out and placed as new and for all 1,742 distinct units of the arrays in the real reads. For any sequence, the page runs `tandem.py` itself in the browser, by Python built for it (Pyodide, kept in `docs/pyodide/` so that nothing is fetched from another site), and it gave the command line's arrays line for line on all 9 test inputs. It takes up to 200,000 bases. It has no compiled part there, so it is slower than on the command line. Ordinary sequence is still quick: under a second for 5,000 and for 20,000 bases, 4 seconds for 100,000 bases of reads. Sequence that is repeat from end to end is not: 41 seconds for 20,000 bases of one satellite, 3 minutes for 200,000 bases of one alpha satellite array, which is as much as the page takes, and 6 minutes for the 132,078 bases of the demonstration, 72% of which lie in arrays. These are the times on the computer it was tried on; the time goes with how much of the sequence is repeat, and with how long its arrays are, not with its length.  `scripts/map/place_check.py` writes the units and what the command line answers for them, and the page, opened with `#check=` and that file after its address, counts how often its own answers are the same.

- **The check.** 2,000 units of the map were taken out one at a time and placed as if new: of the 1,475 in a family, 1,462 (99.1%) came back to their own.
- **Real reads of CHM13 itself**, the one input with a known answer (647 long accurate reads, 13.3 Mb, run SRR11292120): of the 3,423 arrays in the 619 reads whose place on the genome is sure, 2,863 (83.6%) have the very unit of the map's own array at that place and 410 a unit alike to it. The same stretches cut from the assembly, with a read's ends and none of its errors: 3,325 of 3,421 (97.2%). A unit that the map has at one place only named that place for 910 of 926 arrays of the reads.
- **The 36-base repeat in COL18A1 and its surroundings**, in 21 assemblies the map never saw (both haplotypes of ten people, and GRCh38): of 105 arrays, 80 have the same unit as an array of the map, 25 are alike to one, 0 have no relative.
- **The CTTT repeat in DIP2A with 1,000 bases either side**, in 20 assemblies the map never saw (both haplotypes of ten people, and GRCh38): of 40 arrays, 40 have the same unit as an array of the map, 0 are alike to one, 0 have no relative.
- **Chr21 of GRCh38**: 11,336 arrays, found and placed in 67 seconds. 10,441 (92%) have the same unit as an array of the map, 808 (7%) are alike to one, 87 (0.8%) have no relative.
- **The two tests of chance on that chromosome.** Every unit was shuffled 5 times and read backwards, and those were placed by the same steps. Of the placed units of 100 bases and over, 52 of 692 (7.5%) land in the same family when read backwards, and 6 of their 3,460 shuffles (0.2%) do. A shuffle understates how often a family is reached by make-up alone; the backward reading is the one to go by.
- **Mouse.** The major satellite of the mouse (234-base unit), which the human genome does not have, comes out with no relative: the most alike unit of the map is 0.57 alike, as unrelated units are.

Where it goes wrong:

- **"No relative" does not mean new.** Of the 87 arrays of chr21 of GRCh38 with no relative, 64 lie in a stretch that CHM13 chr21 has too, and at 42 of those the map has arrays of its own, with units 0.72 alike to the new one in the middle. A repeat whose copies are far from one another is read at one unit length in one assembly and at another in the next.
- **A placement by chance.** A 28-base unit inside the mouse satellite comes out 0.82 alike to a unit of the human family "AAAT, AAT and other A-and-T units", which it is not. Its chance level says so: 4 of 20 shuffles of it are placed too. Read backwards it lands in the same family, 0.87 alike to one of its units.
- **Short units are placed whatever they come from.** 366 of the 501 units of up to six bases that there can be are on the map, so a short repeat is nearly always "the same unit", in any sequence of any species.
- **In the page it is slower.** The detector has no compiled part there, so sequence that is repeat from end to end takes it minutes where the command line takes seconds. A unit of 2,000 bases takes the page about ten seconds to place, where a short one takes one.

## What was already known

Whether any of this is new was looked into on 25 December 2026 in PubMed, Europe PMC, bioRxiv and by web search; `scripts/map/known.tsv` holds the outcome with its sources, and the page shows it as a table. "Nothing found" is the outcome of a search, not proof.

- **Sorting every repeat unit of a human genome into families by sequence, and laying them all out**: known in part. Not found: families of units of every length, or a layout of all units by sequence, for a human genome.
- **The satellite families of T2T-CHM13 and how much of the genome each holds**: known.
- **Tandem arrays inside transposable elements, and where along the element they lie**: known in part. Not found: a table for every kind of element of where its arrays lie, and of how many of its pieces hold one.
- **Two Alu elements side by side reading as a repeat of about 300, 135 or 170 bases**: known in part. Not found: that the 135-base and 170-base two-copy repeats are the two sides of one Alu landed in the middle of another.
- **Zinc-finger arrays as one family of 84-base repeats**: known in part. Not found: zinc-finger arrays treated as one kind of tandem repeat in a repeat catalogue.
- **Repeats with units over 2,000 bases, and one view of every unit length from one base to over a million**: known in part. Not found: such a view for a complete genome, with copy number, reaching units of hundreds of thousands of bases.
- **Tandem arrays that lie inside segmental duplications**: known in part. Not found: the same count on T2T-CHM13.
- **The repeats inside the ribosomal DNA unit**: known.
- **Placing the repeats of new sequence on such a map, with a chance level for each**: known in part. Not found: every unit of one complete human genome, sorted into families, used as the reference; a chance level given beside each placement together with families made from a graph, or with a map.

## What it cannot show

- **Distances on the first view.** The layout keeps neighbours together and nothing else. The families do not come from the layout.
- **What a link is worth.** A unit is in a family exactly when it has a link. Sequence with no relatives was made from units of the map in two ways, shuffled and read backwards, and put through the map's own steps. Units of 7 to 12 bases: 388 of 400 get a link when shuffled and 387 when read backwards (341 to the very family the unit is in), beside 395 of the units as they are. Units of 40 to 99 bases: 17 of 400 get a link when shuffled and 74 when read backwards (58 to the very family the unit is in), beside 178 of the units as they are. Units of 100 bases and over: 0 of 400 get a link when shuffled and 20 when read backwards (17 to the very family the unit is in), beside 347 of the units as they are. A family of short units says its units are made of the same few bases in much the same order, and so does a family of simple longer units; from 100 bases up nearly every family is a statement about sequence. The shuffle is the more lenient test of the two.
- **Where a family of short units ends.** Short units form one continuum, and its borders are one cut of several that would do as well. The threshold is a choice too: with links at 0.7 alike 36,040 arrays would be in no family, at 0.8 95,024, at 0.9 232,465.
- **Families of short units do not hold still.** The map was made twice, from two tables of arrays of the same genome: 891,644 arrays are in both, 99.3% of the 897,888 of this map and 99.6% of the 895,453 of the other. Each family of the other map was matched with the family of this map that holds most of its units. Of the 243,913 units that are in a family on both maps, 9,839 (4.0%) are not in the family matched with theirs, and they hold 79,265 of the 800,341 arrays of those units (9.9%). The ones with most arrays: AT (28,345 arrays), AAAG (15,902 arrays), AAAAG (6,579 arrays), AAAAAG (2,616 arrays) and ACAT (2,124 arrays). A family of short units, and its name, is one cut through a continuum that a change in a few arrays in a thousand can move. By unit length:

  | unit length, bases | units in a family on both maps | parted from most of their company | arrays of those units on this map | arrays with a unit that parted |
  | --- | ---: | ---: | ---: | ---: |
  | 1 to 6 | 364 | 26 (7.1%) | 387,758 | 56,119 (14.5%) |
  | 7 to 12 | 13,459 | 855 (6.4%) | 91,320 | 10,309 (11.3%) |
  | 13 to 19 | 73,839 | 4,699 (6.4%) | 115,173 | 8,202 (7.1%) |
  | 20 to 39 | 64,807 | 3,304 (5.1%) | 98,001 | 3,649 (3.7%) |
  | 40 to 99 | 26,141 | 450 (1.7%) | 38,899 | 468 (1.2%) |
  | 100 and over | 65,303 | 505 (0.8%) | 69,190 | 518 (0.7%) |

- **Relatives the search missed.** Only the 30 nearest units by word make-up were laid against each unit. Of 200 units in no family, a search of all 339,661 units found a unit 0.8 alike for 67, and for 55 of the same units with their bases shuffled.
- **Counts of arrays are not counts of places.** A satellite reported in pieces counts once a piece. Bases are the steadier measure, each counted once: the arrays' lengths add up to 341.3 Mb and they cover 312.3 Mb.
- **What is inside an array.** An array is placed by its unit, the consensus of its copies. How alike the copies are is on the second view. Higher-order structure is not drawn.
- **What the table of arrays lacks.** Units over 2,000 bases (some are added as rings), repeats under the detector's score floor, and satellite whose copies have drifted far apart.
- **The tracks are other readings.** They were taken as UCSC serves them and not checked. Where a track agrees with a family, two methods agree, and neither is taken as the truth.
- **One genome.** Nothing here says how an array varies between people.
- **Names.** A family's name was given by hand, in `scripts/map/names.tsv`, after reading its sequence and the tracks. The counts and the drawn sequence are the claim.

## Files in this folder

| file | what it is |
| --- | --- |
| `map_units.png` | the first view: one mark per distinct unit, shaded by unit length; the families and the 12 units with most arrays named |
| `map_views.png` | three families picked out in all three views |
| `map_tracks.png` | the first view eight times, with the units of the arrays of one RepeatMasker kind picked out in each |
| `map_long.png` | every array by unit length and copies, with the longer units as rings |
| `map_elements.png` | where arrays lie along the transposable elements that most often hold one |
| `families.md` | the 61 described families: counts, how alike their units are, what the tracks have there |
| `claims.txt` | what the names of the families say, counted again from the sequence and the tracks |

The pages themselves are `../index.html` and `../families.html`, with their data in `../data/`. The table behind the map is `WORK/map.arrays.tsv`, written when the page is built: one row per array with its place, its measures, its unit (a row of `WORK/units.tsv`), its family, its unit's place on the first view (`map_x`, `map_y`: arrays with one unit have one place) and its labels. It and the table of arrays that `tandem.py` wrote are too large for the repository; they are attached to [its release](https://github.com/jlanej/tandemrepeats/releases) as `map.arrays.tsv.gz` and `hs1.arrays.tsv.gz`.

## Make it again

`ARRAYS.tsv` is what `tandem.py` printed for the assembly (`hs1.arrays.tsv.gz` of the repository's release, unpacked, is that table), `WORK` any folder with about 10 GB free, and `hs1.fa` the assembly unpacked, with `samtools faidx hs1.fa` run on it. `hs1.chrom.sizes.txt` is the assembly's list of sequence names and lengths.

```bash
python3 scripts/map/selfcheck.py                         # what the two measures do, each statement tested: under a second
python3 scripts/map/features.py ARRAYS.tsv WORK          # units and their word counts: 1 min
python3 scripts/map/neighbours.py WORK                   # each unit's 30 nearest, by exact search: 18 min
python3 scripts/map/links.py WORK                        # how alike each such pair is, base against base: 5 min
Rscript scripts/map/layout.R WORK                        # the layout and the families: 2 min
python3 scripts/map/tracks.py WORK --sizes hs1.chrom.sizes.txt     # five UCSC tracks, fetched once: 115 MB
python3 scripts/map/labels.py WORK --sizes hs1.chrom.sizes.txt     # what the tracks have at each array
python3 scripts/map/groups.py WORK hs1.fa --names scripts/map/names.tsv     # the families described, arrays drawn
python3 scripts/map/elements.py WORK --sizes hs1.chrom.sizes.txt   # arrays along transposable elements
python3 scripts/map/long.py WORK hs1.fa --sizes hs1.chrom.sizes.txt        # repeats with a longer unit
python3 scripts/map/satellites.py WORK hs1.fa            # the arrays beside two annotations of satellites
python3 scripts/map/checks.py WORK                       # full searches; units shuffled and read backwards: 14 min
python3 scripts/map/claims.py WORK --sizes hs1.chrom.sizes.txt > docs/repeat_map/claims.txt
python3 scripts/map/twice.py WORK OTHER                  # only where there is a second map: which units keep their company
python3 scripts/map/place_demo.py WORK FETCHED           # new sequence placed on the map: 7 min, fetches 25 MB
python3 scripts/map/page.py WORK docs                    # the two pages, their data, this file, and the map's numbers in the README at the top
Rscript scripts/map/figure.R WORK docs/repeat_map hs1.chrom.sizes.txt
```

The page's own placing is checked through the page, which takes a browser and about 19 minutes:

```bash
python3 scripts/map/pyodide_files.py docs                           # only if docs/pyodide/ is not there: the five files of Pyodide, its licence and Python's (fetches 6.8 MB)
python3 scripts/map/place_check.py WORK FETCHED docs/check.json     # the units and sequences, and what the command line answers for them: 1 min
cd docs && python3 -m http.server 8000      # then open http://localhost:8000/#check=check.json and save what it offers as WORK/place_check.json
rm docs/check.json && python3 scripts/map/page.py WORK docs         # the page and this file then say what was counted
```

`twice.py` needs a second map of the same genome in a folder of its own (`OTHER`), made by the steps above from another table of arrays; with one map only it is left out, and the page says nothing on that head. The times are from one run on 10 cores. The scripts need Python 3.10 or later with `numpy`, a C compiler (as `tandem.py` does), and R with `uwot`, `igraph`, `data.table`, `jsonlite` and `ragg`. Nothing else is fetched, apart from the five tracks from the UCSC API, the three downloads of the demonstration and, once, the archive of Pyodide and the texts of two licences. `place_demo.py` uses `minimap2` for two of its checks if that is installed; laying reads on the whole genome takes about 17 GB of memory. The pages load nothing from any other site.
