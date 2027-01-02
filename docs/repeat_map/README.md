# A map of the tandem repeats of T2T-CHM13

`scripts/tandem.py` found 897,888 tandem repeat arrays in the complete human genome T2T-CHM13v2.0, covering 312.3 Mb with each base counted once. The map lays all of them out to see whether they fall into types, says what the types are, and sets them beside the transposable elements, the segmental duplications, the genes and the annotated satellites of the same genome.

**The map is a web page: <https://jlanej.github.io/tandemrepeats/>.** Its files are in [`docs/`](../) of this repository, and a copy of the repository can serve them:

```bash
cd docs && python3 -m http.server 8000      # then open http://localhost:8000
```

This file is written by `scripts/map/page.py` together with the page, from the same files, so its numbers are the page's numbers. The page has more: every family with three of its arrays drawn base by base, the tables behind each statement, and the sequence wherever two methods differ.

![Every distinct unit of the arrays: units whose bases mostly match lie together](map_units.png)

## What we learned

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

## How the map is made, in six steps

The sequence alone makes the map. The drawings show a real array and two real units.

![The six steps, each with a drawing](map_made.svg)

1. **Find the arrays.** `tandem.py` reads the genome and reports every stretch in which a unit of 1 to about 2,000 bases stands side by side at least 1.9 times: 897,888 arrays.
2. **Read each unit as a circle.** A repeat can be written from any of its bases and on either strand, so each array's unit is closed into a circle with no strand: TAACCC, ACCCTA and GGGTTA are one unit, AACCCT. That leaves 339,661 distinct units.
3. **Count each unit's words.** The words of 3 to 6 bases are counted round the circle, and by those counts each unit's 30 nearest units are found: a quick first look at who might be a relative.
4. **Lay them base against base.** Each unit is laid along each of its nearest, base against base, and the share of bases that match is how alike the two are (each is written out as a repeat, copy after copy, so that unequal lengths can be compared; a base gained or lost counts against). 8,736,056 pairs were measured; the 2,738,477 that are 0.8 alike or more are linked.
5. **Draw the map.** UMAP is given the 15 most alike of each unit's 30 nearest and lays all units out so that these stand together. Near means alike. Farther off, distance means nothing: not between two islands, nor across the large mass, where units change little by little.
6. **Find the families.** A family is a community of the links (Leiden): units with many links among themselves and few to the rest. That gives 4,868 families, and 93,431 units with no link, in no family.

No annotation took part in any step. Four published ones, called tracks below (RepeatMasker, the centromere satellite annotation, segmental duplications and RefSeq genes), are laid over the finished map.

## Three views of the same arrays

The same arrays are in all three views.

- **Which units are alike.** One mark is one distinct unit, and stands for every array that has it: the 897,888 arrays have 339,661 units. Units that read alike, base against base, lie together. A unit that many arrays have gets a slightly larger mark, growing with the number of digits in the count and not with the count, so that no mark hides its neighbours; the 12 units with most arrays are outlined and named on the map with their count. A mark's colour is its unit's length, from blue at 1 base to magenta at 1,000, a tenfold step at a time, so that a faint mark means few marks and not a short unit; the colours were put through a simulation of three kinds of colour blindness (`scripts/map/ramp_check.py`), and neighbouring stops stay 8.2 or more apart in each (OKLab, times 100), on a light screen and on a dark one. Pointing at a mark says its unit and how many arrays have it, and a click leads on to those arrays. Only who is next to whom means anything; how far apart two islands lie does not.
- **How the array is built.** One dot is one array, placed by two things measured on it, unit length across and copies up to begin with.
- **Where the array is.** The chromosomes, each array at its place.

On the page the first view and the chromosomes share the first screen. Pointing at the map lights, on the chromosomes, every array of the marks round the pointer; pointing at a chromosome lights, on the map, the unit of every array in that stretch. A click keeps one unit, with its arrays marked on the chromosomes.

Highlight a family, a stretch of a chromosome, a unit you type or a loop you draw, and the same arrays take a colour in all three views: on the first, the marks of their units.

![Three families in three views](map_views.png)

## What it shows

1. **Few units, many arrays.** With the starting base and the strand of a unit set aside, the 897,888 arrays have 339,661 distinct units. 576,924 arrays (64%) share their unit with another array, and 387,761 (43%) have one of only 366 units of 6 bases or under.
2. **Families.** Each unit was laid base against base along its 30 nearest units by word make-up, 8,736,056 pairs. Pairs 0.8 alike or more are linked (2,738,477 links), and a family is a community of the graph of links: units with many links among themselves and few to the rest. That gives 4,868 families, 67 of them with 100 distinct units or more. A family is not everything its units are linked to: 131,381 links (4.8%) join two families.
3. **The largest families.** By arrays: poly-A and A-rich, 145,737; AAAT, AAT and other A-and-T units, 107,361; AC, 94,286; AG, and runs of A that end in G, 68,272; HSat2 and HSat3 (units built from AATGG), 51,637. By bases, each base counted once: HSat2 and HSat3 (units built from AATGG), 91.3 Mb; alpha satellite, 79.4 Mb; Alu: a whole element as the unit, 15.0 Mb; HSat1A, 13.3 Mb; AACTATATAATATATTATATAT and other AT-rich units, 8.09 Mb. [families.md](families.md) lists the 61 that are described: the 50 with most arrays, the 30 with most bases and those named by hand.
4. **The large satellites come out of the sequence alone.** Starting from the centromere satellite annotation, which took no part: 99.9% of its 70.3 Mb of alpha satellite in higher-order repeats lies inside arrays; 99.8% of its 69.3 Mb of HSat3 lies inside arrays; 99.8% of its 28.7 Mb of HSat2 lies inside arrays; 100.0% of its 13.4 Mb of HSat1A lies inside arrays. Two methods agree there; where they differ is under "Beside the satellite annotation" below.
5. **Tight families and loose ones.** One unit of a family and one of another family are 0.46 alike at the median, which is what "unrelated" comes to on this scale. In 33 of the 61 described families two of the family's own units are 0.75 alike or more (satellites, and repeats inside one kind of transposable element); in 10 they are under 0.65 (families of short, simple units, which are chains in which each unit is like the next).
6. **Two Alu elements side by side read as a repeat, in three ways.** 5 families whose unit is an Alu or a large part of one hold 52,800 arrays. By RepeatMasker's coordinates within each element, which were not used to make the families:
   - Alu: a whole element as the unit: 15,643 of 21,564 arrays (73%) are a whole Alu, then a whole Alu.
   - Alu: a whole element as the unit, mostly AluY: 4,267 of 4,971 arrays (86%) are a whole Alu, then a whole Alu.
   - Alu: the left half as the unit: 11,348 of 14,230 arrays (80%) are the left part of an Alu, then a whole Alu; in 6,408 of those (56%) the cut Alu goes on at the far side of the whole one.
   - Alu: the left half as the unit, mostly AluY: 1,669 of 1,847 arrays (90%) are the left part of an Alu, then a whole Alu; in 1,055 of those (63%) the cut Alu goes on at the far side of the whole one.
   - Alu: the right half as the unit: 7,952 of 10,188 arrays (78%) are a whole Alu, then the right part of an Alu; in 4,461 of those (56%) the cut Alu goes on at the far side of the whole one.

   Where the cut Alu goes on, the "repeat" is one Alu that landed in the middle of another, read at one of its two joins. For the rest nothing is claimed.
7. **Zinc fingers, found with no annotation.** 691 arrays have a unit of 84 bases, each unit coding for one C2H2 zinc finger. That such arrays exist is well known (the finger array of PRDM9 is a textbook minisatellite). What the map adds is that they come out as one family from the sequence alone and that RepeatMasker has nothing at any of them. 533 of its 656 units (81%) spell the spacing of a finger's cysteines and histidines in a frame with no stop, against 53 of 515 other 84-base units (10%); 481 of its 691 arrays overlap the coding sequence of 397 RefSeq genes. The finger array of PRDM9 itself is in another, small family.
8. **Arrays in no family.** 95,024 arrays (10.6%, 19.7 Mb) have a unit that is not 0.8 alike to any of its 30 nearest units. Their units are longer than most (median 36 bases), and RepeatMasker has nothing for 62% of them.

[claims.txt](claims.txt) counts again, by code the rest of the map does not use, what the names of the families say (items 6 and 7, and that the array at each chromosome end is in the AACCCT family).

## Connections

The map was made from the units alone. A **track** is a published annotation of this genome that took no part in it; four are laid over the map: RepeatMasker (interspersed and simple repeats), the centromere satellite annotation, segmental duplications (SEDEF) and RefSeq genes. A **connection** is where the map joins arrays that a track keeps apart or does not name, or parts arrays that a track joins.

Each line counts arrays. **The rate of other arrays** is the number that all other arrays of like unit length would give; unit lengths are taken in four classes, 20 to 39 bases, 40 to 99, 100 to 199 and 200 or more. Several lines are well known; none was checked against the literature, so take each as a pointer to look.

**Reading a line.** A family goes by the name the map shows for it where there is room, or by the start and length of a unit. That unit stands in full under the line, in the family's commonest spelling: most arrays spell their unit a little differently. Over it stands how many arrays have a unit that long.

**The control.** Alike units need not be relatives: units made of the same few bases in much the same order, such as runs of A, are alike too. So up to 40 units of every listed family are spelled backwards (letters in reverse order; not the other strand, which would be the same unit) and placed on the map like new sequence. That keeps what a unit is made of and destroys the rest, so a backward unit should be placed in its family only where make-up is what holds the family together. A family that gets back more than 20% of them is left out of the first two lists: two of the first list were, and none of the second. Only families at least half of whose units are 20 bases or longer were looked at, 3,948 of them: shorter units are alike too easily.

On the page each line colours its groups in every view.

**One family in several genes.** A family with arrays in the coding sequence of three RefSeq genes or more: at least three times as many arrays as expected. Most are known families of genes, found here from the repeats alone. Arrays in segmental duplications are counted with the rest: there the genes are copies of one another, which is why they hold the same repeat. Found: 22; listed: the 12 with most genes.

- **zinc fingers: 397 genes, 84-base unit.** 481 of the 691 arrays of the family "zinc fingers" overlap the coding sequence of 397 RefSeq genes on 20 chromosomes: 356 ZNF, 14 ZFP, 13 ZSCAN, 6 ZKSCAN, and GLI4, KRABD5, LOC122539214, MZF1, RBAK, REPIN1, ZIK1, ZIM3. At the rate of other arrays: about 8 arrays. 59 of the 481 lie in segmental duplications. Read as codons on its other strand, the unit's commonest spelling meets no stop, in that frame of six alone: NQSSNLTKHKIIHTGEKPYKCEECGKAF. That is one C2H2 zinc finger, with C, C, H and H in their places and TGEKP, the link to the next finger. Control for simple sequence: spelled backwards, none of 40 units is placed in the family. The same family is also listed under "zinc fingers: 90 arrays in no track".
- **NPIPB: 13 genes, 42-base unit.** 13 of the 18 arrays of this family overlap the coding sequence of 13 RefSeq genes on 1 chromosome: 11 NPIPB (NPIPB11, NPIPB3, NPIPB9), and LOC124907807, LOC124907808. At the rate of other arrays: fewer than one array. All 13 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 7 units is placed in the family. 6 of the 13 genes also hold a different repeat, listed under "NPIP: 13 genes, 126-base unit". 7 of the 13 genes also hold a different repeat, listed under "NPIPB: 7 genes, 63-base unit".
- **NPIP: 13 genes, 126-base unit.** 13 of the 17 arrays of this family overlap the coding sequence of 13 RefSeq genes on 1 chromosome, all NPIP genes (NPIPA1, NPIPA9, NPIPB5). At the rate of other arrays: fewer than one array. All 13 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 8 units is placed in the family. 6 of the 13 genes also hold a different repeat, listed under "NPIPB: 13 genes, 42-base unit".
- **NBPF: 11 genes, 1,605-base unit.** 18 of the 22 arrays of this family overlap the coding sequence of 11 RefSeq genes on 1 chromosome: 10 NBPF (NBPF1, NBPF15, NBPF9), and LOC124905564. At the rate of other arrays: fewer than one array. All 18 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 22 units is placed in the family.
- **KRTAP10: 11 genes, 126-base unit.** 12 of the 13 arrays of this family overlap the coding sequence of 11 RefSeq genes on 1 chromosome, all KRTAP10 genes (KRTAP10-1, KRTAP10-4, KRTAP10-9). At the rate of other arrays: fewer than one array. 9 of the 12 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 13 units is placed in the family.
- **POTE: 9 genes, 111-base unit.** All 9 arrays of this family overlap the coding sequence of 9 RefSeq genes on 6 chromosomes, all POTE genes (POTEB3, POTEF, POTEM). At the rate of other arrays: fewer than one array. All 9 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 7 units is placed in the family.
- **ZNF: 7 genes, 84-base unit.** 11 of the 15 arrays of this family overlap the coding sequence of 7 RefSeq genes on 5 chromosomes: 6 ZNF (ZNF133, ZNF337, ZNF875), and PRDM9. At the rate of other arrays: fewer than one array. 1 of the 11 lies in a segmental duplication. Control for simple sequence: spelled backwards, none of 15 units is placed in the family.
- **KRTAP5: 7 genes, 30-base unit.** 8 of the 12 arrays of this family overlap the coding sequence of 7 RefSeq genes on 1 chromosome, all KRTAP5 genes (KRTAP5-11, KRTAP5-4, KRTAP5-8). At the rate of other arrays: fewer than one array. 4 of the 8 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 6 units is placed in the family.
- **NPIPB: 7 genes, 63-base unit.** 7 of the 9 arrays of this family overlap the coding sequence of 7 RefSeq genes on 1 chromosome: 5 NPIPB (NPIPB15, NPIPB7, NPIPB9), and LOC124907807, LOC124907808. At the rate of other arrays: fewer than one array. All 7 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 3 units is placed in the family. All 7 genes also hold a different repeat, listed under "NPIPB: 13 genes, 42-base unit".
- **RBMY: 6 genes, 549-base unit.** 6 of the 9 arrays of this family overlap the coding sequence of 6 RefSeq genes on 1 chromosome, all RBMY genes (RBMY1A1, RBMY1D, RBMY1J). At the rate of other arrays: fewer than one array. All 6 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 5 units is placed in the family.
- **NUTM: 6 genes, 45-base unit.** 6 of the 7 arrays of this family overlap the coding sequence of 6 RefSeq genes on 2 chromosomes, all NUTM genes (NUTM2A, NUTM2D, NUTM2G). At the rate of other arrays: fewer than one array. All 6 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 4 units is placed in the family.
- **SPDYE: 6 genes, 75-base unit.** All 6 arrays of this family overlap the coding sequence of 6 RefSeq genes on 1 chromosome, all SPDYE genes (SPDYE1, SPDYE21, SPDYE6). At the rate of other arrays: fewer than one array. All 6 lie in segmental duplications. Control for simple sequence: spelled backwards, none of 3 units is placed in the family.

**Arrays in no track, in one family.** Arrays where no track has anything: no RepeatMasker record over half of the array, no interspersed element touching it, and outside the centromere annotation, every segmental duplication and all coding sequence. That is common: 111,900 arrays, 20,856 of them among the 150,031 with a unit of 40 bases or more (14%). So the count is not the point. The point is that the map joins several such arrays, on different chromosomes, in one family, and often ties them to a known repeat that RepeatMasker has within 400 bases. Listed: a family with four such arrays or more on three chromosomes or more; each array's unit must be 40 bases or longer, and half of the family's units too. Found: 10.

- **zinc fingers: 90 arrays in no track.** No track has anything at 90 of the 691 arrays of the family "zinc fingers", on 19 chromosomes (54 inside a gene, outside its coding sequence). At the rate of other arrays: about 171 arrays. Their units are 78 to 516 bases long; the longest array is chr19:12,239,695-12,241,948 (168 bases × 13.5). Control for simple sequence: spelled backwards, none of 40 units is placed in the family. The same family is also listed under "zinc fingers: 397 genes, 84-base unit".
- **AAAATGAGTCATA… (69 bases): 17 arrays in no track.** No track has anything at 17 of the 23 arrays of this family, on 13 chromosomes (1 inside a gene, outside its coding sequence). At the rate of other arrays: about 6 arrays. RepeatMasker has LTR12F within 400 bases of 15 of the 17. Their units are 68 to 69 bases long; the longest array is chr9:30,091,221-30,091,565 (69 bases × 5). Control for simple sequence: spelled backwards, none of 20 units is placed in the family.
- **AAACCCCCAACCC… (86 bases): 8 arrays in no track.** No track has anything at 8 of the 25 arrays of this family, on 6 chromosomes (1 inside a gene, outside its coding sequence). At the rate of other arrays: about 7 arrays. RepeatMasker has MER41A within 400 bases of 5 and MER41C within 400 bases of 3 of the 8. Their units are 82 to 86 bases long; the longest array is chr4:8,338,891-8,339,098 (86 bases × 2.4). Control for simple sequence: spelled backwards, none of 25 units is placed in the family.
- **SATR2: 16 arrays in no track.** No track has anything at 16 of the 459 arrays of the family "SATR2", on 5 chromosomes (4 inside a gene, outside its coding sequence). At the rate of other arrays: about 110 arrays. RepeatMasker has SATR2 within 400 bases of 12 and (AT)n within 400 bases of 4 of the 16. RepeatMasker names 288 of the 443 other arrays of the family SATR2. Their units are 49 to 353 bases long; the longest array is chr5:136,283,993-136,286,431 (55 bases × 43.4). Control for simple sequence: spelled backwards, none of 40 units is placed in the family. The same family is also listed under "SATR1: 2 families".
- **AAACAATGGCAGG… (79 bases): 7 arrays in no track.** No track has anything at 7 of the 8 arrays of this family, on 4 chromosomes (4 inside a gene, outside its coding sequence). At the rate of other arrays: about 2 arrays. RepeatMasker has L1MA4 within 400 bases of 4 and L1M3b within 400 bases of 3 of the 7. Their units are 76 to 79 bases long; the longest array is chr10:59,108,842-59,109,130 (79 bases × 3.6). Control for simple sequence: spelled backwards, none of 8 units is placed in the family.
- **AACATATCCACCT… (43 bases): 5 arrays in no track.** No track has anything at 5 of the 18 arrays of this family, on 4 chromosomes (all inside a gene, outside its coding sequence). At the rate of other arrays: about 4 arrays. RepeatMasker has LTR32 within 400 bases of all 5. Their units are 42 to 43 bases long; the longest array is chr6:10,070,861-10,071,350 (42 bases × 11.7). Control for simple sequence: spelled backwards, none of 18 units is placed in the family.
- **AAATAGATAGATG… (47 bases): 4 arrays in no track.** No track has anything at all 4 arrays of this family, on 4 chromosomes (3 inside a gene, outside its coding sequence). At the rate of other arrays: about 1 array. Their units are 47 to 49 bases long; the longest array is chr1:78,367,529-78,367,865 (47 bases × 7.3). Control for simple sequence: spelled backwards, none of 4 units is placed in the family.
- **AACCCAGCAGGAG… (58 bases): 5 arrays in no track.** No track has anything at 5 of the 10 arrays of this family, on 3 chromosomes (2 inside a gene, outside its coding sequence). At the rate of other arrays: about 3 arrays. Their units are 58 to 60 bases long; the longest array is chr17:39,894,022-39,894,669 (60 bases × 10.9). Control for simple sequence: spelled backwards, none of 10 units is placed in the family.
- **AACAAGATGGGCT… (136 bases): 4 arrays in no track.** No track has anything at 4 of the 19 arrays of this family, on 3 chromosomes (1 inside a gene, outside its coding sequence). At the rate of other arrays: about 1 array. RepeatMasker names 8 of the 15 other arrays of the family L1M3a. Their units are 137 to 139 bases long; the longest array is chr9:6,177,976-6,178,619 (138 bases × 4.7). Control for simple sequence: spelled backwards, none of 19 units is placed in the family.
- **AAAACAATTTATG… (171 bases): 4 arrays in no track.** No track has anything at all 4 arrays of this family, on 3 chromosomes (2 inside a gene, outside its coding sequence). At the rate of other arrays: fewer than one array. RepeatMasker has (AT)n within 400 bases of 2 of the 4. Their units are 171 to 174 bases long; the longest array is chr7:88,534,454-88,535,102 (174 bases × 3.8). Control for simple sequence: spelled backwards, none of 4 units is placed in the family.

**Known for one place, found in another.** The unit of the chromosome ends more than 20,000 bases from any end, and a family of an annotated satellite outside the centromere satellite annotation. Found: 4.

- **AACCCT, the repeat of chromosome ends: 161 arrays elsewhere.** AACCCT is the unit of the arrays at the chromosome ends: 49 of the 210 arrays with exactly this unit lie within 20,000 bases of an end. The other 161 do not, 124 of them more than 1,000,000 bases from any end, on 24 chromosomes. Of the 15,686 arrays with another unit of 6 bases, 11 lie that near an end. The longest of the 161: chr3:200,903,916-200,905,755; chrY:22,629,162-22,630,914; chr11:201,435-202,799.
- **HSat2 and HSat3: 599 arrays outside the centromere annotation.** 599 of the 51,637 arrays of the family "HSat2 and HSat3" lie outside the centromere satellite annotation, on 24 chromosomes, all 599 more than 5 Mb from the centromere of their chromosome. RepeatMasker has no record at 229 of the 599. The longest: chr10:18,582,504-18,592,578 (1,510 bases × 6.7); chr20:101,111-109,628 (1,971 bases × 4.3); chr10:18,574,524-18,582,436 (17 bases × 470.8). Control for simple sequence: spelled backwards, none of 40 units is placed in the family.
- **beta satellite: 8 arrays outside the centromere annotation.** 8 of the 854 arrays of the family "beta satellite" lie outside the centromere satellite annotation, on 5 chromosomes, all 8 more than 5 Mb from the centromere of their chromosome. RepeatMasker has BSR/Beta at all 8. The longest: chr4:193,543,792-193,550,013 (68 bases × 91.2); chr10:134,726,715-134,732,936 (68 bases × 91.2); chr18:259,492-265,443 (68 bases × 87.2). Control for simple sequence: spelled backwards, none of 40 units is placed in the family.
- **alpha satellite: 6 arrays outside the centromere annotation.** 6 of the 1,019 arrays of the family "alpha satellite" lie outside the centromere satellite annotation, on 3 chromosomes, all 6 more than 5 Mb from the centromere of their chromosome. RepeatMasker has ALR/Alpha at all 6. The longest: chr2:132,644,406-132,655,864 (171 bases × 66.7); chr2:132,672,869-132,683,006 (171 bases × 59.6); chr2:132,658,451-132,666,890 (171 bases × 49.3). Control for simple sequence: spelled backwards, none of 40 units is placed in the family. The same family is also listed under "ALR/Alpha: 2 families".

**One track name over several families.** A name of RepeatMasker, or of the centromere satellite annotation, whose arrays the map puts in two or three families with next to no link between them (the links between two of them are under 3% of the links inside the smaller): one name over repeats that do not read alike. Found: 5.

- **ALR/Alpha: 2 families.** RepeatMasker names 1,800 arrays ALR/Alpha. The map puts 1,019 of them in the family "alpha satellite" and 489 in the family "alpha satellite, family 2". Links between the two families: 69; inside them: 5,422 and 2,651. The same holds for the name mon. One of these families is also listed under "alpha satellite: 6 arrays outside the centromere annotation".
- **HERVH-int: 2 families.** RepeatMasker names 1,318 arrays HERVH-int. The map puts 570 of them in the family "HERVH" and 406 in the family "AAAGCGGGACTTG… (64 bases)". Links between the two families: 22; inside them: 2,062 and 2,093.
- **LTR12: 2 families.** RepeatMasker names 1,648 arrays LTR12. The map puts 1,410 of them in the family "LTR12" and 205 in the family "LTR12, 103 bases". Links between the two families: 124; inside them: 19,934 and 6,752. The same holds for the names LTR12_v and LTR12D.
- **SATR1: 2 families.** RepeatMasker names 787 arrays SATR1. The map puts 585 of them in the family "SATR1" and 155 in the family "SATR2". Links between the two families: 38; inside them: 4,618 and 2,845. The same holds for the name SATR2. One of these families is also listed under "SATR2: 16 arrays in no track".
- **gsat: 2 families.** The centromere satellite annotation names 227 arrays gsat. The map puts 109 of them in the family "AAAAAAAAAAAAA… (199 bases)" and 32 in the family "AAAACGGGGCCGC… (217 bases)". Links between the two families: 15; inside them: 1,034 and 869.

## The second layer

The tracks of UCSC for this genome were read after the map was made. They place and group nothing: each array gets labels, and where a track and the arrays differ the page shows sequence.

![Where RepeatMasker has each array](map_tracks.png)

### Arrays and transposable elements

597,616 arrays (66.6%) overlap no interspersed element that RepeatMasker has by 30 bases or more (or by half of the array, if it is shorter than 60); 156,747 (17.5%) lie inside one piece of an element; 67,920 (7.6%) run over two or more pieces of one class on one strand, most of them the Alu pairs above; 75,605 (8.4%) are anything else. RepeatMasker gives each piece its place in the element's own consensus, so for the arrays inside one piece the place along the element can be read off. The page has that for 451 kinds of element.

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

A stretch that the annotation has and no array holds was laid against the genome 1 to 10,000 bases further on, and "stands again" means that at some shift at least 0.45 of its bases are the same as the base that far on and that this is at least 0.15 above the median over all shifts. HSat1B is the clearest case: 5.37 Mb of it stands again about 2,400 bases on, so its unit is longer than `tandem.py` looks for, and the arrays hold only a part of each unit. Most of the beta satellite outside arrays (2.28 of 2.73 Mb) does not stand again at all: RepeatMasker reads its copies as a median of 25% away from its consensus, too far apart for a method that lays the sequence against itself.

**Beside Tandem Repeats Finder.** 6.90 Mb of the 277.1 Mb it reports lies outside every array: 3.05 Mb in stretches that touch an array, where its records go on past the array's end, and 3.85 Mb in stretches that touch none, 3.35 Mb of that in stretches of 25 to 199 bases. One stretch of 20,000 bases or more is among it, chr15:16,581,915-16,605,065 (23,151 bases): laid against itself it shows no repeat at any shift up to 10,000 bases, and `tandem.py` given the stretch alone reports no array. Of the 92,335 records of Tandem Repeats Finder that share no base with an array, 79,872 have, by its own numbers, under 1.9 copies, or a score under 30 when the first copy, which always matches itself, is not counted; `tandem.py` reports no array under either.

## Placing a new sequence

`scripts/map/place.py` puts sequence the map has never seen on it: a read, a contig, an insertion, a whole assembly. `tandem.py` finds its arrays, and each array's unit gets one of three answers: **the same unit** as arrays of the map; **alike** to units of the map (0.8 or more, by the same two steps the map was made with), with the family most of its links go to; or **no relative**. A record with no array gets the answer "no array": the map has nothing to say about sequence that does not repeat side by side, and cannot name an interspersed repeat. Each placement carries its chance level: the unit is shuffled 20 times, and read backwards, and the shuffles and the backward reading are placed the same way. Nothing on the map moves; the page can open the file `place.py --json` writes and show the new arrays on the first two views.

```bash
python3 scripts/map/place.py WORK new.fa --json placed.json > placed.tsv
python3 scripts/map/place_demo.py WORK FETCHED          # the demonstration below; fetches 25 MB
```

The page itself places what is pasted into it. A unit, or a repeat written out, is placed by the page's own script, `scripts/map/placing.js`, which goes through every one of the 339,661 units of the map as the making of the map did, so nothing is estimated. Given the same units as `place.py`, it gave the same answer and the same family for all 2,000 units of the map that were taken out and placed as new and for all 1,742 distinct units of the arrays found in long accurate reads of the map's own genome. For any sequence, the page runs `tandem.py` itself in the browser, by Python built for it (Pyodide, kept in `docs/pyodide/` so that nothing is fetched from another site), and it gave the command line's arrays line for line on all 9 test inputs. It takes up to 200,000 bases. It has no compiled part there, so it is slower than on the command line. Ordinary sequence is still quick: under a second for 5,000 and for 20,000 bases, 4 seconds for 100,000 bases of reads. Sequence that is repeat from end to end is not: 41 seconds for 20,000 bases of one satellite, 3 minutes for 200,000 bases of one alpha satellite array, which is as much as the page takes, and 6 minutes for the 132,078 bases of the demonstration, 72% of which lie in arrays. These are the times on the computer it was tried on; the time goes with how much of the sequence is repeat, and with how long its arrays are, not with its length.  `scripts/map/place_check.py` writes the units and what the command line answers for them, and the page, opened with `#check=` and that file after its address, counts how often its own answers are the same.

- **The check.** 2,000 units of the map were taken out one at a time and placed as if new: of the 1,475 in a family, 1,462 (99.1%) came back to their own.
- **Real reads of CHM13 itself**, the one input with a known answer (647 long accurate reads, 13.3 Mb, run SRR11292120): of the 3,423 arrays in the 619 reads whose place on the genome is sure, 2,863 (83.6%) have the very unit of the map's own array at that place and 410 a unit alike to it. The same stretches cut from the assembly, with a read's ends and none of its errors: 3,325 of 3,421 (97.2%). A unit that the map has at one place only named that place for 910 of 926 arrays of the reads.
- **The 36-base repeat in COL18A1 and its surroundings**, in 21 assemblies the map never saw (both haplotypes of ten people, and GRCh38): of 105 arrays, 80 have the same unit as an array of the map, 25 are alike to one, 0 have no relative.
- **The CTTT repeat in DIP2A with 1,000 bases either side**, in 20 assemblies the map never saw (both haplotypes of ten people, and GRCh38): of 40 arrays, 40 have the same unit as an array of the map, 0 are alike to one, 0 have no relative.
- **Chr21 of GRCh38**: 11,336 arrays, found and placed in 67 seconds. 10,441 (92%) have the same unit as an array of the map, 808 (7%) are alike to one, 87 (0.8%) have no relative.
- **The two tests of chance on that chromosome.** Every unit was shuffled 5 times and read backwards, and those were placed by the same steps. Of the placed units of 100 bases and over, 52 of 692 (7.5%) land in the same family when read backwards, and 6 of their 3,460 shuffles (0.2%) do. A shuffle understates how often a family is reached by make-up alone; the backward reading is the one to go by.
- **Mouse.** The major satellite of the mouse (234-base unit), which the human genome does not have, comes out with no relative: the most alike unit of the map is 0.57 alike, as unrelated units are.

Where it goes wrong:

- **"No relative" does not mean new.** Of the 87 arrays of chr21 of GRCh38 with no relative, 64 lie in a stretch that CHM13 chr21 has too, and at 42 of those the map has arrays of its own, with units 0.72 alike to the new one at the median. A repeat whose copies are far from one another is read at one unit length in one assembly and at another in the next.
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
- **Families of short units do not hold still.** The map was made a second time by the same steps, from the table of arrays that `tandem.py` wrote for the same genome before one change to its code: 891,644 arrays are in both, 99.3% of the 897,888 of this map and 99.6% of the 895,453 of the other. Each family of the other map was matched with the family of this map that holds most of its units. Of the 243,913 units that are in a family on both maps, 9,839 (4.0%) are not in the family matched with theirs, and they hold 79,265 of the 800,341 arrays of those units (9.9%). The ones with most arrays: AT (28,345 arrays), AAAG (15,902 arrays), AAAAG (6,579 arrays), AAAAAG (2,616 arrays) and ACAT (2,124 arrays). A family of short units, and its name, is one cut through a continuum that a change in a few arrays in a thousand can move. By unit length:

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
- **One genome.** Nothing here says how an array varies between people; the page of 8 more haplotypes (`docs/genomes.html`) shows where they have more or less of a repeat.
- **Names.** A family's name was given by hand, in `scripts/map/names.tsv`, after reading its sequence and the tracks. The counts and the drawn sequence are the claim.

## Files in this folder

| file | what it is |
| --- | --- |
| `map_units.png` | the first view: one mark per distinct unit, coloured by unit length; the families and the 12 units with most arrays named |
| `map_made.svg` | how the map is made, in six drawings: written by `page.py`, with a real array and two real units |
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
python3 scripts/map/connections.py WORK                  # what the map joins and the tracks keep apart, counted: 1 min
python3 scripts/map/place_demo.py WORK FETCHED           # new sequence placed on the map: 7 min, fetches 25 MB
python3 scripts/map/page.py WORK docs --genomes-meta docs/genomes/meta.json     # the two pages, their data, this file, and the map's numbers in the README at the top;
                                                         # without --genomes-meta, "What we learned" leaves out what the page of more genomes adds
Rscript scripts/map/figure.R WORK docs/repeat_map hs1.chrom.sizes.txt
python3 scripts/map/learned_check.py WORK docs --second OTHER     # the numbers of "What we learned" counted again by other code: 15 s
```

The page's own placing is checked through the page, which takes a browser and about 19 minutes:

```bash
python3 scripts/map/pyodide_files.py docs                           # only if docs/pyodide/ is not there: the five files of Pyodide, its licence and Python's (fetches 6.8 MB)
python3 scripts/map/place_check.py WORK FETCHED docs/check.json     # the units and sequences, and what the command line answers for them: 1 min
cd docs && python3 -m http.server 8000      # then open http://localhost:8000/#check=check.json and save what it offers as WORK/place_check.json
rm docs/check.json && python3 scripts/map/page.py WORK docs --genomes-meta docs/genomes/meta.json      # the page and this file then say what was counted
```

`twice.py` needs a second map of the same genome in a folder of its own (`OTHER`), made by the steps above from another table of arrays; with one map only it is left out, and the page says nothing on that head. The times are from one run on 10 cores. The scripts need Python 3.10 or later with `numpy`, a C compiler (as `tandem.py` does), and R with `uwot`, `igraph`, `data.table`, `jsonlite` and `ragg`. Nothing else is fetched, apart from the five tracks from the UCSC API, the three downloads of the demonstration and, once, the archive of Pyodide and the texts of two licences. `place_demo.py` uses `minimap2` for two of its checks if that is installed; laying reads on the whole genome takes about 17 GB of memory. The pages load nothing from any other site.
