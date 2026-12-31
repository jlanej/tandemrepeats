# Does the detector need more?

`scripts/tandem.py`, the repository's detector of tandem repeat arrays, is set here beside the sequence itself and beside what other methods offer, on T2T-CHM13v2.0: would another way of taking sequence apart find more, or name it better? Every number was counted on 30 December 2026 by the scripts in [`scripts/eval/`](../scripts/eval/), with `tandem.py` and the released table of arrays as they stood that day ([METHODS.md](METHODS.md)); the other methods are in [FIELD.md](FIELD.md).

## The answer

**What the sequence alone settles, the detector finds. How it names a large array is a choice. Nothing here measures arrays that are no repeats.**

The 897,888 arrays hold 312.3 Mb, a tenth of the genome. The sequence was also read strictly, with no alignment and no annotation: a stretch counts when a base equals the base L further on in 97% of its bases, for 2.9 copies of L or more, at that one L, with no base gained or lost. Up to L = 2,000, the longest unit `tandem.py` looks for, that reading has 47.8 Mb, and all but 25,445 of those bases lie inside an array, whatever the array's unit. It is a floor and no truth set: it has 29.0% of the bases in arrays; the rest is found by aligning.

Less settled: the unit reported for a large array is one of several lengths at which it repeats; on the other strand of chr21, 15.5% of the arrays come out with another end or unit length; and 11.5 Mb repeat only at an L over 2,000, in no array. **So to find arrays with units of up to 2,000 it needs no new method.** Two additions are offered as scripts, `long_units.py` and `periods.py`; neither the released table nor the repository's map of repeats uses them. The other methods were read, not run ([FIELD.md](FIELD.md)).

| | what was measured | verdict |
| --- | --- | --- |
| Units over 2,000 bases | Of the 11.5 Mb, 6.7 Mb are ribosomal DNA; 4.4 Mb are at an L of up to 10,000 and 7.1 Mb beyond. `tandem.py` finds such arrays itself once its longest unit is raised. | **Worth adding** as a second table, for units up to 10,000. `long_units.py` gives 307 arrays with 8.6 Mb in no array of the table: 4.4 Mb of the 11.5 Mb, and 4.2 Mb the strict reading has not. A whole-genome run with a higher limit was not done and is left open. |
| The lengths at which a large array repeats | Of the 236.0 Mb in arrays of 1,000 bases or more, 56.2 Mb repeat better at a longer length than at the unit reported, by 10 points or more: of 100 bases, 10 more equal the base that far on. 31.7 Mb repeat as well or better at a shorter length, a whole part of the unit. | **Worth adding** beside the table: `periods.py`, 21 seconds for the genome. |
| What unit and identity mean for a long array | For the 785 arrays too long to align whole (154.8 Mb) they describe 4,000 bases or three units in the middle of the array. | **Worth saying** wherever the table is described; its notes column marks these arrays. No code. |
| Copies far from their unit | `tandem.py` sees an array until its copies are 20 to 30% from the unit, sooner for a longer unit. By RepeatMasker, 1.15 Mb of beta satellite are outside arrays. | **Later.** A search that is given the unit works on made-up arrays; here it could add those 1.15 Mb to the 312.3 Mb. |
| The other strand | On chr21, 15.5% of the arrays come out with another end or unit length when the reverse complement is read; 99.6% of the bases in arrays are in arrays of both runs. | **Leave** the detector as it is. Arrays are to be compared by the bases and units they share, never by their ends. |
| Two neighbouring elements read as a repeat | 58,966 arrays of under three copies over two pieces of one kind of element, 27.0 Mb. | **Leave.** What belongs in a catalogue is a matter of taste, and the map labels them. |
| Hidden-state models, exact repetitions, Fourier spectra | Stretches with no unequal base hold 7.0% of the bases in arrays; the others are in [FIELD.md](FIELD.md). | **Leave.** |
| Tools that read the order of the kinds of unit in a set (a higher-order repeat) | Nothing read suggests they find more arrays. For alpha satellite the centromere annotation of this genome already names the sets. CENdetectHOR's authors report the annotated active one on 23 of 24 chromosomes, in a run given the alpha satellite consensus and only the annotated centromeric regions ([FIELD.md](FIELD.md)). | **Leave** here; **later** for another human genome, given that consensus and the regions to read. |

## Where it stands

![The strict reading beside the arrays](fig1_strict.png)

- **The 25,445 bases.** 10,834 lie in one place, the 13,683 bases between two long arrays at chr1:141,732,488-141,746,170: 9,892 in stretches that repeat every 1,775, one base short of the unit of the array after it (1,776), and 942 only in one that repeats every 468. The other 14,611 are in 1,267 runs, 5 of them of 100 bases or more.
- **Beside Tandem Repeats Finder.** Of its 277.07 Mb, 6.90 Mb is in no array: 3.05 Mb in runs that touch an array, 3.85 Mb in runs that touch none. Of its 1,155,353 records, 92,335 share no base with an array; 79,872 of those fall short of `tandem.py`'s own floor, 1.9 copies and a score of 30 beyond the first copy. Of the other 12,463, only the 14 strongest were given to `tandem.py` alone: none gave an array. In the 211 runs of 1,000 bases or more that only Tandem Repeats Finder has, each base was set beside the base one of its units before: in 195 runs fewer than 35% are equal. Where neither reads a repeat, 27% of the bases equal the base that far before, so 35% is little above chance. `tandem.py` in turn has 42.2 Mb that Tandem Repeats Finder has not: 16.7 Mb of it in the pairs of elements of the table, and 6.2 Mb in arrays with sharp ends.

## Three things tried

### 1. Units over 2,000 bases: `long_units.py`

![Units over 2,000 bases](fig2_long.png)

- **In no array.** Of the 11.5 Mb, 8.7 Mb lie in 81 repeats that are less than half inside arrays, 5 of them ribosomal DNA, and 2.8 Mb in 509 that are half to nine tenths inside. The strict reading is a floor here too: of the 89 repeats of 2.9 copies or more that the map took from the track of segmental duplications, it has half or more of 23.
- **Found.** `long_units.py` gives each place that either reading names to `tandem.py`, its longest unit set just above the unit named. 55 places with a unit over 10,000 are left out: the alignment table grows with the square of the unit, to 24 GB at 45,000. The other 582 give 307 arrays with a unit over 2,000, 16.7 Mb, in 23 minutes on 4 cores.
- **On made-up arrays.** Of 72 with units of 2,500 and 5,000, each copy up to 5% from the unit, it finds all at the planted unit, within 2%, with 99.9% of the planted bases or more.
- **Why not raise the limit for everything.** On chr21 it took 797 seconds and 14.9 GB on 5 cores with the limit at 10,000, and 74 of the 16,776 arrays came out otherwise, the largest satellites among them (1.0 Mb): another table, and another map.

### 2. The lengths at which an array repeats: `periods.py`

![At which lengths an array repeats](fig3_periods.png)

- **How it reads.** A large array is read in windows of about 30,000 bases, a shorter one whole. For every length L, the share is the part of a window's bases that equal the base L further on. A step is a length whose share beats that of every shorter length by 3 points and stands 10 points above chance; the last step is the longest.
- **What counts as the unit** has three allowances ([METHODS.md](METHODS.md)): a last step within 3% of it; the best share at its length or one base either side; and, in 371 windows (3.5 Mb), a length within 5% of it with a share 10 points higher, which stands in for it.
- **Found**, in the 236.0 Mb. The last step is the unit reported in 108.1 Mb: to the base in 100.1 Mb, within 3% in 6.5 Mb more, by a stand-in in 1.4 Mb. A longer length is better by 10 points or more in 56.2 Mb (over 2,000 in 34.8 Mb, within reach in 21.4 Mb) and by 3 to 10 points in 29.9 Mb. The last step is a shorter length, a whole part of the unit, in 33.2 Mb, and in 31.7 Mb of that it repeats as well as the unit or better. In the last 8.7 Mb it is shorter and no whole part, or there is no step. `tandem.py` keeps the shorter of two units unless the longer explains a fifth more, and its table does not show which level it chose. In the 785 arrays too long to align whole, the last step is the unit in 68.3 Mb.
- **One unit 68 bases short.** chr21:571,605-963,262, beta satellite, is reported with a unit of 1,905. In its 13 windows 37% to 52% of the bases equal the base 1,905 further on; in 7 of them 57% to 86% equal the base 1,973 or 1,974 further on. Over the whole array it is 44.5% at 1,905 and 51.7% at 1,974. The table itself shows it: the units it spells there are 1,974 to 2,109 bases long, and the unit it names comes from a sample in the middle. `tandem.py` gives 1,973 when it reads that stretch alone, on the other strand and with its longest unit raised.

![Made-up arrays: which length each way of reading names](fig4_readers.png)

- **On made-up arrays whose units come in sets**, 521 of them, the last step names the set in 419 and one unit in 75: it errs towards the shorter length, so the counts above are floors. The commonest distance between equal words, counted as NTRprism's script does and not by running it, names the set in 516; `periods.py` keeps the steps, which give every level with its share, and writes that distance beside them. Where the kinds of unit come two by two, as in alpha satellite, and the set is the better length, `tandem.py` names the pair in 174 of 240. Its own note "units come in sets" fires in 4 of 521: it asks that units be the same letter for letter.

### 3. A search that is given the unit

![How far copies may be from their unit](fig5_drift.png)

- **Missed.** `tandem.py` lays the sequence against itself, so it sees two copies at twice their distance from the unit. Of made-up arrays of a 171-base unit it holds 99.6% of the bases or more while each copy is up to 15% from the unit, 20% at 25% and 0% at 30%.
- **A search given the unit** lays the sequence against the unit and holds 99% of the bases of the same arrays at 35%. Given the unit read backwards, it kept none of 140.
- **On the genome it would add little.** By RepeatMasker, 1.15 Mb of the 6.95 Mb of beta satellite are outside arrays, and 80,206 bases of the 83.5 Mb of alpha satellite. So the search was not built: it needs a unit for every kind of satellite, and the gain would be small.

## The other strand

![The same sequence read on its other strand](fig6_strand.png)

Read on its reverse complement, chr21 gives the same two ends and unit length for 84.5% of its 16,776 arrays: from 91.6% of those under 100 bases down to 46.3% of those of 1,000 to 9,999 and 55.0% of the 60 longer ones. Of the 2,597 that differ, each set beside the array of the other run that shares the most bases with it, 766 have both ends within 5 bases, 299 more share nine tenths of both arrays, 1,454 share less and 78 share no base with any array of the other run. Nothing here says which reading is right.

There the beta satellite array above is two arrays, with units of 68 and 1,973; all but 3 of its 391,658 bases are in arrays either way.
