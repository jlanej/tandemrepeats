# Does the detector need more?

`scripts/tandem.py` was set beside the sequence itself and beside what the field offers, on T2T-CHM13v2.0, to answer one question: are there sequence decomposition techniques worth adding, or is it doing well? Every number here was counted by the scripts in [`scripts/eval/`](../scripts/eval/). [FIELD.md](FIELD.md) has what the field offers, family by family; [METHODS.md](METHODS.md) how to count everything again.

## The answer

**It is doing well, and it needs no new method.** Within the unit lengths it looks for, its 897,888 arrays hold all but 25,445 of the 47.8 Mb that the strictest reading of the sequence finds. Nothing published since 2023 shows a finder that does this job better, and no one has a truth to score such a claim against. What is worth having can be added beside the table of arrays, without changing it or the map.

| | what was measured | verdict |
| --- | --- | --- |
| Units over 2,000 bases | 11.5 Mb in no array by the strictest reading, 6.7 Mb of it ribosomal DNA. `tandem.py` finds such arrays itself once its longest unit is raised. | **Adopt** as a second table for units up to 10,000: `long_units.py` brings back 435 arrays, 16.7 Mb, 8.6 Mb of it in no array today. Running the whole genome again with a higher limit is **your decision**: it reads the large satellites anew. |
| The lengths at which a large array repeats | Of the 236.0 Mb in arrays of 1,000 bases or more, 56.2 Mb repeat better at a longer length than the reported unit by 10 points or more, and 33.2 Mb as well or better at a shorter one. | **Adopt** as an add-on: `periods.py`, 11 seconds for the genome. |
| What unit and identity mean for a long array | For the 785 arrays too long to align whole (154.8 Mb) they describe 4,000 bases or three units in the middle of the array. | **Say so** wherever the table is described. No code. |
| Copies far from their unit | `tandem.py` sees an array until its copies are 20 to 30% from the unit, sooner for a longer unit. RepeatMasker has 1.15 Mb of beta satellite outside arrays. | **Later.** A search that is given the unit works on made-up arrays; here it could add 0.4% to the repeat bases. |
| One reading whatever the strand | On chr21, 84.5% of the arrays come out the same on the other strand, and 99.6% of their bases are in arrays of both runs. | **Leave** the detector. Compare arrays by the bases and units they share, never by their ends. |
| Two neighbouring elements read as a repeat | 58,966 arrays of under three copies over two pieces of one kind of element, 27.2 Mb. | **Leave.** What belongs in a catalogue is a matter of taste, and the map labels them. |
| Hidden-state models, exact repetitions, Fourier spectra, monomer-string tools | Exact runs hold 7.0% of the bases in arrays; the rest are in [FIELD.md](FIELD.md). | **Leave.** |

## Where it stands

![The strict reading beside the arrays](fig1_strict.png)

- **One miss the sequence settles.** 10 stretches of 100 bases or more are in no array. 5 of them lie in the 13,683 bases between two long arrays, chr1:141,732,488-141,746,170, where 10,834 bases repeat every 1,775, as the array after them does.
- **Beside Tandem Repeats Finder.** 6.90 Mb of its 277.07 Mb is in no array, 3.05 Mb of that touching an array. Of its 92,335 records that share no base with an array, 79,872 are under the floor `tandem.py` sets itself, and 1,737 of the rest score 100 or more (0.40 Mb); of the 14 strongest, given to `tandem.py` alone, none gives an array. Where only Tandem Repeats Finder has 1,000 bases or more (211 runs), a base equals the base one of its units before no more often than chance in 195. `tandem.py` in turn holds 42.2 Mb that Tandem Repeats Finder does not.
- **Why exact methods would not do.** Stretches with no unequal base hold 7.0% of the bases in arrays, the strict reading 29.0%. The rest is found by the alignment the detector already does.

## Three things tried

### 1. Units over 2,000 bases: `tandem.py` itself, with its longest unit raised

![Units over 2,000 bases](fig2_long.png)

- **Missed today.** By the strict reading, 81 repeats with a unit over 2,000 are less than half inside arrays (11.3 Mb, 9.2 Mb of it 5 arrays of ribosomal DNA) and 509 more are held in part (7.8 Mb). That reading is only a floor: of the 89 repeats with 2.9 copies or more that the map took from the track of segmental duplications, it holds half or more of 23.
- **Found.** `long_units.py` gives each place that either reading names to `tandem.py`, with the longest unit set just above the unit named: from 582 places, 435 arrays with a unit over 2,000, 16.7 Mb, of which 8.6 Mb is in no array today.
- **Cost.** 26 minutes on 4 cores. 55 places with a unit over 10,000 are left out (25.3 Mb, ribosomal DNA first): the alignment table grows with the square of the unit, 1.2 GB at 10,000 and 24 GB at 45,000.
- **Wrong where the answer is known.** Of 72 made-up arrays with units of 2,500 and 5,000, each copy up to 5% from the unit, it finds 72 at the planted unit and gives another unit for 0.
- **Why not raise the limit for everything.** The whole of chr21 with the limit at 10,000 took 756 seconds and 13.3 GB on 5 cores, and 74 of its 16,776 arrays came out otherwise, the largest satellites among them (1.0 Mb). That is another table, and the map would have to be made again.

### 2. The lengths at which an array repeats: a spectrum read by its steps

![At which lengths an array repeats](fig3_periods.png)

- **Found.** In 108.1 Mb of the 236.0 Mb the unit reported is the last step. In 56.2 Mb a longer length is better by 10 points of the share or more: 34.8 Mb at a length over 2,000, which `tandem.py` cannot report, and 21.4 Mb at one it could have. This is the judgment the README names, counted: `tandem.py` keeps the shorter of two units unless the longer explains a fifth more. That is a choice, not a fault, but the table does not show which level was chosen.
- **A long array's unit is a sample.** For the 785 arrays too long to align whole, unit, identity and spelling come from 4,000 bases or three units in the middle, as the notes column says. In those arrays the unit is the last step in 68.3 Mb of 154.8 Mb.
- **One unit the sequence does not bear out.** chr21:571,605-963,262, beta satellite, is reported with a unit of 1,905. In its 13 windows 40% to 52% of the bases equal the base 1,905 further on; at 1,973 or 1,974 it is up to 86%, and `tandem.py` gives 1,973 there when its longest unit is raised.
- **Cost.** 11 seconds for the genome.

![Made-up arrays: which length each way of reading names](fig4_readers.png)

- **Wrong where the answer is known.** On 521 made-up arrays whose units come in sets, the last step names the set in 419 (492 with neighbouring lengths pooled) and one unit in 75: it errs towards the shorter length, so the counts above are floors. Where the kinds of unit come two by two, as in alpha satellite, and the set is the better length, `tandem.py` names the pair in 174 of 240. Its own note "units come in sets" fires in 4 of 521: it asks that units be the same letter for letter.

### 3. A search that is given the unit, for copies far from it

![How far copies may be from their unit](fig5_drift.png)

- **Missed today.** `tandem.py` lays the sequence against itself, so it sees two copies at twice their distance from the unit. A made-up array of a 171-base unit is held whole while each copy is up to 15% from the unit; at 25% from it `tandem.py` holds 20% of the bases, and at 30% 0%.
- **Found, and wrong.** Laid against the unit itself, 99% of the bases are held at 35%. The unit read backwards, searched the same way, was kept in 0 of 140 arrays.
- **On the genome it would add little.** RepeatMasker has 6.95 Mb of beta satellite, 1.15 Mb of it outside arrays, and of its 83.5 Mb of alpha satellite 80,206 bases. So the search was not built for the genome: it needs a unit for every family, and the gain does not pay for it yet.

## Found on the way: the strand

![The same sequence read on its other strand](fig6_strand.png)

Of the 2,597 arrays of chr21 that differ, 766 have both ends within 5 bases, 299 more share nine tenths of their bases with one array of the other run, 1,454 are cut differently, and 78 are found on one strand only. The record has the same for context: 16 of 843 arrays in 35 gene slices differ between a run on the slice and the run on the genome. Nothing here says which reading is right; it says that two arrays are to be compared by the bases and the unit they share.
