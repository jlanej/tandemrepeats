# Genomes on one map of tandem repeats

The tandem repeats of 8 haplotypes of 4 people, on [the map of the tandem repeats of T2T-CHM13](../index.html), where repeat units that read alike lie together, and beside T2T-CHM13's own. An array is one run of copies of a unit; each array of each genome is paired with the array of T2T-CHM13 between the same neighbouring repeats, and a sample of pairs was tested against the sequence around them. Grey: as much as in T2T-CHM13; blue: less or shorter; red: more or longer. 3 controls, T2T-CHM13 itself read or assembled again, show what is not biology.

**The page is `../genomes.html`.** It is served like the map itself:

```bash
cd docs && python3 -m http.server 8000      # then open http://localhost:8000/genomes.html
```

This file is written by `scripts/samples/build.py` together with the page, from the same counts, so its numbers are the page's numbers.

## The genomes, and where they come from

| shown as | whose | ancestry, or what it is | haplotype | assembly | runs of N | taken from | paper | terms |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T2T-CHM13 | CHM13 | European; a hydatidiform mole | one haplotype, twice over | T2T-CHM13v2.0 | none | UCSC Genome Browser, hs1 | Nurk and others 2022, Science, [doi:10.1126/science.abj6987](https://doi.org/10.1126/science.abj6987); its chrY: Rhie and others 2023, Nature, [doi:10.1038/s41586-023-06457-y](https://doi.org/10.1038/s41586-023-06457-y) | public domain |
| HG002 mat | HG002 | Ashkenazi Jewish | maternal | HG002 Q100 v1.2 | 23,417,769 N in 5 runs: chr13, chr14, chr15, chr21, chr22 | T2T Consortium, the human-pangenomics bucket on Amazon S3 | Hansen and others 2026, Cell, [doi:10.1016/j.cell.2026.06.016](https://doi.org/10.1016/j.cell.2026.06.016) | CC0 |
| HG002 pat | HG002 | Ashkenazi Jewish | paternal | HG002 Q100 v1.2 | 7,634,253 N in 4 runs: chr14, chr15, chr21, chr22 | T2T Consortium, the human-pangenomics bucket on Amazon S3 | Hansen and others 2026, Cell, [doi:10.1016/j.cell.2026.06.016](https://doi.org/10.1016/j.cell.2026.06.016) | CC0 |
| YAO mat | YAO | Han Chinese | maternal | T2T-YAO v2.0 | none | NGDC Genome Warehouse, GWHGEYC00000000.1 | He and others 2023, Genomics Proteomics Bioinformatics, [doi:10.1016/j.gpb.2023.08.001](https://doi.org/10.1016/j.gpb.2023.08.001); Chu and others 2026, The Innovation, [doi:10.1016/j.xinn.2026.101543](https://doi.org/10.1016/j.xinn.2026.101543) | CC0 1.0 |
| YAO pat | YAO | Han Chinese | paternal | T2T-YAO v2.0 | none | NGDC Genome Warehouse, GWHGEYB00000000.1 | He and others 2023, Genomics Proteomics Bioinformatics, [doi:10.1016/j.gpb.2023.08.001](https://doi.org/10.1016/j.gpb.2023.08.001); Chu and others 2026, The Innovation, [doi:10.1016/j.xinn.2026.101543](https://doi.org/10.1016/j.xinn.2026.101543) | CC0 1.0 |
| I002C mat | I002C | Indian, in Singapore | maternal | I002C v0.7 | none | figshare, [doi:10.6084/m9.figshare.28656626.v3](https://doi.org/10.6084/m9.figshare.28656626.v3) | Sarashetti and others 2025, bioRxiv (a preprint), [doi:10.1101/2025.07.12.664550](https://doi.org/10.1101/2025.07.12.664550) | no licence stated |
| I002C pat | I002C | Indian, in Singapore | paternal | I002C v0.7 | none | figshare, [doi:10.6084/m9.figshare.28665698.v3](https://doi.org/10.6084/m9.figshare.28665698.v3) | Sarashetti and others 2025, bioRxiv (a preprint), [doi:10.1101/2025.07.12.664550](https://doi.org/10.1101/2025.07.12.664550) | no licence stated |
| PAN027 mat | PAN027 | African American | maternal | PAN027 v1.1 | 1,394,984 N in 8 runs: chr1 (2), chr13 (2), chr14, chr15, chr19, chr22 | NCBI GenBank, GCA_046332005.3 | Cechova and others 2025, bioRxiv (a preprint), [doi:10.64898/2025.12.14.693655](https://doi.org/10.64898/2025.12.14.693655) | GenBank |
| PAN027 pat | PAN027 | African American | paternal | PAN027 v1.1 | 2,450,994 N in 9 runs: chr4, chr10, chr13, chr14 (2), chr17, chr21, chr22 (2) | NCBI GenBank, GCA_046332035.2 | Cechova and others 2025, bioRxiv (a preprint), [doi:10.64898/2025.12.14.693655](https://doi.org/10.64898/2025.12.14.693655) | GenBank |
| CHM13 assembled again | CHM13 | the same cell line, assembled by a program alone | one haplotype | Verkko v1.0 beta2, HiFi and ONT | none | Zenodo, [doi:10.5281/zenodo.7400747](https://doi.org/10.5281/zenodo.7400747) | Rautiainen and others 2023, Nature Biotechnology, [doi:10.1038/s41587-023-01662-6](https://doi.org/10.1038/s41587-023-01662-6) | public domain |
| CHM13 cut in pieces | CHM13 | the same sequence, cut into pieces | one haplotype | T2T-CHM13v2.0 through cut.py | none | made here by cut.py |  | made here |
| CHM13 cut and half turned | CHM13 | the same sequence, cut into pieces, half of them turned over | one haplotype | T2T-CHM13v2.0 through cut.py | none | made here by cut.py |  | made here |

- **T2T-CHM13.** Its chrY is HG002's, since CHM13 has none.
- **HG002 pat.** Its chrY is the same man's chrY as in T2T-CHM13v2.0, in a later assembly.
- **I002C mat and I002C pat.** The record at figshare states no licence.
- **PAN027 mat and PAN027 pat.** PAN027 is a woman: her paternal haplotype has chrX too, and neither has chrY.

**`tandem.py` was mended before it read PAN027 mat.** On chr16 of PAN027 mat the program stopped: at one place it had two candidates for an array that were alike in all it orders them by, and no rule for which to take first. It now has one. PAN027 mat was read after the mend; T2T-CHM13 and the 10 others on this page were read before it. The mend changes nothing where no two candidates tie: I002C mat and chr21 of T2T-CHM13, read again after it, gave the same tables byte for byte, so the tables read before it stand.

No assembly is copied into this page or into the repository. The page holds, for each genome, where its arrays lie, how long they are and what their units are, and for the arrays chosen for spelling the sequence of those arrays. Each file was checked against the length and the digest its archive gives before anything read it.

## What the page shows

- **The genomes side by side.** One small copy of the map for T2T-CHM13 and for each of the 8 other haplotypes and the controls. Grey is the same as T2T-CHM13; blue is less of it or shorter, red more or longer; purple says how often or how far apart, with no direction. A click puts one genome beside T2T-CHM13 in every view.
- **The map, beside the chromosomes.** The first view of the T2T-CHM13 page, cut into small squares: a square holds the units that lie there. Beside it, each chromosome of T2T-CHM13 with one lane for each genome, in T2T-CHM13's coordinates. Pointing at a square shows on the chromosomes where the arrays of those units lie; pointing at a megabase of a chromosome shows on the map which units its arrays have. Inside a long satellite, where arrays are not paired one by one, a lane is one colour: the amount for the whole stretch.
- **Families, genome by genome, beside the list of arrays.** One row for a family and one column for a genome; and the arrays that are not the same in every haplotype, first those of which the haplotypes have most different lengths.
- **One array in every genome.** Its length in each genome, and for the arrays chosen for it the alleles spelled unit by unit with one alphabet, and the bases between the same flanking bases as in T2T-CHM13, which do not rest on the detector. Repeats inside well-known genes and the two loci of `testdata/` are one click away.
- **Places to start.** A few places chosen from the counts: the satellite that differs most, the gene repeat with the widest range of copies, the inversion that turns most sequence over the haplotypes.

The colour can show three things: the lengths of a genome's arrays, added up, beside T2T-CHM13's; the share of T2T-CHM13's arrays whose array in the genome has another length; and the share of a genome's arrays that have no array of T2T-CHM13 at their place and whose unit T2T-CHM13's own sequence holds there in under a quarter as many exact copies in a row. A family, squares of the map or a stretch of a chromosome chosen in one view is chosen in all.

Two still pictures of it, drawn by `scripts/samples/figure.R` from the page's data with code the page does not use:

![The map of T2T-CHM13 once for each genome: grey where a genome has as much as T2T-CHM13, blue where it has less, red where it has more](genomes_map.png)

![Families down and genomes across: how often the array at a place has another length than in T2T-CHM13](genomes_families.png)

## What was measured

- **Shared.** Of the 810,320 arrays of T2T-CHM13 on chromosomes 1 to 22, 76.1% have an array at the same place in all 8 other haplotypes, and 40.1% have one of the same length to the base in all of them.
- **Differing.** Of the 5,933,029 pairs of an array of T2T-CHM13 and the array at its place in a haplotype, on every chromosome the haplotype has, 29.0% differ in length (1.3% in CHM13 assembled again and 0.5% in CHM13 cut in pieces, which are the same genome as T2T-CHM13); with units of 1 to 6 bases it is 46.7%.
- **In bases, the satellites.** The family "HSat2 and HSat3" holds from 39.4 Mb to 57.7 Mb in the haplotypes of people, on chromosomes 1 to 22; T2T-CHM13 has 73.7 Mb, and its controls 75.7 Mb in CHM13 assembled again and 73.8 Mb in CHM13 cut in pieces. The 4 haplotypes whose assemblies have no run of N hold 39.4 Mb to 56.2 Mb, so for these 4 the lower amount is not in a gap marked with N; "Runs of N in the assemblies" says what holds for the other 4.
- **Units the map lacks.** A haplotype has 46,053 to 59,779 units that are not on the map, 200,396 between them; 94.2% are 0.8 alike or more to a unit of the map and stand beside it, and 11,593 have no relative.
- **Arrays with no partner.** About 65,885 arrays of a haplotype have no array of T2T-CHM13 at their place. Read with no detector, T2T-CHM13's own sequence there holds exact copies of the unit, one after another, about as long as the array's own in 57.1% of those that could be read, and under a quarter as long in 16.7%, 6,583 arrays a haplotype: there the repeat is shorter in T2T-CHM13, or its copies are less alike, or it is not there.

### What is not biology

T2T-CHM13 was cut into pieces at random places and `tandem.py` read the pieces. No base changed, so whatever differs between that reading and the reading of the whole chromosomes is the program's own doing: where a piece ends, which strand it is on, and what stands around a repeat when it is read. Each array of the second reading was taken back to its bases by the known place of its piece, so the two readings are compared by coordinates alone.

**CHM13 cut in pieces**: 1,041 pieces, none of them turned. The whole chromosomes have 897,888 arrays over 312.3 Mb; the pieces have 894,232 over 312.3 Mb.

| arrays of the whole chromosomes | how many | the very same array in the pieces | the same unit, other bounds | a unit alike | read another way | not found |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all arrays | 897,888 | 875,530 (97.5%) | 3,460 | 18,333 | 60 | 505 (0.06%) |
| over 20,000 bases from a cut, piece not turned | 886,681 | 864,789 (97.5%) | 3,366 | 17,993 | 53 | 480 (0.05%) |
| within 20,000 bases of a cut | 11,207 | 10,741 (95.8%) | 94 | 340 | 7 | 25 (0.22%) |

On the same strand the cutting matters almost only inside the longest satellites: 18,941 of the 21,892 arrays that come out differently are on chr1 and chr16, whose megabase arrays the program settles in tiles; on the other chromosomes it is 2,951 of 759,226 (0.39%). Lengths hold better than units: of the 868,155 pairs with the same unit far from a cut, 3,366 (0.39%) differ in length, 3,313 of them by a whole unit or more. The pieces have 1,018 arrays whose unit the map does not have, 911 distinct units: a unit that is not on the map is not thereby new sequence.

Family by family, bases in arrays (each base once): of the 25 families with a megabase or more, 21 differ by under 1 in 100 between the two readings, 1 by 1 to 5 in 100 and 3 by more. The furthest apart is "HSat3 on chrY: long units, second family", 1.33 Mb in the whole chromosomes and 0.15 Mb in the pieces. The families that move are satellites read at one unit length in one reading and at another in the next, which puts their bases in a sister family.

**CHM13 cut and half turned**: 1,041 pieces, 531 of them turned onto the other strand. The whole chromosomes have 897,888 arrays over 312.3 Mb; the pieces have 896,764 over 312.3 Mb.

| arrays of the whole chromosomes | how many | the very same array in the pieces | the same unit, other bounds | a unit alike | read another way | not found |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| all arrays | 897,888 | 809,603 (90.2%) | 10,389 | 64,856 | 7,467 | 5,573 (0.62%) |
| over 20,000 bases from a cut, piece not turned | 437,517 | 423,419 (96.8%) | 1,758 | 12,151 | 17 | 172 (0.04%) |
| over 20,000 bases from a cut, piece turned | 448,666 | 375,737 (83.7%) | 8,426 | 51,845 | 7,351 | 5,307 (1.18%) |
| within 20,000 bases of a cut | 11,705 | 10,447 (89.3%) | 205 | 860 | 99 | 94 (0.80%) |

The strand decides most of it: far from a cut, 3.2% of the arrays come out differently in a piece on the same strand and 16.3% in a piece on the other strand. On the same strand the cutting matters almost only inside the longest satellites: 13,250 of the 14,098 arrays that come out differently are on chr1 and chr16, whose megabase arrays the program settles in tiles; on the other chromosomes it is 848 of 362,521 (0.23%). Lengths hold better than units: of the 809,340 pairs with the same unit far from a cut, 10,164 (1.26%) differ in length, 5,331 of them by a whole unit or more. The pieces have 44,830 arrays whose unit the map does not have, 42,101 distinct units: a unit that is not on the map is not thereby new sequence.

Family by family, bases in arrays (each base once): of the 25 families with a megabase or more, 17 differ by under 1 in 100 between the two readings, 5 by 1 to 5 in 100 and 3 by more. The furthest apart is "HSat3 on chr15: long units", 2.72 Mb in the whole chromosomes and 2.06 Mb in the pieces. The families that move are satellites read at one unit length in one reading and at another in the next, which puts their bases in a sister family.

The controls as the page shows them, set beside T2T-CHM13 exactly as a person's genome is. Each line is the same DNA as T2T-CHM13, so none of what it shows is a difference between people.

| control | arrays | in arrays | arrays of T2T-CHM13 tied to it | of those, an array at the place | with the same unit | of the pairs, the same length | its arrays where T2T-CHM13 has none |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CHM13 assembled again: the same cell line, assembled by a program alone | 855,042 | 281.8 Mb | 822,361 (91.6%) | 814,151 (99.0%) | 812,259 (98.8%) | 803,927 (98.7%) | 10,782 |
| CHM13 cut in pieces: the same sequence, cut into pieces | 894,232 | 312.3 Mb | 872,055 (97.1%) | 853,364 (97.9%) | 851,530 (97.6%) | 849,189 (99.5%) | 13,212 |
| CHM13 cut and half turned: the same sequence, cut into pieces, half of them turned over | 896,764 | 312.3 Mb | 863,764 (96.2%) | 844,060 (97.7%) | 792,962 (91.8%) | 804,109 (95.3%) | 20,258 |

One chromosome is the same DNA in two of these assemblies: CHM13 has no chrY, so T2T-CHM13v2.0 carries the chrY of HG002, and HG002's paternal haplotype here is a later assembly of that same chromosome. Set beside the chrY of the other men, it shows how much of a difference between two assemblies is the person:

| chrY of | arrays of T2T-CHM13 on chrY | tied to it | of those, an array at the place | with the same unit | of the pairs, the same length |
| --- | ---: | ---: | ---: | ---: | ---: |
| HG002 pat: the same man as T2T-CHM13's chrY | 47,536 | 47,536 (100.0%) | 47,069 (99.0%) | 46,898 (98.7%) | 46,437 (98.7%) |
| YAO pat: another man | 47,536 | 42,670 (89.8%) | 22,881 (53.6%) | 18,187 (42.6%) | 15,137 (66.2%) |
| I002C pat: another man | 47,536 | 38,504 (81.0%) | 22,974 (59.7%) | 18,717 (48.6%) | 16,037 (69.8%) |

### Runs of N in the assemblies

Where its makers could not put a stretch together, an assembly has a run of the letter N. `gaps.py` counted them in each assembly: 26, in 4 of the 8 haplotypes; T2T-CHM13, its 3 controls and the other 4 haplotypes have none. A run marks a gap and need not measure it: 11 of the 26 are exactly 5,000 or 1,000,001 N long, a placeholder; HG002's are of uneven length, and what they measure is its makers' to say. No run of N does not mean whole: an array that was collapsed or left out shows none.

| haplotype | N | runs of N | HSat2 and HSat3, chromosomes 1 to 22 | of that, on the short arms of chr13, chr14, chr15, chr21 and chr22 |
| --- | ---: | ---: | ---: | ---: |
| T2T-CHM13 | 0 | 0 | 73.7 Mb | 13.0 Mb |
| HG002 mat | 23,417,769 | 5 | 57.7 Mb | 13.9 Mb |
| HG002 pat | 7,634,253 | 4 | 56.9 Mb | 11.4 Mb |
| YAO mat | 0 | 0 | 39.4 Mb | 10.5 Mb |
| YAO pat | 0 | 0 | 46.4 Mb | 11.2 Mb |
| I002C mat | 0 | 0 | 56.2 Mb | 8.05 Mb |
| I002C pat | 0 | 0 | 54.3 Mb | 14.8 Mb |
| PAN027 mat | 1,394,984 | 8 | 45.6 Mb | 12.1 Mb |
| PAN027 pat | 2,450,994 | 9 | 50.9 Mb | 10.6 Mb |

**What runs of N can explain.** The 4 haplotypes with none hold 39.4 Mb to 56.2 Mb of HSat2 and HSat3, against 73.7 Mb in T2T-CHM13: what these 4 have less is not in a run of N. PAN027 mat has 2 runs at arrays of this family, so its 45.6 Mb is a floor. PAN027 pat has none at this family.

**The runs of HG002.** All 9 lie on the short arms of chr13, chr14, chr15, chr21 and chr22, before each one's largest array of alpha satellite. Those arms hold HSat2 and HSat3 too: HG002 mat has 13.9 Mb there and HG002 pat 11.4 Mb, T2T-CHM13 13.0 Mb. That the runs stand for ribosomal DNA arrays is its makers' word: they say of v1.2 that it has "gaps (scaffolded stretches of N's) for nine out of ten of the rDNA arrays" ([the assembly's notes](https://github.com/marbl/HG002), read on 2 January 2027). `tandem.py` can neither confirm nor refute it: it finds units of up to 2,000 bases, and the unit of ribosomal DNA is far longer. 1 of the 9 runs has an array of one of the map's ribosomal DNA families within 1,000 bases.

Every run, with the longest array within 1,000 bases before and after it. An array is named by the family of the map its unit was placed in: a long unit that is nearly all A and G, or C and T on the other strand, is placed with AG.

| genome | record | first to last base | N | the longest array before it | the longest array after it | the arrays beside it are drawn at |
| --- | --- | --- | --- | --- | --- | --- |
| HG002 mat | chr13_MATERNAL | 3,742,122 to 9,627,269 | 5,885,148 | AG: 650 bases, unit of 4 | none | chr13: 3.3 to 9.2 Mb |
| HG002 mat | chr14_MATERNAL | 3,495,748 to 8,567,880 | 5,072,133 | AG: 1,492 bases, unit of 412 | AG: 314 bases, unit of 4 | chr13: 5.8 to 10.9 Mb |
| HG002 mat | chr15_MATERNAL | 2,267,473 to 5,710,236 | 3,442,764 | AG: 94 bases, unit of 2 | AG: 377 bases, unit of 2 | chr22: 5.6 Mb |
| HG002 mat | chr21_MATERNAL | 4,238,289 to 7,910,251 | 3,671,963 | AG: 635 bases, unit of 4 | AGGG: 62 bases, unit of 18 | chr13: 5.8 to 9.2 Mb |
| HG002 mat | chr22_MATERNAL | 2,717,378 to 8,063,138 | 5,345,761 | none | AG: 2,662 bases, unit of 1,032 | chr15: 2.5 to 7.9 Mb |
| HG002 pat | chr14_PATERNAL | 3,463,695 to 4,966,831 | 1,503,137 | AAAT: 180 bases, unit of 50 | AG: 2,393 bases, unit of 2 | chr14: 0.9 to 2.4 Mb |
| HG002 pat | chr15_PATERNAL | 2,973,705 to 5,724,253 | 2,750,549 | rDNA, 54 bases: 253 bases, unit of 54 | rDNA, 730 bases: 1,492 bases, unit of 712 | chr14: 2.2 to 4.9 Mb |
| HG002 pat | chr21_PATERNAL | 2,675,313 to 4,976,002 | 2,300,690 | AG: 1,885 bases, unit of 217 | AG: 626 bases, unit of 112 | chr21: 3.2 to 5.5 Mb |
| HG002 pat | chr22_PATERNAL | 2,633,587 to 3,713,463 | 1,079,877 | none | none | chr14: 2.2 to 2.7 Mb |
| PAN027 mat | chr1, CM101429.2 | 135,088,668 to 135,093,667 | 5,000 | HSat2 and HSat3: 509,491 bases, unit of 26 | HSat2 and HSat3: 554,956 bases, unit of 1,308 | chr1: 135.7 to 135.8 Mb |
| PAN027 mat | chr1, CM101429.2 | 135,651,251 to 136,496,884 | 845,634 | HSat2 and HSat3: 1,052 bases, unit of 26 | HSat2 and HSat3: 1,939,928 bases, unit of 1,776 | chr1: 135.9 to 136.4 Mb |
| PAN027 mat | chr13, CM101441.2 | 3,026,487 to 3,031,486 | 5,000 | rDNA, 37 bases: 87 bases, unit of 37 | rDNA, 54 bases: 249 bases, unit of 53 | chr21: 5.6 Mb |
| PAN027 mat | chr13, CM101441.2 | 3,116,570 to 3,502,448 | 385,879 | none | AAGG: 176 bases, unit of 51 | chr21: 5.6 Mb |
| PAN027 mat | chr14, CM101442.2 | 3,378,440 to 3,516,910 | 138,471 | none | AG: 1,917 bases, unit of 2 | chr13: 10.2 Mb |
| PAN027 mat | chr15, CM101443.2 | 4,895,629 to 4,900,628 | 5,000 | rDNA, 730 bases: 1,900 bases, unit of 717 | AG: 2,505 bases, unit of 2 | chr15: 4.7 Mb |
| PAN027 mat | chr19, CM101447.2 | 29,078,523 to 29,083,522 | 5,000 | alpha satellite: 2,696,569 bases, unit of 340 | alpha satellite: 1,621,355 bases, unit of 340 | chr19: 27.8 to 29.0 Mb |
| PAN027 mat | chr22, CM101450.2 | 4,125,153 to 4,130,152 | 5,000 | AG: 833 bases, unit of 2 | AGGG: 61 bases, unit of 20 | chr14: 2.2 Mb |
| PAN027 pat | chr4, CM101398.2 | 50,383,475 to 50,388,474 | 5,000 | HSat1A: 11,648 bases, unit of 42 | HSat1A: 37,191 bases, unit of 42 | chr4: 54.7 to 54.9 Mb |
| PAN027 pat | chr10, CM101404.2 | 40,509,050 to 40,514,049 | 5,000 | alpha satellite: 925,406 bases, unit of 340 | alpha satellite: 1,098,042 bases, unit of 340 | chr10: 39.6 to 40.8 Mb |
| PAN027 pat | chr13, CM101407.2 | 2,942,967 to 3,942,967 | 1,000,001 | AG: 2,714 bases, unit of 658 | AG: 1,915 bases, unit of 2 | chr22: 4.6 to 5.6 Mb |
| PAN027 pat | chr14, CM101408.2 | 2,671,935 to 3,671,935 | 1,000,001 | AG: 1,246 bases, unit of 191 | AGGG: 54 bases, unit of 5 | chr22: 4.9 Mb and chr13: 9.2 Mb |
| PAN027 pat | chr14, CM101408.2 | 101,305,004 to 101,309,214 | 4,211 | in no family: 11,779 bases, unit of 102 | in no family: 16,450 bases, unit of 102 | chr14: 99.5 Mb |
| PAN027 pat | chr17, CM101411.2 | 1,217,883 to 1,218,882 | 1,000 | in no family: 9,037 bases, unit of 46 | in no family: 7,142 bases, unit of 46 | chr17: 1.2 Mb |
| PAN027 pat | chr21, CM101415.2 | 2,926,664 to 2,931,663 | 5,000 | in no family: 131 bases, unit of 54 | AG: 1,242 bases, unit of 213 | chr15: 4.5 Mb |
| PAN027 pat | chr22, CM101416.2 | 3,507,651 to 3,512,650 | 5,000 | none | rDNA, 54 bases: 189 bases, unit of 54 | chr14: 2.2 Mb |
| PAN027 pat | chr22, CM101416.2 | 11,723,607 to 12,149,387 | 425,781 | alpha satellite: 1,471,434 bases, unit of 1,364 | alpha satellite: 157,190 bases, unit of 1,364 | chr22: 14.3 to 15.6 Mb |

**What the 17 runs of PAN027 have beside them.** 6 have an array of 30,000 bases or more within 1,000 bases: PAN027 mat on chr1 twice (HSat2 and HSat3) and chr19 (alpha satellite); PAN027 pat on chr4 (HSat1A), chr10 (alpha satellite) and chr22 (alpha satellite). 2 lie between two shorter arrays of one unit: PAN027 pat on chr14 (unit of 102 bases) and chr17 (unit of 46 bases). There the repeat may run into the gap, and then what the haplotype holds of it is a floor. 3 have an array of a family of ribosomal DNA within 1,000 bases, and the other 6 short arrays of other families, or none.

In the lanes a run is marked where the arrays beside it are drawn, which says where to look and no more. 14 of the 26 runs are drawn on another chromosome than their own; all 14 lie on those five short arms, whose repeats are alike: of the 75,853 paired arrays of the 8 haplotypes there, 25.2% have their partner on another of the five.

### What the genomes share

Of the 810,320 arrays of T2T-CHM13 on chromosomes 1 to 22, 616,499 (76.1%) have an array at the same place in every one of the 8 other haplotypes, 514,293 (63.5%) with the very same unit in all of them, and 324,551 (40.1%) with the same length to the base in all. 185,591 have no array at their place in at least one haplotype, and 5,392 in none of them. The sex chromosomes are left out of these counts: a maternal haplotype has no chrY, and a man's paternal haplotype no chrX.

| haplotype | arrays | in arrays | arrays of T2T-CHM13 tied to it | of those, an array at the place | with the same unit | of the pairs, the same length | its arrays where T2T-CHM13 has none |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HG002 mat (Ashkenazi Jewish) | 824,833 | 255.4 Mb | 825,676 (92.0%) | 750,726 (90.9%) | 698,862 (84.6%) | 545,541 (72.7%) | 61,156 |
| HG002 pat (Ashkenazi Jewish) | 834,906 | 288.4 Mb | 822,765 (91.6%) | 757,347 (92.0%) | 707,272 (86.0%) | 561,422 (74.1%) | 59,758 |
| YAO mat (Han Chinese) | 815,114 | 252.1 Mb | 809,206 (90.1%) | 742,141 (91.7%) | 688,008 (85.0%) | 529,492 (71.3%) | 54,352 |
| YAO pat (Han Chinese) | 822,351 | 263.9 Mb | 809,506 (90.2%) | 728,285 (90.0%) | 671,235 (82.9%) | 516,721 (71.0%) | 76,311 |
| I002C mat (Indian, in Singapore) | 839,768 | 258.5 Mb | 807,651 (90.0%) | 744,796 (92.2%) | 691,423 (85.6%) | 535,297 (71.9%) | 56,044 |
| I002C pat (Indian, in Singapore) | 837,130 | 282.9 Mb | 800,190 (89.1%) | 731,811 (91.5%) | 675,409 (84.4%) | 523,949 (71.6%) | 76,471 |
| PAN027 mat (African American) | 828,652 | 244.4 Mb | 827,910 (92.2%) | 738,470 (89.2%) | 672,390 (81.2%) | 494,531 (67.0%) | 78,666 |
| PAN027 pat (African American) | 816,838 | 253.4 Mb | 819,537 (91.3%) | 739,453 (90.2%) | 677,976 (82.7%) | 507,441 (68.6%) | 64,320 |

"Tied" means that the array lies between two places that tie the haplotype to T2T-CHM13; an array that is not tied lies in a stretch too large or too repetitive to pair one by one (the long satellites), or on a chromosome the haplotype does not have.

### What differs most

A pair is an array of T2T-CHM13 and the array at its place in another haplotype. Pairs are counted on every chromosome a haplotype has, here and on the page; only what must hold in all haplotypes at once, and the bases of a family set side by side between them, are counted on chromosomes 1 to 22, which all of them have. How often the two arrays of a pair differ in length, by the length of the unit, for all haplotypes of people together and for each control:

| unit length, bases | pairs | differ in length | CHM13 assembled again: differ | CHM13 cut in pieces: differ | CHM13 cut and half turned: differ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 to 6 | 2,663,164 | 46.7% | 1.79% | 0.14% | 1.67% |
| 7 to 12 | 470,882 | 15.5% | 1.65% | 1.95% | 7.76% |
| 13 to 19 | 825,704 | 8.2% | 0.26% | 0.28% | 5.73% |
| 20 to 39 | 941,057 | 11.5% | 0.97% | 0.99% | 6.47% |
| 40 to 99 | 473,124 | 16.8% | 0.59% | 0.44% | 8.91% |
| 100 and over | 559,098 | 26.4% | 0.74% | 0.24% | 8.42% |

By the kind of pair. Where the two arrays have the very same unit a difference in length is a difference in copies; where the units are only alike, or the place was read another way, the two readings already differ and their lengths seldom agree, in a control as in a person:

| kind of pair | pairs | differ in length | CHM13 assembled again: differ | CHM13 cut in pieces: differ | CHM13 cut and half turned: differ |
| --- | ---: | ---: | ---: | ---: | ---: |
| the same unit | 5,482,575 | 24.7% | 1.03% of 812,259 | 0.28% of 851,530 | 1.17% of 792,962 |
| a unit alike | 378,065 | 78.0% | 96.71% of 1,826 | 96.66% of 1,767 | 56.87% of 43,636 |
| the same place, read another way | 72,389 | 93.0% | 92.42% of 66 | 100.00% of 67 | 79.00% of 7,462 |

Family by family, among the 31 families with at least 4,000 pairs: the ten in which pairs differ most often, and the eight in which they differ least.

| family | arrays in T2T-CHM13 | pairs | differ in length | CHM13 assembled again: differ | CHM13 cut in pieces: differ | CHM13 cut and half turned: differ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AC | 94,286 | 690,349 | 51.5% | 0.07% | 0.02% | 3.04% |
| AT | 45,079 | 313,413 | 50.1% | 3.07% | 0.01% | 5.18% |
| alpha satellite | 1,019 | 6,791 | 47.1% | 4.36% | 6.77% | 8.87% |
| HSat2 and HSat3 | 51,637 | 77,836 | 44.7% | 10.80% | 16.39% | 14.60% |
| A | 145,737 | 997,128 | 42.1% | 2.57% | 0.00% | 1.16% |
| AGAT | 22,357 | 158,394 | 36.4% | 0.04% | 0.05% | 5.94% |
| AluY, whole | 4,971 | 37,776 | 36.1% | 1.28% | 0.04% | 5.49% |
| GC-rich, 22 bases | 827 | 5,331 | 35.8% | 0.97% | 0.61% | 16.84% |
| AG | 68,272 | 438,709 | 34.5% | 1.83% | 0.01% | 5.98% |
| Alu, whole | 21,564 | 165,176 | 32.0% | 0.73% | 0.01% | 6.91% |
| … |  |  |  |  |  |  |
| AAACCCCATCTCTACT and its like | 1,401 | 10,478 | 7.5% | 0.14% | 0.00% | 1.08% |
| zinc fingers | 691 | 5,323 | 7.0% | 0.00% | 0.00% | 14.18% |
| LTR12, 103 bases | 931 | 7,010 | 6.7% | 0.00% | 0.00% | 2.49% |
| LTR12 | 7,358 | 55,460 | 6.1% | 0.01% | 0.04% | 7.07% |
| inside Alu | 8,418 | 63,980 | 3.4% | 0.00% | 0.00% | 0.83% |
| MER11 | 845 | 6,399 | 2.9% | 0.00% | 0.00% | 0.12% |
| LTR7 | 605 | 4,574 | 1.7% | 0.00% | 0.00% | 0.17% |
| inside L1 | 979 | 7,259 | 1.3% | 0.00% | 0.00% | 0.10% |

In bases the haplotypes differ most in the satellites. Bases in arrays on chromosomes 1 to 22, each base once, for the families with most bases in T2T-CHM13: T2T-CHM13, the least and the most among the haplotypes of people, and each control. A record of an assembly counts as the chromosome most of its arrays were carried to, or, with too few arrays to say, the chromosome its sequence was laid on when it was turned to T2T-CHM13's strand.

| family | T2T-CHM13 | least | most | CHM13 assembled again | CHM13 cut in pieces | CHM13 cut and half turned |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| alpha satellite | 75.7 Mb | 75.2 Mb | 86.9 Mb | 76.0 Mb | 75.5 Mb | 75.4 Mb |
| HSat2 and HSat3 | 73.7 Mb | 39.4 Mb | 57.7 Mb | 75.7 Mb | 73.8 Mb | 74.5 Mb |
| Alu, whole | 14.3 Mb | 14.4 Mb | 14.5 Mb | 14.4 Mb | 14.3 Mb | 14.4 Mb |
| HSat1A | 13.3 Mb | 8.26 Mb | 13.6 Mb | 13.4 Mb | 13.6 Mb | 13.3 Mb |
| beta satellite | 5.70 Mb | 3.89 Mb | 6.62 Mb | 5.73 Mb | 5.70 Mb | 5.70 Mb |
| AG | 5.55 Mb | 3.89 Mb | 5.81 Mb | 5.56 Mb | 5.55 Mb | 5.55 Mb |
| AC | 5.54 Mb | 5.49 Mb | 5.56 Mb | 5.54 Mb | 5.53 Mb | 5.55 Mb |
| A | 4.92 Mb | 4.82 Mb | 4.91 Mb | 4.93 Mb | 4.92 Mb | 4.92 Mb |
| AAAT | 4.89 Mb | 4.80 Mb | 4.94 Mb | 4.90 Mb | 4.89 Mb | 4.91 Mb |
| Alu, left half | 4.58 Mb | 4.58 Mb | 4.61 Mb | 4.59 Mb | 4.58 Mb | 4.59 Mb |
| AGGG | 4.10 Mb | 3.88 Mb | 4.25 Mb | 4.13 Mb | 4.10 Mb | 4.12 Mb |
| Alu, right half | 3.86 Mb | 3.85 Mb | 3.90 Mb | 3.86 Mb | 3.86 Mb | 3.88 Mb |
| alpha satellite, family 2 | 3.78 Mb | 3.60 Mb | 3.80 Mb | 3.78 Mb | 3.78 Mb | 3.78 Mb |
| AT | 3.59 Mb | 3.55 Mb | 3.58 Mb | 3.59 Mb | 3.59 Mb | 3.61 Mb |
| AAGG | 3.41 Mb | 3.33 Mb | 3.46 Mb | 3.42 Mb | 3.41 Mb | 3.41 Mb |
| AluY, whole | 3.09 Mb | 3.03 Mb | 3.05 Mb | 3.08 Mb | 3.09 Mb | 3.05 Mb |

### Units that T2T-CHM13 does not have

The 8 haplotypes of people hold 200,396 distinct units that are not on the map. 188,803 of them (94.2%) are 0.8 alike or more to a unit of the map and stand beside it, 168,402 of those in a family; 11,593 (5.8%) have no relative. 113,054 are in one haplotype only and 87,342 in two or more, 2,083 in all 8. A unit that is not on the map is seldom a repeat that T2T-CHM13 lacks: most are the consensus of an array that T2T-CHM13 has too, a base or two apart.

| unit length, bases | units not on the map | alike to a unit of the map | no relative | units of the map of that length |
| --- | ---: | ---: | ---: | ---: |
| 1 to 6 | 20 | 20 | 0 | 366 |
| 7 to 12 | 1,691 | 1,682 | 9 | 13,542 |
| 13 to 19 | 13,238 | 12,793 | 445 | 80,564 |
| 20 to 39 | 38,619 | 35,419 | 3,200 | 112,479 |
| 40 to 99 | 42,659 | 38,727 | 3,932 | 57,039 |
| 100 and over | 104,169 | 100,162 | 4,007 | 75,671 |

Where they fall: the families that most of the placed units went to. Alu: a whole element as the unit, 32,980 (the map has 21,417 units there); units that are themselves in no family, 20,401 (the map has 93,431 units there); AACTATATAATATATTATATAT and other AT-rich units, 14,838 (the map has 20,689 units there); Alu: the right half as the unit, 13,491 (the map has 10,109 units there); AAGG and other units of A and G, 12,626 (the map has 15,222 units there); AT, ACATATAT and their like, 10,462 (the map has 8,667 units there); AC, 10,412 (the map has 12,031 units there); Alu: a whole element as the unit, mostly AluY, 8,598 (the map has 4,940 units there).

Haplotype by haplotype, the arrays whose unit the map does not have, and whether T2T-CHM13 has an array at the same place:

| haplotype | units not on the map | arrays with such a unit | T2T-CHM13 has an array at the place | it has none there | arrays with no relative | bases in those |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG002 mat | 47,100 | 47,829 | 35,613 | 12,216 | 2,916 | 1.76 Mb |
| HG002 pat | 46,053 | 47,252 | 34,462 | 12,790 | 2,879 | 2.37 Mb |
| YAO mat | 49,968 | 50,924 | 37,781 | 13,143 | 3,224 | 1.23 Mb |
| YAO pat | 51,306 | 53,317 | 38,466 | 14,851 | 3,030 | 2.10 Mb |
| I002C mat | 49,197 | 50,589 | 37,025 | 13,564 | 3,110 | 1.46 Mb |
| I002C pat | 51,658 | 54,237 | 37,969 | 16,268 | 3,187 | 2.34 Mb |
| PAN027 mat | 59,779 | 60,883 | 45,326 | 15,557 | 3,799 | 1.87 Mb |
| PAN027 pat | 56,258 | 57,244 | 42,569 | 14,675 | 3,609 | 1.38 Mb |
| CHM13 assembled again (control) | 1,447 | 1,895 | 617 | 1,278 | 59 | 0.08 Mb |
| CHM13 cut in pieces (control) | 911 | 1,018 | 331 | 687 | 35 | 1.82 Mb |
| CHM13 cut and half turned (control) | 42,101 | 44,830 | 36,939 | 7,891 | 1,692 | 1.39 Mb |

What a placement is worth, as on the page of T2T-CHM13: placed units were read backwards, which keeps what a unit is made of and destroys what it is, and placed again. Read backwards, 298 of 400 units of 1 to 12 bases; 291 of 400 units of 13 to 19 bases; 294 of 400 units of 20 to 39 bases; 263 of 400 units of 40 to 99 bases; 37 of 400 units of 100 and over bases land in the very family the unit was placed in. For short units a family says what the unit is made of and no more.

### Arrays with no partner

Between two ties, some arrays of a genome have no array of T2T-CHM13 at their place. That says what `tandem.py` reported, not yet what the sequence holds: a repeat can be in T2T-CHM13 too and be reported there as part of another array, or a few copies short of what the program reports. So the sequence of T2T-CHM13 was read at each such place with no detector: the longest stretch of exact copies of the array's unit, one after another, in any rotation and on either strand, within 500 bases of the place, set beside the longest such stretch in the array itself. Arrays with a unit over 100 bases, or over 5,000 bases long, cannot be read this way.

| haplotype | arrays with no partner, between ties | bases in them | read | exact copies in T2T-CHM13 there: about as long | a quarter to three quarters as long | under a quarter as long | bases in those |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HG002 mat | 61,156 | 42.4 Mb | 38,165 | 22,603 (59.2%) | 9,809 (25.7%) | 5,753 (15.1%) | 0.54 Mb |
| HG002 pat | 59,758 | 43.6 Mb | 36,860 | 22,332 (60.6%) | 9,232 (25.0%) | 5,296 (14.4%) | 0.60 Mb |
| YAO mat | 54,352 | 48.1 Mb | 34,398 | 18,978 (55.2%) | 9,809 (28.5%) | 5,611 (16.3%) | 0.52 Mb |
| YAO pat | 76,311 | 52.7 Mb | 41,009 | 21,965 (53.6%) | 10,353 (25.2%) | 8,691 (21.2%) | 0.88 Mb |
| I002C mat | 56,044 | 37.1 Mb | 35,860 | 20,605 (57.5%) | 9,758 (27.2%) | 5,497 (15.3%) | 0.49 Mb |
| I002C pat | 76,471 | 63.7 Mb | 38,542 | 22,035 (57.2%) | 9,804 (25.4%) | 6,703 (17.4%) | 0.90 Mb |
| PAN027 mat | 78,666 | 42.6 Mb | 49,560 | 28,475 (57.5%) | 12,491 (25.2%) | 8,594 (17.3%) | 0.91 Mb |
| PAN027 pat | 64,320 | 52.2 Mb | 41,194 | 23,065 (56.0%) | 11,608 (28.2%) | 6,521 (15.8%) | 0.57 Mb |
| CHM13 assembled again (control) | 10,782 | 18.9 Mb | 5,250 | 4,625 (88.1%) | 167 (3.2%) | 458 (8.7%) | 0.03 Mb |
| CHM13 cut in pieces (control) | 13,212 | 25.4 Mb | 6,848 | 6,000 (87.6%) | 265 (3.9%) | 583 (8.5%) | 0.05 Mb |
| CHM13 cut and half turned (control) | 20,258 | 27.5 Mb | 7,012 | 6,186 (88.2%) | 251 (3.6%) | 575 (8.2%) | 0.05 Mb |

What the reading is worth: for 15,607 paired arrays with the same unit, drawn from the same haplotypes of people, it finds the repeat at the place, about as long, in 96.6%; a million bases further on, where nothing says the repeat should be, in 3.3%. "About as long" is three quarters or more of the array's own stretch of exact copies.

The other way round, for a sample: of 12,857 arrays of T2T-CHM13 with no array at their place in a haplotype, the haplotype's own sequence holds the repeat about as long in 59.6%, a quarter to three quarters as long in 26.8% and under a quarter in 13.6% (a million bases on: about as long in 13.5%). The place in the haplotype is worked out from the paired array before it, so it is less sure than the place of a haplotype's array in T2T-CHM13.

So an array with no partner is mostly not a repeat that T2T-CHM13 lacks: in 57.1% of those read, T2T-CHM13's sequence holds the repeat about as long, and the two readings cut the place into arrays differently or one reports it and the other does not. In 16.7%, 6,583 arrays a haplotype, T2T-CHM13 has under a quarter as many exact copies in a row: by length of the array, under 50 bases, 29,746; 50 to 199, 18,799; 200 to 999, 3,404; 1,000 to 9,999, 717 (all haplotypes together). The third colour of the page shows these. What this reading counts is exact copies, so such an array can be a repeat that T2T-CHM13 lacks, one that is shorter there, or one as long whose copies are less alike there; it does not tell these apart. A control is the same sequence as T2T-CHM13, so every such array in it is an array carried to the wrong place: 458 in CHM13 assembled again, 583 in CHM13 cut in pieces and 575 in CHM13 cut and half turned.

### Stretches that run the other way

Where a run of ties keeps T2T-CHM13's order backwards, that stretch of the genome is turned round against T2T-CHM13: an inversion, found here from the order of the arrays alone. Every record was turned to T2T-CHM13's strand as a whole before it was read, so inside such a stretch `tandem.py` read the other strand, which it does not read alike. Over all haplotypes, 42.2% of the 15,716 pairs in such stretches differ in length, against 28.9% of the pairs elsewhere: part of that excess is the detector's doing. The page leaves those arrays out of its list of arrays unless asked, and marks them where it shows one.

| haplotype | stretches turned round | pairs in them | of those, differ in length | elsewhere | the longest |
| --- | ---: | ---: | ---: | ---: | ---: |
| HG002 mat | 12 | 2,516 | 40.6% | 27.3% | chr8 7.53 to 11.52 Mb; chr9 39.71 to 40.99 Mb; chr7 6.10 to 6.86 Mb; chr16 14.79 to 15.35 Mb |
| HG002 pat | 11 | 1,081 | 48.3% | 25.8% | chr17 46.41 to 47.37 Mb; chr16 14.78 to 15.35 Mb; chr15 18.87 to 19.24 Mb; chr3 198.38 to 198.69 Mb |
| YAO mat | 10 | 1,924 | 42.9% | 28.6% | chr8 7.54 to 11.52 Mb; chr1 145.32 to 146.13 Mb; chr16 14.78 to 15.35 Mb; chr7 66.33 to 66.79 Mb |
| YAO pat | 9 | 1,886 | 48.5% | 29.0% | chr8 7.54 to 11.52 Mb; chr14 4.38 to 5.67 Mb; chr16 14.78 to 15.35 Mb; chr3 198.42 to 198.68 Mb |
| I002C mat | 10 | 1,755 | 38.9% | 28.1% | chr8 7.54 to 11.52 Mb; chr16 33.47 to 34.39 Mb; chr1 145.57 to 146.03 Mb; chr7 59.83 to 60.14 Mb |
| I002C pat | 15 | 3,583 | 42.5% | 28.3% | chr7 60.15 to 63.74 Mb; chr7 63.74 to 66.79 Mb; chr22 18.93 to 21.72 Mb; chr9 77.83 to 79.74 Mb |
| PAN027 mat | 8 | 574 | 31.2% | 33.0% | chr10 47.48 to 48.36 Mb; chrX 139.46 to 139.91 Mb; chr2 96.33 to 96.56 Mb; chr2 110.57 to 110.74 Mb |
| PAN027 pat | 13 | 2,397 | 39.9% | 31.3% | chr16 75.96 to 80.47 Mb; chr9 41.71 to 43.13 Mb; chr10 47.56 to 48.56 Mb; chr16 14.79 to 15.35 Mb |

### How far the pairing holds

`loci.py` pairs arrays from their order and their units alone, with no coordinates. For a control cut from T2T-CHM13 the right answer is known from the coordinates.

**CHM13 cut in pieces**: of its 853,364 pairs, 849,006 (99.49%) stand on the same bases (99.64% of the pairs with the same unit, 27.8% of those with a unit alike). Of the 878,279 arrays of the pieces that have an array with their unit on their bases in the whole chromosomes, 848,389 (96.6%) were paired with it, 1,997 with another array and 27,893 with none, most of them in the long satellites that are not paired one by one. 869,180 of the 893,972 arrays given a place in T2T-CHM13's coordinates lie within 1,000 bases of their true place.

**CHM13 cut and half turned**: of its 844,060 pairs, 838,351 (99.32%) stand on the same bases (99.56% of the pairs with the same unit, 95.2% of those with a unit alike). Of the 819,650 arrays of the pieces that have an array with their unit on their bases in the whole chromosomes, 789,358 (96.3%) were paired with it, 2,792 with another array and 27,500 with none, most of them in the long satellites that are not paired one by one. 864,912 of the 885,293 arrays given a place in T2T-CHM13's coordinates lie within 1,000 bases of their true place.

| haplotype | units that one array of each genome has | ties kept | runs of ties | runs on the other strand | short runs out of the main order | stretches too large to pair one by one |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG002 mat | 266,497 | 266,042 | 46 | 16 | 20 | 11 (11,781 arrays) |
| HG002 pat | 260,269 | 259,826 | 41 | 12 | 14 | 11 (13,793 arrays) |
| YAO mat | 263,598 | 263,130 | 43 | 13 | 16 | 13 (16,687 arrays) |
| YAO pat | 254,275 | 253,744 | 36 | 10 | 11 | 13 (16,203 arrays) |
| I002C mat | 264,752 | 264,195 | 40 | 11 | 13 | 16 (38,117 arrays) |
| I002C pat | 254,707 | 254,008 | 51 | 17 | 22 | 11 (24,268 arrays) |
| PAN027 mat | 254,126 | 253,546 | 38 | 8 | 10 | 12 (11,117 arrays) |
| PAN027 pat | 257,698 | 257,166 | 49 | 16 | 22 | 14 (12,023 arrays) |
| CHM13 assembled again | 313,473 | 313,442 | 33 | 0 | 0 | 9 (9,718 arrays) |
| CHM13 cut in pieces | 319,963 | 319,923 | 1,011 | 0 | 0 | 19 (24,601 arrays) |
| CHM13 cut and half turned | 278,973 | 277,348 | 1,016 | 513 | 8 | 15 (20,612 arrays) |

A check that shares nothing with the pairing: for a sample of pairs the 2,000 bases before and after the array of T2T-CHM13 were laid on the other assembly with minimap2. A pair stands if both pieces land at the two ends of its partner, on the strand the pairing says. A piece that lands in two places as well cannot test its pair.

| haplotype | kind of pair | pairs drawn | could not be tested | stand |
| --- | ---: | ---: | ---: | ---: |
| HG002 mat | the same unit | 2,825 | 109 | 2,713 of 2,716 (99.9%) |
| HG002 mat | a unit alike | 151 | 15 | 135 of 136 (99.3%) |
| HG002 mat | the same place, read another way | 23 | 1 | 22 of 22 (100.0%) |
| HG002 pat | the same unit | 2,773 | 236 | 2,525 of 2,537 (99.5%) |
| HG002 pat | a unit alike | 195 | 25 | 165 of 170 (97.1%) |
| HG002 pat | the same place, read another way | 32 | 3 | 29 of 29 (100.0%) |
| YAO mat | the same unit | 2,774 | 91 | 2,663 of 2,683 (99.3%) |
| YAO mat | a unit alike | 195 | 13 | 179 of 182 (98.4%) |
| YAO mat | the same place, read another way | 31 | 0 | 30 of 31 (96.8%) |
| YAO pat | the same unit | 2,772 | 146 | 2,611 of 2,626 (99.4%) |
| YAO pat | a unit alike | 191 | 29 | 162 of 162 (100.0%) |
| YAO pat | the same place, read another way | 37 | 6 | 30 of 31 (96.8%) |
| I002C mat | the same unit | 2,788 | 99 | 2,674 of 2,689 (99.4%) |
| I002C mat | a unit alike | 167 | 9 | 155 of 158 (98.1%) |
| I002C mat | the same place, read another way | 45 | 2 | 43 of 43 (100.0%) |
| I002C pat | the same unit | 2,772 | 166 | 2,593 of 2,606 (99.5%) |
| I002C pat | a unit alike | 179 | 32 | 145 of 147 (98.6%) |
| I002C pat | the same place, read another way | 49 | 11 | 37 of 38 (97.4%) |
| PAN027 mat | the same unit | 2,731 | 96 | 2,612 of 2,635 (99.1%) |
| PAN027 mat | a unit alike | 231 | 20 | 203 of 211 (96.2%) |
| PAN027 mat | the same place, read another way | 38 | 4 | 33 of 34 (97.1%) |
| PAN027 pat | the same unit | 2,765 | 102 | 2,644 of 2,663 (99.3%) |
| PAN027 pat | a unit alike | 199 | 15 | 179 of 184 (97.3%) |
| PAN027 pat | the same place, read another way | 36 | 1 | 34 of 35 (97.1%) |
| CHM13 assembled again | the same unit | 2,993 | 181 | 2,812 of 2,812 (100.0%) |
| CHM13 assembled again | a unit alike | 7 | 5 | 1 of 2 (50.0%) |
| CHM13 assembled again | the same place, read another way | 0 | 0 | 0 of 0 (none) |
| CHM13 cut in pieces | the same unit | 2,998 | 311 | 2,681 of 2,687 (99.8%) |
| CHM13 cut in pieces | a unit alike | 2 | 1 | 1 of 1 (100.0%) |
| CHM13 cut in pieces | the same place, read another way | 0 | 0 | 0 of 0 (none) |
| CHM13 cut and half turned | the same unit | 2,809 | 266 | 2,540 of 2,543 (99.9%) |
| CHM13 cut and half turned | a unit alike | 169 | 28 | 138 of 141 (97.9%) |
| CHM13 cut and half turned | the same place, read another way | 22 | 2 | 20 of 20 (100.0%) |

### A length that does not rest on the detector

For the 1,169 arrays whose alleles are spelled, the 40 bases before T2T-CHM13's array and the 40 after it were looked for around the partner array in each genome, within 1,000 bases of its ends; a flank counts if it is there exactly once. Both were found for 11,606 of 12,414 alleles (93.5%), and for 10,327 of those (89.0%) the bases between them are as many as the array has, to within one unit. Where the two numbers differ, the detector set the bounds of the array elsewhere in that genome; the page shows both.

### The placing, tested on T2T-CHM13 alone

T2T-CHM13's own table of arrays went through the same steps as any other genome: 897,888 of its 897,888 arrays came back to the mark the map has for that very array.

A harder test: every unit that only chr13, chr19, chr4 and chrX have was taken off the map, 56,538 units, and placed as if new. That removes a unit's relatives on its own chromosome too, which no new genome does. Of the 146,731 arrays on those chromosomes, 89,031 have a unit that other chromosomes have as well and are found by name; of the 41,871 others whose unit is in a family, 39,246 (93.7%) land back in it.

| unit length, bases | units in a family | placed back in it | in another family | no relative | units in no family | still in none |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 to 12 | 1,786 | 1,720 (96.3%) | 61 | 5 | 10 | 8 |
| 13 to 19 | 11,900 | 11,260 (94.6%) | 385 | 255 | 1,040 | 979 |
| 20 to 39 | 11,407 | 10,355 (90.8%) | 261 | 791 | 7,795 | 7,686 |
| 40 to 99 | 4,666 | 4,255 (91.2%) | 30 | 381 | 4,972 | 4,949 |
| 100 and over | 11,069 | 10,747 (97.1%) | 76 | 246 | 1,893 | 1,874 |

Placing the genomes of this page: 240,702 units that the map does not have were placed, in 852 seconds to find their nearest units among all 339,661 of the map and 1,158 seconds to read 13,910,081 pairs base against base. A unit that several genomes have is placed once.

The search is `place.py`'s own, run on several threads: for 500 of 500 units it gave the very list of nearest units that `place.py` gives.

## How it was made

1. **Find the arrays.** Each record of an assembly is first turned onto the strand T2T-CHM13 has it on, because `tandem.py` does not read the two strands of a sequence alike. Then `tandem.py` reads the assembly as it read T2T-CHM13, with the same settings.
2. **Name each array by its unit.** The unit is read as a circle with no strand, so that it has one name wherever a copy starts and whichever strand it is on.
3. **Place the unit on the map.** If the map of T2T-CHM13 has that very unit, the array stands on its mark. If not, the unit is laid base against base along its nearest units of the map, as `place.py` does: 0.8 alike or more and it stands beside the most alike one, in its family; else it has no relative. No mark of the map moves.
4. **Pair the arrays.** A unit that exactly one array of T2T-CHM13 and one array of the other genome have ties the two. Between two ties the arrays are paired in order, if their units are the same or alike. No genome is laid against another base by base. An array left with no partner is then looked for in T2T-CHM13's own sequence, with no detector.
5. **Measure what is not biology.** T2T-CHM13 itself is put through the same steps again: cut into pieces, cut with half the pieces turned over, and as another assembly of the same cell line. What those differ by from T2T-CHM13 is the floor under every difference shown.
6. **Count and draw.** One row for each array of T2T-CHM13 holds what stands at its place in each genome. Every view counts from those rows, so a family, a square of the map or a stretch of a chromosome chosen in one view is chosen in all.

## What it cannot show

- **A handful of genomes.** 8 haplotypes of 4 people (African American, Ashkenazi Jewish, Han Chinese and Indian, in Singapore) say what can differ, not how often it does in any population. No genome as nearly whole as these was to be had of a person from the Americas or from Oceania, and none of continental African ancestry: the African American genome here is of mixed ancestry.
- **T2T-CHM13 is the stage.** A repeat that T2T-CHM13 lacks altogether has no mark of its own: its arrays stand beside the most alike unit, or are counted as having no relative. Nothing is laid out again, so nothing here can show a family that only other genomes have.
- **Length, not sequence.** Two arrays of the same length count as the same. The spelled alleles show what is inside an array, for the arrays chosen for spelling only.
- **The long satellites are compared as a whole.** Two genomes are not cut into arrays alike inside a satellite of megabases, and where a stretch holds too many arrays of one kind they are not paired one by one. So on the chromosomes a genome is compared over the whole of such a satellite: megabases in a row that arrays of 30,000 bases or more fill for the most part. How much a genome has there is right; where within the satellite it lies is not known. A genome some of whose arrays could not be placed, as the controls here, is not compared in a satellite at all.
- **Gaps are counted as runs of N, and no run of N does not mean whole.** An array that an assembly collapsed or left out shows no N: this count cannot see it, and no control here tests it for the 8 haplotypes, since the one control that was assembled again is CHM13 itself, which has one haplotype and not two to tell apart. HG002 mat has 5 runs of N and HG002 pat 4, which its makers say are in its ribosomal DNA arrays. PAN027 mat has 8 runs of N and PAN027 pat 9: of the 17, 6 have a long array within 1,000 bases (HSat1A; HSat2 and HSat3; alpha satellite) and 2 lie between two arrays of one unit, so what PAN027 holds of those repeats may be a floor. A run's length need not be the length of what is missing. "Runs of N in the assemblies" has every run.
- **An assembly is a reading too.** Ribosomal DNA is left as gaps in some of these assemblies and written out from a model in others, so its families differ for that reason alone. What the controls differ by is the least that any difference must exceed.
- **Places are T2T-CHM13's.** An array of another genome is drawn where its partner lies, or where its paired neighbours put it. A stretch that is turned round or moved in one genome is paired only if it holds five ties or more.
- **Every limit of the map of T2T-CHM13 holds here too:** units over 2,000 bases are not found, old satellite whose copies have drifted apart is missed, and a family of short units is one cut through a continuum.
- **What could not be checked.** Whether an array with no partner is in T2T-CHM13's sequence all the same was read only for arrays up to 5,000 bases with units up to 100; for the longer ones the page says "no partner" and no more. The other way round, T2T-CHM13's arrays with none at their place in a genome, was read for a sample. Pairs were tested against the sequence around them for a sample of 3,000 a genome, not for all. Inside a stretch that runs the other way in a genome the detector read the other strand, and what it then reports differently was not separated from what differs. And each assembly is taken as its makers published it: an error in an assembly shows here as a difference.

## Make it again

Besides this repository a build needs three things that are not in it:

- **The assemblies**: the nine files of the table above and T2T-CHM13 itself, which `fetch.py` fetches and checks against the table (7.7 GB and 1.0 GB).
- **`WORK`**, the folder the map was built in: [the map's write-up](../repeat_map/) has the commands that make it, in about 45 minutes.
- **`genes.json`**, which `scripts/tandem_check.py --genes` writes into its folder: where each gene with a well-known repeat lies in T2T-CHM13.

`FETCHED`, `ASSEMBLIES`, `RUNS` and `OUT` are any folders, with about 80 GB free between them. `hs1.fa` is T2T-CHM13 unpacked, and `hs1.chrom.sizes.txt` its sequence names and lengths: UCSC's file of that name, or the first two columns of `hs1.fa.fai`. `detect.py` reads T2T-CHM13 like the others; what it writes for it, `RUNS/CHM13.arrays.tsv`, is `hs1.arrays.tsv.gz` of the repository's release. `NAME` is each name of the table but `CHM13`.

```bash
python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FETCHED          # says what it would fetch; with --yes it fetches (--pieces 3 for an archive that answers slowly)
python3 scripts/samples/cut.py FETCHED/hs1.fa.gz FETCHED/hs1.cut.fa OUT/CHM13.cut.pieces.tsv --turn 0 --seed 20261231    # the two controls that are made here
python3 scripts/samples/cut.py FETCHED/hs1.fa.gz FETCHED/hs1.turned.fa OUT/CHM13.turned.pieces.tsv
minimap2 -x asm5 -d hs1.mmi hs1.fa                                            # once: T2T-CHM13, to turn the other assemblies to its strand
python3 scripts/samples/prepare.py scripts/samples/genomes.tsv FETCHED hs1.mmi ASSEMBLIES     # each assembly turned, unpacked and indexed
python3 scripts/samples/detect.py scripts/samples/genomes.tsv ASSEMBLIES RUNS # tandem.py on each assembly: about 25 minutes each on 10 cores
python3 scripts/samples/place_genomes.py WORK OUT --table scripts/samples/genomes.tsv --runs RUNS --check 500 --backwards 400
python3 scripts/samples/place_genomes.py WORK OUT CHM13=RUNS/CHM13.arrays.tsv --own                                   # two tests of the placing, on T2T-CHM13's own table
python3 scripts/samples/place_genomes.py WORK OUT CHM13=RUNS/CHM13.arrays.tsv --hold-out chr4,chr13,chr19,chrX
python3 scripts/samples/loci.py WORK OUT --table scripts/samples/genomes.tsv
python3 scripts/samples/floor.py WORK OUT CHM13 CHM13.cut OUT/CHM13.cut.pieces.tsv
python3 scripts/samples/floor.py WORK OUT CHM13 CHM13.turned OUT/CHM13.turned.pieces.tsv
python3 scripts/samples/loci_check.py OUT CHM13 ASSEMBLIES/CHM13.fa NAME ASSEMBLIES/NAME.fa     # once for each NAME; needs minimap2
python3 scripts/samples/lone_check.py WORK OUT CHM13 ASSEMBLIES/CHM13.fa NAME ASSEMBLIES/NAME.fa --all     # once for each NAME
python3 scripts/samples/gaps.py WORK OUT ASSEMBLIES --table scripts/samples/genomes.tsv                     # the runs of N of each assembly, and what lies beside them
python3 scripts/samples/alleles.py OUT docs --genomes scripts/samples/genomes.tsv --work WORK --assemblies ASSEMBLIES --genes genes.json \
    --place "COL18A1: intron 32, 36 bases=chr21:43867138-43869465" --place "DIP2A: a CTTT repeat=chr21:44892893-44893004"
python3 scripts/samples/build.py WORK OUT docs --genomes scripts/samples/genomes.tsv --sizes hs1.chrom.sizes.txt --assemblies ASSEMBLIES
Rscript scripts/samples/figure.R docs/genomes                                 # the two still pictures
python3 scripts/samples/check.py docs/genomes                                 # counts again from the files the page fetches
```

The scripts need Python 3.10 or later with `numpy`, a C compiler (as `tandem.py` does), `samtools`, `minimap2` for `prepare.py` and `loci_check.py`, and R with `jsonlite` and `ragg` for the two pictures. The page loads nothing from any other site.

A second build gives the same counts. Two things are not the same from one build to the next: the seconds that placing took, which are measured and reported as measured, and the bytes of the packed columns and of the two pictures, which are the same only with the same versions of zlib and of R.
