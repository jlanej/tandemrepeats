# The families on the map of repeats

Written by `scripts/map/page.py`. 897,888 arrays, 339,661 distinct units, 4,868 families. The 61 families listed are the 50 with most arrays, the 30 with most bases and those named by hand; the arrays whose unit is in no family are the last line.

Mb counts each base once, however many of the family's arrays hold it. "Two of its units alike" is the middle value over 150 pairs of the family's units picked at random and laid base against base, beside the same for a unit of the family and one from another family. A value near 1 is a tight family; a low one is a chain of units in which each is like the next.

| family | arrays | Mb | distinct units | unit length: tenth, middle, nine tenths | copies, middle | copies alike, middle | sharp bounds | two of its units alike | one of its units and another family's | RepeatMasker has most of its arrays as | inside one piece of an element | in a segmental duplication | most arrays on |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- |
| poly-A and A-rich | 145,737 | 5.22 | 4,973 | 1, 1, 7 | 27.0 | 97.9% | 70% | 0.62 | 0.47 | Alu 62% | 45% | 7% | chr1 8%, chr2 8% |
| AAAT, AAT and other A-and-T units | 107,361 | 5.23 | 45,361 | 4, 10, 20 | 4.7 | 95.5% | 63% | 0.54 | 0.44 | simple repeat 42% | 21% | 8% | chr2 8%, chr1 8% |
| AC | 94,286 | 5.85 | 12,031 | 2, 2, 17 | 18.5 | 97.7% | 81% | 0.65 | 0.47 | simple repeat 92% | 2% | 8% | chr2 8%, chr1 8% |
| AG, and runs of A that end in G | 68,272 | 5.89 | 5,765 | 2, 4, 16 | 12.6 | 91.5% | 67% | 0.65 | 0.47 | simple repeat 55% | 11% | 20% | chr13 8%, chr1 7% |
| HSat2 and HSat3 (units built from AATGG) | 51,637 | 91.25 | 2,452 | 5, 10, 26 | 8.9 | 84.1% | 54% | 0.67 | 0.48 | satellite 58% | 0% | 17% | chr1 52%, chr16 23% |
| AT, ACATATAT and their like | 45,079 | 3.99 | 8,667 | 2, 2, 26 | 18.5 | 90.2% | 66% | 0.69 | 0.48 | simple repeat 87% | 4% | 6% | chr2 8%, chr4 8% |
| AACTATATAATATATTATATAT and other AT-rich units | 40,398 | 8.09 | 20,689 | 14, 22, 48 | 4.4 | 86.5% | 42% | 0.69 | 0.46 | simple repeat 77% | 5% | 17% | chrY 42%, chr2 4% |
| AGGG, G-rich and CCG | 39,885 | 4.30 | 17,984 | 3, 11, 21 | 5.8 | 93.0% | 66% | 0.54 | 0.44 | simple repeat 41% | 13% | 18% | chr1 8%, chr2 7% |
| AAGG and other units of A and G | 37,202 | 3.69 | 15,222 | 4, 12, 37 | 7.0 | 88.5% | 57% | 0.68 | 0.44 | simple repeat 53% | 4% | 11% | chr1 8%, chr2 7% |
| AATATAT and its variants | 28,988 | 6.43 | 9,135 | 7, 16, 27 | 8.9 | 84.6% | 48% | 0.69 | 0.47 | simple repeat 78% | 4% | 18% | chrY 40%, chr15 4% |
| AGAT and ATCC | 22,357 | 2.45 | 6,060 | 4, 4, 26 | 11.2 | 92.3% | 73% | 0.59 | 0.48 | simple repeat 87% | 4% | 12% | chr1 7%, chr2 6% |
| Alu: a whole element as the unit | 21,564 | 15.00 | 21,417 | 294, 308, 328 | 2.0 | 89.8% | 35% | 0.78 | 0.45 | Alu 100% | 0% | 7% | chr1 10%, chr19 10% |
| Alu: the left half as the unit | 14,230 | 4.81 | 14,035 | 132, 136, 144 | 2.3 | 88.5% | 40% | 0.79 | 0.46 | Alu 100% | 1% | 8% | chr19 10%, chr1 9% |
| Alu: the right half as the unit | 10,188 | 4.04 | 10,109 | 161, 170, 186 | 2.1 | 89.2% | 23% | 0.77 | 0.45 | Alu 100% | 1% | 7% | chr1 10%, chr19 10% |
| short repeats inside Alu | 8,418 | 0.53 | 7,340 | 15, 20, 40 | 2.1 | 97.4% | 71% | 0.52 | 0.46 | Alu 76% | 67% | 7% | chr1 9%, chr2 7% |
| LTR12: 24- and 41-base repeats | 7,358 | 0.96 | 2,814 | 24, 41, 82 | 3.1 | 92.5% | 82% | 0.69 | 0.46 | LTR 100% | 100% | 6% | chr4 9%, chr6 8% |
| ATC and ACC | 5,554 | 0.88 | 1,804 | 3, 3, 27 | 11.3 | 89.2% | 65% | 0.64 | 0.47 | simple repeat 78% | 5% | 9% | chr2 7%, chr1 7% |
| Alu: a whole element as the unit, mostly AluY | 4,971 | 3.21 | 4,940 | 292, 305, 326 | 2.0 | 90.8% | 43% | 0.82 | 0.44 | Alu 100% | 0% | 7% | chr19 10%, chr1 9% |
| SVA: the repeat inside SVA elements | 4,878 | 1.91 | 1,550 | 37, 40, 127 | 8.4 | 86.7% | 84% | 0.78 | 0.41 | SVA 100% | 79% | 12% | chr1 10%, chr2 8% |
| HSat1B on chrY: long AT-rich units | 2,126 | 3.21 | 1,423 | 310, 334, 419 | 4.5 | 77.0% | 0% | 0.81 | 0.48 | simple repeat 100% | 0% | 27% | chrY 97%, chr22 2% |
| HSat1B on chrY: long AT-rich units, second family | 2,055 | 3.12 | 1,329 | 325, 330, 408 | 4.7 | 77.2% | 0% | 0.79 | 0.45 | simple repeat 100% | 0% | 26% | chrY 95%, chr22 3% |
| Alu: the left half as the unit, mostly AluY | 1,847 | 0.56 | 1,822 | 130, 134, 143 | 2.2 | 91.1% | 59% | 0.84 | 0.46 | Alu 100% | 0% | 9% | chr19 10%, chr1 10% |
| AAACCCCATCTCTACT and its like | 1,401 | 0.13 | 1,305 | 17, 33, 89 | 2.0 | 96.0% | 58% | 0.51 | 0.47 | Alu 88% | 57% | 11% | chr2 9%, chr1 8% |
| alpha satellite | 1,019 | 79.38 | 543 | 171, 171, 342 | 46.0 | 89.0% | 95% | 0.90 | 0.47 | satellite 100% | 0% | 46% | chr14 12%, chr15 11% |
| short repeats inside L1 | 979 | 0.04 | 214 | 17, 17, 17 | 2.2 | 97.3% | 64% | 0.64 | 0.48 | L1 89% | 92% | 6% | chr4 9%, chrX 9% |
| LTR12: 103-base repeat | 931 | 0.52 | 924 | 101, 103, 131 | 2.6 | 90.6% | 34% | 0.79 | 0.47 | LTR 100% | 86% | 4% | chr4 11%, chr3 8% |
| beta satellite | 854 | 5.77 | 353 | 68, 69, 76 | 32.6 | 85.7% | 62% | 0.73 | 0.47 | satellite 100% | 0% | 65% | chr14 18%, chr19 16% |
| MER11: 91-base repeat | 845 | 0.15 | 724 | 90, 91, 91 | 2.0 | 91.9% | 27% | 0.91 | 0.49 | LTR 100% | 100% | 9% | chr2 8%, chr4 8% |
| 22-base GC-rich satellite | 827 | 0.15 | 442 | 17, 22, 104 | 4.6 | 85.4% | 59% | 0.73 | 0.43 | satellite 98% | 0% | 99% | chr2 18%, chr1 15% |
| SATR1 | 741 | 0.91 | 543 | 74, 76, 80 | 9.3 | 82.5% | 77% | 0.78 | 0.45 | satellite 100% | 0% | 65% | chr9 12%, chr11 8% |
| zinc fingers: 84-base unit in genes | 691 | 0.57 | 656 | 84, 84, 84 | 8.8 | 83.1% | 68% | 0.73 | 0.47 | none 100% | 0% | 20% | chr19 51%, chr7 8% |
| HERVH: 21-base repeat | 666 | 0.09 | 352 | 18, 42, 44 | 3.5 | 91.8% | 87% | 0.81 | 0.46 | LTR 98% | 98% | 6% | chr3 9%, chr4 9% |
| LTR7: 50-base repeat | 605 | 0.06 | 272 | 50, 51, 51 | 1.9 | 91.3% | 22% | 0.86 | 0.46 | LTR 100% | 100% | 4% | chr4 9%, chr2 8% |
| ACATCAGGCCCCA… (18 bases) and its like | 518 | 0.22 | 213 | 18, 18, 37 | 6.3 | 82.6% | 41% | 0.61 | 0.46 | satellite 61% | 3% | 79% | chr14 22%, chr22 11% |
| LTR7B: 31-base repeat | 515 | 0.06 | 261 | 31, 31, 34 | 2.8 | 93.1% | 79% | 0.79 | 0.46 | LTR 100% | 98% | 8% | chr1 9%, chr2 8% |
| AACCCT, the repeat of chromosome ends | 501 | 0.22 | 200 | 6, 11, 37 | 8.5 | 87.0% | 63% | 0.71 | 0.45 | simple repeat 61% | 3% | 60% | chrY 20%, chr2 8% |
| alpha satellite, second family | 499 | 4.14 | 433 | 171, 172, 172 | 27.9 | 84.4% | 95% | 0.88 | 0.46 | satellite 98% | 0% | 13% | chr11 14%, chr7 12% |
| THE1: 54-base repeat | 495 | 0.06 | 468 | 54, 54, 57 | 2.1 | 92.1% | 31% | 0.85 | 0.47 | LTR 100% | 97% | 4% | chrX 12%, chr4 10% |
| SATR2 | 459 | 0.30 | 342 | 62, 63, 78 | 5.6 | 84.4% | 73% | 0.74 | 0.48 | satellite 97% | 0% | 56% | chr11 15%, chr3 14% |
| MER52: 70-base repeat | 457 | 0.10 | 453 | 68, 70, 71 | 2.7 | 87.6% | 50% | 0.76 | 0.46 | LTR 100% | 100% | 3% | chr4 10%, chr2 9% |
| LTR10: 28-base repeat | 448 | 0.05 | 226 | 20, 28, 29 | 2.8 | 93.3% | 78% | 0.68 | 0.48 | LTR 94% | 90% | 4% | chr2 8%, chr3 8% |
| LTR12: 50-base repeat | 428 | 0.04 | 304 | 50, 50, 50 | 2.0 | 94.9% | 69% | 0.86 | 0.47 | LTR 100% | 100% | 4% | chr6 11%, chr3 9% |
| AAAGCGGGACTTG… (64 bases) and its like | 421 | 0.09 | 354 | 58, 61, 65 | 2.8 | 92.2% | 70% | 0.72 | 0.44 | LTR 100% | 98% | 5% | chr2 11%, chr4 10% |
| HSat1B on chrY: long AT-rich units, third family | 413 | 0.70 | 314 | 416, 454, 605 | 3.4 | 78.7% | 7% | 0.82 | 0.46 | simple repeat 100% | 0% | 26% | chrY 100% |
| AAAAAAGAAACTA… (990 bases) and its like | 357 | 0.44 | 357 | 378, 425, 1037 | 2.0 | 94.6% | 68% | 0.69 | 0.47 | L1 100% | 0% | 7% | chrX 14%, chr6 10% |
| AAAACAGAAGTGA… (20 bases) and its like | 342 | 0.02 | 263 | 19, 20, 22 | 2.4 | 91.9% | 29% | 0.61 | 0.49 | LTR 51% | 75% | 11% | chr1 11%, chr2 8% |
| AAAGATCACAAGG… (26 bases) and its like | 294 | 0.03 | 177 | 25, 35, 52 | 2.3 | 92.6% | 43% | 0.72 | 0.48 | LTR 92% | 89% | 7% | chr4 12%, chr2 9% |
| AAAAAAAAAAAAA… (273 bases) and its like | 287 | 0.16 | 277 | 215, 226, 241 | 2.0 | 91.5% | 40% | 0.80 | 0.46 | Alu 100% | 0% | 15% | chr1 12%, chr2 12% |
| ACAGCGGCCTCTC… (32 bases) and its like | 257 | 0.13 | 156 | 31, 33, 134 | 5.5 | 79.0% | 18% | 0.77 | 0.46 | other 100% | 0% | 89% | chr7 78%, chr1 5% |
| AAGGCCTCACTGAC and its like | 248 | 0.06 | 147 | 14, 15, 46 | 5.8 | 83.7% | 41% | 0.70 | 0.46 | satellite 80% | 4% | 69% | chr9 20%, chr19 10% |
| ACRO1 | 239 | 0.37 | 43 | 144, 147, 147 | 9.7 | 88.8% | 98% | 0.94 | 0.47 | satellite 100% | 0% | 100% | chr22 33%, chr15 18% |
| ribosomal DNA: 37-base repeat | 224 | 0.02 | 2 | 35, 37, 37 | 2.4 | 86.5% | 0% | 0.95 | 0.40 | none 100% | 0% | 100% | chr13 34%, chr21 25% |
| ribosomal DNA: 54-base repeat | 203 | 0.05 | 2 | 54, 54, 54 | 4.8 | 77.0% | 0% | 0.98 | 0.34 | none 100% | 0% | 100% | chr13 37%, chr21 28% |
| HSAT4 | 195 | 0.24 | 143 | 35, 35, 111 | 8.5 | 81.3% | 61% | 0.83 | 0.47 | satellite 93% | 0% | 0% | chr19 57%, chrX 22% |
| MSR1 | 170 | 0.07 | 93 | 36, 37, 38 | 8.2 | 91.5% | 89% | 0.85 | 0.44 | satellite 98% | 0% | 3% | chr19 98% |
| ribosomal DNA: repeat of about 730 bases | 164 | 0.39 | 13 | 699, 734, 830 | 2.7 | 94.3% | 100% | 0.94 | 0.45 | none 100% | 0% | 100% | chr13 46%, chr21 34% |
| HSat1A | 124 | 13.35 | 58 | 42, 83, 378 | 163.2 | 89.3% | 74% | 0.92 | 0.49 | satellite 100% | 0% | 27% | chr13 58%, chr21 14% |
| CER | 81 | 0.96 | 17 | 48, 48, 48 | 90.6 | 88.1% | 100% | 0.94 | 0.48 | satellite 100% | 0% | 96% | chr22 23%, chr21 16% |
| HSat3 on chr15: long units | 23 | 2.72 | 23 | 890, 958, 1802 | 38.6 | 89.9% | 87% | 0.85 | 0.47 | satellite 61% | 0% | 0% | chr15 100% |
| HSat3 on chrY: long units | 17 | 2.94 | 17 | 677, 1085, 1489 | 53.3 | 97.8% | 100% | 0.78 | 0.47 | simple repeat 53% | 0% | 35% | chrY 100% |
| HSat3 on chrY: long units, second family | 10 | 1.33 | 10 | 1302, 1837, 1984 | 45.9 | 90.2% | 100% | 0.81 | 0.47 | satellite 80% | 0% | 60% | chrY 100% |
| in no family: no unit 0.8 alike among its 30 nearest | 95,024 | 19.74 | 93,431 | 21, 36, 103 | | | 63% | | | none 62% | | | |

## By bases

The families that cover most bases, each base counted once.

| family | Mb | arrays |
| --- | ---: | ---: |
| HSat2 and HSat3 (units built from AATGG) | 91.25 | 51,637 |
| alpha satellite | 79.38 | 1,019 |
| Alu: a whole element as the unit | 15.00 | 21,564 |
| HSat1A | 13.35 | 124 |
| AACTATATAATATATTATATAT and other AT-rich units | 8.09 | 40,398 |
| AATATAT and its variants | 6.43 | 28,988 |
| AG, and runs of A that end in G | 5.89 | 68,272 |
| AC | 5.85 | 94,286 |
