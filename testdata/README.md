# Two loci with the answers worked out by hand

`scripts/tandem_check.py` holds the detector to these two tandem repeats on chr21. Each is given in T2T-CHM13v2.0 and in both haplotypes of ten people from HPRC Release 2. Both were read base by base before the detector was written, so the tables here are the answers, not the detector's output.

## chr21_44892893-44893004: a CTTT repeat in *DIP2A*

`chr21:44,892,893-44,893,004` in CHM13 is 112 bases: `TGCTTG`, a run of T, CTTT ten times, CTTTT three times, 23 bases that do not repeat, a run of 17 T, and `GAGACG`.

| file | what it is |
| --- | --- |
| `locus.fa` | That interval in CHM13 and its counterpart in each haplotype: 21 records of 89 to 120 bases |
| `flank1kb.fa` | The same 21 with 1 kb on each side |
| `alleles.tsv` | One row per record: where it comes from, its length, and its parts counted by hand (`lead_t`, `cttt`, `ctttt` and `poly_t` are the first run of T, the two kinds of unit and the last run of T) |

## chr21_43867138-43869465: a 36-base repeat in intron 32 of *COL18A1*

| file | what it is |
| --- | --- |
| `region.fa` | `chr21:43,864,701-43,870,601` in CHM13 and its counterpart in GRCh38 and in each haplotype: 22 records of 3,465 to 7,340 bases, 5,901 in CHM13. Each holds the 36-base array with a 61-base repeat before it and a 43-base repeat after it |
| `region_segments.tsv` | One row per record: the length of each part of that window, the three repeats among them |
| `alleles.tsv` | One row per array, 21 of them: where it comes from, its length (577 to 2,659 bases), how many units it has and the units that spell it, one character per kind of unit |
| `units.tsv` | The 43 kinds of unit, with their bases |

## Reading the files

Positions in the tables are 0-based and end-exclusive. A FASTA header gives the record's 1-based position in its source, and an `@offset=` tag with the number to add to a position in the record to get its position in the source. The `hifi` columns count the HiFi reads that span the repeat and how far they agree with the assembly.

Sources: T2T-CHM13v2.0 from UCSC's `hs1` assembly, and the HPRC Release 2 assemblies, found through the [HPRC data tables](https://github.com/human-pangenomics/hprc_intermediate_assembly).
