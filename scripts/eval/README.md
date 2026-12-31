# scripts/eval

Scripts that set `scripts/tandem.py` beside the sequence itself, beside three annotations, and beside made-up arrays whose answer is known. They read the detector's table and the genome and change neither. The report they write is in [`eval/`](../../eval/).

Two of them are offered as additions beside the detector's table: `long_units.py`, for arrays with units over 2,000 bases, and `periods.py`, for the lengths at which each large array repeats. Each writes a table of its own. Nothing else in the repository uses them.

Every script takes its files and folders as arguments and says in its first lines what it does. `WORK` is any folder with about 10 GB free.

| script | what it does | what it writes into `WORK` |
| --- | --- | --- |
| `lagscan.py` | For every L from 1 to 60,000: the stretches in which the sequence is the same L bases further on, at that one L, for 2.9 copies or more (25 bases at the least) with 97% of the bases equal, and those with no unequal base. No alignment, no annotation. | `lagscan/NAME.npy` |
| `gaps.py` | The arrays beside that scan, and beside Tandem Repeats Finder, the centromere satellite annotation and RepeatMasker: what each has that no array holds, in bases. | `gaps.json`, `gaps/*.tsv` |
| `periods.py` | For each array of 1,000 bases or more, in windows: the share of bases that equal the base L further on, for every L, and the steps of that curve. The tables give the share at the reported unit's own length and, in a column of its own, the best share at that length or one base either side, which is what the classes compare with. With `--planted`, the same on made-up arrays, beside three other ways of reading a longer length. | `periods.tsv`, `periods.windows.tsv`, `periods.json`, `planted.json` |
| `planted.py` | Made-up arrays for two questions: how far copies may be from their unit before `tandem.py` stops seeing them, and whether units over 2,000 bases are found. | `planted_drift.json`, `planted_long.json` |
| `long_units.py` | `tandem.py` with its longest unit raised, at the places where a repeat with a longer unit is known to be. | `long_units.tsv`, `long_units.json` |
| `strand.py` | `tandem.py` on the reverse complement of one sequence, set beside the table. | `strand.NAME.json` |
| `check.py` | Counts the main numbers a second time by other code, and the loops against plain ones. Stops at the first statement that does not hold. | nothing |
| `figdata.py`, `figures.R`, `report.py` | The small tables behind the figures, the figures, and the report with its numbers filled in. | `fig/`, and the report folder |
| `common.py`, `eval_core.c` | What the others share: the genome as arrays, the table of arrays, intervals, and the loops in C, compiled on first use as `tandem_core.c` is. | `codes/`, `planes/` |

They need Python 3.10 or later with `numpy`, a C compiler, `samtools` to index the genome, and for the figures R with `ragg` and `jsonlite`. They fetch nothing themselves. The commands, in order, and where each file they read comes from, are in [`eval/METHODS.md`](../../eval/METHODS.md).
