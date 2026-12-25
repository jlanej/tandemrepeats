#!/usr/bin/env python3
"""Check a whole-assembly run of tandem.py against earlier runs on parts of the same assembly.

  checks.py GENOME.arrays.tsv CHR21.arrays.tsv GENES.arrays.tsv GENES.json

1. chr21's lines in the whole-assembly output against the run on chr21 alone.
2. The arrays in each of 35 gene slices against the run on the slices alone.
"""
import csv
import json
import sys
from collections import defaultdict

csv.field_size_limit(1 << 30)
genome_path, chr21_path, genes_path, index_path = sys.argv[1:5]

by_name = defaultdict(list)
chr21_lines = []
with open(genome_path) as handle:
    header = handle.readline()
    for line in handle:
        f = line.split('\t', 10)
        by_name[f[0]].append((int(f[1]), int(f[2]), int(f[4]), f[9], f[5], f[6], f[8]))
        if f[0] == 'chr21':
            chr21_lines.append(line)

# ---- 1. chr21
with open(chr21_path) as handle:
    alone_header = handle.readline()
    alone = handle.readlines()
same = alone == chr21_lines
print(f'chr21: {len(chr21_lines):,} lines in the whole-genome run, {len(alone):,} in the run on chr21 alone; '
      + ('every line identical, all 17 columns' if same else 'NOT identical'))
if not same:
    a, b = set(alone), set(chr21_lines)
    print(f'  only alone: {len(a - b):,}; only in the whole-genome run: {len(b - a):,}')
    for line in sorted(a - b, key=lambda x: int(x.split("\t")[1]))[:8]:
        print('   alone   ', '\t'.join(line.split('\t')[:10])[:150])
    for line in sorted(b - a, key=lambda x: int(x.split("\t")[1]))[:8]:
        print('   genome  ', '\t'.join(line.split('\t')[:10])[:150])

# ---- 2. the gene slices
places = json.load(open(index_path))
slices = defaultdict(list)
with open(genes_path) as handle:
    for r in csv.DictReader(handle, delimiter='\t'):
        slices[r['name']].append((int(r['start']), int(r['end']), int(r['period']), r['consensus'], r['copies'], r['identity'], r['bounds']))
total = identical = genes_same = 0
print('\ngene slices (the gene and 5,000 bases either side): arrays in the slice run / also in the whole-genome run with every field the same')
for gene in sorted(slices):
    chrom, begin, end = places[gene][:3]
    lo, hi = max(0, begin - 1 - 5000), end + 5000
    mine = slices[gene]
    there = set(c for c in by_name[chrom] if c[0] > lo and c[1] <= hi)
    ok = [c for c in mine if c in there]
    missing = [c for c in mine if c not in there]
    extra = [c for c in there if c not in set(mine)]
    total += len(mine)
    identical += len(ok)
    genes_same += not missing and not extra
    line = f'  {gene:8s} {chrom:6s} {len(mine):4d} / {len(ok):4d}'
    if missing or extra:
        def edge(c):
            return min(c[0] - 1 - lo, hi - c[1])
        line += '   differ: ' + '; '.join(f"slice only {c[0]}-{c[1]} unit {c[2]} ({edge(c):,} from the slice edge)" for c in missing[:3])
        line += ' | ' + '; '.join(f"genome only {c[0]}-{c[1]} unit {c[2]} ({edge(c):,} from the slice edge)" for c in extra[:3])
    print(line)
print(f'\n  {identical:,} of {total:,} arrays identical; {genes_same} of {len(slices)} gene slices with exactly the same arrays')
