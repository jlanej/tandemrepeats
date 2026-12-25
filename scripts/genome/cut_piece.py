#!/usr/bin/env python3
"""Cut one stretch of one sequence out of a FASTA file (plain or .gz): cut_piece.py GENOME NAME START END OUT (START from 0)."""
import gzip
import sys
path, name, lo, hi, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
handle = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
parts, pos, here = [], 0, False
with handle:
    for line in handle:
        if line[0] == '>':
            if here:
                break
            here = line[1:].split()[0] == name
            pos = 0
            continue
        if not here:
            continue
        n = len(line) - 1
        if pos + n > lo and pos < hi:
            parts.append(line[max(0, lo - pos):min(n, hi - pos)])
        pos += n
        if pos >= hi:
            break
seq = ''.join(parts).upper()
assert len(seq) == hi - lo, (len(seq), hi - lo)
with open(out, 'w') as o:
    o.write(f'>{name} @offset={lo}\n' + '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60)) + '\n')
print(f'{name}:{lo + 1}-{hi} -> {out}')
