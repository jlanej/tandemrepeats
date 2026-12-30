#!/usr/bin/env python3
"""Does tandem.py read a sequence the same way on its other strand?

  python3 scripts/eval/strand.py GENOME.fa ARRAYS.tsv WORK --name chr21

A repeat is the same repeat on either strand, so a detector should report
the same arrays for a sequence and for its reverse complement. This writes
the reverse complement of one sequence, runs tandem.py on it, puts the
arrays back on the forward coordinates and sets them beside the arrays the
table has for that sequence: how many arrays have the same two ends and the
same unit length, and how many bases are in arrays of both runs, of one, of
the other. Nothing here says which run is right where they differ.

Writes WORK/strand.NAME.json and keeps WORK/strand/NAME.rc.arrays.tsv.
"""
import argparse
import json
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

COMPLEMENT = bytes.maketrans(b'ACGTN', b'TGCAN')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta')
    ap.add_argument('arrays')
    ap.add_argument('work')
    ap.add_argument('--name', default='chr21')
    ap.add_argument('--processes', type=int, default=4)
    args = ap.parse_args()
    fai = C.read_fai(args.fasta)
    n = fai[args.name][0]
    folder = os.path.join(args.work, 'strand')
    os.makedirs(folder, exist_ok=True)
    rc_fa = os.path.join(folder, args.name + '.rc.fa')
    rc_tsv = os.path.join(folder, args.name + '.rc.arrays.tsv')
    if not os.path.exists(rc_tsv):
        seq = C.fetch(args.fasta, fai, args.name).translate(COMPLEMENT)[::-1]
        with open(rc_fa, 'wb') as handle:
            handle.write(b'>' + args.name.encode() + b'\n')
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + b'\n')
        started = time.time()
        tandem = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tandem.py')
        with open(rc_tsv + '.tmp', 'w') as handle:
            subprocess.run([sys.executable, tandem, '--processes', str(args.processes), rc_fa], stdout=handle, check=True)
        os.replace(rc_tsv + '.tmp', rc_tsv)
        os.remove(rc_fa)
        print(f'tandem.py on the reverse complement of {args.name}: {time.time() - started:.0f} s', flush=True)
    fwd = C.read_arrays(args.arrays)
    rows = C.by_name(fwd)[args.name]
    f0, f1, fp = fwd['start'][rows], fwd['end'][rows], fwd['period'][rows]
    rev = C.read_arrays(rc_tsv)
    r0, r1, rp = n - rev['end'], n - rev['start'], rev['period']
    a = {(int(s), int(e), int(p)) for s, e, p in zip(f0, f1, fp)}
    b = {(int(s), int(e), int(p)) for s, e, p in zip(r0, r1, rp)}
    ends_a = {(s, e) for s, e, p in a}
    ends_b = {(s, e) for s, e, p in b}
    fm, rm = C.mask_of(n, f0, f1), C.mask_of(n, r0, r1)
    # each array of the forward run that the other run does not have exactly: the array of the other run that shares most bases with it
    rest = sorted(a - b)
    kinds = {'ends within 5 bases, same unit': 0, 'ends within 5 bases, another unit': 0, 'nine tenths shared, same unit': 0,
             'nine tenths shared, another unit': 0, 'shares less': 0, 'shares nothing': 0}
    bases = dict.fromkeys(kinds, 0)
    shifts = []
    examples = {k: [] for k in kinds}
    for s, e, p in rest:
        over = np.minimum(e, r1) - np.maximum(s, r0)
        j = int(over.argmax())
        best, size, unit = int(over[j]), int(r1[j] - r0[j]), int(rp[j])
        if best <= 0:
            kind = 'shares nothing'
        elif abs(int(r0[j]) - s) <= 5 and abs(int(r1[j]) - e) <= 5:
            kind = 'ends within 5 bases, same unit' if unit == p else 'ends within 5 bases, another unit'
            shifts.append(max(abs(int(r0[j]) - s), abs(int(r1[j]) - e)))
        elif best >= 0.9 * (e - s) and best >= 0.9 * size:
            kind = 'nine tenths shared, same unit' if unit == p else 'nine tenths shared, another unit'
        else:
            kind = 'shares less'
        kinds[kind] += 1
        bases[kind] += e - s
        if len(examples[kind]) < 5:
            examples[kind].append([s + 1, e, p, int(r0[j]) + 1, int(r1[j]), unit])
    out = {'name': args.name, 'bases': n, 'forward_arrays': len(a), 'reverse_arrays': len(b), 'same_ends_and_unit': len(a & b),
           'same_ends': len(ends_a & ends_b), 'forward_bases': int(fm.sum()), 'reverse_bases': int(rm.sum()), 'both': int((fm & rm).sum()),
           'forward_only': int((fm & ~rm).sum()), 'reverse_only': int((rm & ~fm).sum()),
           'not_the_same': len(rest), 'kinds': kinds, 'kinds_bases': bases, 'examples': examples}
    # the same by array length, since the long arrays are the satellites
    out['by_length'] = {}
    for label, lo, hi in (('under 100 bases', 0, 100), ('100 to 999', 100, 1000), ('1,000 to 9,999', 1000, 10_000), ('10,000 and over', 10_000, 10**12)):
        mine = {x for x in a if lo <= x[1] - x[0] < hi}
        out['by_length'][label] = [len(mine), len(mine & b), len({(x[0], x[1]) for x in mine} & ends_b)]
    with open(os.path.join(args.work, f'strand.{args.name}.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
