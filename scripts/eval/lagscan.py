#!/usr/bin/env python3
"""Where a sequence equals itself L bases further on, for every L: a standard that needs no alignment and no annotation.

  python3 scripts/eval/lagscan.py GENOME.fa WORK                # every sequence, L = 1 .. 60,000
  python3 scripts/eval/lagscan.py GENOME.fa WORK --only chr21   # one sequence
  python3 scripts/eval/lagscan.py GENOME.fa WORK --check        # the fast loop against the plain one, on pieces of the genome

For one L, walk along the sequence and ask of each base whether it is the
same as the base L further on. An equal base counts +1 and an unequal one
-32; a stretch starts at an equal base, ends where the sum falls to zero, and
is cut back to where the sum was highest. More than 32 of every 33 bases of
such a stretch are equal, which is 97%. A stretch is kept when it has
1.9 L bases or more, and 25 at the least: with the L bases it is laid
against, that is 2.9 copies of a unit of L bases with 97% of the bases
equal, one copy to the next. Runs of that length with no unequal base at all
are kept too: they are the exact repeats.

Nothing else is assumed. A repeat that keeps to one unit length is found
however long its unit is. One whose copies differ in length is cut where the
length changes, so this is a floor under what repeats, not a count of it:
a repeat of 10 copies in which every copy has gained or lost a base against
the one before is not found at all.

Writes WORK/lagscan/NAME.npy for each sequence: rows of first base (from 0),
one past the last, L, unequal bases (-1 for an exact run), sorted by L. The
repeat such a row stands for runs from its first base to L past its last.
"""
import argparse
import json
import os
import sys
import time
from math import ceil
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

PENALTY = 32             # an unequal base against an equal one: stretches are then 97% equal
COPIES = 2.9             # copies a stretch must hold
FLOOR = 25               # and equal bases at the least, the floor Tandem Repeats Finder's score of 50 comes to
EDGES = [1, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536, 131072]


def need(lag):
    return max(FLOOR, ceil((COPIES - 1) * lag))


def stride(lag):
    """Every how many words a lag is tested: a kept stretch then still spans 15 tested words or more."""
    return 1 if lag < 2048 else 4 if lag < 8192 else 16 if lag < 32768 else 64


def scan(hi, lo, ok, n, lags, buffer):
    """All kept stretches of one sequence for the given lags (a range), as an int32 array of four columns."""
    dll = C.core()
    parts = []
    marks = np.zeros(len(hi) + 2, np.uint64)
    lags = list(lags)
    at = 0
    while at < len(lags):
        block = [lags[at]]
        while (len(block) < 64 and at + len(block) < len(lags) and lags[at + len(block)] == block[-1] + 1
               and stride(lags[at + len(block)]) == stride(block[0])):
            block.append(lags[at + len(block)])
        at += len(block)
        needs = np.array([need(lag) for lag in block], np.int64)
        while True:
            count = dll.lag_block(hi, lo, ok, n, block[0], len(block), PENALTY, needs, stride(block[0]), marks,
                                  buffer[0].ravel(), len(buffer[0]))
            if count <= len(buffer[0]):
                break
            buffer[0] = np.zeros((2 * count, 4), np.int32)
        if count:
            parts.append(buffer[0][:count].copy())
    return np.concatenate(parts) if parts else np.zeros((0, 4), np.int32)


def _task(job):
    work, name, n, first, last = job
    part = os.path.join(work, 'lagscan', 'parts', f'{name}.{first}.npy')
    if os.path.exists(part):
        return name, first, 0.0
    started = time.time()
    hi, lo, ok = [np.fromfile(os.path.join(work, 'planes', f'{name}.{p}.u64'), np.uint64) for p in ('hi', 'lo', 'ok')]
    out = scan(hi, lo, ok, n, range(first, last), [np.zeros((1 << 20, 4), np.int32)])
    tmp = f'{part}.{os.getpid()}.tmp.npy'
    np.save(tmp, out)
    os.replace(tmp, part)
    return name, first, time.time() - started


def check(work, fasta, fai, names, pieces=8, size=400_000, seed=1):
    """The fast loop against the plain one, on pieces of the genome, for single lags and whole blocks of lags of every stride."""
    dll = C.core()
    rng = np.random.default_rng(seed)
    single = sorted({int(x) for lo, hi, k in ((200, 2048, 60), (2048, 8192, 40), (8192, 32768, 40), (32768, 60_000, 40))
                     for x in rng.integers(lo, hi, k)} | {171, 340, 342, 1364, 2057, 2420, 3301, 4770, 5550})
    blocks = [range(1, 200), range(2040, 2140), range(8150, 8250), range(32700, 32800), range(44300, 44450)]
    lags = sorted(set(single).union(*blocks))
    same = differ = records = 0
    for piece in range(pieces):
        name = names[int(rng.integers(len(names)))]
        length = fai[name][0]
        at = int(rng.integers(0, max(1, length - size)))
        code = np.ascontiguousarray(C.chrom_codes(work, fasta, fai, name)[at:at + size])
        hi, lo, ok = C.planes(code)
        buffer = [np.zeros((1 << 18, 4), np.int32)]
        fast = np.concatenate([scan(hi, lo, ok, len(code), [lag], buffer) for lag in single if not any(lag in b for b in blocks)]
                              + [scan(hi, lo, ok, len(code), b, buffer) for b in blocks])
        plain_buffer = np.zeros((1 << 20, 4), np.int32)
        parts = []
        for lag in lags:
            count = dll.lag_islands_plain(code, len(code), lag, PENALTY, need(lag), plain_buffer.ravel(), len(plain_buffer))
            assert count <= len(plain_buffer)
            parts.append(plain_buffer[:count].copy())
        plain = np.concatenate(parts)
        a = set(map(tuple, fast.tolist()))
        b = set(map(tuple, plain.tolist()))
        same += len(a & b)
        differ += len(a ^ b)
        records += len(b)
        print(f'  {name}:{at:,}-{at + size:,}  {len(lags)} lags  plain {len(b):,} records, fast {len(a):,}, '
              f'in one only {len(a ^ b):,}', flush=True)
        for row in sorted(a ^ b)[:5]:
            print('    ', row, 'fast' if row in a else 'plain')
    print(f'check: {same:,} of {records:,} records of the plain loop are in the fast one exactly; {differ:,} records are in one only')
    return differ


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta', help='the genome, with its samtools index beside it')
    ap.add_argument('work', help='a folder for this script and the others in scripts/eval')
    ap.add_argument('--max-lag', type=int, default=60_000)
    ap.add_argument('--only', action='append', help='a sequence name; may be given more than once')
    ap.add_argument('--processes', type=int, default=6)
    ap.add_argument('--check', action='store_true', help='compare the fast loop with the plain one and stop')
    args = ap.parse_args()
    fai = C.read_fai(args.fasta)
    names = args.only or [n for n in fai if fai[n][0] > 1_000_000]
    started = time.time()
    for name in names:
        C.chrom_planes(args.work, args.fasta, fai, name)
    print(f'planes ready for {len(names)} sequences, {time.time() - started:.0f} s', flush=True)
    if args.check:
        sys.exit(1 if check(args.work, args.fasta, fai, names) else 0)
    out = os.path.join(args.work, 'lagscan')
    os.makedirs(os.path.join(out, 'parts'), exist_ok=True)
    edges = [e for e in EDGES if e <= args.max_lag] + [args.max_lag + 1]
    names = [name for name in names if not os.path.exists(os.path.join(out, name + '.npy'))]
    jobs = [(args.work, name, fai[name][0], a, b) for name in names for a, b in zip(edges, edges[1:])]
    jobs.sort(key=lambda j: -j[2])
    left = {name: len(edges) - 1 for name in names}
    spent = 0.0
    with Pool(args.processes) as pool:
        # a part that is already there, from a run that was stopped, is not made again
        for name, first, seconds in pool.imap_unordered(_task, jobs):
            spent += seconds
            left[name] -= 1
            if not left[name]:
                parts = [os.path.join(out, 'parts', f'{name}.{a}.npy') for a in edges[:-1]]
                rows = np.concatenate([np.load(p) for p in parts])
                np.save(os.path.join(out, name + '.npy'), rows)
                for p in parts:
                    os.remove(p)
                exact = int((rows[:, 3] < 0).sum())
                print(f'{name}: {len(rows) - exact:,} stretches, {exact:,} exact runs, {time.time() - started:.0f} s', flush=True)
    print(f'done: {time.time() - started:.0f} s on the clock, {spent:.0f} s of work in {args.processes} processes')
    if jobs:
        with open(os.path.join(out, 'run.json'), 'w') as handle:
            json.dump({'seconds': time.time() - started, 'seconds_of_work': spent, 'processes': args.processes, 'longest': args.max_lag,
                       'sequences': len(names)}, handle)


if __name__ == '__main__':
    main()
