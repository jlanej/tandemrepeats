#!/usr/bin/env python3
"""For every distinct unit, the units most like it, found by exact search.

  python3 scripts/map/neighbours.py WORK

Reads WORK/units.words.npy, written by features.py: one row per unit, the
square roots of the shares of its words of 3, 4, 5 and 6 bases. The distance
between two rows is the Hellinger distance between two units' make-ups,
summed over the four word lengths and scaled to run from 0 (the same words in
the same shares) to 1 (no word in common).

Every unit is compared with every other one, so the neighbours are the true
nearest, not an estimate. Writes WORK/units.nn.idx.i32 and
WORK/units.nn.dist.f32, each with K + 1 columns: a unit itself first, then
its K nearest, nearest first.

Needs numpy. About 18 minutes for 340,000 units on 10 cores.
"""
import argparse
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np


def nearest(x, k, block=4096, threads=8, say=None):
    """Indices and distances of each row's k nearest rows, itself first. Rows must all have the same length."""
    n = x.shape[0]
    norm2 = float((x[0] * x[0]).sum())
    idx = np.empty((n, k + 1), np.int32)
    dist = np.empty((n, k + 1), np.float32)

    def top(args):
        dots, lo = args
        m = dots.shape[0]
        part = np.argpartition(dots, n - k - 1, axis=1)[:, n - k - 1:]
        vals = np.take_along_axis(dots, part, 1)
        order = np.argsort(-vals, axis=1, kind='stable')
        part = np.take_along_axis(part, order, 1)
        vals = np.take_along_axis(vals, order, 1)
        me = np.arange(lo, lo + m)
        for r in range(m):                          # itself first, whatever ties it has
            if part[r, 0] != me[r]:
                at = np.flatnonzero(part[r] == me[r])
                j = at[0] if len(at) else k
                part[r, 1:j + 1] = part[r, :j].copy()
                vals[r, 1:j + 1] = vals[r, :j].copy()
                part[r, 0] = me[r]
                vals[r, 0] = norm2
        return lo, part, vals

    with ThreadPoolExecutor(threads) as pool:
        for a in range(0, n, block):
            dots = x[a:a + block] @ x.T
            step = -(-dots.shape[0] // threads)
            jobs = [(dots[s:s + step], a + s) for s in range(0, dots.shape[0], step)]
            for lo, part, vals in pool.map(top, jobs):
                idx[lo:lo + len(part)] = part
                dist[lo:lo + len(part)] = np.sqrt(np.maximum(0.0, 1.0 - vals / norm2))
                dist[lo:lo + len(part), 0] = 0.0
            if say:
                say(f'{min(n, a + block):,} of {n:,}')
    return idx, dist


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='folder features.py wrote to')
    ap.add_argument('--k', type=int, default=30, help='neighbours kept for each unit (default 30)')
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:7.1f} s] {text}', file=sys.stderr, flush=True)

    x = np.load(os.path.join(args.work, 'units.words.npy'))
    say(f'{x.shape[0]:,} units, {x.shape[1]:,} columns')
    idx, dist = nearest(x, args.k, say=say)
    idx.tofile(os.path.join(args.work, 'units.nn.idx.i32'))
    dist.tofile(os.path.join(args.work, 'units.nn.dist.f32'))
    with open(os.path.join(args.work, 'units.nn.json'), 'w') as handle:
        json.dump({'units': int(x.shape[0]), 'columns': args.k + 1, 'k': args.k,
                   'distance': 'sqrt(1 - mean over word lengths of the Bhattacharyya coefficient), 0 to 1',
                   'seconds': round(time.time() - started)}, handle, indent=1)
    say('written')


if __name__ == '__main__':
    main()
