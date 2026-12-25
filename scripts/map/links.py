#!/usr/bin/env python3
"""Read every pair of neighbouring units base against base.

  python3 scripts/map/links.py WORK

neighbours.py finds, for each unit, the units whose make-up in short words is
nearest. Words are a quick screen, and two long units can share many words
without lining up. So each such pair is read base against base here, by
alike.py: one unit is written out and the whole of it is laid along the other
written end to end, on either strand, at the least cost, and the share of its
bases that match is counted; then the same with the two exchanged. The
smaller of the two shares is how alike the pair is, from 0 to 1. alike.py
says exactly what that number is.

Writes WORK/units.links.npz: u and v (the two units of a pair, u < v), alike
(the smaller share), other (the larger share) and dist (the word distance);
the same pairs as two plain files for R (units.links.uv.i32, all u then all
v, and units.links.alike.f32); and WORK/units.nn.alike.f32, the same likeness
in the rows and columns of neighbours.py's own tables.

Needs numpy and a C compiler (see alike.py). About an hour of one core for
340,000 units and their 30 nearest, spread over the cores there are.
"""
import argparse
import json
import multiprocessing
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402

_UNITS = []


def read_units(work):
    out = []
    with open(os.path.join(work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            out.append(line.rstrip('\n').rsplit('\t', 1)[1])
    return out


def _start(work):
    global _UNITS
    _UNITS = read_units(work)
    A.lib()


def _job(pairs):
    out = np.empty((len(pairs), 2), np.float32)
    for r, (u, v) in enumerate(pairs):
        a, b = _UNITS[u], _UNITS[v]
        s, t = A.share(a, b), A.share(b, a)
        out[r] = (min(s, t), max(s, t))
    return out


def by_neighbour(work, n, cols, u, v, alike):
    """The same likeness laid out as neighbours.py lays out its neighbours: one row per unit, itself first."""
    idx = np.fromfile(os.path.join(work, 'units.nn.idx.i32'), np.int32).reshape(n, cols).astype(np.int64)
    me = np.repeat(np.arange(n, dtype=np.int64), cols)
    other = idx.ravel()
    key = np.minimum(me, other) * n + np.maximum(me, other)
    have = u.astype(np.int64) * n + v.astype(np.int64)
    order = np.argsort(have)
    at = np.searchsorted(have[order], key)
    at[at >= len(have)] = 0
    found = have[order][at] == key
    out = np.where(found, alike[order][at], 0.0).astype(np.float32)
    out[me == other] = 1.0
    out.reshape(n, cols).tofile(os.path.join(work, 'units.nn.alike.f32'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='folder features.py and neighbours.py wrote to')
    ap.add_argument('--k', type=int, default=30, help='nearest units of each unit that are aligned to it (default 30)')
    ap.add_argument('--processes', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:7.1f} s] {text}', file=sys.stderr, flush=True)

    meta = json.load(open(os.path.join(args.work, 'units.nn.json')))
    n, cols = meta['units'], meta['columns']
    idx = np.fromfile(os.path.join(args.work, 'units.nn.idx.i32'), np.int32).reshape(n, cols)[:, 1:args.k + 1]
    dist = np.fromfile(os.path.join(args.work, 'units.nn.dist.f32'), np.float32).reshape(n, cols)[:, 1:args.k + 1]
    me = np.repeat(np.arange(n, dtype=np.int64), idx.shape[1])
    other = idx.ravel().astype(np.int64)
    lo, hi = np.minimum(me, other), np.maximum(me, other)
    key, first = np.unique(lo * n + hi, return_index=True)
    u, v, d = key // n, key % n, dist.ravel()[first]
    keep = u != v
    u, v, d = u[keep], v[keep], d[keep]
    lengths = np.array([len(s) for s in read_units(args.work)], np.int64)
    out_to = np.maximum(2 * lengths, -(-A.WRITTEN // lengths) * lengths)          # how long each unit is when written out
    cost = out_to[u] * lengths[v] + out_to[v] * lengths[u]
    say(f'{len(u):,} pairs to align, {2 * cost.sum() / 1e12:.2f} trillion cells')

    order = np.argsort(-cost, kind='stable')           # the dearest first, so the pool's last jobs are the small ones
    target = cost.sum() / (args.processes * 40)
    jobs, at, run = [], 0, 0
    for r, i in enumerate(order):
        run += cost[i]
        if run >= target or r - at >= 20000:
            jobs.append(order[at:r + 1])
            at, run = r + 1, 0
    if at < len(order):
        jobs.append(order[at:])
    alike = np.zeros(len(u), np.float32)
    larger = np.zeros(len(u), np.float32)
    done = 0
    with multiprocessing.Pool(args.processes, initializer=_start, initargs=(args.work,)) as pool:
        work = ([(int(u[i]), int(v[i])) for i in job] for job in jobs)
        for job, out in zip(jobs, pool.imap(_job, work)):
            alike[job], larger[job] = out[:, 0], out[:, 1]
            done += len(job)
            if done * 20 // len(u) != (done - len(job)) * 20 // len(u):
                say(f'{done:,} of {len(u):,} pairs')
    np.savez(os.path.join(args.work, 'units.links.npz'), u=u.astype(np.int32), v=v.astype(np.int32), alike=alike,
             other=larger, dist=d)
    np.concatenate([u, v]).astype(np.int32).tofile(os.path.join(args.work, 'units.links.uv.i32'))
    alike.tofile(os.path.join(args.work, 'units.links.alike.f32'))
    by_neighbour(args.work, n, cols, u, v, alike)
    with open(os.path.join(args.work, 'units.links.json'), 'w') as handle:
        json.dump({'pairs': int(len(u)), 'k': args.k, 'seconds': round(time.time() - started),
                   'processes': args.processes}, handle, indent=1)
    say('written')


if __name__ == '__main__':
    main()
