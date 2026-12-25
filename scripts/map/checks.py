#!/usr/bin/env python3
"""Check the one shortcut the map of repeats takes: that a unit's relatives are among its nearest by word make-up.

  python3 scripts/map/checks.py WORK

links.py aligns each unit only to its 30 nearest units by word make-up, and
layout.R calls a unit "alone" when none of those 30 is at least 0.8 alike. A
relative that shares few short words with a unit would be missed. So this
script draws units at random from those called alone and aligns each of them
to every other unit there is, with no screen at all, and counts how often a
unit 0.8 alike turns up after all.

Two more searches say how to read that count. The same units are searched
again with their bases shuffled: a shuffled unit has no relatives, so what it
finds is what chance alone gives among so many units. And units that are in a
family are searched, to see whether the full search finds them a better match
than the screen did.

A last count asks how much of the sorting into families chance alone would
give. Units are drawn at random, their bases shuffled, and each shuffled unit
is put through the map's own steps: its 30 nearest units by word make-up are
found and aligned to it. The share of shuffled units that get a link, by unit
length, stands beside the share of real units that have one. A shuffle breaks
up the simple stretches a unit has, which makes it a lenient test (Wheeler and
others 2013, doi:10.1093/nar/gks1265), so the same units are also read
backwards, from the last base to the first on the same strand, and put
through the same steps.

Writes WORK/checks.json. Needs numpy and a C compiler. About 12 minutes on 10
cores for 200 units of each kind; --chance-only does the last count alone, in
under a minute.
"""
import argparse
import json
import multiprocessing
import os
import random
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402
import links  # noqa: E402
from features import word_matrix  # noqa: E402

_UNITS = []
CLASSES = ((1, 19), (20, 39), (40, 99), (100, 100000))


def _start(work):
    global _UNITS
    _UNITS = links.read_units(work)
    A.lib()


def _best(job):
    """The unit most alike to a sequence among all units but one, and how alike."""
    key, a, skip = job
    top, at = 0.0, -1
    for v, b in enumerate(_UNITS):
        if v == skip:
            continue
        s = A.share(a, b)
        if s <= top:
            continue                      # the smaller of the two shares cannot beat the best so far
        s = min(s, A.share(b, a))
        if s > top:
            top, at = s, v
    return key, at, top


def by_chance(work, units, screened, family, linked, candidates, rng, per_class=400):
    """Units shuffled, and units read backwards, put through the map's own screen and alignment: how many get a link, by unit length.

    A made-up unit can only be linked to one of its own 30 candidates, so the
    real units it is set beside are counted by the same rule ('real_linked').
    A real unit can also be linked because it is among another unit's
    candidates; 'all_in_a_family' counts units by that fuller rule, which is
    the one the families are made by. '..._to_its_family' counts the made-up
    units with a link to a unit of the family that the unit they were made
    from is in.
    """
    A.lib()
    x = np.load(os.path.join(work, 'units.words.npy'))
    lengths = np.array([len(u) for u in units])

    def tried(made, sample):
        words, _ = word_matrix(made)
        dots = words @ x.T
        dots[np.arange(len(sample)), sample] = -1.0          # the unit it was made from does not count
        nearest = np.argpartition(dots, dots.shape[1] - candidates, axis=1)[:, -candidates:]
        got, home = 0, 0
        for seq, row, u in zip(made, nearest, sample):
            best, at_home = 0.0, False
            for v in row:
                s = A.share(seq, units[v])
                mine = family[u] > 0 and family[v] == family[u]
                if s > best or (mine and not at_home and s >= linked):
                    both = min(s, A.share(units[v], seq))
                    best = max(best, both)
                    at_home = at_home or bool(mine and both >= linked)
            got += best >= linked
            home += at_home
        return int(got), int(home)

    out = []
    for lo, hi in ((7, 12), (13, 19), (20, 39), (40, 99), (100, 100000)):
        pool = np.flatnonzero((lengths >= lo) & (lengths <= hi))
        sample = rng.sample([int(u) for u in pool], min(per_class, len(pool)))
        shuffled = []
        for u in sample:
            bases = list(units[u])
            rng.shuffle(bases)
            shuffled.append(''.join(bases))
        got, home = tried(shuffled, sample)
        back, back_home = tried([units[u][::-1] for u in sample], sample)
        out.append({'unit_length': [lo, hi], 'units': len(sample), 'shuffled_linked': got, 'shuffled_linked_to_its_family': home,
                    'backwards_linked': back, 'backwards_linked_to_its_family': back_home,
                    'real_linked': int((screened[sample] >= linked).sum()), 'in_a_family': int((family[sample] > 0).sum()),
                    'all_real_units': int(len(pool)), 'all_in_a_family': int((family[pool] > 0).sum())})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('--sample', type=int, default=200, help='units drawn of each kind (default 200)')
    ap.add_argument('--processes', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--chance-only', action='store_true', help='only count what shuffled units get, and add it to checks.json')
    args = ap.parse_args()
    started = time.time()
    layout = os.path.join(args.work, 'units.layout.tsv')
    head = open(layout).readline().rstrip('\n').split('\t')
    family = np.loadtxt(layout, skiprows=1, delimiter='\t', usecols=head.index('family')).astype(np.int64)
    info = json.load(open(os.path.join(args.work, 'units.layout.json')))
    nn = json.load(open(os.path.join(args.work, 'units.nn.json')))
    alike = np.fromfile(os.path.join(args.work, 'units.nn.alike.f32'), np.float32).reshape(nn['units'], nn['columns'])
    screened = alike[:, 1:].max(axis=1)                 # the best the screen found for each unit
    units = links.read_units(args.work)
    path = os.path.join(args.work, 'checks.json')
    if args.chance_only:
        out = json.load(open(path)) if os.path.exists(path) else {'linked': info['linked'], 'candidates': info['candidates'], 'all_units': len(units)}
        out['by_chance'] = by_chance(args.work, units, screened, family, info['linked'], info['candidates'], random.Random(20261226))
        json.dump(out, open(path, 'w'), indent=1)
        print(json.dumps(out['by_chance'], indent=1))
        return
    rng = random.Random(20261225)
    alone = rng.sample([int(u) for u in np.flatnonzero(family == 0)], args.sample)
    inside = rng.sample([int(u) for u in np.flatnonzero(family > 0)], args.sample)
    jobs = []
    for u in alone:
        jobs.append((('alone', u), units[u], u))
        bases = list(units[u])
        rng.shuffle(bases)
        jobs.append((('shuffled', u), ''.join(bases), u))
    jobs += [(('family', u), units[u], u) for u in inside]
    jobs.sort(key=lambda j: -len(j[1]))                 # the longest first, so the pool's last jobs are short ones
    text = {key: seq for key, seq, _ in jobs}
    found = {}
    with multiprocessing.Pool(args.processes, initializer=_start, initargs=(args.work,)) as pool:
        for k, (key, at, top) in enumerate(pool.imap_unordered(_best, jobs)):
            found[key] = (at, top)
            if (k + 1) % 50 == 0:
                print(f'[{time.time() - started:7.1f} s] {k + 1} of {len(jobs)} searches', file=sys.stderr, flush=True)

    def report(kind, sample):
        best = np.array([found[(kind, u)][1] for u in sample])
        had = screened[sample]
        length = np.array([len(units[u]) for u in sample])
        out = {
            'units': len(sample),
            'reach_linked': int((best >= info['linked']).sum()),
            'best_alike_tenth_middle_nine_tenths': [round(float(v), 3) for v in np.percentile(best, [10, 50, 90])],
            'by_unit_length': [{'unit_length': [lo, hi], 'units': int(((length >= lo) & (length <= hi)).sum()),
                                'reach_linked': int((best[(length >= lo) & (length <= hi)] >= info['linked']).sum())}
                               for lo, hi in CLASSES],
            'searched': [{'sequence': text[(kind, u)], 'search': round(float(found[(kind, u)][1]), 3),
                          'with': units[found[(kind, u)][0]]} for u in sample],
        }
        if kind != 'shuffled':
            out['search_beat_screen_by_0.05'] = int((best > had + 0.05).sum())
            out['screen_tenth_middle_nine_tenths'] = [round(float(v), 3) for v in np.percentile(had, [10, 50, 90])]
            for row, u in zip(out['searched'], sample):
                row['screen'] = round(float(screened[u]), 3)
        return out

    out = {'linked': info['linked'], 'candidates': info['candidates'], 'all_units': len(units),
           'alone': report('alone', alone), 'alone_shuffled': report('shuffled', alone), 'in_a_family': report('family', inside),
           'seconds': round(time.time() - started)}
    out['by_chance'] = by_chance(args.work, units, screened, family, info['linked'], info['candidates'], random.Random(20261226))
    with open(path, 'w') as handle:
        json.dump(out, handle, indent=1)
    print(json.dumps({k: (v if not isinstance(v, dict) else {a: b for a, b in v.items() if a != 'searched'}) for k, v in out.items()}, indent=1))


if __name__ == '__main__':
    main()
