#!/usr/bin/env python3
"""Where tandem.py stands on one genome, gap by gap, in bases and in arrays.

  python3 scripts/eval/gaps.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS

GENOME.fa has a samtools index beside it, ARRAYS.tsv is what tandem.py
printed for it, WORK is the folder lagscan.py wrote into, and TRACKS is the
folder of UCSC tracks that scripts/map/tracks.py fetched (WORK/tracks of the
map). Without --tracks only the part that needs the sequence alone is done.

Two kinds of statement are kept apart.

  What the sequence settles. lagscan.py marked every stretch in which the
  sequence equals itself L bases further on for 2.9 copies or more with 97%
  of the bases equal ("strict" below), and every such stretch with no unequal
  base ("exact"). Each base takes the smallest L of the stretches that hold
  it. That is set beside the arrays in both directions: what the strict test
  has and no array holds, and what unit an array has beside the L that the
  strict test finds over most of it.

  What another reading says. Tandem Repeats Finder, the centromere satellite
  annotation and RepeatMasker are other readings of the same bases. Where
  one of them has a repeat and no array holds it, the bases are counted and
  then put to the sequence again: is a base the same as the base one unit
  before it.

Writes WORK/gaps.json and, in WORK/gaps/, the lists behind it.
"""
import argparse
import json
import os
import sys
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

OWN = 2000               # tandem.py's longest unit
BINS = [(1, 1), (2, 6), (7, 29), (30, 99), (100, 499), (500, 2000), (2001, 10_000), (10_001, 60_000)]
UPPER = np.array([b for _, b in BINS])
LENGTHS = [(1, 24), (25, 199), (200, 999), (1000, 4999), (5000, 10**9)]
DIVERGED = [0, 5, 10, 15, 20, 25, 30, 35, 100]      # RepeatMasker's distance from its consensus, per cent


def bin_names():
    return [f'{a:,}' if a == b else f'{a:,}-{b:,}' for a, b in BINS]


def by_bin(values):
    """How many of the values fall into each of BINS."""
    return np.bincount(np.searchsorted(UPPER, values), minlength=len(BINS))[:len(BINS)].tolist()


def relation(lag, period):
    """How the strict lag of most of an array stands to its period: same, longer or shorter."""
    slack = np.where(period < 20, 0, np.maximum(2, 0.05 * np.maximum(lag, period)))
    out = np.full(len(lag), 'same', dtype=object)
    out[lag > period + slack] = 'longer'
    out[lag < period - slack] = 'shorter'
    return out


def measure(job):
    """Everything for one sequence."""
    fasta, arrays, work, tracks, name, rows = job
    started = time.time()
    dll = C.core()
    fai = C.read_fai(fasta)
    code = np.asarray(C.chrom_codes(work, fasta, fai, name))
    n = len(code)
    out = {'name': name, 'bases': n}

    # ---- the arrays
    a0, a1, period = rows['start'], rows['end'], rows['period']
    order = np.argsort(a1 - a0, kind='stable')                 # the longest array stands where several hold a base
    per = np.zeros(n, np.int32)
    dll.paint(per, n, a0[order].astype(np.int32), a1[order].astype(np.int32), period[order].astype(np.int32), len(order))
    inarr = per > 0
    sharp = C.mask_of(n, a0[rows['sharp']], a1[rows['sharp']])
    out['arrays'] = len(a0)
    out['array_bases'] = int(inarr.sum())
    out['sharp_bases'] = int(sharp.sum())

    # ---- the strict test
    scan = np.load(os.path.join(work, 'lagscan', name + '.npy'))
    isl = scan[scan[:, 3] >= 0]
    exact = scan[scan[:, 3] < 0]
    out['stretches'] = len(isl)
    out['exact_runs'] = len(exact)

    def smallest(rows_, floor=0):
        rows_ = rows_[rows_[:, 2] > floor]
        track = np.zeros(n, np.int32)
        order = np.argsort(-rows_[:, 2], kind='stable')        # painted from the longest lag down: the smallest stands
        r = rows_[order]
        dll.paint(track, n, np.ascontiguousarray(r[:, 0]), np.ascontiguousarray(r[:, 1] + r[:, 2]), np.ascontiguousarray(r[:, 2]), len(r))
        return track

    fund = smallest(isl)
    strict = fund > 0
    pure = smallest(exact) > 0
    out['strict_bases'] = int(strict.sum())
    out['exact_bases'] = int(pure.sum())
    out['strict_by_lag'] = by_bin(fund[strict])
    out['strict_in_arrays_by_lag'] = by_bin(fund[strict & inarr])
    out['exact_in_arrays'] = int((pure & inarr).sum())
    out['array_bases_strict'] = int((strict & inarr).sum())
    out['sharp_bases_strict'] = int((strict & sharp).sum())
    out['loose_bases'] = int((inarr & ~sharp).sum())
    out['loose_bases_strict'] = int((strict & inarr & ~sharp).sum())

    # strict stretches with a lag tandem.py looks for, in no array
    missed = strict & ~inarr & (fund <= OWN)
    s, e = C.runs_of(missed)
    out['missed_runs'] = []
    scratch = np.zeros(max(int((e - s).max()) if len(s) else 1, int((a1 - a0).max()) if len(a0) else 1, 1) + 1, np.int32)
    if len(s):
        mode, with_mode, above = np.zeros(len(s), np.int32), np.zeros(len(s), np.int64), np.zeros(len(s), np.int64)
        dll.modes(fund, s.astype(np.int64), e.astype(np.int64), len(s), mode, with_mode, above, scratch)
        edge = inarr[np.maximum(s - 1, 0)] | inarr[np.minimum(e, n - 1)]
        out['missed_by_length'] = [[int(((e - s >= lo) & (e - s <= hi) & edge).sum()), int((e - s)[(e - s >= lo) & (e - s <= hi) & edge].sum()),
                                    int(((e - s >= lo) & (e - s <= hi) & ~edge).sum()), int((e - s)[(e - s >= lo) & (e - s <= hi) & ~edge].sum())]
                                   for lo, hi in LENGTHS]
        keep = np.flatnonzero(e - s >= 100)
        out['missed_runs'] = [[name, int(s[k]), int(e[k]), int(mode[k]), bool(edge[k])] for k in keep]
    else:
        out['missed_by_length'] = [[0, 0, 0, 0] for _ in LENGTHS]

    # strict repeats with a lag beyond tandem.py's reach
    far = smallest(isl, OWN)
    s, e = C.runs_of(far > 0)
    out['long'] = []
    if len(s):
        scratch2 = np.zeros(int((e - s).max()) + 1, np.int32)
        mode, with_mode, above = np.zeros(len(s), np.int32), np.zeros(len(s), np.int64), np.zeros(len(s), np.int64)
        dll.modes(far, s.astype(np.int64), e.astype(np.int64), len(s), mode, with_mode, above, scratch2)
        ca = np.r_[0, np.cumsum(inarr, dtype=np.int32)]
        held = ca[e] - ca[s]
        del ca
        # the period of the array that holds most of it, and how much of it is strict at a shorter lag
        pmode, pwith, pabove = np.zeros(len(s), np.int32), np.zeros(len(s), np.int64), np.zeros(len(s), np.int64)
        dll.modes(per, s.astype(np.int64), e.astype(np.int64), len(s), pmode, pwith, pabove, scratch2)
        # the smallest strict lag of any length over most of it: a lag within reach there means this is a multiple of it
        fmode, fwith, fabove = np.zeros(len(s), np.int32), np.zeros(len(s), np.int64), np.zeros(len(s), np.int64)
        dll.modes(fund, s.astype(np.int64), e.astype(np.int64), len(s), fmode, fwith, fabove, scratch2)
        for k in range(len(s)):
            out['long'].append([name, int(s[k]), int(e[k]), int(mode[k]), int(with_mode[k]), int(held[k]), int(pmode[k]), int(pwith[k]),
                                int(fmode[k]), int(fwith[k])])
    del far
    beyond = fund > OWN
    out['beyond_bases'] = int(beyond.sum())
    out['beyond_in_arrays'] = int((beyond & inarr).sum())
    del beyond

    # each array: the strict lag over most of it
    mode, with_mode, above = np.zeros(len(a0), np.int32), np.zeros(len(a0), np.int64), np.zeros(len(a0), np.int64)
    if len(a0):
        dll.modes(fund, np.ascontiguousarray(a0), np.ascontiguousarray(a1), len(a0), mode, with_mode, above, scratch)
    out['array_mode'] = mode
    out['array_with_mode'] = with_mode
    out['array_strict'] = above

    if tracks:
        # ---- Tandem Repeats Finder
        trf = C.read_track(tracks, 'trf', name)
        t0 = np.array([int(r['start']) for r in trf], np.int64)
        t1 = np.array([int(r['end']) for r in trf], np.int64)
        tp = np.array([int(r['period']) for r in trf], np.int64)
        tc = np.array([float(r['copies']) for r in trf])
        ts = np.array([int(r['score']) for r in trf], np.int64)
        order = np.argsort(ts, kind='stable')                  # the record with the highest score stands
        tper = np.zeros(n, np.int32)
        dll.paint(tper, n, t0[order].astype(np.int32), t1[order].astype(np.int32), tp[order].astype(np.int32), len(order))
        intrf = tper > 0
        only = intrf & ~inarr
        out['trf_records'] = len(trf)
        out['trf_bases'] = int(intrf.sum())
        out['trf_only_bases'] = int(only.sum())
        out['trf_and_arrays'] = int((intrf & inarr).sum())
        out['arrays_only_bases'] = int((inarr & ~intrf).sum())
        out['arrays_only_strict'] = int((inarr & ~intrf & strict).sum())
        out['arrays_only_sharp'] = int((sharp & ~intrf).sum())
        out['trf_only_strict'] = int((only & strict).sum())

        def equal_share(where):
            """Of the bases at where, how many are the same as the base one unit of TRF's before them."""
            at = np.flatnonzero(where)
            at = at[at - tper[at] >= 0]
            return int((code[at] == code[at - tper[at]]).sum()), len(at)
        out['trf_only_equal'] = equal_share(only)
        out['trf_both_equal'] = equal_share(intrf & inarr)
        # chance: the same unit lengths at bases that neither has
        rng = np.random.default_rng(len(name) + n)
        free = np.flatnonzero(~intrf & ~inarr)
        at_only = np.flatnonzero(only)
        if len(free) and len(at_only):
            k = min(len(at_only), 2_000_000)
            at = rng.choice(free, k)
            lag = tper[rng.choice(at_only, k)]
            ok = (at - lag >= 0) & (code[at] < 4)
            out['chance_equal'] = [int((code[at[ok]] == code[at[ok] - lag[ok]]).sum()), int(ok.sum())]
        else:
            out['chance_equal'] = [0, 0]
        s, e = C.runs_of(only)
        edge = inarr[np.maximum(s - 1, 0)] | inarr[np.minimum(e, n - 1)]
        out['trf_only_by_length'] = [[int(((e - s >= lo) & (e - s <= hi) & edge).sum()), int((e - s)[(e - s >= lo) & (e - s <= hi) & edge].sum()),
                                      int(((e - s >= lo) & (e - s <= hi) & ~edge).sum()), int((e - s)[(e - s >= lo) & (e - s <= hi) & ~edge].sum())]
                                     for lo, hi in LENGTHS]
        keep = np.flatnonzero(e - s >= 200)
        cs = np.r_[0, np.cumsum(strict, dtype=np.int32)]
        eq = np.zeros(n, bool)
        at = np.flatnonzero(only)
        at = at[at - tper[at] >= 0]
        eq[at] = code[at] == code[at - tper[at]]
        ce = np.r_[0, np.cumsum(eq, dtype=np.int32)]
        out['trf_only_runs'] = [[name, int(s[k]), int(e[k]), int(tper[s[k]]), bool(edge[k]), int(cs[e[k]] - cs[s[k]]),
                                 int(ce[e[k]] - ce[s[k]])] for k in keep]
        del eq, ce
        # whole records of TRF that share no base with any array, by what TRF itself says of them
        ca = np.r_[0, np.cumsum(inarr, dtype=np.int32)]
        shared = ca[t1] - ca[t0]
        none = shared == 0
        below_copies = none & (tc < 1.9)
        below_excess = none & ~below_copies & (ts - 2 * tp < 30)
        beyond = none & ~below_copies & ~below_excess & (tp > OWN)
        rest = none & ~below_copies & ~below_excess & ~beyond
        out['trf_apart'] = {'records': int(none.sum()), 'bases': int((t1 - t0)[none].sum()),
                            'under 1.9 copies': [int(below_copies.sum()), int((t1 - t0)[below_copies].sum())],
                            'score under 30 beyond one copy': [int(below_excess.sum()), int((t1 - t0)[below_excess].sum())],
                            'unit over 2,000': [int(beyond.sum()), int((t1 - t0)[beyond].sum())],
                            'within what tandem.py reports': [int(rest.sum()), int((t1 - t0)[rest].sum())]}
        out['trf_apart_rest'] = [[name, int(t0[k]), int(t1[k]), int(tp[k]), float(tc[k]), int(ts[k]), int(cs[t1[k]] - cs[t0[k]])]
                                 for k in np.flatnonzero(rest)]
        del tper, intrf, only, cs, ca

        # ---- the centromere satellite annotation
        out['censat'] = {}
        for r in C.read_track(tracks, 'censat', name):
            a, b = int(r['start']), min(int(r['end']), n)
            c = out['censat'].setdefault(r['kind'], [0, 0, 0, 0])
            c[0] += b - a
            c[1] += int(inarr[a:b].sum())
            c[2] += int(strict[a:b].sum())
            c[3] += int((strict[a:b] & ~inarr[a:b]).sum())

        # ---- RepeatMasker: what it calls a satellite or a simple repeat, by how far it reads the copy from its consensus
        out['rmsk'] = {}
        for r in C.read_track(tracks, 'rmsk', name):
            cls = r['class']
            if not (cls.startswith('Satellite') or cls in ('Simple_repeat', 'Low_complexity')):
                continue
            a, b = int(r['start']), min(int(r['end']), n)
            key = r['name'] if cls.startswith('Satellite') else cls
            d = min(len(DIVERGED) - 2, int(np.searchsorted(DIVERGED, float(r['diverged']), side='right')) - 1)
            c = out['rmsk'].setdefault(key, [[0, 0] for _ in DIVERGED[:-1]])
            c[d][0] += b - a
            c[d][1] += int(inarr[a:b].sum())
    out['seconds'] = time.time() - started
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta')
    ap.add_argument('arrays')
    ap.add_argument('work')
    ap.add_argument('--tracks', help='the folder of tracks the map fetched')
    ap.add_argument('--only', action='append')
    ap.add_argument('--processes', type=int, default=3)
    args = ap.parse_args()
    started = time.time()
    fai = C.read_fai(args.fasta)
    table = C.read_arrays(args.arrays)
    index = C.by_name(table)
    names = args.only or [n for n in fai if n in index and os.path.exists(os.path.join(args.work, 'lagscan', n + '.npy'))]
    print(f'{len(table["name"]):,} arrays read, {len(names)} sequences, {time.time() - started:.0f} s', flush=True)
    jobs = []
    for name in sorted(names, key=lambda x: -fai[x][0]):
        rows = {k: table[k][index[name]] for k in ('start', 'end', 'period', 'copies', 'identity', 'sharp')}
        jobs.append((args.fasta, args.arrays, args.work, args.tracks, name, rows))
    results = {}
    with Pool(args.processes) as pool:
        for r in pool.imap_unordered(measure, jobs):
            results[r['name']] = r
            print(f"  {r['name']}: {r['seconds']:.0f} s", flush=True)
    folder = os.path.join(args.work, 'gaps')
    os.makedirs(folder, exist_ok=True)

    # per array: the strict lag over most of it
    mode = np.zeros(len(table['name']), np.int32)
    with_mode = np.zeros(len(table['name']), np.int64)
    above = np.zeros(len(table['name']), np.int64)
    for name in names:
        mode[index[name]] = results[name].pop('array_mode')
        with_mode[index[name]] = results[name].pop('array_with_mode')
        above[index[name]] = results[name].pop('array_strict')
    seen = np.zeros(len(table['name']), bool)
    for name in names:
        seen[index[name]] = True
    np.savez(os.path.join(folder, 'array_strict.npz'), mode=mode, with_mode=with_mode, strict=above, seen=seen)

    def total(key):
        return sum(results[name][key] for name in names)

    def total_list(key):
        return np.sum([results[name][key] for name in names], axis=0).tolist()

    summary = {'sequences': names, 'bins': bin_names(), 'lengths': [f'{a:,}-{b:,}' if b < 10**9 else f'{a:,} and over' for a, b in LENGTHS]}
    for key in ('bases', 'arrays', 'array_bases', 'sharp_bases', 'loose_bases', 'stretches', 'exact_runs', 'strict_bases', 'exact_bases',
                'exact_in_arrays', 'array_bases_strict', 'sharp_bases_strict', 'loose_bases_strict', 'beyond_bases', 'beyond_in_arrays'):
        summary[key] = total(key)
    for key in ('strict_by_lag', 'strict_in_arrays_by_lag', 'missed_by_length'):
        summary[key] = total_list(key)

    # arrays by how their unit stands to the strict lag over most of them
    bp = table['end'] - table['start']
    half = seen & (2 * with_mode >= bp)                        # one strict lag over half of the array or more
    rel = relation(mode[half].astype(np.int64), table['period'][half])
    summary['arrays_seen'] = int(seen.sum())
    summary['arrays_half_strict'] = [int(half.sum()), int(bp[half].sum())]
    # an array that holds two of the longer lag or more is made of units that come in sets; a shorter one lies inside a longer unit
    kind = rel.copy()
    lag_here = mode[half].astype(np.int64)
    kind[(rel == 'longer') & (bp[half] >= 2 * lag_here)] = 'units come in sets'
    kind[(rel == 'longer') & (bp[half] < 2 * lag_here)] = 'inside one longer unit'
    summary['relation'] = {k: [int((kind == k).sum()), int(bp[half][kind == k].sum())]
                           for k in ('same', 'units come in sets', 'inside one longer unit', 'shorter')}
    at = np.flatnonzero(half)
    sets = at[kind == 'units come in sets']
    summary['sets_within_reach'] = [int((mode[sets] <= OWN).sum()), int(bp[sets][mode[sets] <= OWN].sum())]
    summary['sets_beyond_reach'] = [int((mode[sets] > OWN).sum()), int(bp[sets][mode[sets] > OWN].sum())]
    for label, rows_ in (('unit_in_sets', sets), ('unit_inside_longer', at[kind == 'inside one longer unit']), ('unit_shorter', at[kind == 'shorter'])):
        with open(os.path.join(folder, label + '.tsv'), 'w') as handle:
            handle.write('name\tstart\tend\tbp\tperiod\tidentity\tstrict_lag\tbases_at_that_lag\tbounds\tnotes\n')
            for k in sorted(rows_, key=lambda k: -bp[k]):
                handle.write(f"{table['name'][k]}\t{table['start'][k] + 1}\t{table['end'][k]}\t{bp[k]}\t{table['period'][k]}\t"
                             f"{table['identity'][k]}\t{mode[k]}\t{with_mode[k]}\t{'sharp' if table['sharp'][k] else 'loose'}\t{table['notes'][k]}\n")

    # strict repeats with a lag beyond reach
    long_rows = [r for name in names for r in results[name]['long']]
    multiple = [r for r in long_rows if 0 < r[8] <= OWN and 2 * r[9] >= r[2] - r[1]]      # a lag within reach over half of it
    long_rows = [r for r in long_rows if not (0 < r[8] <= OWN and 2 * r[9] >= r[2] - r[1])]
    summary['long_multiples_of_a_unit_within_reach'] = [len(multiple), sum(r[2] - r[1] for r in multiple)]
    with open(os.path.join(folder, 'long.tsv'), 'w') as handle:
        handle.write('name\tstart\tend\tbp\tlag\tbases_at_that_lag\tcopies\tbases_in_arrays\tshare_in_arrays\tarray_period\tbases_at_that_period\n')
        for name, s, e, lag, with_lag, held, pmode, pwith, fmode, fwith in sorted(long_rows, key=lambda r: -(r[2] - r[1])):
            handle.write(f'{name}\t{s + 1}\t{e}\t{e - s}\t{lag}\t{with_lag}\t{(e - s) / lag:.1f}\t{held}\t{held / (e - s):.3f}\t{pmode}\t{pwith}\n')
    kinds = {'no array holds half of it': lambda r: 2 * r[5] < r[2] - r[1],
             'arrays hold half to nine tenths': lambda r: 2 * r[5] >= r[2] - r[1] and 10 * r[5] < 9 * (r[2] - r[1]),
             'arrays hold nine tenths or more': lambda r: 10 * r[5] >= 9 * (r[2] - r[1])}
    summary['long'] = {k: [sum(1 for r in long_rows if f(r)), sum(r[2] - r[1] for r in long_rows if f(r)),
                           sum(r[2] - r[1] - r[5] for r in long_rows if f(r))] for k, f in kinds.items()}
    summary['long_by_lag'] = {k: [[sum(1 for r in long_rows if f(r) and lo <= r[3] <= hi), sum(r[2] - r[1] for r in long_rows if f(r) and lo <= r[3] <= hi)]
                                  for lo, hi in BINS[6:]] for k, f in kinds.items()}

    missed = [r for name in names for r in results[name]['missed_runs']]
    with open(os.path.join(folder, 'strict_in_no_array.tsv'), 'w') as handle:
        handle.write('name\tstart\tend\tbp\tlag\ttouches_an_array\n')
        for name, s, e, lag, edge in sorted(missed, key=lambda r: -(r[2] - r[1])):
            handle.write(f"{name}\t{s + 1}\t{e}\t{e - s}\t{lag}\t{'yes' if edge else 'no'}\n")

    if args.tracks:
        for key in ('trf_records', 'trf_bases', 'trf_only_bases', 'trf_and_arrays', 'arrays_only_bases', 'arrays_only_strict',
                    'arrays_only_sharp', 'trf_only_strict'):
            summary[key] = total(key)
        for key in ('trf_only_equal', 'trf_both_equal', 'chance_equal', 'trf_only_by_length'):
            summary[key] = total_list(key)
        apart = defaultdict(lambda: [0, 0])
        for name in names:
            for k, v in results[name]['trf_apart'].items():
                if isinstance(v, list):
                    apart[k][0] += v[0]
                    apart[k][1] += v[1]
                else:
                    apart[k][0 if k == 'records' else 1] += v
        summary['trf_apart'] = {'records': apart['records'][0], 'bases': apart['bases'][1],
                                **{k: v for k, v in apart.items() if k not in ('records', 'bases')}}
        runs = [r for name in names for r in results[name]['trf_only_runs']]
        with open(os.path.join(folder, 'trf_only.tsv'), 'w') as handle:
            handle.write('name\tstart\tend\tbp\ttrf_period\ttouches_an_array\tstrict_bases\tbases_equal_one_unit_before\n')
            for name, s, e, p, edge, st, eq in sorted(runs, key=lambda r: -(r[2] - r[1])):
                handle.write(f"{name}\t{s + 1}\t{e}\t{e - s}\t{p}\t{'yes' if edge else 'no'}\t{st}\t{eq}\n")
        rest = [r for name in names for r in results[name]['trf_apart_rest']]
        with open(os.path.join(folder, 'trf_apart.tsv'), 'w') as handle:
            handle.write('name\tstart\tend\tbp\ttrf_period\ttrf_copies\ttrf_score\tstrict_bases\n')
            for name, s, e, p, c, sc, st in sorted(rest, key=lambda r: -r[5]):
                handle.write(f'{name}\t{s + 1}\t{e}\t{e - s}\t{p}\t{c}\t{sc}\t{st}\n')
        censat = defaultdict(lambda: [0, 0, 0, 0])
        for name in names:
            for k, v in results[name]['censat'].items():
                for i in range(4):
                    censat[k][i] += v[i]
        summary['censat'] = dict(censat)
        rmsk = {}
        for name in names:
            for k, v in results[name]['rmsk'].items():
                c = rmsk.setdefault(k, [[0, 0] for _ in DIVERGED[:-1]])
                for i, (x, y) in enumerate(v):
                    c[i][0] += x
                    c[i][1] += y
        summary['rmsk'] = rmsk
        summary['diverged'] = DIVERGED
    with open(os.path.join(args.work, 'gaps.json'), 'w') as handle:
        json.dump(summary, handle, indent=1)
    print(f'written: gaps.json and gaps/, {time.time() - started:.0f} s')


if __name__ == '__main__':
    main()
