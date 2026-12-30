#!/usr/bin/env python3
"""Made-up arrays whose answer is known, for two questions the genome cannot settle.

  python3 scripts/eval/planted.py WORK              # both, about two minutes
  python3 scripts/eval/planted.py WORK --only drift
  python3 scripts/eval/planted.py WORK --only long

drift   How far may copies be from their consensus before tandem.py stops
        seeing the array? An array is made of copies of one unit, each
        changed independently in a share r of its bases (a tenth of the
        changes a base gained or lost), so two copies differ in about 2r.
        tandem.py lays the sequence against itself; a search that knows the
        unit lays the sequence against the unit and so sees each copy at r.
        Both are counted: the share of the planted bases inside an array of
        tandem.py, and the share inside the alignment of the planted
        sequence to the true unit written end to end, kept by tandem.py's
        own rule for an array. The unit read backwards is searched the same
        way, as the measure of what such a search finds by chance.

long    Does the scan of lagscan.py find arrays with units over 2,000 bases,
        and at the right length? Units of 2,500 to 45,000 bases, 3 or 6
        copies, each copy changed in a share r. Counted: the share of the
        planted bases inside a stretch of the scan whose length is the
        unit's, give or take 1%. For units of 5,000 or under tandem.py is
        also run with its longest unit raised above the planted one.

Random sequence lies on either side of every array. Writes WORK/planted_drift.json
and WORK/planted_long.json.
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import common as C  # noqa: E402
import lagscan  # noqa: E402
from periods import mutate  # noqa: E402

FLANK = 2000


def held(spans, a, b):
    """Bases of a..b that lie in any of the spans (start, end)."""
    if not spans:
        return 0
    mask = np.zeros(b - a, bool)
    for s, e in spans:
        mask[max(0, s - a):max(0, e - a)] = True
    return int(mask.sum())


def _drift(job):
    import tandem
    seed, unit_len, copies, rate = job
    rng = np.random.default_rng(seed)
    unit = rng.integers(0, 4, unit_len).astype(np.uint8)
    body = np.concatenate([mutate(rng, unit, rate) for _ in range(copies)])
    code = np.concatenate([rng.integers(0, 4, FLANK).astype(np.uint8), body, rng.integers(0, 4, FLANK).astype(np.uint8)])
    a, b = FLANK, FLANK + len(body)
    seq = C.text(code)
    out = {'unit': unit_len, 'copies': copies, 'rate': rate, 'bases': b - a}
    started = time.time()
    calls = tandem.find_arrays(seq)
    out['tandem_seconds'] = time.time() - started
    out['tandem'] = held([(c['start'], c['end']) for c in calls], a, b) / (b - a)
    out['tandem_arrays'] = sum(1 for c in calls if min(b, c['end']) > max(a, c['start']))
    out['tandem_unit_right'] = any(abs(c['period'] - unit_len) <= max(2, 0.05 * unit_len) and min(b, c['end']) - max(a, c['start']) > 0.5 * (b - a)
                                   for c in calls)
    for key, pat in (('known', C.text(unit)), ('backwards', C.text(unit[::-1].copy()))):
        started = time.time()
        score, cols = tandem.wrap_align(seq, pat, tandem.LOOSE)
        out[key + '_seconds'] = time.time() - started
        out[key + '_score'] = score
        if cols:
            t0, t1 = tandem.text_span(cols)
            walked = sum(1 for c in cols if c[2] != 'I')
            kept = score >= tandem.MIN_SCORE and score - 2 * unit_len >= tandem.MIN_EXCESS and walked / unit_len >= tandem.MIN_COPIES
            out[key] = held([(t0, t1)], a, b) / (b - a) if kept else 0.0
            out[key + '_outside'] = (t1 - t0) - held([(t0, t1)], a, b) if kept else 0
        else:
            out[key] = 0.0
            out[key + '_outside'] = 0
    return out


def _long(job):
    import tandem
    seed, unit_len, copies, rate = job
    rng = np.random.default_rng(seed)
    unit = rng.integers(0, 4, unit_len).astype(np.uint8)
    body = np.concatenate([mutate(rng, unit, rate) if rate else unit for _ in range(copies)])
    code = np.ascontiguousarray(np.concatenate([rng.integers(0, 4, FLANK).astype(np.uint8), body, rng.integers(0, 4, FLANK).astype(np.uint8)]))
    a, b = FLANK, FLANK + len(body)
    out = {'unit': unit_len, 'copies': copies, 'rate': rate, 'bases': b - a}
    hi, lo, ok = C.planes(code)
    started = time.time()
    rows = lagscan.scan(hi, lo, ok, len(code), range(2001, 60_001), [np.zeros((1 << 16, 4), np.int32)])
    out['scan_seconds'] = time.time() - started
    rows = rows[rows[:, 3] >= 0]
    right = rows[np.abs(rows[:, 2] - unit_len) <= 0.01 * unit_len]
    out['scan'] = held([(int(r[0]), int(r[1] + r[2])) for r in right], a, b) / (b - a)
    out['scan_any'] = held([(int(r[0]), int(r[1] + r[2])) for r in rows], a, b) / (b - a)
    out['scan_outside'] = sum(int(r[1] + r[2] - r[0]) for r in rows) - held([(int(r[0]), int(r[1] + r[2])) for r in rows], a, b) if len(rows) else 0
    seq = C.text(code)
    calls = tandem.find_arrays(seq)
    out['tandem'] = held([(c['start'], c['end']) for c in calls], a, b) / (b - a)
    if unit_len <= 5000:
        # the alignment table of tandem.py grows with the square of the unit: 4 bytes for each of 3 x unit x unit cells
        started = time.time()
        calls = tandem.find_arrays(seq, max_period=int(1.1 * unit_len))
        out['raised_seconds'] = time.time() - started
        good = [c for c in calls if abs(c['period'] - unit_len) <= 0.02 * unit_len]
        out['raised'] = held([(c['start'], c['end']) for c in good], a, b) / (b - a)
        out['raised_any'] = held([(c['start'], c['end']) for c in calls], a, b) / (b - a)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('--only', choices=('drift', 'long'))
    ap.add_argument('--processes', type=int, default=4)
    ap.add_argument('--repeats', type=int, default=10)
    args = ap.parse_args()
    C.core()
    if args.only in (None, 'drift'):
        jobs, seed = [], 1000
        for unit_len, copies in ((68, 60), (171, 30)):
            for rate in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35):
                for _ in range(args.repeats):
                    seed += 1
                    jobs.append((seed, unit_len, copies, rate))
        started = time.time()
        with Pool(args.processes) as pool:
            cases = pool.map(_drift, jobs, chunksize=2)
        table = []
        for unit_len in (68, 171):
            for rate in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35):
                rows = [c for c in cases if c['unit'] == unit_len and c['rate'] == rate]
                line = {'unit': unit_len, 'rate': rate, 'arrays': len(rows),
                        'tandem': float(np.mean([c['tandem'] for c in rows])),
                        'tandem_half': sum(c['tandem'] >= 0.5 for c in rows),
                        'known': float(np.mean([c['known'] for c in rows])),
                        'known_half': sum(c['known'] >= 0.5 for c in rows),
                        'backwards_kept': sum(c['backwards'] > 0 for c in rows),
                        'backwards_score': float(np.max([c['backwards_score'] for c in rows])),
                        'known_score': float(np.median([c['known_score'] for c in rows]))}
                table.append(line)
                print(f"drift: unit {unit_len:3d}, each copy {rate:.0%} from the unit: tandem.py holds {line['tandem']:.0%} of the planted bases "
                      f"(half or more of the array in {line['tandem_half']} of {len(rows)}); a search with the unit holds {line['known']:.0%} "
                      f"({line['known_half']} of {len(rows)}); the unit backwards is kept in {line['backwards_kept']}, best score {line['backwards_score']:.0f} "
                      f"against {line['known_score']:.0f}", flush=True)
        with open(os.path.join(args.work, 'planted_drift.json'), 'w') as handle:
            json.dump({'table': table, 'cases': cases, 'seconds': time.time() - started}, handle)
    if args.only in (None, 'long'):
        jobs, seed = [], 5000
        for unit_len in (2500, 5000, 12_000, 45_000):
            for copies in (3, 6):
                for rate in (0.0, 0.002, 0.005, 0.01, 0.02, 0.05):
                    for _ in range(max(2, args.repeats // 3)):
                        seed += 1
                        jobs.append((seed, unit_len, copies, rate))
        started = time.time()
        with Pool(args.processes) as pool:
            cases = pool.map(_long, jobs, chunksize=1)
        table = []
        for unit_len in (2500, 5000, 12_000, 45_000):
            for rate in (0.0, 0.002, 0.005, 0.01, 0.02, 0.05):
                rows = [c for c in cases if c['unit'] == unit_len and c['rate'] == rate]
                line = {'unit': unit_len, 'rate': rate, 'arrays': len(rows), 'scan': float(np.mean([c['scan'] for c in rows])),
                        'scan_half': sum(c['scan'] >= 0.5 for c in rows), 'scan_outside': int(sum(c['scan_outside'] for c in rows)),
                        'tandem': float(np.mean([c['tandem'] for c in rows])),
                        'scan_seconds': float(np.mean([c['scan_seconds'] for c in rows]))}
                if unit_len <= 5000:
                    line.update(raised=float(np.mean([c['raised'] for c in rows])), raised_half=sum(c['raised'] >= 0.5 for c in rows),
                                raised_seconds=float(np.mean([c['raised_seconds'] for c in rows])))
                table.append(line)
                print(f"long: unit {unit_len:6,d}, each copy {rate:.1%} from the unit: the scan holds {line['scan']:.0%} of the planted bases at the right length "
                      f"(half or more in {line['scan_half']} of {len(rows)}), {line['scan_outside']} bases outside; tandem.py as it is {line['tandem']:.0%}"
                      + (f"; with its longest unit raised {line['raised']:.0%} ({line['raised_half']} of {len(rows)}), {line['raised_seconds']:.1f} s each"
                         if unit_len <= 5000 else ''), flush=True)
        with open(os.path.join(args.work, 'planted_long.json'), 'w') as handle:
            json.dump({'table': table, 'cases': cases, 'seconds': time.time() - started}, handle)


if __name__ == '__main__':
    main()
