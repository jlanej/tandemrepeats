#!/usr/bin/env python3
"""Set the map beside the centromere satellite annotation, starting from the annotation, and read the sequence where they differ.

  python3 scripts/map/satellites.py WORK GENOME.fa

groups.py says, for each family, what the annotation has at its arrays. This
script asks the question the other way round. For every kind of satellite in
UCSC's centromere satellite annotation of hs1 it counts

  the bases the annotation gives that kind,
  how many of those bases lie inside an array of tandem.py, and
  which families' arrays hold them.

Every base is counted once, however many arrays or records hold it.

The annotation took no part in finding the arrays or in making the families.
Where the two agree, two methods agree. Where they differ neither is taken as
right: the bases the annotation has and no array holds are put to the
sequence itself, with a test that uses no alignment and no annotation. A
stretch is laid against the genome 1, 2, 3 ... 10,000 bases further on, and
at each shift the share of its bases that are the same as the base that far
on is counted. Sequence that does not repeat gives about 0.25 to 0.3 at every
shift. A tandem repeat gives a high share at its unit length. A stretch
"stands again" when the best share is at least 0.45 and at least 0.15 above
the middle share over all shifts; its shift is the smallest one that comes
within a tenth of the best. That sorts the stretches three ways:

  stands again within 2,000 bases   a repeat with a unit tandem.py looks for, which it did not report
  stands again 2,001 to 10,000 on   a repeat whose unit is longer than tandem.py looks for
  does not stand again              no repeat with a unit of up to 10,000 bases that this test can see

Stretches under 500 bases are not tested, and a stretch over 20,000 bases is
tested in pieces of that length. Where a stretch does not stand again, what
RepeatMasker has there is noted, and for what it calls a satellite how far it
reads the copies from its own consensus.

The same is then asked of a second annotation, Tandem Repeats Finder. The
bases it reports and no array holds are counted as stretches: runs of such
bases with no gap. A stretch touches an array when it begins where an array
ends or ends where one begins, which is where a record of Tandem Repeats
Finder goes on past an array; the others stand apart from every array. Its
records that share no base with an array are counted too, and those among
them that by its own numbers have fewer copies, or a lower score beyond one
copy, than tandem.py asks of an array. The stretches of 20,000 bases or more
are listed, tested in the same way, and given to tandem.py once more, each on
its own with 5,000 bases of the genome on either side. An array that tandem.py
reports on a stretch alone, and that the table of the whole genome does not
have, says something about the two runs and nothing about the sequence.

Writes WORK/satellites.json. Needs numpy.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem  # noqa: E402
import draw  # noqa: E402
import labels as L  # noqa: E402
import tracks as T  # noqa: E402
from groups import read_layout  # noqa: E402

FAMILIES = 4           # families named for each kind
REACH = 10_000         # how many bases further on a stretch is looked for
PIECE = 20_000         # a longer stretch is tested in pieces of this length
FLOOR = 500            # a shorter stretch is not tested
AGAIN = 0.45           # the best share has to be at least this
ABOVE = 0.15           # and this far above the middle share over all shifts
OWN_REACH = 2000       # tandem.py's longest unit
SHOWN = 100            # bases shown of an example
SKIP = ('ct',)         # a kind that is not a satellite: the stretches between them
LARGE = 20_000         # stretches that Tandem Repeats Finder reports and no array holds are listed from this length
MARGIN = 5_000         # bases of the genome on either side when tandem.py is given one such stretch alone
UNDER = (25, 200)      # such stretches are also counted under these lengths: those that touch an array, and those that touch none


def union(starts, ends):
    """Intervals put together where they touch or overlap: sorted starts and ends, from 0, the end excluded."""
    if not len(starts):
        return starts[:0], ends[:0]
    order = np.argsort(starts, kind='stable')
    s, e = starts[order], ends[order]
    reach = np.maximum.accumulate(e)
    first = np.flatnonzero(np.r_[True, s[1:] > reach[:-1]])
    return s[first], np.r_[reach[first[1:] - 1], reach[-1]]


def below(merged, x):
    """Bases of a set of merged intervals that lie before each position in x."""
    s, e = merged
    total = np.r_[0, np.cumsum(e - s)]
    k = np.searchsorted(s, x, side='left')                # intervals that start before x
    over = np.where(k > 0, np.maximum(0, e[np.maximum(k, 1) - 1] - x), 0)
    return total[k] - over


def shared(a, b):
    """Bases that two sets of merged intervals have in common."""
    if not len(a[0]) or not len(b[0]):
        return 0
    return int((below(b, a[1]) - below(b, a[0])).sum())


def minus(a, b):
    """The stretches of the merged intervals a that no interval of the merged set b holds: [(start, end), ...]."""
    out = []
    bs, be = b
    for s, e in zip(a[0].tolist(), a[1].tolist()):
        k = int(np.searchsorted(be, s, side='right'))
        at = s
        while k < len(bs) and bs[k] < e:
            if bs[k] > at:
                out.append((at, int(bs[k])))
            at = max(at, int(be[k]))
            k += 1
        if at < e:
            out.append((at, e))
    return out


def shares(seq, n):
    """For the first n bases of seq: the share that are the same as the base d on, for d = 1 .. len(seq) - n."""
    code = np.frombuffer(seq.encode(), np.uint8)
    reach = len(code) - n
    if reach < 1:
        return np.zeros(0)
    size = 1 << int(np.ceil(np.log2(len(code) + n)))
    total = np.zeros(size)
    for base in b'ACGT':
        y = (code == base).astype(np.float64)
        total += np.fft.irfft(np.fft.rfft(y, size) * np.conj(np.fft.rfft(y[:n], size)), size)
    return total[1:reach + 1] / n


def echo(seq, n):
    """(shift, share at that shift, middle share over all shifts) for the first n bases of seq; shift 0 if it does not stand again."""
    m = shares(seq, n)
    if len(m) < 50:
        return 0, 0.0, 0.0
    best, middle = float(m.max()), float(np.median(m))
    if best < AGAIN or best - middle < ABOVE:
        return 0, best, middle
    shift = int(np.flatnonzero(m >= 0.9 * best)[0]) + 1
    return shift, float(m[shift - 1]), middle


def pieces(s, e):
    """A stretch as pieces of at most PIECE bases, none under FLOOR."""
    cuts = list(range(s, e, PIECE))
    if len(cuts) > 1 and e - cuts[-1] < FLOOR:
        cuts.pop()
    return [(a, b) for a, b in zip(cuts, cuts[1:] + [e])]


def example(genome, chrom, s, e, shift, share):
    """A hundred bases of a stretch and the hundred that stand `shift` on: the hundred whose share is nearest the stretch's own."""
    span = min(e - s, 2000)
    seq = genome.fetch(chrom, s + 1, s + span + shift)
    best = None
    for at in range(0, span - SHOWN + 1, SHOWN):
        a, b = seq[at:at + SHOWN], seq[at + shift:at + shift + SHOWN]
        if len(b) < SHOWN:
            break
        same = sum(x == y for x, y in zip(a, b)) / SHOWN
        if best is None or abs(same - share) < abs(best[0] - share):
            best = (same, at, a, b)
    if best is None:
        return None
    return {'chrom': chrom, 'start': s + 1, 'end': e, 'shift': shift, 'share': round(share, 3), 'from': s + best[1] + 1,
            'first': best[2], 'next': best[3], 'same': round(best[0], 2)}


def typical(group, most=2):
    """Of the 50 longest stretches of a group, the ones whose share is nearest the middle share of the whole group."""
    if not group:
        return []
    middle = float(np.median([r[5] for r in group]))
    return sorted(group[:50], key=lambda r: (abs(r[5] - middle), -r[0]))[:most]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('genome', help='the assembly as FASTA, with a .fai index beside it')
    args = ap.parse_args()
    started = time.time()
    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    g = json.load(open(os.path.join(args.work, 'groups.json')))
    family = read_layout(args.work)['family'].astype(np.int64)[a['unit']]
    chroms = [str(c) for c in a['chroms']]
    genome = draw.Genome(args.genome)
    start0, end = a['start'] - 1, a['end']

    bases, held, by_family, tested = {}, {}, {}, {}
    finder = {'bp': 0, 'outside_bp': 0, 'by_size': {200: [0, 0], 1000: [0, 0], 5000: [0, 0], LARGE: [0, 0]}, 'large': [],
              'touching': {'stretches': 0, 'bp': 0, 'shortest': 0, 'under': {limit: [0, 0] for limit in UNDER}},
              'apart': {'stretches': 0, 'bp': 0, 'shortest': 0, 'under': {limit: [0, 0] for limit in UNDER}},
              'records_apart': {'records': 0, 'under': 0, 'copies': tandem.MIN_COPIES, 'beyond_one_copy': tandem.MIN_EXCESS}}
    for c, chrom in enumerate(chroms):
        _, rows = T.get(args.work, 'censat', chrom)
        _, rm_rows = T.get(args.work, 'rmsk', chrom)
        rm = L.Cover(rm_rows)
        size = genome.index[chrom][0]
        mine = np.flatnonzero(a['chrom'] == c)
        everything = union(start0[mine], end[mine])
        for kind in sorted({r[3] for r in rows}):
            track = union(np.array([int(r[0]) for r in rows if r[3] == kind], np.int64),
                          np.array([int(r[1]) for r in rows if r[3] == kind], np.int64))
            bases[kind] = bases.get(kind, 0) + int((track[1] - track[0]).sum())
            held[kind] = held.get(kind, 0) + shared(everything, track)
            inside = below(track, end[mine]) - below(track, start0[mine])          # each array's bases under this kind
            there = mine[inside > 0]
            for f in np.unique(family[there]):
                own = there[family[there] == f]
                tally = by_family.setdefault(kind, {})
                tally[int(f)] = tally.get(int(f), 0) + shared(union(start0[own], end[own]), track)
            if kind in SKIP:
                continue
            for s, e in minus(track, everything):
                if e - s < FLOOR:
                    continue
                for x, y in pieces(s, e):
                    shift, share, middle = echo(genome.fetch(chrom, x + 1, min(size, y + REACH)), y - x)
                    names, apart = {}, []
                    if not shift:
                        for row, n in rm.over(x, y):
                            names[L.broad(row[4])] = names.get(L.broad(row[4]), 0) + n
                            if L.broad(row[4]) == 'satellite':
                                apart.append((float(row[8]), n))
                    tested.setdefault(kind, []).append((y - x, chrom, x, y, shift, share, middle, names, apart))
        _, trf_rows = T.get(args.work, 'trf', chrom)
        trf = union(np.array([int(r[0]) for r in trf_rows], np.int64), np.array([int(r[1]) for r in trf_rows], np.int64))
        finder['bp'] += int((trf[1] - trf[0]).sum())
        # its records that share no base with an array, and those of them under what tandem.py asks of an array, by the track's own copies and score
        first, last = (np.array([int(r[k]) for r in trf_rows], np.int64) for k in (0, 1))
        clear = below(everything, last) - below(everything, first) == 0
        weak = (np.array([float(r[3]) for r in trf_rows]) < tandem.MIN_COPIES) | (np.array([int(r[6]) - 2 * int(r[2]) for r in trf_rows], np.int64) < tandem.MIN_EXCESS)
        finder['records_apart']['records'] += int(clear.sum())
        finder['records_apart']['under'] += int((clear & weak).sum())
        cen = L.Cover(rows)
        begins, ends = set(everything[0].tolist()), set(everything[1].tolist())
        for s, e in minus(trf, everything):
            finder['outside_bp'] += e - s
            side = finder['touching' if s in ends or e in begins else 'apart']
            side['stretches'] += 1
            side['bp'] += e - s
            side['shortest'] = min(side['shortest'] or e - s, e - s)
            for limit, tally in side['under'].items():
                if e - s < limit:
                    tally[0] += 1
                    tally[1] += e - s
            for floor in finder['by_size']:
                if e - s >= floor:
                    finder['by_size'][floor][0] += 1
                    finder['by_size'][floor][1] += e - s
            if e - s < LARGE:
                continue
            kinds = {}
            for row, n in cen.over(s, e):
                kinds[row[3]] = kinds.get(row[3], 0) + n
            parts = [(y - x,) + echo(genome.fetch(chrom, x + 1, min(size, y + REACH)), y - x) for x, y in pieces(s, e)]
            shifts = {}
            for n, shift, share, _ in parts:
                if shift:
                    shifts[shift] = shifts.get(shift, 0) + n
            lo = max(0, s - MARGIN)
            alone = [c for c in tandem.find_arrays(genome.fetch(chrom, lo + 1, min(size, e + MARGIN)))]
            spans = union(np.array([c['start'] + lo for c in alone], np.int64), np.array([c['end'] + lo for c in alone], np.int64))
            longest = max(alone, key=lambda c: min(e, c['end'] + lo) - max(s, c['start'] + lo), default=None)
            finder['large'].append({
                'chrom': chrom, 'start': s + 1, 'end': e, 'bp': e - s, 'censat': max(kinds, key=kinds.get) if kinds else 'none',
                'again_near_bp': sum(p[0] for p in parts if 0 < p[1] <= OWN_REACH), 'again_far_bp': sum(p[0] for p in parts if p[1] > OWN_REACH),
                'not_again_bp': sum(p[0] for p in parts if not p[1]),
                'shift': max(shifts, key=shifts.get) if shifts else 0,
                'share': round(float(np.median([p[2] for p in parts if p[1]])), 2) if shifts else 0.0,
                'alone_bp': shared(spans, (np.array([s], np.int64), np.array([e], np.int64))),
                'alone_unit': int(longest['period']) if longest else 0,
                'alone_longest': [int(longest['start'] + lo + 1), int(longest['end'] + lo)] if longest else []})
        print(f'[{time.time() - started:6.1f} s] {chrom}', file=sys.stderr, flush=True)

    out = []
    for kind in sorted(bases, key=lambda k: -bases[k]):
        top = sorted(by_family.get(kind, {}).items(), key=lambda item: -item[1])[:FAMILIES]
        entry = {'kind': kind, 'bp': bases[kind], 'in_arrays': held[kind],
                 'families': [{'id': f, 'name': g['names'][f], 'bp': n} for f, n in top if n >= 0.01 * bases[kind]]}
        if kind not in SKIP:
            rows = sorted(tested.get(kind, []), reverse=True)
            near = [r for r in rows if 0 < r[4] <= OWN_REACH]
            far = [r for r in rows if r[4] > OWN_REACH]
            none = [r for r in rows if not r[4]]
            shifts = {}
            for r in near + far:
                step = r[4] if r[4] < 100 else 10 * round(r[4] / 10) if r[4] < 1000 else 100 * round(r[4] / 100)
                shifts[step] = shifts.get(step, 0) + r[0]
            names = {}
            for r in none:
                for name, n in r[7].items():
                    names[name] = names.get(name, 0) + n
            none_bp = sum(r[0] for r in none)
            apart = sorted(pair for r in none for pair in r[8])
            reach = np.cumsum([n for _, n in apart])
            diverged = [apart[int(np.searchsorted(reach, q * reach[-1]))][0] for q in (0.1, 0.5, 0.9)] if apart else []
            entry['outside'] = {
                'bp': bases[kind] - held[kind], 'tested_bp': sum(r[0] for r in rows), 'tested': len(rows),
                'again_near_bp': sum(r[0] for r in near), 'again_far_bp': sum(r[0] for r in far), 'not_again_bp': none_bp,
                'shifts': [[k, v] for k, v in sorted(shifts.items(), key=lambda item: -item[1])[:4]],
                'share_near': [round(float(v), 2) for v in np.percentile([r[5] for r in near], [10, 50, 90])] if near else [],
                'share_far': [round(float(v), 2) for v in np.percentile([r[5] for r in far], [10, 50, 90])] if far else [],
                'best_not_again': [round(float(v), 2) for v in np.percentile([r[5] for r in none], [10, 50, 90])] if none else [],
                'rm_not_again': [[k, round(v / none_bp, 3)] for k, v in sorted(names.items(), key=lambda item: -item[1])[:4]] if none_bp else [],
                'rm_not_again_none': round(1 - sum(names.values()) / none_bp, 3) if none_bp else 0,
                'rm_satellite_diverged': diverged,
                'examples': {name: [x for x in (example(genome, r[1], r[2], r[3], r[4], r[5]) for r in typical(group)) if x]
                             for name, group in (('near', near), ('far', far))},
                'largest_not_again': [{'chrom': r[1], 'start': r[2] + 1, 'end': r[3], 'best': round(r[5], 2), 'middle': round(r[6], 2)} for r in none[:3]],
            }
        out.append(entry)
        o = entry.get('outside')
        print(f'{kind:8s} {bases[kind] / 1e6:8.2f} Mb in the annotation, {held[kind] / 1e6:8.2f} Mb of it inside arrays ({100 * held[kind] / bases[kind]:5.1f}%)'
              + (f'; outside and tested {o["tested_bp"] / 1e6:.2f}: stands again within {OWN_REACH:,} bases {o["again_near_bp"] / 1e6:.2f}, '
                 f'further on {o["again_far_bp"] / 1e6:.2f}, not {o["not_again_bp"] / 1e6:.2f}; shifts {o["shifts"]}' if o else ''))
        print('         ' + '; '.join(f'{f["name"][:40]} {f["bp"] / 1e6:.2f}' for f in entry['families']))
    finder['large'].sort(key=lambda r: -r['bp'])
    finder['by_size'] = [[floor, count, n] for floor, (count, n) in finder['by_size'].items()]
    for side in ('touching', 'apart'):
        finder[side]['under'] = [[limit, count, n] for limit, (count, n) in finder[side]['under'].items()]
    print(f'\nTandem Repeats Finder reports {finder["bp"] / 1e6:.1f} Mb; {finder["outside_bp"] / 1e6:.2f} Mb of it is outside every array, '
          + ', '.join(f'{n / 1e6:.2f} Mb in {count:,} stretches of {floor:,} bases or more' for floor, count, n in finder['by_size']))
    for side, said in (('touching', 'touch an array'), ('apart', 'touch none')):
        t = finder[side]
        print(f'  {t["bp"]:,} bases in {t["stretches"]:,} stretches that {said}, the shortest of {t["shortest"]:,} bases; '
              + '; '.join(f'under {limit:,} bases: {n:,} in {count:,}' for limit, count, n in t['under']))
    t = finder['records_apart']
    print(f'  {t["records"]:,} of its records share no base with an array; {t["under"]:,} of them have under {t["copies"]} copies or a score under {t["beyond_one_copy"]} beyond one copy')
    for r in finder['large']:
        print(f'  {r["chrom"]}:{r["start"]:,}-{r["end"]:,}  {r["bp"]:>8,} bases  {r["censat"]:7s} stands again within {OWN_REACH:,}: {r["again_near_bp"]:,}, further on: {r["again_far_bp"]:,}, '
              f'not: {r["not_again_bp"]:,}; commonest shift {r["shift"]:,} at {r["share"]}; tandem.py on the stretch alone holds {r["alone_bp"]:,} of it, most with a unit of {r["alone_unit"]:,}')
    with open(os.path.join(args.work, 'satellites.json'), 'w') as handle:
        json.dump({'kinds': out, 'finder': finder, 'reach': REACH, 'floor': FLOOR, 'piece': PIECE, 'again': AGAIN, 'above': ABOVE,
                   'own_reach': OWN_REACH, 'large': LARGE, 'margin': MARGIN}, handle, indent=1)


if __name__ == '__main__':
    main()
