#!/usr/bin/env python3
"""Tandem repeats whose unit is too long for tandem.py, read off the segmental duplication track and checked on the sequence.

  python3 scripts/map/long.py WORK GENOME.fa --sizes hs1.chrom.sizes.txt

tandem.py looks for units of up to 2,000 bases. Longer units are copies of
thousands of bases side by side, and those are in UCSC's track of segmental
duplications found by SEDEF, as pairs of places. This script takes the pairs
that lie on one chromosome, on one strand, with the second copy starting
before the first has ended or right after it. Such a pair says "this stretch
comes again, shifted by so many bases". Pairs that overlap are put together
as one candidate.

A track is another reading, so each candidate is then put to the sequence
with a test that uses no alignment. Every word of 16 bases in the stretch is
looked up: does the same word come again one unit further on? The unit is
taken as the commonest distance, over 2,000 bases, from a word to its next
copy. The share of words that come again one unit on is the result: with
copies that are 97% alike about six words in ten do, and in sequence that does
not repeat almost none do. The ends are set where that share falls away.

Writes WORK/long.json and WORK/long.tsv: one line per repeat that the sequence
bears out (at least 1.9 copies, at least 15 words in 100 coming again), with
its unit, the share of the stretch that repeats at that unit, its copies (the
repeating bases over the unit), the share of words, what the tracks have
there, and how much of it the arrays of tandem.py already cover. Needs numpy.
"""
import argparse
import json
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import draw  # noqa: E402
import labels as L  # noqa: E402
import tracks as T  # noqa: E402
from groups import read_layout  # noqa: E402

WORD = 16
LONGEST_REACH = 2000         # tandem.py's longest unit: only longer ones are looked for here
CODE = np.full(256, 255, np.uint8)
for _i, _c in enumerate(b'ACGT'):
    CODE[_c] = _i


def candidates(rows, chrom):
    """Stretches that the track says come again side by side: (start, end, [shifts], best match)."""
    picked = []
    for r in rows:
        s, e, s2, e2 = int(r[0]), int(r[1]), int(r[3]), int(r[4])
        if r[2] != chrom or r[5] != '1' or s2 <= s:
            continue
        if s2 <= e + max(500, 0.05 * (e - s)) and s2 - s > LONGEST_REACH:
            picked.append((s, e2, s2 - s, float(r[6])))
    picked.sort()
    out = []
    for s, e, shift, match in picked:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
            out[-1][2].append(shift)
            out[-1][3] = max(out[-1][3], match)
        else:
            out.append([s, e, [shift], match])
    return out


def words(seq):
    """Every word of 16 bases as a number, with its place; words that hold anything but A, C, G, T are left out."""
    code = CODE[np.frombuffer(seq.encode(), np.uint8)]
    n = len(code) - WORD + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64)
    bad = np.cumsum(np.r_[0, code > 3])
    ok = (bad[WORD:] - bad[:-WORD]) == 0
    h = np.zeros(n, np.uint64)
    safe = np.where(code > 3, 0, code).astype(np.uint64)
    for j in range(WORD):
        h = (h << np.uint64(2)) | safe[j:j + n]
    place = np.flatnonzero(ok)
    return h[place], place


def come_again(seq):
    """The unit of a stretch and which of its words come again one unit on.

    Returns (unit, places, again): the commonest distance over 2,000 bases from
    a word to its next copy; the places of the words that could come again
    inside the stretch; and for each whether the same word stands one unit on,
    give or take 3 bases in every thousand.
    """
    h, place = words(seq)
    if len(h) < 1000:
        return 0, place, np.zeros(len(place), bool)
    key = (h << np.uint64(32)) | place.astype(np.uint64)
    key.sort()
    kh, kp = key >> np.uint64(32), (key & np.uint64(0xFFFFFFFF)).astype(np.int64)
    step = kp[1:] - kp[:-1]
    step = step[(kh[1:] == kh[:-1]) & (step > LONGEST_REACH)]
    if len(step) < 200:
        return 0, place, np.zeros(len(place), bool)
    bins = np.round(np.log(step) / np.log(1.002)).astype(np.int64)        # distances within 2 in a thousand of each other fall together
    counts = np.bincount(bins - bins.min())
    top = counts.argmax() + bins.min()
    unit = int(np.median(step[np.abs(bins - top) <= 1]))
    slack = max(3, round(0.003 * unit))
    could = place + unit + slack + WORD <= len(seq)
    want = (h[could] << np.uint64(32)) | (place[could] + unit - slack).astype(np.uint64)
    at = np.searchsorted(key, want)
    at[at >= len(key)] = len(key) - 1
    again = key[at] <= want + np.uint64(2 * slack)
    return unit, place[could], again


def settle(seq):
    """The repeat in seq, or None: (unit, first base, one past the last base, share of words that come again,
    share of the stretch that repeats at this unit).

    The last is the share of the stretch's words that lie in a window in which at least 15 words in 100 come
    again. It is near 1 for one array, and lower for a stretch in which arrays of this unit lie between other
    sequence.
    """
    unit, place, again = come_again(seq)
    if not unit or len(place) < 500:
        return None
    window = min(len(again), max(500, unit // 4))
    run = np.cumsum(np.r_[0, again.astype(np.int64)])
    share = (run[window:] - run[:-window]) / window                    # over each window of words; share[k] is words k .. k + window - 1
    good = share >= 0.15
    opens = np.flatnonzero(again[:len(share)] & good)                  # a word that comes again and opens a window in which many do
    closes = np.flatnonzero(again[window - 1:] & good) + window - 1
    if not len(opens) or not len(closes) or closes[-1] <= opens[0]:
        return None
    first, last = place[opens[0]], place[closes[-1]]
    inside = (place >= first) & (place <= last)
    starts = np.cumsum(np.r_[0, good.astype(np.int64)])                # word j lies in a good window if one starts at j - window + 1 .. j
    j = np.arange(len(again))
    held = (starts[np.minimum(j + 1, len(good))] - starts[np.maximum(0, j - window + 1)]) > 0
    return unit, int(first), int(min(len(seq), last + unit + WORD)), float(again[inside].mean()), float(held[inside].mean())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('genome', help='the assembly as FASTA, with a .fai index beside it')
    ap.add_argument('--sizes', required=True, help='the assembly\'s chrom.sizes file')
    args = ap.parse_args()
    started = time.time()
    genome = draw.Genome(args.genome)
    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    g = json.load(open(os.path.join(args.work, 'groups.json')))
    family = read_layout(args.work)['family'].astype(np.int64)[a['unit']]
    chrom_index = {str(c): i for i, c in enumerate(a['chroms'])}
    out = []
    seen = tried = 0
    for chrom, _ in T.chromosomes(args.sizes):
        _, sd_rows = T.get(args.work, 'sedef', chrom)
        found = candidates(sd_rows, chrom)
        if not found:
            continue
        _, cen_rows = T.get(args.work, 'censat', chrom)
        _, rm_rows = T.get(args.work, 'rmsk', chrom)
        _, gene_rows = T.get(args.work, 'genes', chrom)
        cen, rm, genes = L.Cover(cen_rows), L.Cover(rm_rows), L.Cover(gene_rows)
        mine = np.flatnonzero(a['chrom'] == chrom_index.get(chrom, -1))
        mine = mine[np.argsort(a['start'][mine], kind='stable')]
        own = L.Cover([(int(a['start'][i]) - 1, int(a['end'][i]), int(family[i])) for i in mine])
        for s, e, shifts, match in found:
            tried += 1
            seq = genome.fetch(chrom, s + 1, e)
            got = settle(seq)
            if got is None:
                continue
            unit, first, last, share, repeating = got
            copies = (last - first) * repeating / unit
            if copies < 1.9 or unit <= LONGEST_REACH:
                continue
            x0, x1 = s + first, s + last
            length = x1 - x0
            kinds = defaultdict(int)
            for row, shared in cen.over(x0, x1):
                kinds[row[3]] += shared
            names = defaultdict(int)
            for row, shared in rm.over(x0, x1):
                names[row[3]] += shared
            coding = set()
            for row, shared in genes.over(x0, x1):
                if int(row[6]) > int(row[5]) and min(x1, int(row[6])) > max(x0, int(row[5])):
                    coding.add(row[4])
            held, reach, by_family = 0, x0, defaultdict(int)
            for row, shared in own.over(x0, x1):
                lo, hi = max(row[0], reach), min(row[1], x1)
                if hi > lo:
                    held += hi - lo
                    reach = hi
                by_family[row[2]] += shared
            said = ', '.join(f'{k} {100 * v / length:.0f}%' for k, v in sorted(kinds.items(), key=lambda item: -item[1]) if v >= 0.1 * length)
            top_name = max(names, key=names.get) if names else 'none'
            top_family = max(by_family, key=by_family.get) if by_family else 0
            second = seq[first + unit - 20:first + unit + 140]
            out.append({
                'chrom': chrom, 'start': x0 + 1, 'end': x1, 'bp': length, 'unit': unit, 'copies': round(copies, 1), 'repeating': round(repeating, 3),
                'words_again': round(share, 3), 'alike': round(share ** (1 / WORD), 3), 'sedef_match': round(match, 3),
                'sedef_shifts': sorted(shifts)[:3],
                'censat': said or 'none',
                'rm': top_name, 'rm_share': round(names[top_name] / length, 3) if names else 0.0,
                'genes': sorted(coding, key=lambda name: (name.startswith('LOC'), name))[:12], 'genes_count': len(coding),
                'held_by_arrays': round(held / length, 3),
                'family': g['names'][top_family] if by_family and by_family[top_family] >= 0.25 * length else '',
                'first_copy': seq[first:first + 120], 'next_copy': second,
            })
            seen += 1
        print(f'[{time.time() - started:6.1f} s] {chrom}: {len(found)} candidates', file=sys.stderr, flush=True)
    out.sort(key=lambda r: -r['bp'])
    covered = 0
    by_chrom = defaultdict(list)
    for r in out:
        by_chrom[r['chrom']].append((r['start'], r['end']))
    for spans in by_chrom.values():
        reach = 0
        for s, e in sorted(spans):
            if e > reach:
                covered += e - max(s - 1, reach)
                reach = e
    summary = {'candidates': tried, 'arrays': seen, 'bp': covered, 'word': WORD, 'longest_reach': LONGEST_REACH,
               'not_held': sum(1 for r in out if r['held_by_arrays'] < 0.5),
               'bp_not_held': int(sum(r['bp'] * (1 - r['held_by_arrays']) for r in out))}
    with open(os.path.join(args.work, 'long.json'), 'w') as handle:
        json.dump({'summary': summary, 'arrays': out}, handle)
    with open(os.path.join(args.work, 'long.tsv'), 'w') as handle:
        cols = ['chrom', 'start', 'end', 'bp', 'unit', 'copies', 'repeating', 'words_again', 'alike', 'sedef_match', 'censat', 'rm', 'rm_share',
                'genes_count', 'genes', 'held_by_arrays', 'family']
        handle.write('\t'.join(cols) + '\n')
        for r in out:
            handle.write('\t'.join(','.join(r[c]) if c == 'genes' else str(r[c]) for c in cols) + '\n')
    print(json.dumps(summary), file=sys.stderr)


if __name__ == '__main__':
    main()
