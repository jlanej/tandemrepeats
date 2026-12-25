#!/usr/bin/env python3
"""Say, for every array, what five UCSC tracks have at its place.

  python3 scripts/map/labels.py WORK --sizes hs1.chrom.sizes.txt

Reads WORK/arrays.npz (features.py) and WORK/tracks (tracks.py). Writes
WORK/labels.npz, one value per array, and WORK/bins.npz.

  censat       the kind of centromere satellite annotation that covers at least half of the array, or none
  rm_name      the RepeatMasker name that covers most of its bases, rm_class that name's class,
               rm_share the share of the array under that name, rm_any the share under any name
  el_rel       what the array is to the interspersed elements RepeatMasker has there (SINE, LINE, LTR,
               DNA, SVA): 0 none shares 30 bases with it (or half of it, if it is shorter than 60),
               1 it lies inside one piece of an element, 2 it runs over two or more pieces of one
               class on one strand, 3 anything else
  el_name      that element's name (for 2, of the piece that shares most bases), el_class its class,
               el_from and el_to where in the element's own consensus the array lies (el_rel 1 only),
               el_len the length of that consensus, el_pos the array's middle as a share of it
  sd           segmental duplications (SEDEF) that hold at least half of the array: 0 none, 1 with the
               other copy on the same chromosome, 2 on another chromosome, 3 both; sd_match the
               highest share of matching bases SEDEF gives for such a pair
  gene         the RefSeq curated gene the array lies in, gene_part 0 none, 1 in the gene but outside
               its coding sequence, 2 it shares bases with coding sequence
  trf_period   the unit length of the Tandem Repeats Finder record that overlaps it most (0: none),
               trf_share the share of the array inside that record
  end_dist     bases to the nearer end of the chromosome
  cen_dist     bases to the chromosome's largest array of alpha satellite higher-order repeats (0: inside it)
  arm_pos      place along the chromosome arm, 0 at the chromosome end and 1 at that alpha satellite array

bins.npz holds, for every stretch of 50,000 bases of every chromosome, the
share of its bases that each of six kinds of annotation covers. The page
draws them as a strip under the chromosomes.

Every track is another reading of the genome. Nothing that places an array on
the map or sorts it into a family reads this file.
"""
import argparse
import os
import sys
import time
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tracks as T  # noqa: E402

BIN = 50_000
INTERSPERSED = ('SINE', 'LINE', 'LTR', 'DNA', 'Retroposon', 'RC')
STRIPS = ['Alu', 'L1', 'LTR elements', 'DNA transposons', 'segmental duplications (SEDEF)', 'centromere satellite annotation']


def broad(cls):
    """A RepeatMasker class as one of a dozen broad kinds."""
    if not cls:
        return 'none'
    if cls == 'Simple_repeat':
        return 'simple repeat'
    if cls == 'Low_complexity':
        return 'low complexity'
    if cls.startswith('Satellite'):
        return 'satellite'
    if cls == 'SINE/Alu':
        return 'Alu'
    if cls.startswith('SINE'):
        return 'other SINE'
    if cls == 'LINE/L1':
        return 'L1'
    if cls.startswith('LINE'):
        return 'other LINE'
    if cls.startswith('LTR'):
        return 'LTR'
    if cls.startswith('DNA') or cls.startswith('RC'):
        return 'DNA transposon'
    if cls.startswith('Retroposon'):
        return 'SVA'
    if cls.endswith('RNA'):
        return 'RNA gene'
    return 'other'


def interspersed(cls):
    return cls.split('/')[0].rstrip('?') in INTERSPERSED


class Cover:
    """Records of one track on one chromosome, to ask which of them overlap an interval."""

    def __init__(self, rows):
        self.rows = rows
        self.start = np.array([int(r[0]) for r in rows], np.int64)
        self.end = np.array([int(r[1]) for r in rows], np.int64)
        self.reach = np.maximum.accumulate(self.end) if len(rows) else self.end

    def over(self, a, b):
        """(row, bases shared) for every record that shares a base with a..b, counted from 0, b excluded."""
        if not len(self.rows):
            return
        i = int(np.searchsorted(self.reach, a, side='right'))
        stop = int(np.searchsorted(self.start, b, side='left'))
        for j in range(i, stop):
            shared = min(b, int(self.end[j])) - max(a, int(self.start[j]))
            if shared > 0:
                yield self.rows[j], shared


def in_consensus(row, a, b):
    """Where the genome stretch a..b lies in the consensus of the element piece row, as (from, to), 1-based."""
    gs, ge, lo, hi = int(row[0]), int(row[1]), int(row[5]), int(row[6])
    scale = (hi - lo + 1) / max(1, ge - gs)
    a, b = max(a, gs), min(b, ge)
    if row[2] == '+':
        return lo + round((a - gs) * scale), lo + round((b - gs) * scale) - 1
    return hi - round((b - gs) * scale) + 1, hi - round((a - gs) * scale)


def covered(starts, ends, n_bins):
    """Share of each bin of BIN bases that the intervals cover, overlapping intervals counted once."""
    out = np.zeros(n_bins)
    if not len(starts):
        return out
    order = np.argsort(starts, kind='stable')
    reach = -1
    for s, e in zip(starts[order].tolist(), ends[order].tolist()):
        s = max(s, reach)
        if e <= s:
            continue
        reach = e
        first, last = s // BIN, (e - 1) // BIN
        if first == last:
            out[first] += e - s
        else:
            out[first] += (first + 1) * BIN - s
            out[first + 1:last] += BIN
            out[last] += e - last * BIN
    return out / BIN


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='folder features.py and tracks.py wrote to')
    ap.add_argument('--sizes', required=True, help='the assembly\'s chrom.sizes file')
    args = ap.parse_args()
    started = time.time()
    a = np.load(os.path.join(args.work, 'arrays.npz'))
    chroms = [str(c) for c in a['chroms']]
    size = dict(T.chromosomes(args.sizes))
    n = len(a['start'])
    start0, end = a['start'] - 1, a['end']

    names = {'censat': ['none'], 'name': [''], 'class': [''], 'gene': ['']}
    index = {k: {v[0]: 0} for k, v in names.items()}

    def number(kind, value):
        i = index[kind].get(value)
        if i is None:
            i = index[kind][value] = len(names[kind])
            names[kind].append(value)
        return i

    out = {
        'censat': np.zeros(n, np.int16), 'rm_name': np.zeros(n, np.int32), 'rm_class': np.zeros(n, np.int16),
        'rm_share': np.zeros(n, np.float32), 'rm_any': np.zeros(n, np.float32), 'rm_pieces': np.zeros(n, np.int32),
        'el_rel': np.zeros(n, np.int8), 'el_name': np.zeros(n, np.int32), 'el_class': np.zeros(n, np.int16),
        'el_from': np.zeros(n, np.int32), 'el_to': np.zeros(n, np.int32), 'el_len': np.zeros(n, np.int32),
        'el_pos': np.zeros(n, np.float32),
        'sd': np.zeros(n, np.int8), 'sd_match': np.zeros(n, np.float32),
        'gene': np.zeros(n, np.int32), 'gene_part': np.zeros(n, np.int8),
        'trf_period': np.zeros(n, np.int32), 'trf_share': np.zeros(n, np.float32), 'trf_records': np.zeros(n, np.int32),
        'end_dist': np.zeros(n, np.int64), 'cen_dist': np.zeros(n, np.int64), 'arm_pos': np.zeros(n, np.float32),
    }
    centromeres = {}
    strips = {}
    for ci, chrom in enumerate(chroms):
        mine = np.flatnonzero(a['chrom'] == ci)
        _, cen_rows = T.get(args.work, 'censat', chrom)
        _, rm_rows = T.get(args.work, 'rmsk', chrom)
        _, trf_rows = T.get(args.work, 'trf', chrom)
        _, sd_rows = T.get(args.work, 'sedef', chrom)
        _, gene_rows = T.get(args.work, 'genes', chrom)
        cen, rm, trf, sd, genes = Cover(cen_rows), Cover(rm_rows), Cover(trf_rows), Cover(sd_rows), Cover(gene_rows)
        elements = Cover([r for r in rm_rows if interspersed(r[4])])
        hor = [(int(r[1]) - int(r[0]), int(r[0]), int(r[1])) for r in cen_rows if r[3] == 'hor']
        _, c0, c1 = max(hor) if hor else (0, size[chrom] // 2, size[chrom] // 2)
        centromeres[chrom] = (c0, c1)

        n_bins = -(-size[chrom] // BIN)
        kind = np.array([broad(r[4]) for r in rm_rows])
        rs, re = rm.start, rm.end
        strips[chrom] = np.stack([
            covered(rs[kind == 'Alu'], re[kind == 'Alu'], n_bins), covered(rs[kind == 'L1'], re[kind == 'L1'], n_bins),
            covered(rs[kind == 'LTR'], re[kind == 'LTR'], n_bins),
            covered(rs[kind == 'DNA transposon'], re[kind == 'DNA transposon'], n_bins),
            covered(sd.start, sd.end, n_bins),
            covered(np.array([int(r[0]) for r in cen_rows if r[3] != 'ct'], np.int64),
                    np.array([int(r[1]) for r in cen_rows if r[3] != 'ct'], np.int64), n_bins)])

        for i in mine:
            s, e = int(start0[i]), int(end[i])
            length = e - s
            best = defaultdict(int)
            for row, shared in cen.over(s, e):
                best[row[3]] += shared
            if best:
                top = max(best, key=best.get)
                if 2 * best[top] >= length:
                    out['censat'][i] = number('censat', top)

            by_name = defaultdict(int)
            total = pieces = 0
            for row, shared in rm.over(s, e):
                by_name[(row[3], row[4])] += shared
                total += shared
                pieces += 1
            if by_name:
                key = max(by_name, key=by_name.get)
                out['rm_name'][i] = number('name', key[0])
                out['rm_class'][i] = number('class', key[1])
                out['rm_share'][i] = min(1.0, by_name[key] / length)
                out['rm_any'][i] = min(1.0, total / length)
                out['rm_pieces'][i] = pieces

            floor = min(30, (length + 1) // 2)             # an element counts when it shares this many bases with the array
            hits = [(shared, row) for row, shared in elements.over(s, e) if shared >= floor]
            if hits:
                shared, row = max(hits, key=lambda h: h[0])
                out['el_name'][i] = number('name', row[3])
                out['el_class'][i] = number('class', row[4])
                if len(hits) == 1 and 10 * shared >= 9 * length:
                    out['el_rel'][i] = 1
                    lo, hi = in_consensus(row, s, e)
                    whole = int(row[6]) + int(row[7])
                    out['el_from'][i], out['el_to'][i], out['el_len'][i] = lo, hi, whole
                    out['el_pos'][i] = min(1.0, max(0.0, (lo + hi) / 2 / max(1, whole)))
                elif len(hits) > 1 and len({h[1][4] for h in hits}) == 1 and len({h[1][2] for h in hits}) == 1:
                    out['el_rel'][i] = 2
                else:
                    out['el_rel'][i] = 3

            flag, match = 0, 0.0
            for row, shared in sd.over(s, e):
                if 2 * shared >= length:
                    flag |= 1 if row[2] == chrom else 2
                    match = max(match, float(row[6]))
            out['sd'][i], out['sd_match'][i] = flag, match

            part, name = 0, ''
            for row, shared in genes.over(s, e):
                here = 1
                coding = (int(row[5]), int(row[6]))
                if coding[1] > coding[0]:
                    for size_, at in zip(row[7].split(','), row[8].split(',')):
                        x0 = int(row[0]) + int(at)
                        x1 = x0 + int(size_)
                        if min(e, x1, coding[1]) > max(s, x0, coding[0]):
                            here = 2
                            break
                if here > part:
                    part, name = here, row[4]
            if part:
                out['gene'][i], out['gene_part'][i] = number('gene', name), part

            top = None
            records = 0
            for row, shared in trf.over(s, e):
                records += 1
                rank = (shared, float(row[6]))
                if top is None or rank > top[0]:
                    top = (rank, int(row[2]))
            if top:
                out['trf_period'][i] = top[1]
                out['trf_share'][i] = top[0][0] / length
                out['trf_records'][i] = records

            out['end_dist'][i] = min(s, size[chrom] - e)
            mid = (s + e) // 2
            if e <= c0:
                out['cen_dist'][i] = c0 - e
                out['arm_pos'][i] = mid / max(1, c0)
            elif s >= c1:
                out['cen_dist'][i] = s - c1
                out['arm_pos'][i] = (size[chrom] - mid) / max(1, size[chrom] - c1)
            else:
                out['arm_pos'][i] = 1.0
        print(f'[{time.time() - started:6.1f} s] {chrom}: {len(mine):,} arrays', file=sys.stderr, flush=True)

    broad_names = sorted({broad(c) for c in names['class']})
    broad_of = np.array([broad_names.index(broad(c)) for c in names['class']], np.int16)
    np.savez(os.path.join(args.work, 'labels.npz'), censat_kinds=np.array(names['censat']), rm_names=np.array(names['name']),
             rm_classes=np.array(names['class']), rm_broad_names=np.array(broad_names), rm_broad_of_class=broad_of,
             gene_names=np.array(names['gene']),
             centromere_chrom=np.array(list(centromeres)), centromere_span=np.array(list(centromeres.values()), np.int64),
             chrom_size=np.array([size[c] for c in chroms], np.int64), **out)
    np.savez(os.path.join(args.work, 'bins.npz'), bin=BIN, strips=np.array(STRIPS), chroms=np.array(chroms),
             **{f'c_{c}': np.round(255 * strips[c]).astype(np.uint8) for c in chroms})


if __name__ == '__main__':
    main()
