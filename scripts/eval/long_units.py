#!/usr/bin/env python3
"""Arrays with units over 2,000 bases, by tandem.py itself with its longest unit raised, at the places where one is known to be.

  python3 scripts/eval/long_units.py GENOME.fa ARRAYS.tsv WORK --list OTHER.tsv

tandem.py looks for units of up to 2,000 bases because its alignment table
grows with the square of the unit (4 bytes for each of about 3 x unit x unit
cells: 0.3 GB at 5,000, 1.2 GB at 10,000, 24 GB at 45,000). Run on a whole
chromosome with the longest unit at 10,000 it takes many times as long and
reads the large satellites anew. This script does less: it takes the places
where a repeat with a longer unit is already known to be, from two readings,

  WORK/gaps/long.tsv   the stretches gaps.py took from lagscan.py, where the
                       sequence equals itself at one length over 2,000, and
  OTHER.tsv            any table with the columns chrom, start, end and unit
                       (the long.tsv of the map, which comes from a track of
                       segmental duplications),

and gives each place to tandem.py with its longest unit set a little above
the unit the reading names. Places with a unit over --longest are left out.
What comes back with a unit over 2,000 is written to
WORK/long_units.pieces.tsv. A long array is seen from many places, so the
pieces that touch and whose units are within 5% of one another are put
together into WORK/long_units.tsv under the unit of the longest piece, with
how many bases of each no array of ARRAYS.tsv holds.

The table of arrays itself is not changed by any of this.
"""
import argparse
import csv
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import common as C  # noqa: E402

OWN = 2000


def _place(job):
    import tandem
    fasta, name, start, end, unit, source = job
    fai = C.read_fai(fasta)
    flank = max(2 * unit, 5000)
    a, b = max(0, start - flank), min(fai[name][0], end + flank)
    seq = C.fetch(fasta, fai, name, a, b).decode()
    started = time.time()
    calls = tandem.find_arrays(seq, max_period=int(1.15 * unit))
    seconds = time.time() - started
    out = []
    for c in calls:
        if c['period'] > OWN and min(end, a + c['end']) > max(start, a + c['start']):
            out.append((name, a + c['start'], a + c['end'], c['period'], c['copies'], c['identity'], c['sharp'], unit, source))
    return job, out, seconds


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta')
    ap.add_argument('arrays')
    ap.add_argument('work')
    ap.add_argument('--list', help='another table of repeats with longer units: columns chrom, start, end, unit')
    ap.add_argument('--longest', type=int, default=10_000, help='places with a longer unit are left out (default 10,000)')
    ap.add_argument('--processes', type=int, default=4)
    ap.add_argument('--again', action='store_true', help='only put the pieces of an earlier run together again')
    args = ap.parse_args()
    started = time.time()
    fai = C.read_fai(args.fasta)
    if args.again:
        put_together(args, fai)
        return
    places, left_out = [], []
    with open(os.path.join(args.work, 'gaps', 'long.tsv')) as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            if float(r['share_in_arrays']) >= 0.9:
                continue                                       # held by arrays already, with a shorter unit: see periods.py
            row = (r['name'], int(r['start']) - 1, int(r['end']), int(r['lag']), 'scan')
            (places if row[3] <= args.longest else left_out).append(row)
    if args.list:
        with open(args.list) as handle:
            for r in csv.DictReader(handle, delimiter='\t'):
                row = (r['chrom'], int(r['start']), int(r['end']), int(r['unit']), 'list')
                (places if row[3] <= args.longest else left_out).append(row)
    # one place read twice is one place: of two that share most of the shorter one and name units within 5%, the longer is kept
    places.sort(key=lambda p: -(p[2] - p[1]))
    kept = []
    for p in places:
        if any(q[0] == p[0] and min(p[2], q[2]) - max(p[1], q[1]) >= 0.8 * (p[2] - p[1]) and abs(p[3] - q[3]) <= 0.05 * q[3] for q in kept):
            continue
        kept.append(p)
    print(f'{len(places)} places from the two readings, {len(kept)} once doubles are put together; {len(left_out)} left out for a unit over {args.longest:,}',
          flush=True)
    jobs = [(args.fasta, *p) for p in kept]
    found, spent, empty = [], 0.0, 0
    with Pool(args.processes) as pool:
        for job, rows, seconds in pool.imap_unordered(_place, jobs):
            spent += seconds
            empty += not rows
            found.extend(rows)
    with open(os.path.join(args.work, 'long_units.pieces.tsv'), 'w') as handle:
        handle.write('name\tstart\tend\tperiod\tcopies\tidentity\tbounds\tunit_named\tfrom\n')
        for name, a, b, period, copies, identity, sharp, unit, source in sorted(found):
            handle.write(f"{name}\t{a + 1}\t{b}\t{period}\t{copies:.1f}\t{100 * identity:.1f}\t{'sharp' if sharp else 'loose'}\t{unit}\t{source}\n")
    run = {'places': len(kept), 'places_with_nothing': empty, 'left_out': len(left_out), 'left_out_bases': sum(p[2] - p[1] for p in left_out),
           'longest': args.longest, 'seconds_of_work': spent, 'seconds': time.time() - started, 'processes': args.processes}
    with open(os.path.join(args.work, 'long_units.run.json'), 'w') as handle:
        json.dump(run, handle)
    put_together(args, fai)


def put_together(args, fai):
    """Make arrays of the pieces: a megabase array is seen from many places, each of which returns the part of it within reach.

    Pieces on one sequence that touch or overlap and whose units are within 5% of one another are one array, under the unit
    of its longest piece, whatever the order the pieces come in. Writes WORK/long_units.tsv and WORK/long_units.json.
    """
    with open(os.path.join(args.work, 'long_units.pieces.tsv')) as handle:
        pieces = [(r['name'], int(r['start']) - 1, int(r['end']), int(r['period']), float(r['identity']), r['bounds'], r['from'])
                  for r in csv.DictReader(handle, delimiter='\t')]
    run = json.load(open(os.path.join(args.work, 'long_units.run.json')))
    # Every piece starts as an array of its own. Two arrays on one sequence that touch or overlap become one when their units
    # are within 5% of the unit of the one with the longer longest piece, which keeps its unit. Repeated until none is left to
    # join, so the order in which the places were read does not matter.
    by_name = {}
    for name, a, b, period, identity, bounds, source in pieces:
        by_name.setdefault(name, []).append({'name': name, 'start': a, 'end': b, 'period': period, 'longest': b - a, 'weight': (b - a) * identity,
                                             'size': b - a, 'pieces': 1, 'from': {source}, 'sharp': bounds == 'sharp'})
    arrays = []
    for name in sorted(by_name):
        mine = by_name[name]
        joined = True
        while joined:
            joined = False
            mine.sort(key=lambda q: (-q['longest'], q['start'], q['end'], q['period']))
            for i, q in enumerate(mine):
                for j in range(i + 1, len(mine)):
                    r = mine[j]
                    if r['start'] <= q['end'] and q['start'] <= r['end'] and abs(r['period'] - q['period']) <= 0.05 * q['period']:
                        q.update(start=min(q['start'], r['start']), end=max(q['end'], r['end']), weight=q['weight'] + r['weight'], size=q['size'] + r['size'],
                                 pieces=q['pieces'] + r['pieces'], sharp=q['sharp'] and r['sharp'])
                        q['from'] |= r['from']
                        del mine[j]
                        joined = True
                        break
                if joined:
                    break
        arrays.extend(mine)
    table = C.read_arrays(args.arrays)
    index = C.by_name(table)
    masks = {}

    def mask(name):
        if name not in masks:
            rows = index.get(name, np.zeros(0, int))
            masks[name] = C.mask_of(fai[name][0], table['start'][rows], table['end'][rows])
        return masks[name]

    spans = {}
    with open(os.path.join(args.work, 'long_units.tsv'), 'w') as handle:
        handle.write('name\tstart\tend\tbp\tperiod\tcopies\tidentity\tbounds\tbases_in_no_array\tpieces\tfrom\n')
        for q in sorted(arrays, key=lambda q: (q['name'], q['start'])):
            size = q['end'] - q['start']
            free = size - int(mask(q['name'])[q['start']:q['end']].sum())
            handle.write(f"{q['name']}\t{q['start'] + 1}\t{q['end']}\t{size}\t{q['period']}\t{size / q['period']:.1f}\t{q['weight'] / q['size']:.1f}\t"
                         f"{'sharp' if q['sharp'] else 'loose'}\t{free}\t{q['pieces']}\t{'+'.join(sorted(q['from']))}\n")
            spans.setdefault(q['name'], []).append((q['start'], q['end']))
    union = free = 0
    for name, sp in spans.items():
        m = C.mask_of(fai[name][0], *zip(*sp))
        union += int(m.sum())
        free += int((m & ~mask(name)).sum())
    three = [q for q in arrays if (q['end'] - q['start']) / q['period'] >= 2.9]
    summary = dict(run, arrays=len(arrays), bases=union, bases_in_no_array=free,
                   three_copies=[len(three), sum(q['end'] - q['start'] for q in three)],
                   largest=max(q['end'] - q['start'] for q in arrays) if arrays else 0)
    with open(os.path.join(args.work, 'long_units.json'), 'w') as handle:
        json.dump(summary, handle, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
