#!/usr/bin/env python3
"""Look for what tiling could leave behind in tandem.py's output: arrays reported twice, and arrays of
one family that touch (a join that was not made).

  seams.py ARRAYS.tsv [OUT.json]
"""
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import tandem as T  # noqa: E402

csv.field_size_limit(1 << 30)
rows = defaultdict(list)
order = []
with open(sys.argv[1]) as handle:
    for r in csv.DictReader(handle, delimiter='\t'):
        if r['name'] not in rows:
            order.append(r['name'])
        lo, hi = map(int, r['unit_bp'].split('-'))
        rows[r['name']].append(dict(start=int(r['start']) - 1, end=int(r['end']), period=int(r['period']), unit=r['consensus'],
                                    lens=(lo, hi), sharp=r['bounds'] == 'sharp', notes=r['notes'], identity=float(r['identity'])))

report = {}
print(f"{'sequence':8s} {'arrays':>8s} {'overlapping pairs':>17s} {'nested':>7s} {'twice':>6s} {'touching, one family':>21s} {'of them 10 kb+ both':>20s} {'100 kb+ either':>15s}")
tot = Counter()
listed = []
for name in order:
    calls = sorted(rows[name], key=lambda c: (c['start'], c['end']))
    c = Counter()
    live = []
    for b in calls:
        live = [a for a in live if a['end'] > b['start'] - max(2 * max(a['period'], b['period']), 100)]
        for a in live:
            over = min(a['end'], b['end']) - max(a['start'], b['start'])
            la, lb = a['end'] - a['start'], b['end'] - b['start']
            if over > 0:
                c['overlap'] += 1
                if over == min(la, lb):
                    c['nested'] += 1
                if over >= 0.6 * min(la, lb) and (T.related(a['period'], b) == 'same' or T.related(b['period'], a) == 'same'):
                    c['twice'] += 1
                    listed.append(('twice', name, a, b))
                    continue
            gap = b['start'] - a['end']
            slack = max(2 * max(a['period'], b['period']), 100)
            if -slack <= gap <= slack and over < 0.6 * min(la, lb) and T.same_family(a, b):
                c['touch'] += 1
                if min(la, lb) >= 10_000:
                    c['touch10'] += 1
                if max(la, lb) >= 100_000:
                    c['touch100'] += 1
                    listed.append(('touch', name, a, b))
        live.append(b)
    report[name] = dict(c)
    tot.update(c)
    print(f"{name:8s} {len(calls):8,d} {c['overlap']:17,d} {c['nested']:7,d} {c['twice']:6,d} {c['touch']:21,d} {c['touch10']:20,d} {c['touch100']:15,d}")
print(f"{'all':8s} {sum(len(v) for v in rows.values()):8,d} {tot['overlap']:17,d} {tot['nested']:7,d} {tot['twice']:6,d} {tot['touch']:21,d} {tot['touch10']:20,d} {tot['touch100']:15,d}")

print('\nexamples (kind, sequence, first array, second array: start-end unit identity bounds | notes)')
shown = Counter()
for kind, name, a, b in listed:
    if shown[kind] >= 14:
        continue
    shown[kind] += 1
    print(f"  {kind:6s} {name:6s} {a['start'] + 1:>11,d}-{a['end']:<11,d} u{a['period']:<5d} {a['identity']:5.1f}% {'sharp' if a['sharp'] else 'loose'} | "
          f"{b['start'] + 1:>11,d}-{b['end']:<11,d} u{b['period']:<5d} {b['identity']:5.1f}% {'sharp' if b['sharp'] else 'loose'} | gap {b['start'] - a['end']:,d} | {a['notes'][:40]} | {b['notes'][:40]}")
if len(sys.argv) > 2:
    with open(sys.argv[2], 'w') as handle:
        json.dump(dict(per_sequence=report, totals=dict(tot),
                       touching_100kb=[[n, a['start'] + 1, a['end'], a['period'], b['start'] + 1, b['end'], b['period'], a['notes'], b['notes']]
                                       for k, n, a, b in listed if k == 'touch'],
                       twice=[[n, a['start'] + 1, a['end'], a['period'], b['start'] + 1, b['end'], b['period']] for k, n, a, b in listed if k == 'twice']),
                  handle, indent=1)
