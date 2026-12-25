#!/usr/bin/env python3
"""Set two whole-assembly runs of tandem.py side by side: what joined, what was lost, what stayed.

  compare_runs.py OLD.arrays.tsv NEW.arrays.tsv
"""
import bisect
import csv
import sys
from collections import Counter, defaultdict

csv.field_size_limit(1 << 30)
old_path, new_path = sys.argv[1:3]


def load(path):
    out = defaultdict(list)
    with open(path) as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            out[r['name']].append((int(r['start']), int(r['end']), int(r['period']), r['consensus'], r['bounds'], r['notes'], float(r['identity'])))
    return out


def union(rs):
    out = []
    for a, b in sorted((r[0] - 1, r[1]) for r in rs):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


old, new = load(old_path), load(new_path)
tot = Counter()
lost_all = []
print(f"{'sequence':8s} {'arrays before':>13s} {'after':>8s} {'same':>8s} {'went':>7s} {'came':>6s} {'Mb in arrays before':>19s} {'after':>8s} {'went and not 9/10 inside the new':>32s}")
size_class = Counter()
biggest = []
for name in old:
    o, n = old[name], new.get(name, [])
    ko, kn = {r[:5] for r in o}, {r[:5] for r in n}
    gone = [r for r in o if r[:5] not in kn]
    came = [r for r in n if r[:5] not in ko]
    un = union(n)
    starts = [a for a, b in un]

    def covered(r):
        a, b = r[0] - 1, r[1]
        i = max(0, bisect.bisect_right(starts, a) - 1)
        k = 0
        while i < len(un) and un[i][0] < b:
            k += max(0, min(b, un[i][1]) - max(a, un[i][0]))
            i += 1
        return k / (b - a)

    lost = [r for r in gone if covered(r) < 0.9]
    lost_all += [(name, r, covered(r)) for r in lost]
    co, cn = sum(b - a for a, b in union(o)), sum(b - a for a, b in un)
    tot.update(before=len(o), after=len(n), same=len(ko & kn), went=len(gone), came=len(came), co=co, cn=cn, lost=len(lost),
               lost_bp=sum(r[1] - r[0] + 1 for r in lost), lost_sharp=sum(r[4] == 'sharp' for r in lost))
    for r in came:
        bp = r[1] - r[0] + 1
        size_class['under 1 kb' if bp < 1000 else '1-10 kb' if bp < 10_000 else '10-100 kb' if bp < 100_000 else '100 kb-1 Mb' if bp < 1_000_000 else '1 Mb or more'] += 1
        biggest.append((bp, name, r))
    print(f"{name:8s} {len(o):13,d} {len(n):8,d} {len(ko & kn):8,d} {len(gone):7,d} {len(came):6,d} {co / 1e6:19.2f} {cn / 1e6:8.2f} {len(lost):32,d}")
print(f"{'all':8s} {tot['before']:13,d} {tot['after']:8,d} {tot['same']:8,d} {tot['went']:7,d} {tot['came']:6,d} {tot['co'] / 1e6:19.2f} {tot['cn'] / 1e6:8.2f} {tot['lost']:32,d}")
print(f"\narrays that went and are not nine tenths inside the new arrays: {tot['lost']:,} ({tot['lost_bp']:,} bases; {tot['lost_sharp']:,} sharp)")
for name, r, c in sorted(lost_all, key=lambda x: -(x[1][1] - x[1][0]))[:15]:
    print(f"   {name}:{r[0]}-{r[1]} {r[1] - r[0] + 1:,} bp unit {r[2]} {r[6]}% {r[4]} covered now {100 * c:.0f}%  {r[5][:50]}")
print('\nnew arrays by size:', dict(size_class))
print('the 20 largest new arrays')
for bp, name, r in sorted(biggest, key=lambda x: -x[0])[:20]:
    print(f"   {name}:{r[0]:,}-{r[1]:,}  {bp:,} bp  unit {r[2]}  {r[6]}%  {r[4]}  {r[5][:70]}")
for label, runs in (('before', old), ('after', new)):
    sizes = [r[1] - r[0] + 1 for rs in runs.values() for r in rs]
    print(f"{label}: arrays of 100 kb or more {sum(s >= 100_000 for s in sizes):,}; 1 Mb or more {sum(s >= 1_000_000 for s in sizes):,}; 5 Mb or more {sum(s >= 5_000_000 for s in sizes):,}; the largest {max(sizes):,}")
