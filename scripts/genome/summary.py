#!/usr/bin/env python3
"""Summarize tandem.py's output for a whole assembly.

  summary.py ARRAYS.tsv SIZES.txt PROGRESS.log MEM.tsv [OUT.json]

Prints tables; with OUT.json also writes the numbers.
"""
import csv
import json
import re
import sys
from collections import Counter, defaultdict

csv.field_size_limit(1 << 30)
arrays_path, sizes_path, log_path, mem_path = sys.argv[1:5]
out_path = sys.argv[5] if len(sys.argv) > 5 else None

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
CLASSES = ['1', '2-6', '7-29', '30-99', '100-499', '500-2000']


def unit_class(p):
    return '1' if p == 1 else '2-6' if p <= 6 else '7-29' if p < 30 else '30-99' if p < 100 else '100-499' if p < 500 else '500-2000'


def canonical(unit):
    rc = unit.translate(COMPLEMENT)[::-1]
    return min(s[i:] + s[:i] for s in (unit, rc) for i in range(len(s)))


def union(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


sizes = {}
for line in open(sizes_path):
    f = line.split()
    if len(f) == 2:
        sizes[f[0]] = int(f[1])

rows = defaultdict(list)
order = []
with open(arrays_path) as handle:
    for r in csv.DictReader(handle, delimiter='\t'):
        if r['name'] not in rows:
            order.append(r['name'])
        rows[r['name']].append(dict(start=int(r['start']), end=int(r['end']), period=int(r['period']), copies=float(r['copies']),
                                    identity=float(r['identity']), score=int(r['score']), sharp=r['bounds'] == 'sharp',
                                    unit=r['consensus'], notes=r['notes'], kinds=int(r['kinds']), units=int(r['units'])))

# ---- time and memory per sequence, from the progress log and the memory samples
final = {}
first_line = {}
stretches = {}
for line in open(log_path):
    m = re.match(r'(\S+): ([\d,]+) of ([\d,]+) stretches settled, ([\d,]+) arrays, (\d+) s', line)
    if m:
        name, done, total, t = m.group(1), m.group(2), m.group(3), int(m.group(5))
        first_line.setdefault(name, t)
        if done == total:
            final[name] = t
            stretches[name] = int(total.replace(',', ''))
mem = []
try:
    for line in open(mem_path):
        f = line.split('\t')
        mem.append((int(f[0]), int(f[1]), int(f[2])))
except OSError:
    pass
timed = sorted(final, key=final.get)
clock = {}
prev = 0
for name in timed:
    here = [(one, total) for t, one, total in mem if prev <= t <= final[name]]
    clock[name] = dict(seconds=final[name] - prev, peak_one_gb=max((x[0] for x in here), default=0) / 1048576,
                       peak_all_gb=max((x[1] for x in here), default=0) / 1048576)
    prev = final[name]

# ---- per sequence
print(f"{'sequence':8s} {'Mb':>7s} {'arrays':>8s} {'sharp':>7s} {'loose':>7s} {'in arrays Mb':>12s} {'share':>6s} {'longest array':>14s} {'unit':>5s} "
      f"{'stretches':>9s} {'seconds':>7s} {'s/Mb':>5s} {'GB all':>6s} {'GB one':>6s}")
table = []
tot = Counter()
for name in order:
    calls = rows[name]
    merged = union((c['start'] - 1, c['end']) for c in calls)
    inside = sum(b - a for a, b in merged)
    big = max(calls, key=lambda c: c['end'] - c['start'])
    size = sizes.get(name, 0)
    ck = clock.get(name, {})
    rec = dict(name=name, bases=size, arrays=len(calls), sharp=sum(c['sharp'] for c in calls), in_arrays=inside,
               longest=big['end'] - big['start'] + 1, longest_unit=big['period'], longest_at=f"{name}:{big['start']}-{big['end']}",
               stretches=stretches.get(name), **ck)
    table.append(rec)
    tot.update(bases=size, arrays=len(calls), sharp=rec['sharp'], in_arrays=inside)
    print(f"{name:8s} {size / 1e6:7.1f} {len(calls):8,d} {rec['sharp']:7,d} {len(calls) - rec['sharp']:7,d} {inside / 1e6:12.2f} {100 * inside / max(1, size):5.1f}% "
          f"{rec['longest']:14,d} {big['period']:5d} {stretches.get(name, 0):9,d} {ck.get('seconds', 0):7d} {ck.get('seconds', 0) / max(1e-9, size / 1e6):5.2f} "
          f"{ck.get('peak_all_gb', 0):6.1f} {ck.get('peak_one_gb', 0):6.1f}")
print(f"{'all':8s} {tot['bases'] / 1e6:7.1f} {tot['arrays']:8,d} {tot['sharp']:7,d} {tot['arrays'] - tot['sharp']:7,d} {tot['in_arrays'] / 1e6:12.2f} "
      f"{100 * tot['in_arrays'] / max(1, tot['bases']):5.1f}%")

# ---- by unit length
print('\nby unit length: arrays, bases (each array counted whole), sharp share')
by = defaultdict(Counter)
for name in order:
    for c in rows[name]:
        k = unit_class(c['period'])
        by[k].update(arrays=1, bases=c['end'] - c['start'] + 1, sharp=c['sharp'])
classes = []
for k in CLASSES:
    v = by[k]
    classes.append(dict(unit=k, arrays=v['arrays'], bases=v['bases'], sharp=v['sharp']))
    print(f"  {k:9s} {v['arrays']:9,d} {v['bases'] / 1e6:9.2f} Mb  {100 * v['sharp'] / max(1, v['arrays']):5.1f}% sharp")

# ---- commonest short units
names = Counter()
names_bp = Counter()
for name in order:
    for c in rows[name]:
        if c['period'] <= 12:
            u = canonical(c['unit'])
            names[u] += 1
            names_bp[u] += c['end'] - c['start'] + 1
print('\ncommonest units of 12 bases or under, by arrays (name: first rotation on either strand)')
for u, n in names.most_common(15):
    print(f'  {u:14s} {n:8,d} arrays {names_bp[u] / 1e6:9.3f} Mb')
print('largest by bases')
for u, n in names_bp.most_common(8):
    print(f'  {u:14s} {names[u]:8,d} arrays {n / 1e6:9.3f} Mb')

# ---- unit lengths that hold most bases
by_len = Counter()
n_len = Counter()
for name in order:
    for c in rows[name]:
        by_len[c['period']] += c['end'] - c['start'] + 1
        n_len[c['period']] += 1
print('\nunit lengths holding most bases')
for p, b in by_len.most_common(14):
    print(f'  {p:5d}  {b / 1e6:9.2f} Mb in {n_len[p]:,} arrays')

# ---- telomeres
print('\nchromosome ends: the first and last array if it is the telomere repeat (AACCCT) within 5 kb of the end')
telo = []
for name in order:
    if name not in sizes or name == 'chrM':
        continue
    calls = rows[name]
    size = sizes[name]
    left = [c for c in calls if c['start'] <= 5000 and c['period'] == 6 and canonical(c['unit']) == 'AACCCT']
    right = [c for c in calls if c['end'] >= size - 5000 and c['period'] == 6 and canonical(c['unit']) == 'AACCCT']
    lf = max(left, key=lambda c: c['end'] - c['start'], default=None)
    rt = max(right, key=lambda c: c['end'] - c['start'], default=None)
    telo.append(dict(name=name, left=None if lf is None else [lf['start'], lf['end'], lf['identity']],
                     right=None if rt is None else [rt['start'], rt['end'], rt['identity']], right_gap=None if rt is None else size - rt['end']))
    print(f"  {name:6s} left: " + (f"{lf['start']:>6,d}-{lf['end']:<7,d} {lf['end'] - lf['start'] + 1:6,d} bp {lf['identity']:5.1f}%" if lf else 'NONE'.ljust(30))
          + '   right: ' + (f"{rt['end'] - rt['start'] + 1:6,d} bp {rt['identity']:5.1f}%, ends {size - rt['end']:,d} before the last base" if rt else 'NONE'))
found = sum(t['left'] is not None for t in telo) + sum(t['right'] is not None for t in telo)
print(f'  telomere repeat called at {found} of {2 * len(telo)} ends')

# ---- the largest arrays, and how long ones were settled
print('\nthe 25 largest arrays')
every = [(c['end'] - c['start'] + 1, name, c) for name in order for c in rows[name]]
every.sort(key=lambda x: -x[0])
largest = []
for bp, name, c in every[:25]:
    largest.append(dict(at=f"{name}:{c['start']}-{c['end']}", bp=bp, period=c['period'], copies=c['copies'], identity=c['identity'],
                        sharp=c['sharp'], notes=c['notes']))
    print(f"  {name:6s} {c['start']:>12,d} {bp:>11,d} bp  unit {c['period']:5d} x {c['copies']:>10,.1f}  {c['identity']:5.1f}%  {'sharp' if c['sharp'] else 'loose'}  {c['notes'][:90]}")

notes = Counter()
joined_bp = 0
pieces = []
for bp, name, c in every:
    n = c['notes']
    if 'joined from' in n:
        notes['joined'] += 1
        joined_bp += bp
        pieces.append((int(re.search(r'joined from (\d+) pieces', n).group(1)), bp, name, c['start'], c['period']))
    if 'unit and units from' in n and 'joined' not in n:
        notes['middle'] += 1
    if 'may run further' in n:
        notes['may run further'] += 1
    if 'looser copies reach' in n:
        notes['looser'] += 1
    if 'units come in sets' in n:
        notes['sets'] += 1
    if 'also repeats every' in n:
        notes['also'] += 1
print(f"\nnotes: {notes['joined']:,} arrays joined across tile cuts ({joined_bp / 1e6:.1f} Mb); {notes['middle']:,} too long to align whole (unit from the middle); "
      f"{notes['may run further']:,} 'may run further'; {notes['sets']:,} with units in sets; {notes['also']:,} that also repeat at a shorter unit")
pieces.sort(reverse=True)
for n, bp, name, start, period in pieces[:12]:
    print(f'  {n:4d} pieces  {bp:>11,d} bp  {name}:{start:,}  unit {period}')

sizes_over = [(100_000, 0), (1_000_000, 0), (5_000_000, 0)]
print('arrays of 100 kb or more: ' + ', '.join(f"{sum(1 for x in every if x[0] >= s):,} of {s // 1000:,} kb+" for s, _ in sizes_over))

if out_path:
    with open(out_path, 'w') as handle:
        json.dump(dict(sequences=table, totals=dict(tot), classes=classes, telomeres=telo, largest=largest, notes=dict(notes),
                       joined_bp=joined_bp, most_pieces=pieces[:30], short_units=names.most_common(40),
                       short_units_bp=names_bp.most_common(40), unit_lengths=by_len.most_common(40)), handle, indent=1)
