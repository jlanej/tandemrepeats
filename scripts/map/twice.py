#!/usr/bin/env python3
"""Set the map beside a second making of it, to see whether units keep the company they kept.

  python3 scripts/map/twice.py WORK OTHER

WORK is the folder the map was built in. OTHER holds a second map of the same
genome, made by the same steps from another table of arrays: its units.tsv,
its units.layout.tsv, and its arrays, either as arrays.npz (what features.py
wrote) or as map.arrays.tsv (what page.py wrote).

A family is a community of the graph of links: units with many links among
themselves and few to the rest. Where units are alike by degrees there are
several ways to cut that graph that are nearly as good, and which of them
comes out can turn on a few arrays. This script measures that. It takes
nothing from either map but its arrays, its units and their families:

  arrays in common   arrays with the same sequence name, start, end and unit in both tables
  the same family    each family of OTHER is matched with the family of WORK that holds most of
                     its units, counting the units that are in a family on both maps
  parted             a unit that is in a family on both maps, and on WORK is not in the family
                     matched with its family on OTHER

It counts the units that parted, and the arrays of WORK that have such a
unit, by the length of the unit. The two maps are not treated alike: the
families are those of OTHER, and the arrays counted are those of WORK.

Writes WORK/twice.json, which page.py reads if it is there. Needs numpy.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import read_layout, read_units  # noqa: E402

CLASSES = ((1, 6), (7, 12), (13, 19), (20, 39), (40, 99), (100, 100000))
NAMED = 8          # the units that parted and have most arrays: this many are named


def read_arrays(folder):
    """The arrays of a map: sequence name, start, end and unit (a row of its units.tsv) of each."""
    packed = os.path.join(folder, 'arrays.npz')
    if os.path.exists(packed):
        a = np.load(packed)
        names = [str(c) for c in a['chroms']]
        return [names[c] for c in a['chrom'].tolist()], a['start'].tolist(), a['end'].tolist(), a['unit'].astype(np.int64)
    table = os.path.join(folder, 'map.arrays.tsv')
    if not os.path.exists(table):
        sys.exit(f'{folder} has neither arrays.npz nor map.arrays.tsv')
    name, start, end, unit = [], [], [], []
    with open(table) as handle:
        col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
        last = max(col[c] for c in ('name', 'start', 'end', 'unit'))
        for line in handle:
            f = line.split('\t', last + 1)
            name.append(f[col['name']])
            start.append(int(f[col['start']]))
            end.append(int(f[col['end']]))
            unit.append(int(f[col['unit']]))
    return name, start, end, np.array(unit, np.int64)


def one_map(folder):
    """A map as this script needs it: its units, the family of each, and its arrays."""
    units = read_units(folder)
    family = read_layout(folder)['family'].astype(np.int64)
    if len(family) != len(units):
        sys.exit(f'{folder}: units.tsv has {len(units):,} units and units.layout.tsv {len(family):,}')
    name, start, end, unit = read_arrays(folder)
    return {'units': units, 'family': family, 'name': name, 'start': start, 'end': end, 'unit': unit}


def compare(here, other):
    """The counts: here is the map the arrays are counted on, other the one whose families are followed."""
    shared = {}

    def keys(m):
        ids = [shared.setdefault(u, len(shared)) for u in m['units']]
        return set(zip(m['name'], m['start'], m['end'], [ids[u] for u in m['unit'].tolist()]))

    common = len(keys(here) & keys(other))

    index = {u: i for i, u in enumerate(here['units'])}
    io = np.array([i for i, u in enumerate(other['units']) if u in index], np.int64)
    ih = np.array([index[other['units'][i]] for i in io.tolist()], np.int64)
    a, b = other['family'][io], here['family'][ih]
    both = (a > 0) & (b > 0)
    # for each family of the other map, the family of this one that holds most of its units
    span = int(here['family'].max()) + 1
    pair, count = np.unique(a[both] * span + b[both], return_counts=True)
    match = {}
    for k, c in zip(pair.tolist(), count.tolist()):
        f = k // span
        if c > match.get(f, (0, 0))[0]:
            match[f] = (c, k % span)
    mine = ih[both]
    kept = np.array([match[x][1] == y for x, y in zip(a[both].tolist(), b[both].tolist())], bool)
    arrays = np.bincount(here['unit'], minlength=len(here['units']))[mine]
    length = np.array([len(here['units'][i]) for i in mine.tolist()])
    rows = []
    for lo, hi in CLASSES:
        m = (length >= lo) & (length <= hi)
        rows.append({'unit_length': [lo, hi], 'units': int(m.sum()), 'parted': int((m & ~kept).sum()),
                     'arrays': int(arrays[m].sum()), 'arrays_parted': int(arrays[m & ~kept].sum())})
    gone = np.flatnonzero(~kept)
    most = gone[np.argsort(-arrays[gone], kind='stable')][:NAMED]
    return {
        'here': {'arrays': len(here['name']), 'units': len(here['units']), 'families': int(here['family'].max())},
        'other': {'arrays': len(other['name']), 'units': len(other['units']), 'families': int(other['family'].max())},
        'arrays_in_common': common, 'units_on_both': int(len(io)),
        'in_a_family_on_both': int(both.sum()), 'in_a_family_only_here': int(((a == 0) & (b > 0)).sum()), 'in_a_family_only_other': int(((a > 0) & (b == 0)).sum()),
        'parted': int((~kept).sum()), 'arrays': int(arrays.sum()), 'arrays_parted': int(arrays[~kept].sum()),
        'by_unit_length': rows,
        'parted_with_most_arrays': [{'unit': here['units'][mine[j]], 'arrays': int(arrays[j])} for j in most.tolist()]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('other', help='a folder with a second map of the same genome: units.tsv, units.layout.tsv, and arrays.npz or map.arrays.tsv')
    args = ap.parse_args()
    out = compare(one_map(args.work), one_map(args.other))
    with open(os.path.join(args.work, 'twice.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    h, o = out['here'], out['other']
    print(f'this map: {h["arrays"]:,} arrays, {h["units"]:,} units, {h["families"]:,} families; the other: {o["arrays"]:,}, {o["units"]:,}, {o["families"]:,}')
    print(f'arrays in both tables: {out["arrays_in_common"]:,} ({100 * out["arrays_in_common"] / h["arrays"]:.1f}% of this map\'s, {100 * out["arrays_in_common"] / o["arrays"]:.1f}% of the other\'s)')
    print(f'units on both maps: {out["units_on_both"]:,}; in a family on both: {out["in_a_family_on_both"]:,}; only here {out["in_a_family_only_here"]:,}, only on the other {out["in_a_family_only_other"]:,}')
    print(f'parted from most of their family: {out["parted"]:,} units ({100 * out["parted"] / out["in_a_family_on_both"]:.1f}%), '
          f'with {out["arrays_parted"]:,} of {out["arrays"]:,} arrays ({100 * out["arrays_parted"] / out["arrays"]:.1f}%)')
    for r in out['by_unit_length']:
        lo, hi = r['unit_length']
        span = f'{lo} to {hi} bases' if hi < 10000 else f'{lo} bases and over'
        print(f'  units of {span:>18}: {r["parted"]:>6,} of {r["units"]:>7,} ({100 * r["parted"] / max(1, r["units"]):.1f}%), '
              f'{r["arrays_parted"]:>7,} of {r["arrays"]:>8,} arrays ({100 * r["arrays_parted"] / max(1, r["arrays"]):.1f}%)')
    print('with most arrays: ' + ', '.join(f'{u["unit"] if len(u["unit"]) <= 24 else u["unit"][:13] + "…"} {u["arrays"]:,}' for u in out['parted_with_most_arrays']))


if __name__ == '__main__':
    main()
