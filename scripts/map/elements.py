#!/usr/bin/env python3
"""Where tandem arrays lie inside transposable elements: one line per kind of element.

  python3 scripts/map/elements.py WORK --sizes hs1.chrom.sizes.txt

RepeatMasker gives every piece of an interspersed element (SINE, LINE, LTR,
DNA transposon, SVA) its place in that element's own consensus. labels.py has
marked the arrays that lie inside one such piece. For every element name this
script counts the pieces there are in the genome, the pieces that hold an
array, and where along the element's consensus those arrays lie, as a profile
of 40 steps from the element's first base to its last.

This is the second layer of the map: it asks of each array what it is to the
elements around it. It does not place or group any array, and RepeatMasker's
reading of where an element starts and ends is taken as given, not checked.

Writes WORK/elements.json. Needs numpy.
"""
import argparse
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import labels as L  # noqa: E402
import tracks as T  # noqa: E402
from groups import read_layout  # noqa: E402

STEPS = 40
FEWEST = 20            # an element name is listed when at least this many arrays lie inside its pieces


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('--sizes', required=True, help='the assembly\'s chrom.sizes file')
    args = ap.parse_args()
    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    lab = dict(np.load(os.path.join(args.work, 'labels.npz')))
    g = json.load(open(os.path.join(args.work, 'groups.json')))
    family = read_layout(args.work)['family'].astype(np.int64)[a['unit']]
    chroms = [str(c) for c in a['chroms']]
    rm_names = [str(s) for s in lab['rm_names']]
    rm_classes = [str(s) for s in lab['rm_classes']]

    pieces = Counter()                  # pieces of each element name in the genome
    holding = defaultdict(set)          # pieces that hold at least one array
    length = defaultdict(list)          # the consensus length each piece implies
    cls = {}
    for c, chrom in enumerate(chroms):
        _, rows = T.get(args.work, 'rmsk', chrom)
        rows = [r for r in rows if L.interspersed(r[4])]
        cover = L.Cover(rows)
        at = {id(r): k for k, r in enumerate(rows)}
        for r in rows:
            pieces[r[3]] += 1
            cls[r[3]] = r[4]
            if len(length[r[3]]) < 2000:
                length[r[3]].append(int(r[6]) + int(r[7]))
        for i in np.flatnonzero((a['chrom'] == c) & (lab['el_rel'] == 1)):
            s, e = int(a['start'][i]) - 1, int(a['end'][i])
            for row, shared in cover.over(s, e):
                if 10 * shared >= 9 * (e - s):
                    holding[row[3]].add((c, at[id(row)]))
                    break

    inside = lab['el_rel'] == 1
    out = []
    for k in np.unique(lab['el_name'][inside]):
        mine = np.flatnonzero(inside & (lab['el_name'] == k))
        name = rm_names[k]
        if len(mine) < FEWEST:
            continue
        whole = np.maximum(1, lab['el_len'][mine]).astype(float)
        lo = np.clip(lab['el_from'][mine] / whole, 0, 1)
        hi = np.clip(lab['el_to'][mine] / whole, 0, 1)
        profile = np.zeros(STEPS, np.int64)
        for x, y in zip(np.floor(lo * STEPS).astype(int), np.ceil(hi * STEPS).astype(int)):
            profile[min(x, STEPS - 1):max(min(y, STEPS), min(x, STEPS - 1) + 1)] += 1
        peak = int(profile.argmax())
        fams = Counter(family[mine].tolist()).most_common(3)
        near = mine[np.argsort(np.abs(a['bp'][mine] - np.median(a['bp'][mine])), kind='stable')[0]]
        out.append({
            'name': name, 'k': int(k), 'class': cls.get(name, rm_classes[lab['el_class'][mine[0]]]),
            'kind': L.broad(cls.get(name, '')), 'length': int(np.median(length[name])) if length[name] else 0,
            'pieces': int(pieces[name]), 'pieces_with': len(holding[name]), 'arrays': int(len(mine)),
            'bp': int(a['bp'][mine].sum()), 'unit': float(np.median(a['period'][mine])), 'copies': float(np.median(a['copies'][mine])),
            'profile': profile.tolist(), 'peak': [round(peak / STEPS, 3), round((peak + 1) / STEPS, 3)],
            'at_peak': int(profile[peak]),
            'families': [[g['names'][f], int(n)] for f, n in fams],
            'example': f"{chroms[a['chrom'][near]]}:{int(a['start'][near]):,}-{int(a['end'][near]):,}",
        })
    out.sort(key=lambda r: -r['arrays'])
    by_class = []
    for rel, what in ((1, 'inside one piece'), (2, 'over two or more pieces of one class')):
        counts = Counter(rm_classes[k] for k in lab['el_class'][lab['el_rel'] == rel])
        by_class.append({'relation': what, 'classes': [[k, int(v)] for k, v in counts.most_common(12)]})
    summary = {'relation': {str(k): int((lab['el_rel'] == k).sum()) for k in range(4)}, 'names': len(out),
               'arrays_in_listed': int(sum(r['arrays'] for r in out)), 'steps': STEPS, 'fewest': FEWEST, 'by_class': by_class}
    with open(os.path.join(args.work, 'elements.json'), 'w') as handle:
        json.dump({'summary': summary, 'elements': out}, handle)
    print(json.dumps({k: v for k, v in summary.items() if k != 'by_class'}), file=sys.stderr)


if __name__ == '__main__':
    main()
