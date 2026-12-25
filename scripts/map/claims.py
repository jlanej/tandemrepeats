#!/usr/bin/env python3
"""Count, from the sequence and the tracks, what the hand-given family names on the map of repeats say.

  python3 scripts/map/claims.py WORK --sizes hs1.chrom.sizes.txt > claims.txt

names.tsv gives some families a name and a sentence. A sentence that says more
than the counts beside it is a claim, and each such claim is counted here by
code that the rest of the map does not use:

  Alu families     which parts of which Alu elements each array runs over, from RepeatMasker's own
                   coordinates within the element; and, where an Alu stops short beside a whole one,
                   whether the same Alu goes on from that base on the far side of the whole one
  zinc fingers     in how many units of the 84-base family a reading frame spells the cysteine and
                   histidine spacing of a C2H2 zinc finger, against other units of 84 bases and
                   against the family's own units with their bases shuffled; and which RefSeq genes
                   its arrays lie in
  chromosome ends  whether the array at each end of each chromosome is in the AACCCT family
  HSat1B on chrY   how long the arrays of the three families of long AT-rich units are, and how far it is
                   from one of them to the next: whether they are one part of a longer unit

A family is found by the name names.tsv gave it; a name that is not there is
skipped and said so. The counts are printed, and written to WORK/claims.json
(the sentences, and the numbers in them) for the page to show under each
family. Needs numpy.
"""
import argparse
import json
import os
import random
import re
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import labels as L  # noqa: E402
import tracks as T  # noqa: E402
from groups import read_layout, read_units  # noqa: E402

WHOLE = ['Alu: a whole element as the unit', 'Alu: a whole element as the unit, mostly AluY']
LEFT = ['Alu: the left half as the unit', 'Alu: the left half as the unit, mostly AluY']
RIGHT = ['Alu: the right half as the unit']
FINGERS = 'zinc fingers: 84-base unit in genes'
ENDS = 'AACCCT, the repeat of chromosome ends'
PART = ['HSat1B on chrY: long AT-rich units', 'HSat1B on chrY: long AT-rich units, second family', 'HSat1B on chrY: long AT-rich units, third family']
NEAR = 30                                           # bases, in the genome or in the element, that count as "directly" and "from where it stopped"
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
AMINO = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
C2H2 = re.compile(r'C.{2,4}C.{12}H.{3,5}H')        # two cysteines and two histidines, spaced as in a C2H2 zinc finger
FINGER_GENE = re.compile(r'^(ZNF|ZFP|ZSCAN|ZKSCAN|ZBTB|ZIK|ZIM|ZFX|ZFY|PRDM|ZXD)')


def part(row):
    """Which part of its element a RepeatMasker piece is, from where it starts and ends in the element."""
    lo, hi = int(row[5]), int(row[6])
    if hi - lo >= 230:
        return 'a whole Alu'
    if hi <= 190:
        return 'the left part of an Alu'
    if lo >= 90:
        return 'the right part of an Alu'
    return 'the middle of an Alu'


def finger(unit):
    """Does some reading frame, on either strand, go round the unit with no stop and spell the C2H2 spacing?"""
    if len(unit) % 3:
        return False
    for s in (unit, unit.translate(COMPLEMENT)[::-1]):
        d = s * 3
        for frame in range(3):
            protein = ''.join(AMINO[d[i:i + 3]] for i in range(frame, frame + 2 * len(s), 3))
            if '*' not in protein and C2H2.search(protein):
                return True
    return False


def pct(a, b):
    return f'{100 * a / b:.0f}%' if b else 'none'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('--sizes', required=True, help='the assembly\'s chrom.sizes file')
    args = ap.parse_args()
    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    lab = dict(np.load(os.path.join(args.work, 'labels.npz')))
    g = json.load(open(os.path.join(args.work, 'groups.json')))
    seqs = read_units(args.work)
    family_of_unit = read_layout(args.work)['family'].astype(np.int64)
    family = family_of_unit[a['unit']]
    by_name = {name: i for i, name in enumerate(g['names'])}
    chroms = [str(c) for c in a['chroms']]
    size = dict(T.chromosomes(args.sizes))
    tandem_reach = 2000                             # the longest unit tandem.py looks for unless told otherwise
    out = {}                                        # family name -> sentences for the page
    counts = {}                                     # family name -> the numbers in those sentences

    def note(name, line, **numbers):
        out.setdefault(name, []).append(line)
        counts.setdefault(name, {}).update({k: int(v) for k, v in numbers.items()})
        print('  ' + line)

    # ------------------------------------------------------------ Alu
    alu_names = [n for n in WHOLE + LEFT + RIGHT if n in by_name]
    for name in WHOLE + LEFT + RIGHT:
        if name not in by_name:
            print(f'no family is named {name!r}: skipped')
    wanted = {by_name[n]: n for n in alu_names}
    table = {n: Counter() for n in alu_names}
    total = Counter()
    goes_on = Counter()                             # the cut Alu is found again on the far side of the whole one
    stops = {n: Counter() for n in alu_names}       # where in the element the left part stops
    for c, chrom in enumerate(chroms):
        _, rows = T.get(args.work, 'rmsk', chrom)
        alu_rows = [r for r in rows if r[4] == 'SINE/Alu']
        alu = L.Cover(alu_rows)
        at = {id(r): k for k, r in enumerate(alu_rows)}
        here = np.flatnonzero((a['chrom'] == c) & np.isin(family, list(wanted)))
        for i in here:
            s, e = int(a['start'][i]) - 1, int(a['end'][i])
            name = wanted[int(family[i])]
            total[name] += 1
            hits = [row for row, shared in alu.over(s, e) if shared >= 30]
            if len(hits) != 2:
                table[name]['one Alu' if len(hits) == 1 else 'three Alus or more' if hits else 'no Alu'] += 1
                continue
            if hits[0][2] != hits[1][2]:
                table[name]['two Alus on opposite strands'] += 1
                continue
            forward = hits[0][2] == '+'
            first, second = hits if forward else hits[::-1]              # read along the element
            kind = part(first) + ', then ' + part(second)
            table[name][kind] += 1
            if kind == 'the left part of an Alu, then a whole Alu':
                # the piece just beyond the whole Alu, in the direction the elements read
                k = at[id(second)] + (1 if forward else -1)
                stop = int(first[6])
                stops[name][10 * (stop // 10)] += 1
                if 0 <= k < len(alu_rows):
                    beyond = alu_rows[k]
                    gap = int(beyond[0]) - int(second[1]) if forward else int(second[0]) - int(beyond[1])
                    if beyond[2] == first[2] and -NEAR <= gap <= NEAR and abs(int(beyond[5]) - stop - 1) <= NEAR:
                        goes_on[name] += 1
            elif kind == 'a whole Alu, then the right part of an Alu':
                k = at[id(first)] - (1 if forward else -1)                # the piece just before the whole Alu
                if 0 <= k < len(alu_rows):
                    before = alu_rows[k]
                    gap = int(first[0]) - int(before[1]) if forward else int(before[0]) - int(first[1])
                    if before[2] == second[2] and -NEAR <= gap <= NEAR and abs(int(second[5]) - int(before[6]) - 1) <= NEAR:
                        goes_on[name] += 1
    print('Alu families: the Alu elements that share 30 bases or more with each array, read along the element (RepeatMasker)')
    for name in alu_names:
        print(f'\n{name}: {total[name]:,} arrays')
        for what, count in table[name].most_common(5):
            print(f'    {count:>7,}  {100 * count / total[name]:5.1f}%  {what}')
        most, count = table[name].most_common(1)[0]
        note(name, f'Of its {total[name]:,} arrays, {count:,} ({pct(count, total[name])}) are {most} on the same strand, by RepeatMasker\'s coordinates within each element; '
                   f'{table[name]["three Alus or more"]:,} run over three Alu elements or more.',
             arrays=total[name], arranged=count, three_or_more=table[name]['three Alus or more'])
        counts[name]['arrangement'] = most
        if name in LEFT:
            cut = table[name]['the left part of an Alu, then a whole Alu']
            common = stops[name].most_common(1)[0]
            note(name, f'In {goes_on[name]:,} of those {cut:,} ({pct(goes_on[name], cut)}), the next Alu piece beyond the whole one, within {NEAR} bases of it and on the same strand, '
                       f'starts within {NEAR} positions of where the left part stopped: one Alu, with another landed inside it. '
                       f'The left part stops at positions {common[0]} to {common[0] + 9} of the element in {common[1]:,} of the {cut:,}.',
                 goes_on=goes_on[name], stops_from=common[0], stops_there=common[1])
        if name in RIGHT:
            cut = table[name]['a whole Alu, then the right part of an Alu']
            note(name, f'In {goes_on[name]:,} of those {cut:,} ({pct(goes_on[name], cut)}), the Alu piece just before the whole one, on the same strand, stops within {NEAR} positions '
                       f'of where the right part starts: the same Alu, seen from the other side of the one that landed in it.',
                 goes_on=goes_on[name])

    # ------------------------------------------------------------ zinc fingers
    print()
    if FINGERS in by_name:
        f = by_name[FINGERS]
        mine = np.flatnonzero(family_of_unit == f)
        per_unit = np.bincount(a['unit'], minlength=len(seqs))
        yes = np.array([finger(seqs[u]) for u in mine])
        other = [u for u in range(len(seqs)) if len(seqs[u]) == 84 and family_of_unit[u] != f]
        yes_other = sum(finger(seqs[u]) for u in other)
        rng = random.Random(20261225)
        shuffled = 0
        for u in mine:
            bases = list(seqs[u])
            rng.shuffle(bases)
            shuffled += finger(''.join(bases))
        print(f'{FINGERS}: {len(mine):,} units in {per_unit[mine].sum():,} arrays')
        note(FINGERS, f'In {yes.sum():,} of its {len(mine):,} units ({pct(yes.sum(), len(mine))}) a reading frame goes round the unit with no stop and spells two cysteines and two histidines '
                      f'spaced as in a C2H2 zinc finger (C, 2 to 4 residues, C, 12 residues, H, 3 to 5 residues, H). The same test passes for {yes_other:,} of the other {len(other):,} units of '
                      f'84 bases ({pct(yes_other, len(other))}), and for {shuffled:,} of the family\'s own units with their bases shuffled.',
             units=len(mine), units_spaced=yes.sum(), other_units=len(other), other_spaced=yes_other, shuffled_spaced=shuffled)
        arrays = np.flatnonzero(family == f)
        coding = arrays[lab['gene_part'][arrays] == 2]
        genes = Counter(str(lab['gene_names'][k]) for k in lab['gene'][coding])
        zinc = sum(1 for name in genes if FINGER_GENE.match(name))
        note(FINGERS, f'{len(coding):,} of its {len(arrays):,} arrays ({pct(len(coding), len(arrays))}) share bases with the coding sequence of a RefSeq curated gene: {len(genes):,} genes, '
                      f'of which {zinc:,} have a name that begins ZNF, ZFP, ZSCAN, ZKSCAN, ZBTB, ZIK, ZIM, ZFX, ZFY, ZXD or PRDM.',
             arrays=len(arrays), coding=len(coding), genes=len(genes), genes_named=zinc)
        # the textbook case: is the finger array of PRDM9 in this family?
        named = {str(n): k for k, n in enumerate(lab['gene_names'])}
        prdm9 = np.flatnonzero((lab['gene'] == named.get('PRDM9', -1)) & (lab['gene_part'] == 2) & (a['period'] == 84))
        for k in prdm9:
            where = f'{chroms[a["chrom"][k]]}:{int(a["start"][k]):,}-{int(a["end"][k]):,}'
            what = f'{int(a["period"][k])} bases × {float(a["copies"][k]):.1f} copies that are {float(a["identity"][k]):.1f}% alike'
            spaced = 'passes' if finger(seqs[a['unit'][k]]) else 'does not pass'
            if family[k] == f:
                note(FINGERS, f'The finger array of PRDM9 is one of them: {where}, {what}.', prdm9_here=1)
            else:
                # which units is its own unit linked to: any of this family?
                links = np.load(os.path.join(args.work, 'units.links.npz'))
                u = int(a['unit'][k])
                tied = links['alike'] >= g['summary']['linked']
                others = np.r_[links['v'][tied & (links['u'] == u)], links['u'][tied & (links['v'] == u)]]
                to_here = int((family_of_unit[others] == f).sum())
                units_there = int((family_of_unit == family[k]).sum()) if family[k] else 0
                home = (f'another, small family of {units_there:,} units ("{g["names"][family[k]]}")' if family[k] else 'no family')
                note(FINGERS, f'The family does not hold every zinc-finger array. The finger array of PRDM9 itself ({where}, {what}) shares bases with that gene\'s coding sequence, '
                              f'and its unit {spaced} the same test, but it is in {home}: of the {len(others):,} units its unit is linked to, {to_here:,} are in this family.',
                     prdm9_here=0, prdm9_family=int(family[k]), prdm9_links=len(others), prdm9_links_here=to_here)
        if not len(prdm9):
            print('  no array with an 84-base unit shares bases with the coding sequence of PRDM9')
    else:
        print(f'no family is named {FINGERS!r}: skipped')

    # ------------------------------------------------------------ chromosome ends
    print()
    if ENDS in by_name:
        f = by_name[ENDS]
        ends = inside = 0
        for c, chrom in enumerate(chroms):
            here = np.flatnonzero(a['chrom'] == c)
            first, last = here[np.argmin(a['start'][here])], here[np.argmax(a['end'][here])]
            for i, at_end in ((first, a['start'][first] <= 20), (last, a['end'][last] >= size[chrom] - 20)):
                ends += bool(at_end)
                inside += bool(at_end and family[i] == f)
        mine = family == f
        print(f'{ENDS}: {int(mine.sum()):,} arrays')
        note(ENDS, f'{ends} of the {2 * len(chroms)} chromosome ends have an array within 20 bases of the end, and {inside} of those arrays are in this family.',
             ends=2 * len(chroms), ends_with_array=ends, ends_in_family=inside)
    else:
        print(f'no family is named {ENDS!r}: skipped')

    # ------------------------------------------------------------ arrays that are one part of a longer unit
    print()
    together = [n for n in PART if n in by_name]
    for name in PART:
        if name not in by_name:
            print(f'no family is named {name!r}: skipped')
    if together:
        ids = [by_name[n] for n in together]
        steps = []
        for c in range(len(chroms)):
            here = np.flatnonzero((a['chrom'] == c) & np.isin(family, ids))
            steps += np.diff(np.sort(a['start'][here])).tolist()
        steps = np.array(steps)
        middle = int(np.median(steps))
        near = int(((steps >= 0.96 * middle) & (steps <= 1.04 * middle)).sum())
        twice = int(((steps >= 1.92 * middle) & (steps <= 2.08 * middle)).sum())
        print(f'{len(together)} families of long AT-rich units, taken together: {len(steps) + 1:,} arrays in the order of the genome')
        for name in together:
            mine = family == by_name[name]
            note(name, f'Its arrays are {int(np.median(a["bp"][mine])):,} bases long in the middle. Taking the arrays of the {len(together)} families of long AT-rich units together, in the order of the genome, '
                       f'the next array begins {middle:,} bases after this one in the middle: {near:,} of the {len(steps):,} steps ({pct(near, len(steps))}) are within 4% of that, and {twice:,} ({pct(twice, len(steps))}) '
                       f'within 4% of twice that. So an array is one part of a unit of about {middle:,} bases, longer than the {tandem_reach:,} that tandem.py looks for.',
                 length=int(np.median(a['bp'][mine])), step=middle, steps=len(steps), steps_near=near, steps_twice=twice)

    with open(os.path.join(args.work, 'claims.json'), 'w') as handle:
        json.dump({'said': out, 'counts': counts}, handle, indent=1)


if __name__ == '__main__':
    main()
