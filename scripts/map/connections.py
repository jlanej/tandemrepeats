#!/usr/bin/env python3
"""Connections: what the map puts together that the tracks keep apart, and what one name of a track holds that the map keeps apart.

  python3 scripts/map/connections.py WORK

Reads the map in WORK and writes WORK/connections.json. page.py lists what is
in it on the page, each line a click that colours its groups in every view.

Four kinds are counted. Each is a count of arrays, set beside what would be
counted anyway:

  genes   One family of units in the coding sequence of several genes. A
          family whose arrays overlap the coding sequence of three RefSeq
          genes or more. Beside it: how many of the family's arrays
          would do so at the rate of all other arrays with units as long; a
          family is listed when it has three times that many or more.
  quiet   One family on several chromosomes where no track has anything.
          Arrays with a unit of 40 bases or more, no RepeatMasker record over
          half of them, outside the centromere annotation, outside every
          segmental duplication, sharing no interspersed element and no
          coding sequence: four or more, on three chromosomes or more. Beside
          it: the same rate of all other arrays with units as long.
  away    A repeat known for one place, found in another: the unit of the
          chromosome ends more than 20,000 bases from an end, and the family
          of an annotated satellite outside the centromere annotation.
  names   One name of a track, several families of the map: a RepeatMasker
          name, or a kind of the centromere annotation, whose arrays lie in
          two or three families with next to no link between them (the links
          between two families are under 3 in 100 of the links inside the
          one that has fewer).

For the kind "quiet" the nearest records of RepeatMasker are read too: an
array that no track names often lies in a gap between two pieces of one
element, and its neighbours then say which.

Only families at least half of whose units are 20 bases long or more are looked
at, and for the kinds "quiet" and "names" 40 or more: below that a family says what its
units are made of and little more, and shuffled units get links of their own
(checks.py counts how many). For the kind "quiet" every array that is counted
has a unit of 40 bases or more itself.

A family is called by the short name it has on the map (the label of
names.tsv), or, where it has none, by the unit groups.py named it after, and
one unit of it is kept to be shown in full: its commonest unit, the first in
the list of units where several are in as many arrays. A name that groups.py made
from a unit is made from this one, so the unit shown under a heading is the
unit the heading names; that is checked here. With that unit goes how many of
the family's arrays have a unit as long as it, how many within two bases of
that, and how many a whole number of times as long. The unit lengths said of
some arrays are those of these very arrays: the shortest, the longest, and
the commonest with how many of them have it.

For the kind "genes" the genes are counted by the letters their names begin
with (ZNF, ZFP, ZSCAN), every gene is kept so that page.py can say which two
lines hold the same genes, and the commonest unit is read as codons round its
circle in all six frames: where one frame alone has no stop, that reading is
kept.

For every family that is listed, the tie itself is tested the way place.py
tests a placement: up to 40 of the family's units are read backwards (the
same strand from last base to first, which keeps every simple stretch and has
no relatives) and placed. If more than one in five of the backward readings
land in the family, its units are held together by what they are made of, and
a family of the kinds "genes" and "quiet" is then left out.

Needs numpy, and about 5 GB of memory for the table of word counts.
"""
import argparse
import json
import os
import re
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tracks as T  # noqa: E402
from features import canonical  # noqa: E402
from groups import read_layout, read_units, short  # noqa: E402

SHORTEST = 20          # a family is looked at when the median length of its units is this or more
LONGER = 40            # and for the kinds "quiet" and "names", this or more; an array of the kind "quiet" is counted when its own unit is this long or more
BESIDE = 400           # bases on either side of an array in which the records of RepeatMasker are read
ENRICHED = 3           # a family of the kind "genes" has this many times the arrays in coding sequence that the rate of other arrays gives
APART = 0.03           # two families are apart when the links between them are under this share of the links inside the one that has fewer
CLASSES = ((20, 39), (40, 99), (100, 199), (200, 100000))      # unit lengths that are set beside each other
GENES = 3              # genes whose coding sequence a family's arrays must overlap
QUIET = (4, 3)         # arrays with nothing in any track, and chromosomes they must lie on
BACK = 40              # units of a family that are read backwards
HOME = 0.2             # a family of the kinds "genes" and "quiet" is left out when more than this share of them land in it
NEAR_END = 20_000      # bases from a chromosome end
FAR_CEN = 5_000_000    # bases from the centromere's largest alpha satellite array
PART = (30, 0.1, 1_000_000)        # a family is one part of a name with this many of its arrays and this share, or this many bases
LISTED = 12            # of each kind
NEAR = 2               # bases: a unit this near in length to the unit shown is "within two bases" of it
READ_UP_TO = 300       # bases: a longer unit is not read as codons
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
AMINO = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
C2H2 = re.compile(r'C.{2,4}C.{12}H.{3,5}H')        # two cysteines and two histidines, spaced as in a C2H2 zinc finger
LINK = 'TGEKP'         # what joins one C2H2 finger to the next in most zinc-finger genes


def read_rmsk(path):
    """The records of the RepeatMasker track of one chromosome, as tracks.py wrote them: (start, end, name), starts counted from 0."""
    import gzip
    rows = []
    with gzip.open(path, 'rt') as handle:
        head = handle.readline().rstrip('\n').split('\t')
        s, e, name = head.index('start'), head.index('end'), head.index('name')
        for line in handle:
            f = line.rstrip('\n').split('\t')
            rows.append((int(f[s]), int(f[e]), f[name]))
    return rows


def stem(names):
    """What most gene names of a list begin with, three letters or more: 'ZNF' for ZNF133, ZNF169, ..., or ''."""
    real = [g for g in names if not g.startswith('LOC')]
    if len(real) < 2:
        return ''
    for size in range(min(len(g) for g in real), 2, -1):
        start, count = Counter(g[:size] for g in real).most_common(1)[0]
        if count >= 0.6 * len(real) and not start[-1].isdigit():
            return start.rstrip('-')
    return ''


def letters(name):
    """The letters a gene's name begins with, up to its first digit or hyphen: 'ZSCAN' for ZSCAN5A, 'KRTAP' for KRTAP10-4."""
    return re.match(r'[A-Za-z]*', name).group(0)


def codons(unit):
    """A unit read as codons round its circle, in the three frames of each strand: [(strand, frame, amino acids)], a stop as *.

    Nothing for a unit whose length is not a whole number of codons, or that is longer than READ_UP_TO."""
    if len(unit) % 3 or len(unit) > READ_UP_TO:
        return []
    out = []
    for strand, s in (('as written', unit), ('other', unit.translate(COMPLEMENT)[::-1])):
        twice = s + s
        out += [(strand, frame, ''.join(AMINO[twice[i:i + 3]] for i in range(frame, frame + len(s), 3))) for frame in range(3)]
    return out


def reading(unit):
    """The one way of six to read a unit as codons that meets no stop, if there is exactly one; else None."""
    open_ = [r for r in codons(unit) if '*' not in r[2]]
    if len(open_) != 1:
        return None
    strand, frame, protein = open_[0]
    return {'strand': strand, 'frame': frame, 'amino_acids': protein, 'frames_read': 6,
            'c2h2': bool(C2H2.search(protein + protein)), 'link': LINK if LINK in protein + protein else ''}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('--no-backwards', action='store_true', help='leave the backward readings out (quick, for trying the counts)')
    args = ap.parse_args()
    work = args.work

    a = dict(np.load(os.path.join(work, 'arrays.npz')))
    lab = dict(np.load(os.path.join(work, 'labels.npz')))
    units = read_units(work)
    family = read_layout(work)['family'].astype(np.int64)
    g = json.load(open(os.path.join(work, 'groups.json')))
    names, labels = g['names'], g['labels']           # a family's full name, and the short one it has on the map ('' where it has none)
    chroms = [str(c) for c in a['chroms']]
    unit, chrom, start, end, bp, period = a['unit'], a['chrom'].astype(np.int64), a['start'], a['end'], a['bp'], a['period']
    fam = family[unit]
    n_fam = len(names)
    ulen = np.array([len(u) for u in units])
    cen_kinds = [str(v) for v in lab['censat_kinds']]
    rm_names = [str(v) for v in lab['rm_names']]
    rm_classes = [str(v) for v in lab['rm_classes']]
    gene_names = [str(v) for v in lab['gene_names']]
    none = cen_kinds.index('none')
    covered = lab['rm_any'] >= 0.5
    coding = lab['gene_part'] == 2
    quiet = ~covered & (lab['censat'] == none) & (lab['sd'] == 0) & (lab['el_rel'] == 0) & ~coding
    counted = quiet & (period >= LONGER)      # of the arrays for which no track has anything, those that the kind "quiet" counts
    by_family = np.argsort(fam, kind='stable')
    first = np.searchsorted(fam[by_family], np.arange(n_fam + 1))
    of = lambda f: by_family[first[f]:first[f + 1]]      # noqa: E731
    units_of = [[] for _ in range(n_fam)]
    for u, f in enumerate(family.tolist()):
        units_of[f].append(u)
    middle = np.array([float(np.median(ulen[us])) if us else 0.0 for us in units_of])
    looked_at = [f for f in range(1, n_fam) if middle[f] >= SHORTEST]
    klass = np.full(len(unit), -1)
    for k, (lo, hi) in enumerate(CLASSES):
        klass[(period >= lo) & (period <= hi)] = k
    arrays_of_unit = np.bincount(unit, minlength=len(units))
    like = ' and its like'                    # how groups.py ends a name that it made from a unit

    def top(f):
        """The unit of a family that is shown in full: its commonest, the first in the list of units among equals, which is the one groups.py names a family after."""
        us = units_of[f]
        u = max(us, key=lambda u: arrays_of_unit[u])
        if names[f].endswith(like) and names[f] != short(units[u]) + like:
            raise SystemExit(f'family {f} is called "{names[f]}", and its commonest unit is {short(units[u])}: the unit shown would not be the one the name is made from')
        k = int(arrays_of_unit[u])
        return {'top_unit': units[u], 'top_unit_arrays': k, 'top_unit_tied': sum(1 for v in us if arrays_of_unit[v] == k) > 1,
                'family_arrays': int(first[f + 1] - first[f]), 'family_units': len(us), 'family_label': labels[f], 'as_long': as_long(of(f), len(units[u]))}

    def as_long(idx, length):
        """Of some arrays, how many have a unit of this length, how many within NEAR bases of it, how many a whole number of times it (give or take NEAR), and the rest."""
        per = period[idx].astype(np.int64)
        near = np.abs(per - length) <= NEAR
        times, taken = [], near.copy()
        if length > 2 * NEAR:                         # a shorter unit has no multiples to speak of: every length is near one
            for m in range(2, int((per.max() + NEAR) // length) + 1):
                here = (np.abs(per - m * length) <= NEAR) & ~taken
                if here.any():
                    times.append([m, int(here.sum())])
                    taken |= here
        span = lambda v: {'arrays': len(v), 'least': int(v.min()), 'most': int(v.max())} if len(v) else {'arrays': 0}       # noqa: E731
        return {'length': length, 'arrays': len(per), 'exactly': int((per == length).sum()), 'within': NEAR, 'near': int(near.sum()), 'times': times,
                'unlike': span(per[per != length]),       # the arrays with a unit of another length
                'others': span(per[~near]),               # those more than NEAR bases off
                'rest': span(per[~taken])}                # and of those, the ones that are not a whole number of times as long

    def brief(f):
        """A family's name for a heading and a sentence: the short name it has on the map, or, for a family named after a unit, that unit and its length."""
        return labels[f] or (names[f][:-len(like)] if names[f].endswith(like) else names[f])

    def lengths(idx):
        """The unit lengths of some arrays: the shortest, the longest, and the commonest (the shorter of two that are as common) with how many of the arrays have it."""
        v, c = np.unique(period[idx], return_counts=True)
        k = int(np.argmax(c))
        return {'least': int(v[0]), 'most': int(v[-1]), 'commonest': int(v[k]), 'commonest_arrays': int(c[k])}

    def spread(listed, most):
        """A few of a sorted list, taken evenly from its first to its last."""
        if len(listed) <= most:
            return list(listed)
        return [listed[round(j * (len(listed) - 1) / (most - 1))] for j in range(most)]

    def beside(mine, flag):
        """How many of these arrays would carry the flag at the rate of all other arrays with units as long."""
        rest = np.ones(len(unit), bool)
        rest[mine] = False
        expected = 0.0
        for k in range(len(CLASSES)):
            others = rest & (klass == k)
            here = int((klass[mine] == k).sum())
            if here and others.sum():
                expected += here * float(flag[others].sum()) / float(others.sum())
        return round(expected, 2)

    def where(i):
        return f'{chroms[chrom[i]]}:{int(start[i]):,}-{int(end[i]):,}'

    def shown(idx, most=3):
        return [{'where': where(i), 'unit': units[unit[i]] if ulen[unit[i]] <= 90 else units[unit[i]][:90] + '…', 'unit_length': int(ulen[unit[i]]),
                 'copies': round(float(a['copies'][i]), 1)} for i in sorted(idx, key=lambda i: -int(bp[i]))[:most]]

    def has(idx):
        """What the tracks have at some arrays, in a few words: the commonest RepeatMasker name and the commonest element they lie inside."""
        if not len(idx):
            return {}
        rm = Counter(rm_names[lab['rm_name'][i]] if covered[i] else 'nothing' for i in idx).most_common(3)
        inside = Counter(rm_names[lab['el_name'][i]] for i in idx if lab['el_rel'][i] == 1).most_common(2)
        return {'repeatmasker': [[k, v] for k, v in rm], 'inside_one_piece_of': [[k, v] for k, v in inside],
                'in_a_segmental_duplication': int((lab['sd'][idx] > 0).sum())}

    records = {}

    def neighbours(idx):
        """The names RepeatMasker has within BESIDE bases of these arrays: for each of the commonest, how many of the arrays have it there."""
        seen = Counter()
        for i in idx:
            c = chroms[chrom[i]]
            if c not in records:
                rows = read_rmsk(T.track_path(work, 'rmsk', c))
                records[c] = (np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), [r[2] for r in rows])
            starts, ends, called = records[c]
            lo, hi = int(start[i]) - BESIDE, int(end[i]) + BESIDE
            near = np.flatnonzero((starts < hi) & (ends > lo))
            seen.update({called[k] for k in near})
        return {'bases': BESIDE, 'arrays': len(idx), 'names': [[k, v] for k, v in sorted(seen.items(), key=lambda kv: (-kv[1], kv[0]))[:3]]}      # equals by name: the same on every run

    out = []

    # ------------------------------------------------------------ genes: one family, the coding sequence of several genes
    rows = []
    for f in looked_at:
        mine = of(f)
        cds = mine[coding[mine]]
        genes = sorted(set(gene_names[lab['gene'][i]] for i in cds))
        if len(genes) < GENES or len(cds) < ENRICHED * beside(mine, coding):
            continue
        rows.append((len(genes), f, mine, cds, genes))
    rows.sort(key=lambda r: (-r[0], r[1]))
    found = {'genes': len(rows)}
    for n_genes, f, mine, cds, genes in rows:
        begin = stem(genes)
        real = [x for x in genes if not x.startswith('LOC')] or genes
        named = [x for x in real if begin and x.startswith(begin)]              # the genes whose names begin as most do
        others = [x for x in genes if x not in set(named)]                      # the rest, by the letters their names begin with
        begins = Counter(letters(x) for x in others if not x.startswith('LOC'))
        shown_unit = top(f)
        out.append({
            'kind': 'genes', 'family': f, 'family_name': names[f], 'unit_lengths': lengths(mine), **shown_unit,
            'stem_genes': len(named), 'stem_examples': spread(named, 3),
            'other_stems': sorted(([k, v] for k, v in begins.items() if v > 1), key=lambda kv: (-kv[1], kv[0])),
            'other_genes': [x for x in others if x.startswith('LOC') or begins[letters(x)] == 1],
            'gene_list': genes, 'codons': reading(shown_unit['top_unit']),
            'title': (labels[f] or begin or ', '.join(real[:2]) + ' and others') + f': {n_genes} genes, {len(shown_unit["top_unit"]):,}-base unit',
            'arrays': len(mine), 'count': len(cds), 'genes': n_genes, 'gene_names': spread(real, 4), 'stem': begin,
            'chromosomes': len(set(chrom[cds].tolist())), 'in_a_segmental_duplication': int((lab['sd'][cds] > 0).sum()),
            'beside': {'expected': beside(mine, coding), 'of': len(mine)},
            'parts': [{'name': f'in the coding sequence of {n_genes} genes', 'arrays': len(cds), 'test': [['fam', 'eq', f], ['gpart', 'eq', 2]]},
                      {'name': 'the other arrays of the family', 'arrays': len(mine) - len(cds), 'test': [['fam', 'eq', f], ['gpart', 'ne', 2]]}],
            'examples': shown(cds)})

    # ------------------------------------------------------------ quiet: one family, several chromosomes, nothing in any track
    rows = []
    for f in looked_at:
        if middle[f] < LONGER:
            continue
        mine = of(f)
        q = mine[counted[mine]]
        k = len(set(chrom[q].tolist()))
        if len(q) >= QUIET[0] and k >= QUIET[1]:
            rows.append((len(q) >= 0.5 * len(mine), k, len(q), f, mine, q))
    rows.sort(key=lambda r: (-r[1], -r[2], r[3]))
    found['quiet'] = len(rows)
    for whole, k, n_q, f, mine, q in rows:
        rest = mine[~counted[mine]]
        out.append({
            'kind': 'quiet', 'family': f, 'family_name': names[f], 'unit_lengths': lengths(q), **top(f),
            'title': f'{brief(f)}: {n_q} arrays in no track',
            'arrays': len(mine), 'count': n_q, 'chromosomes': k, 'in_a_gene_outside_coding': int((lab['gene_part'][q] == 1).sum()),
            'the_rest': has(rest), 'neighbours': neighbours(q), 'beside': {'expected': beside(mine, counted), 'of': len(mine)},
            'parts': [{'name': 'no track has anything there', 'arrays': n_q, 'test': [['fam', 'eq', f], ['quiet', 'eq', 1]]},
                      {'name': 'the other arrays of the family', 'arrays': len(mine) - n_q, 'test': [['fam', 'eq', f], ['quiet', 'eq', 0]]}],
            'examples': shown(q)})

    # ------------------------------------------------------------ away: a repeat known for one place, found in another
    tel = units.index('AACCCT')
    mine = np.flatnonzero(unit == tel)
    near = lab['end_dist'][mine] < NEAR_END
    six = np.flatnonzero((period == 6) & (unit != tel))
    far = mine[~near]
    out.append({
        'kind': 'away', 'what': 'ends', 'unit': tel, 'top_unit': 'AACCCT', 'top_unit_arrays': len(mine), 'family': int(family[tel]), 'family_name': names[family[tel]],
        'family_label': labels[family[tel]],
        'title': f'AACCCT, the repeat of chromosome ends: {len(far)} arrays elsewhere',
        'arrays': len(mine), 'count': len(far), 'near': int(near.sum()), 'over_1_mb': int((lab['end_dist'][mine] >= 1_000_000).sum()),
        'chromosomes': len(set(chrom[far].tolist())), 'in_a_segmental_duplication': int((lab['sd'][far] > 0).sum()),
        'beside': {'other_six_base_arrays': len(six), 'near': int((lab['end_dist'][six] < NEAR_END).sum())},
        'parts': [{'name': f'within {NEAR_END:,} bases of a chromosome end', 'arrays': int(near.sum()), 'test': [['unit', 'eq', tel], ['end', 'lt', NEAR_END]]},
                  {'name': 'further in', 'arrays': len(far), 'test': [['unit', 'eq', tel], ['end', 'ge', NEAR_END]]}],
        'examples': shown(far)})
    by_bases = {}
    for k, kind in enumerate(cen_kinds):
        if kind in ('none', 'ct', 'censat', 'rDNA'):
            continue
        inside = np.flatnonzero(lab['censat'] == k)
        held = np.bincount(fam[inside], weights=bp[inside], minlength=n_fam)
        f = int(np.argmax(held[1:])) + 1
        if held[f] >= 0.5 * held.sum():
            by_bases.setdefault(f, []).append(kind)
    rows = []
    for f, kinds in by_bases.items():
        mine = of(f)
        outside = mine[lab['censat'][mine] == none]
        if len(outside) >= 5:
            rows.append((len(outside), f, kinds, mine, outside))
    rows.sort(key=lambda r: (-r[0], r[1]))
    found['away'] = 1 + len(rows)
    for n_out, f, kinds, mine, outside in rows:
        out.append({
            'kind': 'away', 'what': 'satellite', 'family': f, 'family_name': names[f], 'unit_lengths': lengths(outside), **top(f),
            'censat_kinds': kinds, 'title': f'{brief(f)}: {n_out:,} arrays outside the centromere annotation',
            'arrays': len(mine), 'count': n_out, 'chromosomes': len(set(chrom[outside].tolist())), 'far_from_the_centromere': int((lab['cen_dist'][outside] > FAR_CEN).sum()),
            'bp_outside': int(bp[outside].sum()), 'the_outside': has(outside),
            'parts': [{'name': 'inside the centromere annotation', 'arrays': len(mine) - n_out, 'test': [['fam', 'eq', f], ['cen', 'ne', none]]},
                      {'name': 'outside it', 'arrays': n_out, 'test': [['fam', 'eq', f], ['cen', 'eq', none]]}],
            'examples': shown(outside)})

    # ------------------------------------------------------------ names: one name of a track, several families of the map
    uv = np.fromfile(os.path.join(work, 'units.links.uv.i32'), np.int32).reshape(-1, 2)
    alike = np.fromfile(os.path.join(work, 'units.links.alike.f32'), np.float32)
    uv = uv[alike >= g['summary']['linked']]
    fu, fv = family[uv[:, 0]], family[uv[:, 1]]
    between = Counter(zip(np.minimum(fu, fv).tolist(), np.maximum(fu, fv).tolist()))

    def split(idx):
        """The families that are each a part of these arrays, if there are two or three with no link between any two of them."""
        count = np.bincount(fam[idx], minlength=n_fam)
        held = np.bincount(fam[idx], weights=bp[idx], minlength=n_fam)
        parts = [f for f in np.argsort(-count).tolist() if f and ((count[f] >= PART[0] and count[f] >= PART[1] * len(idx)) or held[f] >= PART[2])]
        if not 2 <= len(parts) <= 3 or any(middle[f] < LONGER for f in parts):       # every family that is a part has to be one of longer units
            return None
        pairs = [(x, y) for i, x in enumerate(parts) for y in parts[i + 1:]]
        if any(between.get((min(x, y), max(x, y)), 0) >= APART * min(between.get((x, x), 0), between.get((y, y), 0)) for x, y in pairs):
            return None
        return [(f, int(count[f]), int(held[f])) for f in parts]

    rows = []
    simple = {k for k, c in enumerate(rm_classes) if c in ('Simple_repeat', 'Low_complexity', '')}
    named = np.flatnonzero(covered & ~np.isin(lab['rm_class'], list(simple)))
    by_name = {}
    for i in named.tolist():
        by_name.setdefault(int(lab['rm_name'][i]), []).append(i)
    for name, idx in by_name.items():
        idx = np.array(idx)
        parts = split(idx)
        if parts:
            rows.append((parts[1][1], 'rmn', name, rm_names[name], rm_classes[lab['rm_class'][idx[0]]], idx, parts))
    for k, kind in enumerate(cen_kinds):
        if kind in ('none', 'ct', 'censat', 'rDNA'):
            continue
        idx = np.flatnonzero(lab['censat'] == k)
        parts = split(idx)
        if parts:
            rows.append((parts[1][1], 'cen', k, kind, 'centromere satellite annotation', idx, parts))
    rows.sort(key=lambda r: (-r[0], r[3]))
    seen, kept = {}, []
    for r in rows:                                    # names that split into the very same families are one line: the name with most arrays, and the others counted
        key = tuple(sorted(p[0] for p in r[6]))
        if key in seen:
            seen[key]['also'].append(r[3])
            continue
        seen[key] = {'also': []}
        kept.append((r, seen[key]))
    found['names'] = len(kept)
    for (second, column, code, name, klass_said, idx, parts), more in kept:
        within = [between.get((f, f), 0) for f, _, _ in parts]
        out.append({
            'kind': 'names', 'track': 'RepeatMasker' if column == 'rmn' else 'centromere satellite annotation', 'name': name, 'class': klass_said, 'also': more['also'],
            'title': f'{name}: {len(parts)} families',
            'arrays': len(idx), 'count': second, 'families': [{'family': f, 'family_name': names[f], 'arrays': n, 'bp': b, 'unit_lengths': lengths(idx[fam[idx] == f]),
                                                             'links_within': w, **top(f)}
                                                            for (f, n, b), w in zip(parts, within)],
            'links_between': [[x[0], y[0], between.get((min(x[0], y[0]), max(x[0], y[0])), 0)] for i, x in enumerate(parts) for y in parts[i + 1:]],
            'parts': [{'name': brief(f), 'arrays': n, 'test': [[column, 'eq', code], ['fam', 'eq', f]]} for f, n, _ in parts],
            'examples': [shown(idx[fam[idx] == f], 1)[0] for f, _, _ in parts]})

    # ------------------------------------------------------------ the tie itself: units read backwards
    tested = sorted({c['family'] for c in out if c['kind'] != 'names'} | {p['family'] for c in out if c['kind'] == 'names' for p in c['families']})
    back = {}
    if not args.no_backwards:
        from place import Map
        m = Map(work, say=lambda text: print(text, file=sys.stderr))
        asked, owner = [], []
        for f in tested:
            mine = sorted(units_of[f], key=lambda u: (-int(arrays_of_unit[u]), u))[:BACK]
            back[f] = {'units': len(mine), 'again': 0, 'placed': 0, 'home': 0}
            for u in mine:
                turned = canonical(units[u][::-1])
                if turned == units[u]:
                    back[f]['again'] += 1
                    continue
                asked.append(turned)
                owner.append(f)
        print(f'{len(asked):,} units of {len(tested)} families read backwards', file=sys.stderr)
        for f, r in zip(owner, m.place(asked)):
            back[f]['placed'] += r['how'] != 'none'
            back[f]['home'] += r['how'] != 'none' and r['family'] == f
        if m.pool is not None:
            m.pool.close()
    listed, dropped = [], Counter()
    counts = Counter()
    for c in out:
        if c['kind'] == 'names':
            for p in c['families']:
                p['backwards'] = back.get(p['family'])
        else:
            c['backwards'] = back.get(c['family'])
            b = c['backwards']
            if c['kind'] in ('genes', 'quiet') and b and b['home'] > HOME * max(1, b['units'] - b['again']):
                dropped[c['kind']] += 1
                continue
        if counts[c['kind']] < LISTED:
            counts[c['kind']] += 1
            listed.append(c)
    for kind in ('genes', 'quiet'):
        found[kind + '_left_out_by_the_backward_reading'] = dropped[kind]
        found[kind] -= dropped[kind]
    result = {'shortest': SHORTEST, 'longer': LONGER, 'beside_bases': BESIDE, 'enriched': ENRICHED, 'apart': APART, 'classes': [list(c) for c in CLASSES], 'as_long_within': NEAR, 'genes_at_least': GENES, 'quiet_at_least': list(QUIET), 'backwards_units': BACK, 'home': HOME,
              'near_end': NEAR_END, 'far_cen': FAR_CEN, 'part': list(PART), 'listed': LISTED, 'families_looked_at': len(looked_at), 'units': len(units),
              'backwards_done': not args.no_backwards, 'found': found, 'quiet_arrays': int(quiet.sum()), 'quiet_arrays_longer': int(counted.sum()),
              'arrays_longer': int((period >= LONGER).sum()),
              'coding_arrays': int(coding.sum()), 'connections': listed}
    with open(os.path.join(work, 'connections.json'), 'w') as handle:
        json.dump(result, handle, indent=1)
    for c in listed:
        b = c.get('backwards')
        print(f'{c["kind"]:6} {c["title"]} | arrays {c["arrays"]:,} count {c["count"]:,}'
              + (f' | beside {c["beside"]}' if 'beside' in c else '') + (f' | backwards {b["home"]}/{b["units"] - b["again"]} home, {b["placed"]} placed' if b else ''))
    print(json.dumps(found))


if __name__ == '__main__':
    main()
