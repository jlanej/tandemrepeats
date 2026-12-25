#!/usr/bin/env python3
"""Say what each family on the map of repeats is: counts, what sets it apart, and real arrays drawn base by base.

  python3 scripts/map/groups.py WORK GENOME.fa [--names scripts/map/names.tsv]

Reads what features.py, links.py, layout.R and labels.py wrote to WORK, and
GENOME.fa (with its samtools index) for the sequence of the arrays it draws.
Writes WORK/groups.json.

A family comes from layout.R: units that are at least 0.8 alike are linked,
and a family is a community of the graph of links. Nothing here changes that.
What this script adds is a description, for every family that is among the
largest by arrays or by bases, or that names.tsv names:

  counts       arrays, bases (each base counted once, however many of the family's arrays hold
               it), distinct units, unit lengths, copies, identity, bounds
  tracks       what RepeatMasker, the centromere satellite annotation, Tandem Repeats Finder, the
               segmental duplications of SEDEF and the RefSeq genes have at those arrays
  a check      two units drawn at random from the family, aligned: how alike are they,
               against one of its units and one from another family
  kin          the other families that some of its units are linked to
  examples     three arrays read out of the genome, their copies laid under the unit

A family's name is a label for people. names.tsv gives one to the family that
holds the unit in its first column; the rest are named by their commonest unit.
Where a name or its sentence spells a unit, the script says so if that unit
is not in the family it is said of.
"""
import argparse
import json
import os
import random
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402
import draw  # noqa: E402
from features import canonical  # noqa: E402

DRAWN = 3          # arrays drawn for a family
ROWS = 6           # lines drawn of each
WIDE = 60          # a unit shorter than this is written to a line as many times as fit in this many bases
PAIRS = 150        # pairs aligned to check a family
RELATION = ['no interspersed element', 'inside one piece of an element', 'over two or more pieces of one class of element',
            'over elements of different classes or strands']


def read_units(work):
    seqs = []
    with open(os.path.join(work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            seqs.append(line.rstrip('\n').rsplit('\t', 1)[1])
    return seqs


def read_layout(work):
    with open(os.path.join(work, 'units.layout.tsv')) as handle:
        head = handle.readline().rstrip('\n').split('\t')
    table = np.loadtxt(os.path.join(work, 'units.layout.tsv'), skiprows=1, delimiter='\t')
    return {name: table[:, i] for i, name in enumerate(head)}


def read_names(path, seqs):
    """Family names given by hand: (unit, name, short label, a sentence)."""
    index = {s: i for i, s in enumerate(seqs)}
    out = []
    if not path:
        return out
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):
                continue
            unit, name, label, about = (line.rstrip('\n').split('\t') + ['', '', ''])[:4]
            if unit == 'unit':
                continue
            u = index.get(canonical(unit.upper()))
            if u is None:
                print(f'names: no array has the unit {unit[:40]}; the name {name!r} is not used', file=sys.stderr)
                continue
            out.append((u, name, label or name, about))
    return out


def once_by(chrom, start, end, group, n_groups):
    """Bases that the arrays of each group cover, every base counted once within its group."""
    out = np.zeros(n_groups)
    for c in np.unique(chrom):
        mine = np.flatnonzero(chrom == c)
        mine = mine[np.lexsort((start[mine], group[mine]))]
        g, s, e = group[mine], start[mine] - 1, end[mine]
        first = np.r_[True, g[1:] != g[:-1]]
        lift = (np.cumsum(first) - 1).astype(np.int64) << 40            # keeps the running maximum inside each group
        reach = np.maximum.accumulate(e + lift)
        before = np.zeros(len(g), np.int64)
        before[1:] = np.where(first[1:], 0, reach[:-1] - lift[1:])
        out += np.bincount(g, weights=np.maximum(0, e - np.maximum(s, before)), minlength=n_groups)
    return out


def short(unit, most=16):
    return unit if len(unit) <= most else f'{unit[:most - 3]}… ({len(unit)} bases)'


def quantiles(values, at=(10, 50, 90)):
    return [float(v) for v in np.percentile(values, at)]


def shares(codes, names, weights=None, top=4, floor=0.01):
    c = np.bincount(codes, weights=weights, minlength=len(names))
    total = c.sum()
    order = np.argsort(-c)[:top]
    return [[str(names[i]), round(float(c[i] / total), 4)] for i in order if total and c[i] / total >= floor]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('genome', help='the assembly as FASTA, with a .fai index beside it')
    ap.add_argument('--names', help='tab-separated: a unit, the name of the family that holds it, a short label, a sentence')
    ap.add_argument('--by-arrays', type=int, default=50, help='describe this many families with most arrays (default 50)')
    ap.add_argument('--by-bases', type=int, default=30, help='and this many with most bases (default 30)')
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    lab = dict(np.load(os.path.join(args.work, 'labels.npz')))
    seqs = read_units(args.work)
    lay = read_layout(args.work)
    info = json.load(open(os.path.join(args.work, 'units.layout.json')))
    genome = draw.Genome(args.genome)
    chroms = [str(c) for c in a['chroms']]
    unit = a['unit']
    fam_unit = lay['family'].astype(np.int64)
    fam = fam_unit[unit]
    n_fam = int(fam_unit.max()) + 1
    bp = a['bp']
    n_arrays = np.bincount(fam, minlength=n_fam)
    n_bp = once_by(a['chrom'], a['start'], a['end'], fam, n_fam)
    n_units = np.bincount(fam_unit, minlength=n_fam)
    unit_arrays = np.bincount(unit, minlength=len(seqs))
    unit_bp = np.bincount(unit, weights=bp, minlength=len(seqs))

    kinds = [str(s) for s in lab['rm_broad_names']]
    broad_kind = np.where(lab['rm_any'] >= 0.5, lab['rm_broad_of_class'][lab['rm_class']], kinds.index('none'))
    rm_names = [str(s) or 'none' for s in lab['rm_names']]
    rm_name = np.where(lab['rm_any'] >= 0.5, lab['rm_name'], 0)
    cen_names = [str(s) for s in lab['censat_kinds']]
    gene_names = [str(s) for s in lab['gene_names']]
    trf = np.where(lab['trf_period'] == 0, 0, np.where(lab['trf_period'] == a['period'], 2, 1))

    # ------------------------------------------------------------ names
    given = {}
    for u, name, label, about in read_names(args.names, seqs):
        f = int(fam_unit[u])
        if f == 0:
            print(f'names: the unit of {name!r} is in no family; the name is not used', file=sys.stderr)
        elif f in given:
            print(f'names: {given[f][0]!r} and {name!r} are one family; the first name is used', file=sys.stderr)
        else:
            given[f] = (name, label, about)
    top_unit = np.zeros(n_fam, np.int64)                 # each family's commonest unit
    seen = np.zeros(n_fam, bool)
    for u in np.lexsort((np.arange(len(seqs)), -unit_arrays)):
        f = fam_unit[u]
        if not seen[f]:
            seen[f] = True
            top_unit[f] = u
    # a name or its sentence that spells a unit is checked: is that unit in the family it is said of?
    spelled = re.compile(r'(?<![A-Za-z0-9-])[ACGT]{2,}(?![A-Za-z0-9]|-rich|-and-)')
    where = {s: i for i, s in enumerate(seqs)}
    for f, (name, _, about) in given.items():
        for text, part in ((name, 'name'), (about, 'sentence')):
            for token in sorted(set(spelled.findall(text))):
                u = where.get(canonical(token))
                if u is None:
                    print(f'names: {token} is in the {part} of {name!r}, and no array has that unit', file=sys.stderr)
                elif fam_unit[u] != f:
                    home = given[int(fam_unit[u])][0] if int(fam_unit[u]) in given else f'family {int(fam_unit[u])}'
                    print(f'names: {token} is in the {part} of {name!r}, and is a unit of {home!r}', file=sys.stderr)
    names = [f'in no family: no unit {info["linked"]} alike among its {info["candidates"]} nearest']
    labels = ['']
    for f in range(1, n_fam):
        names.append(given[f][0] if f in given else short(seqs[top_unit[f]]) + ' and its like')
        labels.append(given[f][1] if f in given else '')
    say(f'{n_fam - 1:,} families, {len(given)} named by hand')

    # ------------------------------------------------------------ links inside and between families
    links = np.load(os.path.join(args.work, 'units.links.npz'))
    keep = links['alike'] >= info['linked']
    fu, fv = fam_unit[links['u'][keep]], fam_unit[links['v'][keep]]
    inside_links = np.bincount(fu[fu == fv], minlength=n_fam)
    kin = {}
    lo, hi = np.minimum(fu, fv)[fu != fv], np.maximum(fu, fv)[fu != fv]
    pair, count = np.unique(lo * n_fam + hi, return_counts=True)
    for p, c in zip(pair.tolist(), count.tolist()):
        x, y = divmod(p, n_fam)
        kin.setdefault(x, []).append((c, y))
        kin.setdefault(y, []).append((c, x))

    # ------------------------------------------------------------ which families are described
    order_arrays = [int(f) for f in np.argsort(-n_arrays, kind='stable') if f != 0]
    order_bases = [int(f) for f in np.argsort(-n_bp, kind='stable') if f != 0]
    described = sorted(set(order_arrays[:args.by_arrays]) | set(order_bases[:args.by_bases]) | set(given), key=lambda f: -n_arrays[f])
    members = {f: np.flatnonzero(fam_unit == f) for f in described}
    pool = np.flatnonzero(fam_unit > 0)
    rng = random.Random(20261225)

    def pair_check(f):
        m = members[f]
        if len(m) < 2:
            return None
        inside, outside = [], []
        for _ in range(PAIRS):
            x, y = rng.sample(range(len(m)), 2)
            inside.append(A.alike(seqs[m[x]], seqs[m[y]]))
            x = m[rng.randrange(len(m))]
            while True:
                y = pool[rng.randrange(len(pool))]
                if fam_unit[y] != f:
                    break
            outside.append(A.alike(seqs[x], seqs[y]))
        return {'pairs': PAIRS, 'inside': [round(v, 3) for v in quantiles(inside)],
                'outside': [round(v, 3) for v in quantiles(outside)]}

    # ------------------------------------------------------------ the arrays that are drawn
    def example(i):
        chrom, start, end, period = chroms[a['chrom'][i]], int(a['start'][i]), int(a['end'][i]), int(a['period'][i])
        consensus = seqs[unit[i]]
        per_row = max(1, WIDE // period)                 # a short unit is written several times to a line
        shown = ROWS * per_row
        reach = min(end, start + (shown + 1) * period + 20 - 1)
        text = genome.fetch(chrom, start, reach)
        # the unit is named by one rotation on one strand; turn it to the strand and the base the array reads from
        best = None
        for strand in (consensus, consensus.translate(draw.COMPLEMENT)[::-1]):
            phase = draw.lay_out(text, strand, most=1)['phase']
            d = draw.lay_out(text, strand[phase:] + strand[:phase], most=shown)
            if best is None or d['matches'] > best['matches']:
                best = d
        copies = best['rows']
        lines = [''.join(copies[k:k + per_row]) for k in range(0, len(copies), per_row)]
        element = ''
        if lab['el_rel'][i] == 1:
            element = f"{rm_names[lab['el_name'][i]]}, bases {int(lab['el_from'][i]):,} to {int(lab['el_to'][i]):,} of its {int(lab['el_len'][i]):,}"
        return {'chrom': chrom, 'start': start, 'end': end, 'period': period, 'copies': float(a['copies'][i]),
                'identity': float(a['identity'][i]), 'bounds': 'sharp' if a['sharp'][i] else 'loose',
                'rm': rm_names[rm_name[i]], 'censat': cen_names[lab['censat'][i]], 'element': element,
                'gene': gene_names[lab['gene'][i]] if lab['gene_part'][i] == 2 else '',
                'unit': best['unit'] * per_row, 'rows': lines, 'per_row': per_row,
                'starts': [start + best['starts'][k] for k in range(0, len(copies), per_row)],
                'drawn_from': start + best['starts'][0], 'drawn_to': start + best['ends'][-1] - 1}

    def pick(f):
        mine = np.flatnonzero(fam == f)
        mid = np.median(np.log(bp[mine]))
        near = mine[np.argsort(np.abs(np.log(bp[mine]) - mid), kind='stable')]
        first = [i for i in near if unit[i] == top_unit[f]][:1]
        rest = [i for i in near[:max(40, len(near) // 4)] if unit[i] != top_unit[f]]
        rng.shuffle(rest)
        chosen, used = list(first), {unit[i] for i in first}
        for i in rest:
            if unit[i] not in used:
                chosen.append(i)
                used.add(unit[i])
            if len(chosen) == DRAWN:
                break
        for i in near:                                   # a family with fewer units than drawings
            if len(chosen) == DRAWN:
                break
            if i not in chosen:
                chosen.append(i)
        return [int(i) for i in chosen]

    out = []
    for f in described:
        mine = np.flatnonzero(fam == f)
        us = members[f][np.argsort(-unit_arrays[members[f]], kind='stable')][:5]
        one = mine[lab['el_rel'][mine] == 1]
        coding = mine[lab['gene_part'][mine] == 2]
        relatives = sorted(kin.get(f, []), reverse=True)[:4]
        entry = {
            'id': f, 'name': names[f], 'label': labels[f], 'about': given[f][2] if f in given else '', 'named': f in given,
            'units': int(n_units[f]), 'arrays': int(n_arrays[f]), 'bp': int(n_bp[f]), 'bp_summed': int(bp[mine].sum()),
            'period': quantiles(a['period'][mine]), 'copies': quantiles(a['copies'][mine]),
            'identity': quantiles(a['identity'][mine]), 'length': quantiles(bp[mine]),
            'sharp': round(float(a['sharp'][mine].mean()), 4),
            'two_copies': round(float((a['copies'][mine] < 2.5).mean()), 4),
            'top_units': [{'unit': seqs[u], 'arrays': int(unit_arrays[u]), 'bp': int(unit_bp[u])} for u in us],
            'rm': shares(broad_kind[mine], kinds), 'rm_names': shares(rm_name[mine], rm_names, top=5, floor=0.02),
            'censat': shares(lab['censat'][mine], cen_names), 'censat_bp': shares(lab['censat'][mine], cen_names, weights=bp[mine]),
            'trf': shares(trf[mine], ['no record', 'another unit length', 'the same unit length'], top=3, floor=0),
            'elements': shares(lab['el_rel'][mine], RELATION, top=4, floor=0.005),
            'element_names': shares(lab['el_name'][one], rm_names, top=4, floor=0.03) if len(one) else [],
            'element_place': [round(v, 3) for v in quantiles(lab['el_pos'][one], (10, 50, 90))] if len(one) >= 5 else [],
            'sd': round(float((lab['sd'][mine] > 0).mean()), 4),
            'coding': round(float(len(coding) / len(mine)), 4),
            'genes': shares(lab['gene'][coding], gene_names, top=6, floor=0) if len(coding) else [],
            'genes_distinct': int(len(set(lab['gene'][coding].tolist()))),
            'chroms': shares(a['chrom'][mine], chroms, top=4, floor=0.02),
            'chroms_bp': shares(a['chrom'][mine], chroms, weights=bp[mine], top=4, floor=0.02),
            'arm': quantiles(lab['arm_pos'][mine], (25, 50, 75)),
            'links_inside': int(inside_links[f]),
            'kin': [{'id': int(y), 'name': names[y], 'links': int(c)} for c, y in relatives if c >= max(10, 0.01 * inside_links[f])],
            'check': pair_check(f),
            'examples': [example(i) for i in pick(f)],
        }
        out.append(entry)
        say(f'family {f}: {names[f]}  ({n_arrays[f]:,} arrays, {n_bp[f] / 1e6:.2f} Mb)')

    alone = np.flatnonzero(fam == 0)
    best = np.zeros(len(seqs), np.float32)                # each unit's most alike neighbour
    np.maximum.at(best, links['u'], links['alike'])
    np.maximum.at(best, links['v'], links['alike'])
    if_linked_at = {}
    for t in (0.7, 0.75, 0.8, 0.85, 0.9):
        lone = best < t
        if_linked_at[f'{t:.2f}'] = {'units': int(lone.sum()), 'arrays': int(unit_arrays[lone].sum())}
    shared = unit_arrays > 1
    everything = once_by(a['chrom'], a['start'], a['end'], np.zeros(len(fam), np.int64), 1)
    lengths = np.array([len(s) for s in seqs])
    in_family_by_length = [{'unit_length': [lo, hi], 'units': int(((lengths >= lo) & (lengths <= hi)).sum()),
                            'in_a_family': int(((lengths >= lo) & (lengths <= hi) & (fam_unit > 0)).sum())}
                           for lo, hi in ((1, 6), (7, 12), (13, 19), (20, 39), (40, 99), (100, 100000))]
    left_out = [f for f in range(1, n_fam) if f not in set(described)]
    summary = {
        'arrays': int(len(fam)), 'bp': int(everything[0]), 'bp_summed': int(bp.sum()), 'units': len(seqs), 'families': n_fam - 1,
        'linked': info['linked'], 'neighbours': info['neighbours'], 'candidates': info['candidates'],
        'pairs_aligned': int(len(links['u'])), 'links': int(keep.sum()), 'links_between_families': int((fu != fv).sum()),
        'alone_if_linked_at': if_linked_at,
        'units_shared': {'units': int(shared.sum()), 'arrays': int(unit_arrays[shared].sum())},
        'units_of_6_or_under': {'units': int((lengths <= 6).sum()), 'arrays': int(unit_arrays[lengths <= 6].sum())},
        'in_family_by_length': in_family_by_length,
        'sharp': int(a['sharp'].sum()),
        'alone': {'units': int(n_units[0]), 'arrays': int(n_arrays[0]), 'bp': int(n_bp[0]),
                  'period': quantiles(a['period'][alone]), 'rm': shares(broad_kind[alone], kinds, top=6),
                  'sharp': round(float(a['sharp'][alone].mean()), 4)},
        'families_of': {str(k): int((n_units[1:] >= k).sum()) for k in (2, 10, 100, 1000)},
        'most_arrays': [{'id': f, 'name': names[f], 'arrays': int(n_arrays[f]), 'bp': int(n_bp[f])} for f in order_arrays[:8]],
        'most_bases': [{'id': f, 'name': names[f], 'arrays': int(n_arrays[f]), 'bp': int(n_bp[f])} for f in order_bases[:8]],
        'not_described': {'families': len(left_out), 'arrays': int(n_arrays[left_out].sum()), 'bp': int(n_bp[left_out].sum()),
                          'largest_bp': int(n_bp[left_out].max()) if left_out else 0},
        'in_described': {'arrays': int(sum(n_arrays[f] for f in described))},
        'relation': {RELATION[k]: int((lab['el_rel'] == k).sum()) for k in range(4)},
        'sd': {'arrays': int((lab['sd'] > 0).sum())}, 'coding': {'arrays': int((lab['gene_part'] == 2).sum())},
    }
    with open(os.path.join(args.work, 'groups.json'), 'w') as handle:
        json.dump({'summary': summary, 'names': names, 'labels': labels, 'families': out,
                   'family_arrays': n_arrays.tolist(), 'family_bp': [int(v) for v in n_bp]}, handle)
    say('written')


if __name__ == '__main__':
    main()
