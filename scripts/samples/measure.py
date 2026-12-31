#!/usr/bin/env python3
"""Count what the page's text says: what the genomes share, what differs most, and the units T2T-CHM13 does not have.

build.py calls measure() with the rows it has just made and puts what comes
back into the page's data (meta.json, under "measured"); words.py turns it
into sentences. Nothing here is run on its own.

A "person's genome" is a line of genomes.tsv with the role genome; a control
is the same DNA as another line and is counted apart, so that every count for
people has beside it what two readings or two assemblies of one genome give.
"""
import numpy as np

CLASSES = ((1, 6), (7, 12), (13, 19), (20, 39), (40, 99), (100, 100_000))
LEAST_ARRAYS = 300               # a family is listed if T2T-CHM13 has this many of its arrays, or LEAST_BASES of it
LEAST_BASES = 1_000_000


def length_class(period):
    return np.searchsorted([c[0] for c in CLASSES], period, side='right') - 1


def measure(genomes, kept, t, units, names, labels, chroms, fam_bp, fam_bp_auto):
    """genomes: the entries build.py made. kept[g]: for each other genome, what build.py read for it.

    t: T2T's arrays in the page's order (chrom, bp, period, unit, family). units: n_map, family, how, length, root.
    fam_bp[g][family]: bases in arrays of that family in genome g, each base once; fam_bp_auto: the same on chromosomes 1 to 22 only.
    """
    people = [g for g, e in enumerate(genomes) if e['role'] == 'genome']
    controls = [g for g, e in enumerate(genomes) if e['role'] == 'control']
    controls.sort(key=lambda g: genomes[g].get('terms') == 'made here')          # another assembly before the controls made here, as on the page
    n = len(t['bp'])
    sex = np.array([c['name'] in ('chrX', 'chrY', 'chrM') for c in chroms])[t['chrom']]
    auto = ~sex
    out = {'people': [genomes[g]['label'] for g in people], 'controls': [genomes[g]['label'] for g in controls]}

    # ---- what every person's genome has
    if people:
        paired = np.ones(n, bool)
        same_unit = np.ones(n, bool)
        differ = np.zeros(n, np.int64)
        nothing = np.zeros(n, np.int64)
        for g in people:
            k, d = kept[g]['kind'], kept[g]['delta']
            paired &= k >= 2
            same_unit &= k == 2
            differ += (k >= 2) & (d != 0)
            nothing += k == 1
        every = paired & auto
        out['shared'] = {
            'arrays_on_chromosomes_1_to_22': int(auto.sum()), 'an_array_at_the_place_in_every_genome': int(every.sum()),
            'the_same_unit_in_every_genome': int((same_unit & auto).sum()), 'the_same_length_in_every_genome': int((every & (differ == 0)).sum()),
            'another_length_in_how_many_genomes': np.bincount(differ[every], minlength=len(people) + 1).tolist(),
            'no_array_in_at_least_one': int(((nothing > 0) & auto).sum()), 'no_array_in_any': int(((nothing == len(people)) & auto).sum()),
            'bases_of_those_in_every_genome': int(t['bp'][every].sum()), 'bases_on_chromosomes_1_to_22': int(t['bp'][auto].sum())}

    # ---- how often a pair differs in length, by unit length, for people and for each control.
    # Pairs are counted on every chromosome a genome has; only what must hold in every haplotype (above) and the bases of a
    # family that are set side by side between haplotypes (fam_bp_auto) are counted on chromosomes 1 to 22, which all of them have.
    cls = length_class(t['period'])
    rows = []
    for c, (lo, hi) in enumerate(CLASSES):
        mine = cls == c
        row = {'unit_length': [lo, hi], 'arrays_of_t2t': int(mine.sum()), 'people': {'pairs': 0, 'differ': 0, 'no_array': 0}, 'controls': {}}
        for g in people + controls:
            k, d = kept[g]['kind'][mine], kept[g]['delta'][mine]
            pairs, dif, gone = int((k >= 2).sum()), int(((k >= 2) & (d != 0)).sum()), int((k == 1).sum())
            if g in people:
                row['people']['pairs'] += pairs
                row['people']['differ'] += dif
                row['people']['no_array'] += gone
            else:
                row['controls'][genomes[g]['label']] = {'pairs': pairs, 'differ': dif, 'no_array': gone}
        rows.append(row)
    out['by_unit_length'] = rows

    # ---- and by the kind of pair: the same unit, a unit alike, the same place read another way
    rows = []
    for kind, what in ((2, 'the same unit'), (3, 'a unit alike'), (4, 'the same place, read another way')):
        row = {'kind': what, 'people': {'pairs': 0, 'differ': 0}, 'controls': {}}
        for g in people + controls:
            mine = kept[g]['kind'] == kind
            pairs, dif = int(mine.sum()), int((mine & (kept[g]['delta'] != 0)).sum())
            if g in people:
                row['people']['pairs'] += pairs
                row['people']['differ'] += dif
            else:
                row['controls'][genomes[g]['label']] = {'pairs': pairs, 'differ': dif}
        rows.append(row)
    out['by_kind_of_pair'] = rows

    # ---- family by family
    fam = t['family']
    n_fam = len(names)
    t_arrays = np.bincount(fam, minlength=n_fam)
    fams = []
    for f in range(1, n_fam):
        if t_arrays[f] < LEAST_ARRAYS and fam_bp[0][f] < LEAST_BASES:
            continue
        mine = fam == f
        row = {'id': f, 'name': names[f], 'label': labels[f] or names[f], 'arrays_of_t2t': int(mine.sum()), 'bases_t2t': int(fam_bp[0][f]),
               'bases_people': [int(fam_bp[g][f]) for g in people], 'bases_controls': [int(fam_bp[g][f]) for g in controls],
               'bases_t2t_1_to_22': int(fam_bp_auto[0][f]), 'bases_people_1_to_22': [int(fam_bp_auto[g][f]) for g in people],
               'bases_controls_1_to_22': [int(fam_bp_auto[g][f]) for g in controls],
               'pairs': 0, 'differ': 0, 'no_array': 0, 'controls': {}}
        for g in people + controls:
            k, d = kept[g]['kind'][mine], kept[g]['delta'][mine]
            pairs, dif, gone = int((k >= 2).sum()), int(((k >= 2) & (d != 0)).sum()), int((k == 1).sum())
            if g in people:
                row['pairs'] += pairs
                row['differ'] += dif
                row['no_array'] += gone
            else:
                row['controls'][genomes[g]['label']] = {'pairs': pairs, 'differ': dif}
        fams.append(row)
    out['families'] = fams

    # ---- the units the map does not have
    n_map = units['n_map']
    seen = {}
    per_genome = []
    for g in people + controls:
        u = kept[g]['unit']
        ok = u >= n_map
        mine = np.unique(u[ok])
        partner = kept[g]['partner_of_own'][ok] >= 0
        row = {'genome': genomes[g]['label'], 'role': genomes[g]['role'], 'units': int(len(mine)), 'arrays': int(ok.sum()),
               'arrays_alike': int((units['how'][u[ok]] == 1).sum()), 'arrays_no_relative': int((units['how'][u[ok]] == 2).sum()),
               'arrays_with_an_array_of_t2t_at_the_place': int(partner.sum()), 'arrays_where_t2t_has_none': int((~partner).sum()),
               'bases_no_relative': int(kept[g]['bp'][ok][units['how'][u[ok]] == 2].sum())}
        per_genome.append(row)
        if g in people:
            for unit in mine.tolist():
                seen[unit] = seen.get(unit, 0) + 1
    if people:
        ids = np.array(sorted(seen), np.int64)
        times = np.array([seen[u] for u in ids.tolist()], np.int64)
        how = units['how'][ids] if len(ids) else np.zeros(0, np.int8)
        fam_new = units['family'][ids] if len(ids) else np.zeros(0, np.int64)
        cls_new = length_class(units['length'][ids]) if len(ids) else np.zeros(0, np.int64)
        by_class = []
        for c, (lo, hi) in enumerate(CLASSES):
            m = cls_new == c
            by_class.append({'unit_length': [lo, hi], 'units': int(m.sum()), 'alike': int((how[m] == 1).sum()), 'no_relative': int((how[m] == 2).sum()),
                             'units_of_the_map': int(((units['length'][:n_map] >= lo) & (units['length'][:n_map] <= hi)).sum())})
        top = np.bincount(fam_new[how == 1], minlength=n_fam)
        on_map = np.bincount(units['family'][:n_map], minlength=n_fam)
        most = [{'id': int(f), 'name': names[f] if f else 'units that are themselves in no family', 'new_units': int(top[f]), 'units_of_the_map': int(on_map[f])}
                for f in np.argsort(-top)[:12] if top[f]]
        out['new_units'] = {
            'units': int(len(ids)), 'alike': int((how == 1).sum()), 'no_relative': int((how == 2).sum()),
            'in_how_many_genomes': np.bincount(times, minlength=len(people) + 1).tolist(), 'by_unit_length': by_class, 'families_with_most': most,
            'alike_in_a_family': int(((how == 1) & (fam_new > 0)).sum())}
    out['new_units_by_genome'] = per_genome

    # ---- one chromosome that two assemblies share: T2T-CHM13's chrY is HG002's
    y = np.array([c['name'] == 'chrY' for c in chroms])[t['chrom']]
    x = np.array([c['name'] == 'chrX' for c in chroms])[t['chrom']]
    out['sex_chromosomes'] = []
    for g in people + controls:
        k, d = kept[g]['kind'], kept[g]['delta']
        row = {'genome': genomes[g]['label']}
        for name, m in (('chrX', x), ('chrY', y)):
            row[name] = {'arrays_of_t2t': int(m.sum()), 'tied': int(((k >= 1) & m).sum()), 'paired': int(((k >= 2) & m).sum()),
                         'same_unit': int(((k == 2) & m).sum()), 'same_length': int(((k >= 2) & (d == 0) & m).sum())}
        out['sex_chromosomes'].append(row)
    return out
