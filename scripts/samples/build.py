#!/usr/bin/env python3
"""Write the page that shows several genomes on the map of T2T-CHM13, and its data.

  python3 scripts/samples/build.py WORK OUT docs --genomes scripts/samples/genomes.tsv --sizes hs1.chrom.sizes.txt --assemblies ASSEMBLIES

WORK is the folder the map was built in (read only). OUT holds what
place_genomes.py, loci.py, floor.py, loci_check.py and alleles.py wrote. docs
is the site's folder: the page is docs/genomes.html and its data
docs/genomes/. genomes.tsv names the genomes in the order they are shown; its
first line is T2T-CHM13 itself, the stage.

The page gets one row per array of T2T-CHM13 and, for every other genome, what
stands at that array's place there (loci.py): nothing, an array with the same
unit, with a unit alike, or another reading, and how many bases longer or
shorter it is. It also gets, per genome, the arrays that have no partner in
T2T-CHM13, and three tables of bases in arrays that are counted here from
each genome's own arrays: by the cell of the map the array's unit falls in, by
family, and by stretch of chromosome (in T2T-CHM13's coordinates, as loci.py
worked them out).

Every number in the page's text is counted here or read from a file a step
wrote; none is typed. Needs numpy.
"""
import argparse
import gzip
import json
import os
import re
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import measure as MS  # noqa: E402
import words as WD  # noqa: E402

CELLS_X = 400                     # the first view is cut into cells: this many across its span
BIN = 1_000_000                   # bases of T2T-CHM13 in one stretch of chromosome
FAR = 32_000                      # a difference in length beyond this many bases is kept in a list of its own
NOT_TIED, NOTHING = -32768, -32767
SHORT_UNIT = 30                   # units up to this long are spelled out in the page
SMOOTH = 3                        # a square of the map is coloured by itself and the squares within this many of it
TURNED_GAP = 2_000_000            # turned pairs further apart than this on a chromosome are two stretches
SATELLITE = 30_000                # an array of T2T-CHM13 this long counts as a satellite: megabases that such arrays fill are compared as one stretch


def box(grid, reach=None):
    """Each square's value with those of the squares within reach of it, added up (the page does the same)."""
    reach = SMOOTH if reach is None else reach
    out = np.zeros_like(grid, dtype=np.float64)
    for dy in range(-reach, reach + 1):
        for dx in range(-reach, reach + 1):
            src = grid[max(0, dy):grid.shape[0] + min(0, dy), max(0, dx):grid.shape[1] + min(0, dx)]
            out[max(0, -dy):grid.shape[0] + min(0, -dy), max(0, -dx):grid.shape[1] + min(0, -dx)] += src
    return out


def shared_out(rank, start, span, weight, chroms, n_bins):
    """Bases by stretch of chromosome: an interval (start, span bases long, on the chromosome of that rank) gives its weight to the
    stretches it lies over, in proportion; the page does the same for the arrays that lie over more than one stretch."""
    out = np.zeros(n_bins)
    first = np.array([c['binFirst'] for c in chroms])
    bins = np.array([c['bins'] for c in chroms])
    b0 = np.minimum(start // BIN, bins[rank] - 1)
    b1 = np.minimum((start + span - 1) // BIN, bins[rank] - 1)
    one = b0 == b1
    mid = np.minimum((start + span // 2) // BIN, bins[rank] - 1)
    short = one | (span <= BIN // 4)
    np.add.at(out, first[rank[short]] + mid[short], weight[short])
    for r, s, n, w, a, b in zip(rank[~short].tolist(), start[~short].tolist(), span[~short].tolist(), weight[~short].tolist(), b0[~short].tolist(), b1[~short].tolist()):
        for k in range(a, b + 1):
            over = min(s + n, (k + 1) * BIN) - max(s, k * BIN)
            if over > 0:
                out[first[r] + k] += w * over / n
    return out


def natural(name):
    return [int(p) if p.isdigit() else p for p in re.split(r'(\d+)', name)]


def covered(starts, ends):
    """Bases covered by intervals (1-based, inclusive), each base once."""
    if not len(starts):
        return 0
    order = np.argsort(starts, kind='stable')
    s, e = starts[order], ends[order]
    reach = np.maximum.accumulate(e)
    new = np.concatenate([[True], s[1:] > reach[:-1]])
    return int((np.maximum.reduceat(e, np.flatnonzero(new)) - s[new] + 1).sum())


def covered_by(key, starts, ends, n_keys):
    """Bases covered within each key (a small whole number per interval), each base once per key."""
    out = np.zeros(n_keys, np.int64)
    order = np.lexsort((starts, key))
    k, s, e = key[order], starts[order], ends[order]
    edges = np.flatnonzero(np.concatenate([[True], k[1:] != k[:-1], [True]]))
    for a, b in zip(edges[:-1], edges[1:]):
        reach = np.maximum.accumulate(e[a:b])
        new = np.concatenate([[True], s[a + 1:b] > reach[:-1]])
        out[k[a]] = int((np.maximum.reduceat(e[a:b], np.flatnonzero(new)) - s[a:b][new] + 1).sum())
    return out


def read_genomes(path):
    with open(path) as handle:
        rows = [line.rstrip('\n').split('\t') for line in handle if line.strip() and not line.startswith('#')]
    head = rows[0]
    return [dict(zip(head, r + [''] * (len(head) - len(r)))) for r in rows[1:]]


def said_chromosome(args, name, records, rank_of_record):
    """For the records of one genome, the chromosome of T2T-CHM13 that another step said each is of: orient.py, which laid
    stretches of it on T2T-CHM13 (ASSEMBLIES/NAME.turned.tsv), or cut.py, which cut it from one (OUT/NAME.pieces.tsv)."""
    of = {}
    for path, key, value in ((os.path.join(args.assemblies or '', name + '.turned.tsv'), 'record', 'chromosome'), (os.path.join(args.out, name + '.pieces.tsv'), 'piece', 'record')):
        if not os.path.exists(path):
            continue
        with open(path) as handle:
            col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
            for line in handle:
                f = line.rstrip('\n').split('\t')
                if len(f) > max(col[key], col[value]) and f[col[value]] in rank_of_record:
                    of[f[col[key]]] = rank_of_record[f[col[value]]]
    return {r: of[rec] for r, rec in enumerate(records) if rec in of}


def places_to_start(genomes, kept, measured, named, t_bp, t_period, chroms):
    """A few places a reader can go to with one click, each chosen by a count and worded from it:
    the family whose bases differ most among the haplotypes, the named repeat whose alleles are furthest apart,
    the stretch that runs the other way with most sequence over all haplotypes, and the locus that testdata/ holds worked out by hand, if it is named."""
    people = [g for g, e in enumerate(genomes) if e['role'] == 'genome']
    out = []
    if not people:
        return out
    mb = lambda x: f'{x / 1e6:.1f}' if x >= 1e7 else f'{x / 1e6:.2f}'      # noqa: E731
    big = [f for f in measured['families'] if f['bases_t2t_1_to_22'] >= 1_000_000]
    if big:
        f = WD.widest_family(measured)
        text = f'{mb(min(f["bases_people_1_to_22"]))} to {mb(max(f["bases_people_1_to_22"]))} Mb in the {len(people)} haplotypes'
        # and in those whose assemblies have no run of N: what they have less than T2T-CHM13 is not in a gap marked with N
        whole = (measured.get('gaps') or {}).get('satellite') or {}
        if whole.get('family') == f['id']:
            none = len(measured['gaps']['people_with_none'])
            text += (' (none has a run of N)' if none == len(people) else
                     f' ({mb(whole["bases_people_with_none_1_to_22"][0])} to {mb(whole["bases_people_with_none_1_to_22"][1])} in the {none} with no run of N)')
        text += f', {mb(f["bases_t2t_1_to_22"])} in T2T-CHM13'
        # beside it what the controls have, which are T2T-CHM13 read or assembled again: a family's total needs no place, so they
        # can be set beside it here although their lanes are empty inside a long satellite
        held = f.get('bases_controls_1_to_22') or []
        if held:
            text += f', {mb(min(held))} to {mb(max(held))} in its controls' if len(held) > 1 else f', {mb(held[0])} in its control'
        # and the largest other family, so that a reader sees whether the haplotypes are short of every satellite or of this one
        rest = [x for x in big if x is not f]
        if rest:
            o = max(rest, key=lambda x: x['bases_t2t_1_to_22'])
            text += f'; {o["label"]} {mb(min(o["bases_people_1_to_22"]))} to {mb(max(o["bases_people_1_to_22"]))} against {mb(o["bases_t2t_1_to_22"])}'
        out.append({'title': f'A satellite: {f["label"]}', 'text': text + ' (chromosomes 1 to 22)', 'fam': f['id']})
    best = None
    for row, why in (named or {}).items():
        i = int(row)
        units = [t_bp[i] / max(1, t_period[i])] + [(t_bp[i] + kept[g]['delta'][i]) / max(1, t_period[i]) for g in people if kept[g]['kind'][i] >= 2]
        if len(units) > 1 and (best is None or max(units) - min(units) > best[0]):
            best = (max(units) - min(units), i, why, min(units), max(units), int(t_period[i]))
    if best:
        _, i, why, lo, hi, period = best
        # in bases, as the panel of that array gives each genome's length: a haplotype's unit there may be one alike and of another
        # length, and the alleles spelled unit by unit do not come to length over unit length either
        out.append({'title': f'A repeat inside a gene: {why.split(":")[0]}', 'text': f'{round(lo * period):,} to {round(hi * period):,} bases of a {period}-base unit', 'locus': i})
    stretches = {g: (genomes[g].get('turned') or {}).get('stretches', []) for g in people}
    best = None                               # the stretch with most turned sequence in all: its length times the haplotypes that have it turned
    for g in people:
        for name, a, b, count in stretches[g]:
            k = sum(any(c == name and min(b, y) - max(a, x) > 0.5 * (b - a) for c, x, y, _ in stretches[h]) for h in people)
            if best is None or k * (b - a) > best[0] * (best[3] - best[2]):
                best = (k, name, a, b)
    if best:
        k, name, a, b = best
        c = next(c for c in chroms if c['name'] == name)
        out.append({'title': f'An inversion: {name}, {a / 1e6:.1f} to {b / 1e6:.1f} Mb', 'text': f'runs the other way in {k} of the {len(people)} haplotypes',
                    'bin': [c['binFirst'] + a // BIN, c['binFirst'] + b // BIN + 1]})
    for row, why in (named or {}).items():
        if why.startswith('COL18A1'):
            i = int(row)
            sizes = [int(t_bp[i])] + [int(t_bp[i] + kept[g]['delta'][i]) for g in people if kept[g]['kind'][i] >= 2]
            out.append({'title': 'A repeat worked out by hand: COL18A1, intron 32', 'text': f'{min(sizes):,} to {max(sizes):,} bases', 'locus': i})
    return out


APART = 10_000_000       # the arrays on either side of a gap are drawn on T2T-CHM13's chromosomes; further apart than this there, they do not bound one stretch
FIVE = ('chr13', 'chr14', 'chr15', 'chr21', 'chr22')     # on their short arms HG002 and PAN027 have runs of N, and arrays there pair across the five


def gaps_into(genomes, measured, counted, chroms, groups, arms):
    """What gaps.py counted, put where the page and the write-up read it. On each genome: its bases and runs of N, and each run with
    what lies beside it, whether it lies on a short arm of chr13, chr14, chr15, chr21 or chr22, and the megabases of the lanes where
    the arrays on either side of it are drawn (the pointer box says there that the genome has a run of N). In `measured`: the counts
    side by side, what the haplotypes with no run of N hold of the satellite the page starts with, and what each holds of it on
    those five short arms.
    arms: for T2T-CHM13 and each haplotype, what short_arms() counted."""
    if not counted:
        return
    by_name = {c['name']: c for c in chroms}
    label = lambda f: (groups['labels'][f] or groups['names'][f]) if f else 'in no family'      # noqa: E731
    for g in genomes:
        c = counted['genomes'].get(g['name'])
        if c is None:
            continue
        runs = []
        for r in c['runs']:
            run = {k: r[k] for k in ('record', 'chromosome', 'start', 'end', 'bases')}
            last = r['record_length'] - r['start'] + 1 if r.get('turned') else r['end']          # in the record as it was read, on T2T-CHM13's strand
            run['short_arm'] = bool(last < arms.get(g['name'], {}).get('centromere', {}).get(r['record'], 0))
            for side in ('before', 'after'):
                b = r.get(side)
                run[side] = b and {'bases_between': b['bases_between'], 'bases': b['bases'], 'unit_length': b['unit_length'], 'family': b['family'],
                                   'label': label(b['family']), 'long': b['long']}
            # the megabases of the lanes where the run shows: from where the array before it is drawn to where the one after it is,
            # if both are on one chromosome of T2T-CHM13 and not too far apart; else the megabase of each
            spots = [(w['chromosome'], w['position']) for w in (r['drawn'].get('before'), r['drawn'].get('after')) if w and w['chromosome'] in by_name]
            at = lambda name, pos: by_name[name]['binFirst'] + min(by_name[name]['bins'] - 1, pos // BIN)      # noqa: E731
            if len(spots) == 2 and spots[0][0] == spots[1][0] and abs(spots[0][1] - spots[1][1]) <= APART:
                lo, hi = sorted(pos for _, pos in spots)
                run['bins'] = [[at(spots[0][0], lo), at(spots[0][0], hi)]]
            else:
                run['bins'] = [[at(name, pos), at(name, pos)] for name, pos in spots]
            run['drawn'] = [{'chromosome': name, 'position': pos} for name, pos in spots]
            runs.append(run)
        g['bases_of_n'], g['runs_of_n'], g['gaps'] = c['bases_of_n'], c['runs_of_n'], runs
    by_label = {g['label']: g for g in genomes}
    people, controls = measured.get('people', []), measured.get('controls', [])
    of = lambda names, key: [by_label[x].get(key) for x in names]      # noqa: E731
    none = [x for x in people if by_label[x].get('bases_of_n') == 0]
    fam, satellite = WD.widest_family(measured), None
    if fam and none:
        held = [b for x, b in zip(people, fam['bases_people_1_to_22']) if x in none]
        runs = {x: sum(any(s and s['family'] == fam['id'] for s in (r['before'], r['after'])) for r in by_label[x].get('gaps', [])) for x in people}
        beside = [x for x in people if runs[x]]
        satellite = {'family': fam['id'], 'label': fam['label'], 'bases_people_with_none_1_to_22': [min(held), max(held)], 'people_with_a_gap_beside_it': beside,
                     'runs_beside_it': [runs[x] for x in beside]}
    stage = next((g for g in genomes if g['role'] == 'stage'), {})
    # the short arms of the five: what T2T-CHM13 and each haplotype hold of that satellite there, each haplotype's runs of N there,
    # and how often a paired array there has its partner on another chromosome
    short = None
    if fam and stage.get('name') in arms and all(by_label[x]['name'] in arms for x in people):
        on = lambda x: [r for r in by_label[x].get('gaps', []) if r['short_arm']]      # noqa: E731
        theirs = [arms[by_label[x]['name']] for x in people]
        short = {'chromosomes': list(FIVE), 'family': fam['id'], 'label': fam['label'],
                 'bases_t2t': int(arms[stage['name']]['held'][fam['id']]), 'bases_people': [int(a['held'][fam['id']]) for a in theirs],
                 'runs_of_n_people': [len(on(x)) for x in people], 'bases_of_n_people': [sum(r['bases'] for r in on(x)) for x in people],
                 'paired_arrays_people': sum(a['paired'] for a in theirs), 'partner_on_another_chromosome': sum(a['partner_elsewhere'] for a in theirs),
                 'of_those_on_another_of_the_five': sum(a['partner_on_another_of_the_five'] for a in theirs)}
    measured['gaps'] = {'beside': counted['beside'], 'long': counted['long'], 'bases_of_n_t2t': stage.get('bases_of_n'),
                        'bases_of_n_people': of(people, 'bases_of_n'), 'runs_of_n_people': of(people, 'runs_of_n'),
                        'bases_of_n_controls': of(controls, 'bases_of_n'), 'runs_of_n_controls': of(controls, 'runs_of_n'),
                        'people_with_none': none, 'satellite': satellite, 'short_arms': short}


def read_new_units(path):
    """units.new.tsv: for each unit the map does not have, the unit of the map it stands on, how it was placed, its family and length."""
    root, how, family, length = {}, {}, {}, {}
    if os.path.exists(path):
        with open(path) as handle:
            col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
            for line in handle:
                r = line.rstrip('\n').split('\t')
                u = int(r[col['unit']])
                root[u] = int(r[col['map_unit']])
                how[u] = 1 if r[col['placed']] == 'alike' else 2
                family[u] = int(r[col['family']])
                length[u] = int(r[col['length']])
    return root, how, family, length


def drawing(ux, uy, seqs, cell_y0, cells_y):
    """The one drawing of how it was made: two genomes as rows of arrays, tied and paired, and a unit going to its mark on the real map."""
    w, h = 1180, 318
    out = [f'<svg class="method" viewBox="0 0 {w} {h}" role="img" aria-label="Two genomes drawn as rows of arrays. Arrays whose unit only one array of each genome has are tied; the arrays between two ties are paired in order. One unit is carried to its mark on the map of T2T-CHM13.">']
    line = lambda x1, y1, x2, y2, style: f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" style="{style}"/>'      # noqa: E731
    text = lambda x, y, t, cls='', anchor='start': f'<text x="{x}" y="{y}" text-anchor="{anchor}" class="{cls}">{t}</text>'      # noqa: E731
    top, low = 96, 214
    out.append(text(8, 22, '1  tandem.py finds the arrays of each genome', ''))
    out.append(text(8, 40, '2  each array is named by its unit, read as a circle with no strand', ''))
    out.append(text(8, top + 5, 'T2T-CHM13'))
    out.append(text(8, low + 5, 'another genome'))
    out.append(line(112, top, 700, top, 'stroke:var(--axis);stroke-width:2'))
    out.append(line(112, low, 700, low, 'stroke:var(--axis);stroke-width:2'))
    # (x, width, unit) along T2T; and along the other genome, with what it is beside its partner
    upper = [(132, 44, 'AC'), (214, 30, 'GGAT…'), (286, 56, 'AAAG'), (386, 18, 'A'), (446, 36, 'CTCA…'), (524, 52, 'AATGG'), (628, 40, 'AC')]
    lower = [(140, 44, 'AC', 'same', 0), (226, 30, 'GGAT…', 'tie', 1), (292, 92, 'AAAG', 'more', 2), (None, 0, '', 'gone', 3), (470, 36, 'CTCA…', 'tie', 4),
             (530, 26, 'AATGG', 'less', 5), (592, 16, 'AAAT', 'extra', None), (642, 40, 'AC', 'same', 6)]
    fill = {'same': 'var(--same)', 'tie': 'var(--ink)', 'more': 'var(--more-3)', 'less': 'var(--less-3)', 'extra': 'var(--surface)'}
    for x, wd, unit, kind, k in lower:
        if kind == 'gone':
            ax, aw, _ = upper[k]
            cx = ax + aw / 2 + 12
            out.append(f'<circle cx="{cx}" cy="{low}" r="6" style="fill:var(--surface);stroke:var(--ink2);stroke-width:1.5"/>')
            out.append(line(ax + aw / 2, top + 9, cx, low - 7, 'stroke:var(--axis);stroke-width:1;stroke-dasharray:3 3'))
            continue
        if k is not None:
            ax, aw, _ = upper[k]
            style = 'stroke:var(--ink);stroke-width:2' if kind == 'tie' else 'stroke:var(--ink2);stroke-width:1'
            out.append(line(ax + aw / 2, top + 9, x + wd / 2, low - 9, style))
        stroke = ';stroke:var(--ink);stroke-width:1.5;stroke-dasharray:3 2' if kind == 'extra' else ''
        out.append(f'<rect x="{x}" y="{low - 8}" width="{wd}" height="16" rx="3" style="fill:{fill[kind]}{stroke}"/>')
        out.append(text(x + wd / 2, low + 26, unit, 'soft', 'middle'))
    for k, (x, wd, unit) in enumerate(upper):
        tied = unit.endswith('…')
        out.append(f'<rect x="{x}" y="{top - 8}" width="{wd}" height="16" rx="3" style="fill:{"var(--ink)" if tied else "var(--same)"}"/>')
        out.append(text(x + wd / 2, top - 16, unit, 'soft', 'middle'))
    out.append(text(8, low + 58, '4  a unit that one array of each genome has ties the two (black); the arrays between two ties are paired in order'))
    out.append(text(8, low + 76, '5  a pair is the same length (grey), longer (red) or shorter (blue) than in T2T-CHM13; a ring: no array at that place; a dashed box: an array with no partner in T2T-CHM13'))
    out.append(text(8, low + 94, '6  the same genome read twice, cut up and turned over, says how much of that is not biology'))
    # the map, from the real places of a few thousand units
    mx, my, mw = 760, 46, 400
    mh = mw * cells_y / 400
    out.append(f'<rect x="{mx}" y="{my}" width="{mw}" height="{mh:.0f}" rx="6" style="fill:var(--surface);stroke:var(--grid)"/>')
    out.append(text(mx, 22, '3  each unit goes to its place on the map of T2T-CHM13'))
    rng = np.random.default_rng(20261230)
    for u in rng.choice(len(ux), 2600, replace=False):
        px = mx + ux[u] / 65535 * mw
        py = my + (uy[u] / 65535 * 400 - cell_y0) / cells_y * mh
        out.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="1" style="fill:var(--mute)"/>')
    at = seqs.index('AAAG')
    px, py = mx + ux[at] / 65535 * mw, my + (uy[at] / 65535 * 400 - cell_y0) / cells_y * mh
    # in the empty corner of the map: a unit the map has goes to its own mark, a unit it lacks beside the most alike one
    bx, by = mx + 16, my + 16
    out.append(f'<rect x="{bx}" y="{by}" width="56" height="16" rx="3" style="fill:var(--more-3)"/>')
    out.append(text(bx + 64, by + 12, 'AAAG is on the map: the same mark'))
    out.append(f'<path d="M{bx + 28},{by + 16} C{bx + 28},{py - 40:.0f} {px - 90:.0f},{py - 6:.0f} {px - 7:.1f},{py - 1:.1f}" style="fill:none;stroke:var(--ink);stroke-width:1.2"/>')
    out.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5" style="fill:var(--ink);stroke:var(--surface);stroke-width:2"/>')
    cx2, cy2 = bx, by + 30
    out.append(f'<rect x="{cx2}" y="{cy2}" width="16" height="16" rx="3" style="fill:var(--surface);stroke:var(--ink);stroke-width:1.5;stroke-dasharray:3 2"/>')
    out.append(text(cx2 + 32, cy2 + 12, 'a unit the map lacks: beside the most alike'))
    out.append(text(cx2 + 32, cy2 + 27, 'one, if four bases in five match (a ring);'))
    out.append(text(cx2 + 32, cy2 + 42, 'if none does: "no relative"'))
    qx, qy = px - 44, py - 30
    out.append(f'<path d="M{cx2 + 8},{cy2 + 16} C{cx2 + 8},{qy - 30:.0f} {qx - 70:.0f},{qy:.0f} {qx - 7:.1f},{qy:.1f}" style="fill:none;stroke:var(--ink);stroke-width:1.2;stroke-dasharray:3 2"/>')
    out.append(f'<circle cx="{qx:.1f}" cy="{qy:.1f}" r="5" style="fill:var(--surface);stroke:var(--ink);stroke-width:1.5"/>')
    out.append('</svg>')
    return '\n'.join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='the folder the steps before this one wrote to')
    ap.add_argument('site', help="the site's folder (docs)")
    ap.add_argument('--genomes', required=True, help='the table of genomes, T2T-CHM13 first')
    ap.add_argument('--sizes', required=True, help="T2T-CHM13's sequence names and lengths")
    ap.add_argument('--assemblies', help='the folder prepare.py wrote: its NAME.turned.tsv says which chromosome a record with too few paired arrays is of')
    ap.add_argument('--title', default='Genomes on one map of tandem repeats')
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    genomes = read_genomes(args.genomes)
    for k, g in enumerate(genomes):
        g['row'] = k                          # its line in the table: the small maps keep the table's order
    there = [g for g in genomes if os.path.exists(os.path.join(args.out, g['name'] + '.arrays.npz'))
             and (g is genomes[0] or os.path.exists(os.path.join(args.out, g['name'] + '.loci.npz')))]
    not_there = []
    for g in genomes:
        if g not in there:
            print(f'{g["name"]}: not placed and paired yet; left out of the page', file=sys.stderr)
            not_there.append({k: g.get(k, '') for k in ('name', 'label', 'person', 'population', 'haplotype', 'role', 'floor', 'row')})
    genomes = there
    sizes = {}
    with open(args.sizes) as handle:
        for line in handle:
            f = line.split()
            if len(f) >= 2:
                sizes[f[0]] = int(f[1])

    # ------------------------------------------------------------ the map: its units, their places and families
    seqs = []
    with open(os.path.join(args.work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            seqs.append(line.rstrip('\n').rsplit('\t', 1)[1])
    n_map = len(seqs)
    with open(os.path.join(args.work, 'units.layout.tsv')) as handle:
        head = handle.readline().rstrip('\n').split('\t')
    lay = np.loadtxt(os.path.join(args.work, 'units.layout.tsv'), skiprows=1, delimiter='\t')
    x, y = lay[:, head.index('x')], lay[:, head.index('y')]
    fam_map = lay[:, head.index('family')].astype(np.int64)
    # the same scaling as the T2T page's first view (scripts/map/page.py), so that an island is where it is there
    span = max(x.max() - x.min(), y.max() - y.min())
    x0, y0 = (x.max() + x.min()) / 2 - span / 2, (y.max() + y.min()) / 2 - span / 2
    place = lambda v, lo: np.clip(np.round((v - lo) / span * 65535), 0, 65535)       # noqa: E731
    ux, uy = place(x, x0).astype(np.uint16), (65535 - place(y, y0)).astype(np.uint16)
    cx = np.minimum(ux.astype(np.int64) * CELLS_X // 65536, CELLS_X - 1)
    cy_all = uy.astype(np.int64) * CELLS_X // 65536
    cy0, cy1 = int(cy_all.min()), int(cy_all.max())
    cells_y = cy1 - cy0 + 1
    ucell = (cy_all - cy0) * CELLS_X + cx
    n_cells = CELLS_X * cells_y
    groups = json.load(open(os.path.join(args.work, 'groups.json')))
    n_fam = len(groups['names'])
    ulen = np.array([len(s) for s in seqs], np.int64)
    new_root, new_how, new_family, new_length = read_new_units(os.path.join(args.out, 'units.new.tsv'))
    top = max([n_map - 1] + list(new_root))
    root = np.arange(top + 1, dtype=np.int64)
    how = np.zeros(top + 1, np.int8)                       # 0: a unit of the map; 1: alike to one; 2: no relative
    family = np.zeros(top + 1, np.int64)
    length = np.zeros(top + 1, np.int64)
    family[:n_map], length[:n_map] = fam_map, ulen
    for u in new_root:
        root[u], how[u], family[u], length[u] = new_root[u], new_how[u], new_family[u], new_length[u]
    say(f'the map: {n_map:,} units in {n_fam - 1:,} families; {len(new_root):,} more units from the other genomes')

    # ------------------------------------------------------------ T2T-CHM13's own arrays, in the order of its chromosomes
    stage = genomes[0]['name']
    t = np.load(os.path.join(args.out, stage + '.arrays.npz'))
    t_records = [str(r) for r in t['records']]
    chrom_order = sorted(range(len(t_records)), key=lambda r: natural(t_records[r]))
    rank = np.empty(len(t_records), np.int64)
    rank[chrom_order] = np.arange(len(t_records))
    order = np.lexsort((t['end'], t['start'], rank[t['rec']]))
    n = len(order)
    t_rank = rank[t['rec']][order]
    t_unit, t_start, t_bp, t_period = t['unit'][order].astype(np.int64), t['start'][order], t['bp'][order], t['period'][order]
    chroms = []
    bin_first = 0
    for k, r in enumerate(chrom_order):
        mine = np.flatnonzero(t_rank == k)
        bins = -(-sizes[t_records[r]] // BIN)
        chroms.append({'name': t_records[r], 'size': sizes[t_records[r]], 'first': int(mine[0]) if len(mine) else 0, 'count': int(len(mine)),
                       'binFirst': bin_first, 'bins': int(bins)})
        bin_first += bins
    n_bins = bin_first
    bin_first_of = np.array([c['binFirst'] for c in chroms], np.int64)
    rank_of_record = {t_records[r]: k for k, r in enumerate(chrom_order)}

    is_autosome = np.array([bool(re.fullmatch(r'chr\d+', c['name'])) for c in chroms] + [False])

    def tables(unit, rec_rank, pos, start, end, bp, rec_for_cover, said):
        """One genome's tables of bases in arrays: by cell of the map, by family (on all its records, and on those that are
        chromosomes 1 to 22), by stretch of T2T's chromosomes."""
        ok = unit >= 0
        u = unit[ok]
        cell = np.bincount(ucell[root[u]], weights=bp[ok], minlength=n_cells)
        fam_n = np.bincount(family[u], minlength=n_fam)
        n_rec = int(rec_for_cover.max()) + 1
        by_record = covered_by(family[u] * n_rec + rec_for_cover[ok], start[ok], end[ok], n_fam * n_rec).reshape(n_fam, n_rec)
        fam_bp = by_record.sum(axis=1)
        # a record is of the chromosome most of its arrays were carried to (20 or more of them); one with fewer is of none
        votes = np.zeros((n_rec, len(chroms)), np.int64)
        carried = rec_rank >= 0
        np.add.at(votes, (rec_for_cover[carried], rec_rank[carried]), 1)
        major = np.where(votes.max(axis=1) >= 20, votes.argmax(axis=1), -1)
        for r in np.flatnonzero(major < 0):                  # else of the chromosome its sequence was laid on when it was turned, or cut from
            major[r] = said.get(r, -1)
        fam_bp_auto = by_record[:, is_autosome[major]].sum(axis=1)
        placed = (rec_rank >= 0) & (pos >= 0)
        b = bin_first_of[rec_rank[placed]] + np.minimum(pos[placed] // BIN, np.array([c['bins'] for c in chroms])[rec_rank[placed]] - 1)
        bins = np.bincount(b, weights=bp[placed], minlength=n_bins)
        return cell, fam_n, fam_bp, bins, int(bp[~placed].sum()), fam_bp_auto, major

    five = {k for k, c in enumerate(chroms) if c['name'] in FIVE}
    of_alpha = np.array([bool(label) and label.startswith('alpha satellite') for label in groups['labels']])

    def short_arms(unit, rec, start, end, bp, records, major, rec_rank, paired):
        """The short arms of chr13, chr14, chr15, chr21 and chr22 in one genome: the bases in arrays of each family there, each base
        once, and how many of its paired arrays there have their partner on another chromosome of T2T-CHM13. A record's short arm
        is what lies before its largest array of alpha satellite, which is the map's sign for a centromere.
        paired: for each array whether it has a partner, or None for T2T-CHM13 itself."""
        fam = np.where(unit >= 0, family[np.maximum(unit, 0)], 0)
        out = {'centromere': {}, 'held': np.zeros(n_fam, np.int64), 'paired': 0, 'partner_elsewhere': 0, 'partner_on_another_of_the_five': 0}
        for r, name in enumerate(records):
            if int(major[r]) not in five:
                continue
            mine = np.flatnonzero(rec == r)
            alpha = mine[of_alpha[fam[mine]]]
            if not len(alpha):
                continue
            first = int(start[alpha[np.argmax(bp[alpha])]])
            out['centromere'][name] = first
            arm = mine[end[mine] < first]
            if len(arm):
                out['held'] += covered_by(fam[arm], start[arm].astype(np.int64), end[arm].astype(np.int64), n_fam)
            if paired is not None:
                pairs = arm[paired[arm]]
                elsewhere = rec_rank[pairs] != major[r]
                out['paired'] += int(len(pairs))
                out['partner_elsewhere'] += int(elsewhere.sum())
                out['partner_on_another_of_the_five'] += int(np.isin(rec_rank[pairs][elsewhere], list(five)).sum())
        return out

    columns = {}
    arms = {}
    cell_bp, fam_n, fam_bp, bin_bp, fam_bp_auto = [], [], [], [], []
    out_genomes = []
    kept = {}
    for gi, g in enumerate(genomes):
        name = g['name']
        a = np.load(os.path.join(args.out, name + '.arrays.npz'))
        unit = a['unit'].astype(np.int64)
        records = [str(r) for r in a['records']]
        entry = {k: g.get(k, '') for k in ('name', 'label', 'person', 'population', 'group', 'haplotype', 'assembly', 'source', 'terms', 'role', 'note', 'floor', 'from', 'paper', 'doi', 'row', 'read', 'gaps_are', 'gaps_said')}
        if gi == 0:
            rec_rank = rank[a['rec']]
            pos = (a['start'] + a['end']) // 2
        else:
            z = np.load(os.path.join(args.out, name + '.loci.npz'))
            z_records = [str(r) for r in z['t2t_records']]
            to_rank = np.array([rank_of_record[r] for r in z_records] + [-1], np.int64)
            rec_rank = to_rank[z['t2t_rec']]
            pos = z['t2t_pos']
            # for each array of T2T, what stands at its place in this genome
            partner = z['of_t2t_partner'][order]
            kind = z['of_t2t_kind'][order].astype(np.uint8)
            has = partner >= 0
            delta = np.zeros(n, np.int64)
            delta[has] = a['bp'][partner[has]] - t_bp[has]
            packed = np.clip(delta, -FAR, FAR).astype(np.int16)
            packed[kind == 0] = NOT_TIED
            packed[kind == 1] = NOTHING
            far = np.flatnonzero(has & (np.abs(delta) > FAR))
            alone = np.flatnonzero((z['partner'] < 0) & (unit >= 0))          # this genome's arrays that have no partner in T2T
            # a pair whose array in this genome lies in a stretch that runs the other way there (an inversion): the detector read
            # its other strand, and it does not read the two strands alike. Kept as one more bit beside the kind.
            turn = np.zeros(n, np.int8)
            turn[has] = z['turn'][partner[has]]
            turned = has & (turn < 0)
            stretches = []
            for k, c in enumerate(chroms):
                at = np.flatnonzero(turned[c['first']:c['first'] + c['count']]) + c['first']
                if not len(at):
                    continue
                for part in np.split(at, np.flatnonzero(np.diff(t_start[at].astype(np.int64)) > TURNED_GAP) + 1):
                    if len(part) >= 5:
                        stretches.append([c['name'], int(t_start[part[0]]), int(t_start[part[-1]] + t_bp[part[-1]] - 1), int(len(part))])
            columns[f'd{gi}'] = ('i16', packed)
            columns[f'k{gi}'] = ('u8', kind | (turned.astype(np.uint8) << 3))
            columns[f'far{gi}'] = ('i32', np.concatenate([far, delta[far]]).astype(np.int32))
            columns[f'x{gi}u'] = ('u32', root[unit[alone]].astype(np.uint32))
            columns[f'x{gi}b'] = ('u32', a['bp'][alone].astype(np.uint32))
            columns[f'x{gi}c'] = ('u8', np.where(rec_rank[alone] >= 0, rec_rank[alone], 255).astype(np.uint8))
            columns[f'x{gi}p'] = ('u32', np.maximum(pos[alone], 0).astype(np.uint32))
            # what lone_check.py read in T2T-CHM13's sequence at the place of each such array: 0 not looked at, 1 the repeat is there
            # about as long, 2 there and shorter, 3 hardly there
            path = os.path.join(args.out, name + '.lone.npz')
            read = np.load(path)['at_its_place'][alone].astype(np.int64) if os.path.exists(path) else np.zeros(len(alone), np.int64)
            between = z['kind'][alone] == 1
            columns[f'x{gi}f'] = ('u8', (how[unit[alone]] | (between << 2) | (read << 3)).astype(np.uint8))
            entry['no_partner'] = {'between_ties': int(between.sum()), 'looked_at': int((read > 0).sum()), 'there_about_as_long': int((read == 1).sum()),
                                   'there_shorter': int((read == 2).sum()), 'hardly_there': int((read == 3).sum()),
                                   'bases_between_ties': int(a['bp'][alone][between].sum()), 'bases_hardly_there': int(a['bp'][alone][read == 3].sum()),
                                   'by_length': [[lo, hi, int((between & (a['bp'][alone] >= lo) & (a['bp'][alone] < hi)).sum()),
                                                  int(((read == 3) & (a['bp'][alone] >= lo) & (a['bp'][alone] < hi)).sum())]
                                                 for lo, hi in ((0, 50), (50, 200), (200, 1000), (1000, 10_000), (10_000, 10 ** 9))]}
            columns[f'x{gi}m'] = ('u16', family[unit[alone]].astype(np.uint16))
            same_len = has & (delta == 0)
            kept[gi] = {'kind': kind, 'delta': delta, 'unit': unit, 'partner_of_own': z['partner'], 'bp': a['bp']}
            # a chromosome of T2T-CHM13 that this genome has none of (a maternal haplotype has no chrY), as loci.py found
            entry['lacks'] = sorted((str(r) for r in z['absent']), key=natural) if 'absent' in z.files else []
            there = ~np.isin(t_rank, [k for k, c in enumerate(chroms) if c['name'] in entry['lacks']])
            t_bp_g = np.where(there, t_bp, 0)                # T2T's bases in arrays, as this genome is set beside them
            if g.get('role') == 'control':
                # what the page shows for a genome that is the same genome: bases in arrays by square of the map (a square with those
                # within SMOOTH of it, as the page counts), by stretch of chromosome and by family, in T2T's arrays and in this one's
                def apart(key_t, key_x, size, least, smooth=False):
                    sum_t = np.bincount(key_t, weights=t_bp_g, minlength=size)
                    sum_c = np.bincount(key_t[has], weights=(t_bp[has] + delta[has]), minlength=size) + np.bincount(key_x, weights=a['bp'][alone][:len(key_x)], minlength=size)
                    if smooth:
                        sum_t, sum_c = box(sum_t.reshape(cells_y, CELLS_X)).ravel(), box(sum_c.reshape(cells_y, CELLS_X)).ravel()
                    big = sum_t >= least
                    off = np.abs(np.log2((sum_c[big] + 1) / (sum_t[big] + 1)))
                    return {'counted': int(big.sum()), 'median': round(float(np.median(off)), 4), 'p90': round(float(np.percentile(off, 90)), 4),
                            'p95': round(float(np.percentile(off, 95)), 4), 'p99': round(float(np.percentile(off, 99)), 4)}
                placed_x = (rec_rank[alone] >= 0) & (pos[alone] >= 0)
                x_bp, x_rank = a['bp'][alone][placed_x], rec_rank[alone][placed_x]
                x_from = np.maximum(1, pos[alone][placed_x] - x_bp // 2)
                sum_t = shared_out(t_rank, t_start, t_bp, t_bp_g, chroms, n_bins)
                sum_c = (shared_out(t_rank[has], t_start[has], t_bp[has], (t_bp + delta)[has], chroms, n_bins)
                         + shared_out(x_rank, x_from, x_bp, x_bp, chroms, n_bins))
                loose = float(a['bp'][(z['t2t_pos'] < 0)].sum()) > 0.01 * float(a['bp'].sum())
                lost = (kind == 0) | ((kind == 1) & loose)
                untied_t = shared_out(t_rank[lost], t_start[lost], t_bp[lost], t_bp[lost], chroms, n_bins)
                # what a megabase of the same genome differs by, over the megabases the page compares one by one: not those in which
                # satellites hold most of T2T's bases in arrays (a run of those is compared as a whole), and not those it leaves empty
                long_t = shared_out(t_rank[t_bp >= SATELLITE], t_start[t_bp >= SATELLITE], t_bp[t_bp >= SATELLITE], t_bp_g[t_bp >= SATELLITE], chroms, n_bins)
                extras_c = shared_out(x_rank, x_from, x_bp, x_bp, chroms, n_bins)
                big = (sum_t >= 10_000) & ~(long_t > 0.5 * sum_t) & ~((extras_c == 0) & (untied_t > 0.5 * sum_t))
                off = np.abs(np.log2((sum_c[big] + 1) / (sum_t[big] + 1)))
                entry['measured_floor'] = {
                    'cell': apart(ucell[root[t_unit]], ucell[root[unit[alone]]], n_cells, 10_000, smooth=True),
                    'fam': apart(family[t_unit], family[unit[alone]], n_fam, 100_000),
                    'bin': {'counted': int(big.sum()), 'median': round(float(np.median(off)), 4), 'p90': round(float(np.percentile(off, 90)), 4),
                            'p95': round(float(np.percentile(off, 95)), 4), 'p99': round(float(np.percentile(off, 99)), 4)},
                    'pairs': int(has.sum()), 'pairs_that_differ_in_length': int((has & (delta != 0)).sum()),
                    'pairs_that_differ_by_a_unit': int((has & (np.abs(delta) >= t_period)).sum())}
            entry['turned'] = {'pairs': int(turned.sum()), 'differ': int((turned & (delta != 0)).sum()), 'same_unit': int((turned & (kind == 2)).sum()),
                               'pairs_the_same_way': int((has & ~turned).sum()), 'differ_the_same_way': int((has & ~turned & (delta != 0)).sum()),
                               'same_unit_the_same_way': int((has & ~turned & (kind == 2)).sum()), 'stretches': stretches}
            entry['of_t2t'] = {
                'not_tied': int((kind == 0).sum()), 'nothing_at_its_place': int((kind == 1).sum()), 'same_unit': int((kind == 2).sum()),
                'unit_alike': int((kind == 3).sum()), 'read_another_way': int((kind == 4).sum()),
                'same_length': int(same_len.sum()), 'longer': int((has & (delta > 0)).sum()), 'shorter': int((has & (delta < 0)).sum()),
                'same_unit_same_length': int((same_len & (kind == 2)).sum())}
            zk = z['kind']
            entry['own'] = {'not_tied': int((zk == 0).sum()), 'nothing_at_its_place': int((zk == 1).sum()), 'same_unit': int((zk == 2).sum()),
                            'unit_alike': int((zk == 3).sum()), 'read_another_way': int((zk == 4).sum())}
        c, fn, fb, b, unplaced, fb_auto, major = tables(unit, rec_rank, pos, a['start'], a['end'], a['bp'], a['rec'].astype(np.int64),
                                                       said_chromosome(args, name, records, rank_of_record))
        cell_bp.append(c)
        fam_n.append(fn)
        fam_bp.append(fb)
        fam_bp_auto.append(fb_auto)
        bin_bp.append(b)
        entry['records_of_no_chromosome'] = int((major < 0).sum())
        if g['role'] in ('stage', 'genome'):                 # a control cut in pieces or left in contigs has no whole short arm
            arms[name] = short_arms(unit, a['rec'].astype(np.int64), a['start'].astype(np.int64), a['end'].astype(np.int64), a['bp'].astype(np.int64), records, major,
                                    rec_rank, None if gi == 0 else z['partner'] >= 0)
        mine = unit[unit >= 0]
        entry.update(
            arrays=int(len(unit)), left_out=int((unit < 0).sum()), records=len(records),
            bases_each_once=sum(covered(a['start'][a['rec'] == r], a['end'][a['rec'] == r]) for r in range(len(records))),
            bases_summed=int(a['bp'].sum()), bases_not_placed_on_t2t=unplaced, loose=bool(unplaced > 0.01 * a['bp'].sum()),
            placed={'same': int((how[mine] == 0).sum()), 'alike': int((how[mine] == 1).sum()), 'none': int((how[mine] == 2).sum())},
            distinct_units=int(len(np.unique(mine))), units_not_on_the_map=int(len(np.unique(mine[mine >= n_map]))))
        out_genomes.append(entry)
        say(f'{name}: {entry["arrays"]:,} arrays, {entry["bases_each_once"] / 1e6:.1f} Mb in arrays')

    # a start is kept as the distance from the start before it on the same chromosome: small numbers pack better
    t_step = t_start.astype(np.int64).copy()
    for c in chroms:
        t_step[c['first'] + 1:c['first'] + c['count']] = np.diff(t_start[c['first']:c['first'] + c['count']].astype(np.int64))
    columns.update({
        'ufam': ('u16', fam_map.astype(np.uint16)), 'ulen': ('u16', np.minimum(ulen, 65535).astype(np.uint16)), 'ucell': ('u32', ucell.astype(np.uint32)),
        't_unit': ('u32', t_unit.astype(np.uint32)), 't_step': ('u32', t_step.astype(np.uint32)), 't_bp': ('u32', t_bp.astype(np.uint32)),
        't_period': ('u16', t_period.astype(np.uint16)),
    })
    short = ulen <= SHORT_UNIT
    columns['useq'] = ('u8', np.frombuffer(''.join(s for s, k in zip(seqs, short) if k).encode(), np.uint8))
    columns['uoff'] = ('u32', np.r_[0, np.cumsum(np.where(short, ulen, 0))].astype(np.uint32))

    # ------------------------------------------------------------ the families, and where their names stand on the map
    fam_units = np.bincount(fam_map, minlength=n_fam)
    labels = []
    for e in groups['families']:
        if not e['label']:
            continue
        mine = np.flatnonzero(fam_map == e['id'])
        mx, my = np.average(x[mine]), np.average(y[mine])
        near = mine[np.argmin((x[mine] - mx) ** 2 + (y[mine] - my) ** 2)]
        labels.append({'id': e['id'], 'name': e['label'], 'x': round(float((x[near] - x0) / span), 5), 'y': round(float(1 - (y[near] - y0) / span), 5)})
    described = {e['id']: {'label': e['label'], 'about': e['about']} for e in groups['families']}

    # ------------------------------------------------------------ what the steps before this one counted
    def load(name):
        path = os.path.join(args.out, name)
        return json.load(open(path)) if os.path.exists(path) else None

    # how long placing took, added up over the runs that placed units (a unit is placed once)
    took_path, runs = os.path.join(args.out, 'placing.took.tsv'), None
    if os.path.exists(took_path):
        with open(took_path) as handle:
            rows = [line.rstrip('\n').split('\t') for line in handle][1:]
        runs = {'runs': len(rows), 'units': sum(int(r[1]) for r in rows), 'search': round(sum(float(r[2]) for r in rows)), 'reading': round(sum(float(r[3]) for r in rows)),
                'pairs': sum(int(r[4]) for r in rows)}

    data = os.path.join(args.site, 'genomes')
    os.makedirs(data, exist_ok=True)
    for old in os.listdir(data):
        if old.endswith('.bin') or old == 'meta.json':
            os.remove(os.path.join(data, old))
    files = {}
    for name, (_, values) in columns.items():
        packed = gzip.compress(np.ascontiguousarray(values).tobytes(), 9, mtime=0)
        with open(os.path.join(data, name + '.bin'), 'wb') as handle:
            handle.write(packed)
        files[name] = len(packed)
    # the grey of "the same": what the controls named for it in the table differ by from T2T-CHM13 (95 squares in 100 of the map differ
    # by less); with several, the widest of them, so that a difference shown is beyond what any of them shows
    controls = [e for e in out_genomes if e.get('role') == 'control' and 'measured_floor' in e]
    setting = [e for e in controls if e.get('floor') == 'yes'] or controls
    amount_floor = {view: round(max(0.01, max(e['measured_floor'][view]['p95'] for e in setting)), 4) if setting else 0.01 for view in ('cell', 'bin', 'fam')}
    names = ' and '.join(e['label'] for e in setting)
    shown = {'amountFloor': amount_floor, 'smooth': SMOOTH, 'allelesFloor': 0.0, 'satellite': SATELLITE,
             'floorNote': {'amount': 'grey: no further from T2T-CHM13 than its own controls are' if setting else 'grey: within 1 in 100',
                           'alleles': 'grey: none', 'only': 'grey: none'},
             'floorSetBy': names,
             'controls': [{'label': e['label'], 'differ': e['measured_floor']['pairs_that_differ_in_length'] / max(1, e['measured_floor']['pairs'])} for e in controls]}
    measured = MS.measure(out_genomes, kept, {'chrom': t_rank, 'bp': t_bp, 'period': t_period, 'unit': t_unit, 'family': fam_map[t_unit]},
                          {'n_map': n_map, 'family': family, 'how': how, 'length': length, 'root': root}, groups['names'], groups['labels'], chroms, fam_bp, fam_bp_auto)
    gaps_into(out_genomes, measured, load('gaps.json'), chroms, groups, arms)

    def only_shown(name):
        """A file with one entry for each genome a step was run on: the entries of the genomes on this page, in the page's order
        (the file has them in the order the step happened to be run)."""
        entries = load(name) or {}
        return {e['name']: entries[e['name']] for e in out_genomes if e['name'] in entries}

    def no_clock(entry, keep=False):
        """What a step counted, without the seconds it took: those are never the same twice, and the page has them once, added up (runs)."""
        return entry if keep or not entry else {k: v for k, v in entry.items() if k not in ('took', 'seconds')}

    named = (load('alleles.json') or {}).get('named')
    meta = {
        'notThere': not_there,                # genomes of the table that are not on the page: their place among the small maps is kept
        'shown': shown, 'measured': measured, 'starts': places_to_start(out_genomes, kept, measured, named, t_bp, t_period, chroms),
        'title': args.title, 'n': n, 'nUnits': n_map, 'nFamilies': n_fam - 1, 'chroms': chroms, 'bin': BIN, 'nBins': n_bins,
        'cellsX': CELLS_X, 'cellsY': cells_y, 'cellY0': cy0, 'far': FAR, 'notTied': NOT_TIED, 'nothing': NOTHING, 'shortUnit': SHORT_UNIT,
        'genomes': out_genomes, 'families': groups['names'], 'familyLabels': groups['labels'], 'familyUnits': fam_units.tolist(),
        'familyBases': [int(b) for b in fam_bp[0]],          # T2T-CHM13's bases in arrays of each family, each base once
        'described': described, 'labels': labels,
        'columns': {name: kind for name, (kind, _) in columns.items()}, 'files': files,
        'floors': {e['name']: load(f'floor.{e["name"]}.json') for e in out_genomes if e['role'] == 'control' and load(f'floor.{e["name"]}.json')},
        'placing': no_clock(load('placing.json'), keep=not runs), 'placingRuns': runs, 'loci': only_shown('loci.json'), 'lociCheck': only_shown('loci_check.json'),
        'loneCheck': only_shown('lone_check.json'),
        'holdOut': no_clock(load('hold_out.json')), 'own': load('own.json'), 'alleles': load('alleles.json'),
    }
    with open(os.path.join(data, 'meta.json'), 'w') as handle:
        json.dump(meta, handle, separators=(',', ':'))
    blocks = WD.sections(meta)
    with open(os.path.join(data, 'README.md'), 'w') as handle:
        handle.write(WD.readme(meta, blocks))
    for name in ('page.js', 'page.css'):
        shutil.copyfile(os.path.join(HERE, name), os.path.join(data, name))
    page = open(os.path.join(HERE, 'page.html')).read().replace('__TITLE__', args.title)
    steps = '<ol class="steps">' + ''.join(f'<li><b>{WD._inline_html(title)}</b> {WD._inline_html(text)}</li>' for title, text in WD.STEPS) + '</ol>'
    page = page.replace('__MADE__', drawing(ux, uy, seqs, cy0, cells_y) + steps).replace('__LEDE__', WD._inline_html(WD.lede(meta)))
    page = page.replace('__MEASURED__', WD.html(blocks)).replace('__LIMITS__', WD.html(WD.limits(meta))).replace('__SOURCES__', WD.html(WD.sources(meta)))
    with open(os.path.join(args.site, 'genomes.html'), 'w') as handle:
        handle.write(page)
    total = sum(files.values())
    say(f'{len(files)} columns, {total / 1e6:.1f} MB; the page is {os.path.join(args.site, "genomes.html")}')


if __name__ == '__main__':
    main()
