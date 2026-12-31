#!/usr/bin/env python3
"""Give every tandem repeat array of other genomes its place on the map of T2T-CHM13.

  python3 scripts/samples/place_genomes.py WORK OUT NAME=ARRAYS.tsv [NAME=ARRAYS.tsv ...]
  python3 scripts/samples/place_genomes.py WORK OUT --table scripts/samples/genomes.tsv --runs RUNS
  python3 scripts/samples/place_genomes.py WORK OUT T2T=hs1.arrays.tsv --own
  python3 scripts/samples/place_genomes.py WORK OUT T2T=hs1.arrays.tsv --hold-out chr4,chr13,chr19,chrX
  python3 scripts/samples/place_genomes.py WORK OUT NAME=ARRAYS.tsv --check 500

WORK is the folder the map was built in; nothing in it is changed. Each
ARRAYS.tsv is what scripts/tandem.py printed for one assembly (plain or .gz),
and NAME is what that assembly is called from here on. OUT is any folder.

The map is the stage and is not laid out again. Every array of every genome
is placed by its unit, read as a circle with no strand:

  the same unit   the map has that very unit: the array is on that mark.
  alike           the map does not have it, and it is 0.8 alike or more to
                  units of the map: it takes the family most of its links go
                  to and the place of the most alike unit of that family.
  no relative     no unit of the map is 0.8 alike to it.

That is what scripts/map/place.py does for one sequence, by the same code
(stage.py). A unit that several genomes have is placed once.

Writes to OUT:

  units.new.tsv      one line per unit that the map does not have, numbered on
                     from the map's own units: how it was placed, how alike,
                     its family, the unit of the map it was placed on
  NAME.arrays.npz    one row per array of that genome: its record, bounds,
                     measures and its unit's number
  placing.json       what was counted, and how long each part took
  placing.took.tsv   one line for each run that placed units: how many, and
                     the seconds it took to find their nearest units and to
                     read the pairs base against base

The tests, which need T2T-CHM13's own table of arrays:

  --own         every array of the genome the map was made from must come
                back to its own mark.
  --hold-out    the units that only the named records have are taken off the
                stage and placed as if new; the family each gets is set
                beside the family it has on the map. Written to
                OUT/hold_out.json.
  --check N     N units that the map does not have are also put through
                place.py's own search, and the two lists of nearest units
                are set side by side.
  --backwards N of the units that were placed, N of each class of length are
                read backwards and placed again: how often the family is
                reached by what the unit is made of alone.

Needs numpy and a C compiler, and about 6 GB of memory.
"""
import argparse
import gzip
import json
import multiprocessing
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stage as S  # noqa: E402
from stage import canonical  # noqa: E402

CHUNK = 20_000                      # units placed between two writes of units.new.tsv
CLASSES = ((1, 12), (13, 19), (20, 39), (40, 99), (100, 100_000))
NEW_COLUMNS = ['unit', 'length', 'placed', 'alike', 'family', 'map_unit', 'links', 'links_to_family', 'nearest_family', 'other_links', 'sequence']
WORDS = {'same': 'the same unit', 'alike': 'alike', 'none': 'no relative'}


def read_table(path):
    """What tandem.py printed: the header's columns, and the rows."""
    opened = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    with opened as handle:
        head = handle.readline().rstrip('\n').split('\t')
        rows = [line.rstrip('\n').split('\t') for line in handle if not line.startswith('#')]
    return {c: i for i, c in enumerate(head)}, rows


def canonical_all(seqs, known, pool):
    """Fill known (a dict) with the name of every sequence it does not yet hold."""
    todo = sorted({s for s in seqs if s not in known})
    if todo:
        for s, name in zip(todo, pool.map(canonical, todo, chunksize=2000)):
            known[s] = name


def read_new(path):
    """units.new.tsv as it stands: {sequence: row}, in the file's order."""
    out = {}
    if os.path.exists(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            for line in handle:
                f = line.rstrip('\n').split('\t')
                if len(f) == len(head):
                    out[f[-1]] = dict(zip(head, f))
    return out


def as_row(number, seq, r):
    return [number, len(seq), r['how'], f'{r["alike"]:.3f}', r['family'], r['unit'], r['links'], r['links_family'],
            r.get('nearest_family', ''), json.dumps(r['others'], separators=(',', ':')), seq]


def place_new(stage, seqs, path, first_number, say, took):
    """Place units the map does not have, a chunk at a time, adding each chunk's answers to the file at path."""
    have = read_new(path)
    todo = [s for s in seqs if s not in have]
    fresh = not os.path.exists(path)
    with open(path, 'a') as handle:
        if fresh:
            handle.write('\t'.join(NEW_COLUMNS) + '\n')
        for at in range(0, len(todo), CHUNK):
            part = todo[at:at + CHUNK]
            clock = time.time()
            candidates = stage.nearest(part)
            took['search'] = took.get('search', 0) + time.time() - clock
            clock = time.time()
            scores = stage.read(part, candidates)
            took['reading'] = took.get('reading', 0) + time.time() - clock
            took['pairs'] = took.get('pairs', 0) + sum(len(c) for c in candidates)
            took['units'] = took.get('units', 0) + len(part)
            for seq, cand, score in zip(part, candidates, scores):
                r = settle(stage, cand, score)
                row = as_row(first_number + len(have), seq, r)
                have[seq] = dict(zip(NEW_COLUMNS, map(str, row)))
                handle.write('\t'.join(map(str, row)) + '\n')
            handle.flush()
            say(f'{min(len(todo), at + CHUNK):,} of {len(todo):,} new units placed')
    return have


def settle(stage, cand, score):
    """One unit's answer from how alike it is to each of its candidates: the last lines of place.py's Map.place."""
    best = int(np.argmax(score))
    tied = [(s, v) for s, v in zip(score, cand) if s >= stage.linked]
    if not tied:
        return {'how': 'none', 'unit': int(cand[best]), 'alike': round(float(score[best]), 3), 'family': 0,
                'nearest_family': int(stage.family[cand[best]]), 'links': 0, 'links_family': 0, 'others': []}
    tally = {}
    for s, v in tied:
        f = int(stage.family[v])
        n, top, unit = tally.get(f, (0, 0.0, -1))
        tally[f] = (n + 1, max(top, s), v if s > top else unit)
    real = {f: t for f, t in tally.items() if f > 0}
    f = max(real or tally, key=lambda f: (tally[f][0], tally[f][1]))
    n, top, unit = tally[f]
    return {'how': 'alike', 'unit': int(unit), 'alike': round(float(top), 3), 'family': f, 'links': len(tied), 'links_family': n,
            'others': sorted(([g, t[0]] for g, t in tally.items() if g != f), key=lambda item: -item[1])}


def by_length(lengths):
    return np.searchsorted([c[0] for c in CLASSES], lengths, side='right') - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='folder to write to')
    ap.add_argument('genomes', nargs='*', metavar='NAME=ARRAYS.tsv', help='a name and the table tandem.py printed for that assembly')
    ap.add_argument('--table', help='in place of naming each genome: the table of genomes (genomes.tsv); with --runs')
    ap.add_argument('--runs', help='with --table: the folder that holds NAME.arrays.tsv for each genome of the table (detect.py writes them)')
    ap.add_argument('--own', action='store_true', help="test: the genome is the map's own, and every array must come back to its mark")
    ap.add_argument('--hold-out', metavar='RECORDS', help='test: take the units only these records have (comma-separated) off the stage and place them as new')
    ap.add_argument('--check', type=int, metavar='N', help="put N new units through place.py's own search as well and compare")
    ap.add_argument('--backwards', type=int, metavar='N', help='read N placed units of each class of length backwards and place those')
    ap.add_argument('--seed', type=int, default=20261230)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:7.1f} s] {text}', file=sys.stderr, flush=True)

    genomes = []
    for g in args.genomes:
        name, _, path = g.partition('=')
        if not path:
            ap.error(f'{g}: give each genome as NAME=ARRAYS.tsv')
        genomes.append((name, path))
    if args.table:
        if not args.runs:
            ap.error('--table needs --runs, the folder of the tables tandem.py printed')
        with open(args.table) as handle:
            lines = [line.rstrip('\n').split('\t') for line in handle if line.strip() and not line.startswith('#')]
        for row in lines[1:]:
            path = os.path.join(args.runs, row[0] + '.arrays.tsv')
            if os.path.exists(path):
                genomes.append((row[0], path))
            else:
                print(f'{row[0]}: no table of arrays in {args.runs}; left out', file=sys.stderr)
    if not genomes:
        ap.error('name the genomes, or give --table and --runs')
    if (args.own or args.hold_out) and len(genomes) != 1:
        ap.error("the tests take one genome: the map's own table of arrays")

    took = {}
    clock = time.time()
    stage = S.Stage(args.work, say)
    n_map = len(stage.units)
    took['loading the map'] = time.time() - clock
    say(f'the stage: {n_map:,} units')

    # ------------------------------------------------------------ the arrays, and their units by name
    if args.own or args.hold_out:
        names = {}
        with multiprocessing.Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
            col, rows = read_table(genomes[0][1])
            canonical_all([r[col['consensus']] for r in rows if not set(r[col['consensus']]) - set('ACGT')], names, pool)
        say(f'{genomes[0][0]}: {len(rows):,} arrays read')
        if args.own:
            own_test(stage, (genomes[0][0], col, rows), names, args, say)
        else:
            hold_out_test(stage, (genomes[0][0], col, rows), names, args, say, took)
        return

    # One table is held at a time: of each genome only its numbers and each array's unit by name are kept.
    kept = []
    wanted, seen = [], set()
    clock = time.time()
    with multiprocessing.Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        for name, path in genomes:
            col, rows = read_table(path)
            names = {}
            canonical_all([r[col['consensus']] for r in rows if not set(r[col['consensus']]) - set('ACGT')], names, pool)
            records, rec_of, rec = [], {}, np.empty(len(rows), np.int32)
            units = []
            for i, r in enumerate(rows):
                if r[0] not in rec_of:
                    rec_of[r[0]] = len(records)
                    records.append(r[0])
                rec[i] = rec_of[r[0]]
                u = names.get(r[col['consensus']])
                units.append(u)
                if u is not None and u not in stage.index and u not in seen:
                    seen.add(u)
                    wanted.append(u)
            numbers = dict(
                records=np.array(records), rec=rec,
                start=np.array([int(r[col['start']]) for r in rows], np.int64), end=np.array([int(r[col['end']]) for r in rows], np.int64),
                bp=np.array([int(r[col['bp']]) for r in rows], np.int64), period=np.array([int(r[col['period']]) for r in rows], np.int32),
                copies=np.array([float(r[col['copies']]) for r in rows], np.float32),
                identity=np.array([float(r[col['identity']]) for r in rows], np.float32),
                score=np.array([int(r[col['score']]) for r in rows], np.int64), sharp=np.array([r[col['bounds']] == 'sharp' for r in rows], bool),
                n_units=np.array([int(r[col['units']]) for r in rows], np.int32), kinds=np.array([int(r[col['kinds']]) for r in rows], np.int32))
            kept.append((name, units, numbers))
            say(f'{name}: {len(rows):,} arrays read')
            del rows, names
    took['reading the tables'] = time.time() - clock

    # ------------------------------------------------------------ the units the map does not have, placed once
    new_path = os.path.join(args.out, 'units.new.tsv')
    say(f'{len(wanted):,} distinct units that the map does not have')
    new = place_new(stage, wanted, new_path, n_map, say, took)
    number = {seq: int(row['unit']) for seq, row in new.items()}
    how = {seq: row['placed'] for seq, row in new.items()}

    summary = {'units_on_the_map': n_map, 'linked': stage.linked, 'genomes': []}
    for name, units, numbers in kept:
        unit = np.full(len(units), -1, np.int32)
        counts = {'same': 0, 'alike': 0, 'none': 0}
        bases = {'same': 0, 'alike': 0, 'none': 0}
        bp = numbers['bp']
        for i, u in enumerate(units):
            if u is None:
                continue
            at = stage.index.get(u)
            kind = 'same' if at is not None else how[u]
            unit[i] = at if at is not None else number[u]
            counts[kind] += 1
            bases[kind] += int(bp[i])
        np.savez(os.path.join(args.out, name + '.arrays.npz'), unit=unit, **numbers)
        mine = unit[unit >= 0]
        summary['genomes'].append({
            'name': name, 'arrays': len(units), 'left_out': int((unit < 0).sum()), 'records_with_arrays': len(numbers['records']),
            'arrays_placed': counts, 'bases_placed': bases, 'distinct_units': int(len(np.unique(mine))),
            'distinct_units_not_on_the_map': int(len(np.unique(mine[mine >= n_map])))})
        say(f'{name}: {counts["same"]:,} arrays with the same unit as the map, {counts["alike"]:,} alike to one, {counts["none"]:,} with no relative; '
            f'{int((unit < 0).sum()):,} left out (a base that is not A, C, G or T in the unit)')

    if args.check:
        summary['check'] = check(stage, wanted, args, say)
    if args.backwards:
        summary['backwards'] = backwards(stage, new, wanted, args, say)
    took = {k: round(v, 1) if isinstance(v, float) else v for k, v in took.items()}
    summary['took'] = took
    summary['seconds'] = round(time.time() - started, 1)
    with open(os.path.join(args.out, 'placing.json'), 'w') as handle:
        json.dump(summary, handle, indent=1)
    if took.get('units'):
        say(f'{took["units"]:,} units placed: {took["search"]:.0f} s to find their nearest, {took["reading"]:.0f} s to read {took["pairs"]:,} pairs base against base')
        # a unit is placed once, in whichever run first meets it: the runs' times are kept one line each, for the page to add up
        log = os.path.join(args.out, 'placing.took.tsv')
        fresh = not os.path.exists(log)
        with open(log, 'a') as handle:
            if fresh:
                handle.write('genomes\tunits_placed\tsearch_seconds\treading_seconds\tpairs_read\n')
            handle.write(f'{",".join(name for name, _ in genomes)}\t{took["units"]}\t{took["search"]}\t{took["reading"]}\t{took["pairs"]}\n')
    stage.close()


def own_test(stage, table, names, args, say):
    """The genome the map was made from: every array's unit must be found by name, and be the unit the map has for that array."""
    _, col, rows = table
    own = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    chroms = [str(c) for c in own['chroms']]
    at = {(chroms[c], int(s), int(e)): int(u) for c, s, e, u in zip(own['chrom'], own['start'], own['end'], own['unit'])}
    found = same_mark = missing = 0
    for r in rows:
        u = stage.index.get(names.get(r[col['consensus']]))
        if u is None:
            missing += 1
            continue
        found += 1
        same_mark += at.get((r[0], int(r[col['start']]), int(r[col['end']]))) == u
    out = {'arrays': len(rows), 'arrays_of_the_map': len(at), 'unit_found_by_name': found, 'on_its_own_mark': int(same_mark), 'unit_not_found': missing}
    with open(os.path.join(args.out, 'own.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    say(f'{len(rows):,} arrays; the map has {len(at):,}. {found:,} have a unit the map has by name, {same_mark:,} are on the mark the map has for that very array, '
        f'{missing:,} have a unit the map does not have')
    stage.close()


def hold_out_test(stage, table, names, args, say, took):
    """Units that only the held-out records have are taken off the stage and placed as if new."""
    _, col, rows = table
    held = set(args.hold_out.split(','))
    inside, outside = {}, set()
    for r in rows:
        u = stage.index.get(names.get(r[col['consensus']]))
        if u is None:
            continue
        if r[0] in held:
            inside[u] = inside.get(u, 0) + 1
        else:
            outside.add(u)
    gone = sorted(u for u in inside if u not in outside)
    family = stage.family.copy()
    seqs = [stage.units[u] for u in gone]
    held_arrays = sum(inside.values())
    stage.remove(gone)
    say(f'{len(held)} records held out: {held_arrays:,} arrays, {len(inside):,} distinct units, {len(gone):,} of them on no other record; those are taken off the stage')
    path = os.path.join(args.out, 'hold_out.' + '_'.join(sorted(held)) + '.units.tsv')      # kept, so that a second run only counts
    placed = place_new(stage, seqs, path, len(stage.units), say, took)
    cls = by_length(np.array([len(s) for s in seqs]))
    rows_out = []
    for c, (lo, hi) in enumerate(CLASSES):
        mine = [(u, placed[s]) for u, s, k in zip(gone, seqs, cls) if k == c]
        was_in = [(u, p) for u, p in mine if family[u] > 0]
        alone = [(u, p) for u, p in mine if family[u] == 0]
        rows_out.append({
            'unit_length': [lo, hi], 'units': len(mine), 'in_a_family': len(was_in),
            'back_in_its_family': int(sum(int(p['family']) == family[u] for u, p in was_in)),
            'in_another_family': int(sum(int(p['family']) > 0 and int(p['family']) != family[u] for u, p in was_in)),
            'alike_to_units_in_no_family': int(sum(p['placed'] == 'alike' and int(p['family']) == 0 for u, p in was_in)),
            'no_relative': int(sum(p['placed'] == 'none' for u, p in was_in)),
            'in_no_family': len(alone), 'still_in_none': int(sum(int(p['family']) == 0 for u, p in alone)),
            'of_those_alike_to_a_unit': int(sum(p['placed'] == 'alike' for u, p in alone))})
    arrays = {'held_out': int(held_arrays), 'unit_still_on_the_stage': int(sum(n for u, n in inside.items() if u in outside))}
    back = other = none = 0
    for u, s in zip(gone, seqs):
        p, n = placed[s], inside[u]
        if family[u] > 0:
            if int(p['family']) == family[u]:
                back += n
            elif p['placed'] == 'none' or int(p['family']) == 0:
                none += n
            else:
                other += n
    arrays.update(unit_taken_off=int(sum(inside[u] for u in gone)), of_those_in_a_family=int(back + other + none), back_in_its_family=int(back),
                  in_another_family=int(other), in_none=int(none))
    out = {'records': sorted(held), 'units_taken_off': len(gone), 'by_unit_length': rows_out, 'arrays': arrays,
           'took': {k: round(v, 1) if isinstance(v, float) else v for k, v in took.items()}}
    with open(os.path.join(args.out, 'hold_out.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    for r in rows_out:
        lo, hi = r['unit_length']
        span = f'{lo} to {hi}' if hi < 10000 else f'{lo} and over'
        print(f'  units of {span:>12} bases: {r["in_a_family"]:>6,} in a family, of which {r["back_in_its_family"]:>6,} placed back in it, '
              f'{r["in_another_family"]:>5,} in another, {r["alike_to_units_in_no_family"]:>5,} alike only to units in no family, {r["no_relative"]:>5,} with no relative; '
              f'{r["in_no_family"]:>6,} in no family, {r["still_in_none"]:>6,} still in none')
    print(f'  arrays: {json.dumps(arrays)}')
    print(f'  time: {json.dumps(out["took"])}')
    stage.close()


def check(stage, wanted, args, say):
    """The search of stage.py beside place.py's own, on a sample of new units."""
    rng = random.Random(args.seed)
    sample = rng.sample(wanted, min(args.check, len(wanted)))
    mine = stage.nearest(sample)
    theirs = S.P.Map.nearest(stage, sample)
    same = sum(a == b for a, b in zip(mine, theirs))
    same_set = sum(set(a) == set(b) for a, b in zip(mine, theirs))
    say(f"the search beside place.py's own on {len(sample):,} units: the same list for {same:,}, the same units in another order for {same_set - same:,}")
    return {'units': len(sample), 'same_list': same, 'same_units': same_set}


def backwards(stage, new, wanted, args, say):
    """Of the placed units, a sample of each class of length read backwards and placed: what the make-up alone reaches.

    The sample is drawn from the units of the tables of this run, in the order they are met there: not from the file of
    units placed so far, whose order is the order the genomes happened to be placed in, and which may hold other genomes' units.
    """
    rng = random.Random(args.seed)
    placed = [(seq, new[seq]) for seq in wanted if new[seq]['placed'] == 'alike' and int(new[seq]['family']) > 0]
    cls = by_length(np.array([len(s) for s, _ in placed])) if placed else []
    out = []
    for c, (lo, hi) in enumerate(CLASSES):
        mine = [p for p, k in zip(placed, cls) if k == c]
        sample = rng.sample(mine, min(args.backwards, len(mine)))
        turned = [canonical(s[::-1]) for s, _ in sample]
        got = stage.place(turned) if turned else []
        out.append({'unit_length': [lo, hi], 'placed_units': len(mine), 'read_backwards': len(sample),
                    'the_unit_itself': sum(t == s for t, (s, _) in zip(turned, sample)),
                    'placed': sum(r['how'] != 'none' for r in got),
                    'in_the_same_family': sum(r['how'] != 'none' and r['family'] == int(row['family']) for r, (_, row) in zip(got, sample))})
        say(f'units of {lo} to {hi} bases read backwards: {out[-1]["in_the_same_family"]:,} of {len(sample):,} land in the family the unit was placed in')
    return out


if __name__ == '__main__':
    main()
