#!/usr/bin/env python3
"""Count again, by other code, what the scripts of scripts/eval state.

  python3 scripts/eval/check.py                                           # the parts that need no genome: a few seconds
  python3 scripts/eval/check.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS --map-table MAP.tsv   # and the numbers of gaps.json and periods.py

Stops with an error at the first statement that does not hold.

  made-up sequence   the scan of lagscan.py on a sequence whose stretches can
                     be worked out by hand, and its fast loop against the
                     plain one; the shares of periods.py, which come from a
                     Fourier transform, against a plain count
  the genome         gaps.py counts bases in arrays that hold one entry for
                     every base of a chromosome. Here the same numbers are
                     made from the intervals alone, sorted and merged, with
                     no such array: the bases the strict test has within
                     tandem.py's reach and beyond it, those of them in no
                     array, and the bases Tandem Repeats Finder has and no
                     array holds. The shares periods.py wrote for some
                     windows (at the last step, at the unit's own length, at
                     the best of that length and one base either side) by a
                     plain count, and the equal bases gaps.py counted in the
                     long runs that only Tandem Repeats Finder has, from its
                     track again. The arrays whose unit is one alpha
                     satellite monomer or several, beside what the
                     satellite track has as alpha satellite, which
                     figdata.py counts base by base: this last one once
                     figdata.py has written WORK/fig/numbers.json. The
                     table of long units, from its pieces: every piece in
                     an array of like unit, no two arrays left to join,
                     and the bases of the arrays those of the pieces. How
                     that table stands to the bases the strict test has
                     beyond reach, and how much of the arrays over two
                     pieces of one kind of element Tandem Repeats Finder
                     has not, again from intervals
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import lagscan  # noqa: E402
import periods as P  # noqa: E402

OWN = 2000


def need(statement, ok):
    print(('  ok    ' if ok else '  WRONG ') + statement, flush=True)
    if not ok:
        sys.exit('a statement of this check does not hold')


def merge(spans):
    """Sorted intervals that do not touch, from any intervals."""
    out = []
    for s, e in sorted(spans):
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def total(spans):
    return sum(e - s for s, e in spans)


def minus(a, b):
    """The parts of the merged intervals a that no interval of the merged intervals b holds."""
    out, j = [], 0
    for s, e in a:
        at = s
        while j < len(b) and b[j][1] <= at:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > at:
                out.append([at, b[k][0]])
            at = max(at, b[k][1])
            k += 1
        if at < e:
            out.append([at, e])
    return out


def made_up():
    print('made-up sequence')
    dll = C.core()
    rng = np.random.default_rng(7)
    unit = rng.integers(0, 4, 50).astype(np.uint8)
    left, right = rng.integers(0, 4, 300).astype(np.uint8), rng.integers(0, 4, 300).astype(np.uint8)
    body = np.tile(unit, 10)
    # make sure the flanks do not carry the repeat on by chance
    left[-1] = (unit[-1] + 1) % 4
    right[0] = (unit[0] + 1) % 4
    code = np.ascontiguousarray(np.concatenate([left, body, right]))
    hi, lo, ok = C.planes(code)
    rows = lagscan.scan(hi, lo, ok, len(code), range(1, 400), [np.zeros((4096, 4), np.int32)])
    exact = {(int(r[0]), int(r[1]), int(r[2])) for r in rows if r[3] < 0}
    stretches = {(int(r[0]), int(r[1]), int(r[2]), int(r[3])) for r in rows if r[3] >= 0}
    # ten copies of 50 bases from base 300: at L = 50 the bases 300 .. 749 equal the base 50 on, and so on for every multiple
    want = {(300, 800 - k * 50, k * 50) for k in range(1, 10) if 500 - k * 50 >= lagscan.need(k * 50)}
    need(f'ten exact copies of a 50-base unit: exact runs at L = 50, 100 and 150 and nowhere else ({sorted(exact)})', exact == want)
    need('and the same three as stretches with no unequal base', stretches == {(*w, 0) for w in want})
    # one changed base in the middle copy: 2 unequal bases at L = 50 (the base against the one before it and the one after)
    changed = code.copy()
    changed[300 + 5 * 50 + 20] = (changed[300 + 5 * 50 + 20] + 1) % 4
    hi, lo, ok = C.planes(changed)
    rows = lagscan.scan(hi, lo, ok, len(changed), [50], [np.zeros((4096, 4), np.int32)])
    got = sorted((int(r[0]), int(r[1]), int(r[3])) for r in rows if r[3] >= 0)
    need(f'one base changed in the sixth copy: one stretch at L = 50 over the same bases, with 2 unequal ({got})', got == [(300, 750, 2)])
    got = sorted((int(r[0]), int(r[1])) for r in rows if r[3] < 0)
    need(f'and two exact runs, either side of the changed base ({got})', got == [(300, 520), (571, 750)])
    # the fast loop against the plain one on a made-up sequence with repeats of many lengths
    parts = [rng.integers(0, 4, 2000).astype(np.uint8)]
    for length, copies, rate in ((3, 40, 0.0), (17, 30, 0.02), (171, 20, 0.01), (2400, 5, 0.0), (9000, 4, 0.0)):
        u = rng.integers(0, 4, length).astype(np.uint8)
        parts.append(np.concatenate([P.mutate(rng, u, rate, indel=0.0) for _ in range(copies)]))
        parts.append(rng.integers(0, 4, 1500).astype(np.uint8))
    code = np.ascontiguousarray(np.concatenate(parts))
    hi, lo, ok = C.planes(code)
    lags = sorted(set(range(1, 400)) | set(range(2380, 2420)) | set(range(4780, 4820)) | set(range(8990, 9010)) | set(range(17990, 18010)))
    blocks, run = [], [lags[0]]
    for lag in lags[1:]:
        if lag == run[-1] + 1:
            run.append(lag)
        else:
            blocks.append(run)
            run = [lag]
    blocks.append(run)
    fast = np.concatenate([lagscan.scan(hi, lo, ok, len(code), b, [np.zeros((1 << 16, 4), np.int32)]) for b in blocks])
    buffer = np.zeros((1 << 18, 4), np.int32)
    plain = []
    for lag in lags:
        count = dll.lag_islands_plain(code, len(code), lag, lagscan.PENALTY, lagscan.need(lag), buffer.ravel(), len(buffer))
        plain.append(buffer[:count].copy())
    plain = np.concatenate(plain)
    a, b = set(map(tuple, fast.tolist())), set(map(tuple, plain.tolist()))
    need(f'the fast loop and the plain loop give the same {len(b):,} records on a made-up sequence of {len(code):,} bases at {len(lags)} lengths', a == b and len(b) >= 20)
    # shares by Fourier transform against a plain count
    piece = code[2000:2000 + 5000]
    share = P.shares(piece, 1500)
    worst = 0.0
    for lag in (1, 2, 3, 17, 34, 171, 500, 1499):
        same = dll.count_same(np.ascontiguousarray(piece), len(piece), 0, len(piece) - lag, lag)
        worst = max(worst, abs(share[lag] - same / (len(piece) - lag)))
    need(f'the share of bases equal to the base L on, by Fourier transform and by a plain count: the same at 8 lengths (largest difference {worst:.1e})', worst < 1e-9)
    st, _ = P.read(np.ascontiguousarray(np.tile(unit, 40)), 50)
    need(f'forty exact copies of a 50-base unit: one step, at 50 ({st})', [s[0] for s in st] == [50])


def genome(args):
    print('the genome, counted again from intervals alone')
    g = json.load(open(os.path.join(args.work, 'gaps.json')))
    table = C.read_arrays(args.arrays)
    index = C.by_name(table)
    strict = within = within_out = beyond_out = trf_only = trf_bases = array_bases = 0
    path = os.path.join(args.work, 'fig', 'numbers.json')
    numbers = json.load(open(path)) if os.path.exists(path) else {}
    # the arrays of long_units.py, and the arrays the map's table marks as two pieces of one kind of element, as intervals by sequence
    longer, pairs = {}, {}
    path = os.path.join(args.work, 'long_units.tsv')
    if os.path.exists(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            for line in handle:
                r = dict(zip(head, line.rstrip('\n').split('\t')))
                longer.setdefault(r['name'], []).append([int(r['start']) - 1, int(r['end'])])
    if args.map_table:
        with open(args.map_table) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            at = {k: head.index(k) for k in ('name', 'start', 'end', 'copies', 'element_relation')}
            for line in handle:
                f = line.rstrip('\n').split('\t')
                if f[at['element_relation']] == '2' and float(f[at['copies']]) < 3:
                    pairs.setdefault(f[at['name']], []).append([int(f[at['start']]) - 1, int(f[at['end']])])
    brought = long_free = pair_bases = pair_alone = 0
    for name in g['sequences']:
        rows = np.load(os.path.join(args.work, 'lagscan', name + '.npy'))
        rows = rows[rows[:, 3] >= 0]
        spans = np.c_[rows[:, 0], rows[:, 1] + rows[:, 2]]
        every = merge(spans.tolist())
        near = merge(spans[rows[:, 2] <= OWN].tolist())
        arrays = merge(np.c_[table['start'][index[name]], table['end'][index[name]]].tolist())
        far = minus(every, near)
        strict += total(every)
        within += total(near)
        within_out += total(minus(near, arrays))
        beyond_out += total(minus(far, arrays))
        array_bases += total(arrays)
        mine = merge(longer.get(name, []))
        far_out = minus(far, arrays)
        brought += total(far_out) - total(minus(far_out, mine))
        long_free += total(minus(mine, arrays))
        if args.tracks:
            trf = merge([[int(r['start']), int(r['end'])] for r in C.read_track(args.tracks, 'trf', name)])
            trf_bases += total(trf)
            trf_only += total(minus(trf, arrays))
            two = merge(pairs.get(name, []))
            pair_bases += total(two)
            pair_alone += total(minus(two, trf))
    need(f"bases in arrays: {array_bases:,} (gaps.json: {g['array_bases']:,})", array_bases == g['array_bases'])
    need(f"bases the strict test has: {strict:,} (gaps.json: {g['strict_bases']:,})", strict == g['strict_bases'])
    w = sum(g['strict_by_lag'][:6])
    wo = w - sum(g['strict_in_arrays_by_lag'][:6])
    need(f'of them at a length of 2,000 or under: {within:,} (gaps.json: {w:,})', within == w)
    need(f'of those, in no array: {within_out:,} (gaps.json: {wo:,})', within_out == wo)
    bo = g['beyond_bases'] - g['beyond_in_arrays']
    need(f'at a longer length only, in no array: {beyond_out:,} (gaps.json: {bo:,})', beyond_out == bo)
    if args.tracks:
        need(f"bases Tandem Repeats Finder has: {trf_bases:,} (gaps.json: {g['trf_bases']:,})", trf_bases == g['trf_bases'])
        need(f"of them in no array: {trf_only:,} (gaps.json: {g['trf_only_bases']:,})", trf_only == g['trf_only_bases'])
    beside = numbers.get('long_units', {}).get('beside_strict')
    if beside and longer:
        need(f"of the bases beyond reach in no array, those in an array of long_units.py: {brought:,} (numbers.json: {beside['of_them_in_long_units']:,}); "
             f"bases of those arrays in no array of the table: {long_free:,} (numbers.json: {beside['long_units_in_no_array']:,})",
             brought == beside['of_them_in_long_units'] and long_free == beside['long_units_in_no_array'] and beyond_out == beside['strict_in_no_array'])
    two = numbers.get('pairs_beside_trf')
    if two and pairs and args.tracks:
        need(f"bases in arrays of under three copies over two pieces of one kind of element: {pair_bases:,}, of which Tandem Repeats Finder has not "
             f"{pair_alone:,} (numbers.json: {two[0]:,} and {two[1]:,})", [pair_bases, pair_alone] == two)
    # one window of periods.py, by a plain count
    path = os.path.join(args.work, 'periods.windows.tsv')
    if os.path.exists(path):
        dll = C.core()
        fai = C.read_fai(args.fasta)
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            picked, seen = [], 0
            for line in handle:
                seen += 1
                if seen % 250 == 1:
                    picked.append(dict(zip(head, line.rstrip('\n').split('\t'))))
        worst = worst_unit = worst_one = 0.0

        def plain(code, length):
            return dll.count_same(code, len(code), 0, len(code) - length, length) / (len(code) - length)
        for w in picked:
            code = np.ascontiguousarray(C.chrom_codes(args.work, args.fasta, fai, w['name'])[int(w['start']) - 1:int(w['end'])])
            last, unit = int(w['last_step']), int(w['period'])
            if last:
                worst = max(worst, abs(plain(code, last) - float(w['share_at_last_step'])))
            reach = min(P.REACH, len(code) // P.COPIES, len(code) - 1)          # the longest length periods.py reads in this window
            if unit <= reach:
                worst_unit = max(worst_unit, abs(plain(code, unit) - float(w['share_at_period'])))
                beside = [unit] if unit < 20 else [x for x in (unit - 1, unit, unit + 1) if 1 <= x <= reach]
                worst_one = max(worst_one, abs(max(plain(code, x) for x in beside) - float(w['share_within_one_base'])))
        need(f'{len(picked)} windows of periods.windows.tsv: the share at the last step, counted plainly, is the one written (largest difference {worst:.1e})',
             worst < 1e-4)
        need(f"and the share at the unit's own length (largest difference {worst_unit:.1e})", worst_unit < 1e-4)
        need(f'and the best share at that length or one base either side of it (largest difference {worst_one:.1e})', worst_one < 1e-4)
    # the runs of 1,000 bases or more that only Tandem Repeats Finder has: the bases equal to the base one of its units before.
    # gaps.py gives every base of a chromosome the unit of the record with the highest score there and counts once. Here each run is
    # filled from the track record by record, the highest score first, and a record only takes the bases no earlier one took.
    path = os.path.join(args.work, 'gaps', 'trf_only.tsv')
    if args.tracks and os.path.exists(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            runs = [dict(zip(head, line.rstrip('\n').split('\t'))) for line in handle]
        runs = [r for r in runs if int(r['bp']) >= 1000]
        agree = low = 0
        tracks = {}
        fai = C.read_fai(args.fasta)
        for r in runs:
            if r['name'] not in tracks:
                rows = C.read_track(args.tracks, 'trf', r['name'])
                order = sorted(range(len(rows)), key=lambda i: (-int(rows[i]['score']), -i))
                tracks[r['name']] = [(int(rows[i]['start']), int(rows[i]['end']), int(rows[i]['period'])) for i in order]
            code = C.chrom_codes(args.work, args.fasta, fai, r['name'])
            a, b = int(r['start']) - 1, int(r['end'])
            taken = np.zeros(b - a, bool)
            same = 0
            for s_, e_, unit in tracks[r['name']]:
                lo, hi = max(a, s_), min(b, e_)
                if hi <= lo:
                    continue
                at = np.flatnonzero(~taken[lo - a:hi - a]) + lo
                at = at[at - unit >= 0]
                same += int((np.asarray(code[at]) == np.asarray(code[at - unit])).sum())
                taken[lo - a:hi - a] = True
                if taken.all():
                    break
            agree += same == int(r['bases_equal_one_unit_before'])
            low += same < 0.35 * (b - a)
        need(f'{len(runs)} runs of 1,000 bases or more that only Tandem Repeats Finder has: the bases equal to the base one unit before, counted again from '
             f'its track, are the ones written in {agree}; under 35% of the bases in {low}', agree == len(runs))
    # the arrays whose unit is one alpha satellite monomer or several, beside what the satellite track has as alpha satellite.
    # figdata.py marks every base of a chromosome; here the intervals are merged and taken from one another.
    written = numbers.get('alpha_by_unit')
    if args.tracks and written:
        picked = bases = alpha = both = held = 0
        for name in g['sequences']:
            rows = index.get(name, np.zeros(0, np.int64))
            unit = table['period'][rows]
            several = np.maximum(1, np.rint(unit / written['monomer']))
            pick = np.abs(unit - written['monomer'] * several) <= written['near'] * written['monomer'] * several
            them = merge(np.c_[table['start'][rows][pick], table['end'][rows][pick]].tolist())
            every = merge(np.c_[table['start'][rows], table['end'][rows]].tolist())
            sat = merge([[int(r['start']), int(r['end'])] for r in C.read_track(args.tracks, 'censat', name) if r['kind'] in ('hor', 'dhor', 'mon')])
            picked += int(pick.sum())
            bases += total(them)
            alpha += total(sat)
            both += total(sat) - total(minus(sat, them))
            held += total(sat) - total(minus(sat, every))
        need(f"arrays with a unit within {written['near']:.0%} of {written['monomer']} or a multiple of it: {picked:,} with {bases:,} bases "
             f"(numbers.json: {written['arrays']:,} and {written['bases']:,})", picked == written['arrays'] and bases == written['bases'])
        need(f"bases the satellite track has as alpha satellite: {alpha:,}, {both:,} of them in those arrays (numbers.json: {written['alpha']:,} and "
             f"{written['alpha_in_them']:,})", alpha == written['alpha'] and both == written['alpha_in_them'])
        track = [sum(g['censat'][k][i] for k in ('hor', 'dhor', 'mon')) for i in (0, 1)]
        need(f"and {held:,} of them in any array (numbers.json: {written['alpha_in_arrays']:,}; gaps.json: {track[1]:,} of {track[0]:,})",
             held == written['alpha_in_arrays'] == track[1] and alpha == track[0])
    long_units(args, table, index)


def long_units(args, table, index):
    """The table long_units.py makes of its pieces, looked at again without joining anything."""
    paths = [os.path.join(args.work, 'long_units' + end) for end in ('.pieces.tsv', '.tsv', '.json')]
    if not all(os.path.exists(p) for p in paths):
        return

    def rows(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            return [dict(zip(head, line.rstrip('\n').split('\t'))) for line in handle]
    pieces = [(r['name'], int(r['start']) - 1, int(r['end']), int(r['period'])) for r in rows(paths[0])]
    arrays = [(r['name'], int(r['start']) - 1, int(r['end']), int(r['period']), int(r['pieces']), int(r['bases_in_no_array'])) for r in rows(paths[1])]
    written = json.load(open(paths[2]))

    def like(a, b):
        return abs(a - b) <= 0.05 * a or abs(a - b) <= 0.05 * b
    held = sum(any(q[0] == p[0] and q[1] <= p[1] and p[2] <= q[2] and like(q[3], p[3]) for q in arrays) for p in pieces)
    need(f'{len(pieces)} pieces of long_units.py: each lies in an array whose unit is within 5% of its own ({held}), and the {len(arrays)} arrays '
         f"count {sum(q[4] for q in arrays)} pieces (long_units.json: {written['arrays']} arrays)",
         held == len(pieces) == sum(q[4] for q in arrays) and len(arrays) == written['arrays'])
    left = sum(x[0] == y[0] and x[1] <= y[2] and y[1] <= x[2] and like(x[3], y[3]) for i, x in enumerate(arrays) for y in arrays[i + 1:])
    need(f'no two of the arrays touch or overlap with units within 5% of one another ({left} such pairs)', left == 0)
    of_pieces = of_arrays = free = 0
    for name in sorted({p[0] for p in pieces}):
        mine = merge([[q[1], q[2]] for q in arrays if q[0] == name])
        of_arrays += total(mine)
        of_pieces += total(merge([[p[1], p[2]] for p in pieces if p[0] == name]))
        own = index.get(name, np.zeros(0, np.int64))
        free += total(minus(mine, merge(np.c_[table['start'][own], table['end'][own]].tolist())))
    need(f"bases in the pieces {of_pieces:,} and in the arrays {of_arrays:,} (long_units.json: {written['bases']:,})",
         of_pieces == of_arrays == written['bases'])
    need(f"of them in no array of the table: {free:,} (long_units.json: {written['bases_in_no_array']:,})", free == written['bases_in_no_array'])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta', nargs='?')
    ap.add_argument('arrays', nargs='?')
    ap.add_argument('work', nargs='?')
    ap.add_argument('--tracks')
    ap.add_argument('--map-table', help="the map's table of arrays (map.arrays.tsv), for the arrays over two pieces of one kind of element")
    args = ap.parse_args()
    made_up()
    if args.work:
        genome(args)
    print('every statement holds')


if __name__ == '__main__':
    main()
