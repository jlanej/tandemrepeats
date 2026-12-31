#!/usr/bin/env python3
"""Put what the figures draw, and every number the report states, into WORK/fig.

  python3 scripts/eval/figdata.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS

Reads what the other scripts of scripts/eval wrote into WORK (gaps.json and
gaps/, periods.json and its two tables, planted.json, planted_drift.json,
planted_long.json, strand.NAME.json and, if they are there, the files of the
run with the longest unit raised) and writes small tables for figures.R and
one file, WORK/fig/numbers.json, that report.py fills the report from. No
number is typed into the report by hand.
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import periods as P  # noqa: E402

# windows drawn in the figure of periods: (sequence, first base from 1, last base, what the annotation calls it)
EXAMPLES = [('chr22', 12_848_077, 12_878_379, 'alpha satellite'),
            ('chr17', 23_919_617, 23_949_753, 'alpha satellite'),
            ('chr15', 7_478_396, 7_513_401, 'HSat3'),
            ('chr21', 1_588_200, 1_618_605, 'HSat1A')]


def load(work, name):
    path = os.path.join(work, name)
    if not os.path.exists(path):
        return None
    with open(path) as handle:
        return json.load(handle)


def table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def equal(code, a, b, length):
    """[bases of a .. b that equal the base `length` further on, bases compared], both inside a .. b: a plain count at that length alone."""
    x, y = np.asarray(code[a:b - length]), np.asarray(code[a + length:b])
    return [int(((x == y) & (x < 4)).sum()), max(0, b - a - length)]


def beside_trf_unit(work, fasta, fai, tracks, runs):
    """For runs only Tandem Repeats Finder has: the bases equal to the base one of its units before, and one base short of and past that.

    As gaps.py counts it, each base takes the unit of the record with the
    highest score there. Returns one (shorter by a base, at the unit, longer
    by a base) for each run, in the order given.
    """
    out = {}
    by = {}
    for i, r in enumerate(runs):
        by.setdefault(r['name'], []).append(i)
    for name, mine in by.items():
        code = C.chrom_codes(work, fasta, fai, name)
        records = sorted(C.read_track(tracks, 'trf', name), key=lambda x: int(x['score']))      # the record with the highest score stands
        records = [(int(x['start']), int(x['end']), int(x['period'])) for x in records]
        for i in mine:
            a, b = int(runs[i]['start']) - 1, int(runs[i]['end'])
            unit = np.zeros(b - a, np.int64)
            for s_, e_, p_ in records:
                if e_ > a and s_ < b:
                    unit[max(0, s_ - a):max(0, e_ - a)] = p_
            at = np.arange(a, b)
            here = np.asarray(code[a:b])
            got = []
            for shift in (-1, 0, 1):
                back = at - (unit + shift)
                ok = (back >= 0) & (unit > 0) & (unit + shift >= 1)
                got.append(int((here[ok] == np.asarray(code[back[ok]])).sum()))
            out[i] = got
    return [out[i] for i in range(len(runs))]


# what the centromere satellite track calls alpha satellite, the length of the alpha satellite consensus, and how far
# from a multiple of that length a unit may be, as a share of that multiple, to count as one monomer or several
ALPHA = ('hor', 'dhor', 'mon')
MONOMER = 171
NEAR = 0.02


def monomers(unit):
    """True for a unit no further from the nearest multiple of MONOMER (one monomer at the least) than NEAR of that multiple."""
    k = max(1, round(unit / MONOMER))
    return abs(unit - MONOMER * k) <= NEAR * MONOMER * k


def alpha_by_unit(arrays, tracks, fai, names):
    """The arrays whose unit is one alpha satellite monomer or several, beside what the track has as alpha satellite.

    Could the arrays alone say where the alpha satellite of a genome is, with
    no annotation of it? Every base counts once: the bases in those arrays,
    the bases the track has as alpha satellite, the bases in both, and the
    bases the track has as alpha satellite in any array at all.
    """
    table = C.read_arrays(arrays)
    index = C.by_name(table)
    picked = np.array([monomers(int(p)) for p in table['period']], bool)
    out = {'monomer': MONOMER, 'near': NEAR, 'arrays': 0, 'bases': 0, 'alpha': 0, 'alpha_in_them': 0, 'alpha_in_arrays': 0}
    for name in names:
        n = fai[name][0]
        rows = index.get(name, np.zeros(0, np.int64))
        track = [r for r in C.read_track(tracks, 'censat', name) if r['kind'] in ALPHA]
        alpha = C.mask_of(n, np.array([int(r['start']) for r in track], np.int64), np.array([int(r['end']) for r in track], np.int64))
        mine = rows[picked[rows]]
        them = C.mask_of(n, table['start'][mine], table['end'][mine])
        out['arrays'] += len(mine)
        out['bases'] += int(them.sum())
        out['alpha'] += int(alpha.sum())
        out['alpha_in_them'] += int((alpha & them).sum())
        out['alpha_in_arrays'] += int((alpha & C.mask_of(n, table['start'][rows], table['end'][rows])).sum())
    return out


def beyond_reach_found(work, arrays, fai, names):
    """How the table of long units stands to what the strict reading has beyond reach, in bases counted once.

    Returns the bases the strict reading gives an L over 2,000 that are in no
    array of the table, those of them that lie in an array of
    long_units.tsv, and the bases of long_units.tsv in no array of the table.
    """
    held = C.read_arrays(arrays)
    index = C.by_name(held)
    found = {}
    for r in table(os.path.join(work, 'long_units.tsv')):
        found.setdefault(r['name'], []).append((int(r['start']) - 1, int(r['end'])))
    out = {'strict_in_no_array': 0, 'of_them_in_long_units': 0, 'long_units_in_no_array': 0}
    for name in names:
        n = fai[name][0]
        rows = index.get(name, np.zeros(0, np.int64))
        free = ~C.mask_of(n, held['start'][rows], held['end'][rows])
        rec = np.load(os.path.join(work, 'lagscan', name + '.npy'))
        rec = rec[rec[:, 3] >= 0]
        ends = rec[:, 1] + rec[:, 2]
        near = rec[:, 2] <= 2000
        far = C.mask_of(n, rec[~near, 0], ends[~near]) & ~C.mask_of(n, rec[near, 0], ends[near]) & free
        mine = found.get(name, [])
        longer = C.mask_of(n, np.array([a for a, b in mine], np.int64), np.array([b for a, b in mine], np.int64))
        out['strict_in_no_array'] += int(far.sum())
        out['of_them_in_long_units'] += int((far & longer).sum())
        out['long_units_in_no_array'] += int((longer & free).sum())
    return out


def pairs_beside_trf(map_table, tracks, fai, names):
    """The arrays of under three copies over two pieces of one kind of element: their bases, counted once, and those Tandem Repeats Finder has not."""
    spans = {}
    with open(map_table) as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            if r['element_relation'] == '2' and float(r['copies']) < 3:
                spans.setdefault(r['name'], []).append((int(r['start']) - 1, int(r['end'])))
    bases = alone = 0
    for name in names:
        n = fai[name][0]
        mine = spans.get(name, [])
        pair = C.mask_of(n, np.array([a for a, b in mine], np.int64), np.array([b for a, b in mine], np.int64))
        track = C.read_track(tracks, 'trf', name)
        trf = C.mask_of(n, np.array([int(r['start']) for r in track], np.int64), np.array([int(r['end']) for r in track], np.int64))
        bases += int(pair.sum())
        alone += int((pair & ~trf).sum())
    return [bases, alone]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta')
    ap.add_argument('arrays')
    ap.add_argument('work')
    ap.add_argument('--tracks')
    ap.add_argument('--strand', default='chr21', help='the sequence strand.py was run on')
    ap.add_argument('--raised', help='the table tandem.py wrote for one sequence with its longest unit raised, as NAME:LONGEST:TABLE.tsv:SECONDS:GB')
    ap.add_argument('--map-table', help="the map's table of arrays with what the tracks have at each (map.arrays.tsv), for the count of loose pairs")
    ap.add_argument('--list', help='a table of repeats with longer units from another reading (the long.tsv of the map), to set the scan beside')
    args = ap.parse_args()
    out = os.path.join(args.work, 'fig')
    os.makedirs(out, exist_ok=True)
    fai = C.read_fai(args.fasta)
    g = load(args.work, 'gaps.json')
    numbers = {'genome': g['bases'], 'arrays': g['arrays'], 'array_bases': g['array_bases'], 'sharp_bases': g['sharp_bases'],
               'loose_bases': g['loose_bases']}

    # ---- figure 1: the strict test beside the arrays
    with open(os.path.join(out, 'strict.tsv'), 'w') as handle:
        handle.write('lag\tbases\tin_arrays\n')
        for b, x, y in zip(g['bins'], g['strict_by_lag'], g['strict_in_arrays_by_lag']):
            handle.write(f'{b}\t{x}\t{y}\n')
    within = sum(g['strict_by_lag'][:6])
    within_in = sum(g['strict_in_arrays_by_lag'][:6])
    numbers['strict'] = {'bases': g['strict_bases'], 'exact_bases': g['exact_bases'], 'exact_in_arrays': g['exact_in_arrays'],
                         'stretches': g['stretches'], 'exact_runs': g['exact_runs'], 'array_bases_strict': g['array_bases_strict'],
                         'within': within, 'within_in_arrays': within_in, 'within_outside': within - within_in,
                         'beyond': g['beyond_bases'], 'beyond_in_arrays': g['beyond_in_arrays'],
                         'beyond_outside': g['beyond_bases'] - g['beyond_in_arrays'],
                         'missed_by_length': dict(zip(g['lengths'], g['missed_by_length'])),
                         'relation': g['relation'], 'sets_within_reach': g['sets_within_reach'], 'sets_beyond_reach': g['sets_beyond_reach'],
                         'half_strict': g['arrays_half_strict'],
                         'outside_by_length': {str(b): x - y for b, x, y in zip(g['bins'], g['strict_by_lag'], g['strict_in_arrays_by_lag'])}}
    missed = table(os.path.join(args.work, 'gaps', 'strict_in_no_array.tsv'))
    numbers['strict']['missed_100'] = [len(missed), sum(int(r['bp']) for r in missed)]
    numbers['strict']['missed_largest'] = missed[:5]
    if missed:
        # the hole the largest of them lies in: between the arrays of 100,000 bases or more on either side of it
        base = C.read_arrays(args.arrays)
        rows = C.by_name(base)[missed[0]['name']]
        rows = rows[(base['end'][rows] - base['start'][rows]) >= 100_000]
        a, b = int(missed[0]['start']) - 1, int(missed[0]['end'])
        before = rows[base['end'][rows] <= a]
        after = rows[base['start'][rows] >= b]
        before = before[np.argmax(base['end'][before])]
        after = after[np.argmin(base['start'][after])]
        lo, hi = int(base['end'][before]), int(base['start'][after])
        inside = [r for r in missed if r['name'] == missed[0]['name'] and int(r['start']) > lo and int(r['end']) <= hi]
        every = C.by_name(base)[missed[0]['name']]
        held = int(C.mask_of(hi - lo, base['start'][every] - lo, base['end'][every] - lo).sum())
        numbers['strict']['hole'] = {'name': missed[0]['name'], 'start': lo + 1, 'end': hi, 'bases': hi - lo, 'stretches': len(inside),
                                     'strict_bases': sum(int(r['bp']) for r in inside), 'lag': int(missed[0]['lag']), 'in_no_array': hi - lo - held,
                                     'before': [int(base['start'][before]) + 1, lo, int(base['period'][before])],
                                     'after': [hi + 1, int(base['end'][after]), int(base['period'][after])]}
        # a base takes the shortest L that holds it, so the L of a stretch in no array is only the commonest of its bases. Here, from the
        # rows of the scan: the bases of the hole in no array that a stretch of that L itself holds, and those only a stretch of another L holds
        lag = int(missed[0]['lag'])
        scan = np.load(os.path.join(args.work, 'lagscan', missed[0]['name'] + '.npy'))
        scan = scan[(scan[:, 3] >= 0) & (scan[:, 2] <= 2000) & (scan[:, 0] < hi) & (scan[:, 1] + scan[:, 2] > lo)]
        free = ~C.mask_of(hi - lo, base['start'][every] - lo, base['end'][every] - lo)
        mine, rest = scan[scan[:, 2] == lag], scan[scan[:, 2] != lag]
        at_lag = C.mask_of(hi - lo, mine[:, 0] - lo, mine[:, 1] + mine[:, 2] - lo) & free
        other = C.mask_of(hi - lo, rest[:, 0] - lo, rest[:, 1] + rest[:, 2] - lo) & free & ~at_lag
        others = sorted({int(r[2]) for r in rest if other[max(0, r[0] - lo):max(0, r[1] + r[2] - lo)].any()})
        code = C.chrom_codes(args.work, args.fasta, fai, missed[0]['name'])
        numbers['strict']['hole'].update(at_lag=int(at_lag.sum()), at_another=int(other.sum()), other_lags=others,
                                         equal_at_lag=equal(code, lo, hi, lag),
                                         equal_at_unit_after=equal(code, lo, hi, int(base['period'][after])),
                                         # the array after it, in its first 30,000 bases: at the hole's L and at its own unit
                                         after_at_lag=equal(code, hi, min(hi + 30_000, int(base['end'][after])), lag),
                                         after_at_its_unit=equal(code, hi, min(hi + 30_000, int(base['end'][after])), int(base['period'][after])))
    run = load(args.work, os.path.join('lagscan', 'run.json'))
    if run:
        numbers['scan_run'] = run

    # ---- figure 2: units over 2,000
    long_rows = table(os.path.join(args.work, 'gaps', 'long.tsv'))
    kinds = {}
    if args.tracks:
        for r in long_rows[:400]:
            if float(r['share_in_arrays']) >= 0.5:
                continue
            a, b = int(r['start']) - 1, int(r['end'])
            best = {}
            for c in C.read_track(args.tracks, 'censat', r['name']):
                over = min(b, int(c['end'])) - max(a, int(c['start']))
                if over > 0:
                    best[c['kind']] = best.get(c['kind'], 0) + over
            top = max(best, key=best.get) if best else ''
            kinds[(r['name'], r['start'])] = top if best and best[top] >= 0.5 * (b - a) else ''
    free = [r for r in long_rows if float(r['share_in_arrays']) < 0.5]
    with open(os.path.join(out, 'long_top.tsv'), 'w') as handle:
        handle.write('name\tstart\tend\tbp\tunit\tcopies\tbases_in_no_array\tkind\n')
        for r in free[:14]:
            handle.write(f"{r['name']}\t{r['start']}\t{r['end']}\t{r['bp']}\t{r['lag']}\t{r['copies']}\t{int(r['bp']) - int(r['bases_in_arrays'])}\t"
                         f"{kinds.get((r['name'], r['start']), '')}\n")
    rdna = [r for r in free if kinds.get((r['name'], r['start'])) == 'rDNA']
    numbers['long'] = {'regions': g['long'], 'by_lag': g['long_by_lag'], 'multiples': g['long_multiples_of_a_unit_within_reach'],
                       'rdna': [len(rdna), sum(int(r['bp']) for r in rdna), sum(int(r['bp']) - int(r['bases_in_arrays']) for r in rdna)],
                       'top': [{k: r[k] for k in ('name', 'start', 'end', 'bp', 'lag', 'copies', 'share_in_arrays')} for r in free[:14]]}
    if args.list and os.path.exists(args.list):
        other = table(args.list)
        masks = {}
        for r in long_rows:
            masks.setdefault(r['name'], []).append((int(r['start']) - 1, int(r['end'])))
        like = [r for r in other if float(r['copies']) >= 2.9 and int(r['unit']) <= 60_000]
        held = {'half or more': [0, 0], 'a tenth to a half': [0, 0], 'under a tenth': [0, 0]}
        for r in like:
            a, b = int(r['start']), int(r['end'])
            spans = masks.get(r['chrom'], [])
            cov = int(C.mask_of(fai[r['chrom']][0], *zip(*spans))[a:b].sum()) if spans else 0
            key = 'half or more' if 2 * cov >= b - a else 'a tenth to a half' if 10 * cov >= b - a else 'under a tenth'
            held[key][0] += 1
            held[key][1] += b - a
        numbers['long']['list'] = {'repeats': len(other), 'bases': sum(int(r['bp']) for r in other),
                                   'like': [len(like), sum(int(r['bp']) for r in like)], 'scan_holds': held}
    pl = load(args.work, 'planted_long.json')
    if pl:
        with open(os.path.join(out, 'planted_long.tsv'), 'w') as handle:
            handle.write('unit\trate\tarrays\tscan\traised\n')
            for r in pl['table']:
                handle.write(f"{r['unit']}\t{r['rate']}\t{r['arrays']}\t{r['scan']:.4f}\t{r.get('raised', float('nan')):.4f}\n")
        numbers['planted_long'] = pl['table']
        tried = [c for c in pl['cases'] if 'raised' in c]
        numbers['planted_long_raised'] = {'arrays': len(tried), 'half_or_more': sum(c['raised'] >= 0.5 for c in tried),
                                          'least': min(c['raised'] for c in tried),
                                          'another_unit': sum(c['raised_any'] > c['raised'] + 0.01 for c in tried),
                                          'seconds': [min(c['raised_seconds'] for c in tried), max(c['raised_seconds'] for c in tried)]}
        numbers['planted_long_scan'] = {'arrays': len(pl['cases']), 'changed': sum(c['rate'] > 0 for c in pl['cases']),
                                        'half_or_more_changed': sum(c['scan'] >= 0.5 for c in pl['cases'] if c['rate'] > 0),
                                        'half_or_more_same': sum(c['scan'] >= 0.5 for c in pl['cases'] if c['rate'] == 0),
                                        'same': sum(c['rate'] == 0 for c in pl['cases'])}
    if args.raised:
        name, longest, path, seconds, gb = args.raised.split(':')
        rows = C.read_arrays(path)
        base = C.read_arrays(args.arrays)
        index = C.by_name(base)
        size = fai[name][0]
        big = rows['period'] > 2000
        mine = base['start'][index[name]], base['end'][index[name]]
        before = C.mask_of(size, *mine)
        after = C.mask_of(size, rows['start'], rows['end'])
        longm = C.mask_of(size, rows['start'][big], rows['end'][big])
        a = {(int(s_), int(e_), int(p_)) for s_, e_, p_ in zip(*mine, base['period'][index[name]])}
        b = {(int(s_), int(e_), int(p_)) for s_, e_, p_ in zip(rows['start'], rows['end'], rows['period'])}
        changed = sorted(a - b, key=lambda x: x[0] - x[1])
        there = [int(p_) for s_, e_, p_ in b if s_ < 800_000 and e_ > 700_000 and e_ - s_ > 100_000]
        numbers['raised_beta_unit'] = there
        numbers['raised'] = {'name': name, 'longest': int(longest), 'seconds': float(seconds), 'gb': float(gb), 'arrays': len(b),
                             'arrays_before': len(a), 'unchanged': len(a & b), 'changed': len(a - b),
                             'changed_bases': sum(e_ - s_ for s_, e_, p_ in changed),
                             'bases': int(after.sum()), 'bases_before': int(before.sum()),
                             'over_2000': [int(big.sum()), int(longm.sum()), int((longm & ~before).sum())],
                             'lost': int((before & ~after).sum()),
                             'largest_changed': [[s_ + 1, e_, p_] for s_, e_, p_ in changed[:6]],
                             'largest': sorted(([int(rows['end'][k] - rows['start'][k]), int(rows['start'][k]) + 1, int(rows['end'][k]),
                                                 int(rows['period'][k]), float(rows['copies'][k]), float(rows['identity'][k])]
                                                for k in np.flatnonzero(big)), reverse=True)[:12]}
    lu = load(args.work, 'long_units.json')
    if lu:
        numbers['long_units'] = lu
        numbers['long_units']['beside_strict'] = beyond_reach_found(args.work, args.arrays, fai, g['sequences'])
        rows = table(os.path.join(args.work, 'long_units.tsv'))
        numbers['long_units']['largest_rows'] = sorted(rows, key=lambda r: -int(r['bases_in_no_array']))[:10]
        numbers['long_units']['by_unit'] = {k: [sum(1 for r in rows if lo <= int(r['period']) <= hi), sum(int(r['bp']) for r in rows if lo <= int(r['period']) <= hi)]
                                            for k, lo, hi in (('2,001 to 5,000', 2001, 5000), ('5,001 to 11,500', 5001, 11500))}
    if args.map_table and os.path.exists(args.map_table):
        pairs = [0, 0]
        with open(args.map_table) as handle:
            for r in csv.DictReader(handle, delimiter='\t'):
                if r['element_relation'] == '2' and float(r['copies']) < 3:
                    pairs[0] += 1
                    pairs[1] += int(r['bp'])
        numbers['pairs'] = pairs
        if args.tracks:
            numbers['pairs_beside_trf'] = pairs_beside_trf(args.map_table, args.tracks, fai, g['sequences'])

    # ---- figure 3: at which lengths arrays repeat
    p = load(args.work, 'periods.json')
    numbers['periods'] = p
    drawn = []
    with open(os.path.join(out, 'spectra.tsv'), 'w') as handle:
        handle.write('panel\tlength\tshare\n')
        base = C.read_arrays(args.arrays)
        index = C.by_name(base)
        for i, (name, first, last, label) in enumerate(EXAMPLES):
            code = np.asarray(C.chrom_codes(args.work, args.fasta, fai, name)[first - 1:last])
            k = next(k for k in index[name] if base['start'][k] < first and base['end'][k] >= last)
            unit = int(base['period'][k])
            st, share = P.read(code, unit, width=0)
            top = min(len(share) - 1, 4000)
            for length in range(1, top + 1):
                handle.write(f'{i + 1}\t{length}\t{share[length]:.4f}\n')
            drawn.append({'panel': i + 1, 'name': name, 'start': first, 'end': last, 'label': label, 'unit': unit,
                          'identity': float(base['identity'][k]), 'array_bp': int(base['end'][k] - base['start'][k]),
                          'share_at_unit': float(share[unit]) if unit < len(share) else 0.0, 'steps': [[a, round(b, 4)] for a, b in st]})
    numbers['examples'] = drawn
    # the array whose reported unit the sequence does not bear out, if the table has it
    windows = [r for r in table(os.path.join(args.work, 'periods.windows.tsv')) if r['name'] == 'chr21' and r['array_start'] == '571605']
    if windows:
        # which windows have a length that stands in for the unit comes from the table; every share here is counted again, plainly
        seq = C.chrom_codes(args.work, args.fasta, fai, 'chr21')
        told = int(windows[0]['period'])
        start, end = int(windows[0]['array_start']) - 1, max(int(r['end']) for r in windows)

        def part(a, b, length):
            same, of = equal(seq, a, b, length)
            return same / of
        at_unit, within_one, beside = [], [], []
        for r in windows:
            a, b = int(r['start']) - 1, int(r['end'])
            at_unit.append(part(a, b, told))
            within_one.append(max(part(a, b, told + d) for d in (-1, 0, 1)))
            if r['length_beside'] != '0':
                beside.append((int(r['length_beside']), part(a, b, int(r['length_beside']))))
        around = range(int(0.95 * told), int(np.ceil(1.05 * told)) + 1)
        whole = {length: equal(seq, start, end, length) for length in around}
        best = max(whole, key=lambda length: whole[length][0] / whole[length][1])
        # what the table says of this array, and what tandem.py gives for the stretch read alone, with 20,000 bases either side
        spelled = C.read_arrays(args.arrays, keep=('unit_bp',))
        row = next(int(i) for i in C.by_name(spelled)['chr21'] if spelled['start'][i] == start)
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
        import tandem
        lo = max(0, start - 20_000)
        calls = tandem.find_arrays(C.fetch(args.fasta, fai, 'chr21', lo, end + 20_000).decode())
        alone = max(calls, key=lambda c: min(end, lo + c['end']) - max(start, lo + c['start']))
        numbers['beta_example'] = {'name': 'chr21', 'start': start + 1, 'end': end, 'windows': len(windows), 'unit': told,
                                   'at_unit': [min(at_unit), max(at_unit)], 'within_one': [min(within_one), max(within_one)],
                                   'beside': sorted({length for length, _ in beside}), 'beside_windows': len(beside),
                                   'beside_by_length': {str(k): sum(1 for length, _ in beside if length == k) for k in sorted({x for x, _ in beside})},
                                   'beside_shares': [min(v for _, v in beside), max(v for _, v in beside)] if beside else [0.0, 0.0],
                                   'whole_at_unit': whole[told], 'whole_best': [best, *whole[best]], 'whole_range': [around[0], around[-1]],
                                   'units_spelled': spelled['unit_bp'][row], 'notes': spelled['notes'][row],
                                   'alone': [lo + int(alone['start']) + 1, lo + int(alone['end']), int(alone['period'])]}
    with open(os.path.join(out, 'examples.json'), 'w') as handle:
        json.dump(drawn, handle, indent=1)
    planted = load(args.work, 'planted.json')
    if planted:
        cases = planted['cases']
        numbers['planted_sets'] = planted['table']
        # the arrays of pairs in which the set is clearly the better length: copies of the set closer than the two units of a pair
        with open(os.path.join(out, 'readers.tsv'), 'w') as handle:
            handle.write('group\treader\tarrays\tset\tpair\tunit\tmultiple\tother\n')
            groups = (('sets of 4 to 12 kinds of unit', lambda r: r['job'][2] >= 4 and not r['job'][6]),
                      ('the same, the kinds made two by two, where the set is the better length', lambda r: r['job'][6] and 2 * r['job'][5] + 0.05 <= r['job'][3] / 2))
            clear = {}
            for label, pick in groups:
                rows = [r for r in cases if pick(r) and r['found']]
                for reader, _ in P.READERS:
                    tally = {}
                    for r in rows:
                        what = P.names(r[reader], r)
                        tally[what] = tally.get(what, 0) + 1
                    handle.write(f"{label}\t{reader}\t{len(rows)}\t{tally.get('the set', 0)}\t{tally.get('the pair', 0)}\t{tally.get('one unit', 0)}\t"
                                 f"{tally.get('a multiple of the set', 0)}\t"
                                 f"{len(rows) - sum(tally.get(k, 0) for k in ('the set', 'the pair', 'one unit', 'a multiple of the set'))}\n")
                    clear.setdefault(label, {})[reader] = tally
                clear[label]['arrays'] = len(rows)
            numbers['planted_clear'] = clear

    # ---- figure 4: how far copies may drift
    d = load(args.work, 'planted_drift.json')
    if d:
        with open(os.path.join(out, 'drift.tsv'), 'w') as handle:
            handle.write('unit\trate\tarrays\ttandem\tknown\tbackwards_kept\n')
            for r in d['table']:
                handle.write(f"{r['unit']}\t{r['rate']}\t{r['arrays']}\t{r['tandem']:.4f}\t{r['known']:.4f}\t{r['backwards_kept']}\n")
        numbers['drift'] = d['table']
    if 'rmsk' in g:
        with open(os.path.join(out, 'beta.tsv'), 'w') as handle:
            handle.write('from\tto\tbases\tin_arrays\n')
            for (lo, hi), (x, y) in zip(zip(g['diverged'], g['diverged'][1:]), g['rmsk'].get('BSR/Beta', [])):
                handle.write(f'{lo}\t{hi}\t{x}\t{y}\n')
        sat = {k: [sum(x[0] for x in v), sum(x[1] for x in v)] for k, v in g['rmsk'].items()}
        numbers['rmsk'] = {k: v for k, v in sorted(sat.items(), key=lambda kv: -(kv[1][0] - kv[1][1]))}
        numbers['beta_bins'] = [[lo, hi, x, y] for (lo, hi), (x, y) in zip(zip(g['diverged'], g['diverged'][1:]), g['rmsk'].get('BSR/Beta', []))]
        numbers['censat'] = g['censat']
        if args.tracks:
            numbers['alpha_by_unit'] = alpha_by_unit(args.arrays, args.tracks, fai, g['sequences'])
        numbers['trf'] = {k: g[k] for k in ('trf_records', 'trf_bases', 'trf_only_bases', 'trf_and_arrays', 'arrays_only_bases', 'arrays_only_strict',
                                            'arrays_only_sharp', 'trf_only_strict', 'trf_only_equal', 'trf_both_equal', 'chance_equal', 'trf_apart')}
        numbers['trf']['only_by_length'] = dict(zip(g['lengths'], g['trf_only_by_length']))
        runs = table(os.path.join(args.work, 'gaps', 'trf_only.tsv'))
        big = [r for r in runs if int(r['bp']) >= 1000]
        low = [r for r in big if int(r['bases_equal_one_unit_before']) < 0.35 * int(r['bp'])]
        numbers['trf']['runs_1000'] = [len(big), sum(int(r['bp']) for r in big), len(low), sum(int(r['bp']) for r in low)]
        # the same with its unit given what tandem.py's unit is given in periods.py: one base either side
        three = beside_trf_unit(args.work, args.fasta, fai, args.tracks, big)
        numbers['trf']['runs_1000_again'] = {'the same at the unit': sum(int(r['bases_equal_one_unit_before']) == t[1] for r, t in zip(big, three)),
                                             'low at the unit': sum(t[1] < 0.35 * int(r['bp']) for r, t in zip(big, three)),
                                             'low at the unit and one base either side': sum(max(t) < 0.35 * int(r['bp']) for r, t in zip(big, three)),
                                             'low is under': 0.35}
        apart = table(os.path.join(args.work, 'gaps', 'trf_apart.tsv'))
        strong = [r for r in apart if int(r['trf_score']) >= 100]
        numbers['trf']['apart_score_100'] = [len(strong), sum(int(r['bp']) for r in strong)]
        # the strongest of them, each given to tandem.py alone with 3,000 bases either side
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
        import tandem
        tried = found = 0
        for r in sorted(apart, key=lambda r: -int(r['trf_score']))[:14]:
            a, b = int(r['start']) - 1, int(r['end'])
            lo = max(0, a - 3000)
            calls = tandem.find_arrays(C.fetch(args.fasta, fai, r['name'], lo, b + 3000).decode())
            tried += 1
            found += any(min(b, lo + c['end']) - max(a, lo + c['start']) > 0.3 * (b - a) for c in calls)
        numbers['trf']['strongest_alone'] = [tried, found]

    # ---- figure 5: the other strand
    s = load(args.work, f'strand.{args.strand}.json')
    if s:
        with open(os.path.join(out, 'strand.tsv'), 'w') as handle:
            handle.write('length\tarrays\tsame\tsame_ends\n')
            for k, v in s['by_length'].items():
                handle.write(f'{k}\t{v[0]}\t{v[1]}\t{v[2]}\n')
        numbers['strand'] = {k: v for k, v in s.items() if k != 'examples'}
        other = os.path.join(args.work, 'strand', args.strand + '.rc.arrays.tsv')
        be = numbers.get('beta_example')
        if be and be['name'] == args.strand and os.path.exists(other):
            # the array of the example as the run on the other strand has it: its arrays put back on the forward coordinates
            size = fai[args.strand][0]
            rev = C.read_arrays(other)
            r0, r1 = size - rev['end'], size - rev['start']
            a, b = be['start'] - 1, be['end']
            shared = np.minimum(b, r1) - np.maximum(a, r0)
            numbers['strand_example'] = {'name': args.strand, 'start': a + 1, 'end': b, 'unit': be['unit'], 'bases': b - a,
                                         'in_arrays_of_the_other_run': int(C.mask_of(b - a, r0 - a, r1 - a).sum()),
                                         'arrays': sorted([int(r0[k]) + 1, int(r1[k]), int(rev['period'][k]), float(rev['copies'][k]),
                                                           float(rev['identity'][k]), int(shared[k])] for k in np.flatnonzero(shared >= 1000))}
    with open(os.path.join(out, 'numbers.json'), 'w') as handle:
        json.dump(numbers, handle, indent=1)
    print('written:', ', '.join(sorted(os.listdir(out))))


if __name__ == '__main__':
    main()
