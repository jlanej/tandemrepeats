#!/usr/bin/env python3
"""At which lengths an array repeats: the share of its bases that equal the base L further on, for every L.

  python3 scripts/eval/periods.py GENOME.fa ARRAYS.tsv WORK            # every array of 1,000 bases or more
  python3 scripts/eval/periods.py --planted                            # made-up arrays whose answer is known

tandem.py gives an array one unit. This reads the same bases without
alignment: for every L up to a third of the array (60,000 at most), the
share of bases that are the same as the base L further on, counted by
Fourier transform. Sequence that does not repeat gives about 0.25 to 0.4 at
every L. An array gives a high share at its unit length and at every
multiple of it, so the highest share alone names no unit. What is read off
is the steps: going up from L = 1, each L whose share beats every shorter L
by STEP or more (3 points) and stands 10 points above what two bases of
the array have by chance. A plain repeat has one step, at its unit. An array
whose units come in sets has a step at the unit and a higher one at the set.

For an array the table gets, beside the unit tandem.py reported, the share
at that unit's own length, the steps, and the last step (the length at which
the array repeats best, short of a multiple). The unit and the last step are
"the same" within 3%, and 2 bases at the least; else the last step is longer
(the units come in sets), or shorter with the unit a whole number of it (the
unit is itself a set that beats its part by less than a step, if at all), or
shorter otherwise, of which nothing is said: copies that differ in length
have no one distance between them.

The unit is given two more allowances, and the tables show both. A unit's
length is not always the commonest distance between its copies, so what a
longer or shorter length is compared with is the best share at the unit's
length or one base either side of it (for a unit under 20 bases, its own
length alone): the column share_within_one_base. And where a length within
5% of the unit has a share 10 points above that, the unit is a few bases
off: that length stands in for the unit in the class and in the comparison,
and the columns length_beside and share_beside name it. periods.json counts
what the allowances are worth: "same_by" (how the last step meets the unit),
"stand_in" (the windows judged by another length), "part_by" (which of the
unit and a shorter last step has the higher share) and "unit_alone" (the
classes with the share at the unit's own length and no stand-in).

Three other ways of reading the longer length are set beside it where the
answer is known (--planted): the nearest place the same word of K bases
comes again, which is the kind of spectrum NTRprism draws; the note "units
come in sets of q" that tandem.py makes from its own spelling; and the unit
tandem.py reports.

An array of 60,000 bases or more is read in windows of about 30,000, since
a satellite of megabases is not one thing from end to end, and the table
says how many of its bases lie in windows of each kind.

Needs numpy. Writes WORK/periods.tsv (one line an array) and
WORK/periods.windows.tsv (one line a window), or with --planted
WORK/planted.json if a folder is given.
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import common as C  # noqa: E402

STEP = 0.03              # a longer L is a step when its share beats every shorter L by this much
OFF = 0.10               # a unit's length is taken as off when a length within 5% of it has a share this much higher
ABOVE = 0.10             # a step has to stand this far above what two bases of the array have by chance
REACH = 60_000           # the longest L looked at
COPIES = 3               # an L is looked at only if the array holds this many of it
FLOOR = 1000             # arrays shorter than this are not read
POOL = 0                 # how many L either side are pooled with an L (see pooled); 0 is none
WINDOW = 30_000          # an array of twice this or more is read in windows of about this length
WORD = 6                 # the nearest-word spectrum: NTRprism's word length,
WORD_REACH = 30_000      # its longest distance,
WORD_LEAST = 10          # and how often a word must occur to be used


def shares(code, reach):
    """For L = 1 .. reach: the share of bases of code (0 to 3) that equal the base L further on. Index 0 is unused."""
    n = len(code)
    reach = min(reach, n - 1)
    size = 1 << int(np.ceil(np.log2(2 * n)))
    total = np.zeros(size // 2 + 1, np.complex128)
    for base in range(4):
        f = np.fft.rfft((code == base).astype(np.float64), size)
        total += f * np.conj(f)
    same = np.rint(np.fft.irfft(total, size)[:reach + 1])
    out = same / (n - np.arange(reach + 1))
    out[0] = 0.0
    return out


def at(share, length):
    """The best share at a length or one base either side of it; for a length under 20, the share at that length alone.

    A unit's length is not always the commonest distance between its copies.
    What this returns is not "the share at the length": wherever it is
    printed, the words have to say that the neighbours count.
    """
    lo, hi = max(1, length - 1), min(len(share) - 1, length + 1)
    if length < 20:
        lo = hi = min(length, len(share) - 1)
    return float(share[lo:hi + 1].max()) if hi >= lo else 0.0


def steps(share, n, step=STEP, chance=0.0):
    """[(L, share)]: each L whose share beats every shorter L, and chance, by step or more; the best L of each cluster of neighbours.

    n is the number of bases read. On a short array a share is a count of few
    bases, so the step asked for is never less than three standard errors of
    a share of one half. chance is the share that two bases drawn from the
    array have of being the same: every step has to stand ABOVE over it, so
    that a unit which happens to hold a few more neighbours alike than its
    make-up predicts does not count as repeating at 1 or 2.
    """
    lengths = np.arange(len(share))
    margin = np.maximum(step, 3 * np.sqrt(0.25 / np.maximum(1, n - lengths)))
    best = np.maximum.accumulate(np.maximum(share, chance))
    prior = np.r_[chance, best[:-1]]
    hit = np.flatnonzero((share >= prior + margin) & (share >= chance + ABOVE))
    hit = hit[hit >= 1]
    out = []
    for length in hit.tolist():
        if out and length - out[-1][0] <= max(2, out[-1][0] // 20):
            if share[length] > out[-1][1]:
                out[-1] = (length, float(share[length]))       # the same step, a base or two further on
            continue
        out.append((length, float(share[length])))
    # a step must still stand once its neighbours are merged
    kept = []
    for length, value in out:
        if not kept or value >= kept[-1][1] + margin[length]:
            kept.append((length, value))
    return kept


def by_chance(code):
    """The share that two bases drawn from a sequence of codes have of being the same base."""
    counts = np.bincount(code[code < 4], minlength=4)[:4].astype(float)
    total = counts.sum()
    return float(((counts / total) ** 2).sum()) if total else 0.0


def pooled(share, unit, width=None):
    """The shares with each L given what its nearest neighbours hold above chance.

    A copy that has gained or lost a base is the same as the copy before it
    at L + 1 or L - 1 and not at L, so the bases of an array with such
    copies are spread over neighbouring L. Chance is the middle share over
    all L. Up to `width` L either side are pooled, and fewer in an array of
    a unit under 5. It helps on made-up arrays, and it is off by default:
    where two unit lengths that differ by a base or two lie side by side,
    as 49 and 50 do in the satellites built from AATGG, a pool mixes them.
    """
    width = POOL if width is None else width
    width = min(width, max(0, (unit - 1) // 2))
    if width == 0 or len(share) < 8:
        return share
    chance = float(np.median(share[1:]))
    over = np.maximum(0.0, share - chance)
    over[0] = 0.0
    out = share.copy()
    for j in range(1, width + 1):
        out[:-j] += over[j:]
        out[j:] += over[:-j]
    # a short L has no such neighbours worth pooling: its copies would have to differ in most of their length
    out[:20] = share[:20]
    return out


def read(code, unit=1000, reach=REACH, step=STEP, width=None):
    """The steps of one array whose reported unit is `unit`, as (steps, shares)."""
    reach = min(reach, len(code) // COPIES)
    if reach < 1:
        return [], np.zeros(1)
    share = pooled(shares(code, reach), unit, width)
    return steps(share, len(code), step, by_chance(code)), share


def nearby(share, unit):
    """(L, share): the best share at a length within 5% of the unit, the unit itself and its two neighbours left out."""
    lo, hi = max(1, int(0.95 * unit)), min(len(share) - 1, int(np.ceil(1.05 * unit)))
    if hi - lo < 3:
        return 0, 0.0
    part = share[lo:hi + 1].copy()
    part[max(0, unit - 1 - lo):unit + 2 - lo] = 0.0
    k = int(part.argmax())
    return lo + k, float(part[k])


def nearest_word(code, reach=WORD_REACH, k=WORD, least=WORD_LEAST):
    """The top peak of a spectrum of the kind NTRprism draws, as its script computes it.

    For every word of k bases that the sequence holds `least` times or more:
    the distances from each place it begins back to the place before that
    where it begins, as a histogram that adds up to 1 (a distance over reach
    is counted and not shown). The spectrum is the mean of those histograms,
    and the period read off it is the distance with the highest value.
    Returns (distance, its value, the spectrum).
    """
    dll = C.core()
    code = np.ascontiguousarray(code)
    n = len(code)
    if n <= k:
        return 0, 0.0, np.zeros(2)
    table = np.zeros(1 << (2 * k), np.int32)
    gap = np.zeros(n, np.int32)
    dll.word_gaps(code, n, k, min(reach, n), table, gap)
    word = np.zeros(n - k + 1, np.int64)
    good = np.ones(n - k + 1, bool)
    for j in range(k):
        piece = code[j:n - k + 1 + j]
        word = (word << 2) | (piece & 3)
        good &= piece < 4
    counts = np.bincount(word[good], minlength=1 << (2 * k))
    used = counts >= least
    if not used.any():
        return 0, 0.0, np.zeros(2)
    g = gap[:n - k + 1]
    take = good & (g > 0) & used[word]
    spectrum = np.bincount(g[take], weights=1.0 / (counts[word[take]] - 1), minlength=2) / used.sum()
    spectrum[0] = 0.0
    top = int(spectrum.argmax())
    return top, float(spectrum[top]), spectrum


# ---------------------------------------------------------------- made-up arrays

def mutate(rng, seq, rate, indel=0.1):
    """seq (codes) with a share rate of its bases changed; a share indel of the changes are a base gained or lost."""
    out = []
    draw = rng.random(len(seq))
    kind = rng.random(len(seq))
    for i, b in enumerate(seq.tolist()):
        if draw[i] >= rate:
            out.append(b)
        elif kind[i] < indel / 2:
            continue                                           # lost
        elif kind[i] < indel:
            out.append(b)
            out.append(int(rng.integers(4)))                   # one gained after it
        else:
            out.append((b + int(rng.integers(1, 4))) % 4)      # changed to another base
    return np.array(out, np.uint8)


def planted(rng, monomer, kinds, apart, copies, drift, flank=300, pairs=False):
    """A made-up array: units of `monomer` bases that come in sets of `kinds`, the set copied `copies` times.

    The kinds of unit are each `apart` from one consensus, so two kinds
    differ in about twice that. Every copy of the set is `drift` from the
    one master set, so two copies differ in about twice that. With pairs,
    the kinds are made two by two: the set is A B A' B' ..., where A' is a
    quarter as far from A as B is from the consensus. Returns (codes, first
    base of the array, one past its last, length of the set).
    """
    base = rng.integers(0, 4, monomer).astype(np.uint8)
    if pairs:
        a, b = mutate(rng, base, apart), mutate(rng, base, apart)
        units = []
        for _ in range(kinds // 2):
            units += [mutate(rng, a, apart / 4), mutate(rng, b, apart / 4)]
    else:
        units = [mutate(rng, base, apart) for _ in range(kinds)]
    one = np.concatenate(units)
    body = np.concatenate([mutate(rng, one, drift) for _ in range(copies)])
    left = rng.integers(0, 4, flank).astype(np.uint8)
    right = rng.integers(0, 4, flank).astype(np.uint8)
    return np.concatenate([left, body, right]), flank, flank + len(body), len(one)


def near(found, true, slack=0.03):
    return found > 0 and abs(found - true) <= max(2, slack * true)


READERS = (('tandem', "tandem.py's unit"), ('sets', "tandem.py's note on sets"), ('last_step', 'last step of the shares'),
           ('last_step_pooled', 'last step, neighbours pooled'), ('top', 'highest share'), ('word', 'nearest word, highest value'))


def _planted_case(job):
    import tandem
    seed, monomer, kinds, apart, copies, drift, pairs = job
    rng = np.random.default_rng(seed)
    code, a, b, period = planted(rng, monomer, kinds, apart, copies, drift, pairs=pairs)
    seq = C.text(code)
    calls = tandem.find_arrays(seq)
    out = {'job': job, 'period': period, 'array': b - a}
    # what the readers that need no detector make of the planted bases themselves
    truth = code[a:b]
    st, share = read(truth, monomer, width=0)
    st2, _ = read(truth, monomer, width=2)
    out.update(alone_last_step=st[-1][0] if st else 0, alone_last_step_pooled=st2[-1][0] if st2 else 0, alone_word=nearest_word(truth)[0],
               alone_top=int(np.argmax(share[1:]) + 1) if len(share) > 1 else 0)
    held = sum(max(0, min(b, c['end']) - max(a, c['start'])) for c in calls)
    big = max(calls, key=lambda c: min(b, c['end']) - max(a, c['start']), default=None)
    out['any_array'] = bool(calls) and held > 0
    if big is None or min(b, big['end']) - max(a, big['start']) < 0.5 * (b - a):
        out.update(found=False)
        return out
    notes = tandem.row('x', big)[-1]
    sets = 0
    if 'units come in sets of' in notes:
        sets = int(notes.split('units come in sets of ')[1].split(' ')[0]) * big['period']
    inside = code[big['start']:big['end']]
    st, share = read(inside, big['period'], width=0)
    st2, _ = read(inside, big['period'], width=2)
    word, _, _ = nearest_word(inside)
    top = int(np.argmax(share[1:]) + 1) if len(share) > 1 else 0
    out.update(found=True, held=(min(b, big['end']) - max(a, big['start'])) / (b - a), tandem=big['period'], sets=sets,
               last_step=st[-1][0] if st else 0, last_step_pooled=st2[-1][0] if st2 else 0, steps=[s[0] for s in st], word=word, top=top)
    return out


def names(found, case):
    """What a length a reader gave is, on a made-up array: the set, the unit, the pair, a multiple of the set, or something else."""
    monomer, kinds = case['job'][1], case['job'][2]
    if near(found, case['period']):
        return 'the set'
    if kinds > 1 and near(found, monomer):
        return 'one unit'
    if case['job'][6] and near(found, 2 * monomer):
        return 'the pair'
    if found > 0 and round(found / case['period']) >= 2 and near(round(found / case['period']) * case['period'], found, 0.01):
        return 'a multiple of the set'
    if found > 0 and kinds > 1 and round(found / monomer) >= 2 and near(round(found / monomer) * monomer, found, 0.01):
        return 'some other number of units'
    return 'nothing' if not found else 'another length'


def run_planted(work, processes, repeats=5):
    """Made-up arrays over a grid, and what each way of reading names on them."""
    jobs = []
    seed = 0
    grid = []
    for monomer in (171, 68, 42, 5):
        for kinds in (1, 2, 4, 8, 12):
            if monomer == 5 and kinds == 1:
                continue
            for apart in ((0.1, 0.2, 0.3) if kinds > 1 else (0.0,)):
                for drift in (0.005, 0.02, 0.05):
                    for pairs in ((False, True) if kinds >= 4 else (False,)):
                        grid.append((monomer, kinds, apart, drift, pairs))
    for monomer, kinds, apart, drift, pairs in grid:
        copies = max(12, 6000 // (monomer * kinds))
        for _ in range(repeats):
            seed += 1
            jobs.append((seed, monomer, kinds, apart, copies, drift, pairs))
    started = time.time()
    with Pool(processes) as pool:
        results = pool.map(_planted_case, jobs, chunksize=4)
    seconds = time.time() - started
    print(f'{len(jobs)} made-up arrays, {seconds:.0f} s')
    outcomes = ('the set', 'one unit', 'the pair', 'some other number of units', 'a multiple of the set', 'another length', 'nothing')
    groups = (('one kind of unit', lambda r: r['job'][2] == 1),
              ('sets of 2', lambda r: r['job'][2] == 2),
              ('sets of 4 to 12', lambda r: r['job'][2] >= 4 and not r['job'][6]),
              ('sets of 4 to 12, made two by two', lambda r: r['job'][6]))
    table = {'arrays': len(jobs), 'seconds': seconds, 'groups': {}}
    for key, pick in groups:
        rows = [r for r in results if pick(r)]
        within = [r for r in rows if r['period'] <= 2000]
        beyond = [r for r in rows if r['period'] > 2000]
        line = {'arrays': len(rows), 'set within reach': len(within), 'set beyond reach': len(beyond),
                'found within reach': sum(r['found'] for r in within), 'found beyond reach': sum(r['found'] for r in beyond),
                'no array at all, beyond reach': sum(not r['any_array'] for r in beyond),
                'no array at all, within reach': sum(not r['any_array'] for r in within), 'readers': {}, 'alone': {}}
        print(f"  {key}: {len(rows)} arrays; set of 2,000 bases or under: {len(within)}, of which tandem.py reports an array over half of it "
              f"for {line['found within reach']}; set over 2,000: {len(beyond)}, reported for {line['found beyond reach']}, "
              f"no array at all for {line['no array at all, beyond reach']}")
        found = [r for r in rows if r['found']]
        for reader, label in READERS:
            tally = {o: sum(names(r[reader], r) == o for r in found) for o in outcomes}
            line['readers'][reader] = tally
            print(f"      {label:30s} of {len(found)}: " + ', '.join(f'{o} {v}' for o, v in tally.items() if v))
        for reader, label in (('alone_last_step', 'last step, planted bases alone'), ('alone_last_step_pooled', 'pooled, planted bases alone'),
                              ('alone_top', 'highest share, planted bases alone'), ('alone_word', 'nearest word, planted bases alone')):
            tally = {o: sum(names(r[reader], r) == o for r in rows) for o in outcomes}
            line['alone'][reader] = tally
            print(f"      {label:30s} of {len(rows)}: " + ', '.join(f'{o} {v}' for o, v in tally.items() if v))
        table['groups'][key] = line
    if work:
        with open(os.path.join(work, 'planted.json'), 'w') as handle:
            json.dump({'table': table, 'cases': results}, handle)
    return table


# ---------------------------------------------------------------- the genome

def windows(start, end):
    """An array as windows: one if it is under two windows long, else equal parts of WINDOW bases or a little more."""
    parts = max(1, (end - start) // WINDOW)
    edges = np.linspace(start, end, parts + 1).astype(np.int64)
    return list(zip(edges[:-1].tolist(), edges[1:].tolist()))


def judge(st, period):
    """How the unit tandem.py reported stands to the steps of a window: (class, last step, its share).

    same     the unit is the last step, within 3% and 2 bases at the least
    longer   the last step is longer: the window repeats better at a length the unit is a part of
    part     the last step is shorter and the unit is a whole number of it: the unit is a set that beats its part by less
             than a step (3 points), if at all
    apart    the last step is shorter and the unit is no multiple of it. Copies that differ in length have no one
             distance between them, so the unit of such an array does not show as a step: nothing is said of it
    no step  no length beats every shorter one by 3 points and stands 10 points above what two bases of the window have
             by chance: nothing is said either
    """
    if not st:
        return 'no step', 0, 0.0
    last, value = st[-1]
    if near(last, period):
        return 'same', last, value
    if last > period:
        return 'longer', last, value
    times = round(period / last)
    if times >= 2 and abs(period - times * last) <= max(2, 0.03 * period):
        return 'part', last, value
    return 'apart', last, value


def _set_pool(width):
    globals()['POOL'] = width


def _read_arrays(job):
    fasta, work, name, rows = job
    fai = C.read_fai(fasta)
    code = C.chrom_codes(work, fasta, fai, name)
    out = []
    for k, start, end, period in rows:
        parts = []
        for a, b in windows(start, end):
            piece = np.asarray(code[a:b])
            st, share = read(piece, period)
            alone = float(share[period]) if period < len(share) else 0.0      # at the unit's own length
            own = at(share, period) if period < len(share) else 0.0           # or one base either side of it
            beside, beside_share = nearby(share, period) if period < len(share) else (0, 0.0)
            # a unit whose length is a few bases off shows nothing at its own length and a clear share beside it
            off = beside_share >= own + OFF
            kind, last, value = judge(st, beside if off else period)
            word, _, _ = nearest_word(piece)
            parts.append((a, b, own, kind, last, value, word, st, beside if off else 0, beside_share if off else 0.0, alone,
                          judge(st, period)[0]))
        out.append((k, parts))
    return name, out


def run_genome(args):
    started = time.time()
    fai = C.read_fai(args.fasta)
    table = C.read_arrays(args.arrays)
    index = C.by_name(table)
    bp = table['end'] - table['start']
    jobs = []
    for name in fai:
        if name not in index or (args.only and name not in args.only):
            continue
        C.chrom_codes(args.work, args.fasta, fai, name)
        rows = [(int(k), int(table['start'][k]), int(table['end'][k]), int(table['period'][k])) for k in index[name] if bp[k] >= args.floor]
        rows.sort(key=lambda r: r[1] - r[2])
        batch, size = [], 0
        for r in rows:
            batch.append(r)
            size += r[2] - r[1]
            if size >= 2_000_000 or len(batch) >= 500:
                jobs.append((args.fasta, args.work, name, batch))
                batch, size = [], 0
        if batch:
            jobs.append((args.fasta, args.work, name, batch))
    jobs.sort(key=lambda j: -sum(r[2] - r[1] for r in j[3]))
    print(f'{sum(len(j[3]) for j in jobs):,} arrays of {args.floor:,} bases or more in {len(jobs)} jobs', flush=True)
    found = {}
    with Pool(args.processes, _set_pool, (POOL,)) as pool:
        for name, out in pool.imap_unordered(_read_arrays, jobs):
            for k, parts in out:
                found[k] = parts
    kinds = ('same', 'longer', 'part', 'apart', 'no step')
    summary = {'arrays': len(found), 'windows': 0, 'bases': 0, 'step': STEP, 'off': OFF, 'pool': POOL, 'classes': {k: 0 for k in kinds},
               'off_bases': 0, 'off_windows': 0, 'gain': {}, 'by_unit': {}, 'seconds': 0,
               # how the last step meets the unit in the windows of the class "same"
               'same_by': {'to the base': 0, 'one or two bases off': 0, 'further off, within 3%': 0, 'by a stand-in': 0},
               # the windows judged by a length that stands in for the unit, by the class they got
               'stand_in': {k: 0 for k in kinds},
               # the windows of the class "part" by which of the two has the higher share: a unit can be ahead of the last step and be no step
               'part_by': {'the last step has the higher share, or the same': 0, 'the unit has the higher share': 0},
               # the same classes and gains with the share at the unit's own length alone and no stand-in
               'unit_alone': {'classes': {k: 0 for k in kinds}, 'gain': {}}}
    gains = ((0.03, 0.05), (0.05, 0.10), (0.10, 0.20), (0.20, 2.0))

    def gain_key(gain):
        if gain < 0.03:
            return 'under 0.03'
        lo, hi = next((lo, hi) for lo, hi in gains if lo <= gain < hi)
        return f'{lo:.2f} to {hi:.2f}' if hi < 2 else f'{lo:.2f} and over'

    units = (('1 to 6', 1, 6), ('7 to 99', 7, 99), ('100 to 2,000', 100, 10**9))
    with open(os.path.join(args.work, args.out + '.tsv'), 'w') as handle, open(os.path.join(args.work, args.out + '.windows.tsv'), 'w') as wh:
        handle.write('name\tstart\tend\tbp\tperiod\tidentity\tbounds\twindows\tshare_at_period\tshare_within_one_base\t'
                     + '\t'.join('bp_' + k.replace(' ', '_') for k in kinds)
                     + '\tbp_unit_off\tcommonest_last_step\tbp_with_it\tshare_at_it\tnearest_word\tnotes\n')
        wh.write('name\tstart\tend\tarray_start\tperiod\tshare_at_period\tshare_within_one_base\tlength_beside\tshare_beside\tclass\tlast_step\t'
                 'share_at_last_step\tnearest_word\tsteps\n')
        for k in sorted(found):
            parts = found[k]
            size = sum(b - a for a, b, *_ in parts)
            own = sum((b - a) * o for a, b, o, *_ in parts) / size
            alone = sum((p[1] - p[0]) * p[10] for p in parts) / size
            by = {kind: sum(b - a for a, b, o, kd, *_ in parts if kd == kind) for kind in kinds}
            off = sum(p[1] - p[0] for p in parts if p[8])
            # the last step most bases have, steps within 3% of each other counted as one
            lasts = sorted((p[4], p[1] - p[0], p[5]) for p in parts if p[4])
            groups = []
            for last, size_, value in lasts:
                if groups and near(last, groups[-1][0]):
                    groups[-1][1] += size_
                    groups[-1][2] += size_ * value
                else:
                    groups.append([last, size_, size_ * value])
            top = max(groups, key=lambda g: g[1]) if groups else [0, 0, 0.0]
            words = sorted((p[6], p[1] - p[0]) for p in parts)
            word = max(set(w for w, _ in words), key=lambda w: sum(sz for ww, sz in words if ww == w))
            handle.write(f"{table['name'][k]}\t{table['start'][k] + 1}\t{table['end'][k]}\t{bp[k]}\t{table['period'][k]}\t{table['identity'][k]}\t"
                         f"{'sharp' if table['sharp'][k] else 'loose'}\t{len(parts)}\t{alone:.4f}\t{own:.4f}\t" + '\t'.join(str(by[kind]) for kind in kinds)
                         + f"\t{off}\t{top[0]}\t{top[1]}\t{top[2] / max(1, top[1]):.4f}\t{word}\t{table['notes'][k]}\n")
            period = int(table['period'][k])
            name_ = next(n for n, lo, hi in units if lo <= period <= hi)
            for a, b, o, kind, last, value, w, st, beside, beside_share, alone, kind_alone in parts:
                wh.write(f"{table['name'][k]}\t{a + 1}\t{b}\t{table['start'][k] + 1}\t{period}\t{alone:.4f}\t{o:.4f}\t{beside}\t{beside_share:.4f}\t"
                         f"{kind}\t{last}\t{value:.4f}\t{w}\t{';'.join(f'{x}:{y:.3f}' for x, y in st)}\n")
                size_ = b - a
                summary['windows'] += 1
                summary['bases'] += size_
                summary['classes'][kind] += size_
                if beside:
                    summary['off_bases'] += size_
                    summary['off_windows'] += 1
                    summary['stand_in'][kind] += size_
                if kind == 'same':
                    apart_by = abs(last - period)
                    how = ('by a stand-in' if beside else 'to the base' if apart_by == 0 else 'one or two bases off' if apart_by <= 2
                           else 'further off, within 3%')
                    summary['same_by'][how] += size_
                reach = 'last step of 2,000 or under' if last <= 2000 else 'last step over 2,000'
                if kind == 'part':
                    ahead = value >= (beside_share if beside else o)
                    summary['part_by']['the last step has the higher share, or the same' if ahead else 'the unit has the higher share'] += size_
                if kind in ('longer', 'part'):
                    key = gain_key(value - (beside_share if beside else o))
                    summary['gain'].setdefault(kind, {}).setdefault(key, {}).setdefault(reach, 0)
                    summary['gain'][kind][key][reach] += size_
                    if key != 'under 0.03':
                        summary['by_unit'].setdefault(kind, {}).setdefault(name_, {}).setdefault(key, 0)
                        summary['by_unit'][kind][name_][key] += size_
                summary['unit_alone']['classes'][kind_alone] += size_
                if kind_alone in ('longer', 'part'):
                    key = gain_key(value - alone)
                    summary['unit_alone']['gain'].setdefault(kind_alone, {}).setdefault(key, {}).setdefault(reach, 0)
                    summary['unit_alone']['gain'][kind_alone][key][reach] += size_
    block = [k for k in found if 'long:' in table['notes'][k]]
    summary['from_a_block'] = {'arrays': len(block), 'bases': int(sum(bp[k] for k in block)),
                               'classes': {kind: int(sum(b - a for k in block for a, b, o, kd, *_ in found[k] if kd == kind)) for kind in kinds},
                               'unit_off': int(sum(p[1] - p[0] for k in block for p in found[k] if p[8]))}
    summary['seconds'] = time.time() - started
    with open(os.path.join(args.work, args.out + '.json'), 'w') as handle:
        json.dump(summary, handle, indent=1)
    print(f'written: {args.out}.tsv, {args.out}.windows.tsv and {args.out}.json, {time.time() - started:.0f} s')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta', nargs='?')
    ap.add_argument('arrays', nargs='?')
    ap.add_argument('work', nargs='?')
    ap.add_argument('--planted', action='store_true', help='made-up arrays whose answer is known')
    ap.add_argument('--floor', type=int, default=FLOOR)
    ap.add_argument('--only', action='append')
    ap.add_argument('--pool', type=int, default=POOL, help='how many lengths either side are pooled with a length (default 0, none)')
    ap.add_argument('--out', default='periods', help='name of the two tables written into WORK (default periods)')
    ap.add_argument('--processes', type=int, default=4)
    args = ap.parse_args()
    globals()['POOL'] = args.pool
    if args.planted:
        run_planted(args.work or args.fasta, args.processes)
        return
    if not (args.fasta and args.arrays and args.work):
        ap.error('GENOME.fa ARRAYS.tsv WORK are needed')
    run_genome(args)


if __name__ == '__main__':
    main()
