#!/usr/bin/env python3
"""Check scripts/tandem.py against answers that are already known.

  python3 scripts/tandem_check.py                # the two loci in testdata/ and a made-up long array: no network, a few seconds
  python3 scripts/tandem_check.py --chr21 WORK   # T2T chr21 against UCSC's TRF track
  python3 scripts/tandem_check.py --genes WORK   # 35 genes with well-known repeats, on T2T

WORK is any folder for downloads (about 50 MB for chr21, 3 MB for the genes)
and for the detector's own output, which is reused until tandem.py changes.
The chr21 check leaves out the short arm and centromere, 12.5 Mb that are
mostly satellite arrays, where TRF's records overlap each other many times
over; add --whole to include them.

The first check stops with an error if a result it states no longer holds.
One part of it makes up an array too long to align whole, which the detector
settles in pieces, and asks that the pieces come back as one array. Its last
part hands the detector two seeds that tie and asks that they have an order.
The other two print what they measure, since TRF is a second opinion and not
the truth.

Python 3.10 or later, standard library only.
"""
import argparse
import bisect
import csv
import heapq
import json
import os
import random
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tandem as T  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
COL18A1 = ROOT / 'testdata' / 'chr21_43867138-43869465'
DIP2A = ROOT / 'testdata' / 'chr21_44892893-44893004'
UCSC = 'https://api.genome.ucsc.edu/getData/'
NCBI = 'https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/'

# gene: (unit length in bases, what the repeat is, the published unit if the check locates the repeat by it)
GENES = {
    'ABCA7': (25, 'intron 18', None), 'ACAN': (57, 'exon 12, 19 amino acids', None),
    'APOB': (15, "3' hypervariable repeat", 'ATAATTAAATATTTT'), 'AR': (3, 'exon 1 CAG', 'CAG'),
    'CACNA1C': (30, 'intron 3', None), 'CEL': (33, 'exon 11, 11 amino acids', None),
    'CNBP': (4, 'intron 1 CCTG', 'CCTG'), 'CSTB': (12, 'promoter dodecamer', 'CCCCGCCCCGCG'),
    'DMPK': (3, "3' UTR CTG", 'CTG'),
    'DRD4': (48, 'exon 3, 16 amino acids', 'CCCCGCGCCCGGCCTGCCCCCGGACCCCTGCGGCTCCAACTGTGCTCC'),
    'FLG': (972, 'filaggrin repeat, 324 amino acids', None), 'FXN': (3, 'intron 1 GAA', 'GAA'),
    'GP1BA': (39, '13 amino acids', None), 'HRAS': (28, "3' VNTR", None), 'HTT': (3, 'exon 1 CAG', 'CAG'),
    'IL1RN': (86, 'intron 2', None), 'INS': (14, "5' VNTR", 'ACAGGGGTGTGGGG'),
    'IVL': (30, 'involucrin repeat, 10 amino acids', None),
    'MAOA': (30, 'promoter uVNTR', 'ACCGGCACCGGCACCAGTACCCGCACCAGT'), 'MUC1': (60, 'exon 2, 20 amino acids', None),
    'MUC2': (69, '23 amino acids', None), 'MUC21': (45, '15 amino acids', None), 'MUC4': (48, '16 amino acids', None),
    'MUC5AC': (24, '8 amino acids', None), 'MUC6': (507, '169 amino acids', None), 'MUC7': (69, '23 amino acids', None),
    'NOS3': (27, 'intron 4', None), 'PER3': (54, 'exon 18, 18 amino acids', None),
    'PLIN4': (99, 'exon 3, 33 amino acids', None), 'PRDM9': (84, 'zinc fingers, 28 amino acids', None),
    'RFC1': (5, 'intron 2 AAAAG', 'AAAAG'),
    'SLC6A3': (40, "3' UTR", 'AGGAGCGTGTCCTATCCCCGGACGCATGCAGGGCCCCCAC'),
    'SLC6A4': (22, '5-HTTLPR, 20 to 23 bases', None), 'WDR7': (69, 'intron', None),
    'LPA': (5550, 'kringle IV type 2: longer than the default limit of 2,000', None),
}


def fetch(url, tries=4):
    for attempt in range(tries):
        try:
            request = urllib.request.Request(url, headers={'accept': 'application/json', 'user-agent': 'tandem-check'})
            with urllib.request.urlopen(request, timeout=300) as response:
                return json.load(response)
        except Exception as error:  # the public services drop a request now and then
            last = error
            time.sleep(2 + 3 * attempt)
    raise last


def rotation(unit):
    return min(unit[i:] + unit[:i] for i in range(len(unit)))


def table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def need(statement, ok):
    print(('  ok    ' if ok else '  WRONG ') + statement)
    if not ok:
        sys.exit('a result this check states no longer holds')


# ------------------------------------------------------------ the two loci

def check_col18a1():
    """Three clean repeats and one loose one, in 22 sequences whose layout was worked out by hand."""
    print('COL18A1 intron 32: 22 sequences, each with a 61-base repeat, a 36-base array and a 43-base repeat')
    seqs = dict(T.read_fasta(str(COL18A1 / 'region.fa')))
    alleles = {r['name']: r for r in table(COL18A1 / 'alleles.tsv')}
    standard = {rotation(r['layout'].replace(' ', '')) for r in table(COL18A1 / 'units.tsv') if r['unit'].isdigit()}
    parts = ['pre', 'vntr61', 'spacer1', 'shoulder', 'array', 'spacer2', 'vntr43', 'post']
    got = defaultdict(list)
    units_ok = kinds_ok = standard_ok = lossless = starts = shoulder = 0
    for r in table(COL18A1 / 'region_segments.tsv'):
        seq = seqs[r['name']].upper()
        pos, where = 0, {}
        for part in parts:
            where[part] = (pos, pos + int(r[part + '_bp']))
            pos += int(r[part + '_bp'])
        calls = T.find_arrays(seq)
        for part in ('vntr61', 'array', 'vntr43'):
            a, b = where[part]
            c = max(calls, key=lambda c: min(b, c['end']) - max(a, c['start']))
            got[part].append((c['start'] - a, c['end'] - b, c['period'], c['sharp']))
            if part == 'array':
                hand = alleles.get(r['name'])
                count = int(hand['unit_count']) if hand else int(r['array_units'])
                units_ok += abs(len(c['units']) - count) <= 1
                kinds_ok += not hand or abs(len(c['kinds']) - len(set(hand['units']))) <= 2
                top = max(c['kinds'], key=c['kinds'].get)
                standard_ok += rotation(top) in standard
                lossless += c['head'] + ''.join(c['units']) + c['tail'] == seq[c['start']:c['end']]
                starts += c['unit'].startswith('AGTGTGGG')
        a, b = where['shoulder']
        shoulder += any(min(b, c['end']) - max(a, c['start']) > 0.5 * (b - a) for c in calls if c['end'] <= where['array'][0] + 30)
    n = len(seqs)
    for part, label in (('vntr61', '61-base repeat'), ('array', '36-base array'), ('vntr43', '43-base repeat')):
        v = got[part]
        print(f"  {label}: start {min(x[0] for x in v):+d}..{max(x[0] for x in v):+d}, end {min(x[1] for x in v):+d}..{max(x[1] for x in v):+d} "
              f"against the hand-made bounds; unit lengths {sorted(Counter(x[2] for x in v).items())}; sharp in {sum(x[3] for x in v)}")
    need(f'61-base repeat: found in all {n}, unit 61, start on the hand-made base, end within 9', all(x[0] == 0 and -9 <= x[1] <= 0 and x[2] == 61 for x in got['vntr61']))
    need(f'43-base repeat: found in all {n}, unit 43, both ends on the hand-made bases', all(x[:3] == (0, 0, 43) for x in got['vntr43']))
    need(f'36-base array: found in all {n}, starting 24 bases before the hand-made start in every one (as TRF does) and ending 7 to 14 before the hand-made end',
         all(x[0] == -24 and -14 <= x[1] <= -7 and 34 <= x[2] <= 42 for x in got['array']))
    need(f'36-base array: unit count within 1 of the hand count in all {n}', units_ok == n)
    need(f'36-base array: number of different units within 2 of the hand count in all {n}', kinds_ok == n)
    need(f'36-base array: the commonest unit is one of the five hand-made standard units in all {n}', standard_ok == n)
    need(f'36-base array: units are cut at the same place in all {n}, and spell the sequence back exactly', starts == n and lossless == n)
    need(f'the looser repeat before the array is reported, as one array, in at least 15 of {n} (it is {shoulder})', shoulder >= 15)


def check_dip2a():
    """A compound CTTT repeat in 21 sequences."""
    print('\nDIP2A: a CTTT repeat in 21 sequences')
    seqs = dict(T.read_fasta(str(DIP2A / 'flank1kb.fa')))
    locus = dict(T.read_fasta(str(DIP2A / 'locus.fa')))
    hand = {r['name']: r for r in table(DIP2A / 'alleles.tsv')}
    rows = []
    for name, seq in seqs.items():
        seq = seq.upper()
        a = seq.find(locus[name].upper())
        b = a + len(locus[name])
        here = [c for c in T.find_arrays(seq) if c['end'] > a and c['start'] < b and T.canonical(c['unit']) == 'AAAG']
        rows.append((name, b - a, here[0]['start'] - a, here[0]['end'] - b, here[0]['copies']) if len(here) == 1 else None)
    need(f'exactly one CTTT array at the locus in all {len(seqs)}', all(rows))
    need('it starts 7 or 8 bases into the hand-made interval (after the lead TGCTTGT) and ends 19 to 22 before its end (before the run of T)',
         all(7 <= r[2] <= 8 and -22 <= r[3] <= -19 for r in rows))
    span = sorted((int(hand[r[0]]['allele_bp']), r[4]) for r in rows)
    need(f'copies rise with the length of the allele: {span[0][1]:.1f} copies at {span[0][0]} bases to {span[-1][1]:.1f} at {span[-1][0]}',
         all(x[1] <= y[1] + 1 for x, y in zip(span, span[1:])))


# ------------------------------------------------------------ an array too long to align whole

def check_long():
    """A made-up array of 103,000 bases, which is settled in pieces: the pieces must come back as one array."""
    print('\nA made-up array of unit 340, too long to align whole')
    rng = random.Random(340)
    unit = ''.join(rng.choice('ACGT') for _ in range(340))

    def other(base):
        return rng.choice([x for x in 'ACGT' if x != base])

    def copies(n, wear=0.04):
        return ''.join(other(c) if rng.random() < wear else c for _ in range(n) for c in unit)

    def flank():
        return ''.join(rng.choice('ACGT') for _ in range(3000))

    # three copies with every sixth base changed: 83% like their neighbours, but with no 8 bases in a row that match,
    # so the seeds stop there and start again, and each half is settled on its own
    patch = ''.join(other(c) if i % 6 == 3 else c for i, c in enumerate(unit * 3))
    array = copies(150) + patch + copies(150)
    seq = flank() + array + flank()
    runs = [s for s in T.seeds(seq) if abs(s[1] - 340) <= 8 and s[3] - s[2] > 10_000]
    need('its seeds stop at three worn copies in the middle and start again', len(runs) >= 2)
    calls = [c for c in T.find_arrays(seq) if c['end'] - c['start'] > 5000]
    one = calls[0] if calls else None
    need('it is reported as one array of unit 340, joined from its pieces, with both ends within a unit of where it was put',
         len(calls) == 1 and one['period'] == 340 and one.get('pieces', 1) >= 2
         and abs(one['start'] - 3000) <= 340 and abs(one['end'] - 3000 - len(array)) <= 340)
    # the same array with its second half on the other strand is two arrays, and they meet at the turn
    half = copies(150)
    turned = copies(150).translate(T.COMPLEMENT)[::-1]
    seq = flank() + half + turned + flank()
    calls = [c for c in T.find_arrays(seq) if c['end'] - c['start'] > 5000]
    turn = 3000 + len(half)
    need('with its second half on the other strand it is two arrays that meet within a unit of the turn',
         len(calls) == 2 and all(c['period'] == 340 for c in calls) and abs(calls[0]['end'] - turn) <= 340 and abs(calls[1]['start'] - turn) <= 340)


def check_part():
    """A made-up array in which a shorter unit reads better over a small part: the array must not be given up to that part."""
    print('\nA made-up array of unit 120 in which a 30-base part of the unit reads better over 2,490 bases')
    rng = random.Random(120)

    def other(base):
        return rng.choice([x for x in 'ACGT' if x != base])

    def copies(unit, n, wear=0.10):
        return ''.join(other(c) if rng.random() < wear else c for _ in range(n) for c in unit)

    def flank():
        return ''.join(rng.choice('ACGT') for _ in range(3000))

    part = ''.join(rng.choice('ACGT') for _ in range(30))
    # the unit: four 30-base parts, each two thirds like the first, with no eight bases in a row shared between them
    unit = part + ''.join(''.join(other(c) if i % 3 == k else c for i, c in enumerate(part)) for k in range(3))
    # the same four parts with only every eighth base changed: from part to part seven bases in a row match, never eight
    near = part + ''.join(''.join(other(c) if i % 8 == 2 * k + 1 else c for i, c in enumerate(part)) for k in range(3))
    # over these 2,490 bases the 30-base part explains more per base than the 120-base unit does over the whole array,
    # so by the rules for two readings of one stretch it wins, although it reads a thirtieth of the array
    inner = near * 10 + part * 3 + near * 10
    array = copies(unit, 130) + inner + copies(unit, 450)
    seq = flank() + array + flank()
    calls = T.find_arrays(seq)
    whole = [c for c in calls if c['end'] - c['start'] > 0.9 * len(array)]
    need('it is one array of unit 120 from end to end, not given up to the reading of that part',
         len(whole) == 1 and whole[0]['period'] == 120 and abs(whole[0]['start'] - 3000) <= 120
         and abs(whole[0]['end'] - 3000 - len(array)) <= 120)
    held = bytearray(len(seq))
    for c in calls:
        held[c['start']:c['end']] = b'\x01' * (c['end'] - c['start'])
    bare = len(array) - sum(held[3000:3000 + len(array)])
    need(f'no more than one unit of it lies outside every array (it is {bare} bases)', bare <= 120)


# ------------------------------------------------------------ two seeds that tie

def check_tie():
    """Two seeds alike in all but what they are left of must have an order, or the heap that holds them cannot be built.

    No sequence has been found that makes find_arrays meet such a pair, made up or not, but one record of a real
    assembly did. So look_again is handed what it had there: a sharp array and a loose one that both gave way,
    with the same bases of both in no array.
    """
    print('\nTwo seeds that tie: the same bare bases left by a sharp array of unit 46 and a loose one of unit 49')
    alike = (-28 / 49, 49, 28, 30_475, 30_528)
    try:
        kinds = [seed[5] for seed in sorted(alike + (kind,) for kind in (T.LEFT, T.LEFT_OF_SHARP, T.FIRST))]
    except TypeError:
        kinds = None
    need('seeds alike in their first five parts come in the order: first seed, left of a sharp array, left of any other',
         kinds == [T.FIRST, T.LEFT_OF_SHARP, T.LEFT])
    rng = random.Random(49)
    unit = ''.join(rng.choice('ACGT') for _ in range(49))
    flank = ''.join(rng.choice('ACGT') for _ in range(400))
    seq = flank + unit * 12 + flank[::-1]
    # the arrays that stand hold more than half of each of the two that gave way, and leave 560..760 of both bare
    stand = [{'start': 400, 'end': 560}, {'start': 760, 'end': 988}]
    sharp = {'start': 400, 'end': 988, 'seed': 46, 'sharp': True}
    loose = {'start': 480, 'end': 920, 'seed': 49, 'sharp': False}
    seeds = T.look_again(seq, stand, [(sharp, True), (loose, True)])
    need('look_again seeds those bases at 46 and at 49 and gives the same seed twice, once for each array',
         len(seeds) == 2 and seeds[0][:5] == seeds[1][:5] and {seeds[0][5], seeds[1][5]} == {T.LEFT_OF_SHARP, T.LEFT})
    try:
        heapq.heapify(seeds)
        first = heapq.heappop(seeds)[5]
    except TypeError:
        first = None
    need('the two go on one heap, and the one left of the sharp array comes off it first', first == T.LEFT_OF_SHARP)


# ------------------------------------------------------------ chromosome 21 against TRF

def arrays_for(fasta, out, max_period=T.MAX_PERIOD):
    """Run the detector on a FASTA file, or reuse its earlier output if tandem.py has not changed since."""
    if os.path.exists(out) and os.path.getmtime(out) > os.path.getmtime(T.__file__):
        return table(out)
    from multiprocessing import Pool
    started = time.time()
    offsets = {}
    with Pool() as pool, open(out + '.part', 'w') as handle:
        handle.write('\t'.join(T.COLUMNS) + '\n')
        for name, seq in T.read_fasta(fasta, offsets):
            for call in T.find_arrays_parallel(seq, pool, max_period=max_period):
                handle.write('\t'.join(map(str, T.row(name, call, offsets.get(name, 0)))) + '\n')
    os.replace(out + '.part', out)
    print(f'  detector ran in {time.time() - started:.0f} s on {os.cpu_count()} cores')
    return table(out)


def unit_class(p):
    return '1' if p == 1 else '2-6' if p <= 6 else '7-29' if p < 30 else '30-99' if p < 100 else '100-499' if p < 500 else '500+'


CLASSES = ['1', '2-6', '7-29', '30-99', '100-499', '500+']


def union(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def covered(a, b, merged, starts):
    """Bases of a..b that lie in the sorted, disjoint intervals merged."""
    i = max(0, bisect.bisect_right(starts, a) - 1)
    n = 0
    while i < len(merged) and merged[i][0] < b:
        n += max(0, min(b, merged[i][1]) - max(a, merged[i][0]))
        i += 1
    return n


def check_chr21(work, whole=False):
    os.makedirs(work, exist_ok=True)
    fasta = os.path.join(work, 'chr21.fa')
    if not os.path.exists(fasta):
        dna = fetch(UCSC + 'sequence?genome=hs1;chrom=chr21')['dna'].upper()
        with open(fasta, 'w') as handle:
            handle.write('>chr21\n' + '\n'.join(dna[i:i + 60] for i in range(0, len(dna), 60)) + '\n')
    tracks = {}
    for track in ('simpleRepeat', 'censat'):
        path = os.path.join(work, f'chr21.{track}.json')
        if not os.path.exists(path):
            with open(path, 'w') as handle:
                json.dump(fetch(UCSC + f'track?genome=hs1;track={track};chrom=chr21')[track], handle)
        tracks[track] = json.load(open(path))
    # the centromere track names everything in the satellite-rich short arm and centromere; "ct" marks its ordinary stretches
    satellite = union((r['chromStart'], r['chromEnd']) for r in tracks['censat'] if not r['name'].startswith('ct'))
    sat_starts = [x[0] for x in satellite]
    cut = 0 if whole else (satellite[-1][1] // 100_000 + 1) * 100_000
    part = fasta
    if cut:
        part = os.path.join(work, 'chr21.long_arm.fa')
        if not os.path.exists(part):
            dna = dict(T.read_fasta(fasta))['chr21']
            with open(part, 'w') as handle:
                handle.write(f'>chr21 from {cut + 1:,} @offset={cut}\n' + '\n'.join(dna[i:i + 60] for i in range(cut, len(dna), 60)) + '\n')
    print(f'\nT2T-CHM13 chr21 against the UCSC track "Simple Tandem Repeats by TRF"' + (f', from base {cut + 1:,} on' if cut else ', all of it'))
    calls = [dict(start=int(r['start']) - 1, end=int(r['end']), period=int(r['period']), copies=float(r['copies']),
                  identity=float(r['identity']), score=int(r['score']), sharp=r['bounds'] == 'sharp', unit=r['consensus'])
             for r in arrays_for(part, os.path.join(work, 'chr21.arrays.tsv' if whole else 'chr21.long_arm.arrays.tsv'))]
    trf = [dict(start=r['chromStart'], end=r['chromEnd'], period=r['period'], copies=r['copyNum'], match=r['perMatch'], score=r['score'])
           for r in tracks['simpleRepeat'] if r['chromStart'] >= cut]

    def where(a, b):
        return 'satellites' if covered(a, b, satellite, sat_starts) * 2 > b - a else 'elsewhere'

    mine = union((c['start'], c['end']) for c in calls)
    mine_starts = [x[0] for x in mine]
    theirs = union((t['start'], t['end']) for t in trf)
    their_starts = [x[0] for x in theirs]
    zones = ('elsewhere', 'satellites') if whole else ('elsewhere',)
    for zone in zones:
        m = sum(b - a for a, b in mine if where(a, b) == zone)
        t = sum(b - a for a, b in theirs if where(a, b) == zone)
        both = sum(covered(a, b, theirs, their_starts) for a, b in mine if where(a, b) == zone)
        print(f'  {zone}: TRF marks {t:,} bases, the detector {m:,}; {both:,} in both '
              f'({100 * both / max(1, t):.1f}% of TRF\'s, {100 * both / max(1, m):.1f}% of the detector\'s)')

    # TRF often lists one repeat several times with different units: records that overlap by half are one locus
    trf.sort(key=lambda t: (t['start'], t['end']))
    loci = []
    for t in trf:
        for locus in loci[-6:]:
            over = min(t['end'], locus['end']) - max(t['start'], locus['start'])
            if over >= 0.5 * min(t['end'] - t['start'], locus['end'] - locus['start']):
                locus['records'].append(t)
                locus['start'], locus['end'] = min(locus['start'], t['start']), max(locus['end'], t['end'])
                break
        else:
            loci.append(dict(start=t['start'], end=t['end'], records=[t]))
    calls.sort(key=lambda c: c['start'])
    call_starts = [c['start'] for c in calls]
    longest = max(c['end'] - c['start'] for c in calls)

    def overlapping(a, b):
        i = bisect.bisect_left(call_starts, a - longest)
        out = []
        while i < len(calls) and calls[i]['start'] < b:
            if calls[i]['end'] > a:
                out.append(calls[i])
            i += 1
        return out

    def kin(p, q):
        big, small = max(p, q), min(p, q)
        if big - small <= max(1, 0.1 * big):
            return True
        k = round(big / small)
        return k >= 2 and abs(big - k * small) <= max(1, 0.05 * big)

    tally = defaultdict(Counter)
    ends = defaultdict(list)
    by_score = defaultdict(Counter)
    for locus in loci:
        best = max(locus['records'], key=lambda t: t['score'])
        key = (where(locus['start'], locus['end']), unit_class(best['period']))
        found = covered(locus['start'], locus['end'], mine, mine_starts) * 2 >= locus['end'] - locus['start']
        near = overlapping(locus['start'], locus['end'])
        tally[key]['loci'] += 1
        tally[key]['found'] += found
        if key[0] == 'elsewhere' and best['period'] >= 7:
            bin_ = next(x for x in (500, 200, 120, 80, 60, 50) if best['score'] >= x)
            by_score[bin_]['loci'] += 1
            by_score[bin_]['found'] += found
        if found:
            tally[key]['unit'] += any(kin(c['period'], t['period']) for c in near for t in locus['records'])
            pairs = [(min(c['end'], t['end']) - max(c['start'], t['start']), c, t) for c in near for t in locus['records']
                     if abs(c['period'] - t['period']) <= max(1, 0.1 * t['period'])]
            if pairs:
                _, c, t = max(pairs, key=lambda x: x[0])
                ends[key].append((abs(c['start'] - t['start']), abs(c['end'] - t['end'])))
    for zone in zones:
        print(f'\n  TRF loci {zone}, by the unit length of TRF\'s best record. Found: the detector covers at least half of the locus.')
        print(f"    {'unit':8s} {'loci':>6s} {'found':>6s} {'':>6s}  {'unit agrees':>12s}   both ends within 5 bases / 20 bases of the TRF record with that unit")
        for k in CLASSES:
            r, e = tally[(zone, k)], ends[(zone, k)]
            if r['loci']:
                print(f"    {k:8s} {r['loci']:6d} {r['found']:6d} {100 * r['found'] / r['loci']:5.1f}%  {100 * r['unit'] / max(1, r['found']):11.0f}%   "
                      f"{100 * sum(a <= 5 and b <= 5 for a, b in e) / max(1, len(e)):.0f}% / {100 * sum(a <= 20 and b <= 20 for a, b in e) / max(1, len(e)):.0f}%  of {len(e)}")
    print('\n  TRF loci elsewhere with units of 7 bases or more, by TRF score: found / loci')
    names = {50: '50-59', 60: '60-79', 80: '80-119', 120: '120-199', 200: '200-499', 500: '500 or more'}
    print('    ' + '   '.join(f"{names[b]}: {by_score[b]['found']}/{by_score[b]['loci']} ({100 * by_score[b]['found'] / max(1, by_score[b]['loci']):.0f}%)" for b in names))
    new = [c for c in calls if covered(c['start'], c['end'], theirs, their_starts) * 10 < c['end'] - c['start']]
    count = Counter((where(c['start'], c['end']), 'sharp' if c['sharp'] else 'loose') for c in new)
    print(f'\n  detector arrays with under a tenth of their bases in any TRF record: {len(new):,} of {len(calls):,} ('
          + '; '.join(f"{zone} {count[(zone, 'sharp')]} sharp and {count[(zone, 'loose')]} loose" for zone in zones) + ')')


# ------------------------------------------------------------ genes with well-known repeats

def check_genes(work):
    print('\n35 genes with well-known tandem repeats, on T2T-CHM13, each with 5,000 bases either side')
    os.makedirs(work, exist_ok=True)
    index = os.path.join(work, 'genes.json')
    if not os.path.exists(index):
        places = {}
        names = sorted(GENES)
        for i in range(0, len(names), 12):
            for report in fetch(NCBI + '%2C'.join(names[i:i + 12]) + '/taxon/9606').get('reports', []):
                gene = report['gene']
                for annotation in gene.get('annotations', []):
                    if annotation.get('assembly_accession') == 'GCF_009914755.1':       # T2T-CHM13v2.0
                        at = annotation['genomic_locations'][0]
                        number = int(at['genomic_accession_version'].split('.')[0][-2:]) - 24   # NC_060925 is chr1
                        chrom = 'chr' + {23: 'X', 24: 'Y'}.get(number, str(number))
                        places[gene['symbol']] = [chrom, int(at['genomic_range']['begin']), int(at['genomic_range']['end'])]
        with open(index, 'w') as handle:
            json.dump(places, handle, indent=1)
    places = json.load(open(index))
    fasta = os.path.join(work, 'genes.fa')
    if not os.path.exists(fasta):
        with open(fasta + '.part', 'w') as handle:
            for name in sorted(GENES):
                chrom, begin, end = places[name]
                start = max(0, begin - 1 - 5000)
                dna = fetch(UCSC + f'sequence?genome=hs1;chrom={chrom};start={start};end={end + 5000}')['dna'].upper()
                handle.write(f'>{name} {chrom}:{start + 1}-{end + 5000} @offset={start}\n')
                handle.write('\n'.join(dna[i:i + 60] for i in range(0, len(dna), 60)) + '\n')
        os.replace(fasta + '.part', fasta)
    offsets = {}
    seqs = {name: seq.upper() for name, seq in T.read_fasta(fasta, offsets)}
    calls = defaultdict(list)
    for r in arrays_for(fasta, os.path.join(work, 'genes.arrays.tsv')):
        calls[r['name']].append(r)
    print(f"    {'gene':8s} {'known unit':>10s}  {'how found':10s} detector: unit x copies, identity, bounds; where")
    right = located = 0
    for name, (length, what, unit) in sorted(GENES.items()):
        seq, offset = seqs[name], offsets[name]
        if unit:
            # where the published unit repeats best, on either strand: the detector should have an array on those bases
            best = (0, 0, 0)
            for u in (unit, unit.translate(T.COMPLEMENT)[::-1]):
                for w in range(0, len(seq), 150_000):
                    score, cols = T.wrap_align(seq[w:w + 160_000], u, T.SHARP)
                    if cols and score > best[0]:
                        t0, t1 = T.text_span(cols)
                        best = (score, w + t0, w + t1)
            score, a, b = best
            located += 1
            here = [c for c in calls[name] if int(c['end']) > a + offset and int(c['start']) - 1 < b + offset]
            ok = [c for c in here if abs(int(c['start']) - 1 - a - offset) <= 5 and abs(int(c['end']) - b - offset) <= 5
                  and int(c['period']) % length == 0 and int(c['period']) <= 2 * length]
            if score < T.MIN_SCORE:
                print(f"    {name:8s} {length:>10d}  {'by unit':10s} only {b - a} bases of it here ({(b - a) / length:.1f} copies): too short for any array to be called")
                right += not here
                continue
            c = ok[0] if ok else (here[0] if here else None)
            right += bool(ok)
            print(f"    {name:8s} {length:>10d}  {'by unit':10s} " + (f"{c['period']} x {c['copies']}, {c['identity']}%, {c['bounds']}; "
                  f"{int(c['start']) - 1 - a - offset:+d}/{int(c['end']) - b - offset:+d} from where the published unit repeats{'' if ok else '  <- NOT AS PUBLISHED'}"
                  if c else 'NOTHING where the published unit repeats') + f'  [{what}]')
        else:
            near = [c for c in calls[name] if abs(int(c['period']) - length) <= max(2, 0.12 * length)]
            c = max(near, key=lambda c: float(c['copies']) * int(c['period']), default=None)
            right += bool(c)
            print(f"    {name:8s} {length:>10d}  {'by length':10s} " + (f"{c['period']} x {c['copies']}, {c['identity']}%, {c['bounds']}; {name} {int(c['start']):,}-{int(c['end']):,}"
                  if c else 'none of that unit length') + f'  [{what}]')
    print(f'\n  as expected in {right} of {len(GENES)} genes ({located} located by their published unit, the rest by unit length alone)')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--chr21', metavar='WORK', help='also compare T2T chr21 with the TRF track; downloads go to WORK')
    ap.add_argument('--whole', action='store_true', help='with --chr21: include the short arm and centromere (slow)')
    ap.add_argument('--genes', metavar='WORK', help='also check 35 genes with well-known repeats; downloads go to WORK')
    ap.add_argument('--skip-loci', action='store_true', help='leave out the two loci in testdata/')
    args = ap.parse_args()
    if not args.skip_loci:
        check_col18a1()
        check_dip2a()
        check_long()
        check_part()
        check_tie()
    if args.genes:
        check_genes(args.genes)
    if args.chr21:
        check_chr21(args.chr21, args.whole)


if __name__ == '__main__':
    main()
