#!/usr/bin/env python3
"""Look at the sequence where a genome has an array and T2T-CHM13 has none: is the repeat there in T2T-CHM13 after all?

  python3 scripts/samples/lone_check.py WORK OUT T2T T2T.fa NAME NAME.fa [--sample 3000]

loci.py leaves some arrays of a genome with no partner: they lie between two
ties, and T2T-CHM13 has no array at their place. That says what tandem.py
reported, not what the sequence holds. A repeat can be in T2T-CHM13 too, a
few copies shorter, and fall under what tandem.py reports; or it can be
missing there. This script reads the sequence itself, with no detector:

  for an array, the longest stretch of exact copies of its unit, one after
  another (any rotation of the unit, either strand), is measured in three
  places: in the array itself, in T2T-CHM13 at the place loci.py carried the
  array to (500 bases either side), and in T2T-CHM13 a million bases further
  on, where nothing says the repeat should be. The last is what chance gives.

The share of the array's own stretch that T2T-CHM13 has at the place is put
in three classes: three quarters or more (the repeat is there, about as
long), a quarter to three quarters (there, shorter), under a quarter (not
there, or hardly). The same is done for a sample of paired arrays with the
same unit, where the answer should be "there": that says what the measure is
worth.

Arrays with a unit over 100 bases or over 5,000 bases long are left out: a
long unit seldom has two exact copies. Adds what was counted to
OUT/lone_check.json.

The other way round is asked too, for a sample: where T2T-CHM13 has an
array and the genome has none at its place, does the genome's sequence hold
the repeat? The place in the genome is worked out from the paired arrays on
either side of T2T-CHM13's array.

With --all every such array of the genome is looked at, not a sample, and
OUT/NAME.lone.npz says for each array of the genome which class it is in
(`at_its_place`: 0 for an array that has a partner or could not be looked
at, 1 to 3 for the three classes), so that the page can count the arrays
whose repeat T2T-CHM13 hardly has. Needs numpy and samtools.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
WINDOW = 500
ELSEWHERE = 1_000_003
CLASSES = ('three quarters or more', 'a quarter to three quarters', 'under a quarter')


def cut(fasta, regions):
    """Sequences of many regions (record, start, end; 1-based, inclusive) from an indexed FASTA file, in the order asked."""
    if not regions:
        return []
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as handle:
        handle.write('\n'.join(f'{r}:{s}-{e}' for r, s, e in regions) + '\n')
        listed = handle.name
    try:
        out = subprocess.run(['samtools', 'faidx', fasta, '-r', listed], capture_output=True, text=True, check=True).stdout
    finally:
        os.remove(listed)
    seqs = [''.join(block.split('\n')[1:]).upper() for block in out.split('>')[1:]]
    if len(seqs) != len(regions):
        sys.exit(f'samtools gave {len(seqs)} sequences for {len(regions)} regions of {fasta}')
    return seqs


def longest_stretch(seq, unit):
    """Bases in the longest stretch of seq made of exact copies of unit one after another, in any rotation, on either strand.

    A stretch of exact copies of a unit of L bases is a stretch in which every base equals the base L before it; such
    stretches are found in one pass, and each is kept if its first L bases are the unit, turned to some rotation or strand.
    """
    size = len(unit)
    if len(seq) < 2 * size:
        return 0
    rotations = set()
    for strand in (unit, unit.translate(COMPLEMENT)[::-1]):
        rotations.update(strand[k:] + strand[:k] for k in range(size))
    b = np.frombuffer(seq.encode(), np.uint8)
    same = np.concatenate([[False], b[size:] == b[:-size], [False]])
    edges = np.flatnonzero(same[1:] != same[:-1])
    best = 0
    for first, last in zip(edges[::2].tolist(), edges[1::2].tolist()):          # seq[first:last + size] has the period
        if last - first >= size and last - first + size > best and seq[first:first + size] in rotations:
            best = last - first + size
    return best


def units_text(work, out):
    text = {}
    with open(os.path.join(work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            f = line.rstrip('\n').split('\t')
            text[int(f[0])] = f[-1]
    path = os.path.join(out, 'units.new.tsv')
    if os.path.exists(path):
        with open(path) as handle:
            handle.readline()
            for line in handle:
                f = line.rstrip('\n').split('\t')
                text[int(f[0])] = f[-1]
    return text


def other_way(args, g, z, g_records, t_records, text, rng):
    """A sample of T2T-CHM13's arrays with no array at their place in the genome: what the genome's sequence holds there."""
    t = np.load(os.path.join(args.out, args.t2t + '.arrays.npz'))
    names = [str(r) for r in t['records']]
    order = np.lexsort((t['start'], t['rec']))
    partner, kind = z['of_t2t_partner'][order], z['of_t2t_kind'][order]
    rec, start, end, bp, unit, period = (t[k][order] for k in ('rec', 'start', 'end', 'bp', 'unit', 'period'))
    sizes = {}
    with open(args.fasta + '.fai') as handle:
        for line in handle:
            f = line.split('\t')
            sizes[f[0]] = int(f[1])
    t_sizes = {}
    with open(args.t2t_fasta + '.fai') as handle:
        for line in handle:
            f = line.split('\t')
            t_sizes[f[0]] = int(f[1])
    paired = np.flatnonzero(partner >= 0)
    rows = np.flatnonzero((kind == 1) & (unit >= 0) & (period <= 100) & (bp <= 5000)).tolist()
    sample = sorted(rng.sample(rows, min(args.sample, len(rows))))
    own, here, there, kept = [], [], [], []
    for i in sample:
        # the nearest paired array of T2T-CHM13 before this one on its chromosome, and where its partner lies
        k = np.searchsorted(paired, i) - 1
        if k < 0 or rec[paired[k]] != rec[i]:
            continue
        left = int(paired[k])
        b = int(partner[left])
        turn = int(z['turn'][b]) or 1
        gap = int(start[i]) - int(end[left])
        if gap < 0 or gap > 200_000:
            continue
        record = g_records[g['rec'][b]]
        first = int(g['end'][b]) + gap if turn > 0 else int(g['start'][b]) - gap - int(bp[i])
        lo, hi = first - WINDOW, first + int(bp[i]) + WINDOW
        far = lo + ELSEWHERE if hi + ELSEWHERE <= sizes[record] else lo - ELSEWHERE
        if lo < 1 or hi > sizes[record] or far < 1:
            continue
        kept.append(i)
        own.append((names[rec[i]], int(start[i]), int(end[i])))
        here.append((record, lo, hi))
        there.append((record, far, far + hi - lo))
    seq_own, seq_here, seq_there = cut(args.t2t_fasta, own), cut(args.fasta, here), cut(args.fasta, there)
    tally = {'arrays_of_t2t_with_no_array_at_their_place': int((kind == 1).sum()), 'looked_at': 0, 'no_two_exact_copies_in_the_array_itself': 0,
             'at_its_place': dict.fromkeys(CLASSES, 0), 'a_million_bases_on': dict.fromkeys(CLASSES, 0)}
    for i, a, h, e in zip(kept, seq_own, seq_here, seq_there):
        u = text[int(unit[i])]
        mine = longest_stretch(a, u)
        if not mine:
            tally['no_two_exact_copies_in_the_array_itself'] += 1
            continue
        tally['looked_at'] += 1
        for where, seq in (('at_its_place', h), ('a_million_bases_on', e)):
            share = longest_stretch(seq, u) / mine
            tally[where][CLASSES[0] if share >= 0.75 else CLASSES[1] if share >= 0.25 else CLASSES[2]] += 1
    n = max(1, tally['looked_at'])
    print(f'{args.name}: the other way, arrays of T2T-CHM13 with none at their place: {tally["looked_at"]:,} looked at. The genome has of the array\'s own stretch, at its place: '
          + '; '.join(f'{c} in {tally["at_its_place"][c]:,} ({100 * tally["at_its_place"][c] / n:.1f}%)' for c in CLASSES)
          + '. A million bases on: ' + '; '.join(f'{c} in {tally["a_million_bases_on"][c]:,} ({100 * tally["a_million_bases_on"][c] / n:.1f}%)' for c in CLASSES), file=sys.stderr)
    return tally


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='the folder place_genomes.py and loci.py wrote to')
    ap.add_argument('t2t', help="the name T2T-CHM13's own arrays were given")
    ap.add_argument('t2t_fasta', help='T2T-CHM13 as a FASTA file with its samtools index')
    ap.add_argument('name', help='the other genome')
    ap.add_argument('fasta', help='the other genome as a FASTA file with its samtools index')
    ap.add_argument('--sample', type=int, default=3000, help='arrays of each kind looked at (default 3,000)')
    ap.add_argument('--all', action='store_true', help='look at every array with no partner, and write OUT/NAME.lone.npz')
    ap.add_argument('--seed', type=int, default=20261230)
    args = ap.parse_args()

    g = np.load(os.path.join(args.out, args.name + '.arrays.npz'))
    z = np.load(os.path.join(args.out, args.name + '.loci.npz'))
    g_records = [str(r) for r in g['records']]
    t_records = [str(r) for r in z['t2t_records']]
    sizes = {}
    with open(args.t2t_fasta + '.fai') as handle:
        for line in handle:
            f = line.split('\t')
            sizes[f[0]] = int(f[1])
    text = units_text(args.work, args.out)
    rng = random.Random(args.seed)
    usable = (g['unit'] >= 0) & (g['period'] <= 100) & (g['bp'] <= 5000) & (z['t2t_rec'] >= 0) & (z['t2t_pos'] >= 0)
    kinds = {'between two ties, T2T-CHM13 has no array there': np.flatnonzero(usable & (z['kind'] == 1)).tolist(),
             'paired with an array of the same unit': np.flatnonzero(usable & (z['kind'] == 2)).tolist()}
    summary = {'window_either_side': WINDOW, 'elsewhere_is_this_many_bases_on': ELSEWHERE, 'kinds': {}}
    lone = z['kind'] == 1
    summary['arrays_with_no_partner_between_ties'] = int(lone.sum())
    summary['of_those_too_long_to_look_at'] = int((lone & ~usable).sum())
    at_its_place = np.zeros(len(g['unit']), np.int8)
    for number, (kind, rows) in enumerate(kinds.items()):
        whole = args.all and number == 0
        sample = rows if whole else sorted(rng.sample(rows, min(args.sample, len(rows))))
        own, here, there, kept = [], [], [], []
        for b in sample:
            chrom, mid, half = t_records[z['t2t_rec'][b]], int(z['t2t_pos'][b]), int(g['bp'][b]) // 2 + WINDOW
            lo, hi = mid - half, mid + half
            far = lo + ELSEWHERE if hi + ELSEWHERE <= sizes[chrom] else lo - ELSEWHERE
            if lo < 1 or hi > sizes[chrom] or far < 1:
                continue
            kept.append(b)
            own.append((g_records[g['rec'][b]], int(g['start'][b]), int(g['end'][b])))
            here.append((chrom, lo, hi))
            there.append((chrom, far, far + hi - lo))
        seq_own, seq_here, seq_there = cut(args.fasta, own), cut(args.t2t_fasta, here), cut(args.t2t_fasta, there)
        tally = {'arrays_of_this_kind': len(rows), 'looked_at': 0, 'no_two_exact_copies_in_the_array_itself': 0,
                 'at_its_place': dict.fromkeys(CLASSES, 0), 'a_million_bases_on': dict.fromkeys(CLASSES, 0)}
        for b, a, h, t in zip(kept, seq_own, seq_here, seq_there):
            unit = text[int(g['unit'][b])]
            mine = longest_stretch(a, unit)
            if not mine:
                tally['no_two_exact_copies_in_the_array_itself'] += 1
                continue
            tally['looked_at'] += 1
            for where, seq in (('at_its_place', h), ('a_million_bases_on', t)):
                share = longest_stretch(seq, unit) / mine
                which = 0 if share >= 0.75 else 1 if share >= 0.25 else 2
                tally[where][CLASSES[which]] += 1
                if whole and where == 'at_its_place':
                    at_its_place[b] = which + 1
        summary['kinds'][kind] = tally
        n = max(1, tally['looked_at'])
        print(f'{args.name}: {kind}: {tally["looked_at"]:,} arrays looked at. T2T-CHM13 has of the array\'s own stretch of exact copies, at its place: '
              + '; '.join(f'{c} in {tally["at_its_place"][c]:,} ({100 * tally["at_its_place"][c] / n:.1f}%)' for c in CLASSES)
              + '. A million bases on: ' + '; '.join(f'{c} in {tally["a_million_bases_on"][c]:,} ({100 * tally["a_million_bases_on"][c] / n:.1f}%)' for c in CLASSES),
              file=sys.stderr)
    summary['the_other_way'] = other_way(args, g, z, g_records, t_records, text, rng)
    if args.all:
        np.savez(os.path.join(args.out, args.name + '.lone.npz'), at_its_place=at_its_place)
    path = os.path.join(args.out, 'lone_check.json')
    old = json.load(open(path)) if os.path.exists(path) else {}
    old[args.name] = summary
    with open(path, 'w') as handle:
        json.dump(old, handle, indent=1)


if __name__ == '__main__':
    main()
