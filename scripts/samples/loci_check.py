#!/usr/bin/env python3
"""Check the pairs loci.py made by a method that shares nothing with it: lay the surroundings of an array on the other genome.

  python3 scripts/samples/loci_check.py OUT T2T T2T.fa NAME NAME.fa[.gz] [--pairs 3000]

loci.py pairs an array of T2T-CHM13 with an array of another genome from the
order of the arrays and their units alone. Here a sample of its pairs is
tested with the sequence around the arrays, which loci.py never looks at.
For each pair the 2,000 bases before T2T's array and the 2,000 after it are
cut from T2T.fa (which needs its samtools index) and laid on the other
genome with minimap2. The pair stands if both pieces land on the partner's
record, on the strand loci.py says, with their inner ends at the two ends of
the partner array, give or take 200 bases and two units.

A piece that lands nowhere, or as well in two places (mapping quality under
20), cannot test its pair; those pairs are counted apart. A pair that does
not stand is not thereby wrong: the surroundings themselves can differ
between two genomes. The count is how far two methods agree.

Adds what was counted to OUT/loci_check.json. Needs numpy, samtools and minimap2.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

FLANK = 2000
KINDS = {2: 'the same unit', 3: 'a unit alike', 4: 'the same place, read another way'}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('out', help='the folder place_genomes.py and loci.py wrote to')
    ap.add_argument('t2t', help="the name T2T-CHM13's own arrays were given")
    ap.add_argument('t2t_fasta', help='T2T-CHM13 as a FASTA file with its samtools index')
    ap.add_argument('name', help='the other genome')
    ap.add_argument('fasta', help='the other genome as a FASTA file, plain or .gz')
    ap.add_argument('--pairs', type=int, default=3000, help='pairs tested (default 3,000)')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--seed', type=int, default=20261230)
    args = ap.parse_args()

    t = np.load(os.path.join(args.out, args.t2t + '.arrays.npz'))
    g = np.load(os.path.join(args.out, args.name + '.arrays.npz'))
    z = np.load(os.path.join(args.out, args.name + '.loci.npz'))
    t_records = [str(r) for r in t['records']]
    g_records = [str(r) for r in g['records']]
    sizes = {}
    with open(args.t2t_fasta + '.fai') as handle:
        for line in handle:
            f = line.split('\t')
            sizes[f[0]] = int(f[1])
    rng = random.Random(args.seed)
    paired = np.flatnonzero(z['partner'] >= 0).tolist()
    sample = sorted(rng.sample(paired, min(args.pairs, len(paired))))
    regions, owner = [], []
    for b in sample:
        a = int(z['partner'][b])
        chrom, s, e = t_records[t['rec'][a]], int(t['start'][a]), int(t['end'][a])
        if s - FLANK < 1 or e + FLANK > sizes[chrom]:
            continue
        regions += [f'{chrom}:{s - FLANK}-{s - 1}', f'{chrom}:{e + 1}-{e + FLANK}']
        owner.append(b)
    with tempfile.TemporaryDirectory() as tmp:
        listed = os.path.join(tmp, 'regions.txt')
        with open(listed, 'w') as handle:
            handle.write('\n'.join(regions) + '\n')
        cut = subprocess.run(['samtools', 'faidx', args.t2t_fasta, '-r', listed], capture_output=True, text=True, check=True).stdout
        pieces = os.path.join(tmp, 'pieces.fa')
        n = 0
        with open(pieces, 'w') as handle:
            for block in cut.split('>')[1:]:
                _, _, seq = block.partition('\n')
                handle.write(f'>{n // 2}_{"LR"[n % 2]}\n{seq}')
                n += 1
        assert n == len(regions), 'samtools gave back another number of pieces than was asked for'
        paf = subprocess.run(['minimap2', '-x', 'asm20', '--secondary=no', '-t', str(args.threads), args.fasta, pieces],
                             capture_output=True, text=True, check=True).stdout
    best = {}
    for line in paf.splitlines():
        f = line.split('\t')
        key = f[0]
        if key not in best or int(f[9]) > int(best[key][9]):
            best[key] = f
    tally = {k: {'pairs': 0, 'could_not_be_tested': 0, 'stand': 0, 'do_not': 0} for k in KINDS.values()}
    off = []
    for i, b in enumerate(owner):
        kind = KINDS[int(z['kind'][b])]
        tally[kind]['pairs'] += 1
        left, right = best.get(f'{i}_L'), best.get(f'{i}_R')
        if left is None or right is None or int(left[11]) < 20 or int(right[11]) < 20:
            tally[kind]['could_not_be_tested'] += 1
            continue
        turn = int(z['turn'][b]) or 1
        ends = []
        for f, inner_is_end in ((left, True), (right, False)):
            qlen, qs, qe, strand, tname, ts, te = int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])
            # where the piece's inner end (its last base for the left piece, its first for the right) falls on the other genome, 1-based
            if inner_is_end:
                at = te + (qlen - qe) if strand == '+' else ts + 1 - (qlen - qe)
            else:
                at = ts + 1 - qs if strand == '+' else te + qs
            ends.append((tname, strand, at))
        rec = g_records[g['rec'][b]]
        gs, ge, period = int(g['start'][b]), int(g['end'][b]), int(g['period'][b])
        tol = 200 + 2 * max(period, int(t['period'][z['partner'][b]]))
        want = '+' if turn > 0 else '-'
        if turn > 0:
            fits = abs(ends[0][2] - (gs - 1)) <= tol and abs(ends[1][2] - (ge + 1)) <= tol
        else:
            fits = abs(ends[0][2] - (ge + 1)) <= tol and abs(ends[1][2] - (gs - 1)) <= tol
        ok = all(e[0] == rec and e[1] == want for e in ends) and fits
        tally[kind]['stand' if ok else 'do_not'] += 1
        if not ok:
            off.append({'array': f'{rec}:{gs}-{ge}', 'kind': kind, 'left_piece': ends[0], 'right_piece': ends[1], 'turn': turn})
    out = {'pairs_drawn': len(sample), 'too_near_an_end_of_a_chromosome': len(sample) - len(owner), 'bases_either_side': FLANK, 'by_kind': tally,
           'first_that_do_not_stand': off[:20]}
    path = os.path.join(args.out, 'loci_check.json')
    old = json.load(open(path)) if os.path.exists(path) else {}
    old[args.name] = out
    with open(path, 'w') as handle:
        json.dump(old, handle, indent=1)
    for kind, c in tally.items():
        tested = c['stand'] + c['do_not']
        print(f'{args.name}: {kind}: {c["pairs"]:,} pairs, {c["could_not_be_tested"]:,} could not be tested, {c["stand"]:,} of {tested:,} stand'
              + (f' ({100 * c["stand"] / tested:.1f}%)' if tested else ''))


if __name__ == '__main__':
    main()
