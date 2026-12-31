#!/usr/bin/env python3
"""Cut an assembly into pieces, and turn some of them over, the way a draft assembly comes.

  python3 scripts/samples/cut.py ASSEMBLY.fa.gz OUT.fa OUT.pieces.tsv

A finished assembly has one record per chromosome, each on a known strand. A
draft has contigs that end where the assembler could not go on, and each
contig is on whichever strand it happened to come out. This script makes the
second kind of file from the first, so that the same genome can be read twice
by tandem.py and whatever differs between the two readings is known not to be
biology.

Every record of --min bases or more is cut at places drawn at random, as many
as give pieces of --mean bases on average, and each piece is turned over
(written as its other strand) with a chance of --turn. OUT.pieces.tsv says
where each piece comes from, so that a place in a piece can be taken back to
its place in the record.

Standard library only. Bases are written in upper case.
"""
import argparse
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem  # noqa: E402

COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
WIDTH = 100


def pieces_of(length, mean, rng):
    """Where one record is cut: sorted (start, end) pairs, 0-based and end-exclusive, that cover it."""
    cuts = sorted(rng.sample(range(1, length), max(0, round(length / mean) - 1)))
    edges = [0] + cuts + [length]
    return list(zip(edges[:-1], edges[1:]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta', help='the assembly, plain or .gz')
    ap.add_argument('out', help='the pieces, as a FASTA file')
    ap.add_argument('table', help='where each piece comes from')
    ap.add_argument('--mean', type=int, default=3_000_000, help='bases in a piece on average (default 3,000,000)')
    ap.add_argument('--min', type=int, default=1_000_000, help='records shorter than this are left whole (default 1,000,000)')
    ap.add_argument('--turn', type=float, default=0.5, help='chance that a piece is turned over (default 0.5)')
    ap.add_argument('--seed', type=int, default=20261230)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    n = turned = 0
    with open(args.out, 'w') as out, open(args.table, 'w') as table:
        table.write('piece\trecord\tstart\tend\tstrand\n')
        for name, seq in tandem.read_fasta(args.fasta):
            seq = seq.upper()
            parts = pieces_of(len(seq), args.mean, rng) if len(seq) >= args.min else [(0, len(seq))]
            for i, (a, b) in enumerate(parts, 1):
                piece = seq[a:b]
                over = len(parts) > 1 and rng.random() < args.turn
                if over:
                    piece = piece.translate(COMPLEMENT)[::-1]
                    turned += 1
                label = f'{name}.{i:04d}'
                out.write(f'>{label}\n')
                out.write('\n'.join(piece[j:j + WIDTH] for j in range(0, len(piece), WIDTH)))
                out.write('\n')
                table.write(f'{label}\t{name}\t{a}\t{b}\t{"-" if over else "+"}\n')
                n += 1
            print(f'{name}: {len(parts):,} piece{"" if len(parts) == 1 else "s"}', file=sys.stderr, flush=True)
    print(f'{n:,} pieces, {turned:,} of them turned over', file=sys.stderr)


if __name__ == '__main__':
    main()
