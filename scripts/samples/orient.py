#!/usr/bin/env python3
"""Turn each record of an assembly onto the strand T2T-CHM13 has it on, before tandem.py reads it.

  python3 scripts/samples/orient.py ASSEMBLY.fa.gz T2T.fa OUT.fa OUT.turned.tsv

tandem.py does not read the two strands of a sequence alike: of the arrays of
T2T-CHM13, 97 in 100 come back as the very same array when a piece is read
again on the same strand, and 84 in 100 when it is read on the other
(floor.py measures this). A contig of an assembly is on whichever strand it
came out, so two genomes are compared fairly only if both are read on the
same strand.

For each record of 20,000 bases or more, three stretches of it (or all of
it, if it is short) are laid on T2T-CHM13 with minimap2. If more of their
bases land on the other strand than on the same one, the record is written
as its other strand. Nothing else about the record changes: it keeps its
name, and OUT.turned.tsv says which records were turned and where on
T2T-CHM13 their stretches landed. A record none of whose stretches lands in
one place (a contig that is satellite from end to end) goes by where they
land at all; one whose stretches land nowhere is left as it is.

T2T.fa may be a minimap2 index made with `minimap2 -x asm5 -d T2T.mmi T2T.fa`,
which saves making it again for each assembly. OUT.fa is plain, with lines of
100 bases, so that samtools can index it. Standard library only; needs minimap2.
"""
import argparse
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem  # noqa: E402

COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
WIDTH = 100


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('assembly', help='the assembly, plain or .gz')
    ap.add_argument('t2t', help='T2T-CHM13 as FASTA, or a minimap2 index of it')
    ap.add_argument('out', help='the assembly with every record on the strand of T2T-CHM13')
    ap.add_argument('table', help='what was found for each record')
    ap.add_argument('--stretch', type=int, default=200_000, help='bases in one stretch that is laid on T2T-CHM13 (default 200,000)')
    ap.add_argument('--least', type=int, default=20_000, help='records shorter than this are left as they are (default 20,000)')
    ap.add_argument('--threads', type=int, default=8)
    args = ap.parse_args()

    lengths = []
    with tempfile.TemporaryDirectory() as tmp:
        pieces = os.path.join(tmp, 'stretches.fa')
        with open(pieces, 'w') as handle:
            for k, (name, seq) in enumerate(tandem.read_fasta(args.assembly)):
                n = len(seq)
                lengths.append((name, n))
                if n < args.least:
                    continue
                if n <= 3 * args.stretch:
                    spans = [(0, n)]
                else:
                    spans = [(max(0, round(n * f) - args.stretch // 2), round(n * f) + args.stretch // 2) for f in (0.25, 0.5, 0.75)]
                for a, b in spans:
                    handle.write(f'>{k}_{a}\n{seq[a:b]}\n')
        print(f'{len(lengths):,} records read; laying their stretches on T2T-CHM13', file=sys.stderr, flush=True)
        paf = subprocess.run(['minimap2', '-x', 'asm5', '--secondary=no', '-t', str(args.threads), args.t2t, pieces],
                             capture_output=True, text=True, check=True).stdout
    found, weak = {}, {}                          # record -> {(chromosome, strand): bases}; weak: from stretches that land in several places as well
    for line in paf.splitlines():
        f = line.split('\t')
        k = int(f[0].split('_')[0])
        tally = (found if int(f[11]) >= 20 else weak).setdefault(k, {})
        tally[(f[5], f[4])] = tally.get((f[5], f[4]), 0) + int(f[10])
    sure = set(found)
    for k, tally in weak.items():                 # a record with no stretch that lands in one place goes by those that land in several
        found.setdefault(k, tally)
    turn = {}
    with open(args.table, 'w') as table:
        table.write('record\tlength\tturned\tchromosome\tbases_same_strand\tbases_other_strand\tlanded\n')
        for k, (name, n) in enumerate(lengths):
            tally = found.get(k, {})
            same = sum(v for (c, s), v in tally.items() if s == '+')
            other = sum(v for (c, s), v in tally.items() if s == '-')
            by_chrom = {}
            for (c, s), v in tally.items():
                by_chrom[c] = by_chrom.get(c, 0) + v
            chrom = max(by_chrom, key=by_chrom.get) if by_chrom else '.'
            turn[k] = other > same
            landed = 'in one place' if k in sure else 'in several places' if k in found else 'nowhere'
            table.write(f'{name}\t{n}\t{"yes" if turn[k] else "no"}\t{chrom}\t{same}\t{other}\t{landed}\n')
    with open(args.out, 'w') as out:
        for k, (name, seq) in enumerate(tandem.read_fasta(args.assembly)):
            seq = seq.upper()
            if turn.get(k):
                seq = seq.translate(COMPLEMENT)[::-1]
            out.write(f'>{name}\n')
            out.write('\n'.join(seq[j:j + WIDTH] for j in range(0, len(seq), WIDTH)))
            out.write('\n')
    turned = sum(turn.values())
    print(f'{turned:,} of {len(lengths):,} records turned; {sum(1 for k in range(len(lengths)) if k not in found):,} landed nowhere and were left as they are',
          file=sys.stderr)


if __name__ == '__main__':
    main()
