#!/usr/bin/env python3
"""Make each fetched assembly ready to be read: every record on T2T-CHM13's strand, in a plain FASTA file with its index.

  python3 scripts/samples/prepare.py scripts/samples/genomes.tsv FETCHED T2T.mmi ASSEMBLIES

For each genome NAME of the table whose file is in FETCHED, orient.py writes
ASSEMBLIES/NAME.fa and ASSEMBLIES/NAME.turned.tsv, and samtools indexes the
FASTA file. T2T.mmi is T2T-CHM13 as FASTA or as a minimap2 index of it
(`minimap2 -x asm5 -d T2T.mmi hs1.fa`). The stage itself is not turned: it is
given as it is, unpacked. A control whose line in the table has "as it is" in
its column `note` is unpacked and not turned either: the cut genome is there to
show what cutting and turning do.

A genome whose NAME.fa and index are already there is left alone. Standard
library only; needs minimap2 and samtools.
"""
import argparse
import gzip
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fetch import read  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('genomes', help='the table of genomes')
    ap.add_argument('fetched', help='the folder fetch.py wrote to')
    ap.add_argument('t2t', help='T2T-CHM13 as FASTA, or a minimap2 index of it')
    ap.add_argument('assemblies', help='where the prepared assemblies go')
    ap.add_argument('--only', nargs='+', metavar='NAME')
    ap.add_argument('--threads', type=int, default=8)
    args = ap.parse_args()
    os.makedirs(args.assemblies, exist_ok=True)
    for g in read(args.genomes):
        name = g['name']
        if args.only and name not in args.only:
            continue
        source = os.path.join(args.fetched, g['file'])
        out = os.path.join(args.assemblies, name + '.fa')
        if os.path.exists(out + '.fai'):
            print(f'{name}: ready', flush=True)
            continue
        if not os.path.exists(source):
            print(f'{name}: {g["file"]} is not in {args.fetched}; left out', flush=True)
            continue
        if g['role'] == 'stage' or 'as it is' in g.get('note', ''):
            if source.endswith('.gz'):
                with gzip.open(source, 'rb') as packed, open(out, 'wb') as plain:
                    shutil.copyfileobj(packed, plain, 1 << 24)
            else:
                os.symlink(os.path.abspath(source), out)
            print(f'{name}: given as it is', flush=True)
        else:
            subprocess.run([sys.executable, '-I', os.path.join(HERE, 'orient.py'), source, args.t2t, out, os.path.join(args.assemblies, name + '.turned.tsv'),
                            '--threads', str(args.threads)], check=True)
        subprocess.run(['samtools', 'faidx', out], check=True)


if __name__ == '__main__':
    main()
