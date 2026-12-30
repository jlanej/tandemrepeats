#!/usr/bin/env python3
"""Run tandem.py on each assembly of genomes.tsv, one after another, and keep what each run printed.

  python3 scripts/samples/detect.py scripts/samples/genomes.tsv ASSEMBLIES RUNS [--only NAME ...]

ASSEMBLIES holds each assembly as NAME.fa, every record on T2T-CHM13's strand
(prepare.py puts them there). For each genome NAME this writes to RUNS:

  NAME.arrays.tsv      what tandem.py printed
  NAME.progress.log    what it said while running
  NAME.mem.tsv         the memory of its processes, every few seconds
  NAME.stats.json      seconds, exit status and peak memory

A genome whose NAME.stats.json says the run ended well is not run again, so
the script can be stopped and started. tandem.py is run in Python's isolated
mode: an assembly is a file from somewhere else.

A whole human assembly takes about 25 minutes on 10 cores and 10 to 12 GB.
Standard library only.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fetch import read  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('genomes', help='the table of genomes')
    ap.add_argument('assemblies', help='the folder that holds each assembly as NAME.fa')
    ap.add_argument('runs', help='where the runs are kept')
    ap.add_argument('--only', nargs='+', metavar='NAME')
    args = ap.parse_args()
    os.makedirs(args.runs, exist_ok=True)
    runner = os.path.join(HERE, '..', 'genome', 'run_genome.py')
    detector = os.path.join(HERE, '..', 'tandem.py')
    for g in read(args.genomes):
        name = g['name']
        if args.only and name not in args.only:
            continue
        fasta = os.path.join(args.assemblies, name + '.fa')
        out = lambda suffix: os.path.join(args.runs, name + suffix)      # noqa: E731
        if os.path.exists(out('.stats.json')) and json.load(open(out('.stats.json'))).get('exit') == 0:
            print(f'{name}: already run', flush=True)
            continue
        if not os.path.exists(fasta):
            print(f'{name}: {name}.fa is not in {args.assemblies}; left out', flush=True)
            continue
        started = time.time()
        done = subprocess.run([sys.executable, runner, out('.arrays.tsv'), out('.progress.log'), out('.mem.tsv'), out('.stats.json'), '--',
                               sys.executable, '-I', detector, '--progress', fasta])
        print(f'{name}: exit {done.returncode} after {time.time() - started:.0f} s', flush=True)
        if done.returncode:
            sys.exit(done.returncode)


if __name__ == '__main__':
    main()
