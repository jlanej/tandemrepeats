#!/usr/bin/env python3
"""Fetch the assemblies named in genomes.tsv, and check each against the length the table gives.

  python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FOLDER            # only says what it would fetch
  python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FOLDER --yes      # fetches

Each line of genomes.tsv that has an address in its column `source` and a
length in `bytes` is one file. It is written to FOLDER under the name in
`file`, by curl, which takes up a broken download where it stopped. A file
that is already there with the right length is left alone. After a download
the length is checked, and the MD5 digest too where the table has one; a
file that fails is kept under the name FILE.failed and the script stops.

Nothing is unpacked and nothing is run. Without --yes the script prints the
list and the total and fetches nothing, so that the list can be read first.

Standard library only; needs curl.
"""
import argparse
import hashlib
import os
import subprocess
import sys


def read(path):
    with open(path) as handle:
        rows = [line.rstrip('\n').split('\t') for line in handle if line.strip() and not line.startswith('#')]
    return [dict(zip(rows[0], r + [''] * (len(rows[0]) - len(r)))) for r in rows[1:]]


def md5(path):
    digest = hashlib.md5()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 22), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('genomes', help='the table of genomes')
    ap.add_argument('folder', help='where the files go')
    ap.add_argument('--only', nargs='+', metavar='NAME', help='fetch only these genomes')
    ap.add_argument('--yes', action='store_true', help='fetch; without this the list is printed and nothing is fetched')
    args = ap.parse_args()
    wanted = [g for g in read(args.genomes) if g.get('source', '').startswith('http') and g.get('bytes', '').replace(',', '').isdigit()
              and (not args.only or g['name'] in args.only)]
    todo, total = [], 0
    for g in wanted:
        size = int(g['bytes'].replace(',', ''))
        path = os.path.join(args.folder, g['file'])
        have = os.path.getsize(path) if os.path.exists(path) else None
        state = 'here already' if have == size else 'to fetch'
        print(f'{g["name"]:<14} {size:>13,} bytes  {state:<12}  {g["source"]}')
        if have != size:
            todo.append((g, size, path))
            total += size
    print(f'{len(todo)} file{"" if len(todo) == 1 else "s"} to fetch, {total:,} bytes')
    if not args.yes:
        print('Nothing was fetched: say --yes to fetch.')
        return
    os.makedirs(args.folder, exist_ok=True)
    for g, size, path in todo:
        part = path + '.part'
        done = subprocess.run(['curl', '-L', '--fail', '--retry', '8', '--retry-delay', '20', '--connect-timeout', '120', '-C', '-', '-A', 'curl',
                               '-o', part, g['source']])
        got = os.path.getsize(part) if os.path.exists(part) else 0
        if done.returncode or got != size:
            sys.exit(f'{g["name"]}: curl ended with {done.returncode} and {got:,} of {size:,} bytes are in {part}; run again to go on from there')
        if g.get('md5') and md5(part) != g['md5']:
            os.replace(part, path + '.failed')
            sys.exit(f'{g["name"]}: the MD5 digest is not the one in the table; the file is kept as {path}.failed')
        os.replace(part, path)
        print(f'{g["name"]}: fetched, {size:,} bytes' + (', digest as in the table' if g.get('md5') else ''), flush=True)


if __name__ == '__main__':
    main()
