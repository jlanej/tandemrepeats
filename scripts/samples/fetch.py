#!/usr/bin/env python3
"""Fetch the assemblies named in genomes.tsv, and check each against the length the table gives.

  python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FOLDER            # only says what it would fetch
  python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FOLDER --yes      # fetches

Each line of genomes.tsv that has an address in its column `source` and a
length in `bytes` is one file. It is written to FOLDER under the name in
`file`, by curl, which takes up a broken download where it stopped, as often
as the server ends its answer early. A file that is already there with the
right length is left alone. After a download
the length is checked, and the digest too where the table has one in its
column `md5`; a file that fails is kept under the name FILE.failed and the
script stops. A digest that ends in -N is the one Amazon S3 gives for a file
that was sent to it in N parts: the MD5 of the parts' MD5 digests. With
--pieces N a file is asked for as ranges of 8 MiB, N at a time, which helps
with an archive that answers slowly and ends its answers early; the length
and the digest are checked as for any other file.

Nothing is unpacked and nothing is run. Without --yes the script prints the
list and the total and fetches nothing, so that the list can be read first.

Standard library only; needs curl.
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor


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


def in_parts(path, parts):
    """The digest Amazon S3 gives a file that was sent in `parts` parts: the MD5 of the parts' MD5 digests, then -parts.
    The size of a part is not told, so the usual sizes are tried and the one that gives that many parts is used."""
    size = os.path.getsize(path)
    for mib in (8, 16, 5, 10, 15, 32, 64, 100, 128, 256, 512):
        part = mib << 20
        if -(-size // part) == parts:
            digests = b''
            with open(path, 'rb') as handle:
                for block in iter(lambda: handle.read(part), b''):
                    digests += hashlib.md5(block).digest()
            return f'{hashlib.md5(digests).hexdigest()}-{parts}'
    return None


def in_pieces(url, part, size, pieces, patience, piece=8 << 20):
    """Fetch what `part` still lacks as ranges of `piece` bytes, `pieces` of them at a time, and add them to it in order.
    For an archive that answers slowly and ends its answers early: a new connection is asked for one short range only,
    and one that brings under 20,000 bytes a second for half a minute is dropped and asked again."""
    have = os.path.getsize(part) if os.path.exists(part) else 0
    spans = [(a, min(a + piece, size) - 1) for a in range(have, size, piece)]
    names = [f'{part}.{a:012d}' for a, _ in spans]
    done = [0]

    def one(k):
        first, last = spans[k]
        want, idle = last - first + 1, 0
        while idle < patience:
            got = os.path.getsize(names[k]) if os.path.exists(names[k]) else 0
            if got == want:
                done[0] += 1
                if done[0] % 20 == 0:
                    print(f'  {done[0]:,} of {len(spans):,} pieces', flush=True)
                return True
            now = names[k] + '.now'
            subprocess.run(['curl', '-sS', '-L', '--fail', '--connect-timeout', '60', '--speed-limit', '20000', '--speed-time', '30', '-A', 'curl',
                            '-r', f'{first + got}-{last}', '-o', now, url], stderr=subprocess.DEVNULL)
            more = os.path.getsize(now) if os.path.exists(now) else 0
            if more > want - got:                   # the server sent more than the range asked for: it does not do ranges
                os.remove(now)
                return False
            if more:
                with open(names[k], 'ab') as out, open(now, 'rb') as new:
                    shutil.copyfileobj(new, out)
            if os.path.exists(now):
                os.remove(now)
            idle = 0 if more else idle + 1
            if not more:
                time.sleep(10)
        return False

    with ThreadPoolExecutor(pieces) as pool:
        fine = list(pool.map(one, range(len(spans))))
    if not all(fine):
        return
    with open(part, 'ab') as out:
        for name in names:
            with open(name, 'rb') as piece_file:
                shutil.copyfileobj(piece_file, out)
            os.remove(name)


def digest_of(path, wanted):
    """The file's digest, in the form the table gives it."""
    if '-' in wanted:
        return in_parts(path, int(wanted.rsplit('-', 1)[1]))
    return md5(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('genomes', help='the table of genomes')
    ap.add_argument('folder', help='where the files go')
    ap.add_argument('--only', nargs='+', metavar='NAME', help='fetch only these genomes')
    ap.add_argument('--yes', action='store_true', help='fetch; without this the list is printed and nothing is fetched')
    ap.add_argument('--patience', type=int, default=6, help='give a file up after this many tries in a row that brought no byte (default 6)')
    ap.add_argument('--pieces', type=int, default=1, help='for a slow archive that takes requests for a range: fetch the file as ranges of 8 MiB, this many at a time (default 1: in one go)')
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
        got, idle = (os.path.getsize(part) if os.path.exists(part) else 0), 0
        if args.pieces > 1:
            in_pieces(g['source'], part, size, args.pieces, args.patience)
            got = os.path.getsize(part) if os.path.exists(part) else 0
        while got < size and idle < args.patience and args.pieces == 1:
            # a server may end an answer early: curl is started again and goes on from the bytes that are there
            done = subprocess.run(['curl', '-L', '--fail', '--retry', '8', '--retry-delay', '20', '--connect-timeout', '120', '-C', '-', '-A', 'curl',
                                   '-o', part, g['source']])
            now = os.path.getsize(part) if os.path.exists(part) else 0
            idle = 0 if now > got else idle + 1
            got = now
            if got < size:
                print(f'{g["name"]}: the answer ended at {got:,} of {size:,} bytes (curl said {done.returncode}); going on from there', flush=True)
                time.sleep(15)
        if got != size:
            sys.exit(f'{g["name"]}: {got:,} of {size:,} bytes are in {part}; run again to go on from there')
        if g.get('md5') and digest_of(part, g['md5']) != g['md5']:
            os.replace(part, path + '.failed')
            sys.exit(f'{g["name"]}: the digest is not the one in the table; the file is kept as {path}.failed')
        os.replace(part, path)
        print(f'{g["name"]}: fetched, {size:,} bytes' + (', digest as in the table' if g.get('md5') else ', no digest to check'), flush=True)


if __name__ == '__main__':
    main()
