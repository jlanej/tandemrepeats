#!/usr/bin/env python3
"""What the command line answers, written down so that the page's own placing and searching can be set beside it.

  python3 scripts/map/place_check.py WORK FETCHED docs/check.json
  # then open the page with  #check=check.json  after its address, save what it offers as WORK/place_check.json,
  # remove docs/check.json and run page.py again: the page and the write-up then say what was counted

The page places a unit by the same steps as place.py (placing.js beside it),
in another language and with its own arithmetic, and it runs tandem.py by a
Python built for the browser, with no compiled part. This script writes

  put back    what place.py answers for units of the map taken out one at a time and placed as if new
              (2,000 unless --put-back says otherwise): every one of them goes through the whole search
  reads       and for the distinct units of the arrays that tandem.py finds in the real reads place_demo.py
              fetched: most are units of the map, the rest go through the search; each is also read backwards
  sequences   what tandem.py prints on the command line for the demonstration pieces, for the two loci in
              testdata/, for about 5,000, 20,000 and 100,000 bases of the reads, for 20,000 bases that are
              one satellite from end to end, and for 200,000 bases of one alpha satellite array, which is as
              much as the page takes
  pairs       how alike two units are by alike.py, each way round, for made-up units, made-up units with a few
              bases changed, gained or lost, and units of the map taken two at a time; and the name of a unit
              as a circle with no strand

and the page, asked with #check=FILE, places the same units, searches the
same sequences and measures the same pairs. It counts how often its answer,
its family and its number are place.py's, whether its arrays are the command
line's line for line, how long the search took there, and whether its measure
of two units gives alike.py's numbers.

Needs numpy and a C compiler, and in FETCHED what place_demo.py fetched and wrote.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import place  # noqa: E402
from features import canonical  # noqa: E402


HERE = os.path.dirname(os.path.abspath(__file__))
TANDEM = os.path.join(HERE, '..', 'tandem.py')
LOCI = os.path.join(HERE, '..', '..', 'testdata')
ALPHA = (11_000_000, 11_200_000)       # a stretch of chr21 of T2T-CHM13 inside its alpha satellite array, 0-based: as long as the page takes


def records(path):
    """The records of a FASTA file as (header, sequence): the header whole, so that an @offset= tag stays with its record."""
    out, name, parts = [], None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    out.append((name, ''.join(parts)))
                name, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
    if name is not None:
        out.append((name, ''.join(parts)))
    return out


def first(some, bases):
    """Records from the start of a file up to a number of bases, the last of them cut."""
    out, left = [], bases
    for name, seq in some:
        if left <= 0:
            break
        out.append((name, seq[:left]))
        left -= len(out[-1][1])
    return out


def table(text):
    """What tandem.py prints on the command line for FASTA text: its lines after the first, each as its columns."""
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'new.fa')
        with open(path, 'w') as handle:
            handle.write(text)
        done = subprocess.run([sys.executable, TANDEM, path], capture_output=True, text=True, check=True)
    return [line.split('\t') for line in done.stdout.splitlines()[1:]]


def sequences(fetched, say):
    """The sequences tandem.py is run on in the page, each with what the command line prints for it."""
    from place_demo import MOUSE
    reads = records(os.path.join(fetched, 'reads.fa'))
    mouse = records(os.path.join(fetched, '{}.{}_{}_{}.fa'.format(MOUSE[0], MOUSE[1], MOUSE[2] + 1, MOUSE[3])))
    some = [('the demonstration pieces', records(os.path.join(fetched, 'demo.fa'))),
            ('the CTTT repeat in DIP2A, 21 assemblies', records(os.path.join(LOCI, 'chr21_44892893-44893004', 'locus.fa'))),
            ('the same with 1,000 bases on each side', records(os.path.join(LOCI, 'chr21_44892893-44893004', 'flank1kb.fa'))),
            ('the 36-base repeat in COL18A1, 22 assemblies', records(os.path.join(LOCI, 'chr21_43867138-43869465', 'region.fa')))]
    some += [(f'about {bases:,} bases of the reads', first(reads, bases)) for bases in (5_000, 20_000, 100_000)]
    some.append(('one satellite from end to end, 20,000 bases of mouse chr9', first(mouse, 20_000)))
    name, seq = records(os.path.join(fetched, 'CHM13.chr21.fa'))[0]              # as much as the page takes, of one alpha satellite array
    lo, hi = ALPHA
    some.append((f'at the limit: {hi - lo:,} bases of one alpha satellite array of chr21', [(f'{name.split()[0]}:{lo + 1}-{hi} @offset={lo}', seq[lo:hi])]))
    out = []
    for name, recs in some:
        text = ''.join(f'>{header}\n{seq}\n' for header, seq in recs)
        out.append({'name': name, 'bases': sum(len(seq) for _, seq in recs), 'fasta': text, 'rows': table(text)})
        say(f'{name}: {out[-1]["bases"]:,} bases in {len(recs)} records, {len(out[-1]["rows"]):,} arrays')
    return out


def pairs(units, seed=5):
    """Pairs of units with how alike they are by alike.py, each way round, and units with their names as circles."""
    import alike
    rng = random.Random(seed)
    some = [('AATGG', 'CCATTCCATTC'), ('AAAATTTAGC', 'AAAAATTGCT'), ('ACGT', 'ACGTT'), ('AC', 'AG'), ('A', 'C')]
    for _ in range(80):                                   # made-up units, and the same with a few bases changed, gained or lost
        a = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 90)))
        b = list(a)
        for _ in range(rng.randint(0, 6)):
            at, kind = rng.randrange(len(b) + 1), rng.randrange(3)
            if kind == 0:
                b[min(at, len(b) - 1)] = rng.choice('ACGT')
            elif kind == 1:
                b.insert(at, rng.choice('ACGT'))
            elif len(b) > 1:
                del b[min(at, len(b) - 1)]
        some.append((a, ''.join(b)))
    while len(some) < 165:                                # units of the map, two at a time
        a, b = rng.choice(units), rng.choice(units)
        if len(a) <= 400 and len(b) <= 400:
            some.append((a, b))
    turned = [a[k:] + a[:k] for a, _ in some[5:85] for k in [rng.randrange(len(a))]] + ['CAGCAGCAG', 'TTAGGG', 'GGTTAG', 'A', 'TTTT', 'ACGTACGA']
    halves = [(2 * m + 1) / (2 * n) for n in range(2, 201) for m in range(n // 2, n)]            # likeness numbers that end in a half: where rounding can go either way
    halves = sorted({x for x in halves if abs(x * 1000 - int(x * 1000) - 0.5) < 1e-6})
    return {'alike': [[a, b, alike.share(a, b), alike.share(b, a)] for a, b in some], 'names': [[u, canonical(u)] for u in turned],
            'rounded': [[x, round(x, 3)] for x in halves]}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('fetched', help='the folder place_demo.py fetched into: its reads.fa is used')
    ap.add_argument('out', help='the file to write, inside the site so that the page can fetch it')
    ap.add_argument('--put-back', type=int, default=2000, help='units of the map taken out and placed again (default 2000)')
    ap.add_argument('--parts', default='put_back,reads,sequences,pairs', help='which of the four parts to write (default: all of them)')
    args = ap.parse_args()
    parts = set(args.parts.split(','))
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    m = place.Map(args.work, say)
    keep = ('how', 'alike', 'family', 'links', 'links_family')

    out = {'units_on_the_map': len(m.units), 'linked': m.linked}

    if 'put_back' in parts:
        sample = random.Random(20261225).sample(range(len(m.units)), args.put_back)
        placed = m.place([m.units[u] for u in sample], exclude=sample)
        out['put_back'] = [dict({k: r[k] for k in keep}, unit=m.units[u], skip=u, ref=r['unit']) for u, r in zip(sample, placed)]
        say(f'{len(out["put_back"]):,} units put back')

    if 'reads' in parts:
        rows, _ = place.detect(os.path.join(args.fetched, 'reads.fa'))
        units = sorted({canonical(r['consensus']) for r in rows if not set(r['consensus']) - set('ACGT')})
        placed = m.place(units)
        turned = [canonical(u[::-1]) for u in units]
        back = m.place(turned)
        out['reads'] = []
        for u, r, t, b in zip(units, placed, turned, back):
            out['reads'].append(dict({k: r[k] for k in keep}, unit=u, ref=r['unit'],
                                     backwards=['again', 1.0, r['family']] if t == u else [b['how'], b['alike'], b['family']]))
        say(f'{len(units):,} distinct units of the reads placed, {sum(1 for r in out["reads"] if r["how"] != "same"):,} of them not units of the map')

    if 'sequences' in parts:
        out['sequences'] = sequences(args.fetched, say)

    if 'pairs' in parts:
        out['pairs'] = pairs(m.units)
        say(f'{len(out["pairs"]["alike"])} pairs measured, {len(out["pairs"]["names"])} units named')

    with open(args.out, 'w') as handle:
        json.dump(out, handle, separators=(',', ':'))
    say(f'written: {os.path.getsize(args.out) / 1e6:.1f} MB')
    if m.pool is not None:
        m.pool.close()


if __name__ == '__main__':
    main()
