#!/usr/bin/env python3
"""Fetch five UCSC tracks for a whole assembly, to set beside a map of repeats.

  python3 scripts/map/tracks.py WORK --sizes hs1.chrom.sizes.txt

The tracks, for genome hs1 (T2T-CHM13v2.0), by the names used here:

  censat   the centromere satellite annotation
  rmsk     RepeatMasker (t2tRepeatMasker), one row per aligned piece of an element
  trf      Tandem Repeats Finder (simpleRepeat)
  sedef    segmental duplications found by SEDEF (sedefSegDups): pairs of places
  genes    NCBI RefSeq curated genes (ncbiRefSeqCurated), one row per transcript

Each is asked for one chromosome at a time from the UCSC API and kept in
WORK/tracks as a small tab-separated file, so a second run asks for nothing.
Positions in those files count from 0 and end one past the last base, as
UCSC gives them. About 115 MB in all, nine tenths of it RepeatMasker.

These tracks are other readings of the genome, set beside the arrays
afterwards. Nothing that places an array on the map or sorts it into a family
reads them.
"""
import argparse
import gzip
import os
import sys
import urllib.error

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from tandem_check import UCSC, fetch  # noqa: E402

GENOME = 'hs1'
TRACKS = {'censat': 'censat', 'rmsk': 't2tRepeatMasker', 'trf': 'simpleRepeat', 'sedef': 'sedefSegDups', 'genes': 'ncbiRefSeqCurated'}
HEADERS = {
    'censat': ['start', 'end', 'name', 'kind'],
    'rmsk': ['start', 'end', 'strand', 'name', 'class', 'rep_start', 'rep_end', 'rep_left', 'diverged'],
    'trf': ['start', 'end', 'period', 'copies', 'match', 'indel', 'score', 'unit'],
    'sedef': ['start', 'end', 'chrom2', 'start2', 'end2', 'same_strand', 'match', 'match_with_gaps', 'aligned', 'satellite_bases', 'id'],
    'genes': ['start', 'end', 'strand', 'transcript', 'gene', 'coding_start', 'coding_end', 'exon_sizes', 'exon_starts'],
}


def censat_rows(items):
    for c in items:
        yield [c['chromStart'], c['chromEnd'], c['name'], c['name'].split('_')[0].split('(')[0]]


def rmsk_rows(items):
    """One row per aligned piece. UCSC joins the pieces of one element into one item and keeps each piece,
    as a line of RepeatMasker's own output, in 'description'."""
    seen = set()
    for item in items:
        for piece in item['description'].split(','):
            f = piece.split()
            if len(f) < 14:
                continue
            start, end = int(f[5]) - 1, int(f[6])
            minus = f[8] in ('C', '-')
            a, b, c = f[11], f[12], f[13]
            if minus:                         # on the other strand the three columns come as (left) end start
                rep_start, rep_end, rep_left = c, b, a
            else:
                rep_start, rep_end, rep_left = a, b, c
            key = (start, end, f[9])
            if key in seen:
                continue
            seen.add(key)
            yield [start, end, '-' if minus else '+', f[9], f[10], rep_start.strip('()'), rep_end.strip('()'),
                   rep_left.strip('()'), f[1]]


def trf_rows(items):
    for t in items:
        yield [t['chromStart'], t['chromEnd'], t['period'], t['copyNum'], t['perMatch'], t['perIndel'], t['score'], t['sequence']]


def sedef_rows(items):
    """One row per record: this place, the place it is a copy of, and how alike SEDEF found the two."""
    for d in items:
        yield [d['chromStart'], d['chromEnd'], d['chrom2'], d['Start2'], d['End2'], int(d['strand'] == d['strand2']),
               d['fracMatch'], d['fracMatchIndel'], d['alnlen'], d['satBases'], d['uniqueID']]


def gene_rows(items):
    for g in items:
        yield [g['chromStart'], g['chromEnd'], g['strand'], g['name'], g['name2'], g['thickStart'], g['thickEnd'],
               g['blockSizes'].strip(','), g['chromStarts'].strip(',')]


ROWS = {'censat': censat_rows, 'rmsk': rmsk_rows, 'trf': trf_rows, 'sedef': sedef_rows, 'genes': gene_rows}


def track_path(work, kind, chrom):
    return os.path.join(work, 'tracks', f'{kind}.{chrom}.tsv.gz')


def get(work, kind, chrom):
    """The rows of one track on one chromosome, fetched once."""
    path = track_path(work, kind, chrom)
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        track = TRACKS[kind]
        try:
            items = fetch(UCSC + f'track?genome={GENOME};track={track};chrom={chrom}')[track]
        except urllib.error.HTTPError as error:
            if error.code != 400:             # 400 is the API's answer for a sequence the track has nothing on
                raise
            items = []
        rows = sorted(ROWS[kind](items), key=lambda r: (r[0], r[1]))
        with gzip.open(path + '.part', 'wt') as handle:
            handle.write('\t'.join(HEADERS[kind]) + '\n')
            for r in rows:
                handle.write('\t'.join(map(str, r)) + '\n')
        os.replace(path + '.part', path)
    with gzip.open(path, 'rt') as handle:
        header = handle.readline().rstrip('\n').split('\t')
        return header, [line.rstrip('\n').split('\t') for line in handle]


def chromosomes(sizes):
    with open(sizes) as handle:
        return [(line.split()[0], int(line.split()[1])) for line in handle if line.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='folder the tracks are kept in, under tracks/')
    ap.add_argument('--sizes', required=True, help='the assembly\'s chrom.sizes file: one sequence name and length per line')
    ap.add_argument('--only', nargs='*', choices=sorted(TRACKS), help='fetch only these tracks')
    args = ap.parse_args()
    for chrom, _ in chromosomes(args.sizes):
        for kind in args.only or TRACKS:
            new = not os.path.exists(track_path(args.work, kind, chrom))
            _, rows = get(args.work, kind, chrom)
            print(f'{chrom:6s} {kind:6s} {len(rows):>9,} rows' + ('  fetched' if new else ''), flush=True)


if __name__ == '__main__':
    main()
