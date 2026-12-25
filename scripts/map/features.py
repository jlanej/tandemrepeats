#!/usr/bin/env python3
"""Turn a table of tandem repeat arrays into what a map of them is laid out from.

  python3 scripts/map/features.py ARRAYS.tsv WORK

ARRAYS.tsv is what scripts/tandem.py prints. Two things are written to WORK.

The units. Every array's unit is read as a circle with no strand: all its
rotations on both strands are one unit, named by the alphabetically first of
them. For each distinct unit the words of 3, 4, 5 and 6 bases that it holds
are counted around the circle, a word and its reverse complement counted as
one. So the counts do not change with the base a unit starts on, with its
strand, or with whether it is written once or twice. Each count becomes the
square root of its share, which makes the distance between two units the
Hellinger distance between their make-ups, summed over the four word lengths.

The arrays. One row of numbers per array: where it is, its unit length,
copies, length, identity, bounds, how many kinds of unit spell it, and which
of the distinct units is its unit.

Needs numpy. Nothing here reads any annotation.
"""
import argparse
import json
import os
import re
import sys
import time

import numpy as np

KS = (3, 4, 5, 6)
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
CODE = np.full(256, 255, np.uint8)
for _i, _c in enumerate(b'ACGT'):
    CODE[_c] = _i


def canonical(unit):
    """The unit's name: the alphabetically first of all its rotations on both strands."""
    p = len(unit)
    best = None
    for s in (unit, unit.translate(COMPLEMENT)[::-1]):
        d = s + s
        m = min(d[i:i + p] for i in range(p))
        if best is None or m < best:
            best = m
    return best


def canonical_words(k):
    """For every word of k bases, the column of its strand-less form, and the words those columns stand for."""
    n = 4 ** k
    codes = np.arange(n)
    rc = np.zeros(n, np.int64)
    x = codes.copy()
    for _ in range(k):
        rc = rc * 4 + (3 - x % 4)
        x //= 4
    low = np.minimum(codes, rc)
    keep = np.unique(low)
    column = np.searchsorted(keep, low)
    words = [''.join('ACGT'[(c >> (2 * (k - 1 - j))) & 3] for j in range(k)) for c in keep]
    return column, words


def word_counts(units, ks=KS):
    """Rows, columns and counts of the strand-less words each unit holds around its circle, for each k."""
    kmax = max(ks)
    lengths = np.array([len(u) for u in units], np.int64)
    parts = []
    for u in units:
        p = len(u)
        parts.append(u + (u * ((kmax - 1) // p + 1))[:kmax - 1])
    cat = CODE[np.frombuffer(''.join(parts).encode(), np.uint8)].astype(np.int64)
    del parts
    seg = lengths + kmax - 1
    first = np.concatenate([[0], np.cumsum(seg)[:-1]])
    owner = np.repeat(np.arange(len(units)), lengths)
    at = np.repeat(first, lengths) + (np.arange(lengths.sum()) - np.repeat(np.cumsum(lengths) - lengths, lengths))
    out = {}
    for k in ks:
        code = np.zeros(len(at), np.int64)
        for j in range(k):
            code = code * 4 + cat[at + j]
        column, words = canonical_words(k)
        key = owner * len(words) + column[code]
        uniq, n = np.unique(key, return_counts=True)
        out[k] = (uniq // len(words), uniq % len(words), n, words)
    return lengths, out


def word_matrix(units, ks=KS):
    """One row per unit: for each k, the square roots of the shares of its words. Every k block has length 1."""
    lengths, counts = word_counts(units, ks)
    width = sum(len(counts[k][3]) for k in ks)
    x = np.zeros((len(units), width), np.float32)
    names = []
    at = 0
    for k in ks:
        rows, cols, n, words = counts[k]
        x[rows, at + cols] = np.sqrt(n / lengths[rows])
        names += words
        at += len(words)
    return x, names


def principal(x, n_pc, chunk=20000):
    """Principal components from the covariance of the columns, summed in chunks. Returns scores, shares, axes, mean."""
    n, d = x.shape
    mean = x.mean(axis=0, dtype=np.float64)
    gram = np.zeros((d, d), np.float64)
    for a in range(0, n, chunk):
        part = x[a:a + chunk]
        gram += (part.T @ part).astype(np.float64)
    cov = (gram - n * np.outer(mean, mean)) / (n - 1)
    values, vectors = np.linalg.eigh(cov)
    order = np.argsort(values)[::-1][:n_pc]
    axes = vectors[:, order].astype(np.float32)
    scores = np.empty((n, n_pc), np.float32)
    shift = (mean @ axes).astype(np.float32)
    for a in range(0, n, chunk):
        scores[a:a + chunk] = x[a:a + chunk] @ axes - shift
    return scores, values[order] / values.sum(), axes, mean.astype(np.float32)


def entropy(unit):
    """Bits per base of the unit's base make-up, 0 to 2."""
    p = len(unit)
    h = 0.0
    for c in 'ACGT':
        f = unit.count(c) / p
        if f:
            h -= f * np.log2(f)
    return h


NOTE = {
    'reach': re.compile(r'looser copies reach (\d+)-(\d+)'),
    'sub': re.compile(r'also repeats every (\d+)'),
    'sets': re.compile(r'units come in sets of (\d+)'),
    'pieces': re.compile(r'joined from (\d+) pieces'),
}


def read_arrays(path):
    with open(path) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        rows = [line.rstrip('\n').split('\t') for line in handle]
    return header, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('arrays', help='the table scripts/tandem.py printed')
    ap.add_argument('work', help='folder to write to')
    ap.add_argument('--pcs', type=int, default=100, help='principal components kept (default 100)')
    args = ap.parse_args()
    os.makedirs(args.work, exist_ok=True)
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    header, rows = read_arrays(args.arrays)
    col = {c: i for i, c in enumerate(header)}
    n = len(rows)
    say(f'{n:,} arrays read')

    # ------------------------------------------------------------ the units
    names = {}
    unit_of = np.empty(n, np.int32)
    units = []
    for i, r in enumerate(rows):
        c = r[col['consensus']]
        u = names.get(c)
        if u is None:
            name = canonical(c)
            u = names.get(name)
            if u is None:
                u = len(units)
                units.append(name)
                names[name] = u
            names[c] = u
        unit_of[i] = u
    say(f'{len(units):,} distinct units, read as circles with no strand')

    x, words = word_matrix(units)
    say(f'words counted: {x.shape[1]:,} columns')
    scores, share, axes, mean = principal(x, args.pcs)
    say(f'{args.pcs} principal components hold {100 * share.sum():.1f}% of the variance')
    scores.tofile(os.path.join(args.work, 'units.pcs.f32'))
    np.save(os.path.join(args.work, 'units.words.npy'), x)
    np.savez(os.path.join(args.work, 'units.pca.npz'), share=share, axes=axes, mean=mean, words=np.array(words))

    bp = np.array([int(r[col['bp']]) for r in rows], np.int64)
    n_arrays = np.bincount(unit_of, minlength=len(units))
    n_bp = np.bincount(unit_of, weights=bp, minlength=len(units)).astype(np.int64)
    with open(os.path.join(args.work, 'units.tsv'), 'w') as handle:
        handle.write('unit\tlength\tarrays\tbp\tgc\tentropy\tsequence\n')
        for u, s in enumerate(units):
            gc = (s.count('G') + s.count('C')) / len(s)
            handle.write(f'{u}\t{len(s)}\t{n_arrays[u]}\t{n_bp[u]}\t{gc:.4f}\t{entropy(s):.4f}\t{s}\n')

    # ------------------------------------------------------------ the arrays
    chroms = []
    chrom_of = {}
    for r in rows:
        if r[0] not in chrom_of:
            chrom_of[r[0]] = len(chroms)
            chroms.append(r[0])
    a = {
        'chrom': np.array([chrom_of[r[0]] for r in rows], np.int16),
        'start': np.array([int(r[col['start']]) for r in rows], np.int64),
        'end': np.array([int(r[col['end']]) for r in rows], np.int64),
        'bp': bp,
        'period': np.array([int(r[col['period']]) for r in rows], np.int32),
        'copies': np.array([float(r[col['copies']]) for r in rows], np.float64),
        'identity': np.array([float(r[col['identity']]) for r in rows], np.float32),
        'score': np.array([int(r[col['score']]) for r in rows], np.int64),
        'sharp': np.array([r[col['bounds']] == 'sharp' for r in rows], bool),
        'units': np.array([int(r[col['units']]) for r in rows], np.int32),
        'kinds': np.array([int(r[col['kinds']]) for r in rows], np.int32),
        'top': np.array([int(r[col['commonest_count']]) for r in rows], np.int32),
        'unit': unit_of,
    }
    lens = [r[col['unit_bp']].split('-') for r in rows]
    a['unit_min'] = np.array([int(v[0]) for v in lens], np.int32)
    a['unit_max'] = np.array([int(v[1]) for v in lens], np.int32)
    same_next = np.full(n, np.nan, np.float32)      # of neighbouring whole units, the share that are the same unit
    reach = np.zeros(n, np.int64)                   # bases the looser copies reach beyond the array
    sub = np.zeros(n, np.int32)                     # a shorter unit the array also repeats at
    sets = np.zeros(n, np.int32)                    # units come round in sets of this many
    pieces = np.zeros(n, np.int32)                  # joined from this many pieces
    further = np.zeros(n, bool)
    middle = np.zeros(n, bool)
    for i, r in enumerate(rows):
        s = r[col['spelling']].strip('.')
        if len(s) > 1:
            same_next[i] = sum(s[j] == s[j + 1] for j in range(len(s) - 1)) / (len(s) - 1)
        note = r[col['notes']]
        if note != '.':
            m = NOTE['reach'].search(note)
            if m:
                reach[i] = max(0, int(m.group(2)) - int(m.group(1)) + 1 - bp[i])
            m = NOTE['sub'].search(note)
            if m:
                sub[i] = int(m.group(1))
            m = NOTE['sets'].search(note)
            if m:
                sets[i] = int(m.group(1))
            m = NOTE['pieces'].search(note)
            if m:
                pieces[i] = int(m.group(1))
            further[i] = 'may run further' in note
            middle[i] = 'in the middle' in note
    a.update(same_next=same_next, reach=reach, sub=sub, sets=sets, pieces=pieces, further=further, middle=middle)
    np.savez(os.path.join(args.work, 'arrays.npz'), chroms=np.array(chroms), **a)
    with open(os.path.join(args.work, 'features.json'), 'w') as handle:
        json.dump({'arrays': n, 'units': len(units), 'word_lengths': list(KS), 'columns': x.shape[1], 'pcs': args.pcs,
                   'variance_in_pcs': float(share.sum()), 'variance_by_pc': [float(v) for v in share],
                   'chroms': chroms}, handle, indent=1)
    say('written')


if __name__ == '__main__':
    main()
