#!/usr/bin/env python3
"""Find tandem repeat arrays in DNA, with imperfect units allowed.

For each array this reports where it starts and ends, its unit (the consensus
and the commonest exact unit), how many units it has, and the units that spell
it out, one symbol per unit.

How it works, in three steps:

  1. Seeds. For every offset d, mark the positions where the sequence matches
     itself d bases further on for K bases in a row. These marks are the short
     diagonals that lie beside the main diagonal of a self dot plot and make a
     tandem repeat look like a filled square. A run of marks at least about as
     long as d means two or more adjacent copies, d bases apart.
  2. Units. A first unit is cut from the sequence at each seed, and the
     sequence is aligned to that unit written end to end (wraparound
     alignment) under a forgiving score. Each column of the unit then takes
     its commonest base, and this repeats until the unit stops changing. The
     bounds are then set by a second alignment under the stricter score that
     TRF uses, when the array survives it ("sharp"). An array too loose for
     that keeps the forgiving bounds and is marked "loose".
  3. Spelling. The alignment cuts the array into units. Of all the places the
     cut could fall in the unit, the one kept avoids stretches whose length
     varies and then needs the fewest different units to spell the array.

An array too long to align whole takes its unit from a block in its middle and
its ends from its seed. Two arrays of one family that touch are then made one
where a window on the join reads as one array, so that a repeat of megabases
is one array and not several end to end.

Where two arrays are two readings of the same bases, one is kept. A reading
of only a part of an array can win that way, so when the seeds are used up
every array that gave way is looked at again: if most of it is then in no
array it is put back, and the shorter reading stands beside it.

Coordinates in the output are 1-based and inclusive.
Python 3.10 or later, standard library only. The alignment loop is also in
tandem_core.c, beside this file, which is compiled with the system's C
compiler on first use and is about 80 times faster; with no compiler the
Python below runs instead and gives the same arrays. Input of more than about
a megabase is spread over all cores.

  python3 scripts/tandem.py sequence.fa > arrays.tsv
  python3 scripts/tandem.py --units sequence.fa      # also list each array's units
  python3 scripts/tandem.py --min-score 30 seq.fa    # repeats from 15 bases up (the default, 50, is TRF's floor)
  python3 scripts/tandem.py --progress genome.fa.gz  # a whole assembly, with progress on standard error
"""
import argparse
import ctypes
import gzip
import hashlib
import heapq
import os
import re
import subprocess
import sys
import tempfile
import time
from array import array
from bisect import bisect_right
from collections import Counter, deque
from itertools import accumulate
from math import ceil, floor

K = 8                    # seed: bases in a row that must match at an offset
MAX_PERIOD = 2000        # longest unit looked for
LOOSE = (2, -3, -5)      # match, mismatch, base inserted or lost: builds the unit
SHARP = (2, -7, -7)      # TRF's own default: sets the bounds
MIN_SCORE = 50           # 25 matched bases, the floor TRF uses
MIN_EXCESS = 30          # score beyond one copy, which always matches itself
MIN_COPIES = 1.9
MIN_DENSITY = 0.15       # share of a seed run that lies in exact K-base matches
MIN_UNITS = 0.3          # exact matches a seed must hold, in units: two copies under about 78% alike fall short
CELLS = 8_000_000        # most alignment cells spent on one pass over one array
CHALLENGES = 4           # other readings of an array that are aligned before its unit is taken as settled
SET_GAIN = 1.2           # a unit made of several shorter units must explain this much more per base to be preferred
WINDOW = 400_000         # long sequences are seeded in windows of this many bases
HARD_SPAN = 1_000_000    # an unbroken stretch of repeats longer than this is settled in tiles of half this size
JOIN_GAP = 300           # two arrays of one family this close, or two units apart if that is more, may be one array
SYMBOLS = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'
COMPLEMENT = str.maketrans('ACGT', 'TGCA')


# ---------------------------------------------------------------- compiled core

_CORE = False            # False: not looked for yet. None: not to be had.
_CORE_WHY = ''
_BUFFERS = [0, None, None, None]
_RAW = [None, b'']


def _cache_dirs():
    if os.environ.get('TANDEM_CACHE'):
        yield os.environ['TANDEM_CACHE']
    yield os.path.join(os.environ.get('XDG_CACHE_HOME') or os.path.join(os.path.expanduser('~'), '.cache'), 'tandemrepeats')
    yield os.path.join(tempfile.gettempdir(), f'tandemrepeats-{os.getuid() if hasattr(os, "getuid") else "user"}')


def core():
    """The inner loops compiled from tandem_core.c, or None if they cannot be built here.

    The library is built once, with the system's C compiler, and kept in a
    cache folder under a name that changes when the source does. Set
    TANDEM_PURE=1 to run without it.
    """
    global _CORE, _CORE_WHY
    if _CORE is not False:
        return _CORE
    _CORE = None
    if os.environ.get('TANDEM_PURE'):
        _CORE_WHY = 'TANDEM_PURE is set'
        return None
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tandem_core.c')
    try:
        code = open(src, 'rb').read()
    except OSError:
        _CORE_WHY = 'tandem_core.c is not beside tandem.py'
        return None
    cc = os.environ.get('CC', 'cc')
    flags = ['-O3', '-shared', '-fPIC']
    tag = hashlib.sha1(code + ' '.join([cc] + flags + [sys.platform, os.uname().machine if hasattr(os, 'uname') else '']).encode()).hexdigest()[:16]
    for folder in _cache_dirs():
        lib = os.path.join(folder, f'tandem_core-{tag}.so')
        try:
            if not os.path.exists(lib):
                os.makedirs(folder, mode=0o700, exist_ok=True)
                tmp = f'{lib}.{os.getpid()}.tmp'
                done = subprocess.run([cc, *flags, '-o', tmp, src], capture_output=True, text=True)
                if done.returncode:
                    _CORE_WHY = f'{cc} failed: {done.stderr.strip().splitlines()[-1] if done.stderr.strip() else "no message"}'
                    return None
                os.replace(tmp, lib)
            dll = ctypes.CDLL(lib)
        except FileNotFoundError:
            _CORE_WHY = f'no C compiler ({cc})'
            return None
        except OSError as e:
            _CORE_WHY = f'{type(e).__name__}: {e}'
            continue
        dll.wrap_align.restype = ctypes.c_long
        dll.wrap_align.argtypes = [ctypes.c_char_p, ctypes.c_long, ctypes.c_char_p, ctypes.c_long, ctypes.c_int, ctypes.c_int,
                                   ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                                   ctypes.c_long, ctypes.POINTER(ctypes.c_int)]
        dll.longest_exact.restype = ctypes.c_long
        dll.longest_exact.argtypes = [ctypes.c_char_p, ctypes.c_long, ctypes.c_long, ctypes.c_long, ctypes.c_long]
        _CORE, _CORE_WHY = dll, ''
        return dll
    return None


def _raw(seq):
    """seq as bytes, kept for as long as the same string is asked for."""
    if _RAW[0] is not seq:
        _RAW[0], _RAW[1] = seq, seq.encode('ascii', 'replace')
    return _RAW[1]


# ---------------------------------------------------------------- bit masks

_TABLES = []
for _b in b'ACGT':
    _t = bytearray(b'0' * 256)
    _t[_b] = _t[_b + 32] = 49
    _TABLES.append(bytes(_t))
_NONZERO = re.compile(rb'[^\x00]')


def base_masks(seq):
    """Four integers, one per base, with bit i set where seq[i] is that base."""
    rev = seq.encode('ascii')[::-1]
    return [int(rev.translate(t), 2) if rev else 0 for t in _TABLES]


def _or_up(x, w):
    """Every set bit i also sets bits i+1 .. i+w-1."""
    t = 1
    while t * 2 <= w:
        x |= x << t
        t *= 2
    if t < w:
        x |= x << (w - t)
    return x


def _and_down(x, w):
    """Bit i stays set only if bits i .. i+w-1 are all set."""
    t = 1
    while t * 2 <= w:
        x &= x >> t
        t *= 2
    if t < w:
        x &= x >> (w - t)
    return x


def bit_positions(v):
    """Positions of the set bits of v, ascending."""
    data = v.to_bytes((v.bit_length() + 7) // 8, 'little')
    out = []
    for m in _NONZERO.finditer(data):
        i = m.start()
        byte = data[i]
        base = i << 3
        while byte:
            low = byte & -byte
            out.append(base + low.bit_length() - 1)
            byte ^= low
    return out


def bit_runs(v):
    """Inclusive (first, last) of every run of set bits in v."""
    if not v:
        return []
    return list(zip(bit_positions(v & ~(v << 1)), bit_positions(v & ~(v >> 1))))


def gap_bridged(d):
    """Longest break between exact matches at offset d that still counts as one run."""
    return min(300, max(24, 2 * d))


def lag_cover(masks, d, k=K):
    """Bit i set where base i lies in a stretch of k or more bases that match d further on."""
    eq = 0
    for m in masks:
        eq |= m & (m >> d)
    r = _and_down(eq, k)
    return _or_up(r, k) if r else 0


def band(d):
    """How many offsets on either side of d are pooled with it.

    A copy that has gained or lost a base or two matches its neighbour at a
    slightly different offset. Pooled, the two halves make one run.
    """
    return 0 if d < 8 else min(8, d // 20 + 1)


def seeds(seq, k=K, max_period=MAX_PERIOD, min_len=None, lags=None):
    """Seed runs as (matched bases, offset d, first, last).

    Bases first..last match some offset near d further on, with breaks
    bridged; d is the offset in the pool that matches most of them. With lags
    given, only those offsets, each with its pool, are looked at.
    """
    n = len(seq)
    if min_len is None:
        min_len = MIN_SCORE // 2             # the fewest matched bases that can reach the score floor
    masks = base_masks(seq)
    top = min(max_period, n - k)
    covers = {}

    def cover(d):
        if d not in covers:
            covers[d] = lag_cover(masks, d, k) if 1 <= d <= top else 0
        return covers[d]

    out = set()
    centres = lags
    if centres is None:
        centres, d = [], 1
        while d <= top:
            centres.append(d)
            d += band(d) + 1
    for d in centres:
        w = band(d)
        for old in [x for x in covers if x < d - w - 1]:
            del covers[old]
        c = 0
        for x in range(d - w, d + w + 1):
            c |= cover(x)
        if not c:
            continue
        g = gap_bridged(d)
        x = _and_down(_or_up(c, g + 1), g + 1)
        # two copies give d matching positions at most, and mismatches near either end shorten the run
        need = max(k, min_len - d, ceil((MIN_COPIES - 1) * (d - w)) - 3 * k, ceil(0.5 * d))
        for a, b in bit_runs(_and_down(x, need)):
            b += need - 1
            span = b - a + 1
            window = (1 << span) - 1
            cov = ((c >> a) & window).bit_count()
            if cov < MIN_DENSITY * span or cov < MIN_UNITS * d:
                continue
            best = max(range(max(1, d - w), d + w + 1), key=lambda x: (((cover(x) >> a) & window).bit_count(), -abs(x - d)))
            out.add((cov, best, a, b))
    return sorted(out)


def _seed_window(job):
    seq, offset, k, max_period = job
    return [(cov, d, a + offset, b + offset) for cov, d, a, b in seeds(seq, k, max_period)]


def seeds_windowed(seq, k=K, max_period=MAX_PERIOD, pool=None):
    """Seeds for a sequence of any length: found window by window, then joined across window edges."""
    n = len(seq)
    over = 2 * max_period + 400
    if n <= WINDOW + over:
        return seeds(seq, k, max_period)
    jobs = ((seq[w:w + WINDOW + over], w, k, max_period) for w in range(0, n, WINDOW))
    parts = pool.imap_unordered(_seed_window, jobs) if pool else map(_seed_window, jobs)
    by_lag = {}
    for part in parts:
        for cov, d, a, b in part:
            by_lag.setdefault(d, []).append((a, b, cov))
    out = []
    for d, runs in by_lag.items():
        runs.sort()
        a0, b0, cov0, span0 = runs[0][0], runs[0][1], runs[0][2], runs[0][1] - runs[0][0] + 1
        for a, b, cov in runs[1:]:
            if a <= b0 + 1:
                b0 = max(b0, b)
                cov0 += cov
                span0 += b - a + 1
            else:
                out.append((round(cov0 / span0 * (b0 - a0 + 1)), d, a0, b0))
                a0, b0, cov0, span0 = a, b, cov, b - a + 1
        out.append((round(cov0 / span0 * (b0 - a0 + 1)), d, a0, b0))
    return out


# ---------------------------------------------------------------- alignment

def wrap_align(text, pat, scoring, anchor_end=False):
    """Best local alignment of text to pat written end to end.

    Returns (score, columns). A column is (i, j, op): text base i against unit
    base j ('M'), text base i extra after unit base j ('I'), or unit base j
    with no text base ('D'). With anchor_end the alignment must end on the
    last base of text.
    """
    dll = core()
    n, m = len(text), len(pat)
    if dll is None or not n or not m:
        return wrap_align_py(text, pat, scoring, anchor_end)
    match, mismatch, g = scoring
    cap = n + n * match // max(1, -g) + m + 16
    score = ctypes.c_int()
    while True:
        if _BUFFERS[0] < cap:
            _BUFFERS[:] = [cap, (ctypes.c_int32 * cap)(), (ctypes.c_int32 * cap)(), ctypes.create_string_buffer(cap)]
        _, ii, jj, ops = _BUFFERS
        count = dll.wrap_align(text.encode('ascii', 'replace'), n, pat.encode('ascii', 'replace'), m, match, mismatch, g,
                               int(anchor_end), ii, jj, ops, _BUFFERS[0], ctypes.byref(score))
        if count != -2:
            break
        cap = 2 * _BUFFERS[0]
    if count == -1:
        return wrap_align_py(text, pat, scoring, anchor_end)      # no memory for the whole table at once
    if count < 0:
        raise AssertionError('traceback lost its way')
    if not count:
        return 0, []
    return score.value, list(zip(ii[:count], jj[:count], ops.raw[:count].decode('ascii')))


def wrap_align_py(text, pat, scoring, anchor_end=False):
    """wrap_align in plain Python: the reference for the compiled one, and what runs without it."""
    match, mismatch, g = scoring
    n, m = len(text), len(pat)
    hit = {c: [match if p == c else mismatch for p in pat] for c in 'ACGT'}
    miss = [mismatch] * m
    floor_ = -g
    compact = n * m > 1_000_000

    def step(h, c):
        return c if c > h + g else h + g

    prev = [0] * m
    rows = [array('i', prev) if compact else prev]
    best, bi = 0, -1
    for i, ch in enumerate(text):
        s = hit.get(ch, miss)
        cur = [max(0, x + y, v + g) for x, y, v in zip(prev[-1:] + prev[:-1], s, prev)]
        top = max(cur)
        if top > floor_:
            # a unit base may be skipped, and the skip can run round the end of the unit
            j0 = cur.index(top)
            if j0:
                acc = list(accumulate(cur[j0:] + cur[:j0], step))
                cur = acc[m - j0:] + acc[:m - j0]
            else:
                cur = list(accumulate(cur, step))
        if top > best:
            best, bi = top, i
        rows.append(array('i', cur) if compact else cur)
        prev = cur
    if anchor_end:
        bi = n - 1
        best = max(rows[n]) if n else 0
    if best <= 0:
        return 0, []
    i, j = bi, rows[bi + 1].index(best)
    cols = []
    while True:
        h = rows[i + 1][j]
        if h == 0:
            break
        jp = j - 1 if j else m - 1
        if h == rows[i][jp] + hit.get(text[i], miss)[j]:
            cols.append((i, j, 'M'))
            i -= 1
            j = jp
        elif h == rows[i][j] + g:
            cols.append((i, j, 'I'))
            i -= 1
        elif h == rows[i + 1][jp] + g:
            cols.append((-1, j, 'D'))
            j = jp
        else:
            raise AssertionError('traceback lost its way')
    cols.reverse()
    return best, cols


def text_span(cols):
    """Text bases an alignment runs over, as (first, one past last)."""
    first = next(i for i, j, op in cols if op != 'D')
    last = next(i for i, j, op in reversed(cols) if op != 'D')
    return first, last + 1


def consensus(text, pat, cols):
    """The unit with every column set to what most copies have there."""
    m = len(pat)
    bases = [Counter() for _ in range(m)]
    gone = [0] * m
    seen = [0] * m
    extra = [[] for _ in range(m)]
    t = 0
    for i, j, op in cols:
        if op == 'I':
            e = extra[j]
            if t == len(e):
                e.append(Counter())
            e[t][text[i]] += 1
            t += 1
            continue
        t = 0
        seen[j] += 1
        if op == 'M':
            bases[j][text[i]] += 1
        else:
            gone[j] += 1
    out = []
    for j in range(m):
        if not seen[j]:
            out.append(pat[j])
            continue
        if gone[j] * 2 <= seen[j]:
            c = bases[j]
            top = max(c.values())
            out.append(pat[j] if c[pat[j]] == top else max(c, key=c.get))
        for e in extra[j]:
            if sum(e.values()) * 2 <= seen[j]:
                break
            out.append(max(e, key=e.get))
    return ''.join(out) or pat


def settle(text, pat, scoring, rounds=8, first=None):
    """Align, take the consensus, and repeat until the unit stops changing. first is the first alignment, if already made."""
    tried = set()
    score, cols = first or wrap_align(text, pat, scoring)
    for _ in range(rounds):
        if not cols:
            break
        new = consensus(text, pat, cols)
        if new == pat or new in tried:
            break
        tried.add(pat)
        pat = new
        score, cols = wrap_align(text, pat, scoring)
    return pat, score, cols


def longest_exact(seq, lo, hi, d):
    """Start of the longest stretch in lo..hi that matches itself d further on exactly."""
    dll = core()
    if dll is not None:
        return dll.longest_exact(_raw(seq), len(seq), lo, hi, d)
    return longest_exact_py(seq, lo, hi, d)


def longest_exact_py(seq, lo, hi, d):
    best = run = 0
    at = lo
    for i in range(lo, min(hi, len(seq) - d)):
        if seq[i] == seq[i + d]:
            run += 1
            if run > best:
                best, at = run, i - run + 1
        else:
            run = 0
    return at


def soft_cuts(unit, loose_at):
    """Places in the unit where a cut would split a short repeat whose length varies between copies.

    loose_at[j] says bases are often inserted before unit base j or base j is
    often lost. Gaps are written at the left end of a short repeat, so a cut
    further into that repeat would leave part of it in each of two units.
    """
    m = len(unit)
    soft = [False] * m
    for size in range(1, min(6, m // 2) + 1):
        same = [unit[x] == unit[x - size] for x in range(m)]
        if all(same):
            continue
        x = same.index(False)
        run = 0
        for step in range(1, m + 1):
            y = (x + step) % m
            if same[y]:
                run += 1
                continue
            if run >= size:
                first, length = y - run - size, run + size          # the short repeat, as unit bases
                if any(loose_at[(first + i) % m] for i in range(length + 1)):
                    for i in range(1, length):
                        soft[(first + i) % m] = True
            run = 0
    return soft


def spell(text, cols, pat):
    """Cut the aligned text into units.

    The cut falls at one place in the unit: the one that makes the unit read
    alphabetically first, so the same unit is always cut the same way,
    skipping places inside a short repeat whose length varies. Bases inserted
    exactly at a cut go to the unit that follows.
    """
    m = len(pat)
    nxt = [0] * len(cols)
    t0, t1 = text_span(cols)
    t = t1
    seen = [0] * m
    gone = [0] * m
    added = [0] * m
    cuts = [[] for _ in range(m)]
    for c in range(len(cols) - 1, -1, -1):
        if cols[c][2] != 'D':
            t = cols[c][0]
        nxt[c] = t
    extra = None
    for c, (i, j, op) in enumerate(cols):
        if op == 'I':
            if extra is None:
                extra = i
                added[j] += 1
            continue
        seen[j] += 1
        gone[j] += op == 'D'
        cuts[j].append(nxt[c] if extra is None else extra)
        extra = None
    loose_at = [(added[j - 1] + gone[j]) * 10 >= max(seen[j], seen[j - 1], 1) for j in range(m)]
    soft = soft_cuts(pat, loose_at)
    last = cols[-1][1]
    r = min((r for r in range(m) if cuts[r]), key=lambda r: (soft[r], pat[r:] + pat[:r]))
    cu = cuts[r]
    whole = [text[a:b] for a, b in zip(cu, cu[1:]) if b > a]
    head = text[t0:cu[0]]
    tail = text[cu[-1]:t1]
    if last == (r - 1) % m and tail:
        whole.append(tail)
        tail = ''
    return {'unit': pat[r:] + pat[:r], 'head': head, 'units': whole, 'tail': tail, 'kinds': Counter(whole)}


def describe(text, cols, pat, score, offset):
    """An array as a dict, from its final alignment. offset places text in the whole sequence."""
    m = len(pat)
    t0, t1 = text_span(cols)
    same = sum(1 for i, j, op in cols if op == 'M' and text[i] == pat[j])
    walked = sum(1 for c in cols if c[2] != 'I')
    sp = spell(text, cols, pat)
    lens = [len(u) for u in sp['units']] or [m]
    match, mismatch, indel = LOOSE
    total = sum((match if text[i] == pat[j] else mismatch) if op == 'M' else indel for i, j, op in cols)
    return {'start': offset + t0, 'end': offset + t1, 'period': m, 'score': score, 'copies': walked / m,
            'identity': same / len(cols), 'lens': (min(lens), max(lens)), 'flags': [], 'sub': [],
            'gain': (total - match * m) / (t1 - t0), **sp}


def primitive(unit):
    """The shortest string that unit is whole copies of: ACAC is AC twice."""
    n = len(unit)
    for d in range(1, n // 2 + 1):
        if n % d == 0 and unit[:d] * (n // d) == unit:
            return unit[:d]
    return unit


def settled(text, cols, pat, score, offset, scoring):
    """An array as a dict, from its alignment, with a unit that is not a shorter unit written several times.

    A seed at offset 4 in a run of ACACAC builds the unit ACAC. The array is
    the same, but its unit is AC, and it is aligned once more to say so.
    """
    for _ in range(3):
        root = primitive(pat)
        if len(root) < len(pat):
            pat = root
            score, cols = wrap_align(text, pat, scoring)
            if not cols:
                return None
        call = real_unit(describe(text, cols, pat, score, offset), text, offset, scoring)
        if primitive(call['unit']) == call['unit']:
            break
        pat = call['unit']
    return call


def real_unit(call, text, offset, scoring):
    """Swap a consensus that never occurs for the commonest unit that does, if that fits about as well."""
    kinds = call['kinds']
    if not kinds:
        return call
    top, count = max(kinds.items(), key=lambda kv: kv[1])
    if top == call['unit'] or count < max(2, 0.1 * len(call['units'])):
        return call
    score, cols = wrap_align(text, top, scoring)
    if not cols or score < 0.98 * call['score']:
        return call
    return describe(text, cols, top, score, offset)


def refine(seq, lo, hi, d, left=0, right=None, want='sharp'):
    """Turn a seed (bases lo..hi-1, offset d) into an array, looking no further than left..right.

    The unit is always built under the forgiving score. A 'sharp' array then
    takes its bounds from the strict score; a 'loose' one keeps the forgiving
    bounds.
    """
    right = len(seq) if right is None else right
    x = longest_exact(seq, lo, hi, d)
    pat = seq[x:x + d]
    if len(pat) < d or 'N' in pat:
        return None
    pad = max(40, d)
    w0, w1 = max(left, lo - pad), min(right, hi + pad)
    short = False
    first = wrap_align(seq[w0:w1], pat, LOOSE)
    if sum(1 for c in first[1] if c[2] != 'I') < 1.5 * d:
        return None                          # not even a copy and a half of the seed's own unit: no array here
    while True:
        text = seq[w0:w1]
        pat, score, cols = settle(text, pat, LOOSE, first=first)
        first = None
        if not cols:
            return None
        t0, t1 = text_span(cols)
        grow_left = t0 < len(pat) and w0 > left
        grow_right = t1 > len(text) - len(pat) and w1 < right
        if not (grow_left or grow_right):
            break
        pad *= 2
        if (w1 - w0 + 2 * pad) * len(pat) > CELLS:
            short = True
            break
        if grow_left:
            w0 = max(left, w0 - pad)
        if grow_right:
            w1 = min(right, w1 + pad)
    zone = (w0 + t0, w0 + t1)
    scoring = LOOSE
    if want == 'sharp':
        scoring = SHARP
        pat, score, cols = settle(text, pat, SHARP, rounds=3)
        if not cols:
            return None
    call = settled(text, cols, pat, score, w0, scoring)
    if call is None:
        return None
    call.update(sharp=want == 'sharp', zone=zone, seed=d)
    if short:
        call['flags'].append('may run further')
    return call


def end_bound(seq, at, pat, scoring, limit, side):
    """Where an array too long to align whole ends: aligned outward from a block just inside it.

    Returns the place, and whether the array was still running there when the cells allowed for one pass ran out.
    """
    m = len(pat)
    block = max(3 * m, 2000)
    pad = max(2 * m, 200)
    while True:
        if side == 'left':
            w0, w1 = max(limit, at - pad), min(len(seq), at + block)
            text, unit = seq[w0:w1], pat
        else:
            w0, w1 = max(0, at - block), min(limit, at + pad)
            text, unit = seq[w0:w1][::-1], pat[::-1]
        score, cols = wrap_align(text, unit, scoring, anchor_end=True)
        if not cols:
            return at, False
        t0 = text_span(cols)[0]
        room = w0 > limit if side == 'left' else w1 < limit
        if t0 < m and room and (w1 - w0 + pad) * m <= CELLS:
            pad *= 2
            continue
        return (w0 + t0 if side == 'left' else w1 - t0), t0 < m and room


def refine_long(seq, lo, hi, d, left=0, right=None, want='sharp'):
    """As refine, for a seed too long to align whole: the unit comes from a block in the middle."""
    right = len(seq) if right is None else right
    size = min(hi - lo, max(3 * d, 4000))
    b0 = max(lo, (lo + hi - size) // 2)
    block = seq[b0:b0 + size]
    x = longest_exact(block, 0, len(block), d)
    pat = block[x:x + d]
    if len(pat) < d or 'N' in pat:
        return None
    pat, score, cols = settle(block, pat, LOOSE)
    if not cols:
        return None
    scoring = LOOSE
    if want == 'sharp':
        scoring = SHARP
        pat, score, cols = settle(block, pat, SHARP, rounds=3)
        if not cols:
            return None
    call = settled(block, cols, pat, score, b0, scoring)
    if call is None:
        return None
    pat = call['unit']
    start, more_left = end_bound(seq, lo, pat, scoring, left, 'left')
    end, more_right = end_bound(seq, hi, pat, scoring, right, 'right')
    m = len(pat)
    # the block's score per base stands for the whole array; the one copy that always matches itself is spread over all of it
    sampled = call['end'] - call['start']
    per_base = call['gain'] + LOOSE[0] * m / sampled
    call.update(start=start, end=end, copies=(end - start) / m, sharp=want == 'sharp', zone=(start, end), seed=d,
                score=round(call['score'] * (end - start) / max(1, sampled)), gain=per_base - LOOSE[0] * m / max(m, end - start))
    call['flags'].append(f'long: unit and units from {size:,} bases in the middle')
    if more_left or more_right:
        call['flags'].append('may run further')      # stitch() joins it to what follows, if that is the same array
    return call


# ---------------------------------------------------------------- calling

def related(d, call):
    """How offset d relates to an array: 'same' unit, a 'multiple' of it, a 'divisor' of it, or None."""
    lo, hi = call['lens']
    slack = max(2.0, 0.05 * d)
    if lo - slack <= d <= hi + slack:
        return 'same'
    if d > hi:
        return 'multiple' if ceil((d - slack) / hi) <= floor((d + slack) / lo) else None
    m = call['period']
    q = round(m / d)
    return 'divisor' if q >= 2 and abs(m - q * d) <= max(1.0, 0.05 * m) else None


def tried(d, call):
    """Whether offset d is the array's unit, or the offset its unit was first built at.

    A seed at offset 10 in a run of AATGG builds AATGGAATGG, which is written
    down as AATGG. The next seed at 10 over the same bases would do the same.
    """
    return related(d, call) == 'same' or abs(d - call['seed']) <= max(2.0, 0.05 * d)


def accept(call):
    return (call['score'] >= MIN_SCORE and call['score'] - 2 * call['period'] >= MIN_EXCESS
            and call['copies'] >= MIN_COPIES)


def contest(call, c, spare_longer=False):
    """Which of two arrays is kept, by the rules of rivals(): (the winner, whether the two have the same unit, how the units relate).

    The winner is None when the two are not rivals and both stand.
    """
    size = call['end'] - call['start']
    over = min(call['end'], c['end']) - max(call['start'], c['start'])
    other = c['end'] - c['start']
    if over < 0.6 * min(size, other):
        return None, False, None
    small, big = (call, c) if size <= other else (c, call)
    if (small['period'] < big['period'] and small['end'] - small['start'] <= 2 * big['period']
            and 2 * (small['end'] - small['start']) <= big['end'] - big['start']):
        return None, False, None             # a small repeat within one or two units of a much longer array
    kin = related(call['period'], c) or related(c['period'], call)
    same = kin == 'same' or related(c['period'], call) == 'same'
    if same:
        # the same array found again: the first stands, unless this one reaches a tenth further.
        # A loose reading never displaces a sharp one.
        winner = call if size > 1.1 * other and (call['sharp'] or not c['sharp']) else c
    elif kin:
        short, long_ = (call, c) if call['period'] <= c['period'] else (c, call)
        winner = short if short['gain'] * SET_GAIN >= long_['gain'] else long_
    else:
        winner = call if call['gain'] > c['gain'] else c
    if spare_longer and winner is small and not same and 2 * over <= big['end'] - big['start']:
        return None, False, None
    return winner, same, kin


def rivals(call, calls, spare_longer=False):
    """Whether a new array stands beside those already found, and which of them it replaces.

    Two arrays that mostly overlap are two readings of the same sequence,
    unless the shorter one fits inside one or two units of the other, which is
    a small repeat within a larger unit. Of two readings the one whose unit
    explains more per base is kept. If their units are multiples of one
    another the shorter unit is kept, unless the longer explains a fifth more:
    that is a set of units repeating far better than the units themselves.

    With spare_longer, an array is never displaced by one that shares half of
    it or less: the shorter is then a repeat within the longer and stands
    beside it. That is for arrays already settled. A seed still being settled
    is judged by the plain rules, because a better reading often arrives in
    pieces that take a poorer one apart between them, and find_arrays looks
    again at what gave way once every seed has had its turn (look_again).
    """
    beaten = []
    for c in calls:
        winner, _, kin = contest(call, c, spare_longer)
        if winner is None:
            continue
        if winner is c:
            if kin == 'divisor' or related(call['period'], c) == 'divisor':
                c['sub'].append((call['score'], call['period']))
            return False, []
        beaten.append(c)
    return True, beaten


def fences(lo, hi, calls, n, every):
    """How far an alignment for a seed at lo..hi may reach: to the arrays on either side of it.

    An array that lies inside the seed, or holds it, is no fence. Unless
    every is set, neither is an array under half the seed's length: a short
    repeat at the edge of a long array belongs inside it.
    """
    left, right = 0, n
    for c in calls:
        inside = min(hi, c['end']) - max(lo, c['start'])
        size = c['end'] - c['start']
        if inside >= 0.6 * (hi - lo) or inside >= 0.6 * size or (not every and size < 0.5 * (hi - lo)):
            continue
        if c['start'] + c['end'] < lo + hi:
            left = max(left, c['end'])
        else:
            right = min(right, c['start'])
    return left, right


def explained(seq, lo, hi, d, density, calls, k=K):
    """Whether a seed lies in an array that already accounts for it, so aligning it would change nothing.

    A seed inside an array competes with that array's own unit over the same
    bases. It is only worth aligning if its offset finds clearly more exact
    matches there than the unit's own offsets do.
    """
    for c in calls:
        if min(hi, c['end']) - max(lo, c['start']) < 0.6 * (hi - lo):
            continue
        if tried(d, c):
            return True                      # the array's own unit again
        if 4 * d <= c['period'] and hi - lo <= 2 * c['period']:
            continue                         # a much shorter repeat inside one or two units: worth a look
        if c['gain'] >= 1.5 or c.get('challenged', 0) >= CHALLENGES or c.get('weighed', 0) >= 3 * CHALLENGES:
            return True                      # another offset across an array that is well fitted, or has stood enough
        c['weighed'] = c.get('weighed', 0) + 1
        mid = (max(lo, c['start']) + min(hi, c['end'])) // 2          # on a long array, a sample is enough
        w0, w1 = max(lo, mid - 10_000), min(hi, mid + 10_000)
        masks = base_masks(seq[w0:w1])
        room = max(1, w1 - w0 - d)
        own = max(lag_cover(masks, x, k).bit_count() for x in range(c['lens'][0], c['lens'][1] + 1)) / room
        here = density if w1 - w0 == hi - lo else lag_cover(masks, d, k).bit_count() / room
        if here < (1.25 if d > c['period'] else 0.8) * own:
            return True                      # the array's own unit matches these bases as well or better
    return False


def merged(spans):
    """The same bases as spans cover, as sorted stretches that do not touch: two lists, their starts and their ends."""
    starts, ends = [], []
    for s, e in sorted(spans):
        if ends and s <= ends[-1]:
            ends[-1] = max(ends[-1], e)
        else:
            starts.append(s)
            ends.append(e)
    return starts, ends


def unread(lo, hi, starts, ends):
    """The stretches of lo..hi that lie in none of the merged stretches."""
    out, at = [], lo
    i = bisect_right(ends, lo)
    while i < len(starts) and starts[i] < hi:
        if starts[i] > at:
            out.append((at, starts[i]))
        at = ends[i]
        i += 1
    if at < hi:
        out.append((at, hi))
    return out


# The sixth part of a seed on the heap says what the seed is. Of two seeds alike in the five parts before it the
# lower goes first. FIRST is 0, so the part is true for what is left of an array and false for a first seed.
FIRST = 0                # a seed from the first look at the sequence: read as the round wants
LEFT_OF_SHARP = 1        # what is left of a sharp array: read as sharp. Sharp arrays are settled first, so it goes before LEFT
LEFT = 2                 # anything else that is left of an array: read as the round wants


def look_again(seq, calls, gone, k=K, max_period=MAX_PERIOD):
    """See that nothing which was settled is left unread. Returns seeds for what still is.

    By the rules of rivals() a reading of part of an array can win against the
    whole of it, and an array can be turned away by one that lies inside it.
    Often that is right: the better reading arrives in pieces, and between
    them they cover what the poorer one covered. When they do not, a stretch
    that was read as an array is left in none. So when every seed has had its
    turn, each array that gave way to another unit (gone, in the order they
    went) is looked at again. If most of it is in no array, it is put back
    whole, and what lies inside it stands beside it. If it once stood and the
    arrays that stand hold half of it or more, the stretches of it that are in
    no array are seeded again at its own offset, as what a seed covers beyond
    its array is.
    """
    if not gone:
        return []
    starts, ends = merged((c['start'], c['end']) for c in calls)
    again = []
    for x, stood in gone:
        lo, hi = x['start'], x['end']
        bare = unread(lo, hi, starts, ends)
        if 2 * sum(b - a for a, b in bare) > hi - lo:
            x['back'] = True
            calls.append(x)
            starts, ends = merged(list(zip(starts, ends)) + [(lo, hi)])
        elif stood:
            again.extend((x0, x1, x['seed'], x['sharp']) for x0, x1 in bare)
    out = []
    for x0, x1, d, sharp in again:
        for y0, y1 in unread(x0, x1, starts, ends):         # an array put back since may hold it now
            if y1 - y0 >= max(25, d + k):
                for cov, dd, a, b in seeds(seq[y0:y1], k, max_period, lags=[d]):
                    out.append((-cov / dd, dd, cov, a + y0, b + y0, LEFT_OF_SHARP if sharp else LEFT))
    return out


def find_arrays(seq, k=K, max_period=MAX_PERIOD, cands=None):
    """All tandem arrays in seq, as a list of dicts sorted by start (0-based, end exclusive).

    Seeds are taken in order of how many units' worth of exact matches they
    hold, so an array's own unit comes before its multiples and a long array
    before the slighter ones beside it. Sharp arrays are settled first. Seeds
    that yield none are then tried again for loose arrays in what is left.
    A seed is aligned with only the longer arrays beside it as fences. If the
    result collides with an array already found, it is aligned once more with
    every neighbour as a fence. When the seeds of a round are used up, what
    gave way in it is looked at again, so that no stretch which was read as an
    array is left in none (look_again).
    """
    seq = seq.upper()
    n = len(seq)
    if cands is None:
        cands = seeds_windowed(seq, k, max_period)
    queue = [(-cov / d, d, cov, a, b, FIRST) for cov, d, a, b in cands]
    calls = []
    for want in ('sharp', 'loose'):
        heap, queue = queue, []
        heapq.heapify(heap)
        budget = 20 * len(heap) + 1000
        spent = []      # what alignments in this round came to, kept or not: no need to repeat them
        gone = []       # (array, whether it once stood): what rivals() turned away or displaced in this round
        while True:
            while heap and budget:
                budget -= 1
                item = heapq.heappop(heap)
                _, d, cov, a, b, leftover = item
                lo, hi = a, b + d + 1
                if explained(seq, lo, hi, d, cov / (b - a + 1), calls, k):
                    continue
                # what is left of a sharp array is read as sharp in either round; if that yields none, loose in the second
                reading = 'sharp' if leftover == LEFT_OF_SHARP else want
                later = item[:5] + (LEFT if leftover else FIRST,)
                if any(min(hi, x['end']) - max(lo, x['start']) >= 0.6 * (hi - lo) and tried(d, x) for x in spent):
                    if want == 'sharp':
                        queue.append(later)
                    continue
                done = False
                for every in ((True,) if leftover or want == 'loose' else (False, True)):
                    left, right = fences(lo, hi, calls, n, every)
                    lo2, hi2 = max(lo, left), min(hi, right)
                    if hi2 - lo2 < d + k or right - left < MIN_COPIES * d:
                        break                    # the room between the fences cannot hold two copies
                    long = (hi2 - lo2 + 4 * d) * d > CELLS
                    call = (refine_long if long else refine)(seq, lo2, hi2, d, left, right, reading)
                    for c in calls:
                        if min(hi, c['end']) - max(lo, c['start']) >= 0.6 * (hi - lo):
                            c['challenged'] = c.get('challenged', 0) + 1
                    if call:
                        spent.append(call)
                    if not call or not accept(call):
                        break
                    call['matched'] = cov
                    keep, beaten = rivals(call, calls)
                    if not keep:
                        by = next((r for r in (contest(call, c) for c in calls) if r[0] is not None and r[0] is not call), None)
                        if by and not by[1]:
                            gone.append((call, False))       # turned away by an array with another unit
                    if keep and not every:
                        for c in calls:
                            over = min(call['end'], c['end']) - max(call['start'], c['start'])
                            if 0 < over < 0.6 * min(call['end'] - call['start'], c['end'] - c['start']):
                                keep = False
                                break
                    if not keep:
                        if not every:
                            tight = fences(lo, hi, calls, n, True)
                            if tight[0] <= call['start'] and call['end'] <= tight[1]:
                                break            # every neighbour as a fence would change nothing
                        continue
                    gone.extend((x, True) for x in beaten if not contest(call, x)[1])
                    calls = [c for c in calls if not any(c is x for x in beaten)]
                    calls.append(call)
                    done = True
                    # what the seed covered beyond the array may be another array at the same offset
                    for x0, x1 in ((lo2, call['start']), (call['end'], hi2)):
                        if x1 - x0 >= max(25, d + k):
                            for cov2, dd, aa, bb in seeds(seq[x0:x1], k, max_period, lags=[d]):
                                heapq.heappush(heap, (-cov2 / dd, dd, cov2, aa + x0, bb + x0, LEFT))
                    break
                if not done and want == 'sharp':
                    queue.append(later)
            # every seed has had its turn: put back, or seed again, what gave way and is now in no array
            heap = look_again(seq, calls, gone, k, max_period)
            gone, spent = [], []
            if not heap or not budget:
                break
            heapq.heapify(heap)
    # an array made longer by a join may now be a second reading of what another array covers
    return weed(stitch(seq, calls))


def _cluster(job):
    seq, offset, cands, k, max_period, cut_left, cut_right = job
    calls = find_arrays(seq, k, max_period, [(cov, d, a - offset, b - offset) for cov, d, a, b in cands])
    for c in calls:
        c['start'] += offset
        c['end'] += offset
        c['zone'] = (c['zone'][0] + offset, c['zone'][1] + offset)
        slack = max(2 * c['period'], 100)
        # an array that reaches a forced cut may run on in the next tile
        c['open'] = (cut_left is not None and c['start'] <= cut_left + slack,
                     cut_right is not None and c['end'] >= cut_right - slack)
    return calls


def same_family(a, b):
    """Whether two arrays have the same unit, wherever it is cut and give or take a few bases."""
    if related(a['period'], b) != 'same' and related(b['period'], a) != 'same':
        return False
    short, long_ = sorted((a['unit'], b['unit']), key=len)
    return wrap_align(short, long_, LOOSE)[0] >= LOOSE[0] * len(short) // 2


def join(a, b):
    """Make a run on through b: the same array, which starts no earlier, as the tile on the other side of a cut saw it."""
    la, lb = a['end'] - a['start'], b['end'] - b['start']
    end = max(a['end'], b['end'])
    whole = end - a['start']
    open_a, open_b = a.get('open', (False, False)), b.get('open', (False, False))
    open_right = open_b[1] if b['end'] >= a['end'] else open_a[1]
    a['identity'] = (a['identity'] * la + b['identity'] * lb) / (la + lb)
    a['score'] = round((a['score'] + b['score']) / (la + lb) * whole)
    a['gain'] = (a['gain'] * la + b['gain'] * lb) / (la + lb)
    if lb > la:                              # the longer piece speaks for the unit and the units
        for key in ('period', 'unit', 'head', 'units', 'tail', 'kinds', 'lens', 'sub', 'sharp', 'seed'):
            a[key] = b[key]
    a['pieces'] = a.get('pieces', 1) + b.get('pieces', 1)
    a['flags'] = [f for f in dict.fromkeys(a['flags'] + b['flags']) if f != 'may run further' and not f.startswith('long:')]
    a['flags'].append(f"long: joined from {a['pieces']} pieces, unit and units from the longest")
    a.update(end=end, copies=whole / a['period'], zone=(min(a['zone'][0], b['zone'][0]), max(a['zone'][1], b['zone'][1])),
             open=(open_a[0], open_right))


def reads_on(seq, a, b):
    """Whether the sequence reads as one array from a into b, which starts where a ends or soon after.

    A window on the join, up to three units either side, is aligned to the unit of the longer of the two. They are
    one array if the best alignment in that window runs a unit or more into each.
    """
    unit = (a if a['end'] - a['start'] >= b['end'] - b['start'] else b)['unit']
    m = len(unit)
    lo, hi = min(a['end'], b['start']), max(a['end'], b['start'])
    w = max(3 * m, 300)
    if (2 * w + hi - lo) * m > 2 * CELLS:
        w = max(m, (2 * CELLS // m - (hi - lo)) // 2)
    w0, w1 = max(a['start'], lo - w), min(b['end'], hi + w)
    score, cols = wrap_align(seq[w0:w1], unit, SHARP if a['sharp'] else LOOSE)
    if not cols:
        return False
    t0, t1 = text_span(cols)
    return w0 + t0 <= lo - m and w0 + t1 >= hi + m


def unite(seq, a, b):
    """Make one array of a and b, in a's place. False, with nothing changed, if aligning the two whole does not bear it out.

    Two arrays short enough to align whole are aligned again as one, so that the units still spell every base. Longer
    ones are joined as two tiles of one array are.
    """
    m = max(a['period'], b['period'])
    long = (b['end'] - a['start'] + 4 * m) * m > CELLS or 'pieces' in a or 'pieces' in b \
        or any(f.startswith('long:') for f in a['flags'] + b['flags'])
    if long:
        join(a, b)
        return True
    big = a if a['end'] - a['start'] >= b['end'] - b['start'] else b
    want = 'sharp' if a['sharp'] else 'loose'
    left, right = a['start'], max(a['end'], b['end'])        # the two together, and not a base beyond what they held
    call = refine(seq, left, right, big['period'], left, right, want)
    if call is None or not accept(call) or call['start'] > left + m or call['end'] < right - m:
        return False
    call.update(matched=a.get('matched', 0) + b.get('matched', 0), sub=sorted(set(a['sub']) | set(b['sub'])),
                zone=(min(a['zone'][0], b['zone'][0], call['start']), max(a['zone'][1], b['zone'][1], call['end'])))
    kept = {key: a[key] for key in ('open', 'challenged', 'weighed') if key in a}
    a.clear()
    a.update(call)
    a.update(kept)
    return True


def weed(calls):
    """Where two arrays are two readings of the same bases, keep one, by the rules of rivals() and in order of their starts."""
    out = []
    for call in sorted(calls, key=lambda c: (c['start'], c['end'])):
        keep, beaten = rivals(call, [c for c in out[-50:] if c['end'] > call['start']], spare_longer=True)
        if keep:
            if beaten:
                out = [c for c in out if not any(c is x for x in beaten)]
            out.append(call)
    return out


def stitch(seq, calls):
    """Make one array of two of the same family where the sequence reads on from the first into the second.

    An array too long to align whole takes its ends from its seed, and a break in the seeds, which is a few hundred
    bases with no exact match, is not a break in the repeat. Without this step an array of megabases comes out as
    several arrays end to end, each stopping where the one before it happened to stop.
    """
    out, live, widest = [], [], 0
    for call in sorted(calls, key=lambda c: (c['start'], c['end'])):
        widest = max(widest, call['period'])
        live = [c for c in live if c['end'] + max(JOIN_GAP, 2 * widest) >= call['start']]
        done = False
        for c in live:
            gap = call['start'] - c['end']
            reach = 2 * max(c['period'], call['period'])
            if call['end'] <= c['end'] or gap > max(JOIN_GAP, reach) or -gap > max(reach, 100):
                continue                     # inside c, far beyond it, or lapping far over it: not its continuation
            if c['sharp'] != call['sharp']:
                continue                     # looser copies beside a sharp array stay apart: its bounds are the strict ones
            if gap > 0 and 2 * sum(max(0, min(x['end'], call['start']) - max(x['start'], c['end']))
                                   for x in live if x is not c and not x.get('back')) > gap:
                continue                     # another array lies between the two: they are not one array broken by chance.
                #                              One that look_again put back does not count: it is there because the bases were unread
            if same_family(c, call) and reads_on(seq, c, call) and unite(seq, c, call):
                done = True
                break
        if not done:
            out.append(call)
            live.append(call)
    return out


def find_arrays_parallel(seq, pool, k=K, max_period=MAX_PERIOD, margin=20_000, span=150_000, progress=None):
    """As find_arrays, with seeding and alignment spread over a pool of processes.

    Seeds are grouped into stretches of about span bases, cut where at least
    500 bases hold no seed, and each stretch is settled on its own with margin
    bases of sequence on either side. A stretch with no such break for more
    than HARD_SPAN bases, which is one huge array or several packed together,
    is settled in tiles, and an array that a tile edge cuts in two is joined
    again afterwards. Arrays found twice are reduced to one.
    """
    seq = seq.upper()
    n = len(seq)
    cands = sorted(seeds_windowed(seq, k, max_period, pool), key=lambda c: c[2])
    jobs = []            # (first base, one past last, seeds, forced cut on the left, forced cut on the right)

    def close(group, g0, g1):
        if g1 - g0 <= HARD_SPAN:
            jobs.append((max(0, g0 - margin), min(n, g1 + margin), group, None, None))
            return
        tiles = ceil(2 * (g1 - g0) / HARD_SPAN)
        size = ceil((g1 - g0) / tiles)
        parts = [[] for _ in range(tiles)]
        for cov, d, a, b in group:
            hi = b + d + 1
            t = min(tiles - 1, ((a + hi) // 2 - g0) // size)
            if a >= g0 + t * size - margin and hi <= g0 + (t + 1) * size + margin:
                parts[t].append((cov, d, a, b))          # the whole seed lies within reach of one tile
                continue
            for t in range((a - g0) // size, min(tiles - 1, (b - g0) // size) + 1):
                x, y = max(a, g0 + t * size), min(b, g0 + (t + 1) * size - 1)
                if y - x + 1 >= max(25, 2 * d):
                    parts[t].append((round(cov * (y - x + 1) / (b - a + 1)), d, x, y))
        for t, part in enumerate(parts):
            t0, t1 = g0 + t * size, g0 + (t + 1) * size
            if part:
                jobs.append((max(0, t0 - margin), min(n, t1 + margin), part, t0 if t else None, t1 if t < tiles - 1 else None))

    group, g0, g1 = [], 0, 0
    for cand in cands:
        lo, hi = cand[2], cand[3] + cand[1] + 1
        if group and (lo > g1 + 2 * margin or (g1 - g0 > span and lo > g1 + 500)):
            close(group, g0, g1)
            group = []
        if not group:
            g0, g1 = lo, hi
        group.append(cand)
        g1 = max(g1, hi)
    if group:
        close(group, g0, g1)
    jobs.sort(key=lambda j: -sum((c[3] - c[2] + 5 * c[1]) * c[1] for c in j[2]))
    work = ((seq[w0:w1], w0, part, k, max_period, cut0, cut1) for w0, w1, part, cut0, cut1 in jobs)
    found = []
    for done, part in enumerate(pool.imap_unordered(_cluster, work), 1):
        found.extend(part)
        if progress and (done % 25 == 0 or done == len(jobs)):
            progress(f'{done:,} of {len(jobs):,} stretches settled, {len(found):,} arrays')
    found.sort(key=lambda c: (c['start'], c['end']))
    calls, cut = [], []        # cut: arrays kept so far that reach a forced cut on either side
    for call in found:
        cut = [c for c in cut if c['end'] > call['start']]
        # two tiles each saw the bases on either side of the cut between them: arrays of the same unit
        # that overlap there are one array
        mate = next((c for c in cut if (any(c['open']) or any(call['open'])) and same_family(c, call)), None)
        if mate is not None:
            join(mate, call)
            continue
        near = [c for c in calls[-50:] if c['end'] > call['start']]
        keep, beaten = rivals(call, near, spare_longer=True)
        if keep:
            if beaten:
                calls = [c for c in calls if not any(c is x for x in beaten)]
                cut = [c for c in cut if not any(c is x for x in beaten)]
            calls.append(call)
            if any(call['open']):
                cut.append(call)
    return weed(stitch(seq, calls))


# ---------------------------------------------------------------- output

def canonical(unit):
    """The unit's name: the alphabetically first of all its rotations on both strands."""
    rc = unit.translate(COMPLEMENT)[::-1]
    return min(s[i:] + s[:i] for s in (unit, rc) for i in range(len(s)))


def symbols(call, alphabet=None):
    """One symbol per unit: A is the commonest unit, B the next, and '.' a part unit at either end.

    alphabet, a dict from unit to symbol, replaces the array's own ranking, so
    that several arrays can be spelled with the same letters.
    """
    first = {}
    for i, u in enumerate(call['units']):
        first.setdefault(u, i)
    order = sorted(call['kinds'], key=lambda u: (-call['kinds'][u], first[u]))
    sym = alphabet or {u: (SYMBOLS[i] if i < len(SYMBOLS) else '*') for i, u in enumerate(order)}
    s = ''.join(sym[u] for u in call['units'])
    return ('.' if call['head'] else '') + s + ('.' if call['tail'] else ''), order, sym


def shared_alphabets(calls):
    """One alphabet for all arrays that have the same unit: unit -> symbol, by how often each unit occurs in all."""
    pooled = {}
    for c in calls:
        pooled.setdefault(c['unit'], Counter()).update(c['kinds'])
    out = {}
    for unit, kinds in pooled.items():
        order = sorted(kinds, key=lambda u: (-kinds[u], u))
        out[unit] = {u: (SYMBOLS[i] if i < len(SYMBOLS) else '*') for i, u in enumerate(order)}
    return out


def sets_of(units):
    """If the units come round in sets (ABCABC...), the size of the set, else 0."""
    n = len(units)
    if n < 6:
        return 0
    def share(q):
        return sum(units[i] == units[i + q] for i in range(n - q)) / (n - q)
    one = share(1)
    for q in range(2, min(40, n // 2) + 1):
        s = share(q)
        if s >= 0.6 and s >= 2 * one + 0.2:
            return q
    return 0


def read_fasta(path, offsets=None):
    """Records of a FASTA file as (name, sequence).

    A header may carry @offset=N, as dotdot's own files do, to say the record
    starts N bases into a longer sequence. Pass a dict as offsets to collect
    those by record name.
    """
    handle = sys.stdin if path == '-' else (gzip.open(path, 'rt') if path.endswith('.gz') else open(path))
    name, parts = None, []
    with handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
                tag = re.search(r'@offset=(\d+)', line)
                if offsets is not None and tag:
                    offsets[name] = int(tag.group(1))
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, ''.join(parts)


COLUMNS = ['name', 'start', 'end', 'bp', 'period', 'copies', 'identity', 'score', 'bounds', 'consensus',
           'commonest_unit', 'commonest_count', 'units', 'kinds', 'unit_bp', 'spelling', 'notes']


def row(name, call, offset=0, alphabet=None):
    spelling, order, _ = symbols(call, alphabet)
    top = order[0] if order else ''
    notes = list(call['flags'])
    q = sets_of(call['units'])
    if q:
        notes.append(f"units come in sets of {q} ({q * call['period']} bases)")
    if call['sub']:
        notes.append(f"also repeats every {max(call['sub'])[1]}")
    if call['zone'][0] < call['start'] - call['period'] // 2 or call['zone'][1] > call['end'] + call['period'] // 2:
        notes.append(f"looser copies reach {call['zone'][0] + 1 + offset}-{call['zone'][1] + offset}")
    return [name, call['start'] + 1 + offset, call['end'] + offset, call['end'] - call['start'], call['period'],
            f"{call['copies']:.1f}", f"{100 * call['identity']:.1f}", call['score'],
            'sharp' if call['sharp'] else 'loose', call['unit'], top, call['kinds'][top] if top else 0,
            len(call['units']), len(call['kinds']), '{}-{}'.format(*call['lens']), spelling, '; '.join(notes) or '.']


def configure(settings):
    """Set the thresholds, here or in a worker process, to those given on the command line."""
    globals().update(settings)


def _record(job):
    seq, max_period = job
    return find_arrays(seq, max_period=max_period)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('fasta', help="FASTA file, plain or .gz, or '-' for standard input")
    ap.add_argument('--max-period', type=int, default=MAX_PERIOD, help=f'longest unit looked for (default {MAX_PERIOD})')
    ap.add_argument('--min-period', type=int, default=1, help='shortest unit reported (default 1)')
    ap.add_argument('--min-score', type=int, default=MIN_SCORE,
                    help=f'lowest alignment score reported, at 2 a matched base (default {MIN_SCORE}, as TRF: '
                         '25 matched bases; 30 reports repeats from 15 bases up)')
    ap.add_argument('--units', action='store_true', help='after each array, list its units and how often each occurs')
    ap.add_argument('--shared', action='store_true',
                    help='spell arrays that have the same unit with one alphabet, so records can be compared '
                         '(holds every array in memory until the end)')
    ap.add_argument('--processes', type=int, default=0, help='worker processes (default: all cores, once the input is long)')
    ap.add_argument('--progress', action='store_true', help='report progress on long input to standard error')
    args = ap.parse_args()
    settings = {'MIN_SCORE': args.min_score, 'MIN_EXCESS': round(0.6 * args.min_score)}
    configure(settings)
    processes = args.processes or os.cpu_count() or 1
    pool = None
    offsets = {}
    held = []
    waiting = deque()    # records sent to the pool, in the order they must be written
    done_bases = 0
    started = time.time()

    def note(text):
        if args.progress:
            print(f'{text}, {time.time() - started:.0f} s', file=sys.stderr, flush=True)

    def show(name, call, alphabet=None):
        print('\t'.join(map(str, row(name, call, offsets.get(name, 0), alphabet))))
        if args.units:
            _, order, sym = symbols(call, alphabet)
            for u in order:
                print(f"#\t{sym[u]}\t{call['kinds'][u]}\t{len(u)}\t{u}")

    def emit(name, calls):
        for call in calls:
            if call['period'] < args.min_period:
                continue
            if args.shared:
                held.append((name, call))
            else:
                show(name, call)

    def drain(limit):
        while len(waiting) > limit:
            name, result = waiting.popleft()
            emit(name, result.get())

    if core() is None:
        print(f'tandem.py: running in plain Python, ten to sixty times slower ({_CORE_WHY})', file=sys.stderr)
    print('\t'.join(COLUMNS))
    for name, seq in read_fasta(args.fasta, offsets):
        seq = seq.upper()
        if re.search('[^ACGT]', seq):
            seq = re.sub('[^ACGT]', 'N', seq)
        done_bases += len(seq)
        # short input is settled here; once it adds up, or a record is long, the work goes to a pool of processes
        if processes > 1 and pool is None and done_bases > 2 * WINDOW:
            from multiprocessing import Pool
            pool = Pool(processes, configure, (settings,))
        if pool is None:
            emit(name, find_arrays(seq, max_period=args.max_period))
        elif len(seq) > 2 * WINDOW:
            drain(0)
            emit(name, find_arrays_parallel(seq, pool, max_period=args.max_period,
                                            progress=lambda text, name=name: note(f'{name}: {text}')))
        else:
            waiting.append((name, pool.apply_async(_record, ((seq, args.max_period),))))
            drain(4 * processes)
    drain(0)
    if held:
        alphabets = shared_alphabets([c for _, c in held])
        for name, call in held:
            show(name, call, alphabets[call['unit']])
    if pool:
        pool.close()
        pool.join()


if __name__ == '__main__':
    main()
