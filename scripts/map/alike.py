#!/usr/bin/env python3
"""How alike two repeat units are, from 0 to 1, read base against base.

  python3 scripts/map/alike.py AATGG CCATTCCATTC

One unit is written out, twice over or to 64 bases if that is longer, and the
whole of it is laid along the other unit written end to end, starting on any
base, on either strand, in the way that costs least. A base against a
different base costs 1; a base gained or lost costs 2, because it puts every
base after it out of step. The share of its bases that then match is taken.
The same is done with the two units exchanged, and the smaller of the two
shares is how alike they are.

So 0.8 alike means that four bases in five of each unit match the other, all
the way round both. What the number is and is not:

- Two units of one length that differ only by changed bases are exactly as
  alike as the share of their bases that are the same at the best rotation.
- It is never less than that share, and a gained or lost base lowers it by
  about that base's share of the unit.
- Two unrelated units are about 0.5 alike, not 0, because the whole of each
  must be laid along the other.
- A unit and the same unit written twice are 1.0 alike, as are a unit and any
  rotation of it on either strand. Turning one unit of a pair that is not
  identical can move the number by up to 0.03, because the unit is written out
  from a different base; scripts/map always writes a unit from the base, and
  on the strand, that make it read alphabetically first.

The loop is in alike.c, compiled on first use with the system's C compiler
and kept where tandem.py keeps its own; fit_py() here is the same thing in
plain Python, and what runs when there is no compiler (ALIKE_PURE=1 forces it).
"""
import ctypes
import hashlib
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem as T  # noqa: E402

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
GAP = 2                 # what a base gained or lost costs; a changed base costs 1. alike.c has the same number
WRITTEN = 64            # a unit is written out to at least this many bases, and at least twice
_LIB = False            # False: not looked for yet. None: not to be had.


def lib():
    """alike.c compiled and loaded, or None if it cannot be built here."""
    global _LIB
    if _LIB is not False:
        return _LIB
    _LIB = None
    if os.environ.get('ALIKE_PURE'):
        return None
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'alike.c')
    try:
        code = open(src, 'rb').read()
    except OSError:
        return None
    cc = os.environ.get('CC', 'cc')
    flags = ['-O3', '-shared', '-fPIC']
    machine = os.uname().machine if hasattr(os, 'uname') else ''
    tag = hashlib.sha1(code + ' '.join([cc] + flags + [sys.platform, machine]).encode()).hexdigest()[:16]
    for folder in T._cache_dirs():
        path = os.path.join(folder, f'alike-{tag}.so')
        try:
            if not os.path.exists(path):
                os.makedirs(folder, mode=0o700, exist_ok=True)
                tmp = f'{path}.{os.getpid()}.tmp'
                if subprocess.run([cc, *flags, '-o', tmp, src], capture_output=True).returncode:
                    return None
                os.replace(tmp, path)
            dll = ctypes.CDLL(path)
        except FileNotFoundError:
            return None
        except OSError:
            continue
        dll.fit.restype = ctypes.c_long
        dll.fit.argtypes = [ctypes.c_char_p, ctypes.c_long, ctypes.c_char_p, ctypes.c_long, ctypes.POINTER(ctypes.c_long)]
        _LIB = dll
        return dll
    return None


def fit_py(text, pat):
    """(bases of text that match, cost) when all of text is laid along pat written end to end; see alike.c."""
    n, m = len(text), len(pat)
    if not n or not m:
        return 0, 0
    w = n + 1
    gap = GAP * w
    best = None
    for strand in (pat, pat.translate(COMPLEMENT)[::-1]):
        prev = [0] * m
        for t in text:
            cur = [0] * m
            for j in range(m):
                d = prev[j - 1] + (-1 if t == strand[j] and t in 'ACGT' else w)
                u = prev[j] + gap
                cur[j] = d if d < u else u
            for j in range(1, m):
                if cur[j - 1] + gap < cur[j]:
                    cur[j] = cur[j - 1] + gap
            if cur[m - 1] + gap < cur[0]:
                cur[0] = cur[m - 1] + gap
                j = 1
                while j < m and cur[j - 1] + gap < cur[j]:
                    cur[j] = cur[j - 1] + gap
                    j += 1
            prev = cur
        k = min(prev)
        cost = (k + n) // w
        same = cost * w - k
        if best is None or same > best[0] or (same == best[0] and cost < best[1]):
            best = (same, cost)
    return best


def fit(text, pat):
    """(bases of text that match, cost): the whole of text laid along pat written end to end, on the better strand."""
    dll = lib()
    if dll is not None:
        cost = ctypes.c_long()
        same = dll.fit(text.encode('ascii', 'replace'), len(text), pat.encode('ascii', 'replace'), len(pat), ctypes.byref(cost))
        if same >= 0:
            return same, cost.value
    return fit_py(text, pat)


def written(unit):
    """The unit written out: twice over, or to 64 bases if that is longer."""
    return unit * max(2, -(-WRITTEN // len(unit)))


def share(a, b):
    """Of a written out, the share of bases that match b written end to end."""
    text = written(a)
    return fit(text, b)[0] / len(text)


def alike(a, b):
    """How alike two units are, 0 to 1: the smaller of the two shares."""
    return min(share(a, b), share(b, a))


def main():
    units = [s.upper() for s in sys.argv[1:]]
    if len(units) != 2 or any(set(u) - set('ACGT') or not u for u in units):
        sys.exit(__doc__.strip())
    a, b = units
    print(f'{a} written out along {b}: {share(a, b):.3f} of its bases match')
    print(f'{b} written out along {a}: {share(b, a):.3f} of its bases match')
    print(f'alike: {alike(a, b):.3f}' + ('' if lib() is not None else '  (plain Python: no C compiler was found)'))


if __name__ == '__main__':
    main()
