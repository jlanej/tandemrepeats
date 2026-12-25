#!/usr/bin/env python3
"""Check the two measures the map of repeats rests on. No data, no network, a few seconds.

  python3 scripts/map/selfcheck.py

It states what must hold of a unit's word counts (features.py), of how alike
two units are (alike.py), of the count of units there can be and of a unit
read backwards (place.py), tries each statement on made-up units, and stops
at the first that fails.
Needs numpy.
"""
import itertools
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402
import features as F  # noqa: E402
import place as P  # noqa: E402

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def need(statement, ok):
    print(('  ok    ' if ok else '  WRONG ') + statement)
    if not ok:
        sys.exit('a statement this check makes no longer holds')


def made_up(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def turned(rng, unit):
    r = rng.randrange(len(unit))
    s = unit[r:] + unit[:r]
    return s.translate(COMPLEMENT)[::-1] if rng.random() < 0.5 else s


def changed(rng, unit, bases):
    out = list(unit)
    for k in rng.sample(range(len(out)), bases):
        out[k] = rng.choice([c for c in 'ACGT' if c != out[k]])
    return ''.join(out)


def rotation_share(a, b):
    """The largest share of bases that are the same when b is turned to every base on both strands, with no base gained or lost."""
    best = 0
    for s in (b, b.translate(COMPLEMENT)[::-1]):
        for r in range(len(s)):
            best = max(best, sum(x == y for x, y in zip(a, s[r:] + s[:r])))
    return best / len(a)


def runs(unit):
    """The runs of one base in a unit: which base and how long, in no order."""
    return sorted((base, len(list(group))) for base, group in itertools.groupby(unit))


def main():
    rng = random.Random(20261225)
    print('a unit\'s name and its word counts (features.py)')
    units = [made_up(rng, rng.randint(1, 60)) for _ in range(300)]
    need('a unit, any rotation of it and its other strand have one name', all(F.canonical(u) == F.canonical(turned(rng, u)) for u in units))
    base, _ = F.word_matrix(units)
    again, _ = F.word_matrix([turned(rng, u) for u in units])
    twice, _ = F.word_matrix([u + u for u in units])
    need('and exactly the same word counts', float(abs(base - again).max()) == 0.0)
    need('as does the unit written twice', float(abs(base - twice).max()) == 0.0)

    print('how alike two units are (alike.py)' + ('' if A.lib() is not None else ', in plain Python: no C compiler was found'))
    pairs = [(made_up(rng, rng.randint(1, 40)), made_up(rng, rng.randint(1, 40))) for _ in range(400)]
    pairs += [(u, changed(rng, turned(rng, u), len(u) // 6)) for u in units[:200]]
    if A.lib() is not None:
        need('the C code and the plain Python give the same count for 600 pairs',
             all(A.fit(A.written(a), b) == A.fit_py(A.written(a), b) for a, b in pairs))
    need('a unit is 1.0 alike to itself, to any rotation on either strand, and to itself written twice',
         all(A.alike(u, turned(rng, u)) == 1.0 and A.alike(u, u + u) == 1.0 for u in units))
    need('it is the same whichever unit is named first', all(A.alike(a, b) == A.alike(b, a) for a, b in pairs))
    same_length = [(u, changed(rng, u, rng.randint(0, len(u) // 3))) for u in units if len(u) >= 5]
    need('it is never under the share of bases that are the same at the best rotation',
         all(A.alike(a, turned(rng, b)) >= rotation_share(a, b) - 1e-9 for a, b in same_length))
    long_units = [made_up(rng, n) for n in (60, 90, 120, 200, 300) for _ in range(8)]
    fifth = [(u, changed(rng, u, len(u) // 5)) for u in long_units]
    need('units of 60 bases and over with a fifth of their bases changed are 0.8 alike, to within 0.02',
         all(abs(A.alike(a, turned(rng, b)) - 0.8) <= 0.02 for a, b in fifth))
    lost = [(u, u[:k] + u[k + 1:]) for u in long_units for k in (len(u) // 3,)]
    need('a base lost from a unit of n bases makes it (n - 1) / n alike to what it was',
         all(abs(A.alike(a, b) - (len(a) - 1) / len(a)) < 1e-9 for a, b in lost))
    unrelated = [A.alike(made_up(rng, 200), made_up(rng, 200)) for _ in range(40)]
    need('two made-up units of 200 bases are between 0.4 and 0.6 alike', all(0.4 <= v <= 0.6 for v in unrelated))
    moved = max(abs(A.alike(a, b) - A.alike(turned(rng, a), b)) for a, b in fifth + same_length)
    need(f'turning one unit of a pair moves the number by no more than 0.03 (most seen here: {moved:.3f})', moved <= 0.03)
    for a, b, want in (('AATGG', 'CCATT', 1.0), ('AAAATTTAGC', 'AAAAATTGCT', 0.8), ('ACGT', 'ACGTT', 0.8), ('AC', 'AG', 0.5)):
        need(f'{a} and {b} are {want} alike', abs(A.alike(a, b) - want) < 1e-9)
    print('the units there can be (place.py)')
    need('there are 2, 4, 10, 33, 102 and 350 distinct units of 1 to 6 bases, read as circles with no strand', [P.possible(n) for n in range(1, 7)] == [2, 4, 10, 33, 102, 350])
    print('a unit read backwards (place.py, checks.py)')
    need('read from its last base to its first, AAAG is the same unit and AATGG is another one, AAGGT',
         F.canonical('AAAG'[::-1]) == F.canonical('AAAG') and F.canonical('AATGG'[::-1]) == 'AAGGT' != F.canonical('AATGG'))
    back, _ = F.word_matrix([u[::-1] for u in units])
    need('a unit read backwards has the same runs of one base, each as long as it was, and other words',
         all(runs(u) == runs(u[::-1]) for u in units) and abs(base - back).max() > 0.1)
    print('all statements hold')


if __name__ == '__main__':
    main()
