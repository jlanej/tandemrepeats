#!/usr/bin/env python3
"""Spell several alleles of one tandem repeat unit by unit, with one alphabet for all of them.

  python3 scripts/samples/spell.py UNIT ALLELES.fa

tandem.py spells an array as a row of letters, one per unit, A for the
array's commonest unit. Two arrays spelled that way cannot be set side by
side: each has its own letters, and each is cut into units at a place of its
own choosing. Here every allele (a record of ALLELES.fa, holding the array
and nothing else) is laid along the same UNIT written end to end, by
tandem.py's own alignment, and all are cut at the same place in the unit.
The place is chosen as tandem.py chooses it, with all alleles counted
together: not inside a short repeat whose length varies, and then where the
unit reads alphabetically first. The letters go by how often a unit occurs
in all alleles together.

Prints one line per allele (name, bases, units, spelling) and then the
alphabet. Standard library only.
"""
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem as T  # noqa: E402


def cut_places(text, cols, m):
    """For each place in the unit, where a cut there falls in the text; and how often bases are gained or lost at each place.

    The first half of tandem.py's spell(), which keeps these to itself.
    """
    nxt = [0] * len(cols)
    t0, t1 = T.text_span(cols)
    t = t1
    seen, gone, added = [0] * m, [0] * m, [0] * m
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
    return cuts, seen, gone, added, (t0, t1), cols[-1][1]


def spell_together(unit, texts, scoring=T.LOOSE):
    """Each text cut into units at one shared place of the unit.

    Returns (the unit as cut, [per text: None, or a dict with head, units, tail, start, end], alphabet).
    The alphabet is a list of (letter, unit, count over all texts), commonest first.
    """
    m = len(unit)
    laid = []
    seen, gone, added = [0] * m, [0] * m, [0] * m
    for text in texts:
        cols = T.wrap_align(text, unit, scoring)[1] if text else []
        if not cols:
            laid.append(None)
            continue
        cuts, s, g, a, span, last = cut_places(text, cols, m)
        laid.append((text, cuts, span, last))
        for j in range(m):
            seen[j] += s[j]
            gone[j] += g[j]
            added[j] += a[j]
    loose_at = [(added[j - 1] + gone[j]) * 10 >= max(seen[j], seen[j - 1], 1) for j in range(m)]
    soft = T.soft_cuts(unit, loose_at)
    usable = [r for r in range(m) if all(item is None or item[1][r] for item in laid)] or list(range(m))
    r = min(usable, key=lambda r: (soft[r], unit[r:] + unit[:r]))
    out, pooled = [], Counter()
    for item in laid:
        if item is None or not item[1][r]:
            out.append(None)
            continue
        text, cuts, (t0, t1), last = item
        cu = cuts[r]
        whole = [text[a:b] for a, b in zip(cu, cu[1:]) if b > a]
        head, tail = text[t0:cu[0]], text[cu[-1]:t1]
        if last == (r - 1) % m and tail:
            whole.append(tail)
            tail = ''
        pooled.update(whole)
        out.append({'head': head, 'units': whole, 'tail': tail, 'start': t0, 'end': t1})
    order = sorted(pooled, key=lambda u: (-pooled[u], u))
    letter = {u: (T.SYMBOLS[i] if i < len(T.SYMBOLS) else '*') for i, u in enumerate(order)}
    for item in out:
        if item is not None:
            item['spelling'] = ''.join(letter[u] for u in item['units'])
    return unit[r:] + unit[:r], out, [(letter[u], u, pooled[u]) for u in order]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__.strip())
    unit = sys.argv[1].upper()
    records = [(name, seq.upper()) for name, seq in T.read_fasta(sys.argv[2])]
    cut, spelled, alphabet = spell_together(unit, [seq for _, seq in records])
    print(f'# unit as cut: {cut}')
    for (name, seq), s in zip(records, spelled):
        if s is None:
            print(f'{name}\t{len(seq)}\t0\t.')
        else:
            print(f'{name}\t{len(seq)}\t{len(s["units"])}\t{"." if s["head"] else ""}{s["spelling"]}{"." if s["tail"] else ""}')
    for letter, u, n in alphabet:
        print(f'#\t{letter}\t{n}\t{len(u)}\t{u}')


if __name__ == '__main__':
    main()
