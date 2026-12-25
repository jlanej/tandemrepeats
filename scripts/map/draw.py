#!/usr/bin/env python3
"""Real sequence for a map of repeats: read an array out of the genome and lay its copies under its unit.

Used by groups.py. Run on its own it draws one array as text:

  python3 scripts/map/draw.py GENOME.fa chr21:43867138-43869465 UNIT

GENOME.fa must have a samtools index beside it (GENOME.fa.fai). Positions count from 1 and include both ends.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import tandem as T  # noqa: E402

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


class Genome:
    """Any stretch of an indexed FASTA file, without reading the rest."""

    def __init__(self, fasta):
        self.handle = open(fasta, 'rb')
        self.index = {}
        with open(fasta + '.fai') as fai:
            for line in fai:
                name, length, offset, bases, width = line.split('\t')[:5]
                self.index[name] = (int(length), int(offset), int(bases), int(width))

    def fetch(self, name, start, end):
        """Bases start..end of a sequence, counted from 1, both included, in upper case."""
        length, offset, bases, width = self.index[name]
        a, b = max(0, start - 1), min(length, end)
        if b <= a:
            return ''
        self.handle.seek(offset + a // bases * width + a % bases)
        raw = self.handle.read((b - a) + (b - a) // bases + 2)
        return raw.replace(b'\n', b'').replace(b'\r', b'')[:b - a].decode().upper()


def lay_out(text, unit, most=8):
    """The copies of unit in text, one row each, column under column.

    text is aligned to unit written end to end with the score tandem.py builds
    its arrays with. Returns a dict: 'unit' and 'rows' are strings of one
    length, '-' where a row has no base at a column; 'starts' and 'ends' are
    where in text each row begins and ends; 'copies' how many rows the whole
    text makes; 'phase' the base of unit the first row begins on; 'matches'
    and 'columns' count the whole alignment. Read left to right and top to
    bottom, the rows with their '-' taken out spell text from the first
    row's start to the last row's end, base for base, and that is checked.
    """
    _, cols = T.wrap_align(text, unit, T.LOOSE)
    m = len(unit)
    rows = []                      # each: {'at': text index of its first base, 'cells': {j: base}, 'extra': {j: bases after j}}
    row = None
    last = None
    for i, j, op in cols:
        if row is None or (op != 'I' and last is not None and j <= last):
            row = {'at': None, 'cells': {}, 'extra': {}, 'end': None}
            rows.append(row)
        if op == 'I':
            row['extra'][j] = row['extra'].get(j, '') + text[i]
        else:
            row['cells'][j] = text[i] if op == 'M' else '-'
            last = j
        if op != 'D':
            if row['at'] is None:
                row['at'] = i
            row['end'] = i + 1
    same = sum(1 for i, j, op in cols if op == 'M' and text[i] == unit[j])
    shown = rows[:most]
    widest = [max((len(r['extra'].get(j, '')) for r in shown), default=0) for j in range(m)]
    top = ''.join(unit[j] + '-' * widest[j] for j in range(m))
    lines = []
    for r in shown:
        line = []
        for j in range(m):
            line.append(r['cells'].get(j, ' '))
            line.append(r['extra'].get(j, '').ljust(widest[j], '-') if j in r['cells'] or j in r['extra'] else ' ' * widest[j])
        lines.append(''.join(line))
    lines = [s.replace(' ', '-') if 0 < k < len(shown) - 1 else s for k, s in enumerate(lines)]
    spelled = ''.join(s.replace('-', '').replace(' ', '') for s in lines)
    used = [r for r in shown if r['at'] is not None]
    if used:
        a, b = used[0]['at'], used[-1]['end']
        if spelled != text[a:b]:
            raise AssertionError('the rows do not spell the sequence they were cut from')
    return {'unit': top, 'rows': lines, 'starts': [r['at'] for r in shown], 'ends': [r['end'] for r in shown], 'copies': len(rows),
            'matches': same, 'columns': len(cols), 'phase': cols[0][1] if cols else 0,
            'aligned': (cols[0][0], cols[-1][0] + 1) if cols else (0, 0)}


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__.strip())
    fasta, where, unit = sys.argv[1:4]
    name, span = where.replace(',', '').split(':')
    start, end = map(int, span.split('-'))
    text = Genome(fasta).fetch(name, start, end)
    d = lay_out(text, unit, most=40)
    print(f'{where}  {len(text):,} bases, {d["copies"]} rows, {d["matches"]} of {d["columns"]} columns match')
    print('unit   ' + d['unit'])
    for at, row in zip(d['starts'], d['rows']):
        print(f'{start + at:>12,}  ' + ''.join(c if c in '- ' or c != u else '.' for c, u in zip(row, d['unit'])))


if __name__ == '__main__':
    main()
