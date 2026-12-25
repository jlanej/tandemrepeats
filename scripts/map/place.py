#!/usr/bin/env python3
"""Place new sequence on the map of repeats: find its tandem arrays and say what the map has that is like each.

  python3 scripts/map/place.py WORK NEW.fa > placed.tsv
  python3 scripts/map/place.py WORK NEW.fa --json placed.json     # a file the map page can open and show
  python3 scripts/map/place.py WORK --put-back 2000               # the check: units of the map taken out and placed again

NEW.fa is any FASTA file, plain or gzipped: a read, a contig, an insertion, a
whole assembly, with no repeat in it or many. WORK is the folder the map was
built in. Nothing in WORK is changed, and no point of the map moves.

What is done to the new sequence is what was done to the genome the map was
made from:

  1. tandem.py finds its tandem repeat arrays. A record with none gets one
     line that says so: this script has nothing to say about sequence that
     does not repeat side by side, and cannot name an interspersed repeat.
  2. Each array's unit is read as a circle with no strand.
  3. If the map has that very unit, the array takes that unit's family and
     place: "the same unit".
  4. If not, the unit's nearest units by word make-up are found: its 30
     nearest on the map, and, as when the map was made, every unit that
     would count the new one among its own 30 nearest (the 200 nearest of
     those at most). The new unit is laid base against base along each
     (alike.py). Those 0.8 alike or more are its links.
       "alike"        it has links. Its family is the family most of its links
                      go to; its place is that of the most alike unit of that
                      family. Links to other families are counted and given.
       "no relative"  it has none. The most alike unit is named with how
                      alike it is, and nothing more is claimed.

What a placement is worth depends on the unit, so each one carries its chance
level, made in two ways.

The unit's own bases are shuffled (20 times unless --shuffles says otherwise)
and every shuffle is put through steps 3 and 4. A shuffle has the same bases
in another order and no relatives. With more than 1,000 distinct units the
shuffling is left out unless --shuffles is given, and the chance level by
unit length that checks.py measured is given in its place.

And the unit is read backwards (not as its other strand: the same strand from
its last base to its first), and that is placed too. It keeps every simple
stretch the unit has, and has no relatives either.

If the shuffles are placed about as often as the unit, or the backward
reading lands in the family the unit was placed in, the placement says what
the unit is made of and no more: that is so for nearly every unit under about
20 bases. If no shuffle is placed and the backward reading has no relative,
the placement is a statement about sequence. The backward reading is the
harder of the two to pass (place_demo.py counts both on a whole chromosome),
as is published for other kinds of sequence: a shuffle breaks up the simple
stretches a unit shares with its family (Wheeler and others 2013,
doi:10.1093/nar/gks1265; Caballero and others 2014, doi:10.1093/nar/gku356).

--put-back N is the check of step 4. N units of the map are taken out one at
a time, each is placed again as if it were new, and the family it gets is set
beside the family it has.

Writes one line per array to standard output (and one per record with no
array), and with --json the same as a file for the page. Needs numpy and a C
compiler, and about 5 GB of memory for the table of word counts.
"""
import argparse
import gzip
import json
import multiprocessing
import os
import random
import subprocess
import sys
import time
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402
import links  # noqa: E402
from features import canonical, word_matrix  # noqa: E402
from groups import RELATION, read_layout  # noqa: E402

REVERSE = 200          # of the units that would count a new unit among their nearest, this many (the nearest) are read
SHUFFLES = 20
MANY = 1000            # with more distinct units than this, shuffling is left out unless asked for
BATCH = 256            # units whose nearest are looked for at one time
_UNITS = []


def _start(work):
    global _UNITS
    _UNITS = links.read_units(work)
    A.lib()


def _read(job):
    """How alike one sequence is to each of some units of the map."""
    seq, candidates = job
    out = []
    for v in candidates:
        b = _UNITS[v]
        out.append(min(A.share(seq, b), A.share(b, seq)))
    return out


def possible(length):
    """How many distinct units of this length there can be: circles with no strand that are not a shorter unit written over."""
    seen = set()
    for code in range(4 ** length):
        s = ''.join('ACGT'[(code >> (2 * j)) & 3] for j in range(length))
        if any(length % d == 0 and s == s[:d] * (length // d) for d in range(1, length)):
            continue
        seen.add(canonical(s))
    return len(seen)


class Map:
    """What place.py needs of the map: its units, their families, and the tables to find a new unit's nearest."""

    def __init__(self, work, say=lambda text: None):
        self.work = work
        self.units = links.read_units(work)
        self.index = {u: i for i, u in enumerate(self.units)}
        self.lengths = np.array([len(u) for u in self.units], np.int64)
        self.family = read_layout(work)['family'].astype(np.int64)
        g = json.load(open(os.path.join(work, 'groups.json')))
        self.names = g['names']
        self.linked = g['summary']['linked']
        self.k = g['summary']['candidates']
        checks = os.path.join(work, 'checks.json')
        self.by_length = json.load(open(checks))['by_chance'] if os.path.exists(checks) else []
        nn = json.load(open(os.path.join(work, 'units.nn.json')))
        say('reading the table of word counts')
        self.x = np.load(os.path.join(work, 'units.words.npy'))
        self.norm2 = float((self.x[0] * self.x[0]).sum())
        far = np.fromfile(os.path.join(work, 'units.nn.dist.f32'), np.float32).reshape(nn['units'], nn['columns'])[:, self.k]
        self.dot_k = self.norm2 * (1.0 - far.astype(np.float64) ** 2)          # a unit nearer than this is among that unit's nearest
        a = dict(np.load(os.path.join(work, 'arrays.npz')))
        lab = dict(np.load(os.path.join(work, 'labels.npz')))
        self.chroms = [str(c) for c in a['chroms']]
        self.a = a
        self.by_unit = np.argsort(a['unit'], kind='stable')
        self.first = np.searchsorted(a['unit'][self.by_unit], np.arange(len(self.units) + 1))
        fam = self.family[a['unit']]
        n_fam = len(self.names)
        kinds = [str(s) for s in lab['rm_broad_names']]
        kind = np.where(lab['rm_any'] >= 0.5, lab['rm_broad_of_class'][lab['rm_class']], kinds.index('none'))
        self.fam_arrays = np.bincount(fam, minlength=n_fam)
        self.fam_kind = self._most(fam, kind, n_fam, kinds)
        self.fam_relation = self._most(fam, lab['el_rel'].astype(np.int64), n_fam, RELATION)
        inside = lab['el_rel'] == 1
        self.fam_element = self._most(fam[inside], lab['el_name'][inside].astype(np.int64), n_fam, [str(s) for s in lab['rm_names']], of=self.fam_arrays)
        self.fam_censat = self._most(fam, lab['censat'].astype(np.int64), n_fam, [str(s) for s in lab['censat_kinds']])
        self.short = {n: (int((self.lengths == n).sum()), possible(n)) for n in range(1, 7)}       # units this short: on the map, and possible
        self.pool = None

    @staticmethod
    def _most(group, code, n_groups, names, of=None):
        """For each group, its commonest code as (name, share of the group's arrays)."""
        key, count = np.unique(group * len(names) + code, return_counts=True)
        total = np.bincount(group, minlength=n_groups) if of is None else of
        out = [('', 0.0)] * n_groups
        best = np.zeros(n_groups, np.int64)
        for k, c in zip(key.tolist(), count.tolist()):
            f = k // len(names)
            if c > best[f]:
                best[f] = c
                out[f] = (names[k % len(names)], c / max(1, total[f]))
        return out

    def arrays_of(self, unit, most=3):
        """How many arrays of the genome have this unit, and where the first few are."""
        mine = self.by_unit[self.first[unit]:self.first[unit + 1]]
        where = [f"{self.chroms[self.a['chrom'][i]]}:{int(self.a['start'][i]):,}-{int(self.a['end'][i]):,}" for i in mine[:most]]
        return len(mine), where

    def nearest(self, seqs, exclude=None):
        """For each sequence, the units to read it against: its nearest by word make-up, and those that would count it among theirs."""
        out = []
        for at in range(0, len(seqs), BATCH):
            words, _ = word_matrix(seqs[at:at + BATCH])
            dots = words @ self.x.T
            for r in range(len(words)):
                row = dots[r]
                if exclude is not None and exclude[at + r] >= 0:
                    row[exclude[at + r]] = -1.0
                top = np.argpartition(row, len(row) - self.k)[-self.k:]
                back = np.flatnonzero(row > self.dot_k)
                if len(back) > REVERSE:
                    back = back[np.argpartition(row[back], len(back) - REVERSE)[-REVERSE:]]
                both = np.union1d(top, back)
                out.append(both[np.argsort(-row[both], kind='stable')].tolist())
        return out

    def read(self, seqs, candidates):
        """How alike each sequence is to each of its candidates."""
        jobs = list(zip(seqs, candidates))
        cells = sum(len(s) * sum(int(self.lengths[v]) for v in c) for s, c in jobs)
        if cells < 2e8 or (os.cpu_count() or 1) < 3:
            global _UNITS
            _UNITS = self.units
            A.lib()
            return [_read(job) for job in jobs]
        if self.pool is None:
            self.pool = multiprocessing.Pool(max(1, (os.cpu_count() or 2) - 1), initializer=_start, initargs=(self.work,))
        return self.pool.map(_read, jobs, chunksize=max(1, len(jobs) // (8 * (os.cpu_count() or 2))))

    def place(self, seqs, exclude=None, known=True):
        """One answer per sequence (a unit, already read as a circle with no strand): the same unit, alike, or no relative."""
        out = [None] * len(seqs)
        new = []
        for i, s in enumerate(seqs):
            u = self.index.get(s) if known else None
            if u is not None and (exclude is None or exclude[i] != u):
                out[i] = {'how': 'same', 'unit': u, 'alike': 1.0, 'family': int(self.family[u]), 'links': 0, 'links_family': 0, 'others': []}
            else:
                new.append(i)
        if not new:
            return out
        candidates = self.nearest([seqs[i] for i in new], None if exclude is None else [exclude[i] for i in new])
        scores = self.read([seqs[i] for i in new], candidates)
        for i, cand, score in zip(new, candidates, scores):
            best = int(np.argmax(score))
            tied = [(s, v) for s, v in zip(score, cand) if s >= self.linked]
            if not tied:
                out[i] = {'how': 'none', 'unit': int(cand[best]), 'alike': round(float(score[best]), 3), 'family': 0,
                          'nearest_family': int(self.family[cand[best]]), 'links': 0, 'links_family': 0, 'others': []}
                continue
            tally = {}
            for s, v in tied:
                f = int(self.family[v])
                n, top, unit = tally.get(f, (0, 0.0, -1))
                tally[f] = (n + 1, max(top, s), v if s > top else unit)
            real = {f: t for f, t in tally.items() if f > 0}
            f = max(real or tally, key=lambda f: (tally[f][0], tally[f][1]))
            n, top, unit = tally[f]
            out[i] = {'how': 'alike', 'unit': int(unit), 'alike': round(float(top), 3), 'family': f, 'links': len(tied), 'links_family': n,
                      'others': sorted(([g, t[0]] for g, t in tally.items() if g != f), key=lambda item: -item[1])}
        return out

    def chance_by_length(self, length):
        for c in self.by_length:
            if c['unit_length'][0] <= length <= c['unit_length'][1]:
                return c['shuffled_linked'] / c['units']
        return None

    def shuffled(self, units, n, seed=20261225):
        """Each unit shuffled n times and every shuffle placed: [shuffles, the unit itself again, another unit of the map, alike, of those in the given family] per unit."""
        made, owner = [], []
        for i, u in enumerate(units):
            if len(set(u)) < 2:
                continue
            rng = random.Random(zlib.crc32(u.encode()) ^ seed)
            for _ in range(n):
                bases = list(u)
                rng.shuffle(bases)
                made.append(canonical(''.join(bases)))
                owner.append(i)
        placed = self.place(made) if made else []
        return made, owner, placed


def detect(fasta, python=sys.executable):
    """The arrays tandem.py finds in a FASTA file, as rows of its table, and each record's length."""
    here = os.path.dirname(os.path.abspath(__file__))
    isolated = ['-I'] if sys.flags.isolated else []            # a file that came from elsewhere is read the way this script was started
    out = subprocess.run([python] + isolated + [os.path.join(here, '..', 'tandem.py'), fasta], capture_output=True, text=True)
    if out.returncode:
        sys.exit('tandem.py failed on ' + fasta + ':\n' + out.stderr[-2000:])
    lines = [line.split('\t') for line in out.stdout.rstrip('\n').split('\n')]
    col = {c: i for i, c in enumerate(lines[0])}
    rows = [{c: r[i] for c, i in col.items()} for r in lines[1:] if len(r) == len(col)]
    lengths = []
    sys.path.insert(0, os.path.join(here, '..'))
    import tandem  # noqa: E402
    for name, seq in tandem.read_fasta(fasta):
        lengths.append((name, len(seq)))
    return rows, lengths


def said(m, r, unit, tally, back=None):
    """One placement in a sentence."""
    family = m.names[r['family']] if r['family'] else 'in no family'
    if r['how'] == 'same':
        count, where = m.arrays_of(r['unit'])
        text = (f'the same unit as {count:,} array{"" if count == 1 else "s"} of T2T-CHM13'
                + (f' ({", ".join(where)})' if count <= 3 else f' (the first at {where[0]})') + f'; family: {family}')
    elif r['how'] == 'alike':
        text = f'{r["alike"]:.2f} alike to a unit of the map; {r["links"]} link{"" if r["links"] == 1 else "s"}, {r["links_family"]} to the family: {family}'
        if not r['family']:
            text = f'{r["alike"]:.2f} alike to a unit of the map that is itself in no family; the two would make a pair'
        if r['others']:
            text += '; other links: ' + ', '.join(f'{count} to {m.names[f] if f else "units in no family"}' for f, count in r['others'][:3])
    else:
        near = m.names[r['nearest_family']] if r.get('nearest_family') else 'no family'
        text = f'no unit of the map is {m.linked} alike; the most alike is {r["alike"]:.2f} alike, in {near}'
    if tally is not None:
        n, again, exact, alike_, same_family = tally
        if n:
            text += (f'. Shuffled {n} times: {again + exact + alike_} placed'
                     + (f' ({again} come out as the unit itself, {exact} as another unit of the map, {alike_} alike to one; {same_family} in this family)' if again + exact + alike_ else ''))
        else:
            text += '. A unit of one kind of base cannot be shuffled'
    elif len(unit) < 7:
        have, can = m.short[len(unit)]
        text += f'. {have:,} of the {can:,} units of {len(unit)} base{"" if len(unit) == 1 else "s"} that there can be are on the map'
    else:
        level = m.chance_by_length(len(unit))
        if level is not None:
            text += f'. Of shuffled units of this length, {100 * level:.0f} in 100 get a link'
    if back:
        home = m.names[back[2]] if back[2] else 'no family'
        text += {'again': '. Read backwards it is the same unit',
                 'same': f'. Read backwards it is another unit of the map, in {home}',
                 'alike': f'. Read backwards it is {back[1]:.2f} alike to a unit of the map, in {home}',
                 'none': '. Read backwards it has no relative'}[back[0]]
    return text


def put_back(m, n, seed=20261225):
    """Units of the map taken out one at a time and placed again as if new."""
    rng = random.Random(seed)
    sample = rng.sample(range(len(m.units)), n)
    placed = m.place([m.units[u] for u in sample], exclude=sample)
    rows = []
    for lo, hi in ((1, 12), (13, 19), (20, 39), (40, 99), (100, 100000)):
        mine = [(u, r) for u, r in zip(sample, placed) if lo <= m.lengths[u] <= hi]
        inside = [(u, r) for u, r in mine if m.family[u] > 0]
        alone = [(u, r) for u, r in mine if m.family[u] == 0]
        rows.append({'unit_length': [lo, hi], 'units': len(mine), 'in_a_family': len(inside),
                     'back_in_its_family': int(sum(r['family'] == m.family[u] for u, r in inside)),
                     'in_another_family': int(sum(r['family'] > 0 and r['family'] != m.family[u] for u, r in inside)),
                     'no_relative': int(sum(r['how'] == 'none' for u, r in inside)),
                     'in_no_family': len(alone), 'still_in_none': int(sum(r['family'] == 0 for u, r in alone))})
    return {'units': n, 'by_unit_length': rows}


COLUMNS = ['name', 'start', 'end', 'bp', 'period', 'copies', 'identity', 'bounds', 'placed', 'alike', 'family', 'family_name', 'links', 'links_to_family',
           'map_unit', 'map_arrays_with_it', 'shuffles', 'shuffles_placed', 'shuffles_in_family', 'backwards', 'chance_by_length', 'family_repeatmasker', 'family_elements',
           'reading', 'unit']
WORDS = {'same': 'the same unit', 'alike': 'alike', 'none': 'no relative'}


def backwards_said(r):
    """What became of an array's unit read backwards, set beside where the unit itself was placed."""
    how, _, family = r['backwards']
    if how == 'again':
        return 'the unit itself'
    if how == 'none':
        return 'no relative'
    return 'placed, in the same family' if r['how'] != 'none' and family == r['family'] else 'placed elsewhere'


def read_table(path):
    """A table that tandem.py printed, as one dict per array."""
    opened = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    with opened as handle:
        head = handle.readline().rstrip('\n').split('\t')
        return [dict(zip(head, line.rstrip('\n').split('\t'))) for line in handle if not line.startswith('#')]


def run(m, rows, shuffles=None, say=lambda text: None, took=None):
    """Place the arrays of a new sequence. rows: what tandem.py printed for it. Returns one record per array, and the shuffles made of each unit.

    took, if given, is filled with the seconds each part took: placing, the shuffles, the backward readings."""
    took = {} if took is None else took
    clock = time.time()
    odd = [r for r in rows if set(r['consensus']) - set('ACGT')]
    if odd:
        say(f'{len(odd):,} arrays left out: their unit holds a base that is not A, C, G or T')
        rows = [r for r in rows if not set(r['consensus']) - set('ACGT')]
    for r in rows:
        r['unit'] = canonical(r['consensus'])
    distinct = sorted({r['unit'] for r in rows})
    placed = dict(zip(distinct, m.place(distinct))) if distinct else {}
    say(f'{len(distinct):,} distinct units placed')
    took['placing'], clock = time.time() - clock, time.time()
    shuffles = shuffles if shuffles is not None else (SHUFFLES if len(distinct) <= MANY else 0)
    tallies = {u: None for u in distinct}
    if shuffles:
        made, owner, got = m.shuffled(distinct, shuffles)
        tallies = {u: [0, 0, 0, 0, 0] for u in distinct}          # shuffles; the unit itself again; another unit of the map; alike; of those in its family
        for s, i, r in zip(made, owner, got):
            t = tallies[distinct[i]]
            t[0] += 1
            if s == distinct[i]:
                t[1] += 1
            elif r['how'] == 'same':
                t[2] += 1
            elif r['how'] == 'alike':
                t[3] += 1
            if r['how'] != 'none' and placed[distinct[i]]['how'] != 'none' and r['family'] == placed[distinct[i]]['family']:
                t[4] += 1
        say(f'each unit shuffled {shuffles} times and the shuffles placed')
    took['shuffles'], clock = time.time() - clock, time.time()
    back = {}
    turned = [canonical(u[::-1]) for u in distinct]
    for u, t, r in zip(distinct, turned, m.place(turned) if turned else []):
        back[u] = ['again', 1.0, placed[u]['family']] if t == u else [r['how'], r['alike'], r['family']]
    say('each unit read backwards and placed')
    took['backwards'] = time.time() - clock
    records = []
    for r in rows:
        u = r['unit']
        p, t = placed[u], tallies[u]
        f = p['family']
        level = m.chance_by_length(len(u))
        element = ''
        if f:
            element = f'{m.fam_relation[f][0]} {100 * m.fam_relation[f][1]:.0f}%'
            if m.fam_element[f][1] >= 0.25:
                element += f'; inside {m.fam_element[f][0]} {100 * m.fam_element[f][1]:.0f}%'
        records.append({
            'name': r['name'], 'start': int(r['start']), 'end': int(r['end']), 'bp': int(r['bp']), 'period': int(r['period']), 'copies': float(r['copies']),
            'identity': float(r['identity']), 'bounds': r['bounds'], 'how': p['how'], 'alike': p['alike'], 'family': f,
            'family_name': m.names[f] if f else 'in no family', 'links': p['links'], 'links_family': p['links_family'], 'others': p['others'],
            'ref_unit': p['unit'], 'map_arrays': m.arrays_of(p['unit'])[0] if p['how'] != 'none' else 0, 'shuffles': t, 'backwards': back[u],
            'chance_by_length': level, 'family_repeatmasker': f'{m.fam_kind[f][0]} {100 * m.fam_kind[f][1]:.0f}%' if f else '', 'family_elements': element,
            'reading': said(m, p, u, t, back[u]), 'unit': u})
    return records, shuffles


def write_table(records, empty, out=sys.stdout):
    print('\t'.join(COLUMNS), file=out)
    for r in records:
        t = r['shuffles']
        print('\t'.join(str(v) for v in [
            r['name'], r['start'], r['end'], r['bp'], r['period'], r['copies'], r['identity'], r['bounds'], WORDS[r['how']], f'{r["alike"]:.3f}',
            r['family'], r['family_name'], r['links'], r['links_family'], r['ref_unit'], r['map_arrays'],
            t[0] if t else '', (t[1] + t[2] + t[3]) if t else '', t[4] if t else '', backwards_said(r),
            '' if r['chance_by_length'] is None else f'{r["chance_by_length"]:.2f}',
            r['family_repeatmasker'], r['family_elements'], r['reading'], r['unit']]), file=out)
    for name, n in empty:
        print('\t'.join([name, '1', str(n), str(n), '', '', '', '', 'no array', '', '', '', '', '', '', '', '', '', '', '', '', '', '',
                         f'tandem.py finds no tandem repeat array in these {n:,} bases; this map has nothing to say about them', '']), file=out)


def write_json(path, m, records, lengths, shuffles, label, notes=None):
    """The placements as the map page reads them."""
    keep = ('name', 'start', 'end', 'bp', 'period', 'copies', 'identity', 'bounds', 'how', 'alike', 'family', 'ref_unit', 'links', 'links_family', 'shuffles', 'backwards', 'reading', 'unit')
    count = {}
    for r in records:
        count[r['name']] = count.get(r['name'], 0) + 1
    with open(path, 'w') as handle:
        json.dump({'label': label, 'units_on_the_map': len(m.units), 'linked': m.linked, 'shuffles': shuffles,
                   'sequences': [{'name': name, 'length': n, 'arrays': count.get(name, 0), 'note': (notes or {}).get(name, '')} for name, n in lengths],
                   'arrays': [{k: r[k] for k in keep} for r in records]}, handle, separators=(',', ':'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('fasta', nargs='?', help='the new sequence: a FASTA file, plain or .gz')
    ap.add_argument('--arrays', help='a table tandem.py already printed for the new sequence, to use in place of running it')
    ap.add_argument('--json', help='also write the placements to this file, for the map page to open')
    ap.add_argument('--shuffles', type=int, help=f'times each unit is shuffled for its chance level (default {SHUFFLES}; 0 for none)')
    ap.add_argument('--put-back', type=int, metavar='N', help='take N units of the map out one at a time and place them again')
    ap.add_argument('--label', help='a name for this placement, shown by the page (default: the file\'s name)')
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    if args.put_back is None and not args.fasta and not args.arrays:
        ap.error('give the new sequence as a FASTA file, or --put-back N')
    m = Map(args.work, say)
    if args.put_back is not None:
        out = put_back(m, args.put_back)
        with open(os.path.join(args.work, 'put_back.json'), 'w') as handle:
            json.dump(out, handle, indent=1)
        print(f'{args.put_back:,} units of the map taken out one at a time and placed again')
        for r in out['by_unit_length']:
            lo, hi = r['unit_length']
            span = f'{lo} to {hi}' if hi < 10000 else f'{lo} and over'
            print(f'  units of {span:>12} bases: {r["in_a_family"]:>5,} in a family, of which {r["back_in_its_family"]:>5,} placed back in it, '
                  f'{r["in_another_family"]:>4,} in another, {r["no_relative"]:>4,} with no relative; {r["in_no_family"]:>5,} in no family, {r["still_in_none"]:>5,} still in none')
        return

    lengths = []
    if args.arrays:
        rows = read_table(args.arrays)
    else:
        say('finding arrays with tandem.py')
        rows, lengths = detect(args.fasta)
    say(f'{len(rows):,} arrays in the new sequence')
    records, shuffles = run(m, rows, args.shuffles, say)
    with_arrays = {r['name'] for r in records}
    empty = [(name, n) for name, n in lengths if name not in with_arrays]
    write_table(records, empty)
    if args.json:
        write_json(args.json, m, records, lengths, shuffles, args.label or os.path.basename(args.fasta or args.arrays))
    kinds = {k: sum(1 for r in records if r['how'] == k) for k in WORDS}
    say(f'{len(records):,} arrays: {kinds["same"]:,} with the same unit as the map, {kinds["alike"]:,} alike to one, {kinds["none"]:,} with no relative; '
        f'{len(empty):,} record{"" if len(empty) == 1 else "s"} with no array')
    if m.pool is not None:
        m.pool.close()


if __name__ == '__main__':
    main()
