#!/usr/bin/env python3
"""Count the runs of N of each assembly: where they lie, and what lies beside them.

  python3 scripts/samples/gaps.py WORK OUT ASSEMBLIES --table scripts/samples/genomes.tsv [NAME ...]

Where its makers could not put a stretch together, an assembly has a run of
the letter N. Where one lies, the page cannot count what the genome has: a
repeat that runs into a gap is at least as long as what was read of it, and
a gap inside a satellite makes the amount of that satellite a floor. So the
page has to say where the runs are. It is the only kind of gap this counts:
an array that an assembly collapsed or left out shows no N.

For every genome of the table (or only those named), from the assembly as
prepare.py left it (ASSEMBLIES/NAME.fa with its samtools index):

  the bases of N and the runs of N, record by record, each run with its
  first and last base (counted from 1, in the record as the assembly's own
  file has it: a record that prepare.py turned round is counted back);

  beside each run, on either side, the longest array tandem.py found that
  comes within --beside bases of it (1,000 if not said): its length, the
  length of its unit and its family. That says whether the gap lies at a
  repeat, and at which. An array of --long bases or more (30,000: what the
  page calls a long satellite array) is marked as such. Before and after
  are meant in T2T-CHM13's direction, which every record was turned to;

  where the page draws it: the page's lanes are T2T-CHM13's chromosomes,
  and an array of another genome is drawn at the place loci.py gave it
  there. So the run is given the places of the nearest arrays before and
  after it on its record that have one: between them the genome's lane
  has nothing to show, and the page can say there that it has a gap. These
  places say where to look in the lanes and no more: the place of an array
  with no partner is worked out from its distance to a paired one, so the
  two can lie as far apart as the run of N is long, and near the start of
  chr13, chr14, chr15, chr21 and chr22 the place can be on another of the
  five;

  the letters that are none of A, C, G, T and N, which are counted and not
  looked at further.

Each record is read whole by its line of the index, and the bases read are
counted against the length the index gives: a file cut short stops the run.

Needs what place_genomes.py and loci.py wrote into OUT. Writes
OUT/gaps.json, which build.py puts into the page's data. Needs numpy.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

# what each byte of a record is: 0 one of A, C, G, T; 1 an N; 2 the end of a line; 3 anything else
KIND = np.full(256, 3, np.uint8)
KIND[[ord(c) for c in 'ACGTacgt']] = 0
KIND[[ord(c) for c in 'Nn']] = 1
KIND[[10, 13]] = 2


def table_of(path):
    """The genomes of the table, in its order: a list of dicts by the names of its columns."""
    rows = []
    with open(path) as handle:
        head = None
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if head is None:
                head = f
            else:
                rows.append(dict(zip(head, f + [''] * (len(head) - len(f)))))
    return rows


def runs_of_n(fasta):
    """For each record of an indexed FASTA file: its length, its runs of N as (first, last) counted from 1, and its other letters."""
    out = []
    with open(fasta + '.fai') as handle:
        index = [line.rstrip('\n').split('\t') for line in handle if line.strip()]
    with open(fasta, 'rb') as handle:
        for name, length, offset, line_bases, line_width in index:
            length, offset, line_bases, line_width = int(length), int(offset), int(line_bases), int(line_width)
            n_bytes = length + (length // line_bases) * (line_width - line_bases) if line_bases else length
            handle.seek(offset)
            kind = KIND[np.frombuffer(handle.read(n_bytes), dtype=np.uint8)]
            counts = np.bincount(kind, minlength=4)
            if int(counts[0] + counts[1] + counts[3]) != length:          # a file cut short, or an index of another file
                sys.exit(f'{fasta}: {name} has {int(counts[0] + counts[1] + counts[3]):,} bases where its index says {length:,}')
            at = np.flatnonzero(kind == 1)
            runs = []
            if at.size:
                pos = at - (at // line_width) * (line_width - line_bases)      # without the ends of lines, from 0
                cut = np.flatnonzero(np.diff(pos) > 1)
                firsts, lasts = np.r_[pos[0], pos[cut + 1]], np.r_[pos[cut], pos[-1]]
                runs = [(int(a) + 1, int(b) + 1) for a, b in zip(firsts, lasts)]
            out.append({'record': name, 'length': length, 'runs': runs, 'other': int(counts[3])})
            del kind
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='the folder place_genomes.py and loci.py wrote to; gaps.json goes there')
    ap.add_argument('assemblies', help='the folder prepare.py wrote: NAME.fa with its index, and NAME.turned.tsv')
    ap.add_argument('--table', required=True, help='the table of genomes, T2T-CHM13 first')
    ap.add_argument('--beside', type=int, default=1000, help='an array within this many bases of a gap is beside it (1,000)')
    ap.add_argument('--long', type=int, default=30000, help='an array of this many bases or more is a long one (30,000)')
    ap.add_argument('names', nargs='*', help='only these genomes, by their name in the table; the others keep what gaps.json has')
    args = ap.parse_args()
    t0 = time.time()
    say = lambda text: print(f'[{time.time() - t0:6.1f} s] {text}', flush=True)      # noqa: E731

    genomes = table_of(args.table)
    stage = genomes[0]['name']
    # the family of every unit: the map's own units by their row, the units a genome added by units.new.tsv
    with open(os.path.join(args.work, 'units.layout.tsv')) as handle:
        head = handle.readline().rstrip('\n').split('\t')
    layout = np.loadtxt(os.path.join(args.work, 'units.layout.tsv'), skiprows=1, delimiter='\t')
    family = {}
    map_family = layout[:, head.index('family')].astype(np.int64)
    new = os.path.join(args.out, 'units.new.tsv')
    if os.path.exists(new):
        with open(new) as handle:
            col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
            for line in handle:
                f = line.rstrip('\n').split('\t')
                family[int(f[col['unit']])] = int(f[col['family']])
    family_of = lambda u: int(map_family[u]) if 0 <= u < len(map_family) else family.get(int(u), 0)      # noqa: E731

    path = os.path.join(args.out, 'gaps.json')
    result = {'beside': args.beside, 'long': args.long, 'genomes': {}}
    if args.names and os.path.exists(path):
        kept = json.load(open(path))
        if kept.get('beside') == args.beside and kept.get('long') == args.long:
            result['genomes'] = kept['genomes']
    for g in genomes:
        name = g['name']
        if args.names and name not in args.names:
            continue
        fasta = os.path.join(args.assemblies, name + '.fa')
        records = runs_of_n(fasta)
        a = np.load(os.path.join(args.out, name + '.arrays.npz'), allow_pickle=False)
        a = {key: a[key] for key in ('records', 'rec', 'start', 'end', 'bp', 'period', 'unit')}          # each read from the file once
        rec_names = [str(r) for r in a['records']]
        rec_of = {r: k for k, r in enumerate(rec_names)}
        if name == stage:                                          # T2T-CHM13's arrays lie where they lie
            t_records, t_rec, t_pos = rec_names, a['rec'].astype(np.int64), (a['start'].astype(np.int64) + a['end']) // 2
        else:
            z = np.load(os.path.join(args.out, name + '.loci.npz'), allow_pickle=False)
            t_records, t_rec, t_pos = [str(r) for r in z['t2t_records']], z['t2t_rec'].astype(np.int64), z['t2t_pos'].astype(np.int64)
        # which chromosome a record is of, and whether prepare.py turned it round: as orient.py or cut.py wrote it down
        chromosome, turned = {}, set()
        said = os.path.join(args.assemblies, name + '.turned.tsv')
        if os.path.exists(said):
            with open(said) as handle:
                col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
                for line in handle:
                    f = line.rstrip('\n').split('\t')
                    if len(f) > col['chromosome'] and f[col['chromosome']].startswith('chr'):
                        chromosome[f[col['record']]] = f[col['chromosome']]
                    if len(f) > col['turned'] and f[col['turned']] == 'yes':
                        turned.add(f[col['record']])
        pieces = os.path.join(args.out, name + '.pieces.tsv')
        if os.path.exists(pieces):
            with open(pieces) as handle:
                col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
                for line in handle:
                    f = line.rstrip('\n').split('\t')
                    chromosome[f[col['piece']]] = f[col['record']]
        if name == stage:
            chromosome = {r: r for r in rec_names}

        runs, total, other = [], 0, 0
        for r in records:
            other += r['other']
            if not r['runs']:
                continue
            k = rec_of.get(r['record'], -1)
            mine = np.flatnonzero(a['rec'] == k) if k >= 0 else np.zeros(0, np.int64)
            starts, ends = a['start'][mine].astype(np.int64), a['end'][mine].astype(np.int64)
            for first, last in r['runs']:
                total += last - first + 1
                run = {'record': r['record'], 'chromosome': chromosome.get(r['record'], ''), 'record_length': r['length'],
                       'start': first, 'end': last, 'bases': last - first + 1,
                       'arrays_over': int(((starts <= last) & (ends >= first)).sum())}         # an array cannot run over a gap: none is expected
                if r['record'] in turned:                          # counted back to the record as the assembly's own file has it
                    run['start'], run['end'], run['turned'] = r['length'] - last + 1, r['length'] - first + 1, True
                # on either side, the longest array that comes within --beside bases
                for side, near in (('before', mine[(ends < first) & (ends >= first - 1 - args.beside)]), ('after', mine[(starts > last) & (starts <= last + 1 + args.beside)])):
                    if not len(near):
                        run[side] = None
                        continue
                    i = int(near[np.argmax(a['bp'][near])])
                    gap = first - int(a['end'][i]) - 1 if side == 'before' else int(a['start'][i]) - last - 1
                    run[side] = {'bases_between': gap, 'bases': int(a['bp'][i]), 'unit_length': int(a['period'][i]), 'family': family_of(int(a['unit'][i])),
                                 'long': bool(a['bp'][i] >= args.long), 'arrays_within': int(len(near))}
                # where the lanes draw it: the places, on T2T-CHM13, of the nearest arrays before and after it that have one
                placed = mine[(t_rec[mine] >= 0) & (t_pos[mine] >= 0)]
                where = {}
                for side, cand, pick in (('before', placed[a['end'][placed] < first], np.argmax), ('after', placed[a['start'][placed] > last], np.argmin)):
                    if len(cand):
                        i = int(cand[pick(a['end'][cand] if side == 'before' else a['start'][cand])])
                        where[side] = {'chromosome': t_records[int(t_rec[i])], 'position': int(t_pos[i]),
                                       'bases_away': first - int(a['end'][i]) - 1 if side == 'before' else int(a['start'][i]) - last - 1}
                run['drawn'] = where
                runs.append(run)
        result['genomes'][name] = {'records': len(records), 'bases': int(sum(r['length'] for r in records)), 'bases_of_n': int(total), 'runs_of_n': len(runs),
                                   'records_with_n': sorted({r['record'] for r in runs}), 'other_letters': int(other), 'runs': runs}
        say(f'{name}: {len(records):,} records, {result["genomes"][name]["bases"]:,} bases; {total:,} N in {len(runs):,} runs on {len(result["genomes"][name]["records_with_n"])} records'
            + (f'; {other:,} other letters' if other else ''))
    # in the order of the table, whatever order the genomes were counted in
    result['genomes'] = {g['name']: result['genomes'][g['name']] for g in genomes if g['name'] in result['genomes']}
    with open(path, 'w') as handle:
        json.dump(result, handle, indent=1)
        handle.write('\n')
    say(f'written: {path}')


if __name__ == '__main__':
    main()
