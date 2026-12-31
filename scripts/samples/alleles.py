#!/usr/bin/env python3
"""Spell out, unit by unit, the alleles of chosen tandem repeat arrays in every genome.

  python3 scripts/samples/alleles.py OUT SITE --genomes genomes.tsv --work WORK --assemblies ASSEMBLIES [--genes genes.json]

OUT holds what place_genomes.py and loci.py wrote; SITE is the site's folder
(docs). ASSEMBLIES is the folder prepare.py wrote: each assembly as NAME.fa
with its samtools index, T2T-CHM13 among them under its name in genomes.tsv,
and on the strand the arrays were found on. (--fasta NAME=FILE names one
assembly's file where it lies elsewhere.)

The page shows, for every array of T2T-CHM13, how long the array at the same
place is in each genome. For the arrays chosen here it also shows what the
alleles are made of. For one array the sequence of each genome's partner
array is cut from its assembly, turned to T2T-CHM13's strand, and all are
spelled together by spell.py: laid along T2T-CHM13's unit, cut into units at
one shared place, one letter for each kind of unit in all genomes.

Which arrays:

  named    the repeat inside each gene of --genes (a file as tandem_check.py
           --genes writes it: gene, chromosome, start, end), found as the
           longest array there with the unit length tandem_check.py expects;
           and the array at each --place, such as the two loci of testdata/
  most     the arrays of which the haplotypes have most different lengths:
           the first --first of all, and for each family that the map
           describes the first --per-family. That is the order the page
           lists arrays in, so the arrays at the top of its list are spelled.
           An array that a control shows with another length or not at all,
           or of which one haplotype has over four times another's, is left
           out, as on the page.
  drawn    arrays drawn at random among those that differ between genomes
           (--random of them), so that the ordinary case is there too

An array is left out if it is over --longest bases in any genome: such an
array is a satellite, and its length is what the page shows.

For every array spelled, the 40 bases before T2T-CHM13's array and the 40
after it are also looked for around its partner in each genome, within 1,000
bases of the partner's ends. Where both are there, the bases between them are
the allele as the sequence has it, whatever bounds the detector gave the
array: a second measure of its length that does not rest on the detector.

Writes SITE/genomes/alleles/N.json and OUT/alleles.json, which build.py puts
into the page's data. Needs numpy and samtools.
"""
import argparse
import json
import os
import re
import random
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
import spell as SP  # noqa: E402
import tandem as T  # noqa: E402
import tandem_check as TC  # noqa: E402
from build import natural, read_genomes  # noqa: E402

COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
PER_FILE = 60
FLANK = 40                # bases of T2T-CHM13 on either side of an array that are looked for beside its partner in each genome
REACH = 1000              # how far beyond the partner's ends they are looked for


def once_in(text, flank):
    """Where the flank starts in text if it is there exactly once: the whole flank, or else one of its halves. None if not."""
    half = len(flank) // 2
    for piece, shift in ((flank, 0), (flank[:half], 0), (flank[half:], half)):
        at = text.find(piece)
        if at >= 0 and text.find(piece, at + 1) < 0:
            return at - shift
    return None


def sizes(fasta):
    with open(fasta + '.fai') as handle:
        return {f[0]: int(f[1]) for f in (line.split('\t') for line in handle)}


def cut(fasta, regions):
    """Sequences of many regions (record, start, end; 1-based, inclusive) from an indexed FASTA file, in the order asked."""
    if not regions:
        return []
    with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as handle:
        handle.write('\n'.join(f'{r}:{s}-{e}' for r, s, e in regions) + '\n')
        listed = handle.name
    try:
        out = subprocess.run(['samtools', 'faidx', fasta, '-r', listed], capture_output=True, text=True, check=True).stdout
    finally:
        os.remove(listed)
    seqs = [''.join(block.split('\n')[1:]).upper() for block in out.split('>')[1:]]
    if len(seqs) != len(regions):
        sys.exit(f'samtools gave {len(seqs)} sequences for {len(regions)} regions of {fasta}')
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('out', help='the folder place_genomes.py and loci.py wrote to')
    ap.add_argument('site', help="the site's folder (docs)")
    ap.add_argument('--genomes', required=True, help='the table of genomes, T2T-CHM13 first')
    ap.add_argument('--work', required=True, help='the folder the map was built in')
    ap.add_argument('--fasta', action='append', default=[], metavar='NAME=FILE', help='an assembly as a FASTA file with its samtools index')
    ap.add_argument('--assemblies', help='in place of --fasta for each: the folder prepare.py wrote, with NAME.fa and its index for every genome')
    ap.add_argument('--genes', help='genes and where they lie in T2T-CHM13, as tandem_check.py --genes writes them')
    ap.add_argument('--place', action='append', default=[], metavar='"NAME: WHAT=CHR:START-END"',
                    help='one more array to spell and to name on the page: the array of T2T-CHM13 that shares most with that stretch')
    ap.add_argument('--first', type=int, default=300, help='the arrays with most different lengths of all, as the page lists them first (default 300)')
    ap.add_argument('--per-family', type=int, default=12)
    ap.add_argument('--random', type=int, default=300)
    ap.add_argument('--longest', type=int, default=30_000)
    ap.add_argument('--seed', type=int, default=20261230)
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    listed = read_genomes(args.genomes)
    genomes = [g for g in listed if os.path.exists(os.path.join(args.out, g['name'] + '.arrays.npz'))
               and (g is listed[0] or os.path.exists(os.path.join(args.out, g['name'] + '.loci.npz')))]
    fasta = dict(f.split('=', 1) for f in args.fasta)
    if args.assemblies:
        for g in genomes:
            fasta.setdefault(g['name'], os.path.join(args.assemblies, g['name'] + '.fa'))
    missing = [g['name'] for g in genomes if not os.path.exists(fasta.get(g['name'], '') + '.fai')]
    if missing:
        sys.exit('no indexed FASTA file for: ' + ', '.join(missing))
    stage = genomes[0]['name']
    t = np.load(os.path.join(args.out, stage + '.arrays.npz'))
    t_records = [str(r) for r in t['records']]
    # the page's order of T2T's arrays: by chromosome in natural order, then by start (as build.py)
    chrom_order = sorted(range(len(t_records)), key=lambda r: natural(t_records[r]))
    rank = np.empty(len(t_records), np.int64)
    rank[chrom_order] = np.arange(len(t_records))
    order = np.lexsort((t['end'], t['start'], rank[t['rec']]))
    page_row = np.empty(len(order), np.int64)
    page_row[order] = np.arange(len(order))                      # for a row of the file, its row on the page
    n = len(order)
    others = []
    for g in genomes[1:]:
        a = np.load(os.path.join(args.out, g['name'] + '.arrays.npz'))
        z = np.load(os.path.join(args.out, g['name'] + '.loci.npz'))
        others.append((g, a, z, [str(r) for r in a['records']]))

    # ---- lengths of each array's partners, to choose by
    lengths = np.full((len(genomes), n), np.nan)
    lengths[0] = t['bp']
    for k, (g, a, z, _) in enumerate(others, 1):
        p = z['of_t2t_partner']
        has = p >= 0
        lengths[k, has] = a['bp'][p[has]]
    people = [k for k, g in enumerate(genomes) if g.get('role') != 'control']
    controls = [k for k, g in enumerate(genomes) if g.get('role') == 'control']
    have = np.sum(~np.isnan(lengths[people]), axis=0)
    lo, hi = np.nanmin(lengths[people], axis=0), np.nanmax(lengths[people], axis=0)
    # The page lists first the arrays of which the haplotypes have most different lengths, and leaves out those a control
    # (the same genome, read or assembled again) shows with another length or not at all. The same order is used here, so that
    # the arrays at the top of the page's list are the ones spelled.
    ordered = np.sort(lengths[people], axis=0)
    kinds = 1 + np.sum((np.diff(ordered, axis=0) != 0) & ~np.isnan(ordered[1:]), axis=0)
    doubted = np.zeros(n, bool)
    for k in controls:
        g, a, z, _ = others[k - 1]
        doubted |= (z['of_t2t_kind'] == 1) | (~np.isnan(lengths[k]) & (lengths[k] != lengths[0]))
    score = kinds * 1e7 + np.minimum(9_999_999, (hi - lo) / np.maximum(t['period'], 1))
    usable = (hi <= args.longest) & (hi <= 4 * lo) & ~doubted & (have >= max(2, (len(people) + 1) // 2))

    with open(os.path.join(args.work, 'units.layout.tsv')) as handle:
        head = handle.readline().rstrip('\n').split('\t')
        f = head.index('family')
        fam_map = np.array([int(line.split('\t')[f]) for line in handle])
    units = []
    with open(os.path.join(args.work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            units.append(line.rstrip('\n').rsplit('\t', 1)[1])
    fam = fam_map[t['unit']]
    groups = json.load(open(os.path.join(args.work, 'groups.json')))

    chosen = {}                                                   # row of the file -> why
    if args.genes:
        where = json.load(open(args.genes))
        for gene, (length, what, unit) in sorted(TC.GENES.items()):
            if gene not in where:
                continue
            chrom, g0, g1 = where[gene][:3]
            if chrom not in t_records:
                continue
            inside = np.flatnonzero((t['rec'] == t_records.index(chrom)) & (t['start'] >= g0) & (t['end'] <= g1) & (t['period'] == length))
            if unit:
                same = [i for i in inside if units[t['unit'][i]] == T.canonical(unit)]
                inside = np.array(same, np.int64) if same else inside
            if len(inside):
                i = int(inside[np.argmax(t['bp'][inside])])
                chosen[i] = f'{gene}: {what}'
    for place in args.place:
        why, _, where_ = place.rpartition('=')
        m = re.fullmatch(r'(\w+):(\d+)-(\d+)', where_.replace(',', ''))
        if not why or not m or m.group(1) not in t_records:
            sys.exit(f'--place {place}: give it as "NAME: what it is=chr21:43867138-43869465", in T2T-CHM13\'s coordinates')
        p0, p1 = int(m.group(2)), int(m.group(3))
        inside = np.flatnonzero((t['rec'] == t_records.index(m.group(1))) & (t['start'] <= p1) & (t['end'] >= p0))
        if not len(inside):
            sys.exit(f'--place {place}: T2T-CHM13 has no array there')
        overlap = np.minimum(t['end'][inside], p1) - np.maximum(t['start'][inside], p0)
        chosen[int(inside[np.argmax(overlap)])] = why
    named = len(chosen)
    pool = np.flatnonzero(usable & (hi > lo))
    for i in pool[np.argsort(-score[pool], kind='stable')][:args.first]:
        chosen.setdefault(int(i), '')
    first = len(chosen) - named
    for e in groups['families']:
        mine = np.flatnonzero((fam == e['id']) & usable & (hi > lo))
        for i in mine[np.argsort(-score[mine], kind='stable')][:args.per_family]:
            chosen.setdefault(int(i), '')
    by_family = len(chosen) - named - first
    rng = random.Random(args.seed)
    pool = pool.tolist()
    for i in rng.sample(pool, min(args.random, len(pool))):
        chosen.setdefault(int(i), '')
    rows = sorted(chosen, key=lambda i: page_row[i])
    say(f'{len(rows):,} arrays chosen: {named} in named genes, the {first:,} with most different lengths of all, {by_family:,} more with most in their family, '
        f'{len(rows) - named - first - by_family:,} drawn at random')

    # ---- the sequences
    texts = {i: [None] * len(genomes) for i in rows}
    notes = {i: [''] * len(genomes) for i in rows}
    places = {i: [''] * len(genomes) for i in rows}              # where the allele lies in its own assembly: record:first-last, and - if it was turned
    got = cut(fasta[stage], [(t_records[t['rec'][i]], int(t['start'][i]), int(t['end'][i])) for i in rows])
    for i, s in zip(rows, got):
        texts[i][0] = s
        places[i][0] = f'{t_records[t["rec"][i]]}:{int(t["start"][i]):,}-{int(t["end"][i]):,}'
    # the bases beside each array in T2T-CHM13, to look for beside its partners
    t_size = sizes(fasta[stage])
    edged = [i for i in rows if int(t['start'][i]) > FLANK and int(t['end'][i]) + FLANK <= t_size[t_records[t['rec'][i]]]]
    before = dict(zip(edged, cut(fasta[stage], [(t_records[t['rec'][i]], int(t['start'][i]) - FLANK, int(t['start'][i]) - 1) for i in edged])))
    after = dict(zip(edged, cut(fasta[stage], [(t_records[t['rec'][i]], int(t['end'][i]) + 1, int(t['end'][i]) + FLANK) for i in edged])))
    between = {i: [None] * len(genomes) for i in rows}           # bases between those flanks in each genome, where both are found
    for i in edged:
        between[i][0] = int(t['bp'][i])
    flanks = {'bases_either_side': FLANK, 'looked_for_within': REACH, 'alleles': 0, 'both_found': 0, 'as_long_as_the_array_to_within_a_unit': 0}
    for k, (g, a, z, records) in enumerate(others, 1):
        # a record named by an accession says nothing to a reader: the chromosome orient.py laid it on is put before it
        chromosome = {}
        turned = os.path.join(args.assemblies or '', g['name'] + '.turned.tsv')
        if os.path.exists(turned):
            with open(turned) as handle:
                col = {c: i for i, c in enumerate(handle.readline().rstrip('\n').split('\t'))}
                for line in handle:
                    f = line.rstrip('\n').split('\t')
                    if len(f) > col['chromosome'] and f[col['chromosome']].startswith('chr') and f[col['chromosome']].lower() not in f[0].lower():
                        chromosome[f[0]] = f[col['chromosome']] + ', '
        want, owner = [], []
        for i in rows:
            p, kind = int(z['of_t2t_partner'][i]), int(z['of_t2t_kind'][i])
            if p < 0:
                notes[i][k] = 'no array here' if kind == 1 else 'not tied'
                continue
            want.append((records[a['rec'][p]], int(a['start'][p]), int(a['end'][p])))
            owner.append((i, int(z['turn'][p]) or 1, kind))
        for (i, turn, kind), s, (record, begins, ends) in zip(owner, cut(fasta[g['name']], want), want):
            texts[i][k] = s if turn > 0 else s.translate(COMPLEMENT)[::-1]
            notes[i][k] = {2: '', 3: 'a unit alike', 4: 'read another way'}[kind]
            places[i][k] = f'{chromosome.get(record, "")}{record}:{begins:,}-{ends:,}' + ('' if turn > 0 else ', turned round')
        g_size = sizes(fasta[g['name']])
        near = [(i, turn, record, max(1, begins - REACH), min(g_size[record], ends + REACH)) for (i, turn, _), (record, begins, ends) in zip(owner, want) if i in before]
        for (i, turn, _, _, _), s in zip(near, cut(fasta[g['name']], [(record, first, last) for _, _, record, first, last in near])):
            if turn < 0:
                s = s.translate(COMPLEMENT)[::-1]
            left, right = once_in(s, before[i]), once_in(s, after[i])
            flanks['alleles'] += 1
            if left is not None and right is not None and right >= left + FLANK:
                between[i][k] = right - left - FLANK
                flanks['both_found'] += 1
                flanks['as_long_as_the_array_to_within_a_unit'] += abs(between[i][k] - len(texts[i][k])) < int(t['period'][i])
        say(f'{g["name"]}: {len(want):,} alleles cut')

    # ---- spelled together
    folder = os.path.join(args.site, 'genomes', 'alleles')
    os.makedirs(folder, exist_ok=True)
    for old in os.listdir(folder):
        if old.endswith('.json'):
            os.remove(os.path.join(folder, old))
    index, block, written, skipped = {}, {}, 0, 0
    for i in rows:
        unit = units[t['unit'][i]]
        if len(texts[i][0]) * len(unit) > 60_000_000:
            skipped += 1
            continue
        # the map's name for a unit is on whichever strand reads first; the array may be on the other
        fwd = T.wrap_align(texts[i][0], unit, T.LOOSE)[0]
        rev_unit = unit.translate(COMPLEMENT)[::-1]
        if T.wrap_align(texts[i][0], rev_unit, T.LOOSE)[0] > fwd:
            unit = rev_unit
        asked = [k for k in range(len(genomes)) if texts[i][k]]
        cut_unit, spelled, alphabet = SP.spell_together(unit, [texts[i][k] for k in asked])
        letters = {u: j for j, (_, u, _) in enumerate(alphabet)}
        alleles = []
        for k, g in enumerate(genomes):
            entry = {'label': g['label'], 'bp': len(texts[i][k]) if texts[i][k] else 0, 'note': notes[i][k], 'at': places[i][k]}
            if between[i][k] is not None:
                entry['between'] = between[i][k]
            if k in asked and spelled[asked.index(k)] is not None:
                s = spelled[asked.index(k)]
                entry.update(units=[letters[u] for u in s['units']], head=len(s['head']) + s['start'], tail=len(s['tail']) + len(texts[i][k]) - s['end'])
            alleles.append(entry)
        row = int(page_row[i])
        block[row] = {'unit': cut_unit, 'why': chosen[i], 'alphabet': [[letter, u, c] for letter, u, c in alphabet], 'alleles': alleles}
        index[row] = written
        if len(block) == PER_FILE:
            with open(os.path.join(folder, f'{written}.json'), 'w') as handle:
                json.dump(block, handle, separators=(',', ':'))
            block, written = {}, written + 1
    if block:
        with open(os.path.join(folder, f'{written}.json'), 'w') as handle:
            json.dump(block, handle, separators=(',', ':'))
        written += 1
    summary = {'arrays': len(index), 'in_named_genes': named, 'with_most_lengths_of_all': first, 'with_most_lengths_in_their_family': by_family,
               'drawn_at_random': len(rows) - named - first - by_family,
               'left_out_as_too_large_to_lay_out': skipped, 'per_family': args.per_family, 'longest': args.longest, 'files': written, 'flanks': flanks,
               'named': {str(int(page_row[i])): why for i, why in chosen.items() if why and int(page_row[i]) in index}, 'index': index}
    with open(os.path.join(args.out, 'alleles.json'), 'w') as handle:
        json.dump(summary, handle, separators=(',', ':'))
    say(f'{len(index):,} arrays spelled in {written} files; {skipped} left out as too large')


if __name__ == '__main__':
    main()
