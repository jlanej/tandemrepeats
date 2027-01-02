#!/usr/bin/env python3
"""Count again, from the files the page fetches, what build.py says it put into them.

  python3 scripts/samples/check.py docs/genomes

build.py counts from the tables of arrays and then packs columns for the
page. This script unpacks the columns as the page does and counts again by
other code: for each genome, how many arrays of T2T-CHM13 have an array at
their place, with the same unit, of the same length; how many of its arrays
have no partner in T2T-CHM13, and how many of those lie between two ties; and
the bases in its arrays. Each count is set
beside the one in meta.json, and beside the one figure.R wrote if it has run
(genomes_recount.tsv). A line that does not agree is marked WRONG and the
script ends with an error.

The gaps of the assemblies are not in the columns, only in meta.json: for
those the script adds up each genome's runs of N from its list of runs, and
works out again what the haplotypes with no run of N hold of the satellite
the page starts with and how many runs lie on the short arms of chr13, chr14,
chr15, chr21 and chr22, and sets each beside what meta.json says in its
summary.

Needs numpy.
"""
import gzip
import json
import os
import sys

import numpy as np

KINDS = {'u8': np.uint8, 'u16': np.uint16, 'u32': np.uint32, 'i16': np.int16, 'i32': np.int32, 'f32': np.float32}


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__.strip())
    folder = sys.argv[1]
    meta = json.load(open(os.path.join(folder, 'meta.json')))

    def column(name):
        with open(os.path.join(folder, name + '.bin'), 'rb') as handle:
            return np.frombuffer(gzip.decompress(handle.read()), KINDS[meta['columns'][name]])

    t_bp = column('t_bp').astype(np.int64)
    wrong = 0

    def need(what, mine, theirs):
        nonlocal wrong
        ok = mine == theirs
        wrong += not ok
        print(('  ok    ' if ok else '  WRONG ') + f'{what}: {mine:,}' + ('' if ok else f', where meta.json has {theirs:,}'))

    need('arrays of T2T-CHM13', len(t_bp), meta['n'])
    need('their lengths added up', int(t_bp.sum()), meta['genomes'][0]['bases_summed'])
    recount = {}
    path = os.path.join(folder, 'genomes_recount.tsv')
    if os.path.exists(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            for line in handle:
                row = dict(zip(head, line.rstrip('\n').split('\t')))
                recount[row['genome']] = row
    for g, e in enumerate(meta['genomes']):
        if g == 0:
            continue
        print(e['label'])
        d = column(f'd{g}').astype(np.int64)
        k = column(f'k{g}') & 7                  # the kind; one more bit says the partner lies in a stretch turned round
        far = column(f'far{g}').astype(np.int64)
        d = d.copy()
        d[far[:len(far) // 2]] = far[len(far) // 2:]
        o = e['of_t2t']
        paired = k >= 2
        need('arrays of T2T-CHM13 with an array at their place', int(paired.sum()), o['same_unit'] + o['unit_alike'] + o['read_another_way'])
        need('with the same unit', int((k == 2).sum()), o['same_unit'])
        need('of the same length', int((paired & (d == 0)).sum()), o['same_length'])
        need('with no array at their place', int((k == 1).sum()), o['nothing_at_its_place'])
        need('not tied', int((k == 0).sum()), o['not_tied'])
        extras = column(f'x{g}b').astype(np.int64)
        need('its arrays that have no partner in T2T-CHM13', len(extras), e['own']['nothing_at_its_place'] + e['own']['not_tied'])
        flags = column(f'x{g}f')
        need('of those, between two ties: where T2T-CHM13 has no array', int(((flags & 4) != 0).sum()), e['own']['nothing_at_its_place'])
        if e.get('no_partner', {}).get('looked_at'):
            need('of those, read in the sequence of T2T-CHM13', int((((flags >> 3) & 3) > 0).sum()), e['no_partner']['looked_at'])
            need('of those, the repeat hardly there', int((((flags >> 3) & 3) == 3).sum()), e['no_partner']['hardly_there'])
        if 'turned' in e:
            need('pairs in a stretch that runs the other way', int(((column(f'k{g}') >> 3) & 1).sum()), e['turned']['pairs'])
        need('bases in its arrays, lengths added up', int((t_bp + d)[paired].sum() + extras.sum()), e['bases_summed'])
        r = recount.get(e['label'])
        if r:
            need('pairs, as figure.R counts them', int(paired.sum()), int(r['pairs']))
            need('pairs of another length, as figure.R counts them', int((paired & (d != 0)).sum()), int(r['differ']))
    gaps = meta['measured'].get('gaps')
    if gaps:
        print('the gaps of the assemblies')
        by_label = {e['label']: e for e in meta['genomes']}
        for e in meta['genomes']:
            if 'gaps' not in e:
                continue
            need(f'{e["label"]}: runs of N', len(e['gaps']), e['runs_of_n'])
            need(f'{e["label"]}: bases of N, the runs added up by their ends', sum(r['end'] - r['start'] + 1 for r in e['gaps']), e['bases_of_n'])
        people = meta['measured']['people']
        need('bases of N over the haplotypes, as the summary has them', sum(gaps['bases_of_n_people']), sum(by_label[x]['bases_of_n'] for x in people))
        none = [x for x in people if by_label[x]['bases_of_n'] == 0]
        need('haplotypes with no run of N', len(none), len(gaps['people_with_none']))
        sat = gaps.get('satellite')
        if sat:
            fam = next(f for f in meta['measured']['families'] if f['id'] == sat['family'])
            held = [b for x, b in zip(people, fam['bases_people_1_to_22']) if x in none]
            need(f'the least of {sat["label"]} in a haplotype with no run of N, chromosomes 1 to 22', min(held), sat['bases_people_with_none_1_to_22'][0])
            need(f'the most of {sat["label"]} in a haplotype with no run of N, chromosomes 1 to 22', max(held), sat['bases_people_with_none_1_to_22'][1])
        arms = gaps.get('short_arms')
        if arms:
            on = [[r for r in by_label[x]['gaps'] if r['short_arm']] for x in people]
            need('runs of N on the short arms of the five chromosomes, over the haplotypes', sum(len(runs) for runs in on), sum(arms['runs_of_n_people']))
            need('their bases of N', sum(r['bases'] for runs in on for r in runs), sum(arms['bases_of_n_people']))
    if wrong:
        sys.exit(f'{wrong} count{"" if wrong == 1 else "s"} do not agree')
    print('every count agrees')


if __name__ == '__main__':
    main()
