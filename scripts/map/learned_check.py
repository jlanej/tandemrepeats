#!/usr/bin/env python3
"""Count again the numbers of "What we learned", by code that shares nothing with the build.

  python3 scripts/map/learned_check.py WORK SITE [--second OTHER] [--readme README.md]

WORK      the folder the map was built in. Read from it: map.arrays.tsv (the table behind the map, one row for each array),
          units.tsv, satellites.json, and tracks/ (the RepeatMasker and centromere satellite tracks as tracks.py fetched them)
SITE      the site as page.py wrote it (docs). Read from it: index.html, whose section is the text that is checked;
          repeat_map/README.md, which has to hold the same words; data/meta.json for the lengths of the chromosomes; and of the
          page of more genomes genomes.html, genomes/meta.json and the columns that page fetches (genomes/*.bin)
--second  the folder of the map made a second time, as twice.py takes it: its units.tsv and its units.layout.tsv. Without it the
          units that are in another family on that map are not counted, and the script says so
--readme  the README at the top of the repository, whose marked passage has to hold the same words (default: the one two
          folders above this script; "" to leave it out)

The sentences are read from the page itself, each with a pattern of its own, so a sentence that was reworded stops the script:
that is meant. For each number the script prints what it counted; where the page says something else the line is marked WRONG and
the script ends with an error.

What each number is counted from:

  point 1   the satellites: the centromere satellite track and the arrays of the table, family by family. The share the page
            gives is of a satellite's bases that lie inside arrays of the family. Where arrays of two families overlap that
            counts a base for both, so the share is also printed with such a base given to one array only, the first to reach it.
            Arrays with a short unit: the table. Units in another family on the second map: the units of the two maps and
            their families, matched as the page says
  point 2   the table; and for the Alu that landed inside another the RepeatMasker track, record by record
  point 3   the table, and the RepeatMasker track for the pieces of LTR12
  points 4 and 5   the columns the page of more genomes fetches, unpacked as that page unpacks them
  point 6   NOT counted again. The units that are not on the map, the bases of a family in each genome and the runs of N in
            the assemblies are not in those columns, so the numbers are only set beside the counts in genomes/meta.json
  pointers  the table. The shift at which HSat1B repeats is only set beside satellites.json

The table's labels are taken as the table has them: which element an array lies in, which gene, what the centromere annotation
has there. What is counted again is the counting, not the labelling.

Needs numpy.
"""
import argparse
import bisect
import csv
import gzip
import html
import json
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# the families the section speaks of, by the names the map gives them (names.tsv)
FINGERS = 'zinc fingers: 84-base unit in genes'
HSAT = 'HSat2 and HSat3 (units built from AATGG)'
WHOLE_ALU = 'Alu: a whole element as the unit'
CUT_ALU = ('Alu: the left half as the unit', 'Alu: the right half as the unit')       # a family's name begins with one of these
TELOMERE = 'AACCCT'                                  # the repeat of chromosome ends, as units.tsv writes it
SATELLITES = {'hor': 'alpha satellite in higher-order repeats', 'hsat2': 'HSat2', 'hsat3': 'HSat3'}    # the track's kinds, as the page says them
UNIT_CLASSES = ((20, 39), (40, 99), (100, 199), (200, 100000))      # "units as long": the classes of unit length the page sets beside each other
NEAR = 30                                            # bases: how near two pieces of an Alu must lie, on the genome and along the element
NEAR_END = 20_000                                    # bases: nearer than this to a chromosome end is "at the end"
KINDS = {'u8': np.uint8, 'u16': np.uint16, 'u32': np.uint32, 'i16': np.int16, 'i32': np.int32, 'f32': np.float32}
WORDS = ('none', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten')

wrong = agreed = left_out = 0


def show(v):
    if isinstance(v, (tuple, list)):
        return ', '.join(show(x) for x in v)
    if isinstance(v, bool):
        return 'yes' if v else 'no'
    return f'{v:,}' if isinstance(v, int) else str(v)


def need(what, said, counted, detail=''):
    """One line for one number or statement: what was counted, and whether the page says the same."""
    global wrong, agreed
    ok = said == counted
    wrong += not ok
    agreed += ok
    print(('  ok    ' if ok else '  WRONG ') + f'{what}: {show(counted)}' + (f' ({detail})' if detail else '') + ('' if ok else f'; the page says {show(said)}'))


def read_off(what, said, there, where):
    """A number that is not counted again, only set beside a file."""
    global wrong, left_out
    ok = said == there
    wrong += not ok
    left_out += ok
    print(('  --    ' if ok else '  WRONG ') + f'{what}: {show(there)}; read off {where}, not counted again' + ('' if ok else f'; the page says {show(said)}'))


def plain(fragment):
    """The words of a piece of the page, as a reader sees them."""
    text = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', fragment))).strip()
    return re.sub(r' ([,.;:)])', r'\1', re.sub(r'\( ', '(', text))


def plain_markdown(text):
    text = re.sub(r'\[([^\]]+)\]\([^)]+\)', r'\1', text)
    text = re.sub(r'^#+ ', '', text, flags=re.M)
    text = re.sub(r'^\d+\. ', '', text, flags=re.M)
    return re.sub(r'\s+', ' ', text.replace('**', '').replace('`', '')).strip()


def merged(stretches):
    out = []
    for a, b in sorted(stretches):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def shared(x, y):
    """The bases two merged lists of stretches have in common."""
    i = j = total = 0
    while i < len(x) and j < len(y):
        lo, hi = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if hi > lo:
            total += hi - lo
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    return total


def each_once(groups):
    return sum(b - a for stretches in groups.values() for a, b in merged(stretches))


def number(text):
    return int(text.replace(',', ''))


def whole(x):
    return f'{x:.0f}'


def track(folder, name, chrom, *fields):
    """The rows of one track on one chromosome, as tracks.py wrote them (a header line, then tab-separated rows): the fields asked for."""
    with gzip.open(os.path.join(folder, f'{name}.{chrom}.tsv.gz'), 'rt') as handle:
        head = handle.readline().rstrip('\n').split('\t')
        at = [head.index(f) for f in fields]
        for line in handle:
            row = line.rstrip('\n').split('\t')
            yield [row[k] for k in at]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('site', help='the site as page.py wrote it (docs)')
    ap.add_argument('--second', metavar='OTHER', help='the folder of the map made a second time, as twice.py takes it; without it the units in another family on that map are not counted')
    ap.add_argument('--readme', default=os.path.join(HERE, '..', '..', 'README.md'),
                    help='the README at the top of the repository, whose marked passage has to hold the page\'s words (default: the one two folders above this script; "" to leave it out)')
    args = ap.parse_args()
    global left_out
    tracks = os.path.join(args.work, 'tracks')

    # ---------------------------------------------------------------- the section's words, in the page, the write-up and the README
    page = open(os.path.join(args.site, 'index.html')).read()
    if '<h2 id="learned">' not in page:
        sys.exit('the page has no section "What we learned"')
    section = page[page.index('<h2 id="learned">'):]
    section = section[:section.index('<h2', 10)]
    said = plain(section)

    def sentence(pattern):
        found = re.search(pattern, said)
        if not found:
            sys.exit('"What we learned" no longer has the sentence this script reads with: ' + pattern[:150])
        return found

    print(f'What we learned: {len(said.split())} words on the page')
    written = open(os.path.join(args.site, 'repeat_map', 'README.md')).read()
    written = written[written.index('## What we learned'):]
    written = written[:written.index('\n## ', 5)]
    need('the write-up has the page\'s words', True, plain_markdown(written) == said)
    texts = [('the write-up', written)]
    if args.readme:
        front = open(args.readme).read()
        start = front.index('<!--map:learned-->') + len('<!--map:learned-->')
        passage = front[start:front.index('<!--/map-->', start)]
        need('the README at the top has the page\'s words', True, 'What we learned ' + plain_markdown(passage) == said)
        texts.append(('the README at the top', passage))
    links = set(re.findall(r'href="([^"]+)"', section))
    for name, text in texts:                                   # a link of the page is written out in full there: the page's address, then the link
        theirs = set(re.findall(r'\]\(([^)]+)\)', text))
        need(f'the links of {name} are the page\'s, written out in full', True,
             len(theirs) == len(links) and all(any(t == h or t.endswith('/' + h) for t in theirs) for h in links), f'{len(links)} links')
    other_page = open(os.path.join(args.site, 'genomes.html')).read() if os.path.exists(os.path.join(args.site, 'genomes.html')) else ''
    dead = [h for h in links if (h.startswith('#') and f'id="{h[1:]}"' not in page) or (h.startswith('genomes.html#') and f'id="{h.split("#")[1]}"' not in other_page)]
    need('links of the section that lead nowhere', 0, len(dead), f'of {len(links)}')

    # ---------------------------------------------------------------- one pass over the table behind the map
    units = []
    with open(os.path.join(args.work, 'units.tsv')) as handle:
        handle.readline()
        for line in handle:
            units.append(line.rstrip('\n').rsplit('\t', 1)[1])
    family_of_unit, arrays_of_unit = {}, Counter()
    spans = defaultdict(list)                                  # chromosome -> every array
    two, two_alu = defaultdict(list), defaultdict(list)        # arrays of under three copies over two or more pieces of one class of element
    n_two = n_two_alu = 0
    by_family = defaultdict(lambda: defaultdict(list))         # chromosome -> family -> its arrays
    name_of = {}
    in_ltr12, cut_alu, whole_alu_units = [], defaultdict(list), []
    fingers, hsat_arrays, telomere = [], [], []
    by_class = Counter()                                       # (class of unit length, in coding sequence or not, zinc finger or not) -> arrays
    longest_unit = 0
    with open(os.path.join(args.work, 'map.arrays.tsv'), newline='') as handle:
        for r in csv.DictReader(handle, delimiter='\t', quoting=csv.QUOTE_NONE):
            chrom, a, b, period, family = r['name'], int(r['start']) - 1, int(r['end']), int(r['period']), int(r['family'])
            unit = int(r['unit'])
            family_of_unit[unit] = family
            arrays_of_unit[unit] += 1
            name_of[family] = r['family_name']
            spans[chrom].append((a, b))
            by_family[chrom][family].append((a, b))
            longest_unit = max(longest_unit, period)
            if int(r['element_relation']) == 2 and float(r['copies']) < 3:
                n_two += 1
                two[chrom].append((a, b))
                if r['repeatmasker_kind'] == 'Alu':
                    n_two_alu += 1
                    two_alu[chrom].append((a, b))
            if int(r['element_relation']) == 1 and r['element'] == 'LTR12':
                in_ltr12.append((chrom, a, b))
            if r['family_name'].startswith(CUT_ALU):
                cut_alu[chrom].append((a, b, r['family_name'], period))
            if r['family_name'] == WHOLE_ALU:
                whole_alu_units.append(period)
            mine = r['family_name'] == FINGERS
            if mine:
                fingers.append(r)
            if r['family_name'] == HSAT:
                hsat_arrays.append(r['censat'])
            if units[unit] == TELOMERE:
                telomere.append((chrom, a, b))
            for k, (lo, hi) in enumerate(UNIT_CLASSES):
                if lo <= period <= hi:
                    by_class[(k, int(r['gene_part']) == 2, mine)] += 1
    arrays = sum(arrays_of_unit.values())
    for name in (FINGERS, HSAT, WHOLE_ALU):
        if name not in name_of.values():
            sys.exit(f'the table has no family called "{name}"')

    # ---------------------------------------------------------------- point 1
    print('Point 1')
    m = sentence(r'Long units form tight islands that match annotated satellites and transposable elements, with no annotation used: of the (\w+) largest satellites, '
                 r'alpha satellite in higher-order repeats lies ([\d.]+)% in one family, and HSat2 \(([\d.]+)%\) and HSat3 \(about nine tenths\) lie together in another\. '
                 r'Short units form one mass whose families shade into one another, and (\d+)% of arrays have a unit of (\d+) bases or under\. '
                 r'Made again from the table the detector wrote before one change to its code, the map has ([\d.]+)% of units under (\d+) bases in another family, '
                 r'([\d.]+)% of those of (\d+) or more\.')
    kinds = defaultdict(lambda: defaultdict(list))             # the track's kind -> chromosome -> its stretches
    for chrom in sorted(spans):
        for start, end, kind in track(tracks, 'censat', chrom, 'start', 'end', 'kind'):
            kinds[kind][chrom].append((int(start), int(end)))
    kinds = {kind: {chrom: merged(v) for chrom, v in by.items()} for kind, by in kinds.items()}
    bases = {kind: sum(b - a for v in by.values() for a, b in v) for kind, by in kinds.items()}
    largest = sorted((k for k in kinds if k != 'ct'), key=lambda k: -bases[k])[:3]         # ct is the stretch between satellites, not one of them
    need('the three satellites of the centromere annotation with most bases', sorted(SATELLITES.values()), sorted(SATELLITES.get(k, k) for k in largest),
         ', '.join(f'{bases[k] / 1e6:.1f} Mb' for k in sorted(largest, key=lambda k: SATELLITES.get(k, k))))
    first_owner = {}                                           # chromosome -> family -> the bases of which its array is the first to reach
    for chrom, by in by_family.items():
        owned, reach = defaultdict(list), 0
        for a, b, f in sorted((a, b, f) for f, v in by.items() for a, b in v):
            if b > reach:
                owned[f].append([max(a, reach), b])
                reach = b
        first_owner[chrom] = owned
    held = {}
    for kind in largest:
        every, one = Counter(), Counter()
        for chrom, stretches in kinds[kind].items():
            for f, v in by_family[chrom].items():
                if f > 0:
                    every[f] += shared(merged(v), stretches)
            for f, v in first_owner[chrom].items():
                if f > 0:
                    one[f] += shared(v, stretches)                 # these stretches do not overlap and are in order
        f = every.most_common(1)[0][0]
        held[kind] = (f, every[f] / bases[kind], one.most_common(1)[0][0], one.most_common(1)[0][1] / bases[kind])
    if set(largest) == set(SATELLITES):
        for kind, group in (('hor', 2), ('hsat2', 3)):
            f, share, f1, share1 = held[kind]
            need(f'{SATELLITES[kind]}: % of its bases that lie inside arrays of one family', m.group(group), f'{100 * share:.1f}',
                 f'"{name_of[f]}"; {100 * share1:.1f}% if a base under several arrays is of the first of them only')
        f, share, f1, share1 = held['hsat3']
        need('HSat3 in one family: about nine tenths, 85 to 95% by either rule', True, 0.85 <= min(share, share1) and max(share, share1) <= 0.95,
             f'{100 * share:.1f}% of its bases lie inside arrays of "{name_of[f]}"; {100 * share1:.1f}% if a base under several arrays is of the first of them only')
        need('HSat2 and HSat3 lie in one family, alpha satellite in another, by either rule', (True, True),
             (held['hsat2'][0] == held['hsat3'][0] != held['hor'][0], held['hsat2'][2] == held['hsat3'][2] != held['hor'][2]))
    need('how many satellites the sentence speaks of', m.group(1), WORDS[len(largest)])
    short = sum(n for u, n in arrays_of_unit.items() if len(units[u]) <= int(m.group(5)))
    need(f'arrays with a unit of {m.group(5)} bases or under, %', m.group(4), whole(100 * short / arrays), f'{short:,} of {arrays:,}')
    if args.second:
        # Each family of the second map is matched with the family of this map that holds most of its units, among the units that
        # are in a family on both; a unit is in another family when it is not in the family matched with its own.
        other_family = {}
        with open(os.path.join(args.second, 'units.layout.tsv')) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            for line in handle:
                f = line.rstrip('\n').split('\t')
                other_family[int(f[head.index('unit')])] = int(f[head.index('family')])
        here = {seq: k for k, seq in enumerate(units)}
        both = []                                              # (its family there, its family here, the length of the unit)
        with open(os.path.join(args.second, 'units.tsv')) as handle:
            handle.readline()
            for line in handle:
                f = line.rstrip('\n').split('\t')
                k = here.get(f[-1])
                if k is not None and other_family.get(int(f[0]), 0) > 0 and family_of_unit.get(k, 0) > 0:
                    both.append((other_family[int(f[0])], family_of_unit[k], len(f[-1])))
        votes = defaultdict(Counter)
        for there, mine, _ in both:
            votes[there][mine] += 1
        matched = {there: min(c, key=lambda f: (-c[f], f)) for there, c in votes.items()}
        for what, lo, hi, group in ((f'units under {m.group(7)} bases', 1, int(m.group(7)) - 1, 6), (f'units of {m.group(9)} bases or more', int(m.group(9)), 10 ** 9, 8)):
            mine = [(t, h) for t, h, n in both if lo <= n <= hi]
            moved = sum(1 for t, h in mine if matched[t] != h)
            need(f'{what} in another family on the map made again, %', m.group(group), f'{100 * moved / len(mine):.1f}', f'{moved:,} of {len(mine):,} in a family on both maps')
    else:
        left_out += 2
        print('  --    units in another family on the map made again: not counted, since no second map was given (--second)')

    # ---------------------------------------------------------------- point 2
    print('Point 2')
    m = sentence(r'About (\d+)% of the bases in arrays are not what people mean by a tandem repeat but two copies, or parts, of one kind of transposable element side by side, mostly Alu\. '
                 r'In (\d+)% of the ([\d,]+) arrays with half an Alu as the unit, RepeatMasker has part of an Alu, a whole Alu, then the rest of the first: one Alu landed inside another\.')
    two_bases, all_bases, alu_bases = each_once(two), each_once(spans), each_once(two_alu)
    need('bases in arrays of under three copies that lie over two or more pieces of one class of element, % of the bases in arrays', m.group(1), whole(100 * two_bases / all_bases),
         f'{two_bases:,} of {all_bases:,}, each base once; {n_two:,} arrays')
    need('mostly Alu, by arrays and by bases', (True, True), (2 * n_two_alu > n_two, 2 * alu_bases > two_bases), f'{n_two_alu:,} of {n_two:,} arrays, {alu_bases:,} of {two_bases:,} bases')
    # An array of these families lies over two records of Alu on one strand. Read along the element, they are the left part of an
    # Alu and then a whole one, or a whole one and then the right part. The Alu landed inside another where the record beyond the
    # whole one is the other part of the cut one: on the same strand, within NEAR bases, going on where the cut part stopped.
    part = lambda r: 'whole' if r[4] - r[3] >= 230 else 'left' if r[4] <= 190 else 'right' if r[3] >= 90 else 'middle'      # noqa: E731
    seen = n_cut = 0
    cut_units = defaultdict(list)
    pieces = {}                                                # chromosome -> the records of LTR12, for point 3
    for chrom in sorted(spans):
        alus, pieces[chrom] = [], []
        for start, end, strand, name, its_class, rep_start, rep_end in track(tracks, 'rmsk', chrom, 'start', 'end', 'strand', 'name', 'class', 'rep_start', 'rep_end'):
            if its_class == 'SINE/Alu':
                alus.append((int(start), int(end), strand, int(rep_start), int(rep_end)))
            elif name == 'LTR12':
                pieces[chrom].append((int(start), int(end)))
        mine = cut_alu.get(chrom, [])
        if not mine:
            continue
        alus.sort()
        starts = [r[0] for r in alus]
        longest = max(r[1] - r[0] for r in alus)
        for a, b, family, period in mine:
            n_cut += 1
            cut_units[family].append(period)
            over = [k for k in range(bisect.bisect_left(starts, a - longest), bisect.bisect_left(starts, b)) if min(b, alus[k][1]) - max(a, alus[k][0]) >= 30]
            if len(over) != 2 or alus[over[0]][2] != alus[over[1]][2]:
                continue
            forward = alus[over[0]][2] == '+'
            first, second = (over[0], over[1]) if forward else (over[1], over[0])
            parts = (part(alus[first]), part(alus[second]))
            if parts == ('left', 'whole'):
                k, cut, full = second + (1 if forward else -1), first, second          # the record beyond the whole Alu
            elif parts == ('whole', 'right'):
                k, cut, full = first - (1 if forward else -1), second, first           # the record before it
            else:
                continue
            if not 0 <= k < len(alus) or alus[k][2] != alus[cut][2]:
                continue
            gap = alus[k][0] - alus[full][1] if k > full else alus[full][0] - alus[k][1]
            along = alus[k][3] - alus[cut][4] - 1 if parts[0] == 'left' else alus[cut][3] - alus[k][4] - 1      # where one part stops and the other goes on, along the element
            seen += -NEAR <= gap <= NEAR and abs(along) <= NEAR
    need('arrays whose family has a cut Alu beside a whole one as the unit', number(m.group(3)), n_cut, f'{len(cut_units)} families')
    need('of those, the other part of the cut Alu lies beyond the whole one, %', m.group(2), whole(100 * seen / n_cut), f'{seen:,} of {n_cut:,}')
    halves = sorted(statistics.median(v) / statistics.median(whole_alu_units) for v in cut_units.values())
    need('the unit of each of those families is about half an Alu: 0.4 to 0.6 of the unit of the family of whole Alus', True, 0.4 <= halves[0] and halves[-1] <= 0.6,
         ', '.join(f'{x:.2f}' for x in halves))

    # ---------------------------------------------------------------- point 3
    print('Point 3')
    m = sentence(r'(\d+)% of LTR12 pieces hold an array\. One family of (\d+)-base units is the C2H2 zinc finger: '
                 r'([\d,]+) of its ([\d,]+) arrays lie in the coding sequence of ([\d,]+) genes \(about (\d+) would at the rate of other arrays with units as long\), '
                 r'and RepeatMasker names (none|[\d,]+)\.')
    holding = set()
    for chrom, a, b in in_ltr12:                               # an array that lies inside one piece: the piece holds nine tenths of it or more
        for x, y in pieces[chrom]:
            if 10 * (min(b, y) - max(a, x)) >= 9 * (b - a):
                holding.add((chrom, x, y))
                break
    n_pieces = sum(len(v) for v in pieces.values())
    need('pieces of LTR12 that hold an array, %', m.group(1), whole(100 * len(holding) / n_pieces), f'{len(holding):,} of {n_pieces:,}')
    coding = [r for r in fingers if int(r['gene_part']) == 2]
    need('the commonest unit length of the zinc-finger family', int(m.group(2)), Counter(int(r['period']) for r in fingers).most_common(1)[0][0])
    need('its arrays in coding sequence, its arrays, and the genes those lie in', (number(m.group(3)), number(m.group(4)), number(m.group(5))),
         (len(coding), len(fingers), len({r['gene'] for r in coding})))
    expected = 0.0                                             # what the share of all other arrays in coding sequence gives, class of unit length by class
    for k in range(len(UNIT_CLASSES)):
        mine = by_class[(k, True, True)] + by_class[(k, False, True)]
        others = by_class[(k, True, False)] + by_class[(k, False, False)]
        if mine and others:
            expected += mine * by_class[(k, True, False)] / others
    need('arrays that would lie in coding sequence at the rate of other arrays with units as long', m.group(6), whole(expected), f'{expected:.2f}')
    named = sum(1 for r in fingers if r['repeatmasker'] != 'none')
    need('its arrays that RepeatMasker names', m.group(7), 'none' if not named else f'{named:,}')

    # ---------------------------------------------------------------- points 4 to 6
    if 'more haplotypes' in said:
        folder = os.path.join(args.site, 'genomes')
        meta = json.load(open(os.path.join(folder, 'meta.json')))

        def column(name):
            with open(os.path.join(folder, name + '.bin'), 'rb') as handle:
                return np.frombuffer(gzip.decompress(handle.read()), KINDS[meta['columns'][name]])

        people = [g for g, e in enumerate(meta['genomes']) if e['role'] == 'genome']
        controls = [g for g, e in enumerate(meta['genomes']) if e['role'] == 'control']
        kind, delta = {}, {}                                   # for each array of T2T-CHM13: what stands at its place in a genome, and how much longer it is there
        for g in people + controls:
            kind[g] = column(f'k{g}') & 7                      # 2, 3 or 4: an array at the place; one more bit says the stretch is turned round
            d = column(f'd{g}').astype(np.int64)
            far = column(f'far{g}').astype(np.int64)           # differences too large for the column: where, then how much
            d[far[:len(far) // 2]] = far[len(far) // 2:]
            delta[g] = d
        n = len(kind[people[0]])
        autosome = np.zeros(n, bool)
        for c in meta['chroms']:
            if c['name'] not in ('chrX', 'chrY', 'chrM'):
                autosome[c['first']:c['first'] + c['count']] = True
        print('The heading of the third group')
        m = sentence(r'What (\w+) more haplotypes of (\w+) people add A pair is an array of T2T-CHM13 and the array at its place in one haplotype\. '
                     r'The controls are T2T-CHM13 itself, cut in pieces, cut with half the pieces turned over, or assembled again\.')
        labels = [meta['genomes'][g]['label'] for g in people]
        need('haplotypes and people', (m.group(1), m.group(2)), (WORDS[len(people)], WORDS[len({x.split()[0] for x in labels})]), ', '.join(labels))
        need('the controls', ['CHM13 assembled again', 'CHM13 cut and half turned', 'CHM13 cut in pieces'], sorted(meta['genomes'][g]['label'] for g in controls))

        print('Point 4')
        m = sentence(r"Of T2T-CHM13's ([\d,]+) arrays on chromosomes 1 to 22, ([\d.]+)% have an array at their place in all (\w+) haplotypes, and ([\d.]+)% of all ([\d,]+) "
                     r'one of the same length\. ([\d.]+)% of pairs differ in length, ([\d.]+) to ([\d.]+)% in the controls\.')
        every = autosome.copy()
        same = autosome.copy()
        for g in people:
            every &= kind[g] >= 2
            same &= (kind[g] >= 2) & (delta[g] == 0)
        on = int(autosome.sum())
        need('arrays of T2T-CHM13 on chromosomes 1 to 22', (number(m.group(1)), number(m.group(5))), (on, on), 'the sentence gives the number twice')
        need('how many haplotypes "all" are', m.group(3), WORDS[len(people)])
        need(f'with an array at their place in all {WORDS[len(people)]} haplotypes, %', m.group(2), f'{100 * every.sum() / on:.1f}', f'{int(every.sum()):,}')
        need('with one of the same length in all of them, % of all', m.group(4), f'{100 * same.sum() / on:.1f}', f'{int(same.sum()):,}')
        pairs = sum(int((kind[g] >= 2).sum()) for g in people)
        differ = sum(int(((kind[g] >= 2) & (delta[g] != 0)).sum()) for g in people)
        need('pairs that differ in length, %', m.group(6), f'{100 * differ / pairs:.1f}', f'{differ:,} of {pairs:,}, on every chromosome a haplotype has')
        floor = sorted(float(((kind[g] >= 2) & (delta[g] != 0)).sum()) / float((kind[g] >= 2).sum()) for g in controls)
        need('the same in the controls, %: the least and the most', (m.group(7), m.group(8)), (f'{100 * floor[0]:.1f}', f'{100 * floor[-1]:.1f}'))

        print('Point 5')
        m = sentence(r'How much a repeat varies goes with what it is\. Pairs that differ in length: AC ([\d.]+)%, AT ([\d.]+)%, runs of A ([\d.]+)%\. '
                     r'Zinc fingers \(([\d.]+)%\) and repeats inside Alu \(([\d.]+)%\) or L1 \(([\d.]+)%\) mostly keep their length\.')
        family = column('ufam')[column('t_unit')]              # the family of each array of T2T-CHM13, by its unit
        shares = []
        for k, label in enumerate(('AC', 'AT', 'A', 'zinc fingers', 'inside Alu', 'inside L1')):
            mine = family == meta['familyLabels'].index(label)
            pairs = sum(int(((kind[g] >= 2) & mine).sum()) for g in people)
            differ = sum(int(((kind[g] >= 2) & (delta[g] != 0) & mine).sum()) for g in people)
            shares.append(differ / pairs)
            need(f'pairs that differ in length in the family "{meta["families"][meta["familyLabels"].index(label)]}", %', m.group(k + 1), f'{100 * differ / pairs:.1f}', f'{differ:,} of {pairs:,}')
        need('the last three mostly keep their length: under a tenth of their pairs differ', True, max(shares[3:]) < 0.1)

        print('Point 6')
        m = sentence(r'The (\w+) have ([\d,]+) units not on the map: ([\d.]+)% are ([\d.]+) alike or more to one that is, ([\d,]+) are not\. On chromosomes 1 to 22, T2T-CHM13 holds ([\d.]+) Mb of HSat2 and HSat3 '
                     r'\(its controls ([\d.]+) to ([\d.]+)\) and the (\w+) ([\d.]+) to ([\d.]+); the (\w+) whose assemblies have no run of N hold ([\d.]+) to ([\d.]+)\. '
                     r"An assembly that collapsed a satellite or left some of it out shows no N either, and nothing here tests that\. T2T-CHM13's alpha satellite is within the (\w+)'s range\.")
        measured, new = meta['measured'], meta['measured']['new_units']
        read_off('units of the haplotypes that are not on the map; % of them alike to a unit of the map; at what likeness; those with no relative',
                 (number(m.group(2)), m.group(3), m.group(4), number(m.group(5))), (new['units'], f'{100 * new["alike"] / new["units"]:.1f}', str(meta['placing']['linked']), new['no_relative']),
                 'genomes/meta.json')
        need('alike and no relative add up to the units not on the map', new['units'], new['alike'] + new['no_relative'])
        by_label = {f['label']: f for f in measured['families']}
        f = by_label['HSat2 and HSat3']
        mb = lambda v: f'{v / 1e6:.1f}'                           # noqa: E731
        read_off('Mb of HSat2 and HSat3 on chromosomes 1 to 22: T2T-CHM13; its controls, least and most; the haplotypes, least and most',
                 (m.group(6), m.group(7), m.group(8), m.group(10), m.group(11)),
                 (mb(f['bases_t2t_1_to_22']), mb(min(f['bases_controls_1_to_22'])), mb(max(f['bases_controls_1_to_22'])), mb(min(f['bases_people_1_to_22'])), mb(max(f['bases_people_1_to_22']))),
                 'genomes/meta.json')
        gaps = measured['gaps']                                # the runs of N in the assemblies, as that page counted them
        none = [name for name, bases in zip(measured['people'], gaps['bases_of_n_people']) if not bases]
        read_off('haplotypes whose assemblies have no run of N; Mb of HSat2 and HSat3 they hold on chromosomes 1 to 22, least and most',
                 (m.group(12), m.group(13), m.group(14)), (WORDS[len(gaps['people_with_none'])],) + tuple(mb(v) for v in gaps['satellite']['bases_people_with_none_1_to_22']),
                 'genomes/meta.json')
        theirs = [bases for name, bases in zip(measured['people'], f['bases_people_1_to_22']) if name in none]
        need('that file holds together on them: they are the haplotypes with no base of N, and the least and most are among their megabases', (True, True),
             (none == gaps['people_with_none'], [min(theirs), max(theirs)] == gaps['satellite']['bases_people_with_none_1_to_22']), ', '.join(none))
        f = by_label['alpha satellite']
        read_off('the alpha satellite of T2T-CHM13 is within the range of the haplotypes', True, min(f['bases_people_1_to_22']) <= f['bases_t2t_1_to_22'] <= max(f['bases_people_1_to_22']),
                 'genomes/meta.json')
        need('the haplotypes the sentence speaks of', (m.group(1), m.group(9), m.group(15)), (WORDS[len(people)],) * 3)

    # ---------------------------------------------------------------- the pointers
    print('Pointers')
    m = sentence(r'Pointers, not checked\. (\d+) zinc-finger arrays in no track, (\d+) of them in a gene outside its coding sequence\. (\d+) telomere-repeat arrays away from chromosome ends; '
                 r'(\d+) HSat2 and HSat3 arrays outside the centromere annotation\. HSat1B repeats about every ([\d,]+) bases, longer than the detector looks for, so its arrays hold a part of each unit\.')
    quiet = [r for r in fingers if r['repeatmasker'] == 'none' and r['censat'] == 'none' and int(r['element_relation']) == 0 and int(r['segmental_duplication']) == 0
             and int(r['gene_part']) != 2 and int(r['period']) >= 40]
    need('zinc-finger arrays with a unit of 40 bases or more where RepeatMasker, the centromere annotation and the segmental duplications have nothing and no coding sequence lies',
         int(m.group(1)), len(quiet))
    need('of those, in a gene outside its coding sequence', int(m.group(2)), sum(1 for r in quiet if int(r['gene_part']) == 1))
    size = {c['name']: c['size'] for c in json.load(open(os.path.join(args.site, 'data', 'meta.json')))['chroms']}
    need(f'arrays of the telomere repeat {NEAR_END:,} bases or more from both ends of their chromosome', int(m.group(3)), sum(1 for chrom, a, b in telomere if min(a, size[chrom] - b) >= NEAR_END),
         f'of {len(telomere):,}')
    need('arrays of the family of HSat2 and HSat3 where the centromere annotation has nothing', int(m.group(4)), sum(1 for x in hsat_arrays if x == 'none'), f'of {len(hsat_arrays):,}')
    shift = next(k for k in json.load(open(os.path.join(args.work, 'satellites.json')))['kinds'] if k['kind'] == 'hsat1B')['outside']['shifts'][0][0]
    read_off('the shift at which HSat1B outside arrays stands again', number(m.group(5)), shift, 'satellites.json')
    looks_for = int(re.search(r'^MAX_PERIOD = (\d+)', open(os.path.join(HERE, '..', 'tandem.py')).read(), flags=re.M).group(1))
    need('that shift is over the longest unit the detector looks for, and no array has a unit as long', (True, True), (shift > looks_for, longest_unit < shift),
         f'it looks for units of up to {looks_for:,} bases; the longest unit of an array is {longest_unit:,}')
    inside = sum(shared(merged(spans[chrom]), stretches) for chrom, stretches in kinds['hsat1B'].items()) / bases['hsat1B']
    need('the arrays hold a part of what the annotation has as HSat1B: between a quarter and three quarters', True, 0.25 < inside < 0.75, f'{100 * inside:.1f}% of {bases["hsat1B"] / 1e6:.1f} Mb')

    # ---------------------------------------------------------------- how far to trust it
    print('How far to trust it')
    if 'more haplotypes' in said:
        first = sentence(r'How far to trust it\. The numbers of points 1 to 5 are counted by the builds and again by learned_check\.py, which shares no code with them; '
                         r'those of point 6 it only reads off the page of (\w+) haplotypes\. A literature search')
        need('the haplotypes whose page the first sentence speaks of', first.group(1), WORDS[len(people)])
        if args.second:
            need('the first sentence says what this script did: points 1 to 5 counted again, point 6 read off', True, True)
        else:
            left_out += 1
            print('  --    the first sentence says that points 1 to 5 are counted again: in this run the units on the second map were not, since none was given')
        sentence(r'Points 4 to 6 were not searched for: that short repeats and satellites differ in length between people is long known, and what is counted here is how much, family by family\.')
    else:
        sentence(r'How far to trust it\. The numbers of the points are counted by the build and again by learned_check\.py, which shares no code with it\. A literature search')
    m = sentence(r'A literature search of (\d+ \w+ \d+) found points 1 to 3 known in part, '
                 r"but not a layout of all units by sequence, the half-Alu repeats as one Alu inside another, or zinc-finger arrays as one family in a repeat catalogue \(PRDM9's finger array is a known minisatellite\)\.")
    lines = list(open(os.path.join(HERE, 'known.tsv')))
    known = {f[0]: f for f in (line.rstrip('\n').split('\t') for line in lines if not line.startswith('#'))}
    topics = ('Sorting every repeat unit', 'Two Alu elements side by side', 'Tandem arrays inside transposable elements', 'Zinc-finger arrays')
    need('the four topics of the search behind points 1 to 3: known in part, each with something not found', 4, sum(1 for k, v in known.items() if k.startswith(topics) and v[1] == 'known in part' and v[3]))
    need('the day of the search, as the table of it says', True, any(line.startswith('#') and m.group(1) in line for line in lines), m.group(1))
    alu = next(v for k, v in known.items() if k.startswith('Two Alu elements side by side'))
    need('Alus inserted into Alus are in the table as published, the two-copy repeats as the two sides of one as not found', (True, True), ('inserted into other Alus' in alu[2], 'two sides of one Alu' in alu[3]))
    prdm9 = next(v for k, v in known.items() if k.startswith('Zinc-finger arrays'))
    need('the finger array of PRDM9 is in the table as a published minisatellite', True, 'PRDM9' in prdm9[2] and 'minisatellite' in prdm9[2])

    print(f'\n{agreed} numbers and statements counted again, and as the page says; {left_out} not counted again, only read off a file or left out; {wrong} not as the page says')
    if wrong:
        sys.exit(1)


if __name__ == '__main__':
    main()
