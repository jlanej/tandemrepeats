#!/usr/bin/env python3
"""The sentences of the page of several genomes and of its write-up, made from what was counted.

build.py calls sections() with the page's data (meta.json's content) and
gets the text back as blocks: a heading, a paragraph, a list or a table.
html() and markdown() write the same blocks for the page and for
docs/genomes/README.md, so the two cannot say different things, and no
number is typed: each comes out of the data.

A block is ('h', text), ('p', text), ('ul', [text, ...]) or
('table', [header, ...], [[cell, ...], ...]); a table of words and no numbers
has 'words' as a fourth part. In a text, `x` is code, **x** is strong and
[x](https://...) is a link.
"""
import html as H
import re

CLASS_NAMES = {(1, 6): '1 to 6', (7, 12): '7 to 12', (13, 19): '13 to 19', (20, 39): '20 to 39', (40, 99): '40 to 99', (100, 100_000): '100 and over'}


def n(x):
    return f'{int(round(x)):,}'


def pc(a, b, digits=1):
    return f'{100 * a / b:.{digits}f}%' if b else 'none'


def mb(x):
    return f'{x / 1e6:.2f} Mb' if x < 1e7 else f'{x / 1e6:.1f} Mb'


def in_order(meta):
    """The genomes as the page's lanes have them: T2T-CHM13, the people, then the controls, another assembly before the ones made here."""
    g = meta['genomes']
    controls = sorted((x for x in g if x['role'] == 'control'), key=lambda x: x.get('terms') == 'made here')
    return [x for x in g if x['role'] == 'stage'] + [x for x in g if x['role'] == 'genome'] + controls


def a_list(items):
    items = list(items)
    return items[0] if len(items) == 1 else ', '.join(items[:-1]) + ' and ' + items[-1]


# ---------------------------------------------------------------- what each section says

def lede(meta, the_map='index.html'):
    """The opening. the_map: where the page of T2T-CHM13 alone is, seen from where this text stands."""
    people = [g for g in meta['genomes'] if g['role'] == 'genome']
    persons = sorted({g['person'] for g in people})
    controls = [g for g in meta['genomes'] if g['role'] == 'control']
    who = (f'{n(len(people))} haplotype{"" if len(people) == 1 else "s"} of {n(len(persons))} {"person" if len(persons) == 1 else "people"}'
           if people else 'so far only its own controls')
    text = (f'The tandem repeats of {who}, on [the map of the tandem repeats of T2T-CHM13]({the_map}), where repeat units that read alike lie together, '
            'and beside T2T-CHM13\'s own. '
            'An array is one run of copies of a unit; each array of each genome is paired with the array of T2T-CHM13 between the same neighbouring repeats, '
            'and a sample of pairs was tested against the sequence around them. '
            'Grey: as much as in T2T-CHM13; blue: less or shorter; red: more or longer.')
    if controls:
        text += f' {n(len(controls))} control{"" if len(controls) == 1 else "s"}, T2T-CHM13 itself read or assembled again, show what is not biology.'
    return text


def widest_family(m):
    """The family, of a megabase or more in T2T-CHM13, whose bases are furthest apart among T2T-CHM13 and the haplotypes on
    chromosomes 1 to 22: the satellite the page starts with."""
    big = [f for f in m.get('families') or [] if f['bases_t2t_1_to_22'] >= 1_000_000 and f.get('bases_people_1_to_22')]
    if not big:
        return None
    return max(big, key=lambda f: max(f['bases_people_1_to_22'] + [f['bases_t2t_1_to_22']]) - min(f['bases_people_1_to_22'] + [f['bases_t2t_1_to_22']]))


def by_chromosome(name):
    """To put chromosomes in their order: chr2 before chr10, then chrX and chrY, then anything else."""
    tail = name[3:] if name.startswith('chr') else ''
    return (0, int(tail), '') if tail.isdigit() else (1, 0, tail) if tail else (2, 0, name)


def gap_words(g):
    """A genome's gaps in a few words: none, or its bases of N, its runs, and the chromosomes they are on."""
    if g.get('bases_of_n') is None:
        return 'not counted'
    if not g['bases_of_n']:
        return 'none'
    return f'{n(g["bases_of_n"])} N in {n(g["runs_of_n"])} run{"" if g["runs_of_n"] == 1 else "s"}: {", ".join(on_chromosomes(g["gaps"]))}'


def in_short(meta):
    """The few counts a reader should take away, each with what a control gives beside it."""
    m = meta['measured']
    people = [g for g in meta['genomes'] if g['role'] == 'genome']
    controls = {g['name']: g for g in meta['genomes'] if g['role'] == 'control'}
    if not people or 'shared' not in m:
        return []
    p = len(people)
    s = m['shared']
    a = s['arrays_on_chromosomes_1_to_22']
    pairs = sum(g['of_t2t']['same_unit'] + g['of_t2t']['unit_alike'] + g['of_t2t']['read_another_way'] for g in people)
    differ = pairs - sum(g['of_t2t']['same_length'] for g in people)

    def control_differs(g):
        o = g['of_t2t']
        pr = o['same_unit'] + o['unit_alike'] + o['read_another_way']
        return f'{pc(pr - o["same_length"], pr)} in {g["label"]}'

    beside = [control_differs(g) for g in in_order(meta) if g['role'] == 'control' and g.get('floor') == 'yes']
    short = next((r for r in m['by_unit_length'] if r['unit_length'][0] == 1), None)
    items = [
        f'**Shared.** Of the {n(a)} arrays of T2T-CHM13 on chromosomes 1 to 22, {pc(s["an_array_at_the_place_in_every_genome"], a)} have an array at the same place in all '
        f'{n(p)} other haplotype{"" if p == 1 else "s"}, and {pc(s["the_same_length_in_every_genome"], a)} have one of the same length to the base in all of them.',
        f'**Differing.** Of the {n(pairs)} pairs of an array of T2T-CHM13 and the array at its place in a haplotype, on every chromosome the haplotype has, {pc(differ, pairs)} differ in length'
        + (f' ({a_list(beside)}, which are the same genome as T2T-CHM13)' if beside else '')
        + (f'; with units of 1 to 6 bases it is {pc(short["people"]["differ"], short["people"]["pairs"])}.' if short and short['people']['pairs'] else '.'),
    ]
    f = widest_family(m)
    if f:
        lo, hi = min(f['bases_people_1_to_22']), max(f['bases_people_1_to_22'])
        cs = [f'{mb(b)} in {c}' for b, c in zip(f['bases_controls_1_to_22'], m['controls']) if controls and any(g['label'] == c and g.get('floor') == 'yes' for g in controls.values())]
        gm = m.get('gaps') or {}
        sat, whole = gm.get('satellite') or {}, ''
        if sat.get('family') == f['id']:
            none = gm['people_with_none']
            if len(none) == p:
                whole = ' None of these assemblies has a run of N.'
            else:
                whole = (f' The {n(len(none))} haplotypes whose assemblies have no run of N hold {mb(sat["bases_people_with_none_1_to_22"][0])} to '
                         f'{mb(sat["bases_people_with_none_1_to_22"][1])}, so for these {n(len(none))} the lower amount is not in a gap marked with N; '
                         f'"Runs of N in the assemblies" says what holds for the other {n(p - len(none))}.')
        items.append(f'**In bases, the satellites.** The family "{f["label"]}" holds from {mb(lo)} to {mb(hi)} in the haplotypes of people, on chromosomes 1 to 22; T2T-CHM13 has {mb(f["bases_t2t_1_to_22"])}'
                     + (f', and its controls {a_list(cs)}.' if cs else '.') + whole)
    if 'new_units' in m:
        u = m['new_units']
        per = [r['units'] for r in m['new_units_by_genome'] if r['role'] == 'genome']
        items.append(f'**Units the map lacks.** A haplotype has {n(min(per))} to {n(max(per))} units that are not on the map, {n(u["units"])} between them; '
                     f'{pc(u["alike"], u["units"])} are 0.8 alike or more to a unit of the map and stand beside it, and {n(u["no_relative"])} have no relative.'
                     if len(per) > 1 else
                     f'**Units the map lacks.** The haplotype has {n(u["units"])} units that are not on the map; {pc(u["alike"], u["units"])} are 0.8 alike or more to a unit of the map '
                     f'and stand beside it, and {n(u["no_relative"])} have no relative.')
    read = [g for g in people if (g.get('no_partner') or {}).get('looked_at')]
    if read:
        lone = sum(g['no_partner']['between_ties'] for g in read) / len(read)
        looked, hardly = sum(g['no_partner']['looked_at'] for g in read), sum(g['no_partner']['hardly_there'] for g in read)
        about = sum(g['no_partner']['there_about_as_long'] for g in read)
        items.append(f'**Arrays with no partner.** About {n(lone)} arrays of a haplotype have no array of T2T-CHM13 at their place. Read with no detector, T2T-CHM13\'s own sequence there '
                     f'holds exact copies of the unit, one after another, about as long as the array\'s own in {pc(about, looked)} of those that could be read, and under a quarter as long in '
                     f'{pc(hardly, looked)}, {n(hardly / len(read))} arrays a haplotype: there the repeat is shorter in T2T-CHM13, or its copies are less alike, or it is not there.')
    return [('ul', items)]


def floor_section(meta):
    floors = meta.get('floors') or {}
    out = [('h', 'What is not biology')]
    if not floors:
        out.append(('p', 'No control has been run yet.'))
        return out
    label = {g['name']: g['label'] for g in meta['genomes']}
    out.append(('p', 'T2T-CHM13 was cut into pieces at random places and `tandem.py` read the pieces. No base changed, so whatever differs between that reading and '
                'the reading of the whole chromosomes is the program\'s own doing: where a piece ends, which strand it is on, and what stands around a repeat when it is read. '
                'Each array of the second reading was taken back to its bases by the known place of its piece, so the two readings are compared by coordinates alone.'))
    for name, f in floors.items():
        w = f['arrays_of_the_whole']
        near = f['near_a_cut_means_within']
        turned = f['pieces_turned']
        out.append(('p', f'**{label.get(name, name)}**: {n(f["pieces"])} pieces, '
                    + (f'{n(turned)} of them turned onto the other strand. ' if turned else 'none of them turned. ')
                    + f'The whole chromosomes have {n(f["whole"]["arrays"])} arrays over {mb(f["whole"]["bases_each_once"])}; the pieces have '
                    f'{n(f["pieces_reading"]["arrays"])} over {mb(f["pieces_reading"]["bases_each_once"])}.'))
        rows = []
        for title, key in (('all arrays', 'all'), (f'over {n(near)} bases from a cut, piece not turned', 'away_from_a_cut_in_a_piece_not_turned'),
                           (f'over {n(near)} bases from a cut, piece turned', 'away_from_a_cut_in_a_piece_turned'), (f'within {n(near)} bases of a cut', 'near_a_cut')):
            t = w[key]
            if t['arrays']:
                rows.append([title, n(t['arrays']), f'{n(t["the same array"])} ({pc(t["the same array"], t["arrays"])})', n(t['the same unit']), n(t['a unit alike']),
                             n(t['read another way']), f'{n(t["nothing"])} ({pc(t["nothing"], t["arrays"], 2)})'])
        out.append(('table', ['arrays of the whole chromosomes', 'how many', 'the very same array in the pieces', 'the same unit, other bounds', 'a unit alike', 'read another way',
                              'not found'], rows))
        plain, other = w['away_from_a_cut_in_a_piece_not_turned'], w['away_from_a_cut_in_a_piece_turned']
        text = ''
        if plain['arrays'] and other['arrays']:
            text += (f'The strand decides most of it: far from a cut, {pc(plain["arrays"] - plain["the same array"], plain["arrays"])} of the arrays come out differently in a piece '
                     f'on the same strand and {pc(other["arrays"] - other["the same array"], other["arrays"])} in a piece on the other strand. ')
        rec = sorted(f.get('by_record_away_from_a_cut', []), key=lambda r: -(r['not_turned']['arrays'] - r['not_turned']['the same array']))
        if plain['arrays'] and len(rec) > 2:
            off = plain['arrays'] - plain['the same array']
            two = sum(r['not_turned']['arrays'] - r['not_turned']['the same array'] for r in rec[:2])
            rest_arrays = plain['arrays'] - sum(r['not_turned']['arrays'] for r in rec[:2])
            text += (f'On the same strand the cutting matters almost only inside the longest satellites: {n(two)} of the {n(off)} arrays that come out differently are on '
                     f'{rec[0]["record"]} and {rec[1]["record"]}, whose megabase arrays the program settles in tiles; on the other chromosomes it is {n(off - two)} of {n(rest_arrays)} '
                     f'({pc(off - two, rest_arrays, 2)}). ')
        ln, nu = f['length_of_pairs_with_the_same_unit'], f['units_new_to_the_map']
        text += (f'Lengths hold better than units: of the {n(ln["pairs"])} pairs with the same unit far from a cut, {n(ln["pairs"] - ln["same_length"])} '
                 f'({pc(ln["pairs"] - ln["same_length"], ln["pairs"], 2)}) differ in length, {n(ln["differ_by_a_unit_or_more"])} of them by a whole unit or more. '
                 f'The pieces have {n(nu["arrays"])} arrays whose unit the map does not have, {n(nu["distinct_units"])} distinct units: a unit that is not on the map is not thereby new sequence.')
        out.append(('p', text))
        fam = f['families'][-1]
        big = fam['largest']
        out.append(('p', f'Family by family, bases in arrays (each base once): of the {n(fam["families"])} families with a megabase or more, {n(fam["bases_differ_by_under_1_percent"])} '
                    f'differ by under 1 in 100 between the two readings, {n(fam["by_1_to_5_percent"])} by 1 to 5 in 100 and {n(fam["by_5_percent_or_more"])} by more. '
                    f'The furthest apart is "{meta["families"][big["family"]]}", {mb(big["bases_whole"])} in the whole chromosomes and {mb(big["bases_pieces"])} in the pieces. '
                    'The families that move are satellites read at one unit length in one reading and at another in the next, which puts their bases in a sister family.'))
    return out


def controls_section(meta):
    """What the controls that are whole genomes of their own say: the same DNA, assembled or read another time."""
    out = []
    rows = []
    for g in in_order(meta):
        if g['role'] != 'control' or 'of_t2t' not in g:
            continue
        o = g['of_t2t']
        tied = meta['n'] - o['not_tied']
        pairs = o['same_unit'] + o['unit_alike'] + o['read_another_way']
        rows.append([f'{g["label"]}: {g["population"]}', n(g['arrays']), mb(g['bases_each_once']), f'{n(tied)} ({pc(tied, meta["n"])})', f'{n(pairs)} ({pc(pairs, tied)})',
                     f'{n(o["same_unit"])} ({pc(o["same_unit"], tied)})', f'{n(o["same_length"])} ({pc(o["same_length"], pairs)})', n(g['own']['nothing_at_its_place'])])
    if rows:
        out.append(('p', 'The controls as the page shows them, set beside T2T-CHM13 exactly as a person\'s genome is. '
                    f'Each line is the same DNA as T2T-CHM13, so none of what it shows is a difference between people.'))
        out.append(('table', ['control', 'arrays', 'in arrays', 'arrays of T2T-CHM13 tied to it', 'of those, an array at the place', 'with the same unit',
                              'of the pairs, the same length', 'its arrays where T2T-CHM13 has none'], rows))
    return out


def same_dna_section(meta):
    """One chromosome that two assemblies of this page share: T2T-CHM13v2.0's chrY is HG002's own."""
    m = meta['measured']
    rows = {r['genome']: r for r in m.get('sex_chromosomes', [])}
    role = {g['label']: g['role'] for g in meta['genomes']}
    lacks = {g['label']: g.get('lacks') or [] for g in meta['genomes']}
    with_y = [g for g in meta['genomes'] if g['role'] == 'genome' and 'chrY' not in lacks[g['label']] and rows.get(g['label'], {}).get('chrY', {}).get('tied')]
    own = [g for g in with_y if g['person'] == 'HG002']
    if not own:
        return []
    out = []
    table = []
    for g in with_y:
        y = rows[g['label']]['chrY']
        table.append([g['label'] + (': the same man as T2T-CHM13\'s chrY' if g in own else ': another man'), n(y['arrays_of_t2t']), f'{n(y["tied"])} ({pc(y["tied"], y["arrays_of_t2t"])})',
                      f'{n(y["paired"])} ({pc(y["paired"], y["tied"])})', f'{n(y["same_unit"])} ({pc(y["same_unit"], y["tied"])})',
                      f'{n(y["same_length"])} ({pc(y["same_length"], y["paired"])})'])
    out.append(('p', 'One chromosome is the same DNA in two of these assemblies: CHM13 has no chrY, so T2T-CHM13v2.0 carries the chrY of HG002, and HG002\'s paternal haplotype '
                'here is a later assembly of that same chromosome. Set beside the chrY of the other men, it shows how much of a difference between two assemblies is the person:'))
    out.append(('table', ['chrY of', 'arrays of T2T-CHM13 on chrY', 'tied to it', 'of those, an array at the place', 'with the same unit', 'of the pairs, the same length'], table))
    return out


def run_lies(r):
    """What a run of N has beside it, by the longest array tandem.py found within reach on either side: 'long' an array of the
    length the page calls long; 'inside' two shorter arrays of one unit and one family, so that it lies inside one array;
    'rdna' an array of a family the map names for ribosomal DNA; else 'other'."""
    before, after = r.get('before'), r.get('after')
    sides = [s for s in (before, after) if s]
    if any(s['long'] for s in sides):
        return 'long'
    if before and after and before['unit_length'] == after['unit_length'] and before['family'] == after['family']:
        return 'inside'
    if any(s['label'].startswith('rDNA') for s in sides):
        return 'rdna'
    return 'other'


def on_chromosomes(runs):
    """The chromosomes some runs are on, in order, with how many where it is more than one: chr1 (2), chr13."""
    on = {}
    for r in runs:
        on[r['chromosome'] or r['record']] = on.get(r['chromosome'] or r['record'], 0) + 1
    return [name + (f' ({k})' if k > 1 else '') for name, k in sorted(on.items(), key=lambda e: by_chromosome(e[0]))]


def gaps_section(meta):
    """The runs of N of each assembly: how many, what they can and cannot explain, every run with what lies beside it."""
    counted = [g for g in in_order(meta) if g.get('bases_of_n') is not None]
    gm = (meta['measured'].get('gaps') or {})
    if not counted or not gm:
        return []
    people = [g for g in counted if g['role'] == 'genome']
    controls = [g for g in counted if g['role'] == 'control']
    some = [g for g in counted if g['bases_of_n']]
    runs = [(g, r) for g in some for r in g['gaps']]
    beside, long_ = n(gm['beside']), n(gm['long'])
    out = [('h', 'Runs of N in the assemblies')]
    # what was counted, and at once what a run does and does not say
    with_n = [g for g in people if g['bases_of_n']]
    clean = (['T2T-CHM13'] if not counted[0]['bases_of_n'] else []) \
        + ([f'its {n(len(controls))} controls'] if controls and not any(g['bases_of_n'] for g in controls) else []) \
        + ([f'the other {n(len(people) - len(with_n))} haplotypes'] if len(with_n) < len(people) else [])
    text = ('Where its makers could not put a stretch together, an assembly has a run of the letter N. `gaps.py` counted them in each assembly: '
            f'{n(len(runs))}, in {n(len(with_n))} of the {n(len(people))} haplotypes' + (f'; {a_list(clean)} have none. ' if clean else '. '))
    if not runs:
        out.append(('p', text + 'No run of N does not mean whole: an array that was collapsed or left out shows none.'))
        return out
    lengths = {}
    for _, r in runs:
        lengths[r['bases']] = lengths.get(r['bases'], 0) + 1
    marks = sorted(length for length, k in lengths.items() if k >= 2)
    if marks:
        uneven = sorted({g['person'] for g in some if g.get('gaps_said') and not any(r['bases'] in marks for r in g['gaps'])})
        text += (f'A run marks a gap and need not measure it: {n(sum(lengths[m] for m in marks))} of the {n(len(runs))} are exactly '
                 + (' or '.join(n(m) for m in marks)) + ' N long, a placeholder'
                 + (f'; {a_list(uneven)}\'s are of uneven length, and what they measure is its makers\' to say' if uneven else '') + '. ')
    text += 'No run of N does not mean whole: an array that was collapsed or left out shows none.'
    out.append(('p', text))
    # the haplotypes side by side: their N, and what they hold of the satellite the page starts with
    sat, arms = gm.get('satellite'), gm.get('short_arms')
    fam = sat and next(f for f in meta['measured']['families'] if f['id'] == sat['family'])
    if sat:
        order = meta['measured']['people']
        five = a_list(arms['chromosomes']) if arms else ''
        head = ['haplotype', 'N', 'runs of N', f'{sat["label"]}, chromosomes 1 to 22'] + ([f'of that, on the short arms of {five}'] if arms else [])
        rows = [['T2T-CHM13', n(gm['bases_of_n_t2t']), '0', mb(fam['bases_t2t_1_to_22'])] + ([mb(arms['bases_t2t'])] if arms else [])]
        for i, x in enumerate(order):
            rows.append([x, n(gm['bases_of_n_people'][i]), n(gm['runs_of_n_people'][i]), mb(fam['bases_people_1_to_22'][i])] + ([mb(arms['bases_people'][i])] if arms else []))
        out.append(('table', head, rows))
        lo, hi = sat['bases_people_with_none_1_to_22']
        k = len(gm['people_with_none'])
        text = (f'**What runs of N can explain.** The {n(k)} haplotypes with none hold {mb(lo)} to {mb(hi)} of {sat["label"]}, against {mb(fam["bases_t2t_1_to_22"])} in T2T-CHM13: '
                f'what these {n(k)} have less is not in a run of N.')
        for x, runs_there in zip(sat['people_with_a_gap_beside_it'], sat['runs_beside_it']):
            text += (f' {x} has {n(runs_there)} run{"" if runs_there == 1 else "s"} at arrays of this family, so its {mb(fam["bases_people_1_to_22"][order.index(x)])} is a floor.')
        clear = [g['label'] for g in with_n if not g.get('gaps_said') and g['label'] not in sat['people_with_a_gap_beside_it']]
        if clear:
            text += f' {a_list(clear)} {"has" if len(clear) == 1 else "have"} none at this family.'
        # a genome whose makers say what its gaps are: where its runs lie, what it holds there, and whose word the rest is
        said = {}
        for g in some:
            if g.get('gaps_said'):
                said.setdefault((g['person'], g['gaps_said']), []).append(g)
        out.append(('p', text))
        for (person, words), gs in said.items():
            theirs = [r for g in gs for r in g['gaps']]
            on_arm = sum(r.get('short_arm', False) for r in theirs)
            at_rdna = sum(run_lies(r) == 'rdna' for r in theirs)
            text = f'**The runs of {person}.**'
            if arms:
                text += (f' {"All " + n(len(theirs)) if on_arm == len(theirs) else n(on_arm) + " of the " + n(len(theirs))} lie on the short arms of {five}, '
                         f'before each one\'s largest array of alpha satellite. Those arms hold {sat["label"]} too: '
                         + a_list([f'{g["label"]} has {mb(arms["bases_people"][order.index(g["label"])])} there' if i == 0 else f'{g["label"]} {mb(arms["bases_people"][order.index(g["label"])])}'
                                   for i, g in enumerate(gs)])
                         + f', T2T-CHM13 {mb(arms["bases_t2t"])}.')
            text += (f' That the runs stand for {gs[0].get("gaps_are") or "what its makers say"} is its makers\' word: they say {words}. '
                     '`tandem.py` can neither confirm nor refute it: it finds units of up to 2,000 bases, and the unit of ribosomal DNA is far longer. '
                     + (f'{n(at_rdna)} of the {n(len(theirs))} runs {"has" if at_rdna == 1 else "have"} an array of one of the map\'s ribosomal DNA families within {beside} bases.' if at_rdna else ''))
            out.append(('p', text))

    def side(s):
        return 'none' if not s else f'{s["label"]}: {n(s["bases"])} bases, unit of {n(s["unit_length"])}'

    def drawn(r):
        spots = r.get('drawn') or []
        if len(spots) == 2 and spots[0]['chromosome'] == spots[1]['chromosome']:
            lo, hi = sorted(w['position'] for w in spots)
            return f'{spots[0]["chromosome"]}: {lo / 1e6:.1f} to {hi / 1e6:.1f} Mb' if f'{hi / 1e6:.1f}' != f'{lo / 1e6:.1f}' else f'{spots[0]["chromosome"]}: {lo / 1e6:.1f} Mb'
        return ' and '.join(f'{w["chromosome"]}: {w["position"] / 1e6:.1f} Mb' for w in spots) or 'nowhere'

    text = (f'Every run, with the longest array within {beside} bases before and after it. An array is named by the family of the map its unit was placed in')
    if any(s and s['label'] == 'AG' and s['unit_length'] >= 100 for _, r in runs for s in (r['before'], r['after'])):
        text += ': a long unit that is nearly all A and G, or C and T on the other strand, is placed with AG'
    out.append(('p', text + '.'))
    rows = []
    for g, r in runs:
        rows.append([g['label'], (f'{r["chromosome"]}, ' if r['chromosome'] and r['chromosome'].lower() not in r['record'].lower() else '') + r['record'],
                     f'{n(r["start"])} to {n(r["end"])}', n(r['bases']), side(r['before']), side(r['after']), drawn(r)])
    out.append(('table', ['genome', 'record', 'first to last base', 'N', 'the longest array before it', 'the longest array after it', 'the arrays beside it are drawn at'], rows, 'words'))
    # what the other runs have beside them
    rest = [(g, r) for g, r in runs if not g.get('gaps_said')]
    if rest:
        kinds = {k: [(g, r) for g, r in rest if run_lies(r) == k] for k in ('long', 'inside', 'rdna', 'other')}
        whose = a_list(list(dict.fromkeys(g['person'] for g, _ in rest)))

        def places(pairs, what=lambda r: ''):
            """Which genome has them on which chromosome, a chromosome with two of the same kind said once: chr1 twice (HSat2 and HSat3)."""
            per = {}
            for g, r in pairs:
                spots = per.setdefault(g['label'], {})
                key = (r['chromosome'] or r['record'], what(r))
                spots[key] = spots.get(key, 0) + 1
            times = lambda k: '' if k == 1 else ' twice' if k == 2 else f' {n(k)} times'      # noqa: E731
            return '; '.join(f'{name} on {a_list([where + times(k) + tail for (where, tail), k in spots.items()])}' for name, spots in per.items())

        told = [f'**What the {n(len(rest))} runs of {whose} have beside them.**']
        if kinds['long']:
            fams = lambda r: ' (' + a_list(sorted({s['label'] for s in (r['before'], r['after']) if s and s['long']})) + ')'      # noqa: E731
            told.append(f'{n(len(kinds["long"]))} have an array of {long_} bases or more within {beside} bases: {places(kinds["long"], fams)}.')
        if kinds['inside']:
            unit = lambda r: f' (unit of {n(r["before"]["unit_length"])} bases)'      # noqa: E731
            told.append(f'{n(len(kinds["inside"]))} lie{"s" if len(kinds["inside"]) == 1 else ""} between two shorter arrays of one unit: {places(kinds["inside"], unit)}.')
        if kinds['long'] or kinds['inside']:
            told.append('There the repeat may run into the gap, and then what the haplotype holds of it is a floor.')
        # the table has where these are: they change nothing the page counts
        if kinds['rdna'] and kinds['other']:
            told.append(f'{n(len(kinds["rdna"]))} {"has" if len(kinds["rdna"]) == 1 else "have"} an array of a family of ribosomal DNA within {beside} bases, '
                        f'and the other {n(len(kinds["other"]))} short arrays of other families, or none.')
        elif kinds['rdna']:
            told.append(f'{n(len(kinds["rdna"]))} {"has" if len(kinds["rdna"]) == 1 else "have"} an array of a family of ribosomal DNA within {beside} bases.')
        elif kinds['other']:
            told.append(f'The other {n(len(kinds["other"]))} have short arrays of other families there, or none.')
        out.append(('p', ' '.join(told)))
    # where the lanes show a run
    away = [r for _, r in runs if r.get('drawn') and any(w['chromosome'] != r['chromosome'] for w in r['drawn'])]
    text = 'In the lanes a run is marked where the arrays beside it are drawn, which says where to look and no more.'
    if away:
        text += f' {n(len(away))} of the {n(len(runs))} runs are drawn on another chromosome than their own'
        if arms and all(r.get('short_arm') for r in away):
            text += (f'; all {n(len(away))} lie on those five short arms, whose repeats are alike: of the {n(arms["paired_arrays_people"])} paired arrays of the {n(len(people))} haplotypes there, '
                     f'{pc(arms["of_those_on_another_of_the_five"], arms["paired_arrays_people"])} have their partner on another of the five')
        text += '.'
    out.append(('p', text))
    return out


def shared_section(meta):
    m = meta['measured']
    out = [('h', 'What the genomes share')]
    if 'shared' not in m:
        return out
    s, p = m['shared'], len(m['people'])
    a = s['arrays_on_chromosomes_1_to_22']
    out.append(('p',
                f'Of the {n(a)} arrays of T2T-CHM13 on chromosomes 1 to 22, {n(s["an_array_at_the_place_in_every_genome"])} ({pc(s["an_array_at_the_place_in_every_genome"], a)}) '
                f'have an array at the same place in every one of the {n(p)} other haplotype{"" if p == 1 else "s"}, '
                f'{n(s["the_same_unit_in_every_genome"])} ({pc(s["the_same_unit_in_every_genome"], a)}) with the very same unit in all of them, and '
                f'{n(s["the_same_length_in_every_genome"])} ({pc(s["the_same_length_in_every_genome"], a)}) with the same length to the base in all. '
                f'{n(s["no_array_in_at_least_one"])} have no array at their place in at least one haplotype, and {n(s["no_array_in_any"])} in none of them. '
                f'The sex chromosomes are left out of these counts: a maternal haplotype has no chrY, and a man\'s paternal haplotype no chrX.'))
    rows = []
    for g in meta['genomes']:
        if g['role'] != 'genome':
            continue
        o = g['of_t2t']
        tied = meta['n'] - o['not_tied']
        pairs = o['same_unit'] + o['unit_alike'] + o['read_another_way']
        rows.append([f'{g["label"]} ({g["population"]})', n(g['arrays']), mb(g['bases_each_once']), f'{n(tied)} ({pc(tied, meta["n"])})', f'{n(pairs)} ({pc(pairs, tied)})',
                     f'{n(o["same_unit"])} ({pc(o["same_unit"], tied)})', f'{n(o["same_length"])} ({pc(o["same_length"], pairs)})', n(g['own']['nothing_at_its_place'])])
    out.append(('table', ['haplotype', 'arrays', 'in arrays', 'arrays of T2T-CHM13 tied to it', 'of those, an array at the place', 'with the same unit',
                          'of the pairs, the same length', 'its arrays where T2T-CHM13 has none'], rows))
    out.append(('p', '"Tied" means that the array lies between two places that tie the haplotype to T2T-CHM13; an array that is not tied lies in a stretch too '
                'large or too repetitive to pair one by one (the long satellites), or on a chromosome the haplotype does not have.'))
    return out


def differs_section(meta):
    m = meta['measured']
    out = [('h', 'What differs most')]
    people, controls = m['people'], m['controls']
    if not people:
        return out
    rows = []
    for r in m['by_unit_length']:
        row = [CLASS_NAMES[tuple(r['unit_length'])], n(r['people']['pairs']), pc(r['people']['differ'], r['people']['pairs'])]
        row += [pc(r['controls'][c]['differ'], r['controls'][c]['pairs'], 2) for c in controls]
        rows.append(row)
    out.append(('p', 'A pair is an array of T2T-CHM13 and the array at its place in another haplotype. Pairs are counted on every chromosome a haplotype has, here and on '
                'the page; only what must hold in all haplotypes at once, and the bases of a family set side by side between them, are counted on chromosomes 1 to 22, '
                'which all of them have. How often the two arrays of a pair differ in length, by the length of the unit, '
                'for all haplotypes of people together' + (' and for each control' if controls else '') + ':'))
    out.append(('table', ['unit length, bases', 'pairs', 'differ in length'] + [f'{c}: differ' for c in controls], rows))
    if m.get('by_kind_of_pair'):
        rows = [[r['kind'], n(r['people']['pairs']), pc(r['people']['differ'], r['people']['pairs'])]
                + [f'{pc(r["controls"][c]["differ"], r["controls"][c]["pairs"], 2)} of {n(r["controls"][c]["pairs"])}' for c in controls] for r in m['by_kind_of_pair']]
        out.append(('p', 'By the kind of pair. Where the two arrays have the very same unit a difference in length is a difference in copies; '
                    'where the units are only alike, or the place was read another way, the two readings already differ and their lengths seldom agree, in a control as in a person:'))
        out.append(('table', ['kind of pair', 'pairs', 'differ in length'] + [f'{c}: differ' for c in controls], rows))
    fams = [f for f in m['families'] if f['pairs'] >= 500 * len(people)]
    fams.sort(key=lambda f: -f['differ'] / f['pairs'])
    if fams:
        def line(f):
            return [f['label'], n(f['arrays_of_t2t']), n(f['pairs']), pc(f['differ'], f['pairs'])] + [pc(f['controls'][c]['differ'], f['controls'][c]['pairs'], 2) for c in controls]
        shown = fams[:10] + ([['\u2026', '', '', ''] + [''] * len(controls)] if len(fams) > 18 else []) + fams[-8:] if len(fams) > 18 else fams
        out.append(('p', f'Family by family, among the {n(len(fams))} families with at least {n(500 * len(people))} pairs: the ten in which pairs differ most often, and the eight in which they differ least.'))
        out.append(('table', ['family', 'arrays in T2T-CHM13', 'pairs', 'differ in length'] + [f'{c}: differ' for c in controls],
                    [line(f) if isinstance(f, dict) else f for f in shown]))
    big = sorted([f for f in m['families'] if f['bases_t2t_1_to_22'] >= 1_000_000], key=lambda f: -f['bases_t2t_1_to_22'])
    if big:
        rows = []
        for f in big[:16]:
            lo, hi = min(f['bases_people_1_to_22']), max(f['bases_people_1_to_22'])
            rows.append([f['label'], mb(f['bases_t2t_1_to_22']), mb(lo), mb(hi)] + [mb(b) for b in f['bases_controls_1_to_22']])
        out.append(('p', 'In bases the haplotypes differ most in the satellites. Bases in arrays on chromosomes 1 to 22, each base once, for the families with most '
                    'bases in T2T-CHM13: T2T-CHM13, the least and the most among the haplotypes of people' + (', and each control' if controls else '') + '. '
                    'A record of an assembly counts as the chromosome most of its arrays were carried to, or, with too few arrays to say, the chromosome its sequence was laid on when it was turned to T2T-CHM13\'s strand.'))
        out.append(('table', ['family', 'T2T-CHM13', 'least', 'most'] + controls, rows))
    return out


def new_units_section(meta):
    m = meta['measured']
    out = [('h', 'Units that T2T-CHM13 does not have')]
    if 'new_units' not in m:
        return out
    u, p = m['new_units'], len(m['people'])
    times = u['in_how_many_genomes']
    out.append(('p',
                f'The {n(p)} haplotype{"" if p == 1 else "s"} of people hold {n(u["units"])} distinct units that are not on the map. '
                f'{n(u["alike"])} of them ({pc(u["alike"], u["units"])}) are 0.8 alike or more to a unit of the map and stand beside it, '
                f'{n(u["alike_in_a_family"])} of those in a family; {n(u["no_relative"])} ({pc(u["no_relative"], u["units"])}) have no relative. '
                + (f'{n(times[1])} are in one haplotype only and {n(sum(times[2:]))} in two or more' + (f', {n(times[p])} in all {n(p)}' if p > 2 else '') + '. ' if p > 1 else '')
                + 'A unit that is not on the map is seldom a repeat that T2T-CHM13 lacks: most are the consensus of an array that T2T-CHM13 has too, a base or two apart.'))
    out.append(('table', ['unit length, bases', 'units not on the map', 'alike to a unit of the map', 'no relative', 'units of the map of that length'],
                [[CLASS_NAMES[tuple(r['unit_length'])], n(r['units']), n(r['alike']), n(r['no_relative']), n(r['units_of_the_map'])] for r in u['by_unit_length']]))
    out.append(('p', 'Where they fall: the families that most of the placed units went to. '
                + '; '.join(f'{f["name"]}, {n(f["new_units"])} (the map has {n(f["units_of_the_map"])} units there)' for f in u['families_with_most'][:8]) + '.'))
    rows = [[r['genome'] + (' (control)' if r['role'] == 'control' else ''), n(r['units']), n(r['arrays']), n(r['arrays_with_an_array_of_t2t_at_the_place']),
             n(r['arrays_where_t2t_has_none']), n(r['arrays_no_relative']), mb(r['bases_no_relative'])] for r in m['new_units_by_genome']]
    out.append(('p', 'Haplotype by haplotype, the arrays whose unit the map does not have, and whether T2T-CHM13 has an array at the same place:'))
    out.append(('table', ['haplotype', 'units not on the map', 'arrays with such a unit', 'T2T-CHM13 has an array at the place', 'it has none there',
                          'arrays with no relative', 'bases in those'], rows))
    back = (meta.get('placing') or {}).get('backwards')
    if back:
        out.append(('p', 'What a placement is worth, as on the page of T2T-CHM13: placed units were read backwards, which keeps what a unit is made of and '
                    'destroys what it is, and placed again. Read backwards, '
                    + '; '.join(f'{n(b["in_the_same_family"])} of {n(b["read_backwards"])} units of {CLASS_NAMES.get(tuple(b["unit_length"]), "1 to 12" if b["unit_length"][1] == 12 else str(b["unit_length"]))} bases' for b in back)
                    + ' land in the very family the unit was placed in. For short units a family says what the unit is made of and no more.'))
    return out


def no_partner_section(meta):
    """Arrays of a genome with no array of T2T-CHM13 at their place, and what T2T-CHM13's own sequence holds there."""
    rows = []
    people = [g for g in meta['genomes'] if g['role'] == 'genome' and (g.get('no_partner') or {}).get('looked_at')]
    for g in in_order(meta):
        x = g.get('no_partner')
        if g['role'] == 'stage' or not x:
            continue
        rows.append([g['label'] + (' (control)' if g['role'] == 'control' else ''), n(x['between_ties']), mb(x['bases_between_ties']), n(x['looked_at']) if x['looked_at'] else 'not read yet',
                     f'{n(x["there_about_as_long"])} ({pc(x["there_about_as_long"], x["looked_at"])})' if x['looked_at'] else '',
                     f'{n(x["there_shorter"])} ({pc(x["there_shorter"], x["looked_at"])})' if x['looked_at'] else '',
                     f'{n(x["hardly_there"])} ({pc(x["hardly_there"], x["looked_at"])})' if x['looked_at'] else '', mb(x['bases_hardly_there']) if x['looked_at'] else ''])
    if not rows:
        return []
    out = [('h', 'Arrays with no partner')]
    out.append(('p', 'Between two ties, some arrays of a genome have no array of T2T-CHM13 at their place. That says what `tandem.py` reported, not yet what the sequence holds: '
                'a repeat can be in T2T-CHM13 too and be reported there as part of another array, or a few copies short of what the program reports. So the sequence of '
                'T2T-CHM13 was read at each such place with no detector: the longest stretch of exact copies of the array\'s unit, one after another, in any rotation and on '
                'either strand, within 500 bases of the place, set beside the longest such stretch in the array itself. Arrays with a unit over 100 bases, or over 5,000 bases '
                'long, cannot be read this way.'))
    out.append(('table', ['haplotype', 'arrays with no partner, between ties', 'bases in them', 'read', 'exact copies in T2T-CHM13 there: about as long', 'a quarter to three quarters as long',
                          'under a quarter as long', 'bases in those'], rows))
    check = meta.get('loneCheck') or {}
    label = {g['name']: g['label'] for g in meta['genomes']}
    said = []
    for name, c in check.items():
        k = (c.get('kinds') or {}).get('paired with an array of the same unit')
        if name in label and k and k['looked_at'] and any(g['name'] == name and g['role'] == 'genome' for g in meta['genomes']):
            here, far = k['at_its_place'], k['a_million_bases_on']
            said.append((label[name], k['looked_at'], here['three quarters or more'], far['three quarters or more']))
    if said:
        looked, here, far = sum(x[1] for x in said), sum(x[2] for x in said), sum(x[3] for x in said)
        out.append(('p', f'What the reading is worth: for {n(looked)} paired arrays with the same unit, drawn from the same haplotypes of people, it finds the repeat at the place, about as long, '
                    f'in {pc(here, looked)}; a million bases further on, where nothing says the repeat should be, in {pc(far, looked)}. '
                    '"About as long" is three quarters or more of the array\'s own stretch of exact copies.'))
    back = [(label[name], c['the_other_way']) for name, c in check.items() if name in label and c.get('the_other_way', {}).get('looked_at')
            and any(g['name'] == name and g['role'] == 'genome' for g in meta['genomes'])]
    if back:
        looked = sum(t['looked_at'] for _, t in back)
        parts = {c: sum(t['at_its_place'][c] for _, t in back) for c in ('three quarters or more', 'a quarter to three quarters', 'under a quarter')}
        far = sum(t['a_million_bases_on']['three quarters or more'] for _, t in back)
        out.append(('p', f'The other way round, for a sample: of {n(looked)} arrays of T2T-CHM13 with no array at their place in a haplotype, the haplotype\'s own sequence holds the '
                    f'repeat about as long in {pc(parts["three quarters or more"], looked)}, a quarter to three quarters as long in {pc(parts["a quarter to three quarters"], looked)} and under a quarter in '
                    f'{pc(parts["under a quarter"], looked)} (a million bases on: about as long in {pc(far, looked)}). The place in the haplotype is worked out from the paired '
                    'array before it, so it is less sure than the place of a haplotype\'s array in T2T-CHM13.'))
    if people:
        hardly, looked = sum(g['no_partner']['hardly_there'] for g in people), sum(g['no_partner']['looked_at'] for g in people)
        there = sum(g['no_partner']['there_about_as_long'] for g in people)
        if looked:
            sizes = {}
            for g in people:
                for lo, hi, _, c in g['no_partner']['by_length']:
                    sizes[(lo, hi)] = sizes.get((lo, hi), 0) + c
            names = {(0, 50): 'under 50 bases', (50, 200): '50 to 199', (200, 1000): '200 to 999', (1000, 10_000): '1,000 to 9,999', (10_000, 10 ** 9): '10,000 and over'}
            floor = [g for g in meta['genomes'] if g['role'] == 'control' and (g.get('no_partner') or {}).get('looked_at')]
            out.append(('p', f'So an array with no partner is mostly not a repeat that T2T-CHM13 lacks: in {pc(there, looked)} of those read, T2T-CHM13\'s sequence holds the repeat about as '
                        f'long, and the two readings cut the place into arrays differently or one reports it and the other does not. In {pc(hardly, looked)}, '
                        f'{n(hardly / len(people))} arrays a haplotype, T2T-CHM13 has under a quarter as many exact copies in a row: by length of the array, '
                        + '; '.join(f'{names[k]}, {n(v)}' for k, v in sizes.items() if v) + ' (all haplotypes together). The third colour of the page shows these. '
                        'What this reading counts is exact copies, so such an array can be a repeat that T2T-CHM13 lacks, one that is shorter there, or one as long whose '
                        'copies are less alike there; it does not tell these apart. '
                        + (f'A control is the same sequence as T2T-CHM13, so every such array in it is an array carried to the wrong place: '
                           + a_list([f'{n(g["no_partner"]["hardly_there"])} in {g["label"]}' for g in in_order(meta) if g in floor]) + '.' if floor else '')))
    return out


def turned_section(meta):
    """Stretches that run the other way in a genome: found from the order of the ties alone, and read on the other strand."""
    rows, total, differ, same_way, differ_same_way = [], 0, 0, 0, 0
    for g in meta['genomes']:
        t = g.get('turned')
        if g['role'] != 'genome' or not t:
            continue
        total += t['pairs']
        differ += t['differ']
        same_way += t['pairs_the_same_way']
        differ_same_way += t['differ_the_same_way']
        longest = sorted(t['stretches'], key=lambda x: -(x[2] - x[1]))[:4]
        rows.append([g['label'], n(len(t['stretches'])), n(t['pairs']), pc(t['differ'], t['pairs']), pc(t['differ_the_same_way'], t['pairs_the_same_way']),
                     '; '.join(f'{c} {a / 1e6:.2f} to {b / 1e6:.2f} Mb' for c, a, b, _ in longest)])
    if not rows:
        return []
    out = [('h', 'Stretches that run the other way')]
    out.append(('p', 'Where a run of ties keeps T2T-CHM13\'s order backwards, that stretch of the genome is turned round against T2T-CHM13: an inversion, found here from the '
                'order of the arrays alone. Every record was turned to T2T-CHM13\'s strand as a whole before it was read, so inside such a stretch `tandem.py` read the '
                f'other strand, which it does not read alike. Over all haplotypes, {pc(differ, total)} of the {n(total)} pairs in such stretches differ in length, against '
                f'{pc(differ_same_way, same_way)} of the pairs elsewhere: part of that excess is the detector\'s doing. The page leaves those arrays out of its list of arrays '
                'unless asked, and marks them where it shows one.'))
    out.append(('table', ['haplotype', 'stretches turned round', 'pairs in them', 'of those, differ in length', 'elsewhere', 'the longest'], rows))
    return out


def pairing_section(meta):
    out = [('h', 'How far the pairing holds')]
    loci, check, floors = meta.get('loci') or {}, meta.get('lociCheck') or {}, meta.get('floors') or {}
    label = {g['name']: g['label'] for g in meta['genomes']}
    if any(f.get('loci_py') for f in floors.values()):
        out.append(('p', '`loci.py` pairs arrays from their order and their units alone, with no coordinates. For a control cut from T2T-CHM13 the right answer is known from the coordinates.'))
    for name, f in floors.items():
        lp = f.get('loci_py')
        if not lp:
            continue
        out.append(('p',
                    f'**{label.get(name, name)}**: '
                    f'of its {n(lp["pairs"])} pairs, {n(lp["on_the_same_bases"])} ({pc(lp["on_the_same_bases"], lp["pairs"], 2)}) stand on the same bases '
                    f'({pc(lp["by_kind"]["the same unit"]["on_the_same_bases"], lp["by_kind"]["the same unit"]["pairs"], 2)} of the pairs with the same unit, '
                    f'{pc(lp["by_kind"]["a unit alike"]["on_the_same_bases"], lp["by_kind"]["a unit alike"]["pairs"], 1)} of those with a unit alike). '
                    f'Of the {n(lp["arrays_with_the_same_unit_on_the_same_bases"])} arrays of the pieces that have an array with their unit on their bases in the whole chromosomes, '
                    f'{n(lp["of_those_paired_with_that_array"])} ({pc(lp["of_those_paired_with_that_array"], lp["arrays_with_the_same_unit_on_the_same_bases"], 1)}) were paired with it, '
                    f'{n(lp["of_those_paired_with_another"])} with another array and {n(lp["of_those_not_paired"])} with none, most of them in the long satellites that are not paired one by one. '
                    f'{n(lp["place_within_1000_bases"])} of the {n(lp["given_a_place"])} arrays given a place in T2T-CHM13\'s coordinates lie within 1,000 bases of their true place.'))
    rows = []
    in_page_order = [g['name'] for g in in_order(meta)]
    for name in in_page_order:
        c = loci.get(name)
        if not c:
            continue
        rows.append([label[name], n(c['single_units_in_both']), n(c['ties_kept']), n(c['runs']), n(c['runs_turned']), n(c['short_runs']),
                     f'{n(c["stretches_too_large_to_pair"])} ({n(c["arrays_in_those"]["this_genome"])} arrays)'])
    if rows:
        out.append(('table', ['haplotype', 'units that one array of each genome has', 'ties kept', 'runs of ties', 'runs on the other strand', 'short runs out of the main order',
                              'stretches too large to pair one by one'], rows))
    rows = []
    for name in in_page_order:
        c = check.get(name)
        if not c:
            continue
        for kind, k in c['by_kind'].items():
            tested = k['stand'] + k['do_not']
            rows.append([label[name], kind, n(k['pairs']), n(k['could_not_be_tested']), f'{n(k["stand"])} of {n(tested)} ({pc(k["stand"], tested)})'])
    if rows:
        out.append(('p', 'A check that shares nothing with the pairing: for a sample of pairs the 2,000 bases before and after the array of T2T-CHM13 were laid on the other '
                    'assembly with minimap2. A pair stands if both pieces land at the two ends of its partner, on the strand the pairing says. '
                    'A piece that lands in two places as well cannot test its pair.'))
        out.append(('table', ['haplotype', 'kind of pair', 'pairs drawn', 'could not be tested', 'stand'], rows))
    return out


def flanks_section(meta):
    """For the arrays spelled: the bases between the same flanking bases as in T2T-CHM13, a length that does not rest on the detector."""
    f = (meta.get('alleles') or {}).get('flanks')
    if not f or not f.get('alleles'):
        return []
    return [('h', 'A length that does not rest on the detector'),
            ('p', f'For the {n(meta["alleles"]["arrays"])} arrays whose alleles are spelled, the {n(f["bases_either_side"])} bases before T2T-CHM13\'s array and the '
                  f'{n(f["bases_either_side"])} after it were looked for around the partner array in each genome, within {n(f["looked_for_within"])} bases of its ends; '
                  'a flank counts if it is there exactly once. '
                  f'Both were found for {n(f["both_found"])} of {n(f["alleles"])} alleles ({pc(f["both_found"], f["alleles"])}), and for '
                  f'{n(f["as_long_as_the_array_to_within_a_unit"])} of those ({pc(f["as_long_as_the_array_to_within_a_unit"], f["both_found"])}) the bases between them are as many '
                  'as the array has, to within one unit. Where the two numbers differ, the detector set the bounds of the array elsewhere in that genome; the page shows both.')]


def placing_section(meta):
    out = [('h', 'The placing, tested on T2T-CHM13 alone')]
    own, hold, placing = meta.get('own'), meta.get('holdOut'), meta.get('placing') or {}
    if own:
        out.append(('p', f'T2T-CHM13\'s own table of arrays went through the same steps as any other genome: {n(own["on_its_own_mark"])} of its {n(own["arrays"])} arrays '
                    'came back to the mark the map has for that very array.'))
    if hold:
        rows = [[CLASS_NAMES.get(tuple(r['unit_length']), '1 to 12' if r['unit_length'][1] == 12 else ''), n(r['in_a_family']),
                 f'{n(r["back_in_its_family"])} ({pc(r["back_in_its_family"], r["in_a_family"])})', n(r['in_another_family']), n(r['no_relative'] + r['alike_to_units_in_no_family']),
                 n(r['in_no_family']), n(r['still_in_none'])] for r in hold['by_unit_length']]
        a = hold['arrays']
        out.append(('p', f'A harder test: every unit that only {a_list(hold["records"])} have was taken off the map, {n(hold["units_taken_off"])} units, and placed as if new. '
                    f'That removes a unit\'s relatives on its own chromosome too, which no new genome does. '
                    f'Of the {n(a["held_out"])} arrays on those chromosomes, {n(a["unit_still_on_the_stage"])} have a unit that other chromosomes have as well and are found by name; '
                    f'of the {n(a["of_those_in_a_family"])} others whose unit is in a family, {n(a["back_in_its_family"])} ({pc(a["back_in_its_family"], a["of_those_in_a_family"])}) land back in it.'))
        out.append(('table', ['unit length, bases', 'units in a family', 'placed back in it', 'in another family', 'no relative', 'units in no family', 'still in none'], rows))
    took = meta.get('placingRuns') or placing.get('took') or {}
    if took.get('units'):
        out.append(('p', f'Placing the genomes of this page: {n(took["units"])} units that the map does not have were placed, in {n(took["search"])} seconds to find their nearest units '
                    f'among all {n(meta["nUnits"])} of the map and {n(took["reading"])} seconds to read {n(took["pairs"])} pairs base against base'
                    + (f', over {n(took["runs"])} runs on a machine that was reading another assembly at the same time' if took.get('runs', 0) > 1 else '')
                    + '. A unit that several genomes have is placed once.'))
    chk = placing.get('check')
    if chk:
        out.append(('p', f'The search is `place.py`\'s own, run on several threads: for {n(chk["same_list"])} of {n(chk["units"])} units it gave the very list of nearest units that `place.py` gives.'))
    return out


def limits(meta):
    people = [g for g in meta['genomes'] if g['role'] == 'genome']
    groups = sorted({g['population'] for g in people})
    items = [
        '**A handful of genomes.** ' + f'{n(len(people))} haplotypes of {n(len({g["person"] for g in people}))} people ({a_list(groups) if groups else "none yet"}) say what can differ, '
        'not how often it does in any population. No genome as nearly whole as these was to be had of a person from the Americas or from Oceania, and none of continental African ancestry: '
        'the African American genome here is of mixed ancestry.',
        '**T2T-CHM13 is the stage.** A repeat that T2T-CHM13 lacks altogether has no mark of its own: its arrays stand beside the most alike unit, or are counted as having no relative. '
        'Nothing is laid out again, so nothing here can show a family that only other genomes have.',
        '**Length, not sequence.** Two arrays of the same length count as the same. The spelled alleles show what is inside an array, for the arrays chosen for spelling only.',
        '**The long satellites are compared as a whole.** Two genomes are not cut into arrays alike inside a satellite of megabases, and where a stretch holds too many arrays '
        'of one kind they are not paired one by one. So on the chromosomes a genome is compared over the whole of such a satellite: megabases in a row that arrays of '
        f'{n(meta["shown"].get("satellite", 30000))} bases or more fill for the most part. How much a genome has there is right; where within the satellite it lies is not known. '
        'A genome some of whose arrays could not be placed, as the controls here, is not compared in a satellite at all.',
        '**An assembly is a reading too.** Ribosomal DNA is left as gaps in some of these assemblies and written out from a model in others, so its families differ for that reason alone. '
        'What the controls differ by is the least that any difference must exceed.',
        '**Places are T2T-CHM13\'s.** An array of another genome is drawn where its partner lies, or where its paired neighbours put it. A stretch that is turned round or moved in one genome '
        'is paired only if it holds five ties or more.',
        '**Every limit of the map of T2T-CHM13 holds here too:** units over 2,000 bases are not found, old satellite whose copies have drifted apart is missed, and a family of short units is one cut through a continuum.',
        '**What could not be checked.** Whether an array with no partner is in T2T-CHM13\'s sequence all the same was read only for arrays up to 5,000 bases with units up to 100; '
        'for the longer ones the page says "no partner" and no more. The other way round, T2T-CHM13\'s arrays with none at their place in a genome, was read for a sample. '
        'Pairs were tested against the sequence around them for a sample of 3,000 a genome, not for all. Inside a stretch that runs the other way in a genome the detector read the '
        'other strand, and what it then reports differently was not separated from what differs. And each assembly is taken as its makers published it: an error in an assembly '
        'shows here as a difference.',
    ]
    counted = [g for g in in_order(meta) if g.get('bases_of_n') is not None]
    if counted:
        some = [g for g in counted if g['bases_of_n']]
        everyone = [g for g in counted if g['role'] == 'genome']
        again = [g['label'] for g in counted if g['role'] == 'control' and g.get('terms') != 'made here']
        gm = meta['measured'].get('gaps') or {}
        text = ('**Gaps are counted as runs of N, and no run of N does not mean whole.** An array that an assembly collapsed or left out shows no N: this count cannot see it, '
                f'and no control here tests it for the {n(len(everyone))} haplotypes'
                + (f', since the one control that was assembled again is {again[0].split()[0]} itself, which has one haplotype and not two to tell apart. ' if len(again) == 1 else '. '))
        by_person, told, floor = {}, [], False
        for g in some:
            by_person.setdefault(g['person'], []).append(g)
        for gs in by_person.values():
            counts = a_list([f'{g["label"]} has {n(g["runs_of_n"])} run{"" if g["runs_of_n"] == 1 else "s"} of N' if i == 0 else f'{g["label"]} {n(g["runs_of_n"])}' for i, g in enumerate(gs)])
            are = {g.get('gaps_are') for g in gs}
            if len(are) == 1 and gs[0].get('gaps_are'):
                told.append(f'{counts}, which its makers say are in its {gs[0]["gaps_are"]}')
                continue
            kinds = [run_lies(r) for g in gs for r in g['gaps']]
            fams = sorted({s['label'] for g in gs for r in g['gaps'] for s in (r['before'], r['after']) if s and s['long']})
            parts = ([f'{n(kinds.count("long"))} have a long array within {n(gm.get("beside", 1000))} bases ({"; ".join(fams)})'] if kinds.count('long') else []) \
                + ([f'{n(kinds.count("inside"))} lie between two arrays of one unit'] if kinds.count('inside') else [])
            if parts:
                floor = True
                told.append(f'{counts}: of the {n(len(kinds))}, {a_list(parts)}, so what {gs[0]["person"]} holds of those repeats may be a floor')
            else:
                told.append(counts)
        if told:
            text += '. '.join(told) + '. '
        text += 'A run\'s length need not be the length of what is missing. "Runs of N in the assemblies" has every run.'
        items.insert(4, text)
    missing = [g['label'] for g in meta.get('notThere') or [] if g.get('role') == 'genome']
    if missing:
        items.insert(1, f'**{"One haplotype is" if len(missing) == 1 else "Some haplotypes are"} missing.** {a_list(missing)} {"is" if len(missing) == 1 else "are"} in the table of genomes and not on '
                     'the page: `tandem.py` did not read ' + ('it' if len(missing) == 1 else 'them') + ' to the end, and a table of arrays that stops part way is not used.')
    return [('ul', items)]


def sections(meta):
    blocks = []
    blocks += in_short(meta)
    blocks += floor_section(meta)
    blocks += controls_section(meta)
    blocks += same_dna_section(meta)
    blocks += gaps_section(meta)
    blocks += shared_section(meta)
    blocks += differs_section(meta)
    blocks += new_units_section(meta)
    blocks += no_partner_section(meta)
    blocks += turned_section(meta)
    blocks += pairing_section(meta)
    blocks += flanks_section(meta)
    blocks += placing_section(meta)
    return blocks


STEPS = [
    ('Find the arrays.', 'Each record of an assembly is first turned onto the strand T2T-CHM13 has it on, because `tandem.py` does not read the two strands of a sequence alike. '
     'Then `tandem.py` reads the assembly as it read T2T-CHM13, with the same settings.'),
    ('Name each array by its unit.', 'The unit is read as a circle with no strand, so that it has one name wherever a copy starts and whichever strand it is on.'),
    ('Place the unit on the map.', 'If the map of T2T-CHM13 has that very unit, the array stands on its mark. If not, the unit is laid base against base along its nearest '
     'units of the map, as `place.py` does: 0.8 alike or more and it stands beside the most alike one, in its family; else it has no relative. No mark of the map moves.'),
    ('Pair the arrays.', 'A unit that exactly one array of T2T-CHM13 and one array of the other genome have ties the two. Between two ties the arrays are paired in order, '
     'if their units are the same or alike. No genome is laid against another base by base. An array left with no partner is then looked for in T2T-CHM13\'s own sequence, '
     'with no detector.'),
    ('Measure what is not biology.', 'T2T-CHM13 itself is put through the same steps again: cut into pieces, cut with half the pieces turned over, and as another assembly of the '
     'same cell line. What those differ by from T2T-CHM13 is the floor under every difference shown.'),
    ('Count and draw.', 'One row for each array of T2T-CHM13 holds what stands at its place in each genome. Every view counts from those rows, so a family, a square of the map '
     'or a stretch of a chromosome chosen in one view is chosen in all.'),
]


def _with_links(text):
    """A DOI written as doi:10.x/y becomes a link to it."""
    return re.sub(r'doi:(10\.[^\s,;)]+[^\s,;).])', r'[doi:\1](https://doi.org/\1)', text)


def sources(meta):
    """Where each genome comes from: the archive, the paper and the terms, as the table of genomes gives them."""
    rows, notes = [], []
    for g in in_order(meta):
        papers = [p.strip() for p in g.get('paper', '').split(';') if p.strip()]
        dois = g.get('doi', '').split()
        paper = '; '.join(f'{p}, doi:{d}' if d else p for p, d in zip(papers, dois + [''] * len(papers)))
        rows.append([g['label'], g['person'], g['population'], g['haplotype'], g['assembly'], gap_words(g), _with_links(g.get('from', '')), _with_links(paper), g['terms']])
        if g.get('note') and g['role'] != 'control':
            notes.append(f'**{g["label"]}.** {g["note"]}')
    out = [('table', ['shown as', 'whose', 'ancestry, or what it is', 'haplotype', 'assembly', 'runs of N', 'taken from', 'paper', 'terms'], rows, 'words')]
    seen, uniq = set(), []
    for note in notes:
        key = note.split('** ', 1)[1]
        people = [m.split('**')[1].rstrip('.') for m in notes if m.split('** ', 1)[1] == key]
        if key not in seen:
            seen.add(key)
            uniq.append(f'**{a_list(people)}.** {key}')
    if uniq:
        out.append(('ul', uniq))
    after = [g['label'] for g in in_order(meta) if g.get('read') == 'after']
    before = [g['label'] for g in in_order(meta) if g.get('read') == 'before']
    if after and before:
        rest = before[0] + (f' and the {n(len(before) - 1)} others on this page' if len(before) > 1 else '')
        out.append(('p', f'**`tandem.py` was mended before it read {a_list(after)}.** On chr16 of PAN027 mat the program stopped: at one place it had two candidates for an array '
                    'that were alike in all it orders them by, and no rule for which to take first. It now has one. '
                    f'{a_list(after)} {"was" if len(after) == 1 else "were"} read after the mend; {rest} were read before it. The mend changes nothing where no two candidates tie: '
                    'I002C mat and chr21 of T2T-CHM13, read again after it, gave the same tables byte for byte, so the tables read before it stand.'))
    out.append(('p', 'No assembly is copied into this page or into the repository. The page holds, for each genome, where its arrays lie, how long they are and what their '
                'units are, and for the arrays chosen for spelling the sequence of those arrays. Each file was checked against the length and the digest its archive gives '
                'before anything read it.'))
    return out


def readme(meta, blocks):
    people = [g for g in meta['genomes'] if g['role'] == 'genome']
    out = [f'# {meta["title"]}', '', lede(meta, '../index.html'), '',
           '**The page is `../genomes.html`.** It is served like the map itself:', '', '```bash',
           'cd docs && python3 -m http.server 8000      # then open http://localhost:8000/genomes.html', '```', '',
           'This file is written by `scripts/samples/build.py` together with the page, from the same counts, so its numbers are the page\'s numbers.', '',
           '## The genomes, and where they come from', '', markdown(sources(meta)),
           '## What the page shows', '',
           f'- **The genomes side by side.** One small copy of the map for T2T-CHM13 and for each of the {n(len(people))} other haplotypes and the controls. '
           'Grey is the same as T2T-CHM13; blue is less of it or shorter, red more or longer; purple says how often or how far apart, with no direction. '
           'A click puts one genome beside T2T-CHM13 in every view.',
           '- **The map, beside the chromosomes.** The first view of the T2T-CHM13 page, cut into small squares: a square holds the units that lie there. Beside it, '
           'each chromosome of T2T-CHM13 with one lane for each genome, in T2T-CHM13\'s coordinates. Pointing at a square shows on the chromosomes where the arrays of those '
           'units lie; pointing at a megabase of a chromosome shows on the map which units its arrays have. Inside a long satellite, where arrays are not paired one by one, '
           'a lane is one colour: the amount for the whole stretch.',
           '- **Families, genome by genome, beside the list of arrays.** One row for a family and one column for a genome; and the arrays that are not the same in every '
           'haplotype, first those of which the haplotypes have most different lengths.',
           '- **One array in every genome.** Its length in each genome, and for the arrays chosen for it the alleles spelled unit by unit with one alphabet, and the '
           'bases between the same flanking bases as in T2T-CHM13, which do not rest on the detector. Repeats inside well-known genes and the two loci of `testdata/` are one click away.',
           '- **Places to start.** A few places chosen from the counts: the satellite that differs most, the gene repeat with the widest range of copies, the inversion that turns most sequence over the haplotypes.', '',
           'The colour can show three things: the lengths of a genome\'s arrays, added up, beside T2T-CHM13\'s; the share of T2T-CHM13\'s arrays whose array in the genome has '
           'another length; and the share of a genome\'s arrays that have no array of T2T-CHM13 at their place and whose unit T2T-CHM13\'s own sequence holds there in under a '
           'quarter as many exact copies in a row. A family, squares of the map or a stretch of a chromosome chosen in one view is chosen in all.', '',
           'Two still pictures of it, drawn by `scripts/samples/figure.R` from the page\'s data with code the page does not use:', '',
           '![The map of T2T-CHM13 once for each genome: grey where a genome has as much as T2T-CHM13, blue where it has less, red where it has more](genomes_map.png)', '',
           '![Families down and genomes across: how often the array at a place has another length than in T2T-CHM13](genomes_families.png)', '',
           '## What was measured', '', markdown(blocks),
           '## How it was made', '']
    out += [f'{k}. **{title}** {text}' for k, (title, text) in enumerate(STEPS, 1)]
    out += ['', '## What it cannot show', '', markdown(limits(meta)),
            '## Make it again', '',
            'Besides this repository a build needs three things that are not in it:', '',
            '- **The assemblies**: the nine files of the table above and T2T-CHM13 itself, which `fetch.py` fetches and checks against the table (7.7 GB and 1.0 GB).',
            '- **`WORK`**, the folder the map was built in: [the map\'s write-up](../repeat_map/) has the commands that make it, in about 45 minutes.',
            '- **`genes.json`**, which `scripts/tandem_check.py --genes` writes into its folder: where each gene with a well-known repeat lies in T2T-CHM13.', '',
            '`FETCHED`, `ASSEMBLIES`, `RUNS` and `OUT` are any folders, with about 80 GB free between them. `hs1.fa` is T2T-CHM13 unpacked, and `hs1.chrom.sizes.txt` '
            'its sequence names and lengths: UCSC\'s file of that name, or the first two columns of `hs1.fa.fai`. `detect.py` reads T2T-CHM13 like the others; '
            'what it writes for it, `RUNS/CHM13.arrays.tsv`, is `hs1.arrays.tsv.gz` of the repository\'s release. `NAME` is each name of the table but `CHM13`.', '', '```bash',
            'python3 scripts/samples/fetch.py scripts/samples/genomes.tsv FETCHED          # says what it would fetch; with --yes it fetches (--pieces 3 for an archive that answers slowly)',
            'python3 scripts/samples/cut.py FETCHED/hs1.fa.gz FETCHED/hs1.cut.fa OUT/CHM13.cut.pieces.tsv --turn 0 --seed 20261231    # the two controls that are made here',
            'python3 scripts/samples/cut.py FETCHED/hs1.fa.gz FETCHED/hs1.turned.fa OUT/CHM13.turned.pieces.tsv',
            'minimap2 -x asm5 -d hs1.mmi hs1.fa                                            # once: T2T-CHM13, to turn the other assemblies to its strand',
            'python3 scripts/samples/prepare.py scripts/samples/genomes.tsv FETCHED hs1.mmi ASSEMBLIES     # each assembly turned, unpacked and indexed',
            'python3 scripts/samples/detect.py scripts/samples/genomes.tsv ASSEMBLIES RUNS # tandem.py on each assembly: about 25 minutes each on 10 cores',
            'python3 scripts/samples/place_genomes.py WORK OUT --table scripts/samples/genomes.tsv --runs RUNS --check 500 --backwards 400',
            'python3 scripts/samples/place_genomes.py WORK OUT CHM13=RUNS/CHM13.arrays.tsv --own                                   # two tests of the placing, on T2T-CHM13\'s own table',
            'python3 scripts/samples/place_genomes.py WORK OUT CHM13=RUNS/CHM13.arrays.tsv --hold-out chr4,chr13,chr19,chrX',
            'python3 scripts/samples/loci.py WORK OUT --table scripts/samples/genomes.tsv',
            'python3 scripts/samples/floor.py WORK OUT CHM13 CHM13.cut OUT/CHM13.cut.pieces.tsv',
            'python3 scripts/samples/floor.py WORK OUT CHM13 CHM13.turned OUT/CHM13.turned.pieces.tsv',
            'python3 scripts/samples/loci_check.py OUT CHM13 ASSEMBLIES/CHM13.fa NAME ASSEMBLIES/NAME.fa     # once for each NAME; needs minimap2',
            'python3 scripts/samples/lone_check.py WORK OUT CHM13 ASSEMBLIES/CHM13.fa NAME ASSEMBLIES/NAME.fa --all     # once for each NAME',
            'python3 scripts/samples/gaps.py WORK OUT ASSEMBLIES --table scripts/samples/genomes.tsv                     # the runs of N of each assembly, and what lies beside them',
            'python3 scripts/samples/alleles.py OUT docs --genomes scripts/samples/genomes.tsv --work WORK --assemblies ASSEMBLIES --genes genes.json \\',
            '    --place "COL18A1: intron 32, 36 bases=chr21:43867138-43869465" --place "DIP2A: a CTTT repeat=chr21:44892893-44893004"',
            'python3 scripts/samples/build.py WORK OUT docs --genomes scripts/samples/genomes.tsv --sizes hs1.chrom.sizes.txt --assemblies ASSEMBLIES',
            'Rscript scripts/samples/figure.R docs/genomes                                 # the two still pictures',
            'python3 scripts/samples/check.py docs/genomes                                 # counts again from the files the page fetches',
            '```', '',
            'The scripts need Python 3.10 or later with `numpy`, a C compiler (as `tandem.py` does), `samtools`, `minimap2` for `prepare.py` and `loci_check.py`, '
            'and R with `jsonlite` and `ragg` for the two pictures. The page loads nothing from any other site.', '',
            'A second build gives the same counts. Two things are not the same from one build to the next: the seconds that placing took, which are measured and '
            'reported as measured, and the bytes of the packed columns and of the two pictures, which are the same only with the same versions of zlib and of R.', '']
    return '\n'.join(out)


# ---------------------------------------------------------------- written out

def _inline_html(text):
    text = H.escape(text, quote=True)
    text = re.sub(r'\[([^\]]+)\]\(((?:https://|[\w./-]+\.html)[^\s)]*)\)', r'<a href="\2">\1</a>', text)       # a link out, or to a page beside this one
    text = re.sub(r'`([^`]+)`', r'<code>\1</code>', text)
    return re.sub(r'\*\*([^*]+)\*\*', r'<b>\1</b>', text)


def html(blocks):
    out = []
    for b in blocks:
        if b[0] == 'h':
            out.append(f'<h3>{_inline_html(b[1])}</h3>')
        elif b[0] == 'p':
            out.append(f'<p>{_inline_html(b[1])}</p>')
        elif b[0] == 'ul':
            out.append('<ul>' + ''.join(f'<li>{_inline_html(item)}</li>' for item in b[1]) + '</ul>')
        elif b[0] == 'table':
            words = len(b) > 3 and b[3] == 'words'           # a table of words: nothing in it is a number to line up
            head = ''.join(f'<th>{_inline_html(c)}</th>' for c in b[1])
            rows = ''.join('<tr>' + ''.join(f'<td class="{"n" if k and not words else ""}">{_inline_html(str(c))}</td>' for k, c in enumerate(r)) + '</tr>' for r in b[2])
            out.append(f'<div class="tablewrap"><table class="wide{" words" if words else ""}"><tr>{head}</tr>{rows}</table></div>')
    return '\n'.join(out)


def markdown(blocks, level='###'):
    out = []
    for b in blocks:
        if b[0] == 'h':
            out.append(f'{level} {b[1]}\n')
        elif b[0] == 'p':
            out.append(b[1] + '\n')
        elif b[0] == 'ul':
            out.append('\n'.join(f'- {item}' for item in b[1]) + '\n')
        elif b[0] == 'table':
            out.append('| ' + ' | '.join(b[1]) + ' |')
            out.append('| ' + ' | '.join(['---'] + ['---' if len(b) > 3 and b[3] == 'words' else '---:'] * (len(b[1]) - 1)) + ' |')
            out.extend('| ' + ' | '.join(str(c) for c in r) + ' |' for r in b[2])
            out.append('')
    return '\n'.join(out)
