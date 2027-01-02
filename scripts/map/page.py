#!/usr/bin/env python3
"""Build the site of the map of repeats: two light pages, and beside them the data the first one fetches.

  python3 scripts/map/page.py WORK SITE [--genomes-meta SITE/genomes/meta.json]

Reads what the other scripts of scripts/map wrote to WORK and writes to SITE

  index.html        the three maps and what they show: page.html beside this script, filled in
  families.html     every described family: its counts, its recount, and three of its arrays drawn base by base
  map.css           the look of both pages
  data/meta.json    names, chromosomes and the tables of the second layer
  data/NAME.bin     one gzip file for each column of the table of arrays; index.html fetches them when it opens
  data/placed.demo.json   the demonstration of place.py, if place_demo.py was run: the page shows it on request
  .nojekyll         tells GitHub Pages to serve the folder as it is

and, for reading without a browser, SITE/repeat_map/README.md and
families.md (--notes moves them). All of it is static files. SITE can be served by GitHub Pages, or
by "python3 -m http.server" run inside it; a browser does not let a page
opened straight from the disk fetch files, so index.html needs one of the two.

Every array is in the data: where it is, its unit, copies, length, identity
and bounds, its place on the layout of units, its family, and what five UCSC
tracks have at its place. The sequences of all distinct units are there too,
so the page can show any array's unit and find a unit that is typed in.

The first map has one mark for each distinct unit, at the unit's place on the
layout, and the mark is a little larger the more arrays have that unit. An
array's place on that map is its unit's place.

It also writes the table behind the map, WORK/map.arrays.tsv: one row per
array with its place in the genome, its measures, its unit (a row of
WORK/units.tsv), its family, its place on the first map and its labels.

And it writes the map's numbers into the README at the top of the repository
(--readme), wherever that file marks one: <!--map:NAME--> before it and
<!--/map--> after. A mark that names something this script does not have
stops it. The pages and both write-ups link to where the site, the source and
the two large tables are in public (--pages, --repository; the tables are
files of the repository's release).

Needs numpy. The site comes to about 30 MB, no file over 10 MB.
"""
import argparse
import gzip
import html
import json
import os
import re
import shutil
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import RELATION, read_layout, read_units  # noqa: E402
import ramp_check  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
NAMED_UNITS = 12       # the units with most arrays that the first map names, each with its count
# tandem.py in the page runs in plain Python: 100,000 bases of reads took 4 seconds there, and 20,000 bases that are one
# satellite from end to end 40 seconds (place_check.py and the page's own check measure both). So:
SEARCHED_UP_TO = 200_000       # bases that tandem.py is given in the page: seconds for ordinary sequence, and it can be stopped
SEARCH_SLOW_FROM = 30_000      # from this many bases the page says that it can take minutes: a minute if all of it is satellite
SHUFFLED_UP_TO = 150           # the page shuffles a unit of up to this many bases; a longer one gets the count for its length
REVERSE = 200          # as place.py: of the units that would count a new unit among their nearest, this many are read
TIGHT, LOOSE = 0.75, 0.65        # two of a family's units alike, at the median: at or over the first is tight, under the second loose
INSIDE = 0.75          # a family "belongs to an element" when this share of its arrays lies inside one piece of one
CENSAT = {             # the labels of the centromere satellite annotation, said in full
    'none': 'none', 'ct': 'ct: between the satellites', 'censat': 'censat: other centromeric satellite',
    'hor': 'hor: alpha satellite, higher-order repeats', 'dhor': 'dhor: alpha satellite, diverged higher-order repeats',
    'mon': 'mon: alpha satellite, monomers', 'bsat': 'bsat: beta satellite', 'gsat': 'gsat: gamma satellite',
    'rDNA': 'rDNA: ribosomal DNA', 'hsat1A': 'hsat1A', 'hsat1B': 'hsat1B', 'hsat2': 'hsat2', 'hsat3': 'hsat3'}
CENSAT_SAID = {        # the same, for a sentence
    'hor': 'alpha satellite in higher-order repeats', 'dhor': 'alpha satellite in diverged higher-order repeats',
    'mon': 'alpha satellite as single monomers', 'bsat': 'beta satellite', 'gsat': 'gamma satellite', 'rDNA': 'ribosomal DNA',
    'censat': 'other centromeric satellites', 'hsat1A': 'HSat1A', 'hsat1B': 'HSat1B', 'hsat2': 'HSat2', 'hsat3': 'HSat3',
    'ct': 'the stretches between the satellites'}
STRIP_SAID = {'centromere satellite annotation': 'satellites of the centromere annotation'}
REPOSITORY = 'https://github.com/jlanej/tandemrepeats'       # where the scripts are in public
PAGES = 'https://jlanej.github.io/tandemrepeats/'            # where the site is served
TABLES = ('hs1.arrays.tsv.gz', 'map.arrays.tsv.gz')          # the table of arrays and the table behind the map, as files of the repository's release
GENOMES = ('genomes.html', '8 more haplotypes')              # the page beside these two that has more genomes on the same map, and what a link to it says
MONTHS = ('January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December')


def natural(name):
    m = re.match(r'chr(\d+)$', name)
    return (0, int(m.group(1)), '') if m else (1, 0, name)


def n(v):
    return f'{v:,.0f}'


def mb(v):
    return f'{v / 1e6:,.2f}' if v < 1e7 else f'{v / 1e6:,.1f}'


def pct(v, digits=0):
    return f'{100 * v:.{digits}f}%'


def of(a, b, what='', digits=0):
    """'12 of 40 arrays (30%)'."""
    return f'{n(a)} of {n(b)}{what} ({pct(a / b, digits)})' if b else f'{n(a)} of 0{what}'


def esc(s):
    return html.escape(str(s), quote=True)


def listing(pairs, floor=0.03, most=4, say=None):
    """'Alu 62%, simple repeat 29%' from [[name, share], ...]."""
    say = say or (lambda name: name)
    return ', '.join(f'{esc(say(name))} {pct(share)}' for name, share in pairs[:most] if share >= floor) or 'nothing above 3%'


def cen(name):
    return CENSAT.get(name, name)


def fam_link(e, text=None):
    """A family's name: a click highlights it on the maps."""
    return f'<a href="families.html#fam-{e["id"]}" data-show="fam:{e["id"]}">{esc(text or e["name"])}</a>'


def and_list(items):
    items = list(items)
    return items[0] if len(items) == 1 else ', '.join(items[:-1]) + ' and ' + items[-1]


# ---------------------------------------------------------------------------------------------- one array drawn

def drawing(ex):
    """One array as lines of text: the unit, then each copy under it, a differing base in a box."""
    unit = ex['unit']
    width = max(len(n(s)) for s in ex['starts'] if s is not None)
    top = 'unit' if ex['per_row'] == 1 else f'unit ×{ex["per_row"]}'
    width = max(width, len(top))
    lines = [f'<span class="pos">{top.rjust(width)}</span>  <span class="u">{unit}</span>']
    for start, row in zip(ex['starts'], ex['rows']):
        cells = []
        for c, u in zip(row, unit):
            cells.append(c if c in ' -' or c == u else f'<b>{c}</b>')
        lines.append(f'<span class="pos">{n(start).rjust(width)}</span>  ' + ''.join(cells).rstrip())
    whole = ex['drawn_from'] <= ex['start'] and ex['drawn_to'] >= ex['end']
    more = '' if whole else (f' Drawn: bases {n(ex["drawn_from"])} to {n(ex["drawn_to"])}, {n(ex["drawn_to"] - ex["drawn_from"] + 1)} '
                             f'of its {n(ex["end"] - ex["start"] + 1)}.')
    tracks = f'RepeatMasker: {esc(ex["rm"])}'
    if ex.get('element'):
        tracks += f' (inside {esc(ex["element"])})'
    if ex['censat'] != 'none':
        tracks += f'; centromere satellite annotation: {esc(ex["censat"])}'
    if ex.get('gene'):
        tracks += f'; overlaps the coding sequence of {esc(ex["gene"])}'
    cap = (f'<b>{ex["chrom"]}:{n(ex["start"])}-{n(ex["end"])}</b> &nbsp; {n(ex["period"])}-base unit × {ex["copies"]:,.1f} copies, '
           f'{ex["identity"]:.1f}% alike, {ex["bounds"]} bounds. {tracks}.{more}')
    return f'<div class="ex"><div class="cap">{cap}</div><pre class="seq">' + '\n'.join(lines) + '</pre></div>'


def two_lines(x):
    """A hundred bases, and under them the hundred that stand `shift` bases further on; a base that differs in a box."""
    width = len(n(x['from'] + x['shift']))
    second = ''.join(c if c == u else f'<b>{c}</b>' for c, u in zip(x['next'], x['first']))
    return (f'<pre class="seq"><span class="pos">{n(x["from"]).rjust(width)}</span>  <span class="u">{x["first"]}</span>\n'
            f'<span class="pos">{n(x["from"] + x["shift"]).rjust(width)}</span>  {second}</pre>')


# ---------------------------------------------------------------------------------------------- the families page

def card(e, said):
    c = e['check']
    units = '; '.join(f'<span class="mono">{esc(u["unit"] if len(u["unit"]) <= 34 else u["unit"][:31] + "…")}</span> ({n(len(u["unit"]))} bases) in {n(u["arrays"])} arrays'
                      for u in e['top_units'][:3])
    relation = listing(e['elements'], floor=0.02)
    if e['element_names'] and dict(e['elements']).get(RELATION[1], 0) >= 0.1:
        relation += f'; those inside one piece: {listing(e["element_names"], most=3)}'
        if e['element_place']:
            relation += (f', the array\'s middle at {pct(e["element_place"][1])} of the element\'s length '
                         f'(eight in ten between {pct(e["element_place"][0])} and {pct(e["element_place"][2])})')
    facts = [
        ('Unit length', f'median {n(e["period"][1])}; eight arrays in ten between {n(e["period"][0])} and {n(e["period"][2])} bases'),
        ('Copies', f'median {e["copies"][1]:,.1f}; {pct(e["two_copies"])} of arrays have fewer than 2.5'),
        ('Copies alike', f'median {e["identity"][1]:.1f}%; {pct(e["sharp"])} of arrays have sharp bounds'),
        ('Array length', f'median {n(e["length"][1])} bases; one in ten over {n(e["length"][2])}'),
        ('Commonest units', units),
        ('RepeatMasker has these arrays as', listing(e['rm']) + (f' (names: {listing(e["rm_names"], most=3)})' if e['rm_names'] else '')),
        ('What they are to interspersed elements', relation),
        ('Centromere satellite annotation', listing(e['censat'], say=cen)
         + (f'; by bases {listing(e["censat_bp"], most=3, say=cen)}' if e['censat_bp'] and e['censat_bp'][0][0] != 'none' else '')),
        ('Tandem Repeats Finder has there', listing(e['trf'], floor=0, most=3)),
        ('In a segmental duplication (SEDEF)', f'{pct(e["sd"])} of arrays'),
    ]
    if e['coding'] >= 0.02:
        facts.append(('On coding sequence', f'{pct(e["coding"])} of arrays overlap the coding sequence of a RefSeq gene, {n(e["genes_distinct"])} genes'
                      + (': ' + ', '.join(esc(name) for name, _ in e['genes'][:5]) + ' and others' if e['genes_distinct'] > 5 else
                         ': ' + ', '.join(esc(name) for name, _ in e['genes']))))
    facts.append(('Most arrays on', listing(e['chroms'], floor=0.02) + f'; by bases {listing(e["chroms_bp"], floor=0.02, most=3)}'))
    if c:
        facts.append(('Read base against base', f'two of its units picked at random are {c["inside"][1]:.2f} alike '
                      f'(a tenth of pairs under {c["inside"][0]:.2f}); one of its units and one from another family, {c["outside"][1]:.2f} '
                      f'({c["pairs"]} pairs of each kind)'))
    kin = f'{n(e["links_inside"])} links join two of its units'
    if e['kin']:
        kin += '; links to other families: ' + ', '.join(f'<a href="#fam-{k["id"]}">{esc(k["name"])}</a> {n(k["links"])}' if k['described'] else
                                                         f'{esc(k["name"])} {n(k["links"])}' for k in e['kin'])
    facts.append(('Links', kin))
    rows = ''.join(f'<div><span>{k}:</span> {v}</div>' for k, v in facts)
    about = f'<p class="what">{esc(e["about"])}</p>' if e['about'] else ''
    counted = ''
    if said:
        counted = ('<p class="dim" style="margin-bottom:0">Counted again, by code the rest of the map does not use:</p><ul class="counted">'
                   + ''.join(f'<li>{esc(line)}</li>' for line in said) + '</ul>')
    return (f'<section class="card fam" id="fam-{e["id"]}"><div class="head"><h3>{esc(e["name"])}</h3>'
            f'<span class="nums">{n(e["arrays"])} arrays · {mb(e["bp"])} Mb · {n(e["units"])} distinct units</span>'
            f'<a class="show" href="index.html#fam={e["id"]}">Show on the map</a></div>{about}{counted}<div class="facts">{rows}</div>'
            + ''.join(drawing(x) for x in e['examples']) + '</section>')


def families_page(g, claims, title):
    s = g['summary']
    fams = g['families']
    described = {e['id'] for e in fams}
    for e in fams:
        for k in e['kin']:
            k['described'] = k['id'] in described
    alone = s['alone']
    out = []
    w = out.append
    w(f'<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width, initial-scale=1">\n'
      f'<title>The families: {esc(title)}</title>\n<link rel="stylesheet" href="map.css">\n</head>\n<body class="viz-root">\n<main>')
    w(f'<h1>The families of the map, with their sequence</h1>')
    w(f'<p class="lede">The {len(fams)} families of tandem repeat units that are described one by one, out of the {n(s["families"])} on '
      f'<a href="index.html">the map of the tandem repeats of T2T-CHM13</a>: those with most arrays, those with most bases, and those named by hand. '
      'Each has its counts, what five UCSC tracks have at its arrays, and three of its arrays read out of the genome.</p>')
    w(f'<nav class="jump"><a href="index.html">The map</a><a class="also" href="{GENOMES[0]}">{GENOMES[1]}</a>'
      + ''.join(f'<a href="#fam-{e["id"]}">{esc(e["label"] or e["name"])}</a>' for e in sorted(fams, key=lambda e: -e['bp'])[:14])
      + '<a href="#none">in no family</a></nav>')
    w('<div class="card panel">')
    w(f'<p><b>What a family is.</b> Each unit was laid base against base along its {s["candidates"]} nearest units by word make-up. Two units '
      f'{s["linked"]} alike or more are linked, and a family is a community of the graph of links: a set of units with many links among themselves and few to the rest. '
      f'So a family is not everything its units are linked to; {n(s["links_between_families"])} of the {n(s["links"])} links ({pct(s["links_between_families"] / s["links"], 1)}) '
      'join two families, and each card names the families most linked to it. The tracks of RepeatMasker, the centromere satellite annotation, Tandem Repeats Finder, '
      'the segmental duplications and the genes took no part: they are set beside each family afterwards. Where a track agrees with a family, two methods agree, and neither is taken as the truth. '
      'A name was given by hand after reading the sequence and the tracks; a family with no such name is called by its commonest unit.</p>')
    w('<p><b>The counts.</b> Mb counts each base once, however many of the family\'s arrays hold it. The median is the value half of the arrays are under, and "eight in ten between" gives the tenth and the ninetieth part of a hundred. '
      '"Sharp bounds" are those that hold under the strict score of Tandem Repeats Finder; the rest are loose.</p>')
    w('<p class="legendline"><b style="background:none;color:inherit;font-family:inherit;padding:0">How to read a drawing.</b> The top line is the unit, and each line under it is one copy, '
      'read from the genome starting at the position on the left. '
      'A unit under 60 bases is written several times to fill the line (unit ×12 is the unit twelve times), and each line under it is that many copies. '
      'A base in a box, like <b>G</b>, differs from the unit. A dash in a copy is a base it lacks; a dash in the unit is a place where some copy has a base more. '
      'The drawing is exact: with the dashes taken out, the lines are the genome\'s own bases from the first position to the last, and the script that draws them stops if they are not.</p>')
    w('</div>')
    for e in [e for e in fams if e['named']]:
        w(card(e, claims['said'].get(e['name'])))
    rest = [e for e in fams if not e['named']]
    if rest:
        w('<h2>Described but not named by hand</h2><p class="dim">Called by their commonest unit.</p>')
        for e in rest:
            w(card(e, None))
    w(f'<section class="card fam" id="none"><div class="head"><h3>In no family</h3><span class="nums">{n(alone["arrays"])} arrays · {mb(alone["bp"])} Mb · '
      f'{n(alone["units"])} distinct units</span><a class="show" href="index.html#fam=0">Show on the map</a></div>'
      f'<p class="what">Arrays whose unit is not {s["linked"]} alike to any of its {s["candidates"]} nearest units by word make-up. Their units are longer than most: median {n(alone["period"][1])} bases, '
      f'eight in ten between {n(alone["period"][0])} and {n(alone["period"][2])}. RepeatMasker has them as {listing(alone["rm"], most=5)}. '
      f'{pct(alone["sharp"])} have sharp bounds. Some do have a relative that the search of {s["candidates"]} neighbours missed; '
      '<a href="index.html#limits">how many</a> is measured on the map page.</p></section>')
    w(f'<p class="dim" style="margin-top:24px">The other {n(s["not_described"]["families"])} families hold {n(s["not_described"]["arrays"])} arrays and {mb(s["not_described"]["bp"])} Mb between them, '
      f'the largest {mb(s["not_described"]["largest_bp"])} Mb. They are in the list beside the map, and in the table behind it.</p>')
    w('</main>\n</body>\n</html>')
    return '\n'.join(out) + '\n'


def families_table(g):
    """The described families as a table, for reading without the page."""
    s = g['summary']
    one = RELATION[1]
    out = ['# The families on the map of repeats', '',
           f'Written by `scripts/map/page.py`. {s["arrays"]:,} arrays, {s["units"]:,} distinct units, {s["families"]:,} families. '
           f'The {len(g["families"])} families listed are the 50 with most arrays, the 30 with most bases and those named by hand; '
           'the arrays whose unit is in no family are the last line.', '',
           'Mb counts each base once, however many of the family\'s arrays hold it. '
           '"Two of its units alike" is the median over 150 pairs of the family\'s units picked at random and laid base against base, '
           'beside the same for a unit of the family and one from another family. A value near 1 is a tight family; '
           'a low one is a chain of units in which each is like the next.', '',
           '| family | arrays | Mb | distinct units | unit length: tenth, median, nine tenths | copies, median | copies alike, median | sharp bounds '
           '| two of its units alike | one of its units and another family\'s | RepeatMasker has most of its arrays as | inside one piece of an element '
           '| in a segmental duplication | most arrays on |',
           '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- |']
    for e in g['families']:
        c = e['check'] or {'inside': [0, 0, 0], 'outside': [0, 0, 0]}
        out.append(f"| {e['name']} | {e['arrays']:,} | {e['bp'] / 1e6:.2f} | {e['units']:,} | {e['period'][0]:.0f}, {e['period'][1]:.0f}, {e['period'][2]:.0f} "
                   f"| {e['copies'][1]:.1f} | {e['identity'][1]:.1f}% | {100 * e['sharp']:.0f}% | {c['inside'][1]:.2f} | {c['outside'][1]:.2f} "
                   f"| {e['rm'][0][0]} {100 * e['rm'][0][1]:.0f}% | {100 * dict(e['elements']).get(one, 0):.0f}% | {100 * e['sd']:.0f}% "
                   f"| {', '.join(f'{name} {100 * share:.0f}%' for name, share in e['chroms'][:2])} |")
    a = s['alone']
    out.append(f"| in no family: no unit {s['linked']} alike among its {s['candidates']} nearest | {a['arrays']:,} | {a['bp'] / 1e6:.2f} | {a['units']:,} "
               f"| {a['period'][0]:.0f}, {a['period'][1]:.0f}, {a['period'][2]:.0f} | | | {100 * a['sharp']:.0f}% | | | {a['rm'][0][0]} {100 * a['rm'][0][1]:.0f}% | | | |")
    out += ['', '## By bases', '', 'The families that cover most bases, each base counted once.', '', '| family | Mb | arrays |', '| --- | ---: | ---: |']
    out += [f"| {e['name']} | {e['bp'] / 1e6:.2f} | {e['arrays']:,} |" for e in s['most_bases']]
    return '\n'.join(out) + '\n'


# ---------------------------------------------------------------------------------------------- the map page, under the maps

def shows(g, claims, longer, sat):
    s = g['summary']
    fams = g['families']
    by_name = {e['name']: e for e in fams}
    counts = claims['counts']
    alone = s['alone']
    total = s['arrays']
    out = []
    w = out.append
    w('<h2 id="shows">What the map shows</h2>')
    w('<p class="dim">Click a family\'s name to highlight it on the maps. Its counts and three of its arrays drawn base by base are on '
      '<a href="families.html">the families page</a>.</p><ul>')
    w(f'<li><b>Few units, many arrays.</b> The {n(total)} arrays have {n(s["units"])} distinct units once a unit\'s starting base and strand are set aside. '
      f'{n(s["units_shared"]["arrays"])} arrays ({pct(s["units_shared"]["arrays"] / total)}) share their unit with another array, and '
      f'{n(s["units_of_6_or_under"]["arrays"])} ({pct(s["units_of_6_or_under"]["arrays"] / total)}) have one of only {n(s["units_of_6_or_under"]["units"])} units of 6 bases or under'
      + (f': {sum(1 for u in s["named_units"] if len(u["unit"]) <= 6)} of the {len(s["named_units"])} units that the first map names are among them. ' if s.get('named_units') else '. ')
      + 'The first map therefore has one mark for each unit, not one for each array: a mark stands for all the arrays that have its unit, and pointing at it says how many.</li>')
    w(f'<li><b>Families.</b> Every unit was laid base against base along its {s["candidates"]} nearest units by word make-up, {n(s["pairs_aligned"])} pairs, '
      'which gives each pair a number for how alike the two are: two units that differ in one base in five are 0.8 alike, and two unrelated units about 0.5 '
      f'(<a href="#made">how it is measured</a>). Pairs {s["linked"]} alike or more are linked, {n(s["links"])} links, and a family is a community of that graph of links: '
      f'units with many links among themselves and few to the rest. That gives {n(s["families"])} families; {n(s["families_of"]["100"])} hold 100 distinct units or more and '
      f'{n(s["families_of"]["10"])} hold 10 or more. A family is not everything its units are linked to: {n(s["links_between_families"])} links '
      f'({pct(s["links_between_families"] / s["links"], 1)}) join two families, and a family\'s card names the families most linked to it. '
      f'{n(alone["units"])} units have no link, and the {n(alone["arrays"])} arrays with such a unit are in no family.</li>')
    w('<li><b>The largest families.</b> By arrays: ' + '; '.join(f'{fam_link(e)}, {n(e["arrays"])}' for e in s['most_arrays'][:5]) + '. '
      'By bases, each base counted once: ' + '; '.join(f'{fam_link(e)}, {mb(e["bp"])} Mb' for e in s['most_bases'][:5]) + '. '
      f'The two lists share little, so a family is described when it is among the 50 with most arrays or the 30 with most bases, or was named by hand: {len(fams)} families, '
      f'which hold {n(s["in_described"]["arrays"])} arrays ({pct(s["in_described"]["arrays"] / total)}). The other {n(s["not_described"]["families"])} families hold {n(s["not_described"]["arrays"])} arrays and '
      f'{mb(s["not_described"]["bp"])} Mb between them, the largest {mb(s["not_described"]["largest_bp"])} Mb.</li>')

    agree = [k for k in sat['kinds'] if k['kind'] != 'ct' and k['bp'] >= 5e6 and k['in_arrays'] >= 0.95 * k['bp'] and k['families']]
    differ = [k for k in sat['kinds'] if k['kind'] != 'ct' and k['in_arrays'] < 0.95 * k['bp']]
    if agree:
        w('<li><b>The large satellites come out of the sequence alone.</b> The centromere satellite annotation of T2T-CHM13 was made by other people with other methods '
          'and took no part here. Starting from it: '
          + '; '.join(f'of the {mb(k["bp"])} Mb it has as {CENSAT_SAID.get(k["kind"], k["kind"])}, {pct(k["in_arrays"] / k["bp"], 1)} lies inside arrays, '
                      f'{mb(k["families"][0]["bp"])} Mb of it in the family {fam_link(k["families"][0])}' for k in agree)
          + '. Two methods agree there. They differ for ' + and_list(CENSAT_SAID.get(k['kind'], k['kind']) for k in differ)
          + ', and <a href="#satellites">what the sequence shows where they differ</a> is set out below.</li>')

    checked = [e for e in fams if e['check']]
    tight = [e for e in checked if e['check']['inside'][1] >= TIGHT]
    loose = [e for e in checked if e['check']['inside'][1] < LOOSE]
    base = float(np.median([e['check']['outside'][1] for e in checked]))
    w(f'<li><b>Tight families and loose ones.</b> One unit of a family and one unit of another family are {base:.2f} alike at the median: that is what "unrelated" comes to on this scale. '
      f'In {len(tight)} of the {len(fams)} described families two of the family\'s own units picked at random are {TIGHT} alike or more: satellites, and repeats that sit inside one kind of '
      f'transposable element. In {len(loose)} they are under {LOOSE} alike: the families of short, simple units, which are chains in which each unit is like the next and the two ends '
      'are not alike. Each family\'s figure is on its card, and <a href="#limits">what a link between short units is worth</a> is measured below.</li>')

    alu = [by_name[name] for name in counts if name in by_name and 'arrangement' in counts[name]]
    if alu:
        def arranged(kind):
            got = [e for e in alu if counts[e['name']]['arrangement'] == kind]
            return got, ' and '.join(of(counts[e['name']]['arranged'], counts[e['name']]['arrays'], ' arrays') for e in got)
        whole, whole_said = arranged('a whole Alu, then a whole Alu')
        left, left_said = arranged('the left part of an Alu, then a whole Alu')
        right, right_said = arranged('a whole Alu, then the right part of an Alu')
        w(f'<li><b>Two Alu elements side by side read as a repeat, in three ways.</b> An Alu element is about 300 bases long. {len(alu)} families whose unit is an Alu or a large part of one hold '
          f'{n(sum(e["arrays"] for e in alu))} arrays; most have two copies. RepeatMasker, which was not used to make the families, has '
          + ('every one of those arrays' if min(e['rm'][0][1] for e in alu) == 1 else f'at least {int(1000 * min(e["rm"][0][1] for e in alu)) / 10:.1f}% of the arrays of each family')
          + ' as Alu. By its coordinates within each element:<ul>')
        if whole:
            w(f'<li>a unit of about {n(whole[0]["period"][1])} bases ({and_list(fam_link(e) for e in whole)}) is two whole Alus one after the other on one strand, in {whole_said};</li>')
        if left:
            c = counts[left[0]['name']]
            w(f'<li>a unit of about {n(left[0]["period"][1])} bases ({and_list(fam_link(e) for e in left)}) is the left part of an Alu, then a whole Alu, in {left_said}. '
              f'In the first of these families the left part stops at positions {c["stops_from"]} to {c["stops_from"] + 9} of the element in {of(c["stops_there"], c["arranged"], " of those")};</li>')
        if right:
            w(f'<li>a unit of about {n(right[0]["period"][1])} bases ({and_list(fam_link(e) for e in right)}) is a whole Alu, then the right part of one, in {right_said}.</li>')
        w('</ul>')
        cut = [(e, counts[e['name']]) for e in left + right if 'goes_on' in counts[e['name']]]
        if cut:
            w('In about half of these the other part of the cut Alu can be seen on the far side of the whole one, going on from the base where the cut part stopped: '
              + '; '.join(f'{of(c["goes_on"], c["arranged"])} of the {"left" if e in left else "right"}-part arrays of {fam_link(e)}' for e, c in cut)
              + '. There the "repeat" is one Alu that landed in the middle of another, read at one of its two joins. '
              'For the rest RepeatMasker has no such piece within 30 bases, and nothing is claimed about them.')
        w('</li>')

    one = RELATION[1]
    inside = [e for e in fams if dict(e['elements']).get(one, 0) >= INSIDE and e['element_names']]
    if inside:
        w(f'<li><b>Repeats that belong to a transposable element.</b> In {len(inside)} of the described families at least three arrays in four lie inside one piece of one kind of element: '
          + '; '.join(f'{fam_link(e)} (in {esc(e["element_names"][0][0])}' + (f' and {esc(e["element_names"][1][0])}' if len(e['element_names']) > 1 else '') + ')' for e in inside)
          + '. Such a repeat is part of the element\'s own sequence, and went wherever the element was copied to. '
          '<a href="#elements">Which elements hold arrays, and where along them</a>, is the next section.</li>')

    fingers = next((e for e in fams if counts.get(e['name'], {}).get('units_spaced')), None)
    if fingers:
        c = counts[fingers['name']]
        w(f'<li><b>Zinc fingers, found with no annotation.</b> {fam_link(fingers)}: {n(fingers["arrays"])} arrays with a unit of {n(fingers["period"][1])} bases, each unit coding for one '
          'C2H2 zinc finger of 28 amino acids. That such arrays exist is well known: the finger array of PRDM9 is a textbook minisatellite (<a href="#known">what was known</a>). '
          'What the map adds is that they come out as one family from the sequence alone, and that RepeatMasker has '
          + ('nothing at any of them. ' if dict(fingers['rm']).get('none', 0) == 1 else f'nothing at {pct(dict(fingers["rm"]).get("none", 0))} of them. ')
          + f'{of(c["units_spaced"], c["units"], " of its units")} spell the cysteine and histidine spacing of a finger in a reading frame with no stop, against '
          f'{of(c["other_spaced"], c["other_units"], " other units of 84 bases")} and {c["shuffled_spaced"]} of the family\'s own units with their bases shuffled. '
          f'{of(c["coding"], c["arrays"], " of its arrays")} overlap the coding sequence of a RefSeq gene, {n(c["genes"])} genes, {n(c["genes_named"])} of them with the name of a zinc-finger gene. '
          + ('The family does not hold every such array: the finger array of PRDM9 itself is in another, small family.' if not c.get('prdm9_here', 1) else '') + '</li>')

    w(f'<li><b>Arrays in no family.</b> {n(alone["arrays"])} arrays ({pct(alone["arrays"] / total, 1)}, {mb(alone["bp"])} Mb) have a unit that is not {s["linked"]} alike to any of its '
      f'{s["candidates"]} nearest units by word make-up: the scattered dots between the islands of the first map. Their units are longer than most (median {n(alone["period"][1])} bases, '
      f'a tenth over {n(alone["period"][2])}), and RepeatMasker has nothing for {pct(dict(alone["rm"]).get("none", 0))} of them. '
      f'<a href="families.html#none" data-show="fam:0">Highlight them</a>.</li>')
    rel = s['relation']
    w(f'<li><b>Beside the rest of the genome.</b> {n(total - rel[RELATION[0]])} arrays ({pct(1 - rel[RELATION[0]] / total, 1)}) overlap an interspersed element by 30 bases or more (or by half of the array, if it is shorter than 60), '
      f'{n(s["sd"]["arrays"])} ({pct(s["sd"]["arrays"] / total, 1)}) lie in a segmental duplication, and {n(s["coding"]["arrays"])} overlap the coding sequence of a gene. '
      f'{n(longer["summary"]["arrays"])} more repeats have a unit too long for <code>tandem.py</code> and are drawn as rings. Those are the next sections.</li>')
    w('</ul>')
    return '\n'.join(out)


def elements_section(elements):
    E = elements['summary']
    rel = [int(E['relation'][str(k)]) for k in range(4)]
    total = sum(rel)
    classes = {row['relation']: row['classes'] for row in E['by_class']}
    top = lambda key, most: ', '.join(f'{esc(name.split("/")[-1])} {n(count)}' for name, count in classes.get(key, [])[:most])     # noqa: E731
    rows = elements['elements']
    by_name = {r['name']: r for r in rows}
    out = []
    w = out.append
    w('<h2 id="elements">Arrays inside transposable elements</h2>')
    w('<p>An interspersed repeat is a copy of a transposable element (an Alu, an L1, the remains of a retrovirus, a DNA transposon, an SVA) left somewhere in the genome. '
      'A tandem repeat is a unit copied side by side. They are different things, and this section asks how they meet. It adds no dot to the maps and moves none: '
      'each array gets a label, read off UCSC\'s RepeatMasker track, and nothing more.</p>')
    w('<div class="scrollx"><table style="max-width:1000px;margin:8px 0 12px"><tr><th>What the array is to the elements RepeatMasker has there</th><th class="n">arrays</th><th class="n">share</th><th>most are</th><th></th></tr>')
    said = ['No interspersed element overlaps it by 30 bases (or by half of it, if it is shorter than 60)',
            'It lies inside one piece of an element: one element overlaps it, and holds nine tenths of it or more',
            'It runs over two or more pieces, all of one class and on one strand',
            'Anything else: elements of different classes or strands, or one element that holds less than nine tenths of it']
    most = ['', top('inside one piece', 5), top('over two or more pieces of one class', 3), '']
    for k in range(4):
        w(f'<tr><td>{said[k]}</td><td class="n">{n(rel[k])}</td><td class="n">{pct(rel[k] / total, 1)}</td><td>{most[k]}</td>'
          f'<td><button class="show" data-show="rel:{k}">highlight</button></td></tr>')
    w('</table></div>')
    w(f'<p>For every piece of an element RepeatMasker also gives the bases of the element\'s own consensus sequence that the piece corresponds to. So for the {n(rel[1])} arrays that lie inside '
      f'one piece, the place of the array along the element can be read off. The table below has one line for each kind of element with at least {E["fewest"]} such arrays '
      f'({n(E["names"])} kinds, {n(E["arrays_in_listed"])} arrays): how many pieces of it the genome holds, how many of those hold an array, and a strip that shows where along the element '
      'the arrays lie, from the element\'s first base on the left to its last on the right, darker where more arrays lie. Click a line to highlight its arrays on the maps.</p>')
    often = sorted([r for r in rows if r['pieces'] >= 100], key=lambda r: -r['pieces_with'] / r['pieces'])[:8]
    w('<ul><li><b>Elements in which most pieces hold an array.</b> '
      + '; '.join(f'{esc(r["name"])}, {pct(r["pieces_with"] / r["pieces"])} of {n(r["pieces"])} pieces, most arrays at {100 * r["peak"][0]:g} to {100 * r["peak"][1]:g}% of its length'
                  for r in often)
      + '. Where most pieces of an element hold an array at one place along it, the repeat is in the element\'s own sequence.</li>')
    alus = [by_name[name] for name in ('AluJb', 'AluSx', 'AluY', 'AluYb8', 'AluYa5') if name in by_name]
    if len(alus) >= 3:
        w('<li><b>Alu: the tail.</b> The arrays inside one Alu lie in the last tenth of the element, the run of A that an Alu ends in, and for the older kinds also at the A-rich stretch in its middle. '
          'The share of pieces that hold an array: ' + ', '.join(f'{esc(r["name"])} {pct(r["pieces_with"] / r["pieces"], 1)}' for r in alus)
          + '. AluYa5 and AluYb8 are the kinds that spread most recently and AluJb the oldest of these, and it is published that the A tail is longest in the kinds still spreading '
          '(<a href="#known">what was known</a>). A piece is not always a whole element, and pieces of the older kinds are more often incomplete, so these shares are not a clean measure of the tail.</li>')
    w('</ul>')
    w('<p class="dim">RepeatMasker\'s reading of which element a stretch belongs to, and of where in the element it lies, is taken as given in this section and was not checked against the sequence. '
      'The arrays and the families were made without it.</p>')
    w('<p><input type="text" id="elements-filter" placeholder="filter: LTR12, L1PA, SVA, ERVK …"> '
      '<label class="inline"><input type="checkbox" id="elements-all"> show all kinds, not the first 40</label></p>')
    w('<div class="scrollx"><table id="elements-table"></table></div>')
    return '\n'.join(out)


def long_section(longer):
    L = longer['summary']
    rows = longer['arrays']
    named = [r for r in rows if r['genes']]
    out = []
    w = out.append
    w('<h2 id="long">Repeats with a longer unit</h2>')
    w(f'<p><code>tandem.py</code> looks for units of up to {n(L["longest_reach"])} bases. A repeat with a longer unit is thousands of bases copied side by side, and copies of that size are in UCSC\'s track of '
      'segmental duplications found by SEDEF, as pairs of places. The pairs that lie on one chromosome and one strand, with the second copy starting before the first has ended or right after it, '
      f'were taken as candidates: {n(L["candidates"])} stretches. A track is another reading, so each candidate was put to the sequence, with a test that uses no alignment: '
      f'of the {L["word"]}-base words in the stretch, what share stands again exactly one unit further on? With copies 97% alike about six words in ten do; in sequence that does not repeat, almost none. '
      f'{n(L["arrays"])} candidates passed (at least 1.9 copies, and at least {round(100 * LONG_PASS)} words in 100 standing again, which is what copies about {pct(LONG_PASS ** (1 / L["word"]))} alike give): {mb(L["bp"])} Mb in all. '
      f'{n(L["not_held"])} of them are less than half covered by arrays of <code>tandem.py</code>, and together they hold {mb(L["bp_not_held"])} Mb that no array covers.</p>')
    w('<p>They are the rings on the second map and the boxes on the third. A ring is not a dot: it comes from a track and a check, not from <code>tandem.py</code>, and it has no place on the first map and no family. '
      f'Most are repeats that are known by name. {n(len(named))} hold coding sequence, among them '
      + '; '.join(f'{esc(", ".join(r["genes"][:3]))}{" and others" if r["genes_count"] > 3 else ""} ({n(r["unit"])} bases × {r["copies"]:,.1f})'
                  for r in [r for r in named if not r['genes'][0].startswith('LOC')][:8])
      + '. Click a line to see the repeat on its chromosome and to read its first bases beside the bases one unit on.</p>')
    w('<p class="dim">What this layer cannot show: a repeat with a long unit that SEDEF does not report as a pair of places is not a candidate, so the list is what one track and one check agree on, not every such repeat. '
      'A candidate can be a stretch in which arrays of one unit lie between other sequence, so the table gives the share of the stretch that repeats at the unit, and the copies are counted in that share only. '
      '"Copies alike" is worked out from the share of words that stand again (its sixteenth root) and is a rough figure. Higher-order repeats of alpha satellite have units of this length too, '
      'and are in the arrays under their shorter unit of about 171 bases wherever that unit is alike enough from copy to copy.</p>')
    w('<p><label class="inline"><input type="checkbox" id="long-all"> show all, not the 30 longest</label></p>')
    w('<div class="scrollx"><table id="long-table"></table></div>')
    return '\n'.join(out)


def shuffled(t):
    """'12 of 20' from a tally of shuffles: [made, the unit itself again, another unit of the map, alike to one, of those in its family]."""
    if not t:
        return ''
    if not t[0]:
        return 'cannot be shuffled'
    return f'{t[1] + t[2] + t[3]} of {t[0]}'


def backwards(b, family, placed=True):
    """What became of a unit read backwards, set beside where the unit itself was placed."""
    if not b:
        return ''
    if b[0] == 'again':
        return 'the unit itself'
    if b[0] == 'none':
        return 'no relative'
    return 'placed, in the same family' if placed and b[2] == family else 'placed elsewhere'


def back_clause(b, family, placed=True):
    """The same as a sentence."""
    if not b:
        return ''
    if b[0] == 'again':
        return ' Read backwards it is the same unit.'
    if b[0] == 'none':
        return ' Read backwards it has no relative.'
    if placed and b[2] == family:
        return f' Read backwards it lands in the same family, {b[1]:.2f} alike to one of its units.'
    return ' Read backwards it is placed elsewhere.'


def placed_said(r):
    if r['how'] == 'same':
        return 'the same unit'
    if r['how'] == 'alike':
        return f'alike, {r["alike"]:.2f}'
    return f'no relative (most alike {r["alike"]:.2f})'


def reads_part(r, large):
    """The check of placing on real reads of the genome the map was made from, from what place_demo.py counted.

    large: the large stretches that Tandem Repeats Finder reports and no array holds, as satellites.py listed them."""
    out = []
    w = out.append
    total = r['arrays']
    w('<h3 style="margin-top:22px">The check on real reads</h3>')
    w('<p>A read of the genome the map was made from is new sequence with a known answer. The assembly was built from such reads, but no read is the assembly: each has its own errors, and ends where it ends. '
      f'The reads at the start of one public run of long accurate reads of CHM13 ({esc(r["run"])}: {n(r["reads"])} reads of {n(r["read_length"][0])} to {n(r["read_length"][2])} bases, {mb(r["bases"])} Mb) '
      f'were placed like any new sequence: {n(total)} arrays in {n(r["reads_with_arrays"])} of them, found in {r["seconds_to_find"]} seconds and placed in {r["seconds_to_place"]}. '
      f'{n(r["how"]["same"])} ({pct(r["how"]["same"] / total)}) have the same unit as an array of the map, {n(r["how"]["alike"])} ({pct(r["how"]["alike"] / total)}) are alike to one '
      f'and {n(r["how"]["none"])} ({pct(r["how"]["none"] / total, 1)}) have no relative.</p>')
    if 'at_their_place' not in r:
        w(f'<p class="dim">Where the reads come from was not looked up: {esc(r.get("why_no_places", ""))}.</p>')
        return '\n'.join(out)
    c = r['cut_from_the_assembly']
    kinds = (('own', 'an array with the very same unit'), ('alike_there', 'an array with a unit alike to it'), ('other_there', 'arrays, none with a unit alike to it'), ('nothing_there', 'no array'))

    def column(table):
        got = {k: sum(row[k] for row in table.values()) for k, _ in kinds}
        return got, sum(got.values())

    (mine, known), (theirs, cut_known) = column(r['at_their_place']), column(c['at_their_place'])
    w(f'<p>To see whether those answers are right, each read was laid on the genome with minimap2 to learn where it comes from; {n(r["reads_at_a_sure_place"])} of the {n(r["reads"])} have a place that is sure. '
      f'Each of their arrays was then set beside the arrays the map has at that place. The same was done with those {n(c["stretches"])} stretches cut from the assembly, which end where the reads end and have none of their errors.</p>')
    w('<div class="scrollx"><table style="max-width:860px;margin:8px 0 12px"><tr><th>what the map has where the array comes from</th><th class="n">arrays of the reads</th>'
      '<th class="n">arrays of the same stretches cut from the assembly</th></tr>')
    for k, said in kinds:
        w(f'<tr><td>{said}</td><td class="n">{n(mine[k])} ({pct(mine[k] / max(1, known), 1)})</td><td class="n">{n(theirs[k])} ({pct(theirs[k] / max(1, cut_known), 1)})</td></tr>')
    w(f'<tr><td>all</td><td class="n">{n(known)}</td><td class="n">{n(cut_known)}</td></tr></table></div>')
    same_row = r['at_their_place']['same']
    astray = sum(same_row.values()) - same_row['own']
    one, cut_one = r['unit_at_one_place'], c['unit_at_one_place']
    w(f'<p>A stretch cut from the assembly gets the map\'s own answer whatever its ends: {pct(theirs["own"] / max(1, cut_known), 1)}. A real read gets it for {pct(mine["own"] / max(1, known), 1)} of its arrays, '
      f'and for {pct((mine["own"] + mine["alike_there"]) / max(1, known), 1)} it gets that unit or one alike to it. The difference between the two columns is what a read\'s own bases add: '
      'its sequencing errors, and any place where the cells that were sequenced differ from the assembly.</p>')
    w(f'<p>The answer "the same unit" does not by itself name the place a read comes from. Of the {n(sum(same_row.values()))} arrays of the reads with that answer, {n(astray)} have another unit, or no array, where they come from: '
      'the unit as the read has it is on the map somewhere else, which for a short unit is nearly always so. '
      f'For a unit that the map has at one place only, the answer does name the place: {n(one[1])} of {n(one[0])} such arrays of the reads come from it '
      f'({n(cut_one[1])} of {n(cut_one[0])} in the stretches cut from the assembly).</p>')
    o, co = r['other_way'], c['other_way']
    w(f'<p>The other way round: of the {n(o["map_arrays_inside"])} arrays of the map that lie wholly inside one of these reads, {n(o["shown_with_the_same_unit"])} ({pct(o["shown_with_the_same_unit"] / max(1, o["map_arrays_inside"]))}) '
      f'are found in the read with the same unit, {n(o["shown_with_another_unit"])} with another, and {n(o["map_arrays_inside"] - o["shown_with_the_same_unit"] - o["shown_with_another_unit"])} are not found. '
      f'In the stretches cut from the assembly: {n(co["shown_with_the_same_unit"])} ({pct(co["shown_with_the_same_unit"] / max(1, co["map_arrays_inside"]))}), {n(co["shown_with_another_unit"])} '
      f'and {n(co["map_arrays_inside"] - co["shown_with_the_same_unit"] - co["shown_with_another_unit"])}.</p>')
    lone = [e for e in r['examples'].get('nothing_there', []) if e['end'] - e['start'] + 1 >= 5000]
    if lone:
        e = lone[0]
        chrom, span = e['where'].split(':')
        g0, g1 = (int(v.replace(',', '')) for v in span.split('-'))
        hole = next((h for h in large if h['chrom'] == chrom and h['start'] <= g1 and h['end'] >= g0), None)
        w(f'<p>Where a read has an array and the map has none, the read is not thereby wrong. The longest such array here is {n(e["end"] - e["start"] + 1)} bases of read {esc(e["read"])}, '
          f'{n(e["period"])} bases × {e["copies"]:,.1f}, {e["alike"]:.2f} alike to a unit of the family "{esc(e["family_name"])}". The read comes from {esc(e["where"])}'
          + (f', which lies in {hole["chrom"]}:{n(hole["start"])}-{n(hole["end"])}, a stretch that Tandem Repeats Finder reports too and no array holds (<a href="#finder">beside Tandem Repeats Finder</a>).</p>' if hole
             else ', where the table of arrays has nothing.</p>'))
    w('<p class="dim">Not tried: reads with more errors than these, short reads, and reads of another person, for which there is no answer to check against.</p>')
    return '\n'.join(out)


PYODIDE = ('pyodide.mjs', 'pyodide.asm.mjs', 'pyodide.asm.wasm', 'python_stdlib.zip', 'pyodide-lock.json')       # what the page needs of Pyodide to run tandem.py


def detector_files(site):
    """The files of Pyodide in the site, name -> bytes, or None while they are not all there: then the page places units only."""
    folder = os.path.join(site, 'pyodide')
    if not all(os.path.exists(os.path.join(folder, name)) for name in PYODIDE):
        return None
    return {name: os.path.getsize(os.path.join(folder, name)) for name in PYODIDE}          # what a browser fetches of it


def agreement(check):
    """How far the page's own placing gave place.py's answers, from what the page counted (place_check.py): a sentence, and the units that differ."""
    parts, differ = [], []
    for key, what in (('put_back', 'units of the map that were taken out and placed as new'), ('reads', 'distinct units of the arrays found in long accurate reads of the map\'s own genome')):
        t = check.get(key)
        if not t:
            continue
        parts.append(f'{n(t["both"])} of the {n(t["units"])} {what}' if t['both'] < t['units'] else f'all {n(t["units"])} {what}')
        differ += t['differ']
    return parts, differ


def finer(check):
    """Beyond the answer and the family: how often the number, the unit stood on and the count of links were the same, and why not always."""
    rows = [check[key] for key in ('put_back', 'reads') if check.get(key)]
    if not rows:
        return ''
    units = sum(t['units'] for t in rows)
    number, stands, links = (sum(t[key] for t in rows) for key in ('number', 'stands_on', 'links'))
    text = (f'Beyond that, of the {n(units)} units the number for how alike was the same to three decimals for {n(number)}, the unit of the map it is placed on for {n(stands)}, '
            f'and the count of links for {n(links)}. ')
    off = units - links
    if off and 'links_differ_at_the_line' in rows[0]:
        at_line = sum(t['links_differ_at_the_line'] for t in rows)
        text += (('Every one' if at_line == off else f'{n(at_line)}') + f' of the {n(off)} with another count of links has a unit of the map on a line that decides which units are read against the new one. '
                 'The two programs do that sum in different precision and can fall on different sides of such a line; a unit taken out of the map and put back lies on one '
                 'for every unit that had it as its thirtieth neighbour, so this check shows it more than new sequence does. ')
    back = check.get('reads') or {}
    if 'backwards_answer' in back:
        text += (f'Read backwards, the {n(back["units"])} units of the reads got the same answer and family for '
                 + ('all of them' if back['backwards_answer'] == back['units'] else n(back['backwards_answer'])) + f', and the same number for {n(back["backwards"])}. ')
    return text


def seconds_said(x):
    return 'under a second' if x < 1 else f'{x:.0f} seconds' if x < 120 else f'{x / 60:.0f} minutes'


def share_in_arrays(placed):
    """The share of a placed file's bases that lie in its arrays, each base once."""
    total = sum(q['length'] for q in placed['sequences'])
    by = {}
    for a in placed['arrays']:
        by.setdefault(a['name'], []).append((a['start'], a['end']))
    covered = 0
    for spans in by.values():
        end = None
        for lo, hi in sorted(spans):
            lo = lo if end is None else max(lo, end + 1)
            if hi >= lo:
                covered += hi - lo + 1
                end = hi
    return covered / total if total else 0.0


def detector_times(rows, demo_share=None, short=False):
    """What tandem.py took in the page, where it has no compiled part: ordinary sequence beside sequence that is mostly repeat."""
    timed = [q for q in rows if q['name'].startswith('about ')]
    slow = next((q for q in rows if q['name'].startswith('one satellite')), None)
    most = next((q for q in rows if q['name'].startswith('at the limit')), None)
    demo = next((q for q in rows if q['name'].startswith('the demonstration')), None)
    if not timed:
        return ''
    if short:
        return (f'It has no compiled part there: {seconds_said(timed[-1]["seconds"])} for {n(timed[-1]["bases"])} bases of such reads'
                + (f', {seconds_said(slow["seconds"])} for {n(slow["bases"])} bases of one satellite' if slow else '') + '.')
    said = []                                  # times that read the same are said once
    for q in timed:
        if said and said[-1][0] == seconds_said(q['seconds']):
            said[-1][1].append(q['bases'])
        else:
            said.append([seconds_said(q['seconds']), [q['bases']]])
    text = ('It has no compiled part there, so it is slower than on the command line. Ordinary sequence is still quick: '
            + ', '.join(f'{t} for {" and for ".join(n(b) for b in bases)} bases' for t, bases in said) + ' of reads. ')
    if slow:
        text += (f'Sequence that is repeat from end to end is not: {seconds_said(slow["seconds"])} for {n(slow["bases"])} bases of one satellite'
                 + (f', {seconds_said(most["seconds"])} for {n(most["bases"])} bases of one alpha satellite array, which is as much as the page takes' if most else '')
                 + (f', and {seconds_said(demo["seconds"])} for the {n(demo["bases"])} bases of the demonstration'
                    + (f', {pct(demo_share)} of which lie in arrays' if demo_share else '') if demo else '') + '. ')
    return text + 'These are the times on the computer it was tried on; the time goes with how much of the sequence is repeat, and with how long its arrays are, not with its length. '


def in_page(check, detector, s, units, fetched, demo_share=None):
    """What the page says of placing done in the page itself: the box, what it does, and how it was set beside the command line."""
    out = []
    w = out.append
    w('<div class="placebox"><label for="place-text"><b>Place a sequence here.</b> Paste a unit or a repeat written out'
      + (', or any sequence, as plain bases or as FASTA:' if detector else ':') + '</label>'
      '<textarea id="place-text" rows="4" spellcheck="false" placeholder="CAGCAGCAGCAGCAG"></textarea>'
      '<div><button id="place-unit">Place it as one unit</button> '
      + ('<button id="place-search">Find its repeats and place them</button> '
         '<label class="inline file">or open a FASTA file: <input type="file" id="place-fasta" accept=".fa,.fasta,.fna,.gz,.txt,text/plain"></label> ' if detector else '')
      + '<button id="place-stop" hidden>Stop</button></div>'
      '<div class="dim" id="place-status" hidden></div></div>')
    w('<p><b>As one unit.</b> What you paste is taken as the unit of a repeat, and a repeat written out is first read as its unit: CAGCAGCAG is AGC. '
      'The box above the maps does the same with a unit typed there. The answer is one of the three below, with the units of the map most alike to yours, how alike each is, and its family; '
      'the unit is marked on the maps and listed under this box. '
      f'To place a unit the page goes through every one of the {n(units)} units of the map, as the making of the map did: nothing is estimated, and no smaller index stands in for the map. '
      f'The first use fetches {fetched / 1e6:.1f} MB more.</p>')
    if detector:
        d = (check or {}).get('detector') or {}
        rows = d.get('sequences') or []
        text = ('<p><b>Any sequence.</b> <code>tandem.py</code> itself looks for the tandem arrays of what you paste or open, here in your browser: the same file as on the command line, '
                f'run by Python built for the browser (Pyodide, {sum(detector.values()) / 1e6:.1f} MB, fetched from this site the first time you ask and not before). '
                'Each array\'s unit is then placed as above. ')
        if rows and not d.get('failed'):
            same = sum(1 for q in rows if q['same'])
            text += (f'It was set beside the command line on {len(rows)} inputs, among them the demonstration below and the two test loci of the repository, {n(sum(q["bases"] for q in rows))} bases in all, and gave '
                     + ('the same arrays line for line on every one. ' if same == len(rows) else f'the same arrays line for line on {same} of them. '))
            text += detector_times(rows, demo_share)
        text += (f'The page takes up to {n(SEARCHED_UP_TO)} bases, shows the time that has passed and can be stopped; for more, and for many files, the command line is the place.</p>')
        w(text)
    if check:
        parts, differ = agreement(check)
        if parts:
            text = ('<p><b>The page set beside <code>place.py</code>.</b> Both were given the same units, and the page gave the same answer and the same family for ' + ' and for '.join(parts) + '. ')
            if differ:
                text += (f'The {len(differ)} that differ: ' + '; '.join(
                    f'a unit of {n(e["length"])} bases, {HOW[e["page"][0]]} here ({e["page"][1]:.2f}) and {HOW[e["place_py"][0]]} there ({e["place_py"][1]:.2f})' for e in differ[:6])
                    + ('; and others. ' if len(differ) > 6 else '. '))
            pairs = check.get('pairs')
            if pairs:
                text += ('Its measure of how alike two units are gave the number of <code>alike.py</code> for '
                         + (f'all {n(pairs["pairs"])} pairs it was tried on. ' if pairs['same'] == pairs['pairs'] else f'{n(pairs["same"])} of the {n(pairs["pairs"])} pairs it was tried on. '))
            text += finer(check)
            text += ('<code>scripts/map/place_check.py</code> writes the units and what <code>place.py</code> answers, and this page, opened with <code>#check=</code> and that file after its address, counts.</p>')
            w(text)
    w('<p class="dim">What you paste or open stays in your browser and goes nowhere. On the command line, <code>scripts/map/place.py</code> does the same for any amount of sequence, '
      'and this page can show what it wrote.</p>')
    return out


HOW = {'same': 'the same unit', 'alike': 'alike', 'none': 'no relative'}


def in_page_said(check, detector, units, demo_share=None, short=False):
    """Placing done in the page itself, said in one paragraph for the write-up and the README."""
    text = ('The page itself places what is pasted into it. A unit, or a repeat written out, is placed by the page\'s own script, `scripts/map/placing.js`, '
            f'which goes through every one of the {n(units)} units of the map as the making of the map did, so nothing is estimated.')
    parts = agreement(check)[0] if check else []
    if parts:
        text += ' Given the same units as `place.py`, it gave the same answer and the same family for ' + ' and for '.join(parts) + '.'
    if detector:
        d = (check or {}).get('detector') or {}
        rows = d.get('sequences') or []
        text += ' For any sequence, the page runs `tandem.py` itself in the browser, by Python built for it (Pyodide, kept in `docs/pyodide/` so that nothing is fetched from another site)'
        if rows and not d.get('failed'):
            same = sum(1 for q in rows if q['same'])
            text += ', and it gave the command line\'s arrays line for line on ' + ('all ' if same == len(rows) else f'{same} of ') + f'{len(rows)} test inputs'
        text += f'. It takes up to {n(SEARCHED_UP_TO)} bases. ' + (detector_times(rows, demo_share, short) if rows and not d.get('failed') else 'It has no compiled part there, so it is slower.')
    return text


def place_section(d, s, sat, check=None, detector=None, fetched=0, demo_share=None):
    """The section on placing new sequence, from what place_demo.py wrote (d), or a short one without it."""
    out = []
    w = out.append
    w('<h2 id="place">Placing a new sequence</h2>')
    w('<p>The map places an array by its unit alone, so sequence it has never seen can be placed on it by the same steps: a read, a contig, an insertion, a whole assembly. '
      'This page does it for what you paste into it, and <code>scripts/map/place.py</code> does it on the command line. Nothing on the map moves.</p>')
    out += in_page(check, detector, s, s['units'], fetched, demo_share)
    w('<ol>'
      '<li><code>tandem.py</code> finds the tandem arrays of the new sequence. A record with none gets the answer <b>no array</b>: nothing here repeats side by side as <code>tandem.py</code> sees it, '
      'and the map has nothing to say about it. It cannot name an interspersed repeat or a piece of a duplication; that takes a library of such elements, which is what RepeatMasker has.</li>'
      '<li>Each array\'s unit is read as a circle with no strand. If the map has that very unit, the answer is <b>the same unit</b>, with the arrays of T2T-CHM13 that have it. '
      'For a unit found at one place in the genome, that names the place.</li>'
      f'<li>If not, the unit is laid base against base along its {s["candidates"]} nearest units by word make-up, and along every unit that would count it among its own {s["candidates"]} nearest, as when the map was made. '
      f'Units {s["linked"]} alike or more are its links. With links the answer is <b>alike</b>: its family is the one most of its links go to, and its place on the first map is that of the most alike unit of that family. '
      'The layout is not worked out again and nothing is fitted to it: the new array takes the place of a unit that is already there, so it adds no distance to a view on which distances mean nothing.</li>'
      f'<li>With no link the answer is <b>no relative</b>, with the most alike unit and how alike it is.</li></ol>')
    w('<p>Sequence in which two copies of a transposable element lie side by side does get an answer, because that reads as an array: two Alu elements in a row are placed in one of the Alu families, '
      'and the family says what its arrays are to the elements (the demonstration has one).</p>')
    w('<p><b>Every placement carries its chance level</b>, made in two ways. The unit\'s own bases are shuffled 20 times and each shuffle is put through the same steps: a shuffle has the same bases in another order and no relatives. '
      'And the unit is read backwards, from its last base to its first on the same strand, and that is placed too: it keeps every simple stretch the unit has, and has no relatives either. '
      'If the shuffles are placed about as often as the unit is, or the backward reading lands in the family the unit was placed in, the placement says what the unit is made of and no more. '
      'If no shuffle is placed and the backward reading has no relative, it is a statement about sequence. '
      'The backward reading is the harder of the two to pass, as the whole chromosome below shows and as is published for other kinds of sequence (<a href="#known">what was known</a>): '
      'a shuffle breaks up the simple stretches that a unit shares with its family. Go by the backward reading where the two differ. '
      f'In the page the backward reading is always placed, and a unit of up to {SHUFFLED_UP_TO} bases is shuffled as on the command line; a longer one, and the units of a sequence with many arrays, '
      'get the count for units of their length from the check on the whole map instead (<a href="#limits">what it cannot show</a>).</p>')
    w('<pre class="seq">python3 scripts/map/place.py WORK new.fa &gt; placed.tsv              # one line per array, and one per record with no array\n'
      'python3 scripts/map/place.py WORK new.fa --json placed.json &gt; placed.tsv   # and a file this page can open</pre>')
    w('<p><button id="placed-demo">Show the demonstration on the maps</button> '
      '<label class="inline file">or open a file written by <code>place.py --json</code>: <input type="file" id="placed-file" accept=".json,application/json"></label> '
      '<button id="placed-clear" hidden>Take it off the maps</button></p>')
    w('<p class="dim">The file is read by your browser and goes nowhere. On the first two maps ◆ is an array with the same unit as an array of the map, ◇ one that is alike, '
      'and × (second map only) one with no relative. A unit that was typed in has no copies to count, so it is marked on the first map only. '
      'A new sequence has no place on the chromosomes of T2T-CHM13, so the third map shows it only when you highlight the unit or the family it was placed on.</p>')
    w('<div id="placed"></div>')
    if not d:
        w('<p class="dim">No demonstration was built with this page: <code>python3 scripts/map/place_demo.py WORK FETCHED</code> makes one.</p>')
        return '\n'.join(out)

    b = d['put_back']
    w('<h3 style="margin-top:22px">The check: units of the map taken out and placed again</h3>')
    inside = sum(r['in_a_family'] for r in b['by_unit_length'])
    back = sum(r['back_in_its_family'] for r in b['by_unit_length'])
    alone = sum(r['in_no_family'] for r in b['by_unit_length'])
    still = sum(r['still_in_none'] for r in b['by_unit_length'])
    w(f'<p>{n(b["units"])} units of the map were taken out one at a time and each was placed as if it were new. Of the {n(inside)} that are in a family, {n(back)} ({pct(back / inside, 1)}) came back to their own; '
      f'of the {n(alone)} in no family, {n(still)} came back with no relative. So the rule for a new unit gives the map\'s own answer for a unit of the map.</p>')
    w('<div class="scrollx"><table style="max-width:900px;margin:8px 0 12px"><tr><th>unit length, bases</th><th class="n">in a family</th><th class="n">placed back in it</th><th class="n">in another family</th>'
      '<th class="n">with no relative</th><th class="n">in no family</th><th class="n">still in none</th></tr>')
    for r in b['by_unit_length']:
        lo, hi = r['unit_length']
        w((f'<tr><td>{lo} to {hi}</td>' if hi < 10000 else f'<tr><td>{lo} and over</td>')
          + f'<td class="n">{n(r["in_a_family"])}</td><td class="n">{n(r["back_in_its_family"])}</td><td class="n">{n(r["in_another_family"])}</td><td class="n">{n(r["no_relative"])}</td>'
          f'<td class="n">{n(r["in_no_family"])}</td><td class="n">{n(r["still_in_none"])}</td></tr>')
    w('</table></div>')

    if d.get('reads'):
        w(reads_part(d['reads'], sat['finder']['large']))

    w('<h3 style="margin-top:22px">Sequence the map never saw</h3>')
    w('<p>The map was made from T2T-CHM13 alone. <code>scripts/map/place_demo.py</code> places other sequence and writes down what comes out.</p>')
    for L in d['loci']:
        c = L['control']
        w(f'<p><b>{esc(L["what"][0].upper() + L["what"][1:])}</b>, in both haplotypes of ten people and in GRCh38: {L["new_records"]} assemblies, {n(L["arrays"])} arrays. '
          f'{n(L["how"]["same"])} have the same unit as an array of the map, {n(L["how"]["alike"])} are alike to one, {n(L["how"]["none"])} have no relative. '
          f'As a control CHM13\'s own stretch was placed too: {c["same"]} of its {c["arrays"]} arrays came out as the same unit, {c["at_their_own_place"]} of them the map\'s own array at that very place.</p>')
        rows = [u for u in L['units'] if u['same'] + u['alike'] >= 3]
        if rows:
            w('<div class="scrollx"><table class="wide"><tr><th>unit of the map</th><th>its array on T2T-CHM13</th><th>family</th><th class="n">assemblies with the same unit</th>'
              '<th class="n">assemblies with a unit alike to it</th><th>unit lengths it was read at</th><th class="n">its shuffles placed</th><th>read backwards</th></tr>')
            for u in rows:
                where = esc(u['where']) + ('' if u['map_arrays'] == 1 else f' and {n(u["map_arrays"] - 1)} more')
                w(f'<tr><td>{n(u["unit_length"])} base{"" if u["unit_length"] == 1 else "s"}</td><td>{where}</td><td>{esc(u["family_name"])}</td><td class="n">{u["same"]}</td><td class="n">{u["alike"]}</td>'
                  f'<td>{", ".join(n(v) for v in u["read_at"])}</td><td class="n">{shuffled(u["shuffles"])}</td><td>{backwards(u.get("backwards"), u["family"])}</td></tr>')
            w('</table></div>')
    a = d['assembly']
    total = a['arrays']
    w(f'<p><b>A whole chromosome of another assembly.</b> {esc(a["name"][0].upper() + a["name"][1:])} ({mb(a["bases"] - a["unknown_bases"])} Mb of known bases): {n(total)} arrays, found in {a["seconds_to_find"]} seconds '
      f'and placed, each unit with its backward reading, in {a["seconds_to_place"]} more. '
      f'{n(a["how"]["same"])} ({pct(a["how"]["same"] / total)}) have the same unit as an array of the map, {n(a["how"]["alike"])} ({pct(a["how"]["alike"] / total)}) are alike to one, '
      f'and {n(a["how"]["none"])} ({pct(a["how"]["none"] / total, 1)}) have no relative. The longer the unit, the more often it is alike and not the same:</p>')
    w('<div class="scrollx"><table class="wide"><tr><th>unit length, bases</th><th class="n">arrays</th><th class="n">the same unit</th><th class="n">alike</th><th class="n">no relative</th>'
      '<th class="n">distinct units that were placed</th><th class="n">of those, in the same family when read backwards</th>'
      f'<th class="n">of their shuffles ({a["shuffles_each"]} each), in the same family</th></tr>')
    for r in a['by_length']:
        lo, hi = r['unit_length']
        w((f'<tr><td>{lo} to {hi}</td>' if hi < 10000 else f'<tr><td>{lo} and over</td>')
          + f'<td class="n">{n(r["arrays"])}</td>' + ''.join(f'<td class="n">{n(r[k])} ({pct(r[k] / max(1, r["arrays"]))})</td>' for k in ('same', 'alike', 'none'))
          + f'<td class="n">{n(r["units_placed"])}</td><td class="n">{n(r["backwards_same_family"])} ({pct(r["backwards_same_family"] / max(1, r["units_placed"]), 1)})</td>'
          f'<td class="n">{n(r["shuffles_same_family"])} of {n(r["shuffles"])} ({pct(r["shuffles_same_family"] / max(1, r["shuffles"]), 1)})</td></tr>')
    w('</table></div>')
    longest = a['by_length'][-1]
    harder = all(r['backwards_same_family'] * r['shuffles'] > r['shuffles_same_family'] * r['units_placed'] for r in a['by_length'])
    w('<p>The last two columns are the two tests of chance, on the same units. '
      + ('At every unit length a unit read backwards lands in the family the unit was placed in more often than a shuffle of it does' if harder
         else 'The two tests do not rank the same way at every unit length')
      + f': for units of 100 bases and over, {n(longest["backwards_same_family"])} of {n(longest["units_placed"])} ({pct(longest["backwards_same_family"] / max(1, longest["units_placed"]), 1)}) '
      f'against {n(longest["shuffles_same_family"])} of {n(longest["shuffles"])} shuffles ({pct(longest["shuffles_same_family"] / max(1, longest["shuffles"]), 1)}). '
      + ('A shuffle understates how often a family is reached by make-up alone. ' if harder else '')
      + 'A unit of one kind of base cannot be shuffled, so it is in the one count and not in the other.</p>')
    w(f'<p>The families its arrays were placed in, beside the families of the map\'s own chr21 ({n(a["map_arrays"])} arrays; CHM13 has the short arm and the centromere of chr21, which GRCh38 lacks): '
      + '; '.join(f'{esc(f["name"])}, {n(f["new"])} beside {n(f["map"])}' for f in a['families'][:10]) + '.</p>')
    m = d['mouse']
    sat = max(m['arrays'], key=lambda r: r['bp'])
    w(f'<p><b>Another species.</b> {n(m["bases"])} bases from the start of mouse chr9 ({esc(m["where"])}), most of them the mouse major satellite, which the human genome does not have. '
      f'Its array of {n(sat["period"])}-base units ({sat["copies"]:,.0f} copies) comes out with no relative: the most alike unit of the map is {sat["alike"]:.2f} alike, which is what two unrelated units are, '
      + ('and none of its 20 shuffles is placed' if sat['shuffles'] and not sum(sat['shuffles'][1:4]) else f'and {shuffled(sat["shuffles"])} of its shuffles are placed')
      + (', nor is the unit read backwards' if sat.get('backwards') and sat['backwards'][0] == 'none' else '') + '. That is the right answer.</p>')
    w('<div class="scrollx"><table class="wide"><tr><th>place on mouse chr9</th><th class="n">unit, bases</th><th class="n">copies</th><th>placed</th><th>family</th><th class="n">its shuffles placed</th><th>read backwards</th></tr>')
    for r in m['arrays']:
        w(f'<tr><td>{n(r["start"])}-{n(r["end"])}</td><td class="n">{n(r["period"])}</td><td class="n">{r["copies"]:,.1f}</td><td>{placed_said(r)}</td><td>{esc(r["family_name"])}</td>'
          f'<td class="n">{shuffled(r["shuffles"])}</td><td>{backwards(r.get("backwards"), r["family"], r["how"] != "none")}</td></tr>')
    w('</table></div>')

    w('<h3 style="margin-top:22px">Where it goes wrong</h3><ul>')
    nr = a['no_relative']
    if nr.get('tested'):
        w(f'<li><b>"No relative" does not mean new.</b> Each of the {nr["arrays"]} arrays of {esc(a["name"])} with no relative was cut out with {n(nr["flank"])} bases either side and laid against CHM13 chr21 with minimap2. '
          f'{nr["matched"]} lie in a stretch that CHM13 has too (nine tenths of the stretch found, nine columns in ten the same), and at {nr["with_map_arrays"]} of those the map has arrays of its own. '
          f'The most alike of those units is {nr["best_alike"][1]:.2f} alike to the new unit at the median (a tenth under {nr["best_alike"][0]:.2f}, a tenth over {nr["best_alike"][2]:.2f}), mostly under the {s["linked"]} a link needs'
          + (f'; at {nr["linked_after_all"]} it is {s["linked"]} or more, a link that the search by word make-up did not find' if nr.get('linked_after_all') else '')
          + '. These are repeats whose copies are far from one another, and such a repeat is read at one unit length in one assembly and at another in the next.')
        for e in nr['examples'][:1]:
            top = e['map'][0]
            w(f' An example: GRCh38 {esc(e["new"])}, read as {n(e["period"])} bases × {e["copies"]:,.1f} with copies {e["identity"]:.1f}% alike, matches CHM13 {esc(e["place"])} '
              f'({n(e["same"])} of {n(e["columns"])} columns the same), where the map\'s longest array is {esc(top["where"])}, read as {n(top["period"])} bases × {top["copies"]:,.1f}; the two units are {top["alike"]:.2f} alike.')
        w('</li>')
    wrong = [r for r in m['arrays'] if r['how'] == 'alike' and r['shuffles'] and len(r['unit']) >= 20]
    near = [r for r in m['arrays'] if r['how'] == 'none' and wrong and r['period'] == wrong[0]['period']]
    if wrong:
        r = wrong[0]
        w(f'<li><b>A placement by chance.</b> A {n(r["period"])}-base unit inside the mouse satellite comes out {r["alike"]:.2f} alike to a unit of the human family "{esc(r["family_name"])}". '
          f'The mouse satellite is not that family. The chance level says as much: {shuffled(r["shuffles"])} shuffles of the unit are placed too, {r["shuffles"][4]} of them in the same family.'
          + back_clause(r.get('backwards'), r['family'])
          + (f' Two other copies of the same stretch, with a unit one base different, come out {near[0]["alike"]:.2f} alike and so with no relative: a threshold cuts somewhere.' if near else '') + '</li>')
    weak = next(((L, u) for L in d['loci'] for u in L['units'] if u['shuffles'] and u['family'] and u['unit_length'] >= 20 and u['same'] >= 10
                 and u['shuffles'][1] + u['shuffles'][2] + u['shuffles'][3] >= u['shuffles'][0] // 2), None)
    if weak:
        L, u = weak
        w(f'<li><b>A family that says little.</b> The {n(u["unit_length"])}-base repeat in {esc(L["where"])} is in the family "{esc(u["family_name"])}", a family of short simple units, and {shuffled(u["shuffles"])} shuffles of its unit '
          f'are placed as well, {u["shuffles"][4]} in that family.' + back_clause(u.get('backwards'), u['family'])
          + f' What names this repeat is the unit itself, which the map has at one place, {esc(u["where"])}; the family adds nothing.</li>')
    short = next(((L, u) for L in reversed(d['loci']) for u in L['units'] if 2 <= u['unit_length'] <= 6 and u['shuffles'] and u['shuffles'][0]), None)
    have = sum(v[0] for v in d['short_units'].values())
    can = sum(v[1] for v in d['short_units'].values())
    if short:
        L, u = short
        w(f'<li><b>A short unit is placed whatever it comes from.</b> {n(have)} of the {n(can)} units of up to six bases that there can be are on the map, '
          'so a repeat of a short unit is nearly always "the same unit", in any sequence of any species, and that says nothing about where it comes from: '
          f'{shuffled(u["shuffles"])} shuffles of the {n(u["unit_length"])}-base unit in {esc(L["where"])} are placed, most as the unit itself.</li>')
    w('<li><b>What it does not do.</b> '
      + ('In this page the detector has no compiled part, so sequence that is repeat from end to end takes it minutes where the command line takes seconds; long sequence and many files belong there. '
         if detector else
         'In this page it places a unit, not a sequence: finding the arrays of a sequence is the work of the detector, which is Python and C and runs on the command line. ')
      + 'It says nothing about a repeat with a unit over 2,000 bases, or about sequence that is not a tandem array. And a placement is only as good as the map\'s families: '
      'everything under <a href="#limits">what this map cannot show</a> holds for a new sequence too.</li>')
    w('</ul>')
    return '\n'.join(out)


def beside_finder(sat):
    """The comparison with Tandem Repeats Finder: its numbers, and its large stretches sorted by what two tests make of them."""
    f = sat['finder']
    sizes = {floor: (count, bases) for floor, count, bases in f['by_size']}
    large = f['large']
    found = [r for r in large if r['alone_bp'] >= 0.5 * r['bp']]                       # tandem.py reports arrays there when it is given the stretch alone
    blank = [r for r in large if r not in found and r['not_again_bp'] >= 0.9 * r['bp'] and r['alone_bp'] < 0.1 * r['bp']]      # neither test sees a repeat
    other = [r for r in large if r not in found and r not in blank]
    return f, sizes, large, found, blank, other


def outside_said(sat, code, where):
    """The bases Tandem Repeats Finder reports and no array holds, by whether a stretch of them touches an array, as satellites.py counted them.

    code: tandem.py as the text writes it. where: 'section' for the page's own section, with the counts of stretches;
    'limits' for one clause in the page's list of limits; 'front' for the README; 'written' for the write-up."""
    f = sat['finder']
    touch, apart = f['touching'], f['apart']
    edge, (short, _, short_bp) = touch['under'][0], apart['under'][-1]
    past = 'where its records go on past the array\'s end'
    if where == 'limits':
        return (f'{mb(touch["bp"])} Mb where its records go on past the end of an array, and {mb(apart["bp"])} Mb in stretches that touch no array, '
                f'{mb(short_bp)} Mb of it in stretches under {n(short)} bases')
    if where == 'section':
        return (f'{mb(touch["bp"])} Mb is in the {n(touch["stretches"])} stretches that touch an array, {past}; {n(edge[1])} of them are under {n(edge[0])} bases. '
                f'The other {mb(apart["bp"])} Mb is in the {n(apart["stretches"])} stretches that touch no array, {mb(short_bp)} Mb of it in stretches of {n(apart["shortest"])} to {n(short - 1)} bases, '
                f'which Tandem Repeats Finder reports as repeats and {code} does not.')
    return (f'{mb(touch["bp"])} Mb in stretches that touch an array, {past}, and {mb(apart["bp"])} Mb in stretches that touch none, {mb(short_bp)} Mb of that in stretches '
            + (f'under {n(short)} bases, which Tandem Repeats Finder reports as repeats and {code} does not.' if where == 'front' else f'of {n(apart["shortest"])} to {n(short - 1)} bases.'))


def records_said(sat, code):
    """The records of Tandem Repeats Finder that share no base with an array, and how many of them are under what tandem.py asks of an array."""
    r = sat['finder']['records_apart']
    return (f'Of the {n(r["records"])} records of Tandem Repeats Finder that share no base with an array, {n(r["under"])} have, by its own numbers, under {r["copies"]} copies, '
            f'or a score under {r["beyond_one_copy"]} when the first copy, which always matches itself, is not counted; {code} reports no array under either.')


def large_said(sat, code, lead=True):
    """A sentence or two on the stretches of 20,000 bases or more that Tandem Repeats Finder reports and no array holds.

    code: tandem.py as the text writes it. lead: begin by saying how many there are and where; without it, only what the two tests make of them."""
    f, sizes, large, found, blank, other = beside_finder(sat)
    floor, reach = n(sat['large']), n(sat['reach'])

    def alone(r):
        return 'reports no array' if not r['alone_bp'] else f'holds {n(r["alone_bp"])} of its bases in arrays'

    if not large:
        return f'No stretch of {floor} bases or more is among it.' if lead else ''
    if len(large) == 1:
        r = large[0]
        start = f'One stretch of {floor} bases or more is among it, {r["chrom"]}:{n(r["start"])}-{n(r["end"])} ({n(r["bp"])} bases): ' if lead else ''
        if r in found:
            said = f'given the stretch alone, {code} {alone(r)}, so this is a repeat that is not in the table written for the whole genome.'
        elif r in blank:
            said = f'laid against itself it shows no repeat at any shift up to {reach} bases, and {code} given the stretch alone {alone(r)}.'
        else:
            said = f'{n(r["again_near_bp"] + r["again_far_bp"])} of its bases stand again at some shift up to {reach} bases, and {code} given the stretch alone {alone(r)}.'
        return start + said if lead else said[0].upper() + said[1:]
    text = [f'{n(len(large))} stretches of {floor} bases or more are among it, {mb(sum(r["bp"] for r in large))} Mb in all.'] if lead else []
    if found:
        text.append(f'In {n(len(found))} of {"them" if lead else "these stretches"} {code} reports arrays over at least half of the stretch when it is given the stretch alone '
                    f'({mb(sum(r["alone_bp"] for r in found))} Mb): repeats that are not in the table written for the whole genome.')
    if blank:
        text.append(f'In {n(len(blank))}, the stretch laid against itself shows no repeat at any shift up to {reach} bases, and {code} given it alone finds next to nothing.')
    if other:
        text.append(f'The other {n(len(other))} lie between the two.')
    return ' '.join(text)


def satellites_section(sat):
    kinds = [k for k in sat['kinds'] if 'outside' in k]
    by_kind = {k['kind']: k for k in kinds}
    own = n(sat['own_reach'])
    out = []
    w = out.append
    w('<h2 id="satellites">Beside the centromere satellite annotation</h2>')
    w('<p>The centromere satellite annotation of T2T-CHM13 names the satellites of every chromosome. It was made by other people with other methods, and nothing on this map was placed or grouped with it. '
      'The table starts from the annotation: for each kind it names, how many of its bases lie inside an array of <code>tandem.py</code>, and in which families. '
      'Every base is counted once. Families overlap, so the bases of the families named for one kind can add up to more than the kind has inside arrays.</p>')
    w(f'<p>Where the annotation has a satellite and no array holds it, neither is taken as right, and the sequence is asked. A stretch of {n(sat["floor"])} bases or more that lies outside every array is laid against '
      f'the genome 1, 2, 3 … {n(sat["reach"])} bases further on, and at each shift the share of its bases that are the same as the base that far on is counted. Sequence that does not repeat gives 0.25 to 0.3 at every shift; '
      f'a tandem repeat gives a high share at its unit length. The stretch <i>stands again</i> when the best share is {sat["again"]} or more and at least {sat["above"]} above the median share over all shifts. '
      f'If it stands again within {own} bases, it is a repeat with a unit <code>tandem.py</code> looks for that is not in its table; if further on, its unit is longer than <code>tandem.py</code> looks for; '
      f'if not at all, this test sees no repeat there with a unit of up to {n(sat["reach"])} bases.</p>')
    w('<div class="scrollx"><table class="wide"><tr><th>the annotation\'s kind</th><th class="n">Mb it has</th><th class="n">inside arrays</th><th>in the families (Mb)</th>'
      f'<th class="n">outside arrays and tested, Mb</th><th class="n">stands again within {own}</th><th class="n">stands again further on</th><th class="n">does not</th>'
      '<th>commonest shifts, bases</th><th>RepeatMasker has, where it does not</th></tr>')
    for k in kinds:
        o = k['outside']
        fams = '; '.join(f'<a href="families.html#fam-{f["id"]}" data-show="fam:{f["id"]}">{esc(f["name"])}</a> {mb(f["bp"])}' if f['id'] else f'in no family {mb(f["bp"])}' for f in k['families'])
        rm = ', '.join(f'{esc(name)} {pct(share)}' for name, share in o['rm_not_again'][:3] if share >= 0.05)
        if o['rm_not_again_none'] >= 0.05:
            rm += (', ' if rm else '') + f'nothing {pct(o["rm_not_again_none"])}'
        w(f'<tr><td>{esc(CENSAT_SAID.get(k["kind"], k["kind"]))} <span class="dim">({esc(k["kind"])})</span></td><td class="n">{mb(k["bp"])}</td>'
          f'<td class="n">{mb(k["in_arrays"])} ({pct(k["in_arrays"] / k["bp"], 1)})</td><td>{fams}</td><td class="n">{mb(o["tested_bp"])}</td>'
          f'<td class="n">{mb(o["again_near_bp"])}</td><td class="n">{mb(o["again_far_bp"])}</td><td class="n">{mb(o["not_again_bp"])}</td>'
          f'<td>{", ".join(n(shift) for shift, _ in o["shifts"][:3]) if o["again_near_bp"] + o["again_far_bp"] >= 10000 else ""}</td>'
          f'<td>{rm if o["not_again_bp"] >= 10000 else ""}</td></tr>')
    w('</table></div>')

    w('<p>What the table shows, kind by kind:</p><ul>')
    whole = [k for k in kinds if k['in_arrays'] >= 0.95 * k['bp']]
    if whole:
        w('<li><b>' + and_list(CENSAT_SAID.get(k['kind'], k['kind']) for k in whole) + ':</b> the annotation and the arrays agree on at least 95 bases in 100.</li>')

    def drawn(kind, which):
        got = by_kind.get(kind, {}).get('outside', {}).get('examples', {}).get(which, [])
        if not got:
            return ''
        x = got[0]
        return (f'<div class="ex"><div class="cap">{x["chrom"]}:{n(x["start"])}-{n(x["end"])}, outside every array: over the whole of it {pct(x["share"])} of bases are the same as the base {n(x["shift"])} further on. '
                f'A hundred of its bases, and under them the hundred that stand {n(x["shift"])} bases further on; a base in a box differs, and {round(100 * x["same"])} of the hundred are the same.</div>{two_lines(x)}</div>')

    k = by_kind.get('hsat1B')
    if k and k['outside']['again_far_bp'] >= 0.8 * k['outside']['tested_bp'] > 0:
        o = k['outside']
        w(f'<li><b>HSat1B.</b> {pct(k["in_arrays"] / k["bp"])} of it is inside arrays. Of the {mb(o["tested_bp"])} Mb outside them, {mb(o["again_far_bp"])} Mb stands again about {n(o["shifts"][0][0])} bases further on, '
          f'or a multiple of that, with a median of {pct(o["share_far"][1])} of bases the same. So the unit of this satellite is about {n(o["shifts"][0][0])} bases, longer than <code>tandem.py</code> looks for. '
          'Its arrays hold a part of each unit, under shorter units of their own (the families in the table), and the rest of each unit lies outside them.' + drawn('hsat1B', 'far') + '</li>')
    k = by_kind.get('hor')
    if k and k['outside']['tested_bp'] >= 100000:
        o = k['outside']
        w(f'<li><b>Alpha satellite in higher-order repeats.</b> {pct(k["in_arrays"] / k["bp"], 1)} is inside arrays. Of the {mb(o["tested_bp"])} Mb that is not, {mb(o["again_near_bp"])} Mb stands again within {own} bases '
          f'(most at {and_list(n(shift) for shift, _ in o["shifts"][:2] if shift <= sat["own_reach"])} bases) and {mb(o["again_far_bp"])} Mb further on: satellite that no array holds '
          '(<a href="#finder">beside Tandem Repeats Finder</a>, below).' + drawn('hor', 'near') + '</li>')
    for kind, lead in (('bsat', 'Beta satellite'), ('censat', 'Other centromeric satellites'), ('mon', 'Alpha satellite as single monomers')):
        k = by_kind.get(kind)
        if not k or k['outside']['tested_bp'] < 100000:
            continue
        o = k['outside']
        rm = dict(o['rm_not_again'])
        text = (f'<li><b>{lead}.</b> {pct(k["in_arrays"] / k["bp"])} is inside arrays. Of the {mb(o["tested_bp"])} Mb outside them, {mb(o["not_again_bp"])} Mb does not stand again within {n(sat["reach"])} bases '
                f'(the best share at any shift has a median of {o["best_not_again"][1]})')
        if rm.get('satellite', 0) >= 0.5 and o['rm_satellite_diverged']:
            d = o['rm_satellite_diverged']
            text += (f'. RepeatMasker has {pct(rm["satellite"])} of that as satellite, and reads those copies as a median of {d[1]:.0f}% away from its consensus (a tenth of the bases under {d[0]:.0f}%, a tenth over {d[2]:.0f}%). '
                     'Copies that far from a consensus are further still from one another: too far for a test that lays the sequence against itself, and for <code>tandem.py</code>, which does the same, '
                     'and near enough for a method that lays each copy against a consensus it already has. The two kinds of method see different things here, and neither is wrong')
        elif rm.get('L1', 0) + rm.get('LTR', 0) + rm.get('Alu', 0) >= 0.7:
            text += ('. RepeatMasker has ' + ', '.join(f'{esc(name)} at {pct(share)}' for name, share in o['rm_not_again'][:2])
                     + ' of that: transposable elements that lie inside the stretches the annotation gives to this satellite')
        else:
            text += ('. RepeatMasker has ' + ', '.join(f'{esc(name)} at {pct(share)}' for name, share in o['rm_not_again'][:3] if share >= 0.05)
                     + f' of that and nothing at {pct(o["rm_not_again_none"])}')
            if o['again_far_bp'] >= 0.1 * o['tested_bp']:
                text += f'; {mb(o["again_far_bp"])} Mb stands again further on, most at {and_list(n(shift) for shift, _ in o["shifts"][:2])} bases, units longer than <code>tandem.py</code> looks for'
        w(text + '.</li>')
    k = by_kind.get('rDNA')
    if k:
        w(f'<li><b>Ribosomal DNA.</b> {pct(k["in_arrays"] / k["bp"])} is inside arrays: the short repeats within each unit. The unit itself is about 45,000 bases, further than this test looks and far longer than '
          '<code>tandem.py</code> looks for; the arrays of ribosomal DNA are among <a href="#long">the rings</a>.</li>')
    w('</ul>')

    f, sizes, large, found, blank, other = beside_finder(sat)
    w('<h3 id="finder" style="margin-top:22px">Beside Tandem Repeats Finder</h3>')
    w(f'<p>The same question, asked of a second annotation. Tandem Repeats Finder reports {mb(f["bp"])} Mb on this genome, and {mb(f["outside_bp"])} Mb of that lies outside every array of <code>tandem.py</code>. '
      + outside_said(sat, '<code>tandem.py</code>', 'section') + ' ' + records_said(sat, '<code>tandem.py</code>') + ' '
      + ' '.join(f'{n(count)} stretch{"" if count == 1 else "es"} of {n(floor)} bases or more hold{"s" if count == 1 else ""} {mb(bases)} Mb{";" if floor != max(sizes) else "."}'
                 for floor, (count, bases) in sorted(sizes.items())) + '</p>')
    if large:
        many = len(large) > 1
        w(f'<p>{"Each stretch" if many else "The stretch"} of {n(sat["large"])} bases or more was tested as above, and then given to <code>tandem.py</code> once more, on its own, '
          f'with {n(sat["margin"])} bases of the genome on either side.</p>')
        w('<div class="scrollx"><table class="wide"><tr><th>stretch that Tandem Repeats Finder reports and no array holds</th><th class="n">bases</th><th>the annotation has</th>'
          f'<th class="n">stands again within {own}</th><th class="n">further on</th><th class="n">not</th><th class="n">commonest shift</th><th class="n">bases the same at it</th>'
          '<th class="n">held by arrays when tandem.py is given the stretch alone</th><th class="n">unit of the longest of those</th></tr>')
        for r in large:
            w(f'<tr><td>{r["chrom"]}:{n(r["start"])}-{n(r["end"])}</td><td class="n">{n(r["bp"])}</td><td>{esc(CENSAT_SAID.get(r["censat"], r["censat"]))}</td>'
              f'<td class="n">{n(r["again_near_bp"])}</td><td class="n">{n(r["again_far_bp"])}</td><td class="n">{n(r["not_again_bp"])}</td>'
              f'<td class="n">{n(r["shift"]) if r["shift"] else ""}</td><td class="n">{pct(r["share"]) if r["shift"] else ""}</td>'
              f'<td class="n">{n(r["alone_bp"])} ({pct(r["alone_bp"] / r["bp"])})</td><td class="n">{n(r["alone_unit"]) if r["alone_bp"] else ""}</td></tr>')
        w('</table></div>')
    if large:
        w(f'<p>{large_said(sat, "<code>tandem.py</code>", lead=False)}'
          + (f' Tandem Repeats Finder and these two tests read {"such a stretch" if len(large) > 1 else "it"} differently, and the sequence is what there is to go by.' if blank and not found else '') + '</p>')
    return '\n'.join(out)


def known_section(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if f[0] != 'topic':
                rows.append((f + [''] * 5)[:5])
    out = []
    w = out.append
    w('<h2 id="known">What was already known</h2>')
    w('<p>Whether any of this is new was looked into on 25 December 2026, in PubMed, Europe PMC and bioRxiv and by web search. For each thing the map shows, the table says what is published and what, as far as that search went, is not. '
      '"Nothing found" is the outcome of a search, not proof that nothing exists. A source marked * was read as an abstract only, and no supplementary table was read.</p>')
    w('<div class="scrollx"><table class="known wide"><tr><th>What the map shows</th><th>Status</th><th>Published</th><th>Not found in the search</th><th>Sources</th></tr>')
    for topic, status, published, missing, refs in rows:
        links = []
        for ref in refs.split(';'):
            label, _, doi = ref.partition('|')
            links.append(f'<a href="https://doi.org/{esc(doi)}" rel="noopener">{esc(label)}</a>' if doi else esc(label))
        w(f'<tr><td>{esc(topic)}</td><td>{esc(status)}</td><td>{esc(published)}</td><td>{esc(missing)}</td><td>{"; ".join(links)}</td></tr>')
    w('</table></div>')
    return '\n'.join(out)


TENTHS = ('none', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten')
LONG_PASS = 0.15            # the share of words that must stand again one unit on for a longer unit to pass, as long.py has it


def unit_said(seq):
    """A unit for a sentence: whole if it is short, its first bases if not."""
    return seq if len(seq) <= 24 else seq[:13] + '…'


def twice_part(t):
    """The limits section on the map set beside a second making of it, from what twice.py counted."""
    h, o = t['here'], t['other']
    both, parted, last = t['in_a_family_on_both'], t['parted'], t['by_unit_length'][-1]
    named = and_list(f'{unit_said(u["unit"])} ({n(u["arrays"])} arrays)' for u in t['parted_with_most_arrays'][:5])
    out = []
    w = out.append
    w('<p id="twice"><b>Families of short units do not hold still.</b> The map was made a second time by the same steps, from the table of arrays that <code>tandem.py</code> wrote for the same genome before one change to its code. '
      f'{n(t["arrays_in_common"])} arrays are in both tables, at the same place and with the same unit: {pct(t["arrays_in_common"] / h["arrays"], 1)} of the {n(h["arrays"])} of this map '
      f'and {pct(t["arrays_in_common"] / o["arrays"], 1)} of the {n(o["arrays"])} of the other. Each family of the other map was matched with the family of this map that holds most of its units. '
      f'Of the {n(both)} units that are in a family on both maps, {n(parted)} ({pct(parted / both, 1)}) are not in the family matched with theirs: they have parted from most of their company. '
      f'Some of them are units that many arrays share, so they hold {n(t["arrays_parted"])} of the {n(t["arrays"])} arrays of those units ({pct(t["arrays_parted"] / t["arrays"], 1)}).</p>')
    w('<div class="scrollx"><table style="max-width:900px;margin:8px 0 12px"><tr><th>unit length, bases</th><th class="n">units in a family on both maps</th>'
      '<th class="n">parted from most of their company</th><th class="n">arrays of those units on this map</th><th class="n">arrays with a unit that parted</th></tr>')
    for r in t['by_unit_length']:
        lo, hi = r['unit_length']
        w((f'<tr><td>{lo} to {hi}</td>' if hi < 10000 else f'<tr><td>{lo} and over</td>')
          + f'<td class="n">{n(r["units"])}</td><td class="n">{n(r["parted"])} ({pct(r["parted"] / max(1, r["units"]), 1)})</td>'
          f'<td class="n">{n(r["arrays"])}</td><td class="n">{n(r["arrays_parted"])} ({pct(r["arrays_parted"] / max(1, r["arrays"]), 1)})</td></tr>')
    w('</table></div>')
    w(f'<p>The units that parted and have most arrays are {named}. So a family of short units, and the name it was given, is one cut through a continuum, '
      'and a change in a few arrays in a thousand is enough to move the cut. '
      f'Of the units of {n(last["unit_length"][0])} bases and over, {pct(last["parted"] / max(1, last["units"]), 1)} parted.</p>')
    return '\n'.join(out)


def limits_section(g, checks, longer, sat, info, twice=None):
    s = g['summary']
    out = []
    w = out.append
    w('<h2 id="limits">What this map cannot show</h2>')
    by_length = {tuple(c['unit_length']): c for c in checks['by_chance']}
    mid, top = by_length[(40, 99)], by_length[(100, 100000)]
    w(f'<p><b>What a link is worth depends on the length of the unit, and on how simple it is.</b> A unit is in a family exactly when it has a link: when one of its {s["candidates"]} nearest units by word make-up is {s["linked"]} alike to it or more. '
      'To see how often that happens to sequence that has no relatives, units were picked at random, made into such sequence in two ways, and each put through the map\'s own steps. '
      'Shuffled, a unit has the same bases in another order. Read backwards, from its last base to its first on the same strand, it keeps every simple stretch it has. '
      'A short unit gets a link nearly as often either way as the unit it was made from, so a family of short units says that its units are made of the same few bases in much the same order, and no more.</p>')
    w(f'<p>A longer unit seldom gets a link once it is shuffled, but read backwards it still does. Of {n(mid["units"])} units of 40 to 99 bases, {n(mid["shuffled_linked"])} get a link when shuffled and {n(mid["backwards_linked"])} when read backwards, '
      f'{n(mid["backwards_linked_to_its_family"])} of those to the very family the unit is in. Of the {n(mid["units"])} units as they are, {n(mid["in_a_family"])} are in a family. '
      f'So for about {TENTHS[round(10 * mid["backwards_linked_to_its_family"] / max(1, mid["in_a_family"]))]} in ten of the units of that length that are in a family, the family says what the unit is made of and no more. '
      f'From 100 bases up it is {n(top["backwards_linked_to_its_family"])} of {n(top["in_a_family"])}: there a family is a statement about sequence for all but about one unit in {round(top["in_a_family"] / max(1, top["backwards_linked_to_its_family"]))}. '
      'That a shuffle is the more lenient of the two tests is published for other kinds of sequence (<a href="#known">what was known</a>).</p>')
    w('<div class="scrollx"><table class="wide"><tr><th>unit length, bases</th><th class="n">units that get a link when shuffled</th><th class="n">when read backwards</th>'
      '<th class="n">read backwards, a link to the family of the unit itself</th><th class="n">the same units, as they are</th><th class="n">all units of that length in a family</th></tr>')
    for c in checks['by_chance']:
        lo, hi = c['unit_length']
        w((f'<tr><td>{lo} to {hi}</td>' if hi < 10000 else f'<tr><td>{lo} and over</td>')
          + f'<td class="n">{of(c["shuffled_linked"], c["units"])}</td><td class="n">{of(c["backwards_linked"], c["units"])}</td><td class="n">{of(c["backwards_linked_to_its_family"], c["units"])}</td>'
          f'<td class="n">{of(c["real_linked"], c["units"])}</td><td class="n">{of(c["all_in_a_family"], c["all_real_units"])}</td></tr>')
    w('</table></div>')
    if twice:
        w(twice_part(twice))
    w('<div class="cols2"><ul>')
    w('<li><b>Distances on the first map.</b> The layout keeps neighbours together and nothing else. How far apart two islands are, how large an island is and how wide '
      'a gap is mean nothing. The families do not come from the layout, and a family can lie in more than one place on it.</li>')
    at = s['alone_if_linked_at']
    w(f'<li><b>Where a family of simple units ends.</b> Short units form one continuum, and the borders drawn through it are one cut of several that would do as well. '
      f'The threshold is a choice too: with links at 0.7 alike {n(at["0.70"]["arrays"])} arrays would be in no family, at 0.75 {n(at["0.75"]["arrays"])}, at {s["linked"]} '
      f'{n(at["0.80"]["arrays"])}, at 0.85 {n(at["0.85"]["arrays"])}, at 0.9 {n(at["0.90"]["arrays"])}. So is how finely the graph of links is cut: a five times coarser setting gives {n(info["broad"])} families '
      f'in place of {n(info["families"])}.</li>')
    w('<li><b>"Alike" is one number for a pair of units.</b> It is the share of bases that match when one unit is laid along the other in the cheapest way, a base gained or lost costing as much as two changed ones. '
      'Two unrelated units come out near 0.5, never near 0. It says nothing about how two units came to be alike.</li>')
    a, f, sh = checks['alone'], checks['in_a_family'], checks['alone_shuffled']
    long_ = lambda r: (sum(c['reach_linked'] for c in r['by_unit_length'] if c['unit_length'][0] >= 40),       # noqa: E731
                       sum(c['units'] for c in r['by_unit_length'] if c['unit_length'][0] >= 40))
    (al, an), (sl, _) = long_(a), long_(sh)
    w(f'<li><b>Relatives the search missed.</b> Only each unit\'s {s["candidates"]} nearest units by word make-up were laid against it. As a check, {a["units"]} units '
      f'in no family were laid against all {n(checks["all_units"])} units: {a["reach_linked"]} have a unit {s["linked"]} alike after all. '
      f'The same {a["units"]} with their bases shuffled, which have no relatives: {sh["reach_linked"]}. Of the {an} that are 40 bases or longer: {al} of the real ones and {sl} of the shuffled. '
      + (f'So among long units about one in {round(an / al)} in no family does have a relative the search missed; ' if al else 'So among long units none was found to have a relative the search missed; ')
      + f'among short units a match that close turns up by chance about as often. For {f["units"]} units that are in a family, the full search found a match '
      f'better by 0.05 or more in {f["search_beat_screen_by_0.05"]}.</li>')
    w(f'<li><b>Counts of arrays are not counts of places.</b> A long satellite that the detector reports in pieces counts once for each piece. Bases are the steadier measure, and on this page a base is counted once '
      f'however many arrays hold it: the lengths of the arrays add up to {mb(s["bp_summed"])} Mb and they cover {mb(s["bp"])} Mb.</li>')
    w('<li><b>What is inside an array.</b> The first map places an array by its unit, which is the consensus of its copies. Two arrays with one unit sit on one spot whether their '
      'copies are identical or far apart; that is on the second map, as identity and kinds of unit. Higher-order structure, such as alpha satellite units that come round in sets, is not drawn.</li>')
    finder = sat['finder']
    L = longer['summary']
    w(f'<li><b>What the table of arrays lacks.</b> The map is made from the table that <code>tandem.py</code> wrote for the whole genome and shows nothing that is not in it. '
      f'Units over {n(L["longest_reach"])} bases are not looked for; {n(L["arrays"])} such repeats were added as rings from one track and one check, and there will be others. '
      'Repeats that score under its floor of 25 matched bases are not in it, nor is satellite whose copies have drifted far apart, such as much of the beta satellite of chrY. '
      f'Set beside Tandem Repeats Finder, {mb(finder["outside_bp"])} Mb of the {mb(finder["bp"])} Mb that it reports lies outside every array: {outside_said(sat, "<code>tandem.py</code>", "limits")} '
      '(<a href="#finder">beside Tandem Repeats Finder</a>).</li>')
    w('<li><b>Loose arrays.</b> The arrays with loose bounds include copies of transposable elements that happen to lie next to each other, such as the pairs of Alu elements. The map makes them plain and does not remove them.</li>')
    w('<li><b>The tracks are other readings.</b> RepeatMasker\'s elements and its coordinates within them, the duplications of SEDEF, the RefSeq genes, Tandem Repeats Finder and the centromere satellite annotation '
      'were taken as UCSC serves them and not checked. A label says what a track has at an array\'s place, and where a track and the arrays differ this page shows sequence and takes no side.</li>')
    w('<li><b>One genome.</b> Every array on this page is from T2T-CHM13. Nothing on it says how an array varies between people; '
      f'<a href="{GENOMES[0]}">the page of 8 more haplotypes</a> shows where they have more or less of a repeat.</li>')
    w('<li><b>Names.</b> A family\'s name was given by hand after reading its sequence and the tracks. It is a label. The counts and the drawn sequence are the claim.</li>')
    w('<li><b>What is new.</b> The search behind <a href="#known">what was already known</a> was one day\'s work with three tools. It cannot rule out that something called "not found" is in a paper it did not reach.</li>')
    w('</ul></div>')
    return '\n'.join(out)


def made_section(g, repository):
    s = g['summary']
    where = f'<a href="{esc(repository)}">the repository</a> ({esc(repository)})' if repository else 'the repository this page belongs to'
    out = []
    w = out.append
    w('<h2 id="made">How it was made</h2>')
    w(f'<p>Everything is in the folder <code>scripts/map</code> of {where}, one script for each step, run in the order below. Every number on these two pages is written by the last script from what the others wrote. '
      'Three things were written by hand: the names of the families, the sentence under each name (<code>names.tsv</code>), and the table of what was already known (<code>known.tsv</code>).</p>')
    w('<div class="cols2"><ul>')
    w(f'<li><b>The arrays.</b> <code>tandem.py</code>, in the same repository, run on T2T-CHM13v2.0 (UCSC\'s genome hs1): {n(s["arrays"])} arrays, {n(s["sharp"])} with sharp bounds, units of 1 to 2,000 bases.</li>')
    w(f'<li><code>features.py</code>: each array\'s unit is read as a circle with no strand, which leaves {n(s["units"])} distinct units. For each, the words of 3, 4, 5 and 6 bases '
      'are counted round the circle, a word and its reverse complement as one. A unit, any rotation of it, its other strand and the unit written twice give the same counts.</li>')
    w(f'<li><code>neighbours.py</code>: every unit is compared with every other one by those counts, and its {s["candidates"]} nearest are kept. The search is exact.</li>')
    w(f'<li><code>links.py</code>, <code>alike.py</code>, <code>alike.c</code>: how alike two units are. One unit is written out, twice over or to 64 bases if that is longer, and the whole of it is laid along the other unit '
      'written end to end, starting on any base, on either strand, in the way that costs least; a base against a different base costs 1 and a base gained or lost costs 2. The share of its bases that then match is taken, '
      'the same is done with the two units exchanged, and the smaller share is how alike they are. For two units that differ only by changed bases it is the share of bases that are the same. '
      f'<code>selfcheck.py</code> states what the measure does and tests each statement. {n(s["pairs_aligned"])} pairs were measured.</li>')
    w(f'<li><code>layout.R</code>: the first map is UMAP on each unit\'s {s["neighbours"]} most alike of its {s["candidates"]} candidates. The families are Leiden communities '
      f'(plain modularity) of the graph of links at {s["linked"]} or more.</li>')
    w('<li><code>tracks.py</code>, <code>labels.py</code>: five tracks of UCSC for hs1, fetched through its API on 25 December 2026: RepeatMasker (<code>t2tRepeatMasker</code>), the centromere satellite annotation '
      '(<code>censat</code>), Tandem Repeats Finder (<code>simpleRepeat</code>), the segmental duplications of SEDEF (<code>sedefSegDups</code>) and the NCBI RefSeq curated genes (<code>ncbiRefSeqCurated</code>). '
      'An array takes the label of the centromere annotation, of a duplication, or of RepeatMasker when that covers at least half of it. No track places or groups an array.</li>')
    w('<li><code>groups.py</code>: the description of each family and its three drawn arrays, read out of the genome.</li>')
    w('<li><code>elements.py</code>, <code>long.py</code>, <code>satellites.py</code>: the second layer: where arrays lie along transposable elements, the repeats with longer units, and the arrays beside two annotations of satellites.</li>')
    w('<li><code>checks.py</code>, <code>claims.py</code>, <code>twice.py</code>: the searches with units shuffled and read backwards, a recount by separate code of what the families\' names say, '
      'and the map set beside a second making of it.</li>')
    w('<li><code>connections.py</code>: <a href="#connections">what the map joins and the tracks keep apart</a>, each count with what it is set beside.</li>')
    w('<li><code>place.py</code>, <code>place_demo.py</code>: new sequence placed on the map, and the demonstration on real reads and on sequence the map never saw.</li>')
    w('<li><code>placing.js</code>, <code>place_check.py</code>: the same placing done by this page for what is pasted into it, and the units and answers it was set beside the command line on.</li>')
    w('<li><code>pyodide_files.py</code>: the five files of Pyodide in <code>pyodide/</code>, with which the page runs <code>tandem.py</code>, and beside them its licence and that of the Python inside it: each as its source has it, checked against a digest written in the script.</li>')
    w('<li><code>page.py</code>, <code>page.html</code>, <code>map.css</code>: these pages and the data they fetch, and the table behind the map: one row per array with its place, its measures, its unit, its family, its unit\'s place on the first map and its labels.</li>')
    w('</ul></div>')
    w('<p class="dim">The pages are static files and load nothing from any other site. The table of arrays and the table behind the map are too large for the repository. '
      + (f'They are attached to <a href="{esc(repository)}/releases">its release</a> as <code>{TABLES[0]}</code> and <code>{TABLES[1]}</code>, and its README says how to make them again.</p>' if repository
         else 'Its README says how to make them again.</p>'))
    return '\n'.join(out)


# ---------------------------------------------------------------------------------------------- how the map is made, in six steps

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace'
PAGE_INK = {'ink': 'var(--ink)', 'dim': 'var(--ink2)', 'surface': 'var(--surface)', 'line': 'var(--axis)', 'wash': 'var(--wash)', 'one': 'var(--s1)', 'two': 'var(--s2)'}
FILE_INK = {'ink': '#191919', 'dim': '#666666', 'surface': '#ffffff', 'line': '#c2c2c2', 'wash': '#e3eefb', 'one': '#257de0', 'two': '#f47230'}


def example_pair(work, seqs, linked):
    """Two real units of the map that are linked and differ only by changed bases: (one, the other turned to lie along it, how many bases the same,
    the other as the map holds it, whether it was turned to its other strand, the base of that reading it starts on, counted from 0).

    The first such pair in the order links.py wrote them, of two units of 22 to 26 bases with all four bases, {linked} to 0.9 alike."""
    uv = np.fromfile(os.path.join(work, 'units.links.uv.i32'), np.int32).reshape(-1, 2)
    alike = np.fromfile(os.path.join(work, 'units.links.alike.f32'), np.float32)
    lengths = np.array([len(s) for s in seqs])
    a, b = lengths[uv[:, 0]], lengths[uv[:, 1]]
    for k in np.flatnonzero((a == b) & (a >= 22) & (a <= 26) & (alike >= linked) & (alike < 0.9))[:200000].tolist():
        one, other = seqs[uv[k, 0]], seqs[uv[k, 1]]
        if len(set(one)) < 4 or max(one.count(c) for c in 'ACGT') > 0.4 * len(one):
            continue
        best = max((sum(x == y for x, y in zip(one, strand[j:] + strand[:j])), strand[j:] + strand[:j], flipped, j)
                   for flipped, strand in ((False, other), (True, other.translate(COMPLEMENT)[::-1])) for j in range(len(strand)))
        if abs(best[0] / len(one) - float(alike[k])) < 1e-4:
            return one, best[1], best[0], other, best[2], best[3]
    return None


def step_drawings(ink, array, pair):
    """Six small drawings, one for each step, as the inside of an SVG 240 wide and 104 high. array: a drawn array of groups.json; pair: example_pair()."""
    text = lambda x, y, s, fill='ink', size=9, weight=400, anchor='start', mono=False: (       # noqa: E731
        f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{ink[fill]}"'
        + (f' font-family="{MONO}"' if mono else '') + f'>{esc(s)}</text>')
    wide = 5.8                                             # the room one base gets
    bases = lambda x, y, s, fill='ink', size=9.2, weight=500: ''.join(text(x + (j + 0.5) * wide, y, c, fill, size, weight, 'middle', True) for j, c in enumerate(s))       # noqa: E731
    out = []
    # 1: a real array, copy after copy
    row, per = array['rows'][0][:30], array['period']
    under = array['unit'][:30]                             # the unit, as often as the row has copies: a base of a copy that differs from it is marked
    apart = 4.4                                            # between two copies, so that no box touches a letter
    at = lambda j: 12 + j * wide + (j // per) * apart      # noqa: E731       where base j of the row begins
    d = [text(8, 16, f'{array["chrom"]}:{array["start"]:,}', 'dim', 8.5)]
    for j in range(len(row) // per):
        d.append(f'<rect x="{at(j * per) - 1.5:.1f}" y="26" width="{per * wide + 3:.1f}" height="15" rx="2" fill="{ink["wash"] if j % 2 == 0 else "none"}" stroke="{ink["one"]}" stroke-width="0.7"/>')
    for j, (base, unit_base) in enumerate(zip(row, under)):
        if base != unit_base:
            d.append(f'<rect x="{at(j) + 0.2:.1f}" y="27.6" width="{wide - 0.4:.1f}" height="11.8" rx="1.5" fill="{ink["ink"]}"/>')
        d.append(bases(at(j), 37, base, 'surface' if base != unit_base else 'ink'))
    d.append(text(at(len(row) - 1) + wide + 5, 37, '…', 'dim', 9.2))
    d.append(text(12, 60, f'one unit of {per} bases, {array["copies"]:g} times over', 'ink', 9))
    d.append(text(12, 74, f'the copies are {array["identity"]:.0f}% alike: changed bases in black', 'dim', 8.5))
    out.append(''.join(d))
    # 2: its unit as a circle with no strand
    unit = row[:per]
    name = min(min(s[j:] + s[:j] for j in range(per)) for s in (unit, unit.translate(COMPLEMENT)[::-1]))
    d = [f'<circle cx="52" cy="54" r="27" fill="none" stroke="{ink["line"]}" stroke-width="1"/>']
    for j, base in enumerate(name):
        angle = np.pi * (2 * j / per - 0.5)
        d.append(f'<circle cx="{52 + 27 * np.cos(angle):.1f}" cy="{54 + 27 * np.sin(angle):.1f}" r="7.5" fill="{ink["surface"]}"/>')
        d.append(text(52 + 27 * np.cos(angle), 54 + 27 * np.sin(angle) + 3.6, base, 'ink', 11, 650, 'middle', True))
    other = unit.translate(COMPLEMENT)[::-1]
    for j, (s, note) in enumerate(((unit, 'as read here'), (unit[2:] + unit[:2], 'from another base'), (other, 'on the other strand'))):
        d.append(bases(104, 30 + 15 * j, s))
        d.append(text(104 + per * wide + 6, 30 + 15 * j, note, 'dim', 8.5))
    d.append(text(104, 82, 'all one unit: ' + name, 'ink', 9.2, 650))
    out.append(''.join(d))
    # 3: its words
    one, turned, same, stored, flipped, begun = pair
    words, forms = {}, {}
    for j in range(len(one)):
        w3 = (one + one)[j:j + 3]
        key = min(w3, w3.translate(COMPLEMENT)[::-1])
        words[key] = words.get(key, 0) + 1
        forms.setdefault(key, set()).add(w3)
    kinds = sorted(words.items(), key=lambda kv: (-kv[1], kv[0]))
    shown, pitch = kinds[:17], min(15.2, 226 / min(17, len(kinds)))
    first, last = 8 + 0.5 * wide, 8 + (len(one) - 0.5) * wide      # the middles of the first base and of the last: the arrow from one to the other says that the unit is a circle
    d = [f'<rect x="7.5" y="6" width="{3 * wide + 1:.1f}" height="14" rx="2" fill="{ink["wash"]}" stroke="{ink["one"]}" stroke-width="1"/>', bases(8, 16, one),
         f'<path d="M{last:.1f},7 C{last:.1f},-1.5 {first + 6:.1f},-1.5 {first + 0.4:.1f},3.2" fill="none" stroke="{ink["dim"]}" stroke-width="0.8"/>',
         f'<path d="M{first - 2.2:.1f},1.6 L{first:.1f},5.6 L{first + 3.4:.1f},2.6 Z" fill="{ink["dim"]}"/>',
         text(8 + len(one) * wide + 6, 16, 'words of 3, then 4, 5, 6', 'dim', 8)]
    for j, (word, count) in enumerate(shown):
        x, bar = 8 + j * pitch, pitch - 3.2
        d.append(f'<rect x="{x:.1f}" y="{62 - 8 * count}" width="{bar:.1f}" height="{8 * count}" rx="2" fill="{ink["one"]}"/>')
        d.append(text(x + bar / 2, 59.5 - 8 * count, str(count), 'dim', 6.6, anchor='middle'))
        d.append(text(x + bar / 2, 71, word, 'dim', 6.6, anchor='middle', mono=True))
    turned_word = next(((form, key) for key, _ in kinds for form in sorted(forms[key]) if form != key), None)       # a word that is counted under its other strand, of the commonest kind that has one
    d.append(text(8, 84, f'round the circle that is {len(one)} words of 3, of {len(kinds)} kinds:', 'dim', 8))
    d.append(text(8, 96, 'a word and its other strand are one' + (f' ({turned_word[0]} counts as {turned_word[1]})' if turned_word else '')
                  + (f'; {len(kinds) - len(shown)} more not drawn' if len(kinds) > len(shown) else ''), 'dim', 8))
    out.append(''.join(d))
    # 4: two units, base against base
    d = []
    for j, (x, y) in enumerate(zip(one, turned)):
        if x != y:
            d.append(f'<rect x="{12 + j * wide:.1f}" y="4" width="{wide:.1f}" height="27" rx="1.5" fill="{ink["ink"]}"/>')
        d.append(bases(12 + j * wide, 14, x, 'surface' if x != y else 'ink'))
        d.append(bases(12 + j * wide, 27, y, 'surface' if x != y else 'ink'))
    beside = 12 + len(one) * wide + 6
    d.append(text(beside, 14, 'one unit', 'dim', 8.5))
    d.append(text(beside, 27, 'the other, turned', 'dim', 8.5))
    d.append(text(12, 45, f'{same} of {len(one)} bases the same: {same / len(one):.2f} alike', 'ink', 9))
    d.append(text(12, 58, 'linked, because that is 0.8 or more', 'ink', 9, 650))
    d.append(text(12, 75, 'turned: the map holds the other unit as', 'dim', 8.5))
    d.append(bases(12, 87, stored, 'dim'))
    how = ('and reads it on its other strand' if flipped else 'and reads it') + (f', from base {begun + 1}' if begun else '' if flipped else ' as it stands')
    d.append(text(12, 99, how, 'dim', 8.5))
    out.append(''.join(d))
    # 5 and 6: the layout, and the families
    left = [(38, 40), (54, 30), (60, 50), (44, 60), (70, 38), (30, 52), (56, 66)]
    right = [(168, 48), (184, 38), (190, 58), (174, 66), (200, 46)]
    alone = (118, 84)
    ties = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 4), (0, 5), (3, 5), (2, 6), (3, 6)], [(0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 4), (2, 3)]
    def dots(rings):       # noqa: E306
        g = []
        for pts, pairs, colour in ((left, ties[0], 'one'), (right, ties[1], 'two')):
            if rings:
                cx, cy = sum(x for x, _ in pts) / len(pts), sum(y for _, y in pts) / len(pts)
                g.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{max(np.hypot(x - cx, y - cy) for x, y in pts) + 9:.1f}" fill="{ink["wash"]}" stroke="{ink[colour]}" stroke-width="1.2"/>')
            g += [f'<line x1="{pts[i][0]}" y1="{pts[i][1]}" x2="{pts[j][0]}" y2="{pts[j][1]}" stroke="{ink["line"]}" stroke-width="0.9"/>' for i, j in pairs]
            g += [f'<circle cx="{x}" cy="{y}" r="3.4" fill="{ink[colour] if rings else ink["ink"]}"/>' for x, y in pts]
        if rings:
            g.append(f'<circle cx="{alone[0]}" cy="{alone[1]}" r="3.4" fill="{ink["dim"]}"/>')
        return g
    d = dots(False)
    d.append(text(8, 14, 'near: alike', 'ink', 9, 650))
    d.append(f'<line x1="84" y1="46" x2="152" y2="50" stroke="{ink["dim"]}" stroke-width="0.9" stroke-dasharray="3 3"/>')
    d.append(text(118, 40, 'how far apart:', 'dim', 8.5, anchor='middle'))
    d.append(text(118, 62, 'means nothing', 'dim', 8.5, anchor='middle'))
    d.append(text(8, 98, 'lines join the most alike; UMAP pulls them together', 'dim', 8))
    out.append(''.join(d))
    d = dots(True)
    d.append(text(8, 14, 'a family', 'ink', 9, 650))
    d.append(text(232, 14, 'another', 'ink', 9, 650, 'end'))
    d.append(text(alone[0], alone[1] + 14, 'no link: in no family', 'dim', 8.5, anchor='middle'))
    out.append(''.join(d))
    return out


def detector_limits():
    """The longest unit tandem.py looks for and the fewest copies it reports, read from the script itself."""
    text = open(os.path.join(HERE, '..', 'tandem.py')).read()
    return int(re.search(r'^MAX_PERIOD = (\d+)', text, re.M).group(1)), float(re.search(r'^MIN_COPIES = ([\d.]+)', text, re.M).group(1))


def how_steps(g, array):
    """The six steps in words: (what is done, the sentence)."""
    s = g['summary']
    longest, fewest = detector_limits()
    per = array['period']
    unit = array['rows'][0][:per]
    other = unit.translate(COMPLEMENT)[::-1]
    name = min(min(v[j:] + v[:j] for j in range(per)) for v in (unit, other))
    return [
        ('Find the arrays', f'<code>tandem.py</code> reads the genome and reports every stretch in which a unit of 1 to about {n(longest)} bases stands side by side at least {fewest:g} times: '
                            f'{n(s["arrays"])} arrays.'),
        ('Read each unit as a circle', f'A repeat can be written from any of its bases and on either strand, so each array\'s unit is closed into a circle with no strand: {unit}, {unit[2:] + unit[:2]} and {other} '
                                       f'are one unit, {name}. That leaves {n(s["units"])} distinct units.'),
        ('Count each unit\'s words', f'The words of 3 to 6 bases are counted round the circle, and by those counts each unit\'s {s["candidates"]} nearest units are found: a quick first look at who might be a relative.'),
        ('Lay them base against base', f'Each unit is laid along each of its nearest, base against base, and the share of bases that match is how alike the two are (each is written out as '
                                       f'a repeat, copy after copy, so that unequal lengths can be compared; a base gained or lost counts against). {n(s["pairs_aligned"])} pairs were measured; '
                                       f'the {n(s["links"])} that are {s["linked"]} alike or more are linked.'),
        ('Draw the map', f'UMAP is given the {s["neighbours"]} most alike of each unit\'s {s["candidates"]} nearest and lays all units out so that these stand together. Near means alike. '
                         'Farther off, distance means nothing: not between two islands, nor across the large mass, where units change little by little.'),
        ('Find the families', f'A family is a community of the links (Leiden): units with many links among themselves and few to the rest. That gives {n(s["families"])} families, '
                              f'and {n(s["alone"]["units"])} units with no link, in no family.'),
    ]


def how_section(g, array, pair):
    """How the map is made, as six steps with a drawing each: the big picture, with the full account further down the page."""
    steps, drawn = how_steps(g, array), step_drawings(PAGE_INK, array, pair)
    out = ['<h2 id="how">How the map is made, in six steps</h2>',
           '<p class="dim">The sequence alone makes the map. The drawings show a real array and two real units.</p>', '<ol class="steps">']
    for k, ((head, said), inside) in enumerate(zip(steps, drawn)):
        out.append(f'<li class="card"><svg viewBox="0 0 240 104" role="img" aria-label="{esc(head)}">{inside}</svg><div><b>{k + 1}. {esc(head)}.</b> {said}</div></li>')
    out.append('</ol>')
    out.append('<p>No annotation took part in any step. Four published ones, here called tracks (RepeatMasker, the centromere satellite annotation, segmental duplications and RefSeq genes), '
               'are laid over the finished map, which is why <a href="#connections">what the map joins and a track keeps apart</a> can be counted. '
               '<a href="#limits">What the map cannot show</a> and <a href="#made">every step, with its script</a>, are at the foot of the page.</p>')
    return '\n'.join(out)


def how_picture(g, array, pair):
    """The six drawings as one SVG file, for the write-up."""
    steps, drawn = how_steps(g, array), step_drawings(FILE_INK, array, pair)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 756 276" font-family="system-ui, -apple-system, \'Segoe UI\', sans-serif">', '<rect width="756" height="276" fill="#ffffff"/>']
    for k, ((head, _), inside) in enumerate(zip(steps, drawn)):
        x, y = 8 + 250 * (k % 3), 8 + 136 * (k // 3)
        out.append(f'<g transform="translate({x},{y})"><rect width="240" height="126" rx="6" fill="#ffffff" stroke="#e7e7e7"/>'
                   f'<text x="8" y="16" font-size="10.5" font-weight="650" fill="#191919">{k + 1}. {esc(head)}</text><g transform="translate(0,20)">{inside}</g></g>')
    out.append('</svg>')
    return '\n'.join(out) + '\n'


# ---------------------------------------------------------------------------------------------- connections

KINDS = {      # each kind of connection: its heading, and what is counted
    'genes': ('One family in several genes',
              'A family with arrays in the coding sequence of {genes_n} RefSeq genes or more: at least {enriched} times as many arrays as expected. '
              'Most are known families of genes, found here from the repeats alone. Arrays in segmental duplications are counted with the rest: there the genes are copies of one another, '
              'which is why they hold the same repeat.'),
    'quiet': ('Arrays in no track, in one family',
              'Arrays where no track has anything: no RepeatMasker record over half of the array, no interspersed element touching it, and outside the centromere annotation, every segmental duplication '
              'and all coding sequence. That is common: {quiet_arrays} arrays, {quiet_long} of them among the {arrays_longer} with a unit of {longer} bases or more ({quiet_share}). So the count is not the point. '
              'The point is that the map joins several such arrays, on different chromosomes, in one family, and often ties them to a known repeat '
              'that RepeatMasker has within {beside_bases} bases. Listed: a family with {quiet_n} such arrays or more on {quiet_chroms} chromosomes or more; each array\'s unit must be {longer} bases or longer, '
              'and half of the family\'s units too.'),
    'away': ('Known for one place, found in another',
             'The unit of the chromosome ends more than {near_end} bases from any end, and a family of an annotated satellite outside the centromere satellite annotation.'),
    'names': ('One track name over several families',
              'A name of RepeatMasker, or of the centromere satellite annotation, whose arrays the map puts in two or three families with next to no link between them '
              '(the links between two of them are under {apart} of the links inside the smaller): one name over repeats that do not read alike.'),
}


IN_SIGHT = 6           # connections of one kind that the page shows before the rest are folded away
FIRST_LISTED = {'genes': 'with most genes', 'quiet': 'on most chromosomes', 'away': 'with most arrays', 'names': 'with most arrays'}       # which ones are listed, where more were found
LIKE = ' and its like'                    # how groups.py ends the name of a family that it called after a unit


def up(text):
    return text[:1].upper() + text[1:]


def of_said(k, total):
    """'all 13', 'none of the 13', '59 of the 481'."""
    return f'all {n(total)}' if k == total else f'none of the {n(total)}' if not k else f'{n(k)} of the {n(total)}'


def expected_said(x):
    """What the rate of other arrays would give, as a count of arrays and a sentence of its own."""
    k = int(x + 0.5)
    return 'At the rate of other arrays: ' + ('fewer than one array.' if x < 0.5 else f'about {n(k)} array{"" if k == 1 else "s"}.')


def check_said(b, limit):
    """The control on a family, said in its own entry: its units spelled backwards, and how many of them are placed in the family."""
    if not b or b['units'] == b['again']:
        return ''
    tried = b['units'] - b['again']
    said = (f'Control for simple sequence: spelled backwards, {n(b["home"]) if b["home"] else "none"} of {n(tried)} unit{"" if tried == 1 else "s"} '
            f'{"is" if b["home"] <= 1 else "are"} placed in the family')
    return said + ('.' if b['home'] <= limit * tried else ': what its units are made of may be what holds it together.')


def short_name(t):
    """A family as a line names it: by the short name it has on the map, or, where it has none, by the unit it is called after."""
    return t.get('family_label') or (t['family_name'][:-len(LIKE)] if t['family_name'].endswith(LIKE) else t['family_name'])


def times_said(times):
    """'2 to 6 times', '2 or 4 times', 'twice': the whole numbers of times a unit length that some arrays have."""
    ms = [m for m, _ in times]
    if len(ms) == 1:
        return 'twice' if ms[0] == 2 else f'{ms[0]} times'
    if len(ms) > 2 and ms == list(range(ms[0], ms[-1] + 1)):
        return f'{ms[0]} to {ms[-1]} times'
    return ', '.join(str(m) for m in ms[:-1]) + f' or {ms[-1]} times'


def chromosomes(k):
    return f'{k} chromosome{"" if k == 1 else "s"}'


def unit_label(t, whose=''):
    """What stands over a unit shown in full: how many of the family's arrays have a unit that long, how many spell it as it is shown, and how long the units of the others are.

    whose: the family's name, where the line is about more than one family."""
    a = t['as_long']
    said = (f'{whose}: ' if whose else '') + f'{n(a["length"])} bases in ' + (f'all {n(a["arrays"])} of its arrays' if a['exactly'] == a['arrays'] else f'{n(a["exactly"])} of its {n(a["arrays"])} arrays')
    said += f' (spelled so in {n(t["top_unit_arrays"])})'
    many = sum(k for _, k in a['times'])
    if many and 2 * many >= a['others']['arrays']:       # most of the arrays whose unit is not about that long have one a whole number of times as long
        if a['near'] > a['exactly']:
            said += f', {n(a["length"] - a["within"])} to {n(a["length"] + a["within"])} in {n(a["near"])}'
        said += f', {times_said(a["times"])} as long in {n(many)}'
    elif a['unlike']['arrays']:
        said += '; ' + (n(a['unlike']['least']) if a['unlike']['least'] == a['unlike']['most'] else f'{n(a["unlike"]["least"])} to {n(a["unlike"]["most"])}') + ' in the others'
    return said


def longest_said(examples, most=3):
    return '; '.join(f'{e["where"]} ({n(e["unit_length"])} bases × {e["copies"]:g})' for e in examples[:most])


def connection_said(c, limit, also=(), same_genes=()):
    """One connection in a few sentences of plain text: what is counted, what the rate of other arrays would give, and the control.

    limit: the share of a family's backward units that may be placed in it. also: the headings of the other connections that are about the same family.
    same_genes: (how many of this line's genes, the heading of another line that holds them too).
    A family is called by its short name on the map, or "this family" where the heading has named it after its unit; the unit lengths said of some arrays are those of these very arrays."""
    out = []
    fam = f'the family "{c["family_label"]}"' if c.get('family_label') else 'this family'

    def whose(k):
        "'17 of the 23 arrays of this family', 'all 9 arrays of this family'."
        return f'all {n(k)} arrays of {fam}' if k == c['arrays'] else f'{n(k)} of the {n(c["arrays"])} arrays of {fam}'
    if c['kind'] == 'genes':
        if c['stem'] and c['stem_genes'] == c['genes']:
            who = f', all {c["stem"]} genes ({", ".join(c["stem_examples"])})'
        elif c['stem']:                                 # by the letters their names begin with, and the few that stand alone by name
            groups = [f'{n(c["stem_genes"])} {c["stem"]}' + ('' if c['other_stems'] else f' ({", ".join(c["stem_examples"])})')] + [f'{n(k)} {stem}' for stem, k in c['other_stems']]
            alone, more = c['other_genes'][:8], len(c['other_genes']) - 8
            who = ': ' + ', '.join(groups) + ((', and ' if len(groups) > 1 or not c['other_stems'] else ' and ') + ', '.join(alone) + (f' and {n(more)} more' if more > 0 else '') if alone else '')
        else:
            who = f' ({", ".join(c["gene_names"])}{" and others" if c["genes"] > len(c["gene_names"]) else ""})'
        out.append(f'{up(whose(c["count"]))} overlap the coding sequence of {n(c["genes"])} RefSeq genes on {chromosomes(c["chromosomes"])}{who}.')
        out.append(expected_said(c['beside']['expected']))
        sd = c['in_a_segmental_duplication']
        out.append(f'{up(of_said(sd, c["count"]))} ' + ('lies in a segmental duplication.' if sd <= 1 and sd != c['count'] else 'lie in segmental duplications.'))
        r = c.get('codons')
        if r:                                           # the one frame of six in which the unit shown, read round its circle, meets no stop
            start = ('as it is written' if r['strand'] == 'as written' else 'on its other strand') + (f', from base {r["frame"] + 1}' if r['frame'] else '')
            said = f'Read as codons {start}, the unit\'s commonest spelling meets no stop, in that frame of {TENTHS[r["frames_read"]]} alone: {r["amino_acids"]}.'
            if r['c2h2']:
                said += ' That is one C2H2 zinc finger, with C, C, H and H in their places' + (f' and {r["link"]}, the link to the next finger' if r['link'] else '') + '.'
            out.append(said)
        out.append(check_said(c.get('backwards'), limit))
        for k, title in same_genes:
            out.append(f'{up(of_said(k, c["genes"]))} genes also hold a different repeat, listed under "{title}".')
    elif c['kind'] == 'quiet':
        inside = c['in_a_gene_outside_coding']
        out.append(f'No track has anything at {whose(c["count"])}, on {chromosomes(c["chromosomes"])}'
                   + (f' ({"all" if inside == c["count"] else n(inside)} inside a gene, outside its coding sequence)' if inside else '') + '.')
        out.append(expected_said(c['beside']['expected']))
        near = [(name, v) for name, v in c['neighbours']['names'] if v >= max(2, 0.25 * c['count'])][:2]      # a name beside one array alone says nothing of the family
        if len(near) == 1 and near[0][1] == c['count']:
            out.append(f'RepeatMasker has {near[0][0]} within {c["neighbours"]["bases"]} bases of all {n(c["count"])}.')
        elif near:
            out.append('RepeatMasker has ' + and_list(f'{name} within {c["neighbours"]["bases"]} bases of {n(v)}' for name, v in near) + f' of the {n(c["count"])}.')
        rest = c['arrays'] - c['count']
        rm = c['the_rest'].get('repeatmasker') or []
        piece = c['the_rest'].get('inside_one_piece_of') or []
        if rest and piece and piece[0][1] >= 0.5 * rest:                     # what the family's other arrays are, where a track says
            out.append(f'{up(of_said(piece[0][1], rest))} other arrays of the family lie inside one piece of {piece[0][0]}.')
        elif rest and rm and rm[0][0] != 'nothing':
            out.append(f'RepeatMasker names {of_said(rm[0][1], rest)} other arrays of the family {rm[0][0]}.')
        lengths, e = c['unit_lengths'], c['examples'][0]
        out.append((f'Each has a unit of {n(lengths["least"])} bases' if lengths['least'] == lengths['most'] else f'Their units are {n(lengths["least"])} to {n(lengths["most"])} bases long')
                   + f'; the longest array is {longest_said([e])}.')
        out.append(check_said(c.get('backwards'), limit))
    elif c['kind'] == 'away' and c['what'] == 'ends':
        b = c['beside']
        out.append(f'AACCCT is the unit of the arrays at the chromosome ends: {n(c["near"])} of the {n(c["arrays"])} arrays with exactly this unit lie within {n(c["parts"][0]["limit"])} bases of an end. '
                   f'The other {n(c["count"])} do not, {n(c["over_1_mb"])} of them more than 1,000,000 bases from any end, on {chromosomes(c["chromosomes"])}.')
        out.append(f'Of the {n(b["other_six_base_arrays"])} arrays with another unit of 6 bases, {n(b["near"])} lie that near an end.')
        out.append(f'The longest of the {n(c["count"])}: ' + '; '.join(e['where'] for e in c['examples'][:3]) + '.')
    elif c['kind'] == 'away':
        rm = (c['the_outside'].get('repeatmasker') or [['nothing', 0]])[0]
        out.append(f'{up(whose(c["count"]))} lie outside the centromere satellite annotation, on {chromosomes(c["chromosomes"])}, '
                   f'{of_said(c["far_from_the_centromere"], c["count"])} more than 5 Mb from the centromere of their chromosome.')
        out.append(f'RepeatMasker has {"no record" if rm[0] == "nothing" else rm[0]} at {of_said(rm[1], c["count"])}. The longest: {longest_said(c["examples"])}.')
        out.append(check_said(c.get('backwards'), limit))
    else:
        fams = c['families']
        out.append(f'{"RepeatMasker" if c["track"] == "RepeatMasker" else "The " + c["track"]} names {n(c["arrays"])} arrays {c["name"]}. The map puts '
                   + and_list(f'{n(f["arrays"])} ' + ('of them ' if k == 0 else '') + f'in the family "{short_name(f)}"' for k, f in enumerate(fams)) + '.')
        out.append('Links between ' + ('the two families' if len(fams) == 2 else 'two of the families') + ': ' + ', '.join(n(v) for _, _, v in c['links_between'])
                   + '; inside them: ' + and_list(n(f['links_within']) for f in fams) + '.')
        if c['also']:
            out.append(f'The same holds for the name{"" if len(c["also"]) == 1 else "s"} {and_list(c["also"])}.')
    if also:
        out.append(('One of these families' if c['kind'] == 'names' else 'The same family') + ' is also listed under ' + and_list(f'"{t}"' for t in also) + '.')
    return [s for s in out if s]


def connections_meta(conn, cols, count):
    """What the page needs of the connections: each with its sentences, and its groups as tests the page can make.

    A test on what the page does not hold as a column (nothing in any track; how far from a chromosome end) becomes a list of arrays.
    Every group is counted again here, from the page's own columns, and has to give the number connections.py gave.
    The sentences and what is said over a unit are plain text: the section escapes them, the list beside the map sets them as text."""
    stored = ('fam', 'unit', 'gpart', 'cen', 'rmn')
    families = lambda c: [p['family'] for p in c['families']] if c['kind'] == 'names' else [c['family']]       # noqa: E731
    listed = {}                                         # for each family, the headings of the connections it is in
    for c in conn['connections']:
        for f in families(c):
            listed.setdefault(f, []).append(c['title'])
    in_genes = [c for c in conn['connections'] if c['kind'] == 'genes']
    same = {c['title']: [(len(set(c['gene_list']) & set(d['gene_list'])), d['title']) for d in in_genes if d is not c and set(c['gene_list']) & set(d['gene_list'])]
            for c in in_genes}                          # for each line of genes, the other lines whose family lies in some of the same genes
    if len({c['title'] for c in conn['connections']}) < len(conn['connections']):
        raise SystemExit('connections.json: two connections have one heading, and a line that points at another by its heading would point at both')
    out = []
    for c in conn['connections']:
        parts = []
        for part in c['parts']:
            keep = np.ones(count, bool)
            for col, op, value in part['test']:
                v = cols[col]
                keep &= (v == value) if op == 'eq' else (v != value) if op == 'ne' else (v < value) if op == 'lt' else (v >= value)
            if int(keep.sum()) != part['arrays']:
                raise SystemExit(f'connections.json: "{c["title"]}", "{part["name"]}": {part["arrays"]} arrays there, {int(keep.sum())} by the page\'s columns. Run connections.py again.')
            plain = [t for t in part['test'] if t[0] in stored]
            one = {'name': part['name'], 'arrays': part['arrays'], 'test': plain}
            if len(plain) < len(part['test']):
                base = np.ones(count, bool)
                for col, op, value in plain:
                    base &= (cols[col] == value) if op == 'eq' else (cols[col] != value)
                inside, outside = np.flatnonzero(keep), np.flatnonzero(base & ~keep)
                one['ids'], one['keep'] = (inside.tolist(), True) if len(inside) <= len(outside) else (outside.tolist(), False)
            for t in part['test']:
                if t[0] == 'end' and t[1] == 'lt':
                    part['limit'] = t[2]
            parts.append(one)
        if c['kind'] == 'names':
            boxes = [{'said': unit_label(f, short_name(f)), 'unit': f['top_unit']} for f in c['families']]
        elif c['kind'] == 'away' and c['what'] == 'ends':
            boxes = [{'said': f'The unit itself: {n(len(c["top_unit"]))} bases, in {n(c["top_unit_arrays"])} arrays', 'unit': c['top_unit']}]
        else:
            boxes = [{'said': unit_label(c), 'unit': c['top_unit']}]
        also = list(dict.fromkeys(t for f in families(c) for t in listed[f] if t != c['title']))
        out.append({'kind': c['kind'], 'title': c['title'], 'parts': parts, 'said': connection_said(c, conn['home'], also, same.get(c['title'], ())), 'boxes': boxes})
    return out


def connections_fill(conn):
    """The numbers that the sentences on the four kinds take."""
    return {'genes_n': TENTHS[conn['genes_at_least']] if conn['genes_at_least'] < len(TENTHS) else conn['genes_at_least'],
            'enriched': TENTHS[conn['enriched']] if conn['enriched'] < len(TENTHS) else conn['enriched'], 'longer': conn['longer'],
            'quiet_arrays': n(conn['quiet_arrays']), 'quiet_long': n(conn['quiet_arrays_longer']), 'arrays_longer': n(conn['arrays_longer']),
            'quiet_share': pct(conn['quiet_arrays_longer'] / conn['arrays_longer']), 'quiet_n': TENTHS[conn['quiet_at_least'][0]], 'quiet_chroms': TENTHS[conn['quiet_at_least'][1]],
            'beside_bases': conn['beside_bases'], 'near_end': n(conn['near_end']), 'apart': pct(conn['apart'])}


def connections_intro(conn):
    """How the connections open, as plain paragraphs: what a track and a connection are, how a line is read, and the control. ** marks what the page sets in bold."""
    f = conn['found']
    left = [f.get('genes_left_out_by_the_backward_reading', 0), f.get('quiet_left_out_by_the_backward_reading', 0)]
    classes = [f'{lo} to {hi}' if hi < 10000 else f'{lo} or more' for lo, hi in conn['classes']]
    return [
        'The map was made from the units alone. A **track** is a published annotation of this genome that took no part in it; four are laid over the map: RepeatMasker (interspersed and simple repeats), '
        'the centromere satellite annotation, segmental duplications (SEDEF) and RefSeq genes. A **connection** is where the map joins arrays that a track keeps apart or does not name, '
        'or parts arrays that a track joins.',
        f'Each line counts arrays. **The rate of other arrays** is the number that all other arrays of like unit length would give; unit lengths are taken in {TENTHS[len(classes)]} classes, '
        f'{classes[0]} bases, {", ".join(classes[1:-1])} and {classes[-1]}. Several lines are well known; none was checked against the literature, so take each as a pointer to look.',
        '**Reading a line.** A family goes by the name the map shows for it where there is room, or by the start and length of a unit. That unit stands in full under the line, '
        'in the family\'s commonest spelling: most arrays spell their unit a little differently. Over it stands how many arrays have a unit that long.',
        f'**The control.** Alike units need not be relatives: units made of the same few bases in much the same order, such as runs of A, are alike too. So up to {conn["backwards_units"]} units of every '
        'listed family are spelled backwards (letters in reverse order; not the other strand, which would be the same unit) and placed on the map like new sequence. That keeps what a unit is made of '
        f'and destroys the rest, so a backward unit should be placed in its family only where make-up is what holds the family together. A family that gets back more than {pct(conn["home"])} of them '
        'is left out of the first two lists' + (f': {TENTHS[left[0]]} of the first list were, and {TENTHS[left[1]]} of the second' if sum(left) else '') + '. '
        f'Only families at least half of whose units are {conn["shortest"]} bases or longer were looked at, {n(conn["families_looked_at"])} of them: shorter units are alike too easily.',
    ]


def connections_section(conn, shown):
    """The connections, kind by kind: what is counted, and every one that was found, with the commonest unit of each family in full."""
    f, fill = conn['found'], connections_fill(conn)
    out = []
    w = out.append
    w('<h2 id="connections">Connections</h2>')
    intro = connections_intro(conn)
    intro[1] += ' "Show on the map" colours a line\'s groups in every view.'
    for p in intro:
        w('<p>' + re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', esc(p)).replace('shorter units are alike too easily', '<a href="#limits">shorter units are alike too easily</a>') + '</p>')
    for kind, (head, about) in KINDS.items():
        mine = [(k, c) for k, c in enumerate(shown) if c['kind'] == kind]
        if not mine:
            continue
        w(f'<h3 id="conn-{kind}">{head}</h3>')
        w(f'<p>{esc(about.format(**fill))} Found: {n(f[kind])}' + (f'; listed: the {len(mine)} {FIRST_LISTED[kind]}' if len(mine) < f[kind] else '') + '.</p><ul class="conns">')
        for j, (k, c) in enumerate(mine):
            if j == IN_SIGHT and len(mine) > IN_SIGHT + 1:      # the later ones of a long list are folded away
                w(f'</ul><details class="rest"><summary>{len(mine) - IN_SIGHT} more</summary><ul class="conns">')
            w(f'<li><b>{esc(c["title"])}</b> <a class="show" href="#" data-conn="{k}">Show on the map</a><br>' + ' '.join(esc(s) for s in c['said']))
            for b in c['boxes']:
                w(f'<div class="dim small">{esc(b["said"])}</div><div class="seqbox">{esc(b["unit"])}</div>')
            w('</li>')
        w('</ul>' + ('</details>' if len(mine) > IN_SIGHT + 1 else ''))
    return '\n'.join(out)


# ---------------------------------------------------------------------------------------------- what we learned

LEARNED_VARY = ('AC', 'AT', 'A')                                       # point 5: three families of free-standing short repeats, by their short names,
LEARNED_HOLD = ('zinc fingers', 'inside Alu', 'inside L1')           # and three whose repeat is part of a gene or of an element
LEARNED_SAID = {'A': 'runs of A'}                                     # a short name that does not read well in a sentence
LEARNED_CONTROLS = {'CHM13 cut in pieces', 'CHM13 cut and half turned', 'CHM13 assembled again'}      # the controls as the lead of the third group says them
LEARNED_SEARCHED = ('Sorting every repeat unit', 'Two Alu elements side by side', 'Tandem arrays inside transposable elements', 'Zinc-finger arrays')      # the rows of known.tsv that points 1 to 3 lean on
LEARNED_SEARCH_DAY = '25 December 2026'


def covered_once(chrom, start0, end):
    """The bases that some arrays cover, each base counted once."""
    total = 0
    for c in np.unique(chrom):
        mine = np.flatnonzero(chrom == c)
        mine = mine[np.argsort(start0[mine], kind='stable')]
        s, e = start0[mine].astype(np.int64), end[mine].astype(np.int64)
        reach = np.maximum.accumulate(e)
        total += int(np.maximum(0, e - np.r_[s[:1], np.maximum(s[1:], reach[:-1])]).sum())
    return total


def learned_numbers(g, a, lab, elements, conn, sat, twice, claims, fam, genomes=None):
    """Every number of "What we learned", from the files of the build. Where a sentence of the section holds only while a count stays on
    one side of a line (a satellite that lies nine tenths in one family, "about half", "mostly"), the build stops when it no longer does.

    fam: each array's family. genomes: the file the page of more genomes draws from (its meta.json), read, or None; points 4 to 6
    are left out without it."""
    s = g['summary']
    F = {'arrays': s['arrays'], 'bp': s['bp'], 'few': s['units_of_6_or_under']}
    kinds = sorted((k for k in sat['kinds'] if k['kind'] != 'ct'), key=lambda k: -k['bp'])[:3]        # 1: the three largest satellites of the centromere annotation,
    F['satellites'] = {k['kind']: (k['families'][0]['bp'] / k['bp'], k['families'][0]['id']) for k in kinds}      # the share of each that lies in the arrays of one family, and which
    S = F['satellites']
    if (sorted(S) != ['hor', 'hsat2', 'hsat3'] or not 0.85 <= S['hsat3'][0] <= 0.95 or min(S['hor'][0], S['hsat2'][0]) < 0.99
            or S['hsat2'][1] != S['hsat3'][1] or S['hor'][1] == S['hsat2'][1]):
        raise SystemExit('the three largest annotated satellites are no longer alpha satellite in higher-order repeats in one family and HSat2 and HSat3 '
                         'together in another, HSat3 about nine tenths: read point 1 of "What we learned" again')
    rows = twice['by_unit_length']                                   # the map made a second time
    short = [r for r in rows if r['unit_length'][1] <= 19]
    F['parted_short'] = sum(r['parted'] for r in short) / sum(r['units'] for r in short)
    F['short_under'] = short[-1]['unit_length'][1] + 1
    F['parted_long'] = rows[-1]['parted'] / rows[-1]['units']
    F['long_from'] = rows[-1]['unit_length'][0]
    two = (lab['el_rel'] == 2) & (a['copies'] < 3)                   # 2: under three copies, over two or more pieces of one class of element
    names = [str(v) for v in lab['rm_broad_names']]
    kind = np.where(lab['rm_any'] >= 0.5, lab['rm_broad_of_class'][lab['rm_class']], names.index('none'))
    alu = two & (kind == names.index('Alu'))
    F['two_arrays'], F['two_bp'] = int(two.sum()), covered_once(a['chrom'][two], a['start'][two] - 1, a['end'][two])
    F['two_alu'], F['two_alu_bp'] = int(alu.sum()), covered_once(a['chrom'][alu], a['start'][alu] - 1, a['end'][alu])
    if 2 * F['two_alu'] <= F['two_arrays'] or 2 * F['two_alu_bp'] <= F['two_bp']:
        raise SystemExit('the arrays over two pieces of one element are no longer mostly Alu: read point 2 of "What we learned" again')
    counts, by_name = claims['counts'], {e['name']: e for e in g['families']}
    cut = [c for name, c in counts.items() if name in by_name and 'goes_on' in c]                      # families whose unit is a cut Alu beside a whole one:
    F['cut_seen'], F['cut_of'] = sum(c['goes_on'] for c in cut), sum(c['arrays'] for c in cut)           # seen to go on beyond the whole Alu, of all their arrays
    ltr = next(e for e in elements['elements'] if e['name'] == 'LTR12')                                  # 3
    F['ltr12'] = (ltr['pieces_with'], ltr['pieces'])
    conns = conn['connections']
    genes = max((c for c in conns if c['kind'] == 'genes'), key=lambda c: c['genes'])
    if genes.get('family_label') != 'zinc fingers':
        raise SystemExit('the connection with most genes is no longer the zinc-finger family: read "What we learned" again')
    quiet = next(c for c in conns if c['kind'] == 'quiet' and c['family'] == genes['family'])
    mine = fam == genes['family']
    F['fingers'] = {'unit': genes['unit_lengths']['commonest'], 'arrays': genes['arrays'], 'coding': genes['count'], 'genes': genes['genes'],
                    'expected': genes['beside']['expected'], 'repeatmasker': int((lab['rm_any'][mine] >= 0.5).sum()),
                    'quiet': quiet['count'], 'in_a_gene': quiet['in_a_gene_outside_coding']}
    if int(mine.sum()) != genes['arrays']:
        raise SystemExit('connections.json and the layout disagree on the arrays of the zinc-finger family')
    F['ends'] = next(c for c in conns if c['kind'] == 'away' and c.get('what') == 'ends')['count']
    F['satellite_away'] = next(c for c in conns if c['kind'] == 'away' and c.get('what') == 'satellite' and c.get('family_label') == 'HSat2 and HSat3')['count']
    hsat1b = next(k for k in sat['kinds'] if k['kind'] == 'hsat1B')
    F['hsat1b_shift'] = hsat1b['outside']['shifts'][0][0]
    if F['hsat1b_shift'] <= detector_limits()[0] or not 0.25 < hsat1b['in_arrays'] / hsat1b['bp'] < 0.75:
        raise SystemExit('HSat1B no longer repeats at a shift beyond what the detector looks for, with a part of it inside arrays: read the pointers of "What we learned" again')
    if genomes:                                                      # 4 to 6: other genomes on the map
        M, S = genomes['measured'], genomes['measured']['shared']
        on = S['arrays_on_chromosomes_1_to_22']
        pairs = sum(k['people']['pairs'] for k in M['by_kind_of_pair'])
        controls = sorted(sum(k['controls'][name]['differ'] for k in M['by_kind_of_pair']) / sum(k['controls'][name]['pairs'] for k in M['by_kind_of_pair'])
                          for name in M['controls'])
        if set(M['controls']) != LEARNED_CONTROLS:
            raise SystemExit('the controls of the page of more genomes are no longer the three that "What we learned" says they are')
        fams = {f['label']: f for f in M['families']}
        missing = [name for name in LEARNED_VARY + LEARNED_HOLD + ('HSat2 and HSat3', 'alpha satellite') if name not in fams]
        if missing:
            raise SystemExit(f'the file of more genomes has no family called {" or ".join(missing)}')
        if max(fams[name]['differ'] / fams[name]['pairs'] for name in LEARNED_HOLD) >= 0.1:
            raise SystemExit('a family that "What we learned" says mostly keeps its length now differs in a tenth of its pairs or more: read point 5 again')
        hsat, alpha = fams['HSat2 and HSat3'], fams['alpha satellite']
        if not min(alpha['bases_people_1_to_22']) <= alpha['bases_t2t_1_to_22'] <= max(alpha['bases_people_1_to_22']):
            raise SystemExit('the alpha satellite of T2T-CHM13 is no longer within the range of the other haplotypes: read point 6 of "What we learned" again')
        gaps = M.get('gaps')                                         # the runs of N in the assemblies, as the page of more genomes counted them
        if not gaps:
            raise SystemExit('the file of more genomes has no count of the runs of N in the assemblies (measured.gaps): build that page again')
        none = [name for name, bases in zip(M['people'], gaps['bases_of_n_people']) if not bases]
        theirs = [bases for name, bases in zip(M['people'], hsat['bases_people_1_to_22']) if name in none]
        if (not none or len(none) == len(M['people']) or none != gaps['people_with_none'] or gaps['satellite']['label'] != 'HSat2 and HSat3'
                or [min(theirs), max(theirs)] != gaps['satellite']['bases_people_with_none_1_to_22']):
            raise SystemExit('what the file of more genomes says of the haplotypes with no run of N does not hold together: read point 6 of "What we learned" again')
        F['genomes'] = {
            'haplotypes': len(M['people']), 'people': len({name.split()[0] for name in M['people']}), 'on': on,
            'place': S['an_array_at_the_place_in_every_genome'] / on, 'length': S['the_same_length_in_every_genome'] / on,
            'differ': sum(k['people']['differ'] for k in M['by_kind_of_pair']) / pairs, 'controls': (controls[0], controls[-1]),
            'vary': [(name, fams[name]['differ'] / fams[name]['pairs']) for name in LEARNED_VARY],
            'hold': [(name, fams[name]['differ'] / fams[name]['pairs']) for name in LEARNED_HOLD],
            'new_units': M['new_units']['units'], 'new_alike': M['new_units']['alike'] / M['new_units']['units'], 'no_relative': M['new_units']['no_relative'],
            'linked': genomes['placing']['linked'],
            'hsat': (hsat['bases_t2t_1_to_22'], min(hsat['bases_people_1_to_22']), max(hsat['bases_people_1_to_22'])),
            'hsat_controls': (min(hsat['bases_controls_1_to_22']), max(hsat['bases_controls_1_to_22'])),
            'hsat_no_n': (len(none), min(theirs), max(theirs))}
    searched, day = {}, False                                        # what the search of the literature made of points 1 to 3
    with open(os.path.join(HERE, 'known.tsv')) as handle:
        for line in handle:
            day = day or (line.startswith('#') and LEARNED_SEARCH_DAY in line)
            f = line.rstrip('\n').split('\t')
            for start in LEARNED_SEARCHED:
                if f[0].startswith(start):
                    searched[start] = (f[1], (f + [''] * 4)[3])
    if not day or sorted(searched) != sorted(LEARNED_SEARCHED) or any(status != 'known in part' or not missing for status, missing in searched.values()):
        raise SystemExit('known.tsv no longer has points 1 to 3 of "What we learned" as known in part, searched for on the day the section names: read its last paragraph again')
    return F


def learned_blocks(F, repository=''):
    """"What we learned" as blocks: ('h3', text), ('lead', text) for a line under a heading, ('item', number, text) or ('p', text).
    A text has **bold**, `a name` and [words](address); an address is an anchor of the map page, a page beside it, or a full address.
    repository: where the scripts are in public, for the link to the script that counts the section again."""
    one = lambda v: pct(v, 1)                                        # noqa: E731
    megabases = lambda v: f'{v / 1e6:.1f}'                           # noqa: E731
    fg, out = F['fingers'], []
    out.append(('h3', 'The shape of repeat space'))
    out.append(('item', 1, '**Two regimes.** Long units form tight islands that match annotated satellites and transposable elements, with no annotation used: '
                f'of the {TENTHS[len(F["satellites"])]} largest satellites, alpha satellite in higher-order repeats lies [{one(F["satellites"]["hor"][0])} in one family](#shows), '
                f'and HSat2 ({one(F["satellites"]["hsat2"][0])}) and HSat3 (about nine tenths) lie together in another. '
                f'Short units form one mass whose families shade into one another, and {pct(F["few"]["arrays"] / F["arrays"])} of arrays have a unit of 6 bases or under. '
                f'[Made again](#twice) from the table the detector wrote before one change to its code, the map has {one(F["parted_short"])} of units '
                f'under {F["short_under"]} bases in another family, {one(F["parted_long"])} of those of {F["long_from"]} or more.'))
    out.append(('h3', 'What a sequence-only catalogue turns up'))
    out.append(('item', 2, f'**About {pct(F["two_bp"] / F["bp"])} of the bases in arrays are not what people mean by a tandem repeat** but '
                '[two copies, or parts, of one kind of transposable element side by side](#elements), mostly Alu. '
                f'In {pct(F["cut_seen"] / F["cut_of"])} of the {n(F["cut_of"])} arrays with half an Alu as the unit, RepeatMasker has part of an Alu, a whole Alu, '
                'then the rest of the first: [one Alu landed inside another](#shows).'))
    out.append(('item', 3, f'**Some repeats are part of something larger.** {pct(F["ltr12"][0] / F["ltr12"][1])} of [LTR12](#elements) pieces hold an array. '
                f'One family of {fg["unit"]}-base units is the [C2H2 zinc finger](#conn-genes): {n(fg["coding"])} of its {n(fg["arrays"])} arrays lie in the coding sequence of '
                f'{n(fg["genes"])} genes (about {fg["expected"]:.0f} would at the rate of other arrays with units as long), and RepeatMasker names '
                + ('none' if not fg['repeatmasker'] else n(fg['repeatmasker'])) + '.'))
    G = F.get('genomes')
    if G:
        said = lambda pairs: ', '.join(f'{LEARNED_SAID.get(name, name)} {one(v)}' for name, v in pairs)      # noqa: E731
        eight = TENTHS[G['haplotypes']]
        out.append(('h3', f'What {eight} more haplotypes of {TENTHS[G["people"]]} people add'))
        out.append(('lead', 'A pair is an array of T2T-CHM13 and the array at its place in one haplotype. '
                    'The controls are T2T-CHM13 itself, cut in pieces, cut with half the pieces turned over, or assembled again.'))
        out.append(('item', 4, f'**Place is kept, length is not.** Of T2T-CHM13\'s {n(G["on"])} arrays on chromosomes 1 to 22, '
                    f'[{one(G["place"])} have an array at their place]({GENOMES[0]}#measured) in all {eight} haplotypes, and {one(G["length"])} of all {n(G["on"])} '
                    f'one of the same length. {one(G["differ"])} of pairs differ in length, {100 * G["controls"][0]:.1f} to {one(G["controls"][1])} in the controls.'))
        hold = dict(G['hold'])
        out.append(('item', 5, f'**How much a repeat varies goes with what it is.** [Pairs that differ in length]({GENOMES[0]}#families): {said(G["vary"])}. '
                    f'Zinc fingers ({one(hold["zinc fingers"])}) and repeats inside Alu ({one(hold["inside Alu"])}) or L1 ({one(hold["inside L1"])}) mostly keep their length.'))
        out.append(('item', 6, f'**New amounts, not new kinds.** The {eight} have {n(G["new_units"])} [units not on the map]({GENOMES[0]}#measured): {one(G["new_alike"])} are '
                    f'{G["linked"]} alike or more to one that is, {n(G["no_relative"])} are not. On chromosomes 1 to 22, T2T-CHM13 holds {megabases(G["hsat"][0])} Mb of HSat2 and HSat3 '
                    f'(its controls {megabases(G["hsat_controls"][0])} to {megabases(G["hsat_controls"][1])}) and the {eight} {megabases(G["hsat"][1])} to {megabases(G["hsat"][2])}; '
                    f'the {TENTHS[G["hsat_no_n"][0]]} whose assemblies have no run of N hold {megabases(G["hsat_no_n"][1])} to {megabases(G["hsat_no_n"][2])}. '
                    f'An assembly that collapsed a satellite or left some of it out shows no N either, and [nothing here tests that]({GENOMES[0]}#limits). '
                    f'T2T-CHM13\'s alpha satellite is within the {eight}\'s range.'))
    out.append(('p', f'**Pointers, not checked.** [{n(fg["quiet"])} zinc-finger arrays](#conn-quiet) in no track, {n(fg["in_a_gene"])} of them in a gene outside its coding sequence. '
                f'[{n(F["ends"])} telomere-repeat arrays](#conn-away) away from chromosome ends; {n(F["satellite_away"])} HSat2 and HSat3 arrays outside the centromere annotation. '
                f'[HSat1B](#satellites) repeats about every {n(F["hsat1b_shift"])} bases, longer than the detector looks for, so its arrays hold a part of each unit.'))
    script = '`learned_check.py`'                                    # the script that counts the section again, which the first sentence has to name
    if repository:
        script = f'[{script}]({repository}/blob/main/scripts/map/learned_check.py)'
    trust = ('**How far to trust it.** '
             + (f'The numbers of points 1 to 5 are counted by the builds and again by {script}, which shares no code with them; '
                f'those of point 6 it only reads off the page of {TENTHS[G["haplotypes"]]} haplotypes. ' if G else
                f'The numbers of the points are counted by the build and again by {script}, which shares no code with it. ')
             + f'A [literature search](#known) of {LEARNED_SEARCH_DAY} found points 1 to 3 known in part, but not a layout of all units by sequence, the half-Alu repeats as one Alu inside another, '
             'or zinc-finger arrays as one family in a repeat catalogue (PRDM9\'s finger array is a known minisatellite).')
    if G:
        trust += (' Points 4 to 6 were not searched for: that short repeats and satellites differ in length between people is long known, '
                  'and what is counted here is how much, family by family.')
    out.append(('p', trust))
    return out


def learned_html(blocks):
    """The section for the page. Where the page is wide the groups of points stand side by side, what the map alone shows on the left and
    what other genomes add on the right, and the two notes stand side by side under them."""
    def text(t):
        t = esc(t)
        t = re.sub(r'\*\*(.+?)\*\*', r'<b>\1</b>', t)
        t = re.sub(r'`([^`]+)`', r'<code>\1</code>', t)
        return re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'<a href="\2">\1</a>', t)
    groups, notes = [], []
    for block in blocks:
        if block[0] == 'h3':
            groups.append([[f'<h3>{esc(block[1])}</h3>'], []])
        elif block[0] == 'lead':
            groups[-1][0].append(f'<p class="terms">{text(block[1])}</p>')
        elif block[0] == 'item':
            groups[-1][1].append(block)
        else:
            notes.append(f'<p class="note">{text(block[1])}</p>')
    said = ['\n'.join(head + [f'<ol start="{items[0][1]}">'] + [f'<li>{text(item[2])}</li>' for item in items] + ['</ol>']) for head, items in groups]
    columns = [said[:2], said[2:]] if len(said) > 2 else [said]
    return '\n'.join(['<h2 id="learned">What we learned</h2>', f'<div class="learned{" two" if len(columns) > 1 else ""}">']
                     + ['<div>\n' + '\n'.join(column) + '\n</div>' for column in columns] + notes + ['</div>'])


def learned_md(blocks, pages, level='###'):
    """The section for the write-up and for the README: the same words, with the addresses written out in full."""
    def text(t):
        return re.sub(r'\]\(([^)]+)\)', lambda m: m.group(0) if m.group(1).startswith('http') else f']({pages}{m.group(1)})', t)
    out = []
    for k, block in enumerate(blocks):
        if block[0] == 'h3':
            out += [f'{level} {block[1]}', '']
        elif block[0] == 'item':
            out.append(f'{block[1]}. {text(block[2])}')
            if k + 1 < len(blocks) and blocks[k + 1][0] != 'item':
                out.append('')
        else:
            out += ['', text(block[1]), '']
    return re.sub(r'\n{3,}', '\n\n', '\n'.join(out)).strip('\n')


# ---------------------------------------------------------------------------------------------- the write-up beside the figures

def front_door(g, longer, sat, demo, twice=None, check=None, detector=None, demo_share=None):
    """The numbers and paragraphs of the README at the top of the repository that come from the map: name -> text.

    The README marks each with <!--map:NAME--> before and <!--/map--> after; front() writes them in."""
    s = g['summary']
    finder, sizes, large, found, blank, other = beside_finder(sat)
    out = {'arrays': n(s['arrays']), 'units': n(s['units']), 'families': n(s['families']), 'rings': n(longer['summary']['arrays']),
           'genome_share': pct(s['bp'] / s['genome_bp']) if s.get('genome_bp') else '',
           'beside': (f'Set beside Tandem Repeats Finder, {mb(finder["outside_bp"])} Mb of the {mb(finder["bp"])} Mb it reports lies outside every array: '
                      f'{outside_said(sat, "`tandem.py`", "front")} {large_said(sat, "`tandem.py`")}')}
    out['inpage'] = in_page_said(check, detector, s['units'], demo_share, short=True)
    out['twice'] = ''
    if twice:
        rows = twice['by_unit_length']
        short = [r for r in rows if r['unit_length'][1] <= 19]
        out['twice'] = (f': the map was made a second time, from the table of arrays that `tandem.py` wrote for the same genome before one change to its code. '
                        f'{pct(twice["arrays_in_common"] / twice["other"]["arrays"], 1)} of that table\'s arrays are arrays of this map too, '
                        f'yet {pct(sum(r["parted"] for r in short) / max(1, sum(r["units"] for r in short)), 1)} of the units of under 20 bases parted from most of their family, '
                        f'against {pct(rows[-1]["parted"] / max(1, rows[-1]["units"]), 1)} of the units of {n(rows[-1]["unit_length"][0])} bases and over')
    if not demo:
        out['placing'] = 'No demonstration has been built yet: `python3 scripts/map/place_demo.py WORK FETCHED` makes one.'
        return out
    text = []
    rd = demo.get('reads') or {}
    if 'at_their_place' in rd:
        cut = rd['cut_from_the_assembly']
        own = sum(row['own'] for row in rd['at_their_place'].values())
        near = sum(row['alike_there'] for row in rd['at_their_place'].values())
        known = sum(sum(row.values()) for row in rd['at_their_place'].values())
        cut_own = sum(row['own'] for row in cut['at_their_place'].values())
        cut_known = sum(sum(row.values()) for row in cut['at_their_place'].values())
        text.append(f'It was checked on real reads of the map\'s own genome, the one input with a known answer: of {n(known)} arrays in {n(rd["reads_at_a_sure_place"])} long accurate reads, '
                    f'{pct(own / known)} have the very unit of the map\'s own array at the place the read comes from and {pct(near / known)} more a unit alike to it. '
                    f'The same stretches cut from the assembly, with a read\'s ends and none of its errors, hold {n(cut_known)} arrays, and {pct(cut_own / cut_known)} of those have the very unit of the map\'s own array'
                    + (', so the method is steady and most of the difference is in the reads\' own bases.' if cut_own / cut_known - own / known >= 0.05 else '.'))
    a, mouse, nr = demo['assembly'], demo['mouse'], demo['assembly']['no_relative']
    sat_row = max(mouse['arrays'], key=lambda r: r['bp'])
    took = round(a['seconds_to_find'] + a['seconds_to_place'], -1)
    tried = (f'It was also tried on sequence the map never saw: two loci in both haplotypes of ten people, {a["name"]} ({n(a["arrays"])} arrays found and placed in about {took} seconds, '
             f'{pct(a["how"]["same"] / a["arrays"])} with the very unit of an array of the map), and a stretch of mouse satellite, which comes out '
             + ('with no relative, as it should.' if sat_row['how'] == 'none' else f'{sat_row["alike"]:.2f} alike to a unit of the map, which it should not.'))
    wrong = []
    if nr.get('matched'):
        wrong.append('a repeat whose copies are far apart is read at different unit lengths in two assemblies and then comes out with no relative')
    wrong.append('a short unit is placed whatever it comes from')
    tried += f' It also goes wrong in ways the write-up shows with examples: {"; and ".join(wrong)}. It does not name interspersed repeats.'
    text.append(tried)
    out['placing'] = '\n\n'.join(text)
    return out


def front(path, values):
    """Write the map's numbers into the README at the top of the repository, between its marks. Returns the names written."""
    text = open(path).read()
    seen = []

    def put(match):
        name = match.group(1)
        if name not in values:
            raise SystemExit(f'{path} marks a value named {name!r}, and page.py has none of that name')
        seen.append(name)
        block = match.group(2).startswith('\n')
        return f'<!--map:{name}-->' + ('\n' + values[name] + '\n' if block else values[name]) + '<!--/map-->'

    new = re.sub(r'<!--map:([a-z_]+)-->(.*?)<!--/map-->', put, text, flags=re.S)
    if new != text:
        with open(path + '.part', 'w') as handle:
            handle.write(new)
        os.replace(path + '.part', path)
    return seen


def notes(g, claims, elements, longer, sat, checks, demo, pages, repository, twice=None, check=None, detector=None, demo_share=None, conn=None, shown=(), steps=(), learned=()):
    """The write-up beside the figures, for reading without a browser: the same numbers as the page, in fewer words."""
    s = g['summary']
    fams = g['families']
    by_name = {e['name']: e for e in fams}
    counts = claims['counts']
    alone = s['alone']
    total = s['arrays']
    E, L, F = elements['summary'], longer['summary'], sat['finder']
    rel = [int(E['relation'][str(k)]) for k in range(4)]
    kinds = {k['kind']: k for k in sat['kinds']}
    checked = [e for e in fams if e['check']]
    tight = [e for e in checked if e['check']['inside'][1] >= TIGHT]
    loose = [e for e in checked if e['check']['inside'][1] < LOOSE]
    base = float(np.median([e['check']['outside'][1] for e in checked]))
    out = []
    w = out.append
    w('# A map of the tandem repeats of T2T-CHM13')
    w('')
    w(f'`scripts/tandem.py` found {n(total)} tandem repeat arrays in the complete human genome T2T-CHM13v2.0, covering {mb(s["bp"])} Mb with each base counted once. '
      'The map lays all of them out to see whether they fall into types, says what the types are, and sets them beside the transposable elements, '
      'the segmental duplications, the genes and the annotated satellites of the same genome.')
    w('')
    if pages:
        w(f'**The map is a web page: <{pages}>.** Its files are in [`docs/`](../) of this repository, and a copy of the repository can serve them:')
        w('')
        w('```bash')
        w('cd docs && python3 -m http.server 8000      # then open http://localhost:8000')
        w('```')
    else:
        w('**The map is a web page**, `docs/index.html`, with the families and their sequence on `docs/families.html`. Both are static files that fetch their data from `docs/data/`, '
          'so they have to come from a web server: GitHub Pages serving `docs/`, or on your own machine')
        w('')
        w('```bash')
        w('cd docs && python3 -m http.server 8000      # then open http://localhost:8000')
        w('```')
    w('')
    w('This file is written by `scripts/map/page.py` together with the page, from the same files, so its numbers are the page\'s numbers. '
      'The page has more: every family with three of its arrays drawn base by base, the tables behind each statement, and the sequence wherever two methods differ.')
    w('')
    w('![Every distinct unit of the arrays: units whose bases mostly match lie together](map_units.png)')
    w('')
    if learned:
        w('## What we learned')
        w('')
        w(learned_md(learned, pages))
        w('')
    if steps:
        plain = lambda s: re.sub(r'</?code>', '`', s)       # noqa: E731
        w('## How the map is made, in six steps')
        w('')
        w('The sequence alone makes the map. The drawings show a real array and two real units.')
        w('')
        w('![The six steps, each with a drawing](map_made.svg)')
        w('')
        for k, (head, said) in enumerate(steps):
            w(f'{k + 1}. **{head}.** {plain(said)}')
        w('')
        w('No annotation took part in any step. Four published ones, called tracks below (RepeatMasker, the centromere satellite annotation, segmental duplications and RefSeq genes), are laid over the finished map.')
        w('')
    w('## Three views of the same arrays')
    w('')
    w('The same arrays are in all three views.')
    w('')
    w(f'- **Which units are alike.** One mark is one distinct unit, and stands for every array that has it: the {n(s["arrays"])} arrays have {n(s["units"])} units. '
      'Units that read alike, base against base, lie together. A unit that many arrays have gets a slightly larger mark, growing with the number of digits in the count and not with the count, '
      f'so that no mark hides its neighbours; the {NAMED_UNITS} units with most arrays are outlined and named on the map with their count. '
      'A mark\'s colour is its unit\'s length, from blue at 1 base to magenta at 1,000, a tenfold step at a time, so that a faint mark means few marks and not a short unit; '
      'the colours were put through a simulation of three kinds of colour blindness (`scripts/map/ramp_check.py`), and neighbouring stops stay '
      f'{int(10 * ramp_check.least_apart()) / 10:.1f} or more apart in each (OKLab, times 100), on a light screen and on a dark one. '
      'Pointing at a mark says its unit and how many arrays have it, and a click leads on to those arrays. '
      'Only who is next to whom means anything; how far apart two islands lie does not.')
    w('- **How the array is built.** One dot is one array, placed by two things measured on it, unit length across and copies up to begin with.')
    w('- **Where the array is.** The chromosomes, each array at its place.')
    w('')
    w('On the page the first view and the chromosomes share the first screen. Pointing at the map lights, on the chromosomes, every array of the marks round the pointer; '
      'pointing at a chromosome lights, on the map, the unit of every array in that stretch. A click keeps one unit, with its arrays marked on the chromosomes.')
    w('')
    w('Highlight a family, a stretch of a chromosome, a unit you type or a loop you draw, and the same arrays take a colour in all three views: on the first, the marks of their units.')
    w('')
    w('![Three families in three views](map_views.png)')
    w('')
    w('## What it shows')
    w('')
    w(f'1. **Few units, many arrays.** With the starting base and the strand of a unit set aside, the {n(total)} arrays have {n(s["units"])} distinct units. '
      f'{n(s["units_shared"]["arrays"])} arrays ({pct(s["units_shared"]["arrays"] / total)}) share their unit with another array, and '
      f'{n(s["units_of_6_or_under"]["arrays"])} ({pct(s["units_of_6_or_under"]["arrays"] / total)}) have one of only {n(s["units_of_6_or_under"]["units"])} units of 6 bases or under.')
    w(f'2. **Families.** Each unit was laid base against base along its {s["candidates"]} nearest units by word make-up, {n(s["pairs_aligned"])} pairs. Pairs {s["linked"]} alike or more are linked '
      f'({n(s["links"])} links), and a family is a community of the graph of links: units with many links among themselves and few to the rest. That gives {n(s["families"])} families, '
      f'{n(s["families_of"]["100"])} of them with 100 distinct units or more. A family is not everything its units are linked to: {n(s["links_between_families"])} links '
      f'({pct(s["links_between_families"] / s["links"], 1)}) join two families.')
    w('3. **The largest families.** By arrays: ' + '; '.join(f'{e["name"]}, {n(e["arrays"])}' for e in s['most_arrays'][:5]) + '. '
      'By bases, each base counted once: ' + '; '.join(f'{e["name"]}, {mb(e["bp"])} Mb' for e in s['most_bases'][:5]) + '. '
      f'[families.md](families.md) lists the {len(fams)} that are described: the 50 with most arrays, the 30 with most bases and those named by hand.')
    agree = [k for k in sat['kinds'] if k['kind'] != 'ct' and k['bp'] >= 5e6 and k['in_arrays'] >= 0.95 * k['bp'] and k['families']]
    if agree:
        w('4. **The large satellites come out of the sequence alone.** Starting from the centromere satellite annotation, which took no part: '
          + '; '.join(f'{pct(k["in_arrays"] / k["bp"], 1)} of its {mb(k["bp"])} Mb of {CENSAT_SAID.get(k["kind"], k["kind"])} lies inside arrays' for k in agree)
          + '. Two methods agree there; where they differ is under "Beside the satellite annotation" below.')
    w(f'5. **Tight families and loose ones.** One unit of a family and one of another family are {base:.2f} alike at the median, which is what "unrelated" comes to on this scale. '
      f'In {len(tight)} of the {len(fams)} described families two of the family\'s own units are {TIGHT} alike or more (satellites, and repeats inside one kind of transposable element); '
      f'in {len(loose)} they are under {LOOSE} (families of short, simple units, which are chains in which each unit is like the next).')
    alu = [by_name[name] for name in counts if name in by_name and 'arrangement' in counts[name]]
    if alu:
        w(f'6. **Two Alu elements side by side read as a repeat, in three ways.** {len(alu)} families whose unit is an Alu or a large part of one hold {n(sum(e["arrays"] for e in alu))} arrays. '
          'By RepeatMasker\'s coordinates within each element, which were not used to make the families:')
        for e in alu:
            c = counts[e['name']]
            w(f'   - {e["name"]}: {n(c["arranged"])} of {n(c["arrays"])} arrays ({pct(c["arranged"] / c["arrays"])}) are {c["arrangement"]}'
              + (f'; in {n(c["goes_on"])} of those ({pct(c["goes_on"] / c["arranged"])}) the cut Alu goes on at the far side of the whole one' if 'goes_on' in c else '') + '.')
        w('')
        w('   Where the cut Alu goes on, the "repeat" is one Alu that landed in the middle of another, read at one of its two joins. For the rest nothing is claimed.')
    fingers = next((e for e in fams if counts.get(e['name'], {}).get('units_spaced')), None)
    if fingers:
        c = counts[fingers['name']]
        w(f'7. **Zinc fingers, found with no annotation.** {n(fingers["arrays"])} arrays have a unit of {n(fingers["period"][1])} bases, each unit coding for one C2H2 zinc finger. '
          'That such arrays exist is well known (the finger array of PRDM9 is a textbook minisatellite). What the map adds is that they come out as one family from the sequence alone and that RepeatMasker has '
          + ('nothing at any of them. ' if dict(fingers['rm']).get('none', 0) == 1 else f'nothing at {pct(dict(fingers["rm"]).get("none", 0))} of them. ')
          + f'{n(c["units_spaced"])} of its {n(c["units"])} units ({pct(c["units_spaced"] / c["units"])}) spell the spacing of a finger\'s cysteines and histidines in a frame '
          f'with no stop, against {n(c["other_spaced"])} of {n(c["other_units"])} other 84-base units ({pct(c["other_spaced"] / c["other_units"])}); {n(c["coding"])} of its {n(c["arrays"])} arrays overlap the coding sequence of '
          f'{n(c["genes"])} RefSeq genes.' + (' The finger array of PRDM9 itself is in another, small family.' if not c.get('prdm9_here', 1) else ''))
    w(f'8. **Arrays in no family.** {n(alone["arrays"])} arrays ({pct(alone["arrays"] / total, 1)}, {mb(alone["bp"])} Mb) have a unit that is not {s["linked"]} alike to any of its {s["candidates"]} nearest units. '
      f'Their units are longer than most (median {n(alone["period"][1])} bases), and RepeatMasker has nothing for {pct(dict(alone["rm"]).get("none", 0))} of them.')
    w('')
    w('[claims.txt](claims.txt) counts again, by code the rest of the map does not use, what the names of the families say (items 6 and 7, and that the array at each chromosome end is in the AACCCT family).')
    w('')
    if conn:
        f = conn['found']
        w('## Connections')
        w('')
        for p in connections_intro(conn):
            w(p)
            w('')
        w('On the page each line colours its groups in every view.')
        w('')
        fill = connections_fill(conn)
        for kind, (head, about) in KINDS.items():
            mine = [c for c in shown if c['kind'] == kind]
            if not mine:
                continue
            w(f'**{head}.** {about.format(**fill)} Found: {n(f[kind])}' + (f'; listed: the {len(mine)} {FIRST_LISTED[kind]}' if len(mine) < f[kind] else '') + '.')
            w('')
            for c in mine:
                w(f'- **{c["title"]}.** ' + ' '.join(c['said']))
            w('')
    w('## The second layer')
    w('')
    w('The tracks of UCSC for this genome were read after the map was made. They place and group nothing: each array gets labels, and where a track and the arrays differ the page shows sequence.')
    w('')
    w('![Where RepeatMasker has each array](map_tracks.png)')
    w('')
    w('### Arrays and transposable elements')
    w('')
    w(f'{n(rel[0])} arrays ({pct(rel[0] / total, 1)}) overlap no interspersed element that RepeatMasker has by 30 bases or more (or by half of the array, if it is shorter than 60); '
      f'{n(rel[1])} ({pct(rel[1] / total, 1)}) lie inside one piece of an element; '
      f'{n(rel[2])} ({pct(rel[2] / total, 1)}) run over two or more pieces of one class on one strand, most of them the Alu pairs above; {n(rel[3])} ({pct(rel[3] / total, 1)}) are anything else. '
      'RepeatMasker gives each piece its place in the element\'s own consensus, so for the arrays inside one piece the place along the element can be read off. '
      f'The page has that for {n(E["names"])} kinds of element.')
    often = sorted([r for r in elements['elements'] if r['pieces'] >= 100], key=lambda r: -r['pieces_with'] / r['pieces'])[:6]
    w('')
    w('- In some elements most pieces hold an array, at one place along the element: ' + ', '.join(f'{r["name"]} ({pct(r["pieces_with"] / r["pieces"])} of {n(r["pieces"])} pieces)' for r in often)
      + '. There the repeat is part of the element\'s own sequence.')
    by_el = {r['name']: r for r in elements['elements']}
    alus = [by_el[name] for name in ('AluJb', 'AluSx', 'AluY', 'AluYb8', 'AluYa5') if name in by_el]
    if len(alus) >= 3:
        w('- Inside an Alu the arrays are the tail of A. The share of pieces that hold one: ' + ', '.join(f'{r["name"]} {pct(r["pieces_with"] / r["pieces"], 1)}' for r in alus)
          + '. Pieces of the older kinds are more often incomplete, so these shares are not a clean measure of the tail.')
    w('')
    w('![Where arrays lie along transposable elements](map_elements.png)')
    w('')
    w('### Repeats with a longer unit')
    w('')
    w(f'`tandem.py` looks for units of up to {n(L["longest_reach"])} bases. Longer ones were read off UCSC\'s track of segmental duplications (pairs that lie side by side on one strand: {n(L["candidates"])} candidates) '
      f'and each was checked on the sequence: of its {L["word"]}-base words, what share stands again exactly one unit further on. {n(L["arrays"])} passed, {mb(L["bp"])} Mb, the pass mark being {round(100 * LONG_PASS)} words in 100, which is what copies about {pct(LONG_PASS ** (1 / L["word"]))} alike give; '
      f'{n(L["not_held"])} of them are less than half covered by arrays, {mb(L["bp_not_held"])} Mb that no array holds. They are the rings on the second view: the arrays of ribosomal DNA, and among others the repeats that hold '
      + and_list(r['genes'][0] for r in [r for r in longer['arrays'] if r['genes'] and not r['genes'][0].startswith('LOC')][:8])
      + '. A repeat that the track does not report as a pair is not among them.')
    w('')
    w('![Every array by unit length and copies, with the longer units as rings](map_long.png)')
    w('')
    w('### Beside the satellite annotation')
    w('')
    w('Starting from the centromere satellite annotation, with every base counted once:')
    w('')
    w(f'| the annotation\'s kind | Mb it has | inside arrays | outside arrays and tested, Mb | stands again within {n(sat["own_reach"])} bases | stands again further on | does not |')
    w('| --- | ---: | ---: | ---: | ---: | ---: | ---: |')
    for k in sat['kinds']:
        if 'outside' not in k:
            continue
        o = k['outside']
        w(f'| {CENSAT_SAID.get(k["kind"], k["kind"])} | {mb(k["bp"])} | {mb(k["in_arrays"])} ({pct(k["in_arrays"] / k["bp"], 1)}) | {mb(o["tested_bp"])} | {mb(o["again_near_bp"])} | {mb(o["again_far_bp"])} | {mb(o["not_again_bp"])} |')
    w('')
    w(f'A stretch that the annotation has and no array holds was laid against the genome 1 to {n(sat["reach"])} bases further on, and "stands again" means that at some shift at least {sat["again"]} of its bases are the same as the base that far on '
      f'and that this is at least {sat["above"]} above the median over all shifts. '
      + (f'HSat1B is the clearest case: {mb(kinds["hsat1B"]["outside"]["again_far_bp"])} Mb of it stands again about {n(kinds["hsat1B"]["outside"]["shifts"][0][0])} bases on, so its unit is longer than `tandem.py` looks for, '
         'and the arrays hold only a part of each unit. ' if 'hsat1B' in kinds and kinds['hsat1B']['outside']['shifts'] else '')
      + (f'Most of the beta satellite outside arrays ({mb(kinds["bsat"]["outside"]["not_again_bp"])} of {mb(kinds["bsat"]["outside"]["tested_bp"])} Mb) does not stand again at all: RepeatMasker reads its copies as a median of '
         f'{kinds["bsat"]["outside"]["rm_satellite_diverged"][1]:.0f}% away from its consensus, too far apart for a method that lays the sequence against itself.'
         if 'bsat' in kinds and kinds['bsat']['outside']['rm_satellite_diverged'] else ''))
    w('')
    w(f'**Beside Tandem Repeats Finder.** {mb(F["outside_bp"])} Mb of the {mb(F["bp"])} Mb it reports lies outside every array: {outside_said(sat, "`tandem.py`", "written")} '
      f'{large_said(sat, "`tandem.py`")} {records_said(sat, "`tandem.py`")}')
    w('')
    w('## Placing a new sequence')
    w('')
    w('`scripts/map/place.py` puts sequence the map has never seen on it: a read, a contig, an insertion, a whole assembly. `tandem.py` finds its arrays, and each array\'s unit gets one of three answers: '
      f'**the same unit** as arrays of the map; **alike** to units of the map ({s["linked"]} or more, by the same two steps the map was made with), with the family most of its links go to; or **no relative**. '
      'A record with no array gets the answer "no array": the map has nothing to say about sequence that does not repeat side by side, and cannot name an interspersed repeat. '
      'Each placement carries its chance level: the unit is shuffled 20 times, and read backwards, and the shuffles and the backward reading are placed the same way. '
      'Nothing on the map moves; the page can open the file `place.py --json` writes and show the new arrays on the first two views.')
    w('')
    w('```bash')
    w('python3 scripts/map/place.py WORK new.fa --json placed.json > placed.tsv')
    w('python3 scripts/map/place_demo.py WORK FETCHED          # the demonstration below; fetches 25 MB')
    w('```')
    w('')
    w(in_page_said(check, detector, s['units'], demo_share)
      + ' `scripts/map/place_check.py` writes the units and what the command line answers for them, and the page, opened with `#check=` and that file after its address, counts how often its own answers are the same.')
    w('')
    if demo:
        b, a, m = demo['put_back'], demo['assembly'], demo['mouse']
        inside = sum(r['in_a_family'] for r in b['by_unit_length'])
        back = sum(r['back_in_its_family'] for r in b['by_unit_length'])
        nr = a['no_relative']
        sat_row = max(m['arrays'], key=lambda r: r['bp'])
        w(f'- **The check.** {n(b["units"])} units of the map were taken out one at a time and placed as if new: of the {n(inside)} in a family, {n(back)} ({pct(back / inside, 1)}) came back to their own.')
        if demo.get('reads') and 'at_their_place' in demo['reads']:
            rd = demo['reads']
            cut = rd['cut_from_the_assembly']
            own = sum(row['own'] for row in rd['at_their_place'].values())
            near = sum(row['alike_there'] for row in rd['at_their_place'].values())
            known = sum(sum(row.values()) for row in rd['at_their_place'].values())
            cut_own = sum(row['own'] for row in cut['at_their_place'].values())
            cut_known = sum(sum(row.values()) for row in cut['at_their_place'].values())
            w(f'- **Real reads of CHM13 itself**, the one input with a known answer ({n(rd["reads"])} long accurate reads, {mb(rd["bases"])} Mb, run {rd["run"]}): of the {n(known)} arrays in the {n(rd["reads_at_a_sure_place"])} reads '
              f'whose place on the genome is sure, {n(own)} ({pct(own / known, 1)}) have the very unit of the map\'s own array at that place and {n(near)} a unit alike to it. '
              f'The same stretches cut from the assembly, with a read\'s ends and none of its errors: {n(cut_own)} of {n(cut_known)} ({pct(cut_own / cut_known, 1)}). '
              f'A unit that the map has at one place only named that place for {n(rd["unit_at_one_place"][1])} of {n(rd["unit_at_one_place"][0])} arrays of the reads.')
        for locus in demo['loci']:
            w(f'- **{locus["what"][0].upper() + locus["what"][1:]}**, in {locus["new_records"]} assemblies the map never saw (both haplotypes of ten people, and GRCh38): of {n(locus["arrays"])} arrays, '
              f'{n(locus["how"]["same"])} have the same unit as an array of the map, {n(locus["how"]["alike"])} are alike to one, {n(locus["how"]["none"])} have no relative.')
        w(f'- **{a["name"][0].upper() + a["name"][1:]}**: {n(a["arrays"])} arrays, found and placed in {a["seconds_to_find"] + a["seconds_to_place"]} seconds. {n(a["how"]["same"])} ({pct(a["how"]["same"] / a["arrays"])}) have the same unit as an array of the map, '
          f'{n(a["how"]["alike"])} ({pct(a["how"]["alike"] / a["arrays"])}) are alike to one, {n(a["how"]["none"])} ({pct(a["how"]["none"] / a["arrays"], 1)}) have no relative.')
        longest = a['by_length'][-1]
        w(f'- **The two tests of chance on that chromosome.** Every unit was shuffled {a["shuffles_each"]} times and read backwards, and those were placed by the same steps. '
          f'Of the placed units of 100 bases and over, {n(longest["backwards_same_family"])} of {n(longest["units_placed"])} ({pct(longest["backwards_same_family"] / max(1, longest["units_placed"]), 1)}) '
          f'land in the same family when read backwards, and {n(longest["shuffles_same_family"])} of their {n(longest["shuffles"])} shuffles ({pct(longest["shuffles_same_family"] / max(1, longest["shuffles"]), 1)}) do. '
          'A shuffle understates how often a family is reached by make-up alone; the backward reading is the one to go by.')
        w(f'- **Mouse.** The major satellite of the mouse ({n(sat_row["period"])}-base unit), which the human genome does not have, comes out with no relative: the most alike unit of the map is {sat_row["alike"]:.2f} alike, as unrelated units are.')
        w('')
        w('Where it goes wrong:')
        w('')
        if nr.get('tested'):
            w(f'- **"No relative" does not mean new.** Of the {nr["arrays"]} arrays of {a["name"]} with no relative, {nr["matched"]} lie in a stretch that CHM13 chr21 has too, and at {nr["with_map_arrays"]} of those the map has arrays of its own, '
              f'with units {nr["best_alike"][1]:.2f} alike to the new one at the median. A repeat whose copies are far from one another is read at one unit length in one assembly and at another in the next.')
        wrong = [r for r in m['arrays'] if r['how'] == 'alike' and r['shuffles'] and len(r['unit']) >= 20]
        if wrong:
            r = wrong[0]
            w(f'- **A placement by chance.** A {n(r["period"])}-base unit inside the mouse satellite comes out {r["alike"]:.2f} alike to a unit of the human family "{r["family_name"]}", which it is not. '
              f'Its chance level says so: {r["shuffles"][1] + r["shuffles"][2] + r["shuffles"][3]} of {r["shuffles"][0]} shuffles of it are placed too.'
              + back_clause(r.get('backwards'), r['family']))
        have = sum(v[0] for v in demo['short_units'].values())
        can = sum(v[1] for v in demo['short_units'].values())
        w(f'- **Short units are placed whatever they come from.** {n(have)} of the {n(can)} units of up to six bases that there can be are on the map, so a short repeat is nearly always "the same unit", in any sequence of any species.')
        w('- **In the page it is slower.** ' + ('The detector has no compiled part there, so sequence that is repeat from end to end takes it minutes where the command line takes seconds.' if detector else
                                              'The page places a unit, not a sequence: finding the arrays of a sequence is the work of the detector, which is Python and C and runs on the command line.')
          + ' A unit of 2,000 bases takes the page about ten seconds to place, where a short one takes one.')
        w('')
    w('## What was already known')
    w('')
    w('Whether any of this is new was looked into on 25 December 2026 in PubMed, Europe PMC, bioRxiv and by web search; `scripts/map/known.tsv` holds the outcome with its sources, and the page shows it as a table. '
      '"Nothing found" is the outcome of a search, not proof.')
    w('')
    with open(os.path.join(HERE, 'known.tsv')) as handle:
        for line in handle:
            f = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(f) < 4 or f[0] == 'topic':
                continue
            w(f'- **{f[0]}**: {f[1]}.' + (f' Not found: {f[3][0].lower() + f[3][1:]}' if f[3] else ''))
    w('')
    w('## What it cannot show')
    w('')
    w('- **Distances on the first view.** The layout keeps neighbours together and nothing else. The families do not come from the layout.')
    by_length = {tuple(c['unit_length']): c for c in checks['by_chance']}
    short, mid, long_ = checks['by_chance'][0], by_length[(40, 99)], checks['by_chance'][-1]

    def chance(c):
        return (f'{n(c["shuffled_linked"])} of {n(c["units"])} get a link when shuffled and {n(c["backwards_linked"])} when read backwards '
                f'({n(c["backwards_linked_to_its_family"])} to the very family the unit is in), beside {n(c["real_linked"])} of the units as they are')

    w('- **What a link is worth.** A unit is in a family exactly when it has a link. Sequence with no relatives was made from units of the map in two ways, shuffled and read backwards, and put through the map\'s own steps. '
      f'Units of {short["unit_length"][0]} to {short["unit_length"][1]} bases: {chance(short)}. Units of 40 to 99 bases: {chance(mid)}. Units of {long_["unit_length"][0]} bases and over: {chance(long_)}. '
      'A family of short units says its units are made of the same few bases in much the same order, and so does a family of simple longer units; from 100 bases up nearly every family is a statement about sequence. '
      'The shuffle is the more lenient test of the two.')
    at = s['alone_if_linked_at']
    w(f'- **Where a family of short units ends.** Short units form one continuum, and its borders are one cut of several that would do as well. The threshold is a choice too: '
      f'with links at 0.7 alike {n(at["0.70"]["arrays"])} arrays would be in no family, at {s["linked"]} {n(at["0.80"]["arrays"])}, at 0.9 {n(at["0.90"]["arrays"])}.')
    if twice:
        h, o, both = twice['here'], twice['other'], twice['in_a_family_on_both']
        named = and_list(f'{unit_said(u["unit"])} ({n(u["arrays"])} arrays)' for u in twice['parted_with_most_arrays'][:5])
        w(f'- **Families of short units do not hold still.** The map was made a second time by the same steps, from the table of arrays that `tandem.py` wrote for the same genome before one change to its code: {n(twice["arrays_in_common"])} arrays are in both, '
          f'{pct(twice["arrays_in_common"] / h["arrays"], 1)} of the {n(h["arrays"])} of this map and {pct(twice["arrays_in_common"] / o["arrays"], 1)} of the {n(o["arrays"])} of the other. '
          'Each family of the other map was matched with the family of this map that holds most of its units. '
          f'Of the {n(both)} units that are in a family on both maps, {n(twice["parted"])} ({pct(twice["parted"] / both, 1)}) are not in the family matched with theirs, '
          f'and they hold {n(twice["arrays_parted"])} of the {n(twice["arrays"])} arrays of those units ({pct(twice["arrays_parted"] / twice["arrays"], 1)}). '
          f'The ones with most arrays: {named}. A family of short units, and its name, is one cut through a continuum that a change in a few arrays in a thousand can move. By unit length:')
        w('')
        w('  | unit length, bases | units in a family on both maps | parted from most of their company | arrays of those units on this map | arrays with a unit that parted |')
        w('  | --- | ---: | ---: | ---: | ---: |')
        for r in twice['by_unit_length']:
            lo, hi = r['unit_length']
            w(f'  | {lo} to {hi} |' if hi < 10000 else f'  | {lo} and over |')
            out[-1] += (f' {n(r["units"])} | {n(r["parted"])} ({pct(r["parted"] / max(1, r["units"]), 1)}) | {n(r["arrays"])} | '
                        f'{n(r["arrays_parted"])} ({pct(r["arrays_parted"] / max(1, r["arrays"]), 1)}) |')
        w('')
    a, sh = checks['alone'], checks['alone_shuffled']
    w(f'- **Relatives the search missed.** Only the {s["candidates"]} nearest units by word make-up were laid against each unit. Of {a["units"]} units in no family, a search of all {n(checks["all_units"])} units found '
      f'a unit {s["linked"]} alike for {a["reach_linked"]}, and for {sh["reach_linked"]} of the same units with their bases shuffled.')
    w(f'- **Counts of arrays are not counts of places.** A satellite reported in pieces counts once a piece. Bases are the steadier measure, each counted once: the arrays\' lengths add up to {mb(s["bp_summed"])} Mb and they cover {mb(s["bp"])} Mb.')
    w('- **What is inside an array.** An array is placed by its unit, the consensus of its copies. How alike the copies are is on the second view. Higher-order structure is not drawn.')
    w(f'- **What the table of arrays lacks.** Units over {n(L["longest_reach"])} bases (some are added as rings), repeats under the detector\'s score floor, and satellite whose copies have drifted far apart.')
    w('- **The tracks are other readings.** They were taken as UCSC serves them and not checked. Where a track agrees with a family, two methods agree, and neither is taken as the truth.')
    w(f'- **One genome.** Nothing here says how an array varies between people; the page of 8 more haplotypes (`docs/{GENOMES[0]}`) shows where they have more or less of a repeat.')
    w('- **Names.** A family\'s name was given by hand, in `scripts/map/names.tsv`, after reading its sequence and the tracks. The counts and the drawn sequence are the claim.')
    w('')
    w('## Files in this folder')
    w('')
    w('| file | what it is |')
    w('| --- | --- |')
    w(f'| `map_units.png` | the first view: one mark per distinct unit, coloured by unit length; the families and the {NAMED_UNITS} units with most arrays named |')
    w('| `map_made.svg` | how the map is made, in six drawings: written by `page.py`, with a real array and two real units |')
    w('| `map_views.png` | three families picked out in all three views |')
    w('| `map_tracks.png` | the first view eight times, with the units of the arrays of one RepeatMasker kind picked out in each |')
    w('| `map_long.png` | every array by unit length and copies, with the longer units as rings |')
    w('| `map_elements.png` | where arrays lie along the transposable elements that most often hold one |')
    w(f'| `families.md` | the {len(fams)} described families: counts, how alike their units are, what the tracks have there |')
    w('| `claims.txt` | what the names of the families say, counted again from the sequence and the tracks |')
    w('')
    w('The pages themselves are `../index.html` and `../families.html`, with their data in `../data/`. The table behind the map is `WORK/map.arrays.tsv`, written when the page is built: '
      'one row per array with its place, its measures, its unit (a row of `WORK/units.tsv`), its family, its unit\'s place on the first view (`map_x`, `map_y`: arrays with one unit have one place) and its labels. '
      + (f'It and the table of arrays that `tandem.py` wrote are too large for the repository; they are attached to [its release]({repository}/releases) as `{TABLES[1]}` and `{TABLES[0]}`.' if repository else ''))
    w('')
    w('## Make it again')
    w('')
    w('`ARRAYS.tsv` is what `tandem.py` printed for the assembly' + (f' (`{TABLES[0]}` of the repository\'s release, unpacked, is that table)' if repository else '')
      + ', `WORK` any folder with about 10 GB free, and `hs1.fa` the assembly unpacked, with `samtools faidx hs1.fa` run on it. '
      '`hs1.chrom.sizes.txt` is the assembly\'s list of sequence names and lengths.')
    w('')
    w('```bash')
    w('python3 scripts/map/selfcheck.py                         # what the two measures do, each statement tested: under a second')
    w('python3 scripts/map/features.py ARRAYS.tsv WORK          # units and their word counts: 1 min')
    w('python3 scripts/map/neighbours.py WORK                   # each unit\'s 30 nearest, by exact search: 18 min')
    w('python3 scripts/map/links.py WORK                        # how alike each such pair is, base against base: 5 min')
    w('Rscript scripts/map/layout.R WORK                        # the layout and the families: 2 min')
    w('python3 scripts/map/tracks.py WORK --sizes hs1.chrom.sizes.txt     # five UCSC tracks, fetched once: 115 MB')
    w('python3 scripts/map/labels.py WORK --sizes hs1.chrom.sizes.txt     # what the tracks have at each array')
    w('python3 scripts/map/groups.py WORK hs1.fa --names scripts/map/names.tsv     # the families described, arrays drawn')
    w('python3 scripts/map/elements.py WORK --sizes hs1.chrom.sizes.txt   # arrays along transposable elements')
    w('python3 scripts/map/long.py WORK hs1.fa --sizes hs1.chrom.sizes.txt        # repeats with a longer unit')
    w('python3 scripts/map/satellites.py WORK hs1.fa            # the arrays beside two annotations of satellites')
    w('python3 scripts/map/checks.py WORK                       # full searches; units shuffled and read backwards: 14 min')
    w('python3 scripts/map/claims.py WORK --sizes hs1.chrom.sizes.txt > docs/repeat_map/claims.txt')
    w('python3 scripts/map/twice.py WORK OTHER                  # only where there is a second map: which units keep their company')
    w('python3 scripts/map/connections.py WORK                  # what the map joins and the tracks keep apart, counted: 1 min')
    w(f'python3 scripts/map/place_demo.py WORK FETCHED           # new sequence placed on the map: {round(demo["seconds"] / 60) if demo else 8} min, fetches 25 MB')
    w('python3 scripts/map/page.py WORK docs --genomes-meta docs/genomes/meta.json     # the two pages, their data, this file, and the map\'s numbers in the README at the top;')
    w('                                                         # without --genomes-meta, "What we learned" leaves out what the page of more genomes adds')
    w('Rscript scripts/map/figure.R WORK docs/repeat_map hs1.chrom.sizes.txt')
    w('python3 scripts/map/learned_check.py WORK docs --second OTHER     # the numbers of "What we learned" counted again by other code: 15 s')
    w('```')
    w('')
    took = sum(check[key].get('seconds', 0) for key in ('put_back', 'reads') if check and check.get(key)) + sum(q['seconds'] for q in ((check or {}).get('detector') or {}).get('sequences', []))
    w('The page\'s own placing is checked through the page, which takes a browser and about ' + (f'{max(1, round(took / 60))} minutes:' if took else 'a quarter of an hour:'))
    w('')
    w('```bash')
    w('python3 scripts/map/pyodide_files.py docs                           # only if docs/pyodide/ is not there: the five files of Pyodide, its licence and Python\'s (fetches 6.8 MB)')
    w('python3 scripts/map/place_check.py WORK FETCHED docs/check.json     # the units and sequences, and what the command line answers for them: 1 min')
    w('cd docs && python3 -m http.server 8000      # then open http://localhost:8000/#check=check.json and save what it offers as WORK/place_check.json')
    w('rm docs/check.json && python3 scripts/map/page.py WORK docs --genomes-meta docs/genomes/meta.json      # the page and this file then say what was counted')
    w('```')
    w('')
    w('`twice.py` needs a second map of the same genome in a folder of its own (`OTHER`), made by the steps above from another table of arrays; with one map only it is left out, and the page says nothing on that head. '
      'The times are from one run on 10 cores. The scripts need Python 3.10 or later with `numpy`, a C compiler (as `tandem.py` does), and R with `uwot`, `igraph`, `data.table`, `jsonlite` and `ragg`. '
      'Nothing else is fetched, apart from the five tracks from the UCSC API, the three downloads of the demonstration and, once, the archive of Pyodide and the texts of two licences. `place_demo.py` uses `minimap2` for two of its checks if that is installed; laying reads on the whole genome takes about 17 GB of memory. '
      'The pages load nothing from any other site.')
    return '\n'.join(out) + '\n'


# ---------------------------------------------------------------------------------------------- the columns, and writing it all

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work')
    ap.add_argument('site', help='the folder to write the site to')
    ap.add_argument('--title', default='A map of the tandem repeats of a complete human genome')
    ap.add_argument('--notes', help='where to write the write-up, README.md and families.md (default SITE/repeat_map)')
    ap.add_argument('--pages', default=PAGES, help='the address the site is served at, for the write-up and the README to link to (default %(default)s)')
    ap.add_argument('--table', help='where to write the table behind the map, one row per array (default WORK/map.arrays.tsv)')
    ap.add_argument('--repository', default=REPOSITORY, help='the address of the repository the scripts are in, for the pages to link to (default %(default)s)')
    ap.add_argument('--genomes-meta', help='the file the page of more genomes draws from (docs/genomes/meta.json), for what "What we learned" says of them; '
                                           'without it those points are left out')
    ap.add_argument('--readme', default=os.path.join(HERE, '..', '..', 'README.md'),
                    help='the README whose marked numbers and paragraphs are written anew (default: the one at the top of the repository; "" for none)')
    args = ap.parse_args()
    load = lambda name: json.load(open(os.path.join(args.work, name)))       # noqa: E731

    a = dict(np.load(os.path.join(args.work, 'arrays.npz')))
    lab = dict(np.load(os.path.join(args.work, 'labels.npz')))
    strips = dict(np.load(os.path.join(args.work, 'bins.npz')))
    lay = read_layout(args.work)
    seqs = read_units(args.work)
    g, info, checks, claims = load('groups.json'), load('units.layout.json'), load('checks.json'), load('claims.json')
    elements, longer, sat = load('elements.json'), load('long.json'), load('satellites.json')
    demo = load('place_demo.json') if os.path.exists(os.path.join(args.work, 'place_demo.json')) else None
    twice = load('twice.json') if os.path.exists(os.path.join(args.work, 'twice.json')) else None
    check = load('place_check.json') if os.path.exists(os.path.join(args.work, 'place_check.json')) else None      # the page's placing set beside place.py's
    if check and check.get('units_on_the_map') != g['summary']['units']:
        print('place_check.json was counted on another build of the map: left out', file=sys.stderr)
        check = None
    conn = load('connections.json') if os.path.exists(os.path.join(args.work, 'connections.json')) else None      # what connections.py counted
    if conn and conn.get('units') != g['summary']['units']:
        print('connections.json was counted on another build of the map: left out', file=sys.stderr)
        conn = None
    if conn and 'quiet_arrays_longer' not in conn:
        raise SystemExit('connections.json does not hold what this page.py reads. Run connections.py again.')
    detector = detector_files(args.site)
    shown_demo = os.path.join(args.work, 'placed.demo.json')
    demo_share = share_in_arrays(load('placed.demo.json')) if os.path.exists(shown_demo) else None      # how much of the demonstration lies in arrays
    if checks.get('linked') != info['linked']:
        raise SystemExit('checks.json was made with another threshold than the families: run checks.py again')
    count = len(a['start'])
    chroms = [str(c) for c in a['chroms']]

    # ------------------------------------------------------------ arrays in the order of the genome
    rank = {c: i for i, c in enumerate(sorted(chroms, key=natural))}
    chrom_rank = np.array([rank[c] for c in chroms])[a['chrom']]
    order = np.lexsort((a['end'], a['start'], chrom_rank))
    unit = a['unit'][order]
    start = a['start'][order]
    bp = a['bp'][order]
    crank = chrom_rank[order]
    sizes = dict(zip(chroms, (int(v) for v in lab['chrom_size'])))
    centro = {str(c): [int(v) for v in span] for c, span in zip(lab['centromere_chrom'], lab['centromere_span'])}
    chrom_meta = []
    dstart = np.zeros(count, np.uint32)
    bin_first = 0
    for c in sorted(chroms, key=natural):
        mine = np.flatnonzero(crank == rank[c])
        bins = strips['c_' + c].shape[1]
        chrom_meta.append({'name': c, 'size': sizes[c], 'first': int(mine[0]), 'count': int(len(mine)), 'cen': centro[c],
                           'binFirst': bin_first, 'bins': int(bins)})
        bin_first += bins
        dstart[mine] = np.diff(start[mine], prepend=0)
    names = [c['name'] for c in chrom_meta]
    strip_names = [str(v) for v in strips['strips']]
    shaded = np.concatenate([np.concatenate([strips['c_' + c][k] for c in names]) for k in range(len(strip_names))]).astype(np.uint8)

    # ------------------------------------------------------------ places on the first map: one mark for each distinct unit
    x, y = lay['x'], lay['y']
    span = max(x.max() - x.min(), y.max() - y.min())
    x0 = (x.max() + x.min()) / 2 - span / 2
    y0 = (y.max() + y.min()) / 2 - span / 2
    place = lambda v, lo: np.clip(np.round((v - lo) / span * 65535), 0, 65535)       # noqa: E731
    ux, uy = place(x, x0).astype(np.uint16), (65535 - place(y, y0)).astype(np.uint16)
    arrays_of_unit = np.bincount(unit, minlength=len(seqs))
    bases_of_unit = np.bincount(unit, weights=bp, minlength=len(seqs))
    named_units = [{'u': int(u), 'unit': seqs[u] if len(seqs[u]) <= 16 else seqs[u][:13] + '…', 'arrays': int(arrays_of_unit[u]), 'bp': int(bases_of_unit[u])}
                   for u in np.argsort(-arrays_of_unit, kind='stable')[:NAMED_UNITS]]
    g['summary']['named_units'] = named_units

    # what the page needs to place a unit that is typed in, as place.py does: how near each unit's thirtieth neighbour is
    nn = load('units.nn.json')
    far = np.fromfile(os.path.join(args.work, 'units.nn.dist.f32'), np.float32).reshape(nn['units'], nn['columns'])[:, g['summary']['candidates']]
    first_row = np.load(os.path.join(args.work, 'units.words.npy'), mmap_mode='r')[0]
    norm2 = float((first_row * first_row).sum())
    # place.py makes its line from these two, in double precision; the page is given the same two and makes the same line

    fam_unit = lay['family'].astype(np.int64)
    fam = fam_unit[unit]
    more_genomes = json.load(open(args.genomes_meta)) if args.genomes_meta else None
    if more_genomes is None:
        print('no file of the page of more genomes was given (--genomes-meta): "What we learned" leaves out what they add', file=sys.stderr)
    learned = learned_blocks(learned_numbers(g, a, lab, elements, conn, sat, twice, claims, fam_unit[a['unit']], more_genomes), args.repository) if conn and twice else []
    labels = []
    for e in g['families']:
        if not e['label']:
            continue
        mine = np.flatnonzero(fam_unit == e['id'])
        cx, cy = np.average(x[mine]), np.average(y[mine])
        near = mine[np.argmin((x[mine] - cx) ** 2 + (y[mine] - cy) ** 2)]
        labels.append({'name': e['label'], 'x': round(float((x[near] - x0) / span), 5), 'y': round(float(1 - (y[near] - y0) / span), 5),
                       'arrays': e['arrays'], 'id': e['id']})
    # the page puts a name where there is room, in this order: the families that a connection names come first, so that a line and the map use one name
    spoken = {f for c in (conn or {}).get('connections', []) for f in ([part['family'] for part in c['families']] if c['kind'] == 'names' else [c['family']])}
    labels.sort(key=lambda one: one['id'] not in spoken)

    kinds = [str(v) for v in lab['rm_broad_names']]
    covered = lab['rm_any'][order] >= 0.5
    rmk = np.where(covered, lab['rm_broad_of_class'][lab['rm_class'][order]], kinds.index('none'))
    rmn = np.where(covered, lab['rm_name'][order], 0)
    trf_period = lab['trf_period'][order]
    trf = np.where(trf_period == 0, 0, np.where(trf_period == a['period'][order], 2, 1))
    flags = a['sharp'][order].astype(np.uint8) | (trf.astype(np.uint8) << 1)
    lengths = np.array([len(v) for v in seqs], np.int64)
    gc = np.array([round(255 * (v.count('G') + v.count('C')) / len(v)) for v in seqs], np.uint8)
    rel = lab['el_rel'][order]
    eln = np.where(rel > 0, lab['el_name'][order], 0)
    in_one = rel == 1
    elfrom, elto, ellen = (np.where(in_one, lab[key][order], 0) for key in ('el_from', 'el_to', 'el_len'))
    gpart = lab['gene_part'][order]
    gene = np.where(gpart > 0, lab['gene'][order], 0)
    rm_names = [str(v) for v in lab['rm_names']]
    gene_names = [str(v) for v in lab['gene_names']]
    cen_names = [str(v) for v in lab['censat_kinds']]

    # the connections, each group counted again from the columns the page gets
    nothing = ~covered & (lab['censat'][order] == cen_names.index('none')) & (lab['sd'][order] == 0) & (rel == 0) & (gpart != 2)
    shown_conn = connections_meta(conn, {'fam': fam, 'unit': unit, 'gpart': gpart, 'cen': lab['censat'][order], 'rmn': rmn, 'quiet': (nothing & (a['period'][order] >= conn['longer'])).astype(np.int64),
                                         'end': lab['end_dist'][order]}, count) if conn else []

    def kind_for(values):
        return 'u8' if values.max() < 256 else 'u16' if values.max() < 65536 else 'u32'

    def column(values, kind=None):
        kind = kind or kind_for(values)
        return kind, values.astype({'u8': np.uint8, 'u16': np.uint16, 'u32': np.uint32}[kind])

    columns = {
        'ux': ('u16', ux), 'uy': ('u16', uy), 'unit': column(unit, 'u32'), 'ufar': ('f32', far.astype(np.float32)),
        'period': column(a['period'][order], 'u16'),
        'lcop': column(np.round(np.log10(a['copies'][order]) * 10000), 'u16'),
        'bp': column(bp, 'u32'), 'ident': column(np.round(a['identity'][order] * 10), 'u16'),
        'flags': ('u8', flags), 'kinds': column(np.minimum(a['kinds'][order], 65535), 'u16'),
        'dstart': ('u32', dstart), 'fam': column(fam, 'u16'), 'rmk': column(rmk, 'u8'),
        'rmn': column(rmn, 'u16'), 'cen': column(lab['censat'][order], 'u8'),
        'rel': column(rel, 'u8'), 'sd': column(lab['sd'][order], 'u8'), 'gpart': column(gpart, 'u8'),
        'eln': column(eln, 'u16'), 'elfrom': column(elfrom), 'elto': column(elto), 'ellen': column(ellen),
        'gene': column(gene, 'u16'), 'ugc': ('u8', gc), 'bins': ('u8', shaded),
        'useq': ('u8', np.frombuffer(''.join(seqs).encode(), np.uint8)),
        'uoff': column(np.r_[0, np.cumsum(lengths)], 'u32'),
    }
    for name, limit in (('fam', fam.max()), ('rmn', max(rmn.max(), eln.max())), ('gene', gene.max()), ('period', a['period'].max())):
        if limit > 65535:
            raise SystemExit(f'the column {name} holds a value the page has no room for')

    # ------------------------------------------------------------ the data the page fetches
    data = os.path.join(args.site, 'data')
    os.makedirs(data, exist_ok=True)
    for old in os.listdir(data):
        if old.endswith('.bin') or old == 'meta.json':
            os.remove(os.path.join(data, old))
    files = {}
    for name, (_, values) in columns.items():
        packed = gzip.compress(np.ascontiguousarray(values).tobytes(), 9, mtime=0)
        with open(os.path.join(data, name + '.bin'), 'wb') as handle:
            handle.write(packed)
        files[name] = len(packed)
    box = [float(ux.min()) / 65535, float(uy.min()) / 65535, float(ux.max()) / 65535, float(uy.max()) / 65535]
    keep = ('name', 'k', 'class', 'length', 'pieces', 'pieces_with', 'arrays', 'unit', 'profile', 'peak')
    rings = ('chrom', 'start', 'end', 'bp', 'unit', 'copies', 'repeating', 'words_again', 'alike', 'censat', 'rm', 'rm_share', 'genes', 'genes_count',
             'held_by_arrays', 'family', 'first_copy', 'next_copy')
    meta = {
        'n': count, 'nUnits': len(seqs), 'chroms': chrom_meta, 'labels': labels, 'box': [round(v, 5) for v in box], 'namedUnits': named_units,
        'placing': {'linked': g['summary']['linked'], 'candidates': g['summary']['candidates'], 'reverse': REVERSE, 'norm2': norm2,
                    'chance': [{'unit_length': c['unit_length'], 'units': c['units'], 'shuffled_linked': c['shuffled_linked'], 'backwards_linked': c['backwards_linked']}
                               for c in checks['by_chance']],
                    'short': {str(k): v for k, v in (demo or {}).get('short_units', {}).items()}},
        'columns': {name: kind for name, (kind, _) in columns.items()}, 'files': files,
        'rmNames': rm_names, 'geneNames': gene_names,
        'classes': {
            'fam': {'label': 'Family', 'names': g['names']},
            'rmk': {'label': 'RepeatMasker has it as', 'names': kinds},
            'rel': {'label': 'What it is to interspersed elements', 'names': RELATION},
            'sd': {'label': 'Segmental duplications (SEDEF)', 'names': ['in none', 'in one whose other copy is on the same chromosome',
                                                                       'in one whose other copy is on another chromosome', 'in both kinds']},
            'cen': {'label': 'Centromere satellite annotation', 'names': [cen(v) for v in cen_names]},
            'gpart': {'label': 'RefSeq genes', 'names': ['in no gene', 'in a gene, outside its coding sequence', 'overlaps coding sequence']},
            'bounds': {'label': 'Bounds', 'names': ['loose', 'sharp']},
            'trf': {'label': 'Tandem Repeats Finder', 'names': ['no record there', 'a record with another unit length', 'a record with the same unit length']},
        },
        'strips': [STRIP_SAID.get(v, v) for v in strip_names], 'bin': int(strips['bin']), 'binsTotal': bin_first,
        'elements': [dict({key: r[key] for key in keep}, families=r['families'][:1]) for r in elements['elements']],
        'long': [{key: r[key] for key in rings} for r in sorted(longer['arrays'], key=lambda r: -r['bp'])],
        'connections': shown_conn, 'connectionKinds': {key: head for key, (head, _) in KINDS.items()},
    }
    with open(os.path.join(data, 'meta.json'), 'w') as handle:
        json.dump(meta, handle, separators=(',', ':'))
    shown = os.path.join(args.work, 'placed.demo.json')          # what place_demo.py placed, for the page to show on request
    if os.path.exists(shown):
        shutil.copyfile(shown, os.path.join(data, 'placed.demo.json'))

    # ------------------------------------------------------------ the table behind the map
    table = args.table or os.path.join(args.work, 'map.arrays.tsv')
    ends = a['end'][order]
    period, copies, identity, sharp = a['period'][order], a['copies'][order], a['identity'][order], a['sharp'][order]
    said_rm = [v or 'none' for v in rm_names]
    censat, sd = lab['censat'][order], lab['sd'][order]
    mx, my = ux[unit] / 65535, uy[unit] / 65535            # an array stands where its unit does
    with open(table, 'w') as handle:
        handle.write('name\tstart\tend\tbp\tperiod\tcopies\tidentity\tbounds\tunit\tfamily\tfamily_name\tmap_x\tmap_y\t'
                     'repeatmasker\trepeatmasker_kind\tcensat\ttrf_period\telement_relation\telement\telement_from\telement_to\telement_length\t'
                     'segmental_duplication\tgene\tgene_part\n')
        for i in range(count):
            handle.write(f'{names[crank[i]]}\t{start[i]}\t{ends[i]}\t{bp[i]}\t{period[i]}\t{copies[i]:.1f}\t{identity[i]:.1f}\t'
                         f'{"sharp" if sharp[i] else "loose"}\t{unit[i]}\t{fam[i]}\t{g["names"][fam[i]]}\t{mx[i]:.5f}\t{my[i]:.5f}\t'
                         f'{said_rm[rmn[i]]}\t{kinds[rmk[i]]}\t{cen_names[censat[i]]}\t{trf_period[i]}\t{rel[i]}\t{said_rm[eln[i]] if rel[i] else "none"}\t'
                         f'{elfrom[i]}\t{elto[i]}\t{ellen[i]}\t{sd[i]}\t{gene_names[gene[i]] or "none"}\t{gpart[i]}\n')
    with open(os.path.join(args.work, 'map.labels.tsv'), 'w') as handle:       # what the first map names: families, and the units with most arrays
        handle.write('kind\tlabel\tmap_x\tmap_y\tarrays\n')
        for one in labels:
            handle.write(f'family\t{one["name"]}\t{one["x"]}\t{one["y"]}\t{one["arrays"]}\n')
        for one in named_units:
            handle.write(f'unit\t{one["unit"]}\t{ux[one["u"]] / 65535:.5f}\t{uy[one["u"]] / 65535:.5f}\t{one["arrays"]}\n')

    # ------------------------------------------------------------ the two pages
    genome_bp = int(lab['chrom_size'].sum())
    s = g['summary']
    detector_said = f'<a href="{esc(args.repository)}/blob/main/scripts/tandem.py"><code>tandem.py</code></a>' if args.repository else '<code>tandem.py</code>'
    lede = ('A tandem repeat is a unit of DNA that comes twice or more in a row: two Alu elements side by side are one. '
            f'The detector {detector_said} found {count:,} such arrays in the complete human genome T2T-CHM13v2.0: {mb(s["bp"])} Mb, {pct(s["bp"] / genome_bp, 1)} of it. '
            'Each distinct unit is one mark, near the units whose bases mostly match its own; the chromosomes below show its arrays. '
            f'The same map shows where <a href="{GENOMES[0]}">8 more haplotypes of 4 people</a> differ.')
    laid = time.localtime(os.path.getmtime(os.path.join(args.work, 'units.layout.tsv')))        # when the map was laid out: the day layout.R wrote its file
    made = f'{MONTHS[laid.tm_mon - 1]} {laid.tm_year}'
    # who made the map and when, and where its table is: the owner of the repository, as its address names them
    imprint = ((f'<span><a href="{esc(args.repository)}">{esc(args.repository.rstrip("/").split("/")[-2])}</a>, {made}</span>'
                f'<a href="{esc(args.repository)}/releases">Download the arrays</a>') if args.repository else f'<span>{made}</span>')
    body = '\n'.join(([connections_section(conn, shown_conn)] if conn else []) + [shows(g, claims, longer, sat), elements_section(elements), long_section(longer),
                      satellites_section(sat), place_section(demo, g['summary'], sat, check, detector, files['ufar'] + os.path.getsize(os.path.join(HERE, 'placing.js')), demo_share),
                      known_section(os.path.join(HERE, 'known.tsv')),
                      limits_section(g, checks, longer, sat, info, twice), made_section(g, args.repository)])
    page = open(os.path.join(HERE, 'page.html')).read()
    nav = f'<a class="also" href="{GENOMES[0]}">{GENOMES[1]}</a>' + ''.join(f'<a href="{href}">{said}</a>' for href, said in (
        ('#learned', 'Findings'), ('#how', 'How it is made'), ('#connections', 'Connections'), ('#built', 'Array view'),
        ('#elements', 'In elements'), ('#long', 'Longer units'), ('#satellites', 'Satellites'), ('#finder', 'Beside Tandem Repeats Finder'),
        ('#place', 'Place a sequence'), ('#known', 'Already known'), ('#limits', 'Limits'), ('families.html', 'Families')))
    drawn = next(e for e in g['families'] if e['name'].startswith('AACCCT'))['examples'][0]       # a real array for the drawings: one of the unit of the chromosome ends
    pair = example_pair(args.work, seqs, g['summary']['linked'])
    for key, value in (('__TITLE__', esc(args.title)), ('__LEDE__', lede), ('__N__', f'{count:,}'), ('__BODY__', body), ('__NAV__', nav), ('__IMPRINT__', imprint), ('__LEARNED__', learned_html(learned) if learned else ''), ('__HOW__', how_section(g, drawn, pair)),
                       ('__FAMILIES__', n(g['summary']['families'])), ('__LIMIT__', str(SEARCHED_UP_TO)), ('__SLOW__', str(SEARCH_SLOW_FROM)), ('__SHUFFLED__', str(SHUFFLED_UP_TO))):
        page = page.replace(key, value)
    with open(os.path.join(args.site, 'index.html'), 'w') as handle:
        handle.write(page)
    with open(os.path.join(args.site, 'families.html'), 'w') as handle:
        handle.write(families_page(g, claims, args.title))
    shutil.copyfile(os.path.join(HERE, 'map.css'), os.path.join(args.site, 'map.css'))
    shutil.copyfile(os.path.join(HERE, 'placing.js'), os.path.join(args.site, 'placing.js'))               # the worker that places a unit in the page
    shutil.copyfile(os.path.join(HERE, '..', 'tandem.py'), os.path.join(args.site, 'tandem.py'))        # the detector itself, for the page to run
    with open(os.path.join(args.site, '.nojekyll'), 'w') as handle:
        handle.write('')
    notes_dir = args.notes or os.path.join(args.site, 'repeat_map')
    os.makedirs(notes_dir, exist_ok=True)
    with open(os.path.join(notes_dir, 'families.md'), 'w') as handle:
        handle.write(families_table(g))
    with open(os.path.join(notes_dir, 'README.md'), 'w') as handle:
        handle.write(notes(g, claims, elements, longer, sat, checks, demo, args.pages, args.repository, twice, check, detector, demo_share, conn, shown_conn, how_steps(g, drawn), learned))
    with open(os.path.join(notes_dir, 'map_made.svg'), 'w') as handle:
        handle.write(how_picture(g, drawn, pair))
    if args.readme and os.path.exists(args.readme):
        s['genome_bp'] = genome_bp
        values = front_door(g, longer, sat, demo, twice, check, detector, demo_share)
        values['learned'] = learned_md(learned, args.pages) if learned else ''
        written = front(args.readme, values)
        print(f'{os.path.relpath(args.readme)}: {len(written)} marked numbers and paragraphs written' if written else f'{os.path.relpath(args.readme)} marks nothing for page.py to write', file=sys.stderr)

    total = 0
    for folder, _, found in os.walk(args.site):
        if os.path.abspath(folder).startswith(os.path.abspath(notes_dir)) or '.git' in folder:
            continue
        for name in sorted(found):
            size = os.path.getsize(os.path.join(folder, name))
            total += size
            if size > 50e6:
                raise SystemExit(f'{name} is {size / 1e6:.0f} MB: over what GitHub takes without a warning')
    print(f'{args.site}: index.html {os.path.getsize(os.path.join(args.site, "index.html")) / 1e3:.0f} kB, '
          f'families.html {os.path.getsize(os.path.join(args.site, "families.html")) / 1e3:.0f} kB, data {sum(files.values()) / 1e6:.1f} MB in {len(files)} columns '
          f'(the largest {max(files.values()) / 1e6:.1f} MB), meta.json {os.path.getsize(os.path.join(data, "meta.json")) / 1e3:.0f} kB; '
          f'the page first fetches {sum(v for k, v in files.items() if k not in ("useq", "uoff", "ufar")) / 1e6:.1f} MB; the site is {total / 1e6:.1f} MB in all', file=sys.stderr)


if __name__ == '__main__':
    main()
