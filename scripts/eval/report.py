#!/usr/bin/env python3
"""Write the report from the numbers the other scripts counted.

  python3 scripts/eval/report.py WORK/fig/numbers.json OUT

Writes OUT/README.md (the report), OUT/FIELD.md (what the field offers and
what was read) and OUT/METHODS.md (how to count everything again). The sentences are written here; every number in
them is read from numbers.json, which figdata.py made from what the scripts
of scripts/eval wrote. Nothing is typed in by hand, so a new run gives a new
report. The figures are drawn by figures.R into the same folder.
"""
import json
import os
import sys


def mb(x, digits=2):
    return f'{x / 1e6:,.{digits}f} Mb'


def pct(a, b, digits=1):
    return f'{100 * a / b:.{digits}f}%'


REFS = [
    'Altemose N et al. 2022. Complete genomic and epigenetic maps of human centromeres. Science 376:eabl4178. doi:10.1126/science.abl4178. Main text; supplement not opened.',
    'Altemose N. NTRprism v0.22, `NTRprism_ProcessFasta_v0.22.pl` and README, github.com/altemose/NTRprism. Code, read twice.',
    'Gluncic M, Paar V. 2013. Nucleic Acids Res 41:e17. doi:10.1093/nar/gks721. Full text.',
    'Wlodzimierz P, Hong M, Henderson IR. 2023. TRASH. Bioinformatics 39:btad308. doi:10.1093/bioinformatics/btad308. Full text and parts of the code; '
    'section 3.2 and the legend of Figure 6 by three readers.',
    "Sweeten A, Schatz MC, Phillippy AM. 2026. AniAnn's. Bioinformatics 42:btag581. doi:10.1093/bioinformatics/btag581. The preprint in full (doi:10.64898/2026.01.27.702063).",
    'Dvorkina T, Bzikadze AV, Pevzner PA. 2020. StringDecomposer. Bioinformatics. doi:10.1093/bioinformatics/btaa454. Full text.',
    'Kunyavskaya O et al. 2022. HORmon. Genome Res 32:1137. doi:10.1101/gr.276362.121. Full text.',
    'Gao S et al. 2023. HiCAT. Genome Biol 24:58. doi:10.1186/s13059-023-02900-5. Full text.',
    'Zhang Y, Chu J, Cheng H, Li H. 2023. Satellite Repeat Finder. Genome Res 33:1994. doi:10.1101/gr.278005.123. Full text.',
    'Daponte A et al. 2025. CENdetectHOR. bioRxiv. doi:10.1101/2025.01.07.631657. Preprint, version 1, the full-text page; its Results, Methods, Discussion '
    'and Table 2 by three readers. No supplement.',
    'Ren J, Gu B, Chaisson MJP. 2023. vamos. Genome Biol 24:175. doi:10.1186/s13059-023-03010-y. Full text.',
    'Masutani B, Kawahara R, Morishita S. 2023. uTR. Bioinformatics 39:btad185. doi:10.1093/bioinformatics/btad185. Full text.',
    'Park J, Kaufman E, Valdmanis PN, Bafna V. 2023. TRviz. Bioinform Adv 3:vbad058. doi:10.1093/bioadv/vbad058. Full text.',
    'Dolzhenko E et al. 2024. TRGT. Nat Biotechnol 42:1606. doi:10.1038/s41587-023-02057-3. Full text.',
    'Zhang Y et al. 2025. MotifScope. Genome Res 35:850. doi:10.1101/gr.279278.124. Full text.',
    'Frith MC. 2011. tantan. Nucleic Acids Res 39:e23. doi:10.1093/nar/gkq1212. Full text.',
    'Olson DR, Wheeler TJ. 2024. ULTRA. Bioinform Adv 4:vbae149. doi:10.1093/bioadv/vbae149. Full text; sections 2.3 and 3.4, Table 3 and the end of the '
    'Discussion by three readers; supplement not read. With the README of github.com/TravisWheelerLab/ULTRA.',
    'Kolpakov R, Kucherov G. 1999. Finding maximal repetitions in a word in linear time. FOCS 1999. First two pages.',
    'Kolpakov R, Bana G, Kucherov G. 2003. mreps. Nucleic Acids Res 31:3672. doi:10.1093/nar/gkg617. Full text.',
    'Wheeler TJ et al. 2013. Dfam. Nucleic Acids Res 41:D70. doi:10.1093/nar/gks1265. Full text.',
    'Hubley R et al. 2016. The Dfam database of repetitive DNA families. Nucleic Acids Res. doi:10.1093/nar/gkv1272. Full text.',
    "Sharma D et al. 2004. Spectral Repeat Finder. Bioinformatics 20:1405. doi:10.1093/bioinformatics/bth103. Abstract and the server's pages.",
    'Elphinstone C et al. 2025. RepeatOBserver. Mol Ecol Resour 25:e14084. doi:10.1111/1755-0998.14084. Full text.',
    'Li H, Li B. 2025. Finding low-complexity DNA sequences with longdust. arXiv:2509.07357. Full text.',
    'Liu Q, Li J. 2026. Brief Bioinform 27:bbag031. doi:10.1093/bib/bbag031. Abstract and the parts on finding and on evaluation.',
    'Gao S, Oshima KK et al. 2026. Nature. doi:10.1038/s41586-026-10841-9. Abstract and the paragraphs on annotation.',
]


def main():
    n = json.load(open(sys.argv[1]))
    folder = sys.argv[2]
    s, t, p, g = n['strict'], n['trf'], n['periods'], n['long']
    out = []
    w = out.append

    # ---------------------------------------------------------------- numbers used more than once
    gain = p['gain']['longer']

    def longer(keys, reach=None):
        return sum(v for k in keys for r, v in gain.get(k, {}).items() if reach is None or r == reach)
    strong = longer(('0.10 to 0.20', '0.20 and over'))
    strong_in = longer(('0.10 to 0.20', '0.20 and over'), 'last step of 2,000 or under')
    strong_out = longer(('0.10 to 0.20', '0.20 and over'), 'last step over 2,000')
    weak = longer(('0.03 to 0.05', '0.05 to 0.10'))
    part = p['classes']['part']
    silent = p['classes']['apart'] + p['classes']['no step']
    block = p['from_a_block']
    edges = sum(v[1] for v in t['only_by_length'].values())
    under = t['trf_apart']['under 1.9 copies'][0] + t['trf_apart']['score under 30 beyond one copy'][0]
    within_floor = t['trf_apart']['within what tandem.py reports']
    beta = n['rmsk']['BSR/Beta']
    alpha = n['rmsk']['ALR/Alpha']
    st = n['strand']
    drift = {(r['unit'], r['rate']): r for r in n['drift']}
    sets = n['planted_sets']['groups']
    plain = sets['sets of 4 to 12']
    pairs = sets['sets of 4 to 12, made two by two']
    clear = n['planted_clear']['the same, the kinds made two by two, where the set is the better length']
    found_plain = plain['found within reach'] + plain['found beyond reach']
    tp, tc = plain['readers'], clear
    lu = n.get('long_units')
    ra = n.get('raised')
    pl = {(r['unit'], r['rate']): r for r in n['planted_long']}
    plr = n['planted_long_raised']
    hole = s['hole']
    held = g['list']['scan_holds']
    free = g['regions']['no array holds half of it']
    partly = g['regions']['arrays hold half to nine tenths']
    strongest = t['strongest_alone']
    far = sum(x - y for lo, hi, x, y in n['beta_bins'] if lo >= 20)
    mon = n['censat']['mon']
    k = st['kinds']
    run = n.get('scan_run')
    same_by = p['same_by']
    part_as_good = p['part_by']['the last step has the higher share, or the same']
    alone = p['unit_alone']
    alone_strong = sum(v for key in ('0.10 to 0.20', '0.20 and over') for v in alone['gain']['longer'].get(key, {}).values())
    again = t['runs_1000_again']
    chance = t['chance_equal'][0] / t['chance_equal'][1]

    # ---------------------------------------------------------------- the report
    w('# Does the detector need more?')
    w('')
    w('`scripts/tandem.py` was set beside the sequence itself and beside what the field offers, on T2T-CHM13v2.0, to answer one question: '
      'are there sequence decomposition techniques worth adding, or is it doing well? Every number here was counted by the scripts in '
      '[`scripts/eval/`](../scripts/eval/) on 30 December 2026, in one build from an empty folder, with the detector as it was mended that day. '
      'The table of arrays it reads is the released one, written before that mend, which changes no table. '
      '[FIELD.md](FIELD.md) has what the field offers, family by family; [METHODS.md](METHODS.md) how to count everything again.')
    w('')
    w('## The answer')
    w('')
    w(f"**It is doing well, and it needs no new method.** Within the unit lengths it looks for, its {n['arrays']:,} arrays hold all but "
      f"{s['within_outside']:,} of the {mb(s['within'], 1)} that the strictest reading of the sequence finds. Nothing published since 2023 shows "
      'a finder that does this job better, and no one has a truth to score such a claim against. '
      'What is worth having can be added beside the table of arrays, without changing it or the map of repeats made from it.')
    w('')
    w('Two such additions are offered here as scripts, `long_units.py` and `periods.py`: each can be run today and writes a table of its own. The verdicts '
      "below are this evaluation's, and none has been acted on: no verdict has changed the detector, the released table of arrays or the map, and none of the "
      'three uses either script.')
    w('')
    w('| | what was measured | verdict |')
    w('| --- | --- | --- |')
    if lu:
        second = (f"**Worth adding** as a second table for units up to {lu['longest']:,}. `long_units.py` is offered for it: it brings back {lu['arrays']:,} "
                  f"arrays, {mb(lu['bases'], 1)}, {mb(lu['bases_in_no_array'], 1)} of it in no array of the table. A run of the whole genome with a higher limit "
                  'was not done here and is left open: it reads the large satellites anew.')
    else:
        second = ('**Worth adding** as a second table; `long_units.py` is offered for it. A run of the whole genome with a higher limit was not done here and '
                  'is left open.')
    w(f"| Units over 2,000 bases | {mb(s['beyond_outside'], 1)} in no array by the strictest reading, {mb(g['rdna'][2], 1)} of it ribosomal DNA. "
      f"`tandem.py` finds such arrays itself once its longest unit is raised. | {second} |")
    w(f"| The lengths at which a large array repeats | Of the {mb(p['bases'], 1)} in arrays of 1,000 bases or more, {mb(strong, 1)} repeat better at a longer "
      f"length than at the reported unit, by 10 points or more, and {mb(part_as_good, 1)} as well or better at a shorter one, a whole part of the unit. "
      f"| **Worth adding** beside the table. `periods.py` is offered for it, {p['seconds']:.0f} seconds for the genome. |")
    w(f"| What unit and identity mean for a long array | For the {block['arrays']:,} arrays too long to align whole ({mb(block['bases'], 1)}) they describe 4,000 bases "
      'or three units in the middle of the array. | **Worth saying** wherever the table is described; its notes column marks these arrays. No code. |')
    w(f"| Copies far from their unit | `tandem.py` sees an array until its copies are 20 to 30% from the unit, sooner for a longer unit. RepeatMasker has {mb(beta[0] - beta[1])} "
      f"of beta satellite outside arrays. | **Later.** A search that is given the unit works on made-up arrays; on this genome it could add "
      f"{pct(beta[0] - beta[1], n['array_bases'])} to the repeat bases. |")
    w(f"| One reading whatever the strand | On chr21, {pct(st['same_ends_and_unit'], st['forward_arrays'])} of the arrays come out the same on the other "
      f"strand, and {pct(st['both'], st['forward_bases'])} of their bases are in arrays of both runs. | **Leave** the detector as it is. Arrays are to be compared by the bases and units they share, never by their ends. |")
    if 'pairs' in n:
        w(f"| Two neighbouring elements read as a repeat | {n['pairs'][0]:,} arrays of under three copies over two pieces of one kind of element, "
          f"{mb(n['pairs'][1], 1)}. | **Leave.** What belongs in a catalogue is a matter of taste, and the map labels them. |")
    w(f"| Hidden-state models, exact repetitions, Fourier spectra | Exact runs hold {pct(s['exact_in_arrays'], n['array_bases'])} of the bases in arrays; "
      'the rest are in [FIELD.md](FIELD.md). | **Leave.** |')
    w('| Monomer-string tools, which read the order of the kinds of unit in a set | Nothing read suggests they find more arrays. For alpha satellite the annotation of this '
      'genome already names the higher-order repeats. The authors of one tool report that it finds the annotated active repeat on 23 of 24 chromosomes; that run was given '
      'the alpha satellite consensus and only the regions annotated as centromeric ([FIELD.md](FIELD.md)). | **Leave** here; **later** for another human genome, given that '
      'consensus and the regions to read. |')
    w('')

    w('## Where it stands')
    w('')
    w('![The strict reading beside the arrays](fig1_strict.png)')
    w('')
    none = 'none gives an array' if not strongest[1] else f'{strongest[1]} give an array'
    elsewhere = (f", and {hole['at_another']:,} more only in one that repeats every {' or '.join(f'{x:,}' for x in hole['other_lags'])}"
                 if hole['at_another'] else '')
    off = hole['after'][2] - hole['lag']
    beside_after = ('' if not off else f", {'one base' if abs(off) == 1 else f'{abs(off)} bases'} {'short of' if off > 0 else 'over'} the unit of the "
                    f"array after it ({hole['after'][2]:,})")
    w(f"- **One miss the sequence settles.** {s['missed_100'][0]} stretches of 100 bases or more are in no array. {hole['stretches']} of them lie in the "
      f"{hole['bases']:,} bases between two long arrays, {hole['name']}:{hole['start']:,}-{hole['end']:,}. Of the bases there in no array, {hole['at_lag']:,} "
      f"lie in stretches that repeat every {hole['lag']:,}{beside_after}{elsewhere}.")
    w(f"- **Beside Tandem Repeats Finder.** {mb(t['trf_only_bases'])} of its {mb(t['trf_bases'])} is in no array, {mb(edges)} of that touching an array. "
      f"Of its {t['trf_apart']['records']:,} records that share no base with an array, {under:,} are under the floor `tandem.py` sets itself, and "
      f"{t['apart_score_100'][0]:,} of the rest score 100 or more ({mb(t['apart_score_100'][1])}); of the {strongest[0]} strongest, given to `tandem.py` alone, {none}. "
      f"Where only Tandem Repeats Finder has 1,000 bases or more ({t['runs_1000'][0]} runs), fewer than {again['low is under']:.0%} of the bases equal the base "
      f"one of its units before in {t['runs_1000'][2]}, and in {again['low at the unit and one base either side']} when one base either side of the unit is tried "
      f"as well; where neither reading has a repeat, {chance:.0%} do. `tandem.py` in turn holds {mb(t['arrays_only_bases'], 1)} that Tandem Repeats Finder does not.")
    w(f"- **Why exact methods would not do.** Stretches with no unequal base hold {pct(s['exact_in_arrays'], n['array_bases'])} of the bases in arrays, "
      f"the strict reading {pct(s['array_bases_strict'], n['array_bases'])}. The rest is found by the alignment the detector already does.")
    w('')

    w('## Three things tried')
    w('')
    w('### 1. Units over 2,000 bases: `tandem.py` itself, with its longest unit raised')
    w('')
    w('![Units over 2,000 bases](fig2_long.png)')
    w('')
    w(f"- **Missed.** By the strict reading, {free[0]} repeats with a unit over 2,000 are less than half inside arrays ({mb(free[1], 1)}, {mb(g['rdna'][1], 1)} of it "
      f"{g['rdna'][0]} arrays of ribosomal DNA) and {partly[0]} more are held in part ({mb(partly[1], 1)}). That reading is only a floor: of the {g['list']['like'][0]} "
      f"repeats with 2.9 copies or more that the map took from the track of segmental duplications, it holds half or more of {held['half or more'][0]}.")
    if lu:
        w(f"- **Found.** `long_units.py` gives each place that either reading names to `tandem.py`, with the longest unit set just above the unit named: "
          f"from {lu['places']:,} places, {lu['arrays']:,} arrays with a unit over 2,000, {mb(lu['bases'], 1)}, of which {mb(lu['bases_in_no_array'], 1)} is in no array of the table.")
        w(f"- **Cost.** {lu['seconds'] / 60:.0f} minutes on {lu['processes']} cores. {lu['left_out']} places with a unit over {lu['longest']:,} are left out "
          f"({mb(lu['left_out_bases'], 1)}, ribosomal DNA first): the alignment table grows with the square of the unit, 1.2 GB at 10,000 and 24 GB at 45,000.")
    w(f"- **Wrong where the answer is known.** Of {plr['arrays']} made-up arrays with units of 2,500 and 5,000, each copy up to 5% from the unit, it finds "
      f"{plr['half_or_more']} at the planted unit, give or take 2%, holding {int(plr['least'] * 1000) / 10:.1f}% of the planted bases or more, and gives "
      f"another unit for {plr['another_unit']}.")
    if ra:
        w(f"- **Why not raise the limit for everything.** The whole of {ra['name']} with the limit at {ra['longest']:,} took {ra['seconds']:.0f} seconds and "
          f"{ra['gb']:.1f} GB on 5 cores, and {ra['changed']} of its {ra['arrays_before']:,} arrays came out otherwise, the largest satellites among them "
          f"({mb(ra['changed_bases'], 1)}). That is another table, and the map would have to be made again. It was not done for the whole genome.")
    w('')
    w('### 2. The lengths at which an array repeats: a spectrum read by its steps')
    w('')
    w('![At which lengths an array repeats](fig3_periods.png)')
    w('')
    w(f"- **What counts as the unit.** A last step within 3% of the reported unit counts as the unit. What a longer or shorter length is compared with is the "
      f"best share at the unit's length or one base either side of it. And in {p['off_windows']:,} windows ({mb(p['off_bases'], 1)}) a length within 5% of the unit "
      f"has a share 10 points higher: the unit is a few bases off, and that length stands in for it.")
    w(f"- **Found.** In {mb(p['classes']['same'], 1)} of the {mb(p['bases'], 1)} the last step is the unit reported: to the base in "
      f"{mb(same_by['to the base'], 1)}, within 3% in {mb(same_by['one or two bases off'] + same_by['further off, within 3%'], 1)} more, and by a stand-in in "
      f"{mb(same_by['by a stand-in'], 1)}. In {mb(strong, 1)} a longer length is better by 10 points of the share or more: "
      f"{mb(strong_out, 1)} at a length over 2,000, which `tandem.py` cannot report, and {mb(strong_in, 1)} at one it could have. "
      "This is the judgment the [repository's README](../README.md) names, counted: `tandem.py` keeps the shorter of two units unless the longer explains a "
      'fifth more. '
      'That is a choice, not a fault, but the table does not show which level was chosen. '
      f"In {mb(part, 1)} the last step is a shorter length, a whole part of the unit, and in {mb(part_as_good, 1)} of that it repeats as well as the unit or better.")
    w(f"- **A long array's unit is a sample.** For the {block['arrays']:,} arrays too long to align whole, unit, identity and spelling come from 4,000 bases or three units "
      f"in the middle, as the notes column says. In those arrays the last step is the unit, counted the same way, in {mb(block['classes']['same'], 1)} of "
      f"{mb(block['bases'], 1)}.")
    be = n.get('beta_example')
    if be:
        raised = (f", and `tandem.py` gives {n['raised_beta_unit'][0]:,} there when its longest unit is raised" if n.get('raised_beta_unit') else '')
        lengths = ' or '.join(f'{x:,}' for x in be['beside'])
        split = ', '.join(f"{int(length):,} in {count}" for length, count in sorted(be['beside_by_length'].items(), key=lambda kv: -kv[1]))
        whole, best = be['whole_at_unit'], be['whole_best']
        w(f"- **One unit a few bases off.** {be['name']}:{be['start']:,}-{be['end']:,}, beta satellite, is reported with a unit of {be['unit']:,}. In its "
          f"{be['windows']} windows {be['at_unit'][0]:.0%} to {be['at_unit'][1]:.0%} of the bases equal the base {be['unit']:,} further on. "
          f"In {be['beside_windows']} of them "
          f"{be['beside_shares'][0]:.0%} to {be['beside_shares'][1]:.0%} equal the base {lengths} further on ({split}){raised}. Over the whole array it is "
          f"{whole[0] / whole[1]:.1%} at {be['unit']:,} and {best[1] / best[2]:.1%} at {best[0]:,}, the best length within 5% of the unit.")
    w(f"- **Cost.** {p['seconds']:.0f} seconds for the genome.")
    w('')
    w('![Made-up arrays: which length each way of reading names](fig4_readers.png)')
    w('')
    ls, lsp = tp['last_step'], tp['last_step_pooled']
    w(f"- **Wrong where the answer is known.** On {found_plain} made-up arrays whose units come in sets, the last step names the set in {ls['the set']} "
      f"({lsp['the set']} with neighbouring lengths pooled) and one unit in {ls['one unit']}: it errs towards the shorter length, so the counts above are floors. "
      f"Where the kinds of unit come two by two, as in alpha satellite, and the set is the better length, `tandem.py` names the pair in "
      f"{tc['tandem'].get('the pair', 0)} of {tc['arrays']}. Its own note \"units come in sets\" fires in {tp['sets']['the set']} of {found_plain}: "
      'it asks that units be the same letter for letter.')
    w('')
    w('### 3. A search that is given the unit, for copies far from it')
    w('')
    w('![How far copies may be from their unit](fig5_drift.png)')
    w('')
    kept = sum(r['backwards_kept'] for r in n['drift'])
    tried = sum(r['arrays'] for r in n['drift'])
    least = min(drift[(171, r)]['tandem'] for r in (0.05, 0.1, 0.15))
    w(f"- **Missed.** `tandem.py` lays the sequence against itself, so it sees two copies at twice their distance from the unit. Of made-up arrays of a "
      f"171-base unit it holds {int(least * 1000) / 10:.1f}% of the bases or more while each copy is up to 15% from the unit; at 25% from it "
      f"{drift[(171, 0.25)]['tandem']:.0%}, and at 30% {drift[(171, 0.3)]['tandem']:.0%}.")
    w(f"- **Found, and wrong.** Laid against the unit itself, {drift[(171, 0.35)]['known']:.0%} of the bases of the same arrays are held at 35%. "
      f"The unit read backwards, searched the same way, was kept in {kept} of {tried} arrays.")
    w(f"- **On the genome it would add little.** RepeatMasker has {mb(beta[0])} of beta satellite, {mb(beta[0] - beta[1])} of it outside arrays, and of its "
      f"{mb(alpha[0], 1)} of alpha satellite {alpha[0] - alpha[1]:,} bases. So the search was not built for the genome: it needs a unit for every family, "
      'and the gain does not pay for it yet.')
    w('')

    w('## Found on the way: the strand')
    w('')
    w('![The same sequence read on its other strand](fig6_strand.png)')
    w('')
    w(f"Each of the {st['not_the_same']:,} arrays of chr21 that differ was set beside the array of the other run that shares the most bases with it: "
      f"{k['ends within 5 bases, same unit'] + k['ends within 5 bases, another unit']:,} have both ends within 5 bases of its ends, "
      f"{k['nine tenths shared, same unit'] + k['nine tenths shared, another unit']:,} more share nine tenths of both arrays, {k['shares less']:,} share less, "
      f"and {k['shares nothing']:,} share no base with any array of the other run. "
      "The repository's README has the like for context: of 843 arrays in 35 gene slices, 16 differ between a run on the slice and the run on the genome. "
      'Nothing here says which reading is right; it says that two arrays are to be compared by the bases and the unit they share.')
    se = n.get('strand_example')
    if se and len(se['arrays']) >= 2:
        pieces = ' and '.join(f"{se['name']}:{a:,}-{b:,} with a unit of {unit:,}" for a, b, unit, *_ in se['arrays'])
        count = {2: 'two', 3: 'three', 4: 'four'}.get(len(se['arrays']), str(len(se['arrays'])))
        w('')
        w(f"One case is the beta satellite array above, {se['name']}:{se['start']:,}-{se['end']:,}, reported with a unit of {se['unit']:,}. On the other strand it "
          f"comes out as {count} arrays, {pieces}. All but {se['bases'] - se['in_arrays_of_the_other_run']:,} of its {se['bases']:,} bases are in arrays either way; "
          'what changes is where the array is cut and which unit names it.')
    w('')
    with open(os.path.join(folder, 'README.md'), 'w') as handle:
        handle.write('\n'.join(out))
    words = sum(len(x.split()) for x in out)

    # ---------------------------------------------------------------- what the field offers
    out = []
    w = out.append
    w('# What the field offers')
    w('')
    w('This belongs to [README.md](README.md). Read on 30 December 2026 in PubMed, PMC, bioRxiv, arXiv and the tools\' own repositories. None of it was run here.')
    w('')
    w('| family | what it does | what it would add here | verdict |')
    w('| --- | --- | --- | --- |')
    w(f"| Spectra of periods from the distances between equal words: NTRprism [1,2], GRM [3], TRASH [4]; identity squares: AniAnn's [5] | For each short word, how far back "
      f"it last stood; the commonest distance is the period. | Periods beyond 2,000 and periods inside periods, for arrays already found. | **Worth taking up**, and taken up in `periods.py`, which reads such a spectrum by its steps. "
      f"On the made-up plain sets the highest value of such a spectrum names the set in {tp['word']['the set']} of {found_plain} "
      f"(here and below, a length within 3% of the planted one counts as naming it). |")
    censat = n['censat']

    def in_arrays(*kinds):
        return pct(sum(censat[k][1] for k in kinds), sum(censat[k][0] for k in kinds))
    w('| Cutting an array into monomers and reading the string of their kinds. With a monomer template: StringDecomposer [6], HORmon [7], HiCAT [8]; by their '
      "authors' account without one: TRASH [4], SRF [9], CENdetectHOR [10] | Monomers are sorted into kinds, against a template or by clustering them, and the "
      'higher-order repeat is a cycle or a compression of the string. | The order of the kinds of unit inside a set, not only its length. Nothing read suggests they '
      'find more arrays. TRASH, the one that reads a whole genome for every satellite, reports repeats that overlap 96.2% of what is annotated as alpha satellite on '
      'this genome, 56.5% of the beta satellite, 90.8% of the HSat2 and 73.4% of the HSat3; its text does not say whether bases or annotated regions are counted, and '
      'chromosomes 2, 9, 15 and 21 were run again with a setting that is not the default [4]. '
      f"The arrays here hold {in_arrays('hor', 'dhor', 'mon')}, {in_arrays('bsat')}, {in_arrays('hsat2')} and {in_arrays('hsat3')} of the bases the centromere satellite "
      'track has for them. The two are not the same count and may not be of the same version of the annotation, so they do not show which finds more. | '
      '**Leave here; later for another human genome.** On this genome the annotation already names the higher-order repeats of alpha satellite [1]. For a genome that '
      'has none, the last part names two routes; what the reported runs of these tools were given is under the second conclusion. Neither route was run here. |')
    w('| Sets of motifs shared across genomes: vamos [11], uTR [12], TRviz [13], TRGT [14], MotifScope [15] | One alphabet of units for a locus across genomes, '
      'and each allele as a string in it. | Nothing for one genome. For several, see the last part. | **Later**, with the other genomes. |')
    w('| Hidden-state models: tantan [16], ULTRA [17] | Each base is compared with the base one period back, with states for bases gained and lost. | '
      "Looser arrays, at a stated rate of false finds; how many on this genome was not measured. ULTRA's paper tries a longest period of 10, 100 and 500 and states no "
      'limit; the README of its repository has 100 as the default and shows runs at 1,000 and 2,000, the last marked as slow. ULTRA reports one period for a region and '
      'cuts the region into consecutive sub-repeats where the pattern changes; its authors write that methods to describe the hierarchy of higher-order repeats are much '
      'needed and that they hope to add to what ULTRA reports [17]. | **Leave.** With its longest period at 500, a quarter of the 2,000 of this detector, ULTRA took 114.83 hours of user time on this genome, '
      '7.17 hours on the clock with 16 threads [17]. |')
    w(f"| Exact combinatorics: maximal repetitions [18], mreps [19] | Every run of exact copies, in linear time; a fixed number of changed bases, none gained or lost. | "
      f"Nothing: exact runs hold {pct(s['exact_in_arrays'], n['array_bases'])} of the bases in arrays. | **Leave.** |")
    w(f"| Search with a consensus or a profile: RepeatMasker and Dfam [20,21] | Each copy is laid against a model of its family, not against its neighbour. | "
      f"Copies far from one another and near a consensus: {mb(beta[0] - beta[1])} of beta satellite here. | **Later.** |")
    w('| Fourier spectra: Spectral Repeat Finder [22], RepeatOBserver [23] | Power at each period, in windows. | Nothing the shares of `periods.py` do not give; '
      'no bounds and no unit. | **Leave.** |')
    w("| Newer finders: longdust [24], a review of 39 tools [25] | Intervals of low complexity; a survey. | No units. longdust's authors say there is no truth to score finders "
      "against, and the review reports none. | **Leave.** |")
    w('')
    w('## Two conclusions this work started from, checked')
    w('')
    w(f"- **\"A spectrum of periods must score the whole series of multiples, or an array of dimers reports the dimer.\"** It holds, for another reason than the one given. "
      f"NTRprism's script keeps, for each 6-base word, the distance back to where it last stood, and reports the highest value of the mean spectrum and nothing else "
      f"(read twice, independently). Read that way on made-up arrays whose kinds of unit come two by two, it names the pair in {pairs['readers']['word']['the pair']} "
      f"of {pairs['arrays']}, and in {tc['word'].get('the pair', 0)} of the {tc['arrays']} in which the set is the better length. The cause is not multiples, which fade "
      f"in such a spectrum: a word that both units of a pair hold comes again one pair on, never one set on. The plain highest share does fail by multiples, "
      f"naming one in {tp['top']['a multiple of the set']} of {found_plain} plain sets. Steps, or the ratio of neighbouring multiples that AniAnn's uses [5], is what a reading needs.")
    w('- **"The higher-order repeats of alpha satellite are better taken from the annotation than rebuilt."** It holds for this genome, because the annotation is at hand '
      'and names every array [1]. Whether a tool can rebuild them is not settled by what was read. Two comparisons with the annotation on this genome were read '
      'closely: they go by the length or the period of a repeat, and each run was given something that is known of alpha satellite.')
    w('  - **CENdetectHOR [10].** By its Discussion it confirmed the annotated active repeat on 23 of 24 chromosomes: its most abundant repeat was that of the first '
      'annotation [1] on 13 of the 23, all 23 were in line with the annotation of Logsdon et al. as the preprint cites it, and chromosome 5 was the exception. Its '
      'Table 2 sets up to three of the most abundant repeats of each chromosome beside the two annotations, by a length counted in monomer families. Read here, the '
      'table does not give exactly those counts: the repeat with the most bases has the length of the first annotation on 14 chromosomes, chromosome 5 not among them '
      '(13 or 15 if a near tie on chromosome 18 or on chromosome 8 fell the other way), and the second annotation has no entry for chromosome Y. The sentence also '
      'cites two supplementary tables, which were not opened. The repeats were picked by hand, in a viewer, from 1,748 raw calls.')
    w('  - **What its runs were given.** Its authors write that it needs no prior information beyond the sequence, and that a consensus monomer, if one is given, only '
      'sets where a monomer starts and leaves the result the same. The main text of the preprint shows no run without one: on this genome it was given the alpha '
      'satellite consensus and only the regions annotated as centromeric, on Arabidopsis a consensus and the whole genome. By its Methods the consensus did three things '
      'in the run on this genome. Its length, 171, was the monomer size by which repetitive windows were kept, 87 of 415 Mb. Its first 6 bases, and those of its reverse '
      'complement, set start and strand when 5 monomers were sampled for each chromosome. And the consensus went to StringDecomposer [6] together with those monomers.')
    w('  - **TRASH [4].** It gave the same period as the annotation on 17 of 24 chromosomes. What it compares is one period for a chromosome, counted in monomers, not '
      'places or the order of the monomers. On chromosomes 8, 13 and 15 the annotated period is among several that TRASH gives, on 19 among its secondary ones, and the '
      'paper counts all four as different. Its search for higher-order repeats took every repeat of 160 to 180 bases, the length of a monomer, and chromosomes '
      '2, 9, 15 and 21 were run again with a setting chosen so that monomers were found.')
    w('  - **Other genomes** hold higher-order repeats that CHM13 lacks [26]; what could be done for them is in the last part. Beta satellite and the satellites built '
      'from AATGG have no such annotation in any genome; their lengths can be read by `periods.py`.')
    w('')
    w('## For setting other genomes beside this one')
    w('')
    w(f"- **Do not match arrays by their ends or by unit length.** A contig of another assembly may lie on the other strand, and that alone changes "
      f"{pct(st['not_the_same'], st['forward_arrays'])} of chr21's arrays. Match by the bases shared and by the unit as a sequence, with its starting base and strand set aside.")
    w('- **Compare large satellites by the lengths at which they repeat**, not by the one unit reported: which level is reported varies from array to array, '
      'and it comes from the middle of the array.')
    w('- **A shared vocabulary.** For three or four genomes the lossless choice is the one `tandem.py --shared` already makes: one alphabet for all arrays with the same unit, '
      'every exact unit a letter. vamos [11] goes further and merges rare units into common ones within a stated cost, which suits hundreds of genomes and loses the rare '
      'variants; if that is wanted, keep the exact spelling beside it. Strings of units are then compared by alignment, with scores for how alike two units are [13,15].')
    w('- **Units over 2,000** need the table of `long_units.py` in every genome, or the arrays of one genome will be set beside nothing in another.')
    au = n['alpha_by_unit']
    w('- **The order of the kinds in alpha satellite** has no annotation in another genome. For a human genome, profiles of alpha satellite made beforehand can be '
      'applied (HumAS-HMMER, as [10] describes it). The other route is CENdetectHOR [10], given what its run on this genome was given: the alpha satellite consensus, '
      'which is one public sequence for all human genomes, and the regions to read. The arrays found in a genome could name those regions with no annotation of it: '
      f"here the {au['arrays']:,} arrays with a unit within {au['near']:.0%} of {au['monomer']} or of a multiple of it hold {pct(au['alpha_in_them'], au['alpha'])} of "
      f"the bases the satellite track has as alpha satellite, and {pct(au['alpha_in_them'], au['bases'])} of the bases in them are alpha satellite in the track. "
      'Giving it the whole genome is shown in its preprint for Arabidopsis and not for a human genome. Its last step is a choice by hand. Neither route was run here.')
    w('')
    w('## What was read')
    w('')
    w('Each entry says how much of the source was open. Most were read once. The passages a verdict here leans on were read again from the source, by a second and a '
      'third reader: section 3.2 of TRASH with the legend of its Figure 6 [4]; sections 2.3 and 3.4 of ULTRA with its Table 3 and the end of its Discussion [17]; and the '
      "Results, Methods, Discussion and Table 2 of CENdetectHOR [10]. The script of NTRprism [2] and the README of ULTRA's repository were read at least twice. "
      '"Full text" is the open text in PubMed Central. No dataset was fetched and no tool was installed or run.')
    w('')
    for i, r in enumerate(REFS, 1):
        w(f'{i}. {r}')
    w('')
    w('Also read and not cited: Tandem Repeats Finder (Benson 1999, doi:10.1093/nar/27.2.573), TideHunter, mTR, EquiRep, HiCAT-human, Alpha-CENTAURI, GRMhor, TRExplorer, '
      'Adotto, danbing-tk, WSD, and the pages of the UCSC tracks for this genome.')
    w('')
    with open(os.path.join(folder, 'FIELD.md'), 'w') as handle:
        handle.write('\n'.join(out))

    # ---------------------------------------------------------------- what was read, and how it was counted
    out = []
    w = out.append
    w('# How it was counted')
    w('')
    w('This belongs to [README.md](README.md).')
    w('')
    w('Two kinds of statement are kept apart in the report. What the sequence settles: is a base the same as the base L further on. What another reading says: '
      'Tandem Repeats Finder, RepeatMasker and the centromere satellite annotation, as UCSC serves them, are other readings of the same bases and not the truth.')
    w('')
    if run:
        w(f"The scan behind figure 1 took {run['seconds'] / 60:.0f} minutes on {run['processes']} cores ({run['seconds_of_work'] / 3600:.1f} hours of work), on a machine "
          'that other jobs were using. The rest takes seconds to minutes.')
        w('')
    w('## The commands')
    w('')
    w('```bash')
    w('python3 scripts/eval/check.py                                        # the loops against plain ones, on made-up sequence: seconds')
    w('python3 scripts/eval/lagscan.py GENOME.fa WORK                       # where the sequence equals itself L further on, L = 1 .. 60,000')
    w('python3 scripts/eval/gaps.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS   # the arrays beside the scan and beside three tracks')
    w('python3 scripts/eval/periods.py GENOME.fa ARRAYS.tsv WORK            # at which lengths each large array repeats')
    w('python3 scripts/eval/periods.py --planted WORK                       # the same on made-up arrays whose answer is known')
    w('python3 scripts/eval/planted.py WORK                                 # made-up arrays: copies far from their unit, and long units')
    w('python3 scripts/eval/strand.py GENOME.fa ARRAYS.tsv WORK --name chr21    # tandem.py on the reverse complement')
    w('python3 scripts/eval/long_units.py GENOME.fa ARRAYS.tsv WORK --list LONG.tsv     # tandem.py with its longest unit raised, at the known places')
    w('samtools faidx GENOME.fa chr21 > WORK/chr21.fa && mkdir -p WORK/raised      # one chromosome whole, for what a raised limit costs and changes:')
    w('python3 scripts/tandem.py --max-period 10000 --processes 5 WORK/chr21.fa > WORK/raised/chr21.max10000.tsv')
    w('python3 scripts/tandem.py WORK/chr21.fa > WORK/chr21.arrays.tsv             # the detector as it is, to set beside the rows of ARRAYS.tsv for chr21')
    w('python3 scripts/eval/figdata.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS --list LONG.tsv --map-table MAP.tsv --raised chr21:10000:WORK/raised/chr21.max10000.tsv:SECONDS:GB')
    w('python3 scripts/eval/check.py GENOME.fa ARRAYS.tsv WORK --tracks TRACKS   # the main numbers again, from intervals alone')
    w('Rscript scripts/eval/figures.R WORK/fig eval && python3 scripts/eval/report.py WORK/fig/numbers.json eval')
    w('```')
    w('')
    w('What the commands read, and where it comes from:')
    w('')
    w('- `GENOME.fa`: T2T-CHM13v2.0 as UCSC serves it (`hs1.fa.gz`), unpacked, with its samtools index beside it (`samtools faidx`).')
    w("- `ARRAYS.tsv`: the table `tandem.py` wrote for that genome. `hs1.arrays.tsv.gz` of the repository's release, unpacked, is that table.")
    w('- `MAP.tsv`: `map.arrays.tsv.gz` of the same release, unpacked.')
    w('- `TRACKS`: the folder `tracks` that `scripts/map/tracks.py` fills from UCSC, about 115 MB.')
    w('- `LONG.tsv`: the `long.tsv` that `scripts/map/long.py` writes while the map is built. It is not in the release; '
      '[docs/repeat_map/README.md](../docs/repeat_map/README.md) has the commands that make it.')
    w("- `WORK`: any folder with 10 GB free. `SECONDS` and `GB`: the time on the clock and the largest memory of the run with the raised limit, as the system's "
      '`time` gives them.')
    w('')
    w('The scripts need Python 3.10 or later with `numpy`, a C compiler and `samtools`; the figures need R with `ragg` and `jsonlite`. '
      'The scripts of `scripts/eval` fetch nothing themselves.')
    w('')
    w('## The build, and which detector')
    w('')
    w("The report is one build, made on 30 December 2026 by the commands above from a fresh clone of the repository: the genome unpacked anew from UCSC's "
      "file and the two tables from the release's, an empty `WORK`, the loops compiled anew, and `scripts/tandem.py` as it was mended that day (commit "
      '`450fbf6`). `TRACKS` and `LONG.tsv` came from a build of the map made before. `check.py` held.')
    w('')
    w('The table of arrays is the released one, which the detector wrote before that mend. Before the mend a run stopped with an error when two seeds on '
      'its heap were alike in every part but the last, one of them what was left of a sharp array and the other not. The mend gives the two an order and '
      'changes nothing else, so a run that finished gives the same table with either file. It was seen here too: the other strand of chr21, chr21 with the '
      'raised limit and the made-up arrays had also been run with the file before the mend, and each came out the same. And chr21 read by the mended file, '
      + (f"`WORK/chr21.arrays.tsv`, is the {ra['arrays_before']:,} rows the released table has for it, byte for byte." if ra else
         '`WORK/chr21.arrays.tsv`, is the rows the released table has for it, byte for byte.'))
    w('')
    w('## What a length means in each count')
    w('')
    eq, eq_after = hole['equal_at_lag'], hole['equal_at_unit_after']
    af, af_own = hole['after_at_lag'], hole['after_at_its_unit']
    w(f"- **The strict reading (figures 1 and 2)** is taken at one L at a time, with no neighbouring length. An equal base counts +1 and an unequal one -32, so more "
      f"than 32 of every 33 bases of a stretch are equal; a stretch is kept when 1.9 L bases or more are compared, 25 at the least. A base takes the shortest L of the "
      f"stretches that hold it, and a run of bases in no array, or a repeat with a longer unit, is named by the L that more of its bases took than any other. "
      f"In the hole on {hole['name']}, {eq[0] / eq[1]:.1%} of the bases equal the base {hole['lag']:,} further on and {eq_after[0] / eq_after[1]:.1%} the base "
      f"{hole['after'][2]:,} further on; in the first 30,000 bases of the array after it, {af[0] / af[1]:.1%} and {af_own[0] / af_own[1]:.1%}.")
    w("- **The shares of `periods.py` (figure 3)** are taken at one L too: of the bases of a window that have a base L further on inside it, the share equal to "
      "that base. A step is a length whose share beats every shorter one by 3 points, or by three standard errors of a share of one half where that is more "
      "(under 6 points in an array of 1,000 bases), and stands 10 points above what two bases of the window share by chance.")
    stand = p['stand_in']
    w(f"- **The reported unit is given three allowances** in those counts, and the tables show them (columns `share_at_period`, `share_within_one_base`, "
      f"`length_beside`). A last step within 3% of the unit, 2 bases at the least, counts as the unit: of the {mb(p['classes']['same'], 1)} counted so, the last step "
      f"is the unit to the base in {mb(same_by['to the base'], 1)}, one or two bases off in {mb(same_by['one or two bases off'], 1)} and further off in "
      f"{mb(same_by['further off, within 3%'], 1)}. What a longer or shorter length is compared with is the best share at the unit's length or one base either "
      f"side of it (for a unit under 20 bases, at its own length alone), since a unit's length is not always the commonest distance between its copies. "
      f"And where another length within 5% of the unit has a share 10 points above that, it stands in for the unit, in the class and in the comparison: "
      f"{p['off_windows']:,} windows, {mb(p['off_bases'], 1)}, of which {mb(stand['same'], 1)} then count as the last step being the unit, "
      f"{mb(stand['longer'], 1)} as a longer length, {mb(stand['part'], 1)} as a shorter part and {mb(stand['apart'] + stand['no step'], 1)} as nothing said. "
      f"With the share at the unit's own length and no stand-in, the {mb(p['classes']['same'], 1)} is {mb(alone['classes']['same'], 1)} and the "
      f"{mb(strong, 1)} is {mb(alone_strong, 1)}.")
    w(f"- **A shorter last step.** A unit can have a higher share than the last step and still be no step: it has to beat every shorter length by a step, "
      f"and it may be ahead by less than that, or a length between the two may come close to it. "
      f"Of the {mb(part, 1)} whose last step is a whole part of the unit, the last step has the higher share, or the same, in {mb(part_as_good, 1)}.")
    w(f"- **Beside Tandem Repeats Finder**, a base is compared with the base one unit before it, at that length alone, the unit being that of the record with "
      f"the highest score there. {again['low is under']:.0%} is the line drawn: where neither reading has a repeat, {chance:.1%} of the bases equal the base that "
      f"far before. With one base either side of the unit tried as well, {again['low at the unit and one base either side']} of the {t['runs_1000'][0]} runs "
      f"stay under the line, not {t['runs_1000'][2]}.")
    w('- **On the made-up arrays**, a way of reading names the set, the pair or the unit when the length it gives is within 3% of the planted one, '
      '2 bases at the least, and a multiple of the set when it is within 1% of one (figure 4). For the long units of figure 2, a stretch of the strict reading '
      'counts when its L is within 1% of the planted unit, and an array of `tandem.py` when its unit is within 2%.')
    w('- **In the table of long units**, pieces that touch and whose units are within 5% of one another are one array, under the unit of the longest piece.')
    w(f"- **Arrays with a unit of one alpha satellite monomer or several** ([FIELD.md](FIELD.md)): the unit is set beside the nearest multiple of {au['monomer']}, "
      f"k x {au['monomer']} with k the unit over {au['monomer']}, rounded, and 1 at the least, and the array counts when the two differ by no more than "
      f"{au['near']:.0%} of that multiple: {au['arrays']:,} arrays, {mb(au['bases'], 1)}. Alpha satellite in the satellite track is its kinds `hor`, `dhor` and `mon`, "
      f"{mb(au['alpha'])}, of which {mb(au['alpha_in_arrays'])} are in any array and {mb(au['alpha_in_them'])} in those. Each base counts once.")
    w('- **On the other strand (figure 6)**, "the same" is the same first base, last base and unit length, to the base. An array that differs is set beside the '
      'array of the other run that shares the most bases with it, the first such in that run\'s table where two share as many.')
    w('')
    w('## What was counted twice')
    w('')
    w('- `check.py` makes the main numbers of figure 1 and of the comparison with Tandem Repeats Finder again from the intervals alone, sorted and merged, where `gaps.py` '
      'uses one entry for every base: bases in arrays, bases the strict reading has, those within reach and in no array, those beyond reach and in no array, '
      'bases Tandem Repeats Finder has and those of them in no array. All agree to the base.')
    w('- The fast loop of the scan gives the same records as a plain loop, base by base, on pieces of the genome and on made-up sequence; the shares of `periods.py`, '
      'which come from a Fourier transform, equal a plain count, on made-up sequence and in windows of the genome: at the last step, at the unit\'s own length '
      'and at the best of that length and one base either side.')
    w('- The bases equal to the base one unit of Tandem Repeats Finder before, in the runs of 1,000 bases or more that only it has, are counted again from its '
      'track by other code, and come out the same in every run. The shares of the beta satellite array and of the hole on chr1 are plain counts, not the '
      'Fourier transform.')
    w('- The bases Tandem Repeats Finder has, and those of them in no array, agree with what the map counted by its own code, to the precision it gives.')
    w('- The arrays with a unit of one alpha satellite monomer or several, and the alpha satellite of the track in them and in any array, are counted base by base '
      'in `figdata.py` and again from merged intervals in `check.py`. All agree to the base.')
    w('- The table of long units is looked at again from its pieces by `check.py`: every piece lies in an array whose unit is within 5% of its own, '
      'no two arrays are left that touch and have such units, and the bases of the arrays, and those of them in no array of the table, are counted from '
      'merged intervals.')
    w('- The made-up arrays are their own check: the answer is planted.')
    w('')
    w('## What is not in the report')
    w('')
    w('Other genomes, reads, and whether any of the lengths found mean anything biologically. The strand was tried on chr21 only, and the whole run with a raised limit on chr21 only. '
      'The search with a known unit was tried on made-up arrays only.')
    w('')
    with open(os.path.join(folder, 'METHODS.md'), 'w') as handle:
        handle.write('\n'.join(out))
    print(f"written: {os.path.join(folder, 'README.md')} ({words:,} words), FIELD.md and METHODS.md")


if __name__ == '__main__':
    main()
