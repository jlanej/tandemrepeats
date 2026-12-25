#!/usr/bin/env python3
"""Try place.py on real sequence that the map never saw, and write down what comes out, failures included.

  python3 scripts/map/place_demo.py WORK FETCHED

The map was made from T2T-CHM13 alone. Everything placed here is other
sequence:

  the two loci of testdata/   a 36-base repeat in COL18A1 with its 5,900-base surroundings, and a CTTT repeat
                              in DIP2A with 1,000 bases either side, each in both haplotypes of ten people
                              (HPRC Release 2) and in GRCh38. CHM13's own record is placed too, as a control:
                              its arrays must come out as the map's own.
  a whole chromosome          chr21 of GRCh38, set beside the map's own chr21. Every unit is also shuffled five
                              times and read backwards, and those are placed too: the two tests of chance, counted
                              on the same units. The arrays that come out with no relative are followed up: the
                              stretch with 1,500 bases either side is laid against CHM13 chr21 with minimap2, to
                              see whether the genome the map was made from has that place after all. Left out if
                              minimap2 is not installed.
  another species             60,000 bases from the start of mouse chr9 (mm39), most of it the mouse major
                              satellite, which the human genome does not have.
  real reads                  the reads at the start of one public run of long accurate reads of CHM13 itself
                              (SRR11292120). The assembly was made from such reads, but no read is the assembly:
                              each has its own errors and ends where it ends. They are the one input here with a
                              known answer. Each read is laid on the genome with minimap2 to learn where it comes
                              from, and each of its arrays is set beside the map's arrays at that place. Left out
                              if minimap2 is not installed; it needs about 15 GB of memory for the whole genome.
  eleven pieces for the page  a few of the above, cut small, written as WORK/placed.demo.json for the map page
                              to show: among them one with no array at all and one that is placed wrongly.

FETCHED is a folder for what is downloaded, 25 MB in all: chr21 of GRCh38
from UCSC's download server, the mouse stretch from UCSC's API, and the first
12 MB of the run of reads from the European Nucleotide Archive. A file that
is already there is not fetched again.

It also runs place.py's own check, 2,000 units of the map taken out and
placed again. Writes WORK/place_demo.json, which page.py turns into the
section of the page on placing new sequence. Needs numpy and a C compiler.
"""
import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import alike as A  # noqa: E402
import draw  # noqa: E402
import place  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', 'testdata')
GRCH38 = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz'
MOUSE = ('mm39', 'chr9', 3_000_000, 3_060_000)
API = 'https://api.genome.ucsc.edu/getData/sequence?genome={};chrom={};start={};end={}'
READS = ('SRR11292120', 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR112/020/SRR11292120/SRR11292120_subreads.fastq.gz', 12_000_000)   # run, file, bytes fetched from its start
SURE = 20                   # a read's place on the genome is taken as sure when minimap2 gives it at least this mapping quality
FLANK = 1500
CHROMOSOME_SHUFFLES = 5     # on the whole chromosome each unit is shuffled this many times, to set the two chance tests side by side
LOCI = [('chr21_43867138-43869465/region.fa', 'the 36-base repeat in COL18A1 and its surroundings', 'the COL18A1 stretch'),
        ('chr21_44892893-44893004/flank1kb.fa', 'the CTTT repeat in DIP2A with 1,000 bases either side', 'the DIP2A stretch')]
# the pieces shown on the page: (name, where it is taken from, what it is there for)
PIECES = [
    ('COL18A1.GRCh38', ('locus', 0, 'GRCh38'), 'The COL18A1 region in GRCh38.'),
    ('COL18A1.HG00639.hap2', ('locus', 0, 'HG00639.hap2'), 'The same region in one haplotype of HG00639, where the 43-base repeat has 44 copies in place of 8.'),
    ('COL18A1.HG00280.hap2', ('locus', 0, 'HG00280.hap2'), 'The same region in one haplotype of HG00280, with a short allele of the 36-base repeat.'),
    ('DIP2A.NA19240.hap1', ('locus', 1, 'NA19240.hap1'), 'The DIP2A locus in one haplotype of NA19240: units of four bases and of one.'),
    ('GRCh38.chr21.alpha', ('grch38', 11_400_000, 11_420_000), 'Twenty thousand bases of the centromere of chr21 as GRCh38 has it.'),
    ('GRCh38.chr21.fingers', ('grch38', 13_095_502, 13_098_556), 'A run of zinc fingers on chr21.'),
    ('GRCh38.chr21.Alu', ('grch38', 5_071_448, 5_073_097), 'Alu elements side by side on chr21.'),
    ('GRCh38.chr21.misread', ('misread',), 'A repeat of GRCh38 chr21 that comes out with no relative, although CHM13 has the same stretch: placed wrongly.'),
    ('GRCh38.chr21.plain', ('grch38', 26_267_739, 26_273_739), 'Six thousand bases of chr21 in which nothing repeats side by side.'),
    ('mouse.chr9', ('mouse',), 'Sixty thousand bases from the start of mouse chr9: the mouse major satellite, which the human genome does not have.'),
    ('CHM13.read', ('read', 'SRR11292120.20'), 'One real read of CHM13 itself, with a read\'s errors.'),
]


def fetched(folder):
    """The two downloads, fetched once: the path of chr21 of GRCh38, and the mouse stretch as a string."""
    os.makedirs(folder, exist_ok=True)
    chrom = os.path.join(folder, 'GRCh38.chr21.fa.gz')
    if not os.path.exists(chrom):
        request = urllib.request.Request(GRCH38, headers={'user-agent': 'tandem-check'})
        with urllib.request.urlopen(request, timeout=600) as response, open(chrom + '.part', 'wb') as handle:
            shutil.copyfileobj(response, handle)
        os.replace(chrom + '.part', chrom)
    mouse = os.path.join(folder, '{}.{}_{}_{}.fa'.format(MOUSE[0], MOUSE[1], MOUSE[2] + 1, MOUSE[3]))
    if not os.path.exists(mouse):
        request = urllib.request.Request(API.format(*MOUSE), headers={'accept': 'application/json', 'user-agent': 'tandem-check'})
        with urllib.request.urlopen(request, timeout=600) as response:
            dna = json.load(response)['dna'].upper()
        with open(mouse + '.part', 'w') as handle:
            handle.write('>{}.{}:{}-{} @offset={}\n{}\n'.format(MOUSE[0], MOUSE[1], MOUSE[2] + 1, MOUSE[3], MOUSE[2], dna))
        os.replace(mouse + '.part', mouse)
    reads = os.path.join(folder, '{}.first{}MB.fastq.gz'.format(READS[0], READS[2] // 1_000_000))
    if not os.path.exists(reads):
        request = urllib.request.Request(READS[1], headers={'user-agent': 'tandem-check', 'range': 'bytes=0-{}'.format(READS[2] - 1)})
        with urllib.request.urlopen(request, timeout=600) as response, open(reads + '.part', 'wb') as handle:
            shutil.copyfileobj(response, handle)
        os.replace(reads + '.part', reads)
    return chrom, mouse, reads


def whole_reads(path):
    """The whole reads of a gzipped FASTQ file of which only the start was fetched: (name, bases) each."""
    data, text = open(path, 'rb').read(), []
    while data:
        d = zlib.decompressobj(31)
        text.append(d.decompress(data))
        if not d.eof:            # the file was cut here
            break
        data = d.unused_data
    lines = b''.join(text).split(b'\n')
    out = []
    for i in range(0, len(lines) - 4, 4):
        if not lines[i].startswith(b'@') or len(lines[i + 1]) != len(lines[i + 3]):
            break
        out.append((lines[i][1:].split()[0].decode(), lines[i + 1].decode().upper()))
    return out


def records_of(path):
    opened = gzip.open(path, 'rt') if path.endswith('.gz') else open(path)
    out, name, parts = [], None, []
    with opened as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    out.append((name, head, ''.join(parts).upper()))
                name, head, parts = line[1:].split()[0], line[1:].strip(), []
            else:
                parts.append(line.strip())
    if name is not None:
        out.append((name, head, ''.join(parts).upper()))
    return out


def placed_file(m, path, shuffles, say):
    rows, lengths = place.detect(path)
    records, shuffles = place.run(m, rows, shuffles, say)
    return records, lengths, shuffles


def locus_summary(m, records, lengths, what, where_said):
    """Across the assemblies of one locus: on which units of the map their arrays were placed."""
    new = [r for r in records if r['name'] != 'CHM13']
    control = [r for r in records if r['name'] == 'CHM13']
    units = {}
    for r in new:
        if r['how'] == 'none':
            continue
        u = units.setdefault(r['ref_unit'], {'same': set(), 'alike': set(), 'periods': set()})
        u[r['how']].add(r['name'])
        u['periods'].add(r['period'])
    out = []
    for u, got in units.items():
        count, where = m.arrays_of(u)
        f = int(m.family[u])
        shuffles = next((r['shuffles'] for r in records if r['ref_unit'] == u and r['how'] == 'same' and r['shuffles']), None)
        backwards = next((r['backwards'] for r in records if r['ref_unit'] == u and r['how'] == 'same'), None)
        out.append({'map_unit': int(u), 'unit_length': len(m.units[u]), 'map_arrays': count, 'where': where[0] if where else '', 'family': f,
                    'family_name': m.names[f] if f else 'in no family', 'same': len(got['same']), 'alike': len(got['alike'] - got['same']),
                    'read_at': sorted(got['periods']), 'shuffles': shuffles, 'backwards': backwards})
    out.sort(key=lambda r: -(r['same'] + r['alike']))
    return {'what': what, 'where': where_said, 'records': len(lengths), 'new_records': len({n for n, _ in lengths} - {'CHM13'}), 'arrays': len(new),
            'how': {k: sum(1 for r in new if r['how'] == k) for k in place.WORDS},
            'control': {'arrays': len(control), 'same': sum(1 for r in control if r['how'] == 'same'),
                        'at_their_own_place': sum(1 for r in control if r['how'] == 'same' and any(
                            m.chroms[m.a['chrom'][i]] == 'chr21' and m.a['start'][i] == r['start'] and m.a['end'][i] == r['end']
                            for i in m.by_unit[m.first[r['ref_unit']]:m.first[r['ref_unit'] + 1]]))},
            'units': out}


def follow_up(m, work, folder, sequence, none, say):
    """Arrays placed as having no relative: does CHM13 chr21 have the same stretch, and what does the map have there?"""
    if not shutil.which('minimap2'):
        return {'arrays': len(none), 'tested': 0, 'why_not': 'minimap2 is not installed'}
    genome = draw.Genome(os.path.join(work, 'hs1.fa'))
    target = os.path.join(folder, 'CHM13.chr21.fa')
    if not os.path.exists(target):
        with open(target, 'w') as handle:
            handle.write('>chr21\n' + genome.fetch('chr21', 1, genome.index['chr21'][0]) + '\n')
    query = os.path.join(folder, 'no_relative.fa')
    with open(query, 'w') as handle:
        for k, r in enumerate(none):
            handle.write(f'>{k}\n{sequence[max(0, r["start"] - 1 - FLANK):r["end"] + FLANK]}\n')
    out = subprocess.run(['minimap2', '-x', 'asm5', '--secondary=no', target, query], capture_output=True, text=True)
    best = {}
    for line in out.stdout.strip().split('\n'):
        f = line.split('\t')
        if len(f) >= 11 and (int(f[0]) not in best or int(f[9]) > best[int(f[0])][2]):
            best[int(f[0])] = (int(f[7]), int(f[8]), int(f[9]), int(f[10]), int(f[2]), int(f[3]), int(f[1]))
    c21 = np.flatnonzero(m.a['chrom'] == m.chroms.index('chr21'))
    matched, with_arrays, missed, tops, examples = 0, 0, 0, [], []
    for k, r in enumerate(none):
        hit = best.get(k)
        # the stretch counts as found when nine tenths of it, the array itself included, lies along CHM13 with nine columns in ten the same
        if not hit or hit[5] - hit[4] < 0.9 * hit[6] or hit[2] < 0.9 * hit[3]:
            continue
        matched += 1
        t0, t1 = hit[0], hit[1]
        there = [i for i in c21 if m.a['end'][i] > t0 + FLANK // 2 and m.a['start'][i] < t1 - FLANK // 2 and m.a['bp'][i] >= 0.2 * r['bp']]
        likes = [(A.alike(r['unit'], m.units[m.a['unit'][i]]), i) for i in there]
        if likes:
            with_arrays += 1
            tops.append(max(likes)[0])
            missed += max(likes)[0] >= m.linked
        if len(examples) < 4 and likes:
            examples.append({'new': f'chr21:{r["start"]:,}-{r["end"]:,}', 'start': r['start'], 'end': r['end'],
                             'period': r['period'], 'copies': r['copies'], 'identity': r['identity'], 'most_alike': r['alike'],
                             'place': f'chr21:{t0 + 1:,}-{t1:,}', 'same': hit[2], 'columns': hit[3],
                             'map': [{'where': f'chr21:{int(m.a["start"][i]):,}-{int(m.a["end"][i]):,}', 'period': int(m.a['period'][i]), 'copies': float(m.a['copies'][i]),
                                      'identity': round(float(m.a['identity'][i]), 1), 'family_name': m.names[m.family[m.a['unit'][i]]], 'alike': round(float(s), 3)}
                                     for s, i in sorted(likes, key=lambda item: -int(m.a['bp'][item[1]]))[:4]]})
    say(f'{matched} of {len(none)} arrays with no relative lie in a stretch that CHM13 chr21 has too')
    return {'arrays': len(none), 'tested': len(none), 'flank': FLANK, 'matched': matched, 'with_map_arrays': with_arrays, 'linked_after_all': int(missed),
            'best_alike': [round(float(v), 3) for v in np.percentile(tops, [10, 50, 90])] if tops else [], 'examples': examples}


def reads_test(m, work, folder, path, say):
    """Real reads of the genome the map was made from: is each array of a read the map's own array at the place the read comes from?

    The same is asked of the stretches of the assembly that the reads lie on, cut out and placed like reads. Those have a
    read's ends and none of its errors, so they tell the two causes of a difference apart."""
    reads = whole_reads(path)
    fasta = os.path.join(folder, 'reads.fa')
    with open(fasta, 'w') as handle:
        for name, seq in reads:
            handle.write(f'>{name}\n{seq}\n')
    t0 = time.time()
    rows, lengths = place.detect(fasta)
    found = time.time() - t0
    took = {}
    records, _ = place.run(m, rows, 0, say, took)
    sizes = sorted(len(seq) for _, seq in reads)

    def split(some):
        return {k: sum(1 for r in some if r['how'] == k) for k in place.WORDS}

    out = {'run': READS[0], 'fetched_bytes': READS[2], 'reads': len(reads), 'bases': sum(sizes), 'read_length': [sizes[0], sizes[len(sizes) // 2], sizes[-1]],
           'reads_with_arrays': len({r['name'] for r in records}), 'arrays': len(records), 'bp': sum(r['bp'] for r in records), 'how': split(records),
           'seconds_to_find': round(found), 'seconds_to_place': round(took['placing'] + took['backwards'])}
    if not shutil.which('minimap2'):
        out['why_no_places'] = 'minimap2 is not installed'
        return out, records, dict(reads)

    # where each read comes from: the longest stretch of it that minimap2 lays on the genome, kept when it can lie nowhere else
    threads = str(max(1, (os.cpu_count() or 2) - 1))
    paf = subprocess.run(['minimap2', '-x', 'map-hifi', '--secondary=no', '-t', threads, os.path.join(work, 'hs1.fa'), fasta], capture_output=True, text=True)
    if paf.returncode:
        out['why_no_places'] = 'minimap2 failed: ' + paf.stderr[-300:]
        return out, records, dict(reads)
    blocks = {}
    for line in paf.stdout.strip().split('\n'):
        f = line.split('\t')
        if len(f) >= 12:
            block = (int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[11]))       # on the read from, to; strand; chromosome, from, to; how sure
            if f[0] not in blocks or block[1] - block[0] > blocks[f[0]][1] - blocks[f[0]][0]:
                blocks[f[0]] = block
    sure = {name: b for name, b in blocks.items() if b[6] >= SURE}
    say(f'{len(blocks):,} of {len(reads):,} reads laid on the genome, {len(sure):,} of them at a place that is sure')

    by_chrom = {}
    for c in range(len(m.chroms)):
        idx = np.flatnonzero(m.a['chrom'] == c)
        by_chrom[m.chroms[c]] = (idx, m.a['start'][idx].astype(np.int64), m.a['end'][idx].astype(np.int64))
    kinds = ('own', 'alike_there', 'other_there', 'nothing_there')

    def there(chrom, g0, g1):
        """The map's arrays that share half of the shorter of the two with this stretch of the genome."""
        idx, starts, ends = by_chrom[chrom]
        return idx[(np.minimum(ends, g1) - np.maximum(starts - 1, g0)) >= 0.5 * np.minimum(ends - starts + 1, g1 - g0)]

    def beside(unit, chrom, g0, g1):
        """What the map has where an array of new sequence comes from: its own unit, a unit alike to it, another unit, or no array."""
        found_there = there(chrom, g0, g1)
        if any(m.units[m.a['unit'][i]] == unit for i in found_there):
            return 'own', found_there
        if any(A.alike(unit, m.units[m.a['unit'][i]]) >= m.linked for i in found_there):
            return 'alike_there', found_there
        return ('other_there' if len(found_there) else 'nothing_there'), found_there

    def tally(some, where_of):
        """Arrays of reads, or of stretches cut like reads, set beside the map: verdict by what the map has at that place."""
        table = {how: {k: 0 for k in kinds} for how in place.WORDS}
        one_place = [0, 0]                    # arrays with the very unit of one array of the map; of those, that array is at this place
        seen = {}
        for r in some:
            spot = where_of(r)
            if spot is None:
                continue
            kind, found_there = beside(r['unit'], *spot)
            r['beside'], r['where'] = kind, f'{spot[0]}:{int(spot[1]) + 1:,}-{int(spot[2]):,}'
            r['map_there'] = [int(i) for i in found_there[:3]]
            table[r['how']][kind] += 1
            if r['how'] == 'same' and r['map_arrays'] == 1:
                one_place[0] += 1
                one_place[1] += kind == 'own'
            seen.setdefault(r['name'], []).append((spot[0], spot[1], spot[2], r['unit']))
        return table, one_place, seen

    def on_genome(block, q):
        """A position of the read as a position of the genome, along the stretch that minimap2 laid down."""
        q0, q1, strand, _, t0, t1, _ = block
        step = (q - q0) * (t1 - t0) / max(1, q1 - q0)
        return t0 + step if strand == '+' else t1 - step

    def read_place(r):
        b = sure.get(r['name'])
        if b is None or min(b[1], r['end']) - max(b[0], r['start'] - 1) < 0.9 * r['bp']:
            return None
        g = sorted((on_genome(b, r['start'] - 1), on_genome(b, r['end'])))
        return b[3], g[0], g[1]

    table, one_place, seen = tally(records, read_place)
    known = sum(sum(row.values()) for row in table.values())

    def shown(seen_by, names):
        """The other way round: the map's arrays that lie wholly inside a stretch, and whether the new sequence shows them."""
        inside, same, other = 0, 0, 0
        for name in names:
            b = sure[name]
            idx, starts, ends = by_chrom[b[3]]
            for i in idx[(starts >= b[4] + 100) & (ends <= b[5] - 100)]:
                inside += 1
                over = [u for c, g0, g1, u in seen_by.get(name, []) if c == b[3]
                        and min(g1, m.a['end'][i]) - max(g0, m.a['start'][i] - 1) >= 0.5 * min(g1 - g0, m.a['end'][i] - m.a['start'][i] + 1)]
                same += m.units[m.a['unit'][i]] in over
                other += bool(over) and m.units[m.a['unit'][i]] not in over
        return {'map_arrays_inside': inside, 'shown_with_the_same_unit': int(same), 'shown_with_another_unit': int(other)}

    examples = {k: [] for k in kinds if k != 'own'}
    for r in sorted(records, key=lambda r: -r['bp']):
        kind = r.get('beside')
        if kind in examples and len(examples[kind]) < 3:
            examples[kind].append({'read': r['name'], 'start': r['start'], 'end': r['end'], 'period': r['period'], 'copies': r['copies'], 'identity': r['identity'],
                                   'how': r['how'], 'alike': r['alike'], 'family_name': r['family_name'], 'where': r['where'],
                                   'map': [{'where': f'{m.chroms[m.a["chrom"][i]]}:{int(m.a["start"][i]):,}-{int(m.a["end"][i]):,}', 'period': int(m.a['period'][i]),
                                            'copies': float(m.a['copies'][i]), 'alike': round(float(A.alike(r['unit'], m.units[m.a['unit'][i]])), 3)} for i in r['map_there']]})
    out.update({'reads_on_the_genome': len(blocks), 'reads_at_a_sure_place': len(sure), 'sure': SURE, 'arrays_with_a_known_place': known,
                'at_their_place': table, 'unit_at_one_place': one_place, 'examples': examples, 'other_way': shown(seen, sure)})

    # the same stretches cut from the assembly: a read's ends, none of its errors
    genome = draw.Genome(os.path.join(work, 'hs1.fa'))
    cut = os.path.join(folder, 'reads.stretches.fa')
    spots = {}
    with open(cut, 'w') as handle:
        for name, b in sure.items():
            spots[name] = (b[3], b[4])
            handle.write(f'>{name}\n{genome.fetch(b[3], b[4] + 1, b[5])}\n')
    cut_rows, _ = place.detect(cut)
    cut_records, _ = place.run(m, cut_rows, 0, say)
    cut_table, cut_one, cut_seen = tally(cut_records, lambda r: (spots[r['name']][0], spots[r['name']][1] + r['start'] - 1, spots[r['name']][1] + r['end']))
    out['cut_from_the_assembly'] = {'stretches': len(sure), 'arrays': len(cut_records), 'how': split(cut_records), 'at_their_place': cut_table,
                                    'unit_at_one_place': cut_one, 'other_way': shown(cut_seen, sure)}
    return out, records, dict(reads)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('fetched', help='a folder for the three downloads')
    ap.add_argument('--put-back', type=int, default=2000, help='units of the map taken out and placed again (default 2000)')
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    chrom_path, mouse_path, reads_path = fetched(args.fetched)
    m = place.Map(args.work, say)
    out = {'put_back': place.put_back(m, args.put_back), 'short_units': {str(n): list(m.short[n]) for n in sorted(m.short)}}
    say('units put back')

    # ------------------------------------------------------------ the two loci
    loci, per_locus = [], []
    for path, what, where_said in LOCI:
        records, lengths, _ = placed_file(m, os.path.join(DATA, path), None, say)
        loci.append(locus_summary(m, records, lengths, what, where_said))
        per_locus.append({name: seq for name, _, seq in records_of(os.path.join(DATA, path))})
        per_locus[-1]['@heads'] = {name: head for name, head, _ in records_of(os.path.join(DATA, path))}
    out['loci'] = loci

    # ------------------------------------------------------------ a whole chromosome of another assembly
    t0 = time.time()
    rows, lengths = place.detect(chrom_path)
    found = time.time() - t0
    took = {}
    records, _ = place.run(m, rows, CHROMOSOME_SHUFFLES, say, took)
    sequence = records_of(chrom_path)[0][2]
    by_length = []
    for lo, hi in ((1, 6), (7, 12), (13, 19), (20, 39), (40, 99), (100, 100000)):
        mine = [r for r in records if lo <= len(r['unit']) <= hi]
        units = list({r['unit']: r for r in mine}.values())
        placed = [r for r in units if r['how'] != 'none']
        by_length.append({'unit_length': [lo, hi], 'arrays': len(mine), **{k: sum(1 for r in mine if r['how'] == k) for k in place.WORDS},
                          'units': len(units), 'units_placed': len(placed),
                          # of the placed units: how many land in the same family when read backwards, and how many of their shuffles do
                          'backwards_same_family': sum(1 for r in placed if r['backwards'][0] != 'none' and r['backwards'][2] == r['family']),
                          'shuffles': sum(r['shuffles'][0] for r in placed), 'shuffles_same_family': sum(r['shuffles'][4] for r in placed),
                          # and of those units that can be shuffled at all, so that the two tests are counted on the same units
                          'units_shuffled': sum(1 for r in placed if r['shuffles'][0]),
                          'backwards_same_family_of_shuffled': sum(1 for r in placed if r['shuffles'][0] and r['backwards'][0] != 'none' and r['backwards'][2] == r['family'])})
    own = m.family[m.a['unit'][m.a['chrom'] == m.chroms.index('chr21')]]
    own_count = np.bincount(own, minlength=len(m.names))
    new_count = np.bincount([r['family'] for r in records], minlength=len(m.names))
    top = [int(f) for f in np.argsort(-own_count)[:14]]
    out['assembly'] = {
        'name': 'chr21 of GRCh38', 'bases': len(sequence), 'unknown_bases': sequence.count('N'), 'arrays': len(records), 'shuffles_each': CHROMOSOME_SHUFFLES,
        # what place.py does by itself on a sequence of this size is to place each unit and its backward reading; the shuffles are this script's extra
        'seconds_to_find': round(found), 'seconds_to_place': round(took['placing'] + took['backwards']), 'seconds_for_shuffles': round(took['shuffles']),
        'how': {k: sum(1 for r in records if r['how'] == k) for k in place.WORDS},
        'bp': {k: sum(r['bp'] for r in records if r['how'] == k) for k in place.WORDS},
        'by_length': by_length, 'map_arrays': int(len(own)),
        'families': [{'name': m.names[f] if f else 'in no family', 'map': int(own_count[f]), 'new': int(new_count[f])} for f in top],
        'no_relative': follow_up(m, args.work, args.fetched, sequence, sorted((r for r in records if r['how'] == 'none'), key=lambda r: -r['bp']), say)}
    say('the chromosome placed')

    # ------------------------------------------------------------ another species
    mouse_records, mouse_lengths, _ = placed_file(m, mouse_path, None, say)
    keep = ('name', 'start', 'end', 'bp', 'period', 'copies', 'identity', 'how', 'alike', 'family', 'family_name', 'links', 'links_family', 'shuffles', 'backwards', 'unit')
    out['mouse'] = {'where': '{} {}:{:,}-{:,}'.format(MOUSE[0], MOUSE[1], MOUSE[2] + 1, MOUSE[3]), 'bases': mouse_lengths[0][1],
                    'arrays': [{k: r[k] for k in keep} for r in mouse_records]}

    # ------------------------------------------------------------ real reads of the genome the map was made from
    out['reads'], read_records, read_bases = reads_test(m, args.work, args.fetched, reads_path, say)
    say('the reads placed')

    # ------------------------------------------------------------ the pieces for the page
    # the piece that is placed wrongly is chosen afresh: the first array of the chromosome with no relative, in a stretch that CHM13 has too,
    # that also comes out with no relative when the stretch is cut out with what lies either side
    misread = None
    for e in out['assembly']['no_relative'].get('examples', []):
        lo, hi = max(0, e['start'] - 1 - FLANK), min(len(sequence), e['end'] + FLANK)
        trial = os.path.join(args.fetched, 'misread.fa')
        with open(trial, 'w') as handle:
            handle.write(f'>trial @offset={lo}\n{sequence[lo:hi]}\n')
        got, _ = place.run(m, place.detect(trial)[0], 0)
        if any(r['how'] == 'none' and r['start'] <= e['end'] and r['end'] >= e['start'] for r in got):
            misread = (lo, hi)
            break
    demo = os.path.join(args.fetched, 'demo.fa')
    notes = {}
    with open(demo, 'w') as handle:
        for name, source, note in PIECES:
            if source[0] == 'misread' and misread is None:
                continue
            notes[name] = note
            if source[0] == 'misread':
                handle.write(f'>{name} @offset={misread[0]}\n{sequence[misread[0]:misread[1]]}\n')
            elif source[0] == 'locus':
                head = per_locus[source[1]]['@heads'][source[2]]
                offset = head.split('@offset=')[1].split()[0] if '@offset=' in head else '0'
                handle.write(f'>{name} @offset={offset}\n{per_locus[source[1]][source[2]]}\n')
            elif source[0] == 'grch38':
                handle.write(f'>{name} @offset={source[1]}\n{sequence[source[1]:source[2]]}\n')
            elif source[0] == 'read':
                mine = [r for r in read_records if r['name'] == source[1]]
                if any('beside' in r for r in mine):
                    notes[name] += (f' Laid on the genome it comes from {min(r["where"] for r in mine if "where" in r).split(":")[0]}; {sum(1 for r in mine if r.get("beside") == "own")} of its {len(mine)} arrays '
                                    'have the very unit of the map\'s own array at the place they come from.')
                handle.write(f'>{name}\n{read_bases[source[1]]}\n')
            else:
                handle.write(f'>{name} @offset={MOUSE[2]}\n{records_of(mouse_path)[0][2]}\n')
    records, lengths, shuffles = placed_file(m, demo, None, say)
    place.write_json(os.path.join(args.work, 'placed.demo.json'), m, records, lengths, shuffles,
                     f'The demonstration: {len(notes)} pieces of real sequence, none of them the assembly the map was made from', notes)
    count = {}
    for r in records:
        count.setdefault(r['name'], []).append(r)
    out['demo'] = [{'name': name, 'note': notes[name], 'length': n, 'arrays': len(count.get(name, [])),
                    'how': {k: sum(1 for r in count.get(name, []) if r['how'] == k) for k in place.WORDS},
                    'rows': [{k: r[k] for k in keep} for r in count.get(name, [])]} for name, n in lengths]
    out['seconds'] = round(time.time() - started)
    with open(os.path.join(args.work, 'place_demo.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    say('written')
    if m.pool is not None:
        m.pool.close()


if __name__ == '__main__':
    main()
