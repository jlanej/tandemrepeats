#!/usr/bin/env python3
"""How much two readings of the same genome differ: what is not biology.

  python3 scripts/samples/floor.py WORK OUT T2T CUT PIECES.tsv

T2T-CHM13 was cut into pieces, about half of them turned over (cut.py), and
tandem.py read the pieces. Nothing in the sequence changed, so every
difference between that reading and the reading of the whole chromosomes is
the detector's own: where a piece ends, which strand it is on, and what
stands around a repeat when it is read. OUT holds what place_genomes.py wrote
for both readings (under the names T2T and CUT here) and what loci.py wrote
for CUT; PIECES.tsv is cut.py's table.

Because the pieces come from known places, each array of the second reading
can be taken back to the bases it stands on in T2T, and the two readings
compared there. That comparison uses no unit and no order, only coordinates,
so it is also the answer sheet for loci.py, which pairs arrays without
coordinates: how many of its pairs stand on the same bases is counted.

Each array of the first reading gets the best of the second reading's arrays
that share bases with it:

  the same array      the same first and last base, the same unit
  the same unit       the same unit, other bounds
  a unit alike        the second reading's unit was placed on the first's, or both are in one family
  read another way    each holds half of the other, and the units are not alike
  nothing             no array of the second reading is any of those

and the same the other way round. The counts are given for all arrays, for
those in a piece that was turned and those in one that was not, and for
those within 20,000 bases of a cut. Then, for the families of the map, the
bases in arrays in each reading; and for pairs with the same unit, how far
the lengths differ.

Writes OUT/floor.CUT.json and OUT/floor.CUT.families.tsv. Needs numpy.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import loci as L  # noqa: E402

NEAR_CUT = 20_000
RANKS = ['nothing', 'read another way', 'a unit alike', 'the same unit', 'the same array']
CLASSES = ((1, 6), (7, 12), (13, 19), (20, 39), (40, 99), (100, 100_000))


def covered(starts, ends):
    """Bases covered by intervals (1-based, inclusive), each base once."""
    if not len(starts):
        return 0
    order = np.argsort(starts, kind='stable')
    s, e = starts[order], ends[order]
    reach = np.maximum.accumulate(e)
    new = np.concatenate([[True], s[1:] > reach[:-1]])
    first = s[new]
    last = np.maximum.reduceat(e, np.flatnonzero(new))
    return int((last - first + 1).sum())


def best_partners(a_rec, a_start, a_end, a_unit, b_rec, b_start, b_end, b_unit, family, root, n_rec):
    """For each array a, the best array b that shares bases with it: (index or -1, rank)."""
    partner = np.full(len(a_rec), -1, np.int64)
    rank = np.zeros(len(a_rec), np.int8)
    for r in range(n_rec):
        ai = np.flatnonzero(a_rec == r)
        bi = np.flatnonzero(b_rec == r)
        if not len(ai) or not len(bi):
            continue
        bi = bi[np.argsort(b_start[bi], kind='stable')]
        bs, be, bu = b_start[bi], b_end[bi], b_unit[bi]
        reach = np.maximum.accumulate(be)
        lo_all = np.searchsorted(reach, a_start[ai], side='left')       # first b whose reach gets to a's start
        hi_all = np.searchsorted(bs, a_end[ai], side='right')           # one past the last b that starts by a's end
        for k, i in enumerate(ai.tolist()):
            lo, hi = int(lo_all[k]), int(hi_all[k])
            if hi <= lo:
                continue
            s, e, u = int(a_start[i]), int(a_end[i]), int(a_unit[i])
            over = np.minimum(be[lo:hi], e) - np.maximum(bs[lo:hi], s) + 1
            shorter = np.minimum(be[lo:hi] - bs[lo:hi], e - s) + 1
            ok = over >= 0.5 * shorter
            if not ok.any():
                continue
            units = bu[lo:hi]
            same = units == u
            exact = same & (bs[lo:hi] == s) & (be[lo:hi] == e)
            if u >= 0:
                safe = np.maximum(units, 0)
                alike = (units >= 0) & ((root[safe] == u) | (root[u] == units) | ((family[u] > 0) & (family[safe] == family[u])))
            else:
                alike = np.zeros(len(units), bool)
            both = over >= 0.5 * (np.maximum(be[lo:hi] - bs[lo:hi], e - s) + 1)      # another reading must hold half of the longer one too
            score = np.where(exact, 4, np.where(same & ok, 3, np.where(alike & ok, 2, np.where(both, 1, 0))))
            top = int(score.max())
            if top:
                cand = np.flatnonzero(score == top)
                j = cand[np.argmax(over[cand])]
                partner[i] = bi[lo + j]
                rank[i] = top
    return partner, rank


def tally(rank, mask=None):
    r = rank if mask is None else rank[mask]
    c = np.bincount(r, minlength=5)
    return {RANKS[k]: int(c[k]) for k in (4, 3, 2, 1, 0)} | {'arrays': int(len(r))}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='the folder place_genomes.py and loci.py wrote to')
    ap.add_argument('t2t', help='the name of the reading of the whole chromosomes')
    ap.add_argument('cut', help='the name of the reading of the pieces')
    ap.add_argument('pieces', help="cut.py's table of where each piece comes from")
    args = ap.parse_args()
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    t = np.load(os.path.join(args.out, args.t2t + '.arrays.npz'))
    c = np.load(os.path.join(args.out, args.cut + '.arrays.npz'))
    t_records = [str(r) for r in t['records']]
    rec_of = {r: i for i, r in enumerate(t_records)}
    where = {}
    cuts = {}
    with open(args.pieces) as handle:
        handle.readline()
        for line in handle:
            piece, record, a, b, strand = line.split()
            where[piece] = (rec_of.get(record, -1), int(a), int(b), strand == '-')
            cuts.setdefault(rec_of.get(record, -1), set()).update((int(a), int(b)))
    pieces = [where[str(r)] for r in c['records']]
    p_rec = np.array([p[0] for p in pieces])[c['rec']]
    p_a = np.array([p[1] for p in pieces])[c['rec']]
    p_b = np.array([p[2] for p in pieces])[c['rec']]
    p_turned = np.array([p[3] for p in pieces])[c['rec']]
    # a base p of a piece (1-based) is base a + p of its record, or base b - p + 1 if the piece was turned
    c_start = np.where(p_turned, p_b - c['end'] + 1, p_a + c['start'])
    c_end = np.where(p_turned, p_b - c['start'] + 1, p_a + c['end'])
    top = int(max(t['unit'].max(), c['unit'].max()))
    family, root, n_map = L.unit_tables(args.work, args.out, top)
    say(f'{len(t["rec"]):,} arrays in the whole chromosomes, {len(c["rec"]):,} in the {len(pieces):,} pieces')

    t_partner, t_rank = best_partners(t['rec'], t['start'], t['end'], t['unit'], p_rec, c_start, c_end, c['unit'], family, root, len(t_records))
    c_partner, c_rank = best_partners(p_rec, c_start, c_end, c['unit'], t['rec'], t['start'], t['end'], t['unit'], family, root, len(t_records))
    say('the two readings set side by side on the bases')

    # which arrays of the first reading lie in a piece that was turned, and which within NEAR_CUT of a cut
    t_turned = np.zeros(len(t['rec']), bool)
    t_near = np.zeros(len(t['rec']), bool)
    for r in range(len(t_records)):
        mine = np.flatnonzero(t['rec'] == r)
        edges = np.array(sorted(cuts.get(r, {0})))
        inner = edges[1:-1]                                              # the two ends of the record are not cuts
        mid = (t['start'][mine] + t['end'][mine]) // 2
        starts = np.array(sorted(p[1] for p in pieces if p[0] == r))
        turned = {p[1]: p[3] for p in pieces if p[0] == r}
        own = starts[np.clip(np.searchsorted(starts, mid, side='right') - 1, 0, len(starts) - 1)]
        t_turned[mine] = [turned[int(s)] for s in own]
        if len(inner):
            k = np.clip(np.searchsorted(inner, t['start'][mine]), 0, len(inner) - 1)
            d1 = np.abs(inner[k] - t['start'][mine])
            d2 = np.abs(inner[np.maximum(k - 1, 0)] - t['end'][mine])
            spans = (np.searchsorted(inner, t['start'][mine]) != np.searchsorted(inner, t['end'][mine]))
            t_near[mine] = (np.minimum(d1, d2) <= NEAR_CUT) | spans
    out = {
        'pieces': len(where), 'pieces_turned': int(sum(p[3] for p in where.values())), 'pieces_with_arrays': len(pieces), 'near_a_cut_means_within': NEAR_CUT,
        'whole': {'arrays': int(len(t['rec'])), 'bases_each_once': sum(covered(t['start'][t['rec'] == r], t['end'][t['rec'] == r]) for r in range(len(t_records)))},
        'pieces_reading': {'arrays': int(len(c['rec'])), 'bases_each_once': sum(covered(c_start[p_rec == r], c_end[p_rec == r]) for r in range(len(t_records)))},
        'arrays_of_the_whole': {
            'all': tally(t_rank), 'away_from_a_cut_in_a_piece_not_turned': tally(t_rank, ~t_near & ~t_turned),
            'away_from_a_cut_in_a_piece_turned': tally(t_rank, ~t_near & t_turned), 'near_a_cut': tally(t_rank, t_near)},
        'arrays_of_the_pieces': {'all': tally(c_rank)},
    }

    # ---- chromosome by chromosome, far from a cut, for the pieces that were not turned and for those that were
    out['by_record_away_from_a_cut'] = [
        {'record': t_records[r],
         'not_turned': tally(t_rank, (t['rec'] == r) & ~t_near & ~t_turned), 'turned': tally(t_rank, (t['rec'] == r) & ~t_near & t_turned)}
        for r in range(len(t_records))]

    # ---- by unit length
    period = t['period']
    rows = []
    for lo, hi in CLASSES:
        m = (period >= lo) & (period <= hi) & ~t_near
        rows.append({'unit_length': [lo, hi]} | tally(t_rank, m))
    out['by_unit_length_away_from_a_cut'] = rows

    # ---- pairs with the same unit: how far the lengths differ
    pair = (t_rank >= 3) & ~t_near
    d = np.abs(c['bp'][t_partner[pair]] - t['bp'][pair])
    rel = d / t['bp'][pair]
    out['length_of_pairs_with_the_same_unit'] = {
        'pairs': int(pair.sum()), 'same_length': int((d == 0).sum()), 'differ_by_1_to_9_bases': int(((d > 0) & (d < 10)).sum()),
        'differ_by_10_or_more': int((d >= 10).sum()), 'differ_by_a_tenth_of_the_length_or_more': int((rel >= 0.1).sum()),
        'differ_by_a_unit_or_more': int((d >= t['period'][pair]).sum())}
    lens = []
    for lo, hi in CLASSES:
        m = pair & (period >= lo) & (period <= hi)
        dd = np.abs(c['bp'][t_partner[m]] - t['bp'][m])
        lens.append({'unit_length': [lo, hi], 'pairs': int(m.sum()), 'same_length': int((dd == 0).sum()),
                     'differ_by_a_unit_or_more': int((dd >= t['period'][m]).sum()),
                     'differ_by_a_tenth_of_the_length_or_more': int((dd / t['bp'][m] >= 0.1).sum())})
    out['length_by_unit_length'] = lens

    # ---- units the map does not have, in a reading of its own genome
    cu = c['unit']
    new_units = np.unique(cu[cu >= n_map])
    out['units_new_to_the_map'] = {'arrays': int((cu >= n_map).sum()), 'distinct_units': int(len(new_units))}

    # ---- families: bases in arrays, each base once, in each reading
    fam_t = family[np.maximum(t['unit'], 0)]
    fam_c = family[np.maximum(cu, 0)]
    n_fam = int(max(fam_t.max(), fam_c.max())) + 1
    arrays_t, arrays_c = np.bincount(fam_t, minlength=n_fam), np.bincount(fam_c, minlength=n_fam)
    bases_t, bases_c = np.zeros(n_fam, np.int64), np.zeros(n_fam, np.int64)
    key_t = fam_t * len(t_records) + t['rec']
    key_c = fam_c * len(t_records) + p_rec
    for key, s, e, total in ((key_t, t['start'], t['end'], bases_t), (key_c, c_start, c_end, bases_c)):
        order = np.argsort(key, kind='stable')
        ks, ss, ee = key[order], s[order], e[order]
        edges = np.flatnonzero(np.concatenate([[True], ks[1:] != ks[:-1], [True]]))
        for a, b in zip(edges[:-1], edges[1:]):
            total[ks[a] // len(t_records)] += covered(ss[a:b], ee[a:b])
    with open(os.path.join(args.out, f'floor.{args.cut}.families.tsv'), 'w') as handle:
        handle.write('family\tarrays_whole\tarrays_pieces\tbases_whole\tbases_pieces\n')
        for f in range(n_fam):
            if arrays_t[f] or arrays_c[f]:
                handle.write(f'{f}\t{arrays_t[f]}\t{arrays_c[f]}\t{bases_t[f]}\t{bases_c[f]}\n')
    spread = []
    for least in (10_000, 100_000, 1_000_000):
        big = np.flatnonzero((bases_t >= least) & (np.arange(n_fam) > 0))
        off = np.abs(bases_c[big] - bases_t[big]) / bases_t[big]              # as a share of the bases in the whole chromosomes
        worst = int(big[np.argmax(off)]) if len(big) else 0
        spread.append({'families_with_at_least_this_many_bases': least, 'families': int(len(big)),
                       'bases_differ_by_under_1_percent': int((off < 0.01).sum()),
                       'by_1_to_5_percent': int(((off >= 0.01) & (off < 0.05)).sum()),
                       'by_5_percent_or_more': int((off >= 0.05).sum()),
                       'largest': {'family': worst, 'bases_whole': int(bases_t[worst]), 'bases_pieces': int(bases_c[worst])}})
    out['families'] = spread

    # ---- loci.py against the answer sheet
    path = os.path.join(args.out, args.cut + '.loci.npz')
    if os.path.exists(path):
        z = np.load(path)
        partner, kind = z['partner'], z['kind']
        has = partner >= 0
        shares = np.zeros(len(partner), bool)
        idx = np.flatnonzero(has)
        tp = partner[idx]
        over = np.minimum(t['end'][tp], c_end[idx]) - np.maximum(t['start'][tp], c_start[idx]) + 1
        shares[idx] = (t['rec'][tp] == p_rec[idx]) & (over > 0)
        by_kind = {}
        for k in (L.SAME, L.ALIKE, L.REREAD):
            m = has & (kind == k)
            by_kind[L.KINDS[k]] = {'pairs': int(m.sum()), 'on_the_same_bases': int(shares[m].sum())}
        should = c_rank >= 3                                                # the answer sheet has an array with the same unit on these bases
        found = should & has & (partner == c_partner)
        pos_ok = np.abs(z['t2t_pos'] - (c_start + c_end) // 2) <= 1000
        out['loci_py'] = {
            'pairs': int(has.sum()), 'on_the_same_bases': int(shares.sum()), 'by_kind': by_kind,
            'arrays_with_the_same_unit_on_the_same_bases': int(should.sum()), 'of_those_paired_with_that_array': int(found.sum()),
            'of_those_paired_with_another': int((should & has & (partner != c_partner)).sum()),
            'of_those_not_paired': int((should & ~has).sum()),
            'given_a_place': int((z['t2t_pos'] >= 0).sum()), 'place_within_1000_bases': int((pos_ok & (z['t2t_pos'] >= 0)).sum()),
            'place_on_the_right_record': int(((z['t2t_rec'] == p_rec) & (z['t2t_pos'] >= 0)).sum())}

    out['name'] = args.cut
    with open(os.path.join(args.out, f'floor.{args.cut}.json'), 'w') as handle:
        json.dump(out, handle, indent=1)
    w = out['arrays_of_the_whole']
    for key in ('all', 'away_from_a_cut_in_a_piece_not_turned', 'away_from_a_cut_in_a_piece_turned', 'near_a_cut'):
        if w[key]['arrays']:
            print(f'{key}: {w[key]["arrays"]:,} arrays, {w[key]["the same array"]:,} the very same in the second reading '
                  f'({100 * w[key]["the same array"] / w[key]["arrays"]:.2f}%)')


if __name__ == '__main__':
    main()
