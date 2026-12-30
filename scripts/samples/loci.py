#!/usr/bin/env python3
"""Find, for each tandem repeat array of T2T-CHM13, the array at the same place in another genome.

  python3 scripts/samples/loci.py WORK OUT T2T NAME [NAME ...]
  python3 scripts/samples/loci.py WORK OUT --table scripts/samples/genomes.tsv

OUT holds what place_genomes.py wrote: NAME.arrays.npz for each genome, T2T
among them under the name given first, and units.new.tsv. WORK is the map's
folder, read for the families of its units.

No genome is laid against another base by base here. The arrays themselves
are the landmarks, and the method is the one a program that compares two
texts uses on their lines ("patience" comparison):

  1. Every array is a word: its unit, as a circle with no strand. A genome is
     a row of such words along each of its records.
  2. A unit that exactly one array of T2T has, and exactly one array of the
     other genome, ties those two arrays together. On each record of the
     other genome the longest run of such ties that keeps T2T's order (or
     its order turned round, if the record is on the other strand) is kept.
     A tie that is out of that order, or that lies far from where both its
     neighbours say it should, is dropped. Shorter runs among the dropped
     ties, such as a stretch that is turned round in one genome, are kept as
     runs of their own.
  3. Between two neighbouring ties the same is done again with the units
     that are single within that stretch, and again, until no stretch has
     such a unit.
  4. What is left in a stretch is paired in order: two arrays can pair if
     they have the same unit, or a unit alike (the other genome's unit was
     placed on T2T's, or the two units are in one family, and the arrays are
     of one scale: unit lengths within a quarter of each other, or neither
     array over twice the other), and if they lie about as far from the ties
     on either side. Two arrays of which one is over four times the other
     pair only if they begin or end at the same place to within a unit or
     two. Of all pairings in order, the one that pairs most is taken, and
     among those the one whose pairs are nearest in place and in length.
  5. Two arrays still unpaired that lie on the same bases, going by their
     paired neighbours, are paired too: as the same unit or a unit alike if
     they are (one may be a part of the other, down to a quarter), and else,
     if each holds at least half of the other, as "the same place, read
     another way": the detector gave them units that are not alike, often
     another unit length.

Each array of the other genome ends as one of
  0  where nothing ties its record, or that end of its record, to T2T
  1  between ties, with no array of T2T at its place
  2  the same unit as the array of T2T at its place
  3  a unit alike to it (placed on it, or of its family)
  4  the same place, read another way
and each array of T2T the same way round. An array of the other genome also
gets a place in T2T's coordinates: its partner's, or one worked out from its
paired neighbours'.

T2T-CHM13 has a chrX and a chrY; a haplotype has one of them. A record of T2T
that the other genome ties to hardly at all (under a tenth of the arrays that
alone have their unit) is taken as not being in that genome, and nothing is
tied to it: otherwise the stretches chrX and chrY share would pair a maternal
chrX with chrY. The file names those records (`absent`).

Writes OUT/NAME.loci.npz, and adds what was counted to OUT/loci.json. Needs numpy.
"""
import argparse
import json
import os
import sys
import time
from bisect import bisect_left
from collections import Counter

import numpy as np

CELLS = 250_000        # a stretch is paired in order only if arrays of T2T times arrays of the other genome is at most this
SMALL_RUN = 5          # ties in a run that is not the record's main run
ABSENT = 0.1           # a record of T2T is not in the other genome if under this share of the arrays it alone has a unit of is tied
ABSENT_LEAST = 500     # and it has this many such arrays; a shorter record is not asked about
REACH = 300            # arrays of T2T looked at beyond the last tie of a run
UNTIED, ALONE, SAME, ALIKE, REREAD = 0, 1, 2, 3, 4
KINDS = ['not tied to T2T', 'no array at its place', 'the same unit', 'a unit alike', 'the same place, read another way']


def lis(values):
    """Positions of a longest strictly increasing run in a list of numbers."""
    tails, at, prev = [], [], [-1] * len(values)
    for i, v in enumerate(values):
        k = bisect_left(tails, v)
        if k == len(tails):
            tails.append(v)
            at.append(i)
        else:
            tails[k] = v
            at[k] = i
        prev[i] = at[k - 1] if k else -1
    out = []
    i = at[-1] if at else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return out[::-1]


def longest_run(values):
    """The longer of the longest rising and the longest falling run: (positions, +1 or -1)."""
    up, down = lis(values), lis([-v for v in values])
    return (up, 1) if len(up) >= len(down) else (down, -1)


class Arrays:
    """One genome's arrays in the order they lie: by record, then by start."""

    def __init__(self, path):
        z = np.load(path)
        self.records = [str(r) for r in z['records']]
        order = np.lexsort((z['end'], z['start'], z['rec']))
        self.order = order                                  # row of the file for each array here
        self.rec = z['rec'][order].astype(np.int64)
        self.start = z['start'][order].astype(np.int64)
        self.end = z['end'][order].astype(np.int64)
        self.unit = z['unit'][order].astype(np.int64)
        self.period = z['period'][order].astype(np.int64)
        self.n = len(order)
        self.first = np.searchsorted(self.rec, np.arange(len(self.records) + 1))


def unit_tables(work, out, top):
    """For every unit number up to top: its family, and the unit of the map it stands on (itself, for a unit of the map)."""
    with open(os.path.join(work, 'units.layout.tsv')) as handle:
        head = handle.readline().rstrip('\n').split('\t')
        f = head.index('family')
        fam_map = [int(line.split('\t')[f]) for line in handle]
    n_map = len(fam_map)
    family = np.zeros(max(top + 1, n_map), np.int64)
    root = np.arange(len(family), dtype=np.int64)
    family[:n_map] = fam_map
    path = os.path.join(out, 'units.new.tsv')
    if os.path.exists(path):
        with open(path) as handle:
            head = handle.readline().rstrip('\n').split('\t')
            col = {c: i for i, c in enumerate(head)}
            for line in handle:
                r = line.rstrip('\n').split('\t')
                u = int(r[col['unit']])
                if u < len(family):
                    family[u] = int(r[col['family']])
                    if r[col['placed']] == 'alike':
                        root[u] = int(r[col['map_unit']])
    return family, root, n_map


class Matcher:
    def __init__(self, t, g, family, root):
        self.t, self.g = t, g
        self.family, self.root = family.tolist(), root.tolist()
        self.tu, self.ts, self.te, self.tr, self.tp = t.unit.tolist(), t.start.tolist(), t.end.tolist(), t.rec.tolist(), t.period.tolist()
        self.gu, self.gs, self.ge, self.gr, self.gp = g.unit.tolist(), g.start.tolist(), g.end.tolist(), g.rec.tolist(), g.period.tolist()
        self.t_partner = [-1] * t.n
        self.g_partner = [-1] * g.n
        self.t_kind = [UNTIED] * t.n
        self.g_kind = [UNTIED] * g.n
        self.g_turn = [0] * g.n                # +1: this stretch of the record runs as T2T does; -1: the other way
        self.skipped = 0                       # stretches too large to pair in order
        self.skipped_arrays = [0, 0]
        self.runs = []
        self.ties_found = 0
        self.absent = []                       # records of T2T that the other genome has none of

    # -------------------------------------------------------------- ties
    def ties(self):
        t, g = self.t, self.g
        top = int(max(t.unit.max(), g.unit.max())) + 1
        ct = np.bincount(t.unit[t.unit >= 0], minlength=top)
        cg = np.bincount(g.unit[g.unit >= 0], minlength=top)
        single = (ct == 1) & (cg == 1)
        where_t = np.full(top, -1, np.int64)
        ok = t.unit >= 0
        where_t[t.unit[ok]] = np.flatnonzero(ok)
        gi = np.flatnonzero((g.unit >= 0) & single[np.maximum(g.unit, 0)])
        ti = where_t[g.unit[gi]]
        # A maternal haplotype has no chrY and a man's paternal haplotype no chrX, yet T2T-CHM13 has both, and the two share
        # stretches (the pseudoautosomal ends). A record of T2T that the other genome ties to hardly at all is not in that
        # genome: its ties are let go, so that what the two chromosomes share is paired with the one the genome has.
        own = np.bincount(t.rec[ok][ct[t.unit[ok]] == 1], minlength=len(t.records))
        tied = np.bincount(t.rec[ti], minlength=len(t.records))
        gone = np.flatnonzero((own >= ABSENT_LEAST) & (tied < ABSENT * own))
        self.absent = [t.records[r] for r in gone]
        self.absent_ties = {t.records[r]: [int(tied[r]), int(own[r])] for r in gone}
        keep = ~np.isin(t.rec[ti], gone)
        return gi[keep], ti[keep]

    def agree(self, a1, b1, a2, b2):
        """Do two ties (array of the other genome, array of T2T) lie about as far apart in both genomes?"""
        if self.tr[b1] != self.tr[b2]:
            return False
        dg, dt = abs(self.gs[a2] - self.gs[a1]), abs(self.ts[b2] - self.ts[b1])
        return abs(dg - dt) <= 0.25 * max(dg, dt) + 200_000

    def supported(self, ties):
        """A run of ties without those that agree with neither neighbour."""
        while True:
            keep = []
            for k, (a, b) in enumerate(ties):
                left = k > 0 and self.agree(*ties[k - 1], a, b)
                right = k + 1 < len(ties) and self.agree(a, b, *ties[k + 1])
                if left or right:
                    keep.append((a, b))
            if len(keep) == len(ties):
                return keep
            ties = keep

    def split(self, ties):
        """A run of ties cut where it passes from one record of T2T to another."""
        out, cur = [], []
        for a, b in ties:
            if cur and self.tr[cur[-1][1]] != self.tr[b]:
                out.append(cur)
                cur = []
            cur.append((a, b))
        if cur:
            out.append(cur)
        return [part for part in out if len(part) >= 2]

    def run_all(self, say=lambda text: None):
        t, g = self.t, self.g
        gi, ti = self.ties()
        self.ties_found = len(gi)
        say(f'{len(gi):,} units that one array of each genome has'
            + ''.join(f'; {r} is not in this genome ({a:,} of its {b:,} arrays with a unit of their own are tied)' for r, (a, b) in self.absent_ties.items()))
        runs = []
        for r in range(len(g.records)):
            lo, hi = np.searchsorted(gi, [g.first[r], g.first[r + 1]])
            if hi - lo < 2:
                continue
            a, b = gi[lo:hi].tolist(), ti[lo:hi].tolist()
            keep, turn = longest_run(b)
            main = self.supported([(a[i], b[i]) for i in keep])
            kept = {pair[0] for pair in main}
            for part in self.split(main):
                runs.append((part, turn, True))
            # ties that fell out of the main run: neighbours among them that keep an order of their own
            rest = [i for i in range(len(a)) if a[i] not in kept]
            group = []
            for i in rest + [None]:
                if group and (i is None or i != group[-1] + 1):
                    if len(group) >= SMALL_RUN:
                        best, way = longest_run([b[j] for j in group])
                        if len(best) >= 0.8 * len(group):
                            for part in self.split(self.supported([(a[group[j]], b[group[j]]) for j in best])):
                                if len(part) >= SMALL_RUN:
                                    runs.append((part, way, False))
                    group = []
                if i is not None:
                    group.append(i)
        self.tied_t = [False] * t.n
        self.tied_g = [False] * g.n
        for part, turn, main in runs:
            for a, b in part:
                self.tied_g[a] = self.tied_t[b] = True
                self.pair(b, a, SAME, turn)
        self.runs = runs
        say(f'{sum(len(p) for p, _, _ in runs):,} ties kept in {len(runs):,} runs, {sum(1 for _, _, m in runs if not m):,} of them short runs out of the main order')
        # the short runs first, so that what lies inside a stretch that is turned round or moved is paired there
        for part, turn, main in sorted(runs, key=lambda run: run[2]):
            self.run(part, turn)
        self.reread_all()

    def alike(self, a, b):
        """Can array a of T2T and array b of the other genome pair as "a unit alike"?

        The other genome's unit was placed on T2T's, or both are in one family; and the two arrays are of one
        scale: their unit lengths are within a quarter of each other, or neither array is over twice the other.
        A family of satellites holds units of many lengths, and a short array inside a long one is not its partner.
        """
        ua, ub = self.tu[a], self.gu[b]
        if ua < 0 or ub < 0 or not (self.root[ub] == ua or (self.family[ua] > 0 and self.family[ua] == self.family[ub])):
            return False
        pa, pb = self.tp[a], self.gp[b]
        if max(pa, pb) <= 1.25 * min(pa, pb):
            return True
        la, lb = self.te[a] - self.ts[a] + 1, self.ge[b] - self.gs[b] + 1
        return 2 * min(la, lb) >= max(la, lb)

    def pair(self, ti, gi, kind, turn):
        self.t_partner[ti], self.g_partner[gi] = gi, ti
        self.t_kind[ti] = self.g_kind[gi] = kind
        self.g_turn[gi] = turn

    # -------------------------------------------------------------- one run of ties
    def run(self, ties, turn):
        t, g = self.t, self.g
        tp, gp = self.t_partner, self.g_partner
        for (g1, t1), (g2, t2) in zip(ties[:-1], ties[1:]):
            A = [i for i in range(min(t1, t2) + 1, max(t1, t2)) if tp[i] < 0]
            B = [i for i in range(g1 + 1, g2) if gp[i] < 0]
            if turn < 0:
                B.reverse()
            lt, rt = (t1, t2) if turn > 0 else (t2, t1)
            lg, rg = (g1, g2) if turn > 0 else (g2, g1)
            self.stretch(A, B, turn, lt, rt, lg, rg)
        # beyond the two ends of the run: as far as the record goes, or to the next tie of another run
        (g1, t1), (g2, t2) = ties[0], ties[-1]
        rec = self.gr[g1]
        first, last = int(g.first[rec]), int(g.first[rec + 1])
        before, lo = [], g1 - 1
        while lo >= first and not self.tied_g[lo]:
            if gp[lo] < 0:
                before.append(lo)
            lo -= 1
        after, hi = [], g2 + 1
        while hi < last and not self.tied_g[hi]:
            if gp[hi] < 0:
                after.append(hi)
            hi += 1
        for B, tie_g, tie_t, low_side in ((before, g1, t1, turn > 0), (after, g2, t2, turn < 0)):
            if not B:
                continue
            # the arrays of T2T on the matching side of the tie, on its record, up to the next tie or REACH arrays
            A, step = [], (-1 if low_side else 1)
            i = tie_t + step
            while 0 <= i < t.n and self.tr[i] == self.tr[tie_t] and not self.tied_t[i] and len(A) < REACH + 2 * len(B):
                if tp[i] < 0:
                    A.append(i)
                i += step
            B = sorted(B, reverse=turn < 0)
            if low_side:
                A.reverse()
                self.stretch(A, B, turn, None, tie_t, None, tie_g)
            else:
                self.stretch(A, B, turn, tie_t, None, tie_g, None)

    def span(self, b, turn):
        """Start and end of an array of the other genome, as it runs when read in T2T's direction."""
        return (self.gs[b], self.ge[b]) if turn > 0 else (-self.ge[b], -self.gs[b])

    def stretch(self, A, B, turn, lt, rt, lg, rg):
        """Pair the arrays of one stretch: A of T2T and B of the other genome, both in T2T's direction, between ties (None: open on that side)."""
        closed = lt is not None and rt is not None
        if not A or not B:
            if closed:
                for a in A:
                    self.t_kind[a] = ALONE
                for b in B:
                    self.g_kind[b], self.g_turn[b] = ALONE, turn
            else:
                for b in B:
                    self.g_turn[b] = turn
            return
        tu, gu = self.tu, self.gu
        ca = Counter(tu[a] for a in A)
        cb = Counter(gu[b] for b in B)
        at_b = {gu[b]: j for j, b in enumerate(B) if gu[b] >= 0 and cb[gu[b]] == 1}
        common = [(i, at_b[tu[a]]) for i, a in enumerate(A) if ca[tu[a]] == 1 and tu[a] in at_b]
        if common:
            ties = [common[k] for k in lis([j for _, j in common])]
            for i, j in ties:
                self.pair(A[i], B[j], SAME, turn)
            edges = [(-1, -1)] + ties + [(len(A), len(B))]
            for (i1, j1), (i2, j2) in zip(edges[:-1], edges[1:]):
                self.stretch(A[i1 + 1:i2], B[j1 + 1:j2], turn,
                             A[i1] if i1 >= 0 else lt, A[i2] if i2 < len(A) else rt,
                             B[j1] if j1 >= 0 else lg, B[j2] if j2 < len(B) else rg)
            return
        if len(A) * len(B) > CELLS:
            self.skipped += 1
            self.skipped_arrays[0] += len(A)
            self.skipped_arrays[1] += len(B)
            for b in B:
                self.g_turn[b] = turn
            return
        # ---- paired in order
        ts, te = self.ts, self.te
        spans = [self.span(b, turn) for b in B]
        left_t = te[lt] if lt is not None else None
        right_t = ts[rt] if rt is not None else None
        left_g = self.span(lg, turn)[1] if lg is not None else None
        right_g = self.span(rg, turn)[0] if rg is not None else None
        slack = None
        if closed:
            span_t, span_g = right_t - left_t, right_g - left_g
            slack = abs(span_g - span_t) + 0.05 * max(span_t, span_g) + 500

        def worth(a, j):
            ua, ub = tu[a], gu[B[j]]
            if ua < 0 or ub < 0:
                return 0.0, 0
            if ua == ub:
                kind, s = SAME, 3.0
            elif self.alike(a, B[j]):
                kind, s = ALIKE, 2.0
            else:
                return 0.0, 0
            best = None
            if left_t is not None:
                da, db = ts[a] - left_t, spans[j][0] - left_g
                d = abs(da - db)
                if d <= (slack if slack is not None else 2000 + 0.1 * max(abs(da), abs(db))):
                    best = d
            if right_t is not None:
                da, db = right_t - te[a], right_g - spans[j][1]
                d = abs(da - db)
                if d <= (slack if slack is not None else 2000 + 0.1 * max(abs(da), abs(db))) and (best is None or d < best):
                    best = d
            if best is None:
                return 0.0, 0
            # two very different lengths: an allele that grew, if the two start or end at the same place to within a unit
            # or two; else, in a stretch full of one kind of unit, more likely a long array and a scrap of another
            la, lb = te[a] - ts[a] + 1, spans[j][1] - spans[j][0] + 1
            if max(la, lb) > 4 * min(la, lb) and best > 100 + 2 * self.tp[a]:
                return 0.0, 0
            # of two possible partners the nearer one in place and in length is the likelier
            return s - 0.5 * min(1.0, best / 2000.0) - 0.9 * (1.0 - min(la, lb) / max(la, lb)), kind

        n, m = len(A), len(B)
        score = [[0.0] * (m + 1) for _ in range(n + 1)]
        took = [[0] * (m + 1) for _ in range(n + 1)]
        for i in range(1, n + 1):
            a = A[i - 1]
            row, up, mark = score[i], score[i - 1], took[i]
            for j in range(1, m + 1):
                best, how = (up[j], 1) if up[j] >= row[j - 1] else (row[j - 1], 2)
                s, kind = worth(a, j - 1)
                if kind and up[j - 1] + s > best:
                    best, how = up[j - 1] + s, 10 + kind
                row[j] = best
                mark[j] = how
        i, j = n, m
        pairs = []
        while i > 0 and j > 0:
            how = took[i][j]
            if how >= 10:
                self.pair(A[i - 1], B[j - 1], how - 10, turn)
                pairs.append((i - 1, j - 1))
                i, j = i - 1, j - 1
            elif how == 1:
                i -= 1
            else:
                j -= 1
        # what found no partner: between two ties every array was looked at; beyond the last tie only those up to the last pair
        if closed:
            a_lo, a_hi, b_lo, b_hi = 0, n, 0, m
        elif not pairs:
            a_lo = a_hi = b_lo = b_hi = 0
        elif lt is None:
            a_lo, a_hi, b_lo, b_hi = pairs[-1][0], n, pairs[-1][1], m
        else:
            a_lo, a_hi, b_lo, b_hi = 0, pairs[0][0] + 1, 0, pairs[0][1] + 1
        for a in A[a_lo:a_hi]:
            if self.t_partner[a] < 0:
                self.t_kind[a] = ALONE
        for b in B:
            self.g_turn[b] = turn
        for b in B[b_lo:b_hi]:
            if self.g_partner[b] < 0:
                self.g_kind[b] = ALONE

    # -------------------------------------------------------------- the same place, read another way
    def reread_all(self):
        """Arrays left with no partner that lie on the same bases as one of the other genome, going by the nearest pair on either side.

        Of the arrays of T2T that an array would lie on, the one it shares most with is taken, counted against the longer of the
        two. Two readings with units that are not alike must hold half of each other; two arrays with the same unit or units alike
        may be one array and a part of it, down to a quarter.
        """
        t = self.t
        ts, te, tr, gs, ge, gr = self.ts, self.te, self.tr, self.gs, self.ge, self.gr
        tu, gu = self.tu, self.gu
        paired = [b for b in range(self.g.n) if self.g_partner[b] >= 0]
        for b in [b for b in range(self.g.n) if self.g_kind[b] == ALONE]:
            at = bisect_left(paired, b)
            best = None                                   # (share of the longer, array of T2T, kind, turn)
            for k in (at - 1, at):
                if not 0 <= k < len(paired):
                    continue
                nb = paired[k]
                if gr[nb] != gr[b] or abs(nb - b) > 50:
                    continue
                na = self.g_partner[nb]
                turn = self.g_turn[nb] or 1
                length = ge[b] - gs[b] + 1
                if turn > 0:
                    starts = (ts[na] + gs[b] - gs[nb], te[na] + gs[b] - ge[nb])
                else:
                    starts = (ts[na] + ge[nb] - ge[b], te[na] + gs[nb] - ge[b])
                for s0 in starts:
                    e0 = s0 + length - 1
                    for a in range(max(0, na - 30), min(t.n, na + 31)):
                        if self.t_kind[a] != ALONE or self.t_partner[a] >= 0 or tr[a] != tr[na]:
                            continue
                        over = min(e0, te[a]) - max(s0, ts[a]) + 1
                        if over <= 0:
                            continue
                        ua, ub = tu[a], gu[b]
                        kind = SAME if ua >= 0 and ua == ub else ALIKE if self.alike(a, b) else REREAD
                        share = over / max(length, te[a] - ts[a] + 1)
                        if share >= (0.5 if kind == REREAD else 0.25) and (best is None or share > best[0]):
                            best = (share, a, kind, turn)
            if best is not None:
                self.pair(best[1], b, best[2], best[3])

    # -------------------------------------------------------------- a place in T2T's coordinates for every array
    def places(self):
        """For each array of the other genome: the record of T2T and the base where its middle lies.

        A paired array lies where its partner does. An unpaired one is carried over from its paired neighbours: its distance from
        the start of the neighbour before it, and from the start of the neighbour after it, is taken to be the same in T2T, and
        the two answers are weighed by which neighbour is nearer. Starts are used, not middles, because one array of megabases
        in one genome can be several arrays in the other, of which only the first is its partner.
        """
        g = self.g
        ts, te, tr, gs, ge, gr = self.ts, self.te, self.tr, self.gs, self.ge, self.gr
        rec = [-1] * g.n
        pos = [-1] * g.n
        paired = []
        for b in range(g.n):
            a = self.g_partner[b]
            if a >= 0:
                rec[b], pos[b] = tr[a], (ts[a] + te[a]) // 2
                paired.append(b)

        def carried(x, nb):
            """Where base x of the other genome falls in T2T, going by the paired array nb."""
            a, turn = self.g_partner[nb], self.g_turn[nb] or 1
            return ts[a] + (x - gs[nb]) if turn > 0 else te[a] - (x - gs[nb])

        for b in range(g.n):
            if self.g_partner[b] >= 0:
                continue
            at = bisect_left(paired, b)
            left = paired[at - 1] if at > 0 and gr[paired[at - 1]] == gr[b] else None
            right = paired[at] if at < len(paired) and gr[paired[at]] == gr[b] else None
            mid = (gs[b] + ge[b]) // 2
            if left is not None and right is not None and rec[left] == rec[right]:
                span = gs[right] - gs[left]
                w = (mid - gs[left]) / span if span > 0 else 0.5
                rec[b], pos[b] = rec[left], max(1, int(round((1 - w) * carried(mid, left) + w * carried(mid, right))))
            else:
                nb = left if left is not None else right
                if nb is None:
                    continue
                rec[b], pos[b] = rec[nb], max(1, carried(mid, nb))
        return np.array(rec, np.int64), np.array(pos, np.int64)


def match(t, g, family, root, say=lambda text: None):
    m = Matcher(t, g, family, root)
    m.run_all(say)
    return m


def write(path, t, g, m):
    """The outcome, in the order of the rows of the two files of arrays."""
    rec, pos = m.places()

    def to_file(values, order, dtype):
        out = np.empty(len(order), dtype)
        out[order] = values
        return out

    g_partner, t_partner = np.array(m.g_partner, np.int64), np.array(m.t_partner, np.int64)
    gp = np.where(g_partner >= 0, t.order[np.maximum(g_partner, 0)], -1)
    tp = np.where(t_partner >= 0, g.order[np.maximum(t_partner, 0)], -1)
    np.savez(path,
             partner=to_file(gp, g.order, np.int32), kind=to_file(np.array(m.g_kind), g.order, np.int8),
             turn=to_file(np.array(m.g_turn), g.order, np.int8),
             t2t_rec=to_file(rec, g.order, np.int16), t2t_pos=to_file(pos, g.order, np.int64),
             of_t2t_partner=to_file(tp, t.order, np.int32), of_t2t_kind=to_file(np.array(m.t_kind), t.order, np.int8),
             t2t_records=np.array(t.records), absent=np.array(m.absent, dtype=str))


def counts(m):
    out = {'arrays': int(m.g.n), 'arrays_of_t2t': int(m.t.n), 'single_units_in_both': int(m.ties_found)}
    for side, kind in (('this_genome', m.g_kind), ('t2t', m.t_kind)):
        tally = Counter(kind)
        out[side] = {KINDS[k]: int(tally.get(k, 0)) for k in range(len(KINDS))}
    out['records_of_t2t_not_in_this_genome'] = m.absent_ties
    out['ties_kept'] = int(sum(len(p) for p, _, _ in m.runs))
    out['runs'] = len(m.runs)
    out['short_runs'] = sum(1 for _, _, main in m.runs if not main)
    out['runs_turned'] = sum(1 for _, turn, _ in m.runs if turn < 0)
    out['stretches_too_large_to_pair'] = m.skipped
    out['arrays_in_those'] = {'t2t': m.skipped_arrays[0], 'this_genome': m.skipped_arrays[1]}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('work', help='the folder the map was built in')
    ap.add_argument('out', help='the folder place_genomes.py wrote to')
    ap.add_argument('t2t', nargs='?', help="the name T2T-CHM13's own arrays were given")
    ap.add_argument('names', nargs='*', help='the genomes to set beside it')
    ap.add_argument('--table', help='in place of the names: the table of genomes (genomes.tsv), T2T-CHM13 first; every genome of it that OUT holds is taken')
    args = ap.parse_args()
    if args.table:
        with open(args.table) as handle:
            listed = [line.split('\t')[0] for line in handle if line.strip() and not line.startswith('#')][1:]
        args.t2t, args.names = listed[0], [name for name in listed[1:] if os.path.exists(os.path.join(args.out, name + '.arrays.npz'))]
    if not args.t2t or not args.names:
        ap.error('name T2T-CHM13 and the genomes to set beside it, or give --table')
    started = time.time()

    def say(text):
        print(f'[{time.time() - started:6.1f} s] {text}', file=sys.stderr, flush=True)

    t = Arrays(os.path.join(args.out, args.t2t + '.arrays.npz'))
    genomes = [(name, Arrays(os.path.join(args.out, name + '.arrays.npz'))) for name in args.names]
    top = max([int(t.unit.max())] + [int(g.unit.max()) for _, g in genomes])
    family, root, _ = unit_tables(args.work, args.out, top)
    summary = {}
    for name, g in genomes:
        say(f'{name}: {g.n:,} arrays on {len(g.records):,} records')
        m = match(t, g, family, root, say)
        write(os.path.join(args.out, name + '.loci.npz'), t, g, m)
        summary[name] = counts(m)
        c = summary[name]
        say(f'{name}: ' + ', '.join(f'{v:,} {k}' for k, v in c['this_genome'].items()))
        say('  T2T: ' + ', '.join(f'{v:,} {k}' for k, v in c['t2t'].items()) + f'; {m.skipped:,} stretches too large to pair in order')
    path = os.path.join(args.out, 'loci.json')
    old = json.load(open(path)) if os.path.exists(path) else {}
    old.update(summary)
    with open(path, 'w') as handle:
        json.dump(old, handle, indent=1)


if __name__ == '__main__':
    main()
