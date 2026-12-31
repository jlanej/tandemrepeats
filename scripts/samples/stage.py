#!/usr/bin/env python3
"""The map of T2T-CHM13 as a fixed stage on which other genomes are placed.

Nothing here lays anything out, and no mark of the map moves. A unit of
another genome is placed as scripts/map/place.py places one: if the map has
that very unit it is the same mark; if not, its nearest units by word make-up
are found by going through every unit of the map, it is laid base against
base along each, and it is "alike" (0.8 or more, with the family most of its
links go to and the place of the most alike unit of that family) or has "no
relative".

Stage is place.py's own Map with two things added, neither of which changes
an answer:

  speed     the search for a unit's nearest goes through the units of a batch
            on several threads at once. It gives the lists place.py gives
            (place_genomes.py --check counts how often).
  removal   units can be taken off the stage, as if the map had never had
            them, so that the placing can be tested on units whose family is
            known.

Needs numpy and a C compiler, and about 5 GB of memory, as place.py does.
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'map'))
import place as P  # noqa: E402
from features import canonical, word_matrix  # noqa: E402,F401

BATCH = 512            # units whose nearest are looked for at one time


class Stage(P.Map):
    def __init__(self, work, say=lambda text: None, threads=None):
        super().__init__(work, say)
        # A product below is held in single precision and place.py sets it beside a threshold held in double.
        # For a single-precision r and a double t, r > t exactly when r > the largest single-precision number
        # that is not above t; so that number is kept, and the comparison stays in single precision.
        low = self.dot_k.astype(np.float32)
        over = low.astype(np.float64) > self.dot_k
        low[over] = np.nextafter(low[over], np.float32(-np.inf))
        self.dot_k32 = low
        self.removed = None
        self.threads = ThreadPoolExecutor(threads or max(1, (os.cpu_count() or 2) - 2))

    def remove(self, units):
        """Take these units off the stage: they are no longer found, by name or as anyone's neighbour."""
        gone = set(int(u) for u in units)
        self.removed = np.array(sorted(gone), np.int64)
        self.index = {s: i for s, i in self.index.items() if i not in gone}

    def nearest(self, seqs, exclude=None):
        """As place.py's own: for each sequence its nearest units by word make-up and those that would count it among theirs."""
        out = []
        k, n = self.k, len(self.units)
        for at in range(0, len(seqs), BATCH):
            words, _ = word_matrix(seqs[at:at + BATCH])
            dots = words @ self.x.T
            if self.removed is not None and len(self.removed):
                dots[:, self.removed] = -1.0
            if exclude is not None:
                for r in range(len(words)):
                    if exclude[at + r] >= 0:
                        dots[r, exclude[at + r]] = -1.0

            def one(r):
                row = dots[r]
                top = np.argpartition(row, n - k)[-k:]
                back = np.flatnonzero(row > self.dot_k32)
                if len(back) > P.REVERSE:
                    back = back[np.argpartition(row[back], len(back) - P.REVERSE)[-P.REVERSE:]]
                both = np.union1d(top, back)
                return both[np.argsort(-row[both], kind='stable')].tolist()

            out.extend(self.threads.map(one, range(len(words))))
        return out

    def close(self):
        self.threads.shutdown()
        if self.pool is not None:
            self.pool.close()
            self.pool = None
