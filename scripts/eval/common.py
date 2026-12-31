#!/usr/bin/env python3
"""What the scripts in scripts/eval share: the genome as arrays, the table of arrays, intervals, and the compiled loops.

Nothing here is run on its own. The scripts take the genome (a FASTA file
with a samtools index beside it), the table tandem.py wrote, and a folder of
their own (WORK) as arguments; no path is written into any of them.

Needs numpy and a C compiler (eval_core.c is compiled on first use and kept
in the same cache folder tandem.py uses).
"""
import csv
import ctypes
import gzip
import hashlib
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
csv.field_size_limit(1 << 30)

_CODES = bytearray([4]) * 256
for _i, _b in enumerate(b'ACGT'):
    _CODES[_b] = _CODES[_b + 32] = _i
_CODES = bytes(_CODES)
LETTERS = np.frombuffer(b'ACGTN', np.uint8)


# ---------------------------------------------------------------- compiled loops

_CORE = None


def core():
    """eval_core.c as a library, built once with the system's C compiler."""
    global _CORE
    if _CORE is not None:
        return _CORE
    src = os.path.join(HERE, 'eval_core.c')
    code = open(src, 'rb').read()
    cc = os.environ.get('CC', 'cc')
    flags = ['-O3', '-shared', '-fPIC']
    tag = hashlib.sha1(code + ' '.join([cc] + flags + [sys.platform, os.uname().machine]).encode()).hexdigest()[:16]
    folders = [os.environ.get('TANDEM_CACHE') or os.path.join(os.environ.get('XDG_CACHE_HOME') or
               os.path.join(os.path.expanduser('~'), '.cache'), 'tandemrepeats'),
               os.path.join(tempfile.gettempdir(), f'tandemrepeats-{os.getuid()}')]
    last = None
    for folder in folders:
        lib = os.path.join(folder, f'eval_core-{tag}.so')
        try:
            if not os.path.exists(lib):
                os.makedirs(folder, mode=0o700, exist_ok=True)
                tmp = f'{lib}.{os.getpid()}.tmp'
                done = subprocess.run([cc, *flags, '-o', tmp, src], capture_output=True, text=True)
                if done.returncode:
                    raise SystemExit(f'{cc} could not build eval_core.c:\n{done.stderr}')
                os.replace(tmp, lib)
            dll = ctypes.CDLL(lib)
        except OSError as error:
            last = error
            continue
        u64 = np.ctypeslib.ndpointer(np.uint64, flags='C_CONTIGUOUS')
        i32 = np.ctypeslib.ndpointer(np.int32, flags='C_CONTIGUOUS')
        u8 = np.ctypeslib.ndpointer(np.uint8, flags='C_CONTIGUOUS')
        long_ = ctypes.c_long
        dll.lag_block.restype = long_
        dll.lag_block.argtypes = [u64, u64, u64, long_, long_, long_, long_, np.ctypeslib.ndpointer(np.int64, flags='C_CONTIGUOUS'),
                                  long_, u64, i32, long_]
        dll.lag_islands_plain.restype = long_
        dll.lag_islands_plain.argtypes = [u8, long_, long_, long_, long_, i32, long_]
        dll.paint.restype = None
        dll.paint.argtypes = [i32, long_, i32, i32, i32, long_]
        dll.count_same.restype = long_
        dll.count_same.argtypes = [u8, long_, long_, long_, long_]
        i64 = np.ctypeslib.ndpointer(np.int64, flags='C_CONTIGUOUS')
        dll.modes.restype = None
        dll.modes.argtypes = [i32, i64, i64, long_, i32, i64, i64, i32]
        dll.word_gaps.restype = None
        dll.word_gaps.argtypes = [u8, long_, ctypes.c_int, long_, i32, i32]
        _CORE = dll
        return dll
    raise SystemExit(f'no folder to keep the compiled loops in: {last}')


# ---------------------------------------------------------------- the genome

def read_fai(fasta):
    """name -> (length, offset of the first base, bases per line, bytes per line), in the file's order."""
    out = {}
    with open(fasta + '.fai') as handle:
        for line in handle:
            name, length, offset, bases, width = line.split('\t')[:5]
            out[name] = (int(length), int(offset), int(bases), int(width))
    return out


def fetch(fasta, fai, name, start=0, end=None):
    """Bases start..end-1 (from 0) of one sequence, as upper-case bytes."""
    length, offset, bases, width = fai[name]
    end = length if end is None else min(end, length)
    start = max(0, start)
    if end <= start:
        return b''
    first = offset + start // bases * width + start % bases
    last = offset + (end - 1) // bases * width + (end - 1) % bases + 1
    with open(fasta, 'rb') as handle:
        handle.seek(first)
        raw = handle.read(last - first)
    return raw.translate(None, b'\r\n').upper()


def codes(seq):
    """Bytes of bases as an array of 0 to 3, with 4 for anything else."""
    return np.frombuffer(seq.translate(_CODES), np.uint8)


def text(code):
    """The reverse of codes(): an array of 0 to 4 as a str of ACGTN."""
    return LETTERS[code].tobytes().decode()


def chrom_codes(work, fasta, fai, name):
    """One whole sequence as codes, kept in WORK/codes so that it is read from the FASTA file only once."""
    folder = os.path.join(work, 'codes')
    path = os.path.join(folder, name + '.u8')
    if not os.path.exists(path):
        os.makedirs(folder, exist_ok=True)
        code = codes(fetch(fasta, fai, name))
        tmp = f'{path}.{os.getpid()}.tmp'
        code.tofile(tmp)
        os.replace(tmp, path)
    return np.memmap(path, np.uint8, 'r')


def planes(code):
    """Three bit planes of a sequence of codes, one bit per base and lowest bit first, each with four spare words."""
    words = (len(code) + 63) // 64 + 4

    def plane(bits):
        out = np.zeros(words, np.uint64)
        packed = np.packbits(bits, bitorder='little')
        out.view(np.uint8)[:len(packed)] = packed
        return out
    return plane((code >> 1) & 1 & (code < 4)), plane(code & 1 & (code < 4)), plane(code < 4)


def chrom_planes(work, fasta, fai, name):
    """The three bit planes of one whole sequence, kept in WORK/planes."""
    folder = os.path.join(work, 'planes')
    paths = [os.path.join(folder, f'{name}.{part}.u64') for part in ('hi', 'lo', 'ok')]
    if not all(os.path.exists(p) for p in paths):
        os.makedirs(folder, exist_ok=True)
        for path, plane in zip(paths, planes(np.asarray(chrom_codes(work, fasta, fai, name)))):
            tmp = f'{path}.{os.getpid()}.tmp'
            plane.tofile(tmp)
            os.replace(tmp, path)
    return [np.fromfile(p, np.uint64) for p in paths]


# ---------------------------------------------------------------- tables

def read_arrays(path, keep=()):
    """The table tandem.py wrote, as a dict of columns.

    name is a list of str; start (from 0), end (one past the last), period,
    copies, identity, score and sharp are numpy arrays; notes is a list of
    str. Any further column named in keep comes as a list of str.
    """
    cols = {k: [] for k in ('name', 'start', 'end', 'period', 'copies', 'identity', 'score', 'sharp', 'notes', *keep)}
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt', newline='') as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            cols['name'].append(r['name'])
            cols['start'].append(int(r['start']) - 1)
            cols['end'].append(int(r['end']))
            cols['period'].append(int(r['period']))
            cols['copies'].append(float(r['copies']))
            cols['identity'].append(float(r['identity']))
            cols['score'].append(int(r['score']))
            cols['sharp'].append(r['bounds'] == 'sharp')
            cols['notes'].append(r['notes'])
            for k in keep:
                cols[k].append(r[k])
    for k, kind in (('start', np.int64), ('end', np.int64), ('period', np.int64), ('copies', float),
                    ('identity', float), ('score', np.int64), ('sharp', bool)):
        cols[k] = np.array(cols[k], kind)
    return cols


def by_name(cols):
    """name -> indices of its rows, in the table's order."""
    out = {}
    for i, name in enumerate(cols['name']):
        out.setdefault(name, []).append(i)
    return {k: np.array(v) for k, v in out.items()}


def read_track(folder, kind, name):
    """One track of one sequence as the map's tracks.py wrote it (TRACKS/kind.name.tsv.gz): a list of dicts, or [] if absent."""
    path = os.path.join(folder, f'{kind}.{name}.tsv.gz')
    if not os.path.exists(path):
        return []
    with gzip.open(path, 'rt', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


# ---------------------------------------------------------------- intervals

def union(starts, ends):
    """Intervals put together where they touch or overlap: sorted starts and ends (end excluded)."""
    starts, ends = np.asarray(starts, np.int64), np.asarray(ends, np.int64)
    if not len(starts):
        return starts, ends
    order = np.argsort(starts, kind='stable')
    s, e = starts[order], ends[order]
    reach = np.maximum.accumulate(e)
    first = np.flatnonzero(np.r_[True, s[1:] > reach[:-1]])
    return s[first], np.r_[reach[first[1:] - 1], reach[-1]]


def mask_of(n, starts, ends):
    """A bool array of n bases, True inside any of the intervals."""
    edge = np.zeros(n + 1, np.int32)
    np.add.at(edge, np.clip(starts, 0, n), 1)
    np.add.at(edge, np.clip(ends, 0, n), -1)
    return np.cumsum(edge[:-1]) > 0


def runs_of(mask):
    """Starts and ends (end excluded) of the runs of True in a bool array."""
    if not len(mask):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    d = np.diff(np.r_[False, mask, False].astype(np.int8))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


def mb(bases):
    return f'{bases / 1e6:,.2f} Mb'
