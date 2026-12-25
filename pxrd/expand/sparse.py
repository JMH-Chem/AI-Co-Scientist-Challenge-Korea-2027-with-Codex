"""Sparse normalized PXRD queries and input-only chemistry candidate sets."""

import json
import os
from pathlib import Path

import numpy as np
import pxrd_cpu
from scipy.ndimage import gaussian_filter1d

from pxrd.common import STICK as STICK
from pxrd.expand import segments
from pxrd.library import SYMBOL, eligible, masks

INDEX = np.dtype([("offset", "<i8"), ("size", "<i4"), ("group", "<i4")])


class Rows:
    def __init__(self, bank, idx):
        self.bank = bank
        self.idx = idx
        self.spans = bank.spans[idx]

    def __matmul__(self, query):
        q = gaussian_filter1d(np.asarray(query, dtype=np.float32), 5.0, mode="constant")
        return segments.apply(pxrd_cpu.dots, self.bank.data, self.spans, q)

    def __getitem__(self, local):
        return self.bank.dense(self.idx[local])


class SparseBank:
    def __init__(self, *, first_rows=None, mapped=False):
        raw = np.memmap("spans.bin", mode="r", dtype=INDEX)
        prefix = None
        if first_rows is not None:
            if not 1 <= first_rows <= len(raw):
                raise ValueError("invalid public catalogue prefix")
            raw = raw[:first_rows]
            prefix = int(raw["offset"][-1]) + 6 * int(raw["size"][-1])
        if mapped and prefix is None and len(files := segments.paths(Path("."))) > 1:
            self.data = segments.MappedParts(files)
        else:
            self.data = segments.load(prefix_bytes=prefix)
        self.spans = np.column_stack([raw["offset"], raw["size"]])
        self.groups = raw["group"].copy()
        assert self.spans[-1, 0] + 6 * self.spans[-1, 1] <= len(self.data)

    def __getitem__(self, idx):
        return Rows(self, np.asarray(idx))

    def dense(self, idx):
        idx = np.atleast_1d(idx)
        y = np.zeros((len(idx), 4251), dtype="f")
        for v, (offset, n) in zip(y, self.spans[idx]):
            data, start = segments.buffer(self.data, offset, n)
            row = np.frombuffer(data, STICK, count=n, offset=start)
            v[row["bin"]] = row["value"]
        return gaussian_filter1d(y, 5, axis=1, mode="constant")


def bitpair(syms):
    mask = sum(1 << SYMBOL.index(s) for s in syms)
    return mask & ((1 << 64) - 1), mask >> 64


class ElementSets:
    def __init__(self, entries, lookup, pairs):
        self.lo, self.hi = pairs[lookup].T
        self.entries = entries
        self.lookup = lookup

    def __getitem__(self, index):
        return self.entries[self.lookup[index]]

    def __len__(self):
        return len(self.lookup)

    def coverage(self, missing):
        lo, hi = bitpair(missing)
        return np.bitwise_count(self.lo & lo) + np.bitwise_count(self.hi & hi)

    def equal(self, elems):
        lo, hi = bitpair(elems)
        return (self.lo == lo) & (self.hi == hi)

    def __iter__(self):
        return (self.entries[i] for i in self.lookup)


class Pool:
    """Materialize only one sample's row numbers at a time."""

    def __init__(self, groups, syms, elements):
        bits = masks(elements)
        self.labels = syms
        self.pairs = np.asarray([bitpair(s) for s in syms], dtype=np.uint64)
        self.order = np.argsort(groups, kind="stable").astype("i")
        self.end = np.cumsum(np.bincount(groups, minlength=len(syms)))
        self.start = np.r_[0, self.end[:-1]]
        self.lists = [[] for _ in elements]
        for j, s in enumerate(syms):
            mask = eligible(bits, s)
            while mask:
                bit = mask & -mask
                self.lists[bit.bit_length() - 1].append(j)
                mask -= bit

    def counts(self):
        sizes = self.end - self.start
        return [int(sizes[row].sum()) for row in self.lists]

    def __getitem__(self, i):
        groups = self.lists[i]
        if not groups:
            return np.empty(0, dtype="i")
        return np.sort(np.concatenate([self.order[self.start[j] : self.end[j]] for j in groups]))

    def sets(self, i, ids, bank):
        return ElementSets(self.labels, bank.groups[ids], self.pairs)


def load_refit(elements):
    """Share file-backed pages across refits. Set PXRD_MAP_PARTS=0 for a contiguous copy."""
    return load(elements, mapped=os.environ.get("PXRD_MAP_PARTS", "1") == "1")


def load(elements, *, mapped=False):
    bank = SparseBank(mapped=mapped)
    syms = [frozenset(SYMBOL[i] for i in z) for z in json.loads(Path("chemistry.json").read_text())]
    return np.arange(1, len(bank.groups) + 1), None, Pool(bank.groups, syms, elements), bank
