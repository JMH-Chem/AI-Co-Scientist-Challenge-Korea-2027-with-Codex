"""Residual search of an additional public shard with its original coordinates.

This small supplementary search can be applied after freezing a large bank.
It does not add the materials to the initial mixture search. The original CIF
geometry is retained, with no fit to the source's cell or internal coordinates.
"""

import copy
import hashlib
import re
import sqlite3
import struct
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import pxrd_cpu

from pxrd.library import SYMBOL
from pxrd.prototypes.substitute import Model, Substitution
from pxrd.refit.profile import adjoint
from pxrd.refit.strain import Conditional
from pxrd.search.beam import project_blocks


@lru_cache(maxsize=16)
def connection(path):
    # Called in workers only. The immutable public SQLite file is not
    # inherited with a live transaction across a worker fork.
    return sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)


def offsets(blob, rows):
    """Each line record is preceded by a 16-byte signature and uint16 length."""
    table = np.empty((rows, 2), dtype="<i8")
    start = 0
    for row in range(rows):
        if start + 18 > len(blob):
            raise ValueError("incomplete public header")
        n = struct.unpack_from("<H", blob, start + 16)[0]
        table[row] = start + 18, n
        start += 18 + 6 * n
    if start != len(blob):
        raise ValueError("public rows and diffraction lines disagree")
    table.flags.writeable = False
    return table


class Shard:
    def __init__(self, path):
        if not re.fullmatch(r"[a-z0-9_]+", path.name):
            raise ValueError("expected public shard prefix")
        self.path = path.with_suffix(".db")
        data = path.with_suffix(".lines")
        if not self.path.is_file() or not data.is_file():
            raise FileNotFoundError(path)
        self.data = np.memmap(data, dtype="u1", mode="r")
        groups = defaultdict(list)
        db = sqlite3.connect(self.path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
        try:
            n = db.execute("select count(*) from parts").fetchone()[0]
            self.spans = offsets(self.data, n)
            for i, (row, z) in enumerate(db.execute("select rowid,z from parts order by rowid")):
                if row != i + 1:
                    raise ValueError("expected consecutive public rows")
                if self.spans[i, 1] > 0:
                    groups[tuple(sorted(set(z)))].append(i)
        finally:
            db.close()
        self.groups = {k: np.array(v, dtype=int) for k, v in groups.items()}

    def candidates(self, elements, probes, limit=12):
        rows = self.groups.get(elements)
        if rows is None:
            return []
        values = project_blocks(self.data, self.spans[rows], probes)
        selected = set()
        for col in values.T:
            for j in np.argsort(-col, kind="stable")[:limit]:
                if col[j] <= 0:
                    break
                selected.add(int(rows[j]))
        return sorted(selected)

    def cell(self, row):
        record = (
            connection(self.path)
            .execute("select z,frac,lat from parts where rowid=?", (int(row) + 1,))
            .fetchone()
        )
        pos = int(self.spans[row, 0])
        if (
            not record
            or hashlib.blake2b(pxrd_cpu.canonical(*record), digest_size=16).digest()
            != self.data[pos - 18 : pos - 2].tobytes()
        ):
            raise ValueError("public coordinates do not match diffraction header")
        z, frac, lat = record
        model = Model(
            np.frombuffer(z, "u1"),
            np.frombuffer(frac, "<f8").reshape(-1, 3),
            Substitution("public-" + self.path.stem),
        )
        return model, np.frombuffer(lat, "<f8").reshape(3, 3)


def initialize(files):
    global banks
    if not files or len(set(files)) != len(files):
        raise ValueError("distinct public shards required")
    banks = [Shard(Path(path)) for path in files]


def probes(co):
    root = co.scan.full.root
    y = np.stack((co.resid * root, co.resid / root))
    x = y[:, ::2].copy()
    x[:, :-1] += 0.5 * y[:, 1::2]
    x[:, 1:] += 0.5 * y[:, 1::2]
    return adjoint(x, co.shape).T


def search(scan, parents, shape, elements):
    target = tuple(sorted(SYMBOL.index(s) for s in elements))
    available = [bank for bank in banks if target in bank.groups]
    if not available:
        return None
    co = Conditional(scan, parents, shape)
    query = probes(co)
    trials = []
    for bank in available:
        for row in bank.candidates(target, query):
            model, cell = bank.cell(row)
            if model.z != target:
                raise ValueError("unexpected public chemical support")
            lines = pxrd_cpu.bragg(*model.vectors(cell), 0.0)
            if len(lines):
                trials.append((co.gain(lines, 0), model, cell, lines))
    best = None
    for _, model, cell, lines in sorted(trials, key=lambda item: -item[0])[:5]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: lines}
        rows = (-1, *parents)
        fit = view.fit(rows, view.refine(rows, shape))
        if fit.active and (best is None or fit.dev < best[0].dev):
            best = fit, model, cell.tolist()
    return best
