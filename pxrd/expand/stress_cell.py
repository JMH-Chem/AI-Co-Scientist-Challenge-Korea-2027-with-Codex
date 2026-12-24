"""Make a synthetic-only control by changing public AFLOW-1 cell lengths.

The order and coordinates of the released structures are preserved. The new
table contains no observed patterns, matching results or validation labels.
Never include this synthetic control in the real structure bank.
"""

import argparse
import sqlite3
from pathlib import Path

import numpy as np

SEED = 20480131


def perturbations(n):
    rng = np.random.default_rng(SEED)
    return rng.choice([-1, 1], size=n) * rng.uniform(0.012, 0.032, size=n)


def build(folder):
    source = folder / "aflow1.db"
    out = folder / "stress_aflow1.db"
    pending = out.with_suffix(".part")
    if out.exists() or out.with_suffix(".lines").exists() or pending.exists():
        raise FileExistsError("control already exists or needs inspection")
    public = sqlite3.connect(source.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    target = sqlite3.connect(pending)
    try:
        n = public.execute("select count(*) from parts").fetchone()[0]
        if n == 0:
            raise ValueError("empty public control")
        offsets = perturbations(n)
        target.execute("create table parts(label text, z blob, frac blob, lat blob)")
        rows = public.execute("select label,z,frac,lat from parts order by rowid")
        for (label, z, f, cell), offset in zip(rows, offsets, strict=True):
            new = (1 + offset) * np.frombuffer(cell, "<f8").reshape(3, 3)
            target.execute(
                "insert into parts values(?,?,?,?)",
                ("synthetic-" + label, z, f, new.astype("<f8").tobytes()),
            )
        target.commit()
    finally:
        target.close()
        public.close()
    pending.replace(out)
    print(n, "synthetic controls", "seed", SEED)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    build(p.parse_args().folder)
