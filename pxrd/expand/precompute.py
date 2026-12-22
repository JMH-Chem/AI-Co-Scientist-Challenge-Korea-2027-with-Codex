"""Canonicalize decorated cells and compute normalized sparse diffraction sticks."""

import argparse
import hashlib
import sqlite3
import struct
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pxrd_cpu

from pxrd.expand.import_db import SOURCES
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL


def init():
    params = np.zeros((119, 4, 2))
    for i, symbol in enumerate(SYMBOL):
        if symbol in ATOMIC_SCATTERING_PARAMS:
            params[i] = ATOMIC_SCATTERING_PARAMS[symbol]
    pxrd_cpu.init(params)


def prepare(name):
    stage = Path("staging")
    output = stage / (name + ".lines")
    if output.is_file():
        return
    source = stage / (name + ".db")
    if not source.is_file():
        raise FileNotFoundError(source)
    temp = output.with_suffix(".pending")
    t = time.monotonic()
    db = sqlite3.connect("file:" + str(source) + "?mode=ro&immutable=1", uri=True)
    with temp.open("wb", buffering=2**20) as dst:
        for z, frac, cell in db.execute("select z,frac,lat from parts order by rowid"):
            signature = hashlib.blake2b(pxrd_cpu.canonical(z, frac, cell), digest_size=16).digest()
            sticks = pxrd_cpu.pattern(z, frac, cell)
            dst.write(signature + struct.pack("<H", len(sticks) // 6) + sticks)
    temp.replace(output)
    print(name, output.stat().st_size, round(time.monotonic() - t, 1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("sources", nargs="*", default=SOURCES)
    args = parser.parse_args()
    init()
    with Pool(args.workers, initializer=init) as pool:
        list(pool.imap_unordered(prepare, args.sources))
