"""Input-only driver. Synthetic labels and official reference files are never loaded."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.expand.precompute import init
from pxrd.expand.sparse import load_refit
from pxrd.library import connect
from pxrd.refit.fit import Scan
from pxrd.refit.rank import rerank, summarize
from pxrd.refit.retrieve import Catalogue, Search, estimate


def read(root):
    records = json.loads((root / "samples.json").read_text())
    ids = [s["sample_id"] for s in records]
    with np.load(root / "profiles.npz") as file:
        if file["sample_ids"].tolist() != ids or len(ids) != len(set(ids)):
            raise ValueError("profile order")
        if not np.allclose(file["two_theta_deg"], np.linspace(5, 90, 8501)) or not all(
            s["wavelength_angstrom"] == WAVELENGTH for s in records
        ):
            raise ValueError("unexpected instrument")
        y = file["profiles"]
    if y.shape != (len(ids), 8501):
        raise ValueError("profile size")
    return ids, [frozenset(s["elements"]) for s in records], y


def startup():
    global db
    db = connect()
    init()


def as_rows(levels):
    return [[item.rows for item in layer] for layer in levels]


def solve(scan, cat, width=16, control=False, retain=False):
    shape, other, seeds = estimate(scan, cat)
    search = Search(scan, cat, shape)
    straight = search.beam(seeds, width=width)
    swapped = search.swap(straight)
    levels = as_rows(swapped)
    result = summarize(scan, cat, rerank(scan, cat, levels, shape))
    result["initial"] = [shape.split, shape.width, other.width]
    if retain:
        result["shortlist"] = levels
    if control:
        white = Search(scan, cat, shape, weighted=False).beam(seeds, width=width)
        result["direct"] = as_rows(straight)
        result["uniform"] = as_rows(white)
    result["precise"] = len(scan.peaks)
    return result


def worker(i):
    start = time.process_time()
    candidates = pool[i]
    cat = Catalogue(bank, candidates, pool.sets(i, candidates, bank), symbols[i])
    result = solve(Scan(observed[i], db), cat, opts.width, opts.control, opts.retain)
    return ids[i], result, round(time.process_time() - start, 5)


def main(args):
    global ids, symbols, observed, pool, bank, opts
    opts = args
    ids, symbols, observed = read(args.inputs)
    indices = list(range(len(ids)))[: args.limit]
    if len(indices) < 1:
        raise ValueError("no samples")
    start = time.monotonic()
    _, _, pool, bank = load_refit(symbols[: len(indices)])
    with args.output.open("x") as f, Pool(args.workers, initializer=startup) as workers:
        cpu = 0
        for n, (sid, result, seconds) in enumerate(workers.imap(worker, indices), 1):
            cpu += seconds
            print(json.dumps([sid, result], allow_nan=False, separators=(",", ":")), file=f)
            if n in (1, 10, 50, len(indices)) or n % 100 == 0:
                f.flush()
                print(
                    n, "wall", round(time.monotonic() - start, 2), "CPU", round(cpu, 2), flush=True
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--width", type=int, default=16, choices=[8, 16, 32])
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--retain", action="store_true")
    parser.add_argument("--control", action="store_true")
    main(parser.parse_args())
