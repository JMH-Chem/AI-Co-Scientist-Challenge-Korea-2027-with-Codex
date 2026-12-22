"""Rerank shortlists via Dara's STR converter, instrument profile and BGMN refinement."""

import json
import os
import signal
from multiprocessing import Pool
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from dara.refine import BGMNWorker, cif2str, generate_control_file, get_result
from pymatgen.io.cif import CifWriter

from pxrd.common import WAVELENGTH
from pxrd.library import connect, get_structure
from pxrd.select import write_submission


def timeout_handler(*_):
    raise TimeoutError("BGMN exceeded 10 s")


def setup():
    global engine, db
    signal.signal(signal.SIGALRM, timeout_handler)
    engine = BGMNWorker()
    db = connect()


def refine(root, xy, keys):
    root.mkdir()
    paths = []
    for key in keys:
        cif = root / f"M{key}.cif"
        CifWriter(get_structure(db, key)).write_file(cif)
        paths.append(
            cif2str(
                cif, working_dir=root, lattice_range="fixed", k1="fixed", k2="fixed", b1="fixed"
            )
        )
    ctrl = generate_control_file(
        xy,
        paths,
        "Aeris-fds-Pixcel1d-Medipix3",
        working_dir=root,
        wavelength=WAVELENGTH / 10,
        wmin=8.0,
        wmax=50.0,
        eps2=0.0,
        n_threads=1,
    )
    signal.alarm(10)
    try:
        engine.run_refinement_cmd(ctrl)
    finally:
        signal.alarm(0)
    # Skip only optional residual peak annotation (incompatible with NumPy 2.5).
    result = get_result(ctrl)
    rwp = result.lst_data.rwp
    weights = result.get_phase_weights()
    fractions = np.array([weights[f"M{k}"] for k in keys])
    if not (np.isfinite(fractions).all() and np.isfinite(rwp) and rwp > 0):
        raise ValueError("Invalid fit")
    return dict(rwp=float(rwp), weights=fractions.tolist())


def process(task):
    sid, xy_values, proposals = task
    fits = []
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        xy = root / "obs.xy"
        np.savetxt(xy, xy_values, fmt="%.5f")
        for j, keys in enumerate(proposals):
            try:
                fits.append(refine(root / str(j), xy, keys))
            except Exception as error:  # noqa: BLE001 - isolate and log each external fit
                fits.append({"error": type(error).__name__ + ": " + str(error)[:240]})
    return sid, fits


def choose(proposals, fits):
    valid = [i for i, fit in enumerate(fits) if "rwp" in fit]
    if not valid:
        return proposals[0]
    j = min(valid, key=lambda i: fits[i]["rwp"])
    keep = [k for k, f in zip(proposals[j], fits[j]["weights"]) if f >= 0.005]
    return keep or proposals[j]


def run():
    proposals = json.loads(Path("proposals.json").read_text())
    with np.load("pxrd-challenge/inputs/profiles.npz") as z:
        ids, xx, yy = z["sample_ids"].tolist(), z["two_theta_deg"][::6], z["profiles"][:, ::6]
    log = Path("refinements.jsonl")
    fits = dict(map(json.loads, log.read_text().splitlines())) if log.exists() else {}
    tasks = (
        (sid, np.column_stack((xx, 1 + 10000 * y)), proposals[sid])
        for sid, y in zip(ids, yy)
        if sid in proposals and sid not in fits
    )
    start = monotonic()
    with Pool(int(os.environ.get("JOBS", "4")), initializer=setup) as pool, log.open("a") as f:
        for sid, row in pool.imap_unordered(process, tasks):
            print(json.dumps([sid, row]), file=f, flush=True)
            fits[sid] = row
            if len(fits) % 50 == 0:
                print(len(fits), round(monotonic() - start, 1), flush=True)
    selected = {sid: choose(row, fits[sid]) for sid, row in proposals.items()}
    write_submission("dara", selected)


if __name__ == "__main__":
    run()
