"""Reorder observations and change every ID. No answers or scores are used."""

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

import numpy as np

from pxrd.refit import changes, forward
from pxrd.refit.lineup import digest
from pxrd.refit.report import TOTAL, unique

BATCH = 500
PARTS = range(TOTAL // BATCH)
SEED = 20780515
FILES = ("samples.json", "profiles.npz")
ARMS = {
    "jbands": "56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859",
    "jrouted": "63c17165e8b587cbca85b9861a2f422df9bab22c9eb71509d438ab376021c7f1",
}
EXPORTS = {
    "predict.log",
    "forward.sha256",
    *(f"forward-{name}.sha256" for name in ("ensemble", "branches", "routed")),
    *(f"j/runs/{name}.sha256" for name in ARMS),
    *(f"j/{name}.zip" for name in ARMS),
}
DRAWS = {f"{i}/inputs/{name}" for i in PARTS for name in FILES}


def arrange(n):
    order = np.random.Generator(np.random.PCG64(SEED)).permutation(n)
    return [(int(i), f"blind-{j:06d}") for j, i in enumerate(order)]


def source(original):
    from pxrd.refit.curves import INPUTS

    if any(digest(original / k) != h for k, h in INPUTS.items()):
        raise ValueError("unexpected original observations")
    records, angles, y = forward.read(original)
    if len(records) != TOTAL or TOTAL != BATCH * len(PARTS):
        raise ValueError("incomplete observation panel")
    ids = {row["sample_id"] for row in records}
    order = arrange(TOTAL)
    if not ids.isdisjoint(key for _, key in order):
        raise ValueError("cannot reuse original IDs")
    return records, angles, y, order


def chunk(records, y, group):
    return [dict(records[i], sample_id=s) for i, s in group], y[[i for i, _ in group]]


def draw(original, root):
    records, angles, y, order = source(original)
    root.mkdir()
    for i in PARTS:
        folder = root / str(i) / "inputs"
        folder.mkdir(parents=True)
        rows, profiles = chunk(records, y, order[i * BATCH : (i + 1) * BATCH])
        (folder / FILES[0]).write_text(json.dumps(rows) + "\n")
        np.savez_compressed(
            folder / FILES[1],
            sample_ids=[s["sample_id"] for s in rows],
            two_theta_deg=angles,
            profiles=profiles,
        )
        forward.read(folder)
    seal = root / "draw.sha256"
    with seal.open("x") as f:
        for name in sorted(DRAWS):
            print(digest(root / name), name, sep="  ", file=f)
    return digest(seal)


def check(path, pin, names):
    if path.is_symlink() or digest(path) != pin:
        raise ValueError("unexpected manifest")
    items = unique([tuple(s.split("  ", 1)[::-1]) for s in path.read_text().splitlines()])
    if set(items) != names:
        raise ValueError("unexpected files")
    for name, h in items.items():
        file = path.parent / name
        if file.is_symlink() or file.resolve() != path.parent.resolve() / name or digest(file) != h:
            raise ValueError("changed batch file")


def inputs(folder):
    lines = (folder / "forward.sha256").read_text().splitlines()
    for name in FILES:
        key = "inputs/" + name
        if [line for line in lines if line.endswith("  " + key)] != [
            digest(folder / key) + "  " + key
        ]:
            raise ValueError("forward pass did not use the registered observations")
    events = (folder / "predict.log").read_text()
    if "PXRD_AUDIT_ACTIVE" not in events or re.search(
        r"PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)", events
    ):
        raise ValueError("access audit failed")
    return events.count("PXRD_AUDIT_ACTIVE")


def predict(root, pin, part, bank, public, jobs):
    """Retain compact evidence, releasing only our own temporary search products."""
    check(root / "draw.sha256", pin, DRAWS)
    folder = root / str(part)
    if set(folder.iterdir()) != {folder / "inputs"}:
        raise FileExistsError("old predictions in batch")
    script = Path(__file__).resolve().parents[2] / "scripts/predict_j.sh"
    with tempfile.TemporaryDirectory(dir=root, prefix="batch-") as scratch:
        work = Path(scratch).resolve() / "fresh"
        command = ["bash", script, bank, public, folder / "inputs", work, str(jobs), "routed"]
        try:
            subprocess.run(command, check=True)
        except subprocess.CalledProcessError:
            if (work / "predict.log").is_file():
                shutil.copyfile(work / "predict.log", folder / "failed.log")
            raise
        result = digest(work / "export.sha256")
        check(work / "export.sha256", result, EXPORTS)
        check(root / "draw.sha256", pin, DRAWS)
        for name in sorted(EXPORTS):
            target = folder / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(work / name, target)
        inputs(folder)
        shutil.copyfile(work / "export.sha256", folder / "export.sha256")
        check(folder / "export.sha256", result, EXPORTS)
        return result


def signatures(path):
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        if sum(item.file_size for item in z.infolist()) > 256 << 20 or len(set(names)) != len(
            names
        ):
            raise ValueError("invalid archive")
        submitted = json.loads(z.read("predictions.json"), object_pairs_hook=unique)
        if not isinstance(submitted, dict) or not submitted:
            raise ValueError("empty predictions")
        cifs = {}
        result = {}
        for key, phases in submitted.items():
            if not isinstance(phases, list) or not 1 <= len(phases) <= 4:
                raise ValueError("invalid phase count")
            for f in phases:
                if not re.fullmatch(r"cifs/(?:union|indexed)_[0-9]+[.]cif", f):
                    raise ValueError("unexpected CIF path")
                if f not in cifs:
                    raw = z.read(f)
                    if not raw:
                        raise ValueError("empty CIF")
                    cifs[f] = hashlib.sha256(raw).digest()
            result[key] = tuple(sorted(cifs[f] for f in phases))
        if set(names) != {"predictions.json", *cifs}:
            raise ValueError("unused files")
        return result


def compare(root, pin, original, frozen, exports):
    check(root / "draw.sha256", pin, DRAWS)
    records, angles, y, order = source(original)
    restored = {name: {} for name in ARMS}
    events = []
    for i, export in zip(PARTS, exports, strict=True):
        folder = root / str(i)
        check(folder / "export.sha256", export, EXPORTS)
        events.append(inputs(folder))
        group = order[i * BATCH : (i + 1) * BATCH]
        rows, profiles = chunk(records, y, group)
        data, x, batch = forward.read(folder / "inputs")
        if rows != data or any(
            a.dtype != b.dtype or a.tobytes() != b.tobytes()
            for a, b in ((angles, x), (profiles, batch))
        ):
            raise ValueError("changed observations")
        for name in ARMS:
            pred = signatures(folder / "j" / (name + ".zip"))
            if pred.keys() != {sid for _, sid in group}:
                raise ValueError("missing or extra predictions")
            for idx, sid in group:
                restored[name][records[idx]["sample_id"]] = pred[sid]
    report = {}
    for arm, h in ARMS.items():
        path = frozen / (arm + ".zip")
        if digest(path) != h:
            raise ValueError("unregistered comparison archive")
        baseline = signatures(path)
        report[arm] = changes.compare(baseline, restored[arm]) | {
            "phases": sum(map(len, restored[arm].values()))
        }
    return dict(draw=pin, exports=exports, starts=events, comparison=report)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="command", required=True)
    first = commands.add_parser("draw")
    first.add_argument("original", type=Path)
    first.add_argument("root", type=Path)
    second = commands.add_parser("predict")
    third = commands.add_parser("compare")
    for command in (second, third):
        command.add_argument("root", type=Path)
        command.add_argument("pin")
    second.add_argument("batch", type=int, choices=PARTS)
    second.add_argument("bank", type=Path)
    second.add_argument("public", type=Path)
    second.add_argument("workers", type=int)
    third.add_argument("original", type=Path)
    third.add_argument("frozen", type=Path)
    third.add_argument("exports", nargs=len(PARTS))
    a = p.parse_args()
    if a.command == "draw":
        print(draw(a.original, a.root))
    elif a.command == "predict":
        print(predict(a.root, a.pin, a.batch, a.bank, a.public, a.workers))
    else:
        print(json.dumps(compare(a.root, a.pin, a.original, a.frozen, a.exports), indent=2))
