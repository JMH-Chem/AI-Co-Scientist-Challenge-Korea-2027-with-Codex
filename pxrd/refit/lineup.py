"""Register a fixed evaluation order and flag repeated or single-change outputs.

Only prediction files enter the comparison. No score, reference or individual
signature is exported. Protect both the submission and its supporting logs.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

from pxrd.refit.changes import compare, signatures

# Check the primary public and hybrid methods before auxiliary ablations.
RUNS = {
    "P": ("", "_mixed"),
    "FBCA": ("fbca", ""),
    "RM": ("rm", "_gated"),
    "F": ("f", "_contrast_wls"),
    "FCA": ("fca", ""),
    "FB": ("fb", "_balanced"),
    "Q": ("q", "_gated"),
    "RQ": ("rq", "_gated"),
    "M": ("m", "_gated"),
    "C": ("c", ""),
    "FC": ("fc", ""),
    "FCAT": ("fcat", ""),
    "FCAV": ("fcav", ""),
}


# Additional tests have independent eligibility criteria and start only after
# registering the main bank. They must never silently enter its default plan.
PRIMARY = tuple(RUNS)
RUNS.update(
    FBV=("fbv", ""),
    DIVERSE=("diverse", ""),
    DIVERSEWINDOW=("diversewindow", ""),
    SUB=("substitution", ""),
    EXCHANGE=("exchange", ""),
    ANCHOR=("anchor", ""),
    ANCHORWINDOW=("anchorwindow", ""),
    ALEXWINDOW=("alexwindow", ""),
    AXIS=("axis", ""),
    JOINT=("joint", ""),
    ORTHO=("ortho", ""),
    REINDEX=("reindex", ""),
    VARIANTS=("variants", ""),
    RESIDUAL=("residual", ""),
    MARGINAL=("marginal", ""),
    MONO=("mono", ""),
    ABLATION=("ablation", ""),
    FOURIER=("fourier", ""),
    ROOT=("root", ""),
    FISHER=("fisher", ""),
    OVERLAP=("overlap", ""),
    CENTERING=("centering", ""),
    PREFIT=("prefit", ""),
    SHARED=("shared", ""),
    WYCKOFF=("wyckoff", ""),
    PARTITIONS=("partitions", ""),
    BANDS=("bands", ""),
    TILT=("tilt", ""),
    REPLACE=("replace", ""),
    ENSEMBLE=("ensemble", ""),
    SYMPREC=("symprec", ""),
    CONTACT=("contact", ""),
    FINE=("fine", ""),
    BRANCHES=("branches", ""),
    ROUTED=("routed", ""),
    EXCESS=("excess", ""),
    INCLINED=("inclined", ""),
    COMBINED=("combined", ""),
    RECONSIDER=("reconsider", ""),
    COLOR=("color", ""),
    EDIT=("edit", ""),
    REANCHOR=("reanchor", ""),
    PARTNERS=("partners", ""),
    CO=("co_phases", ""),
    REJOIN=("rejoin", ""),
    LAYERS=("layers", ""),
    GNOME=("gnome", ""),
    MC3D=("mc3d", ""),
    MCELL=("mcell", ""),
    WINDOW=("window", ""),
    ORBIT=("orbit", ""),
    VACANCY=("vacancy", ""),
    INTERSTITIAL=("interstitial", ""),
    MPRELAX=("mp_relax", ""),
    MP25=("mp25c", ""),
    NXML=("nomad_extra", ""),
    ANRL=("anrl", ""),
    ORDERED=("ordered", ""),
    SMOOTH=("sm", "_smooth"),
    SMOOTHWINDOW=("smwindow", ""),
    SUPPORT=("sup", "_support"),
    SUPPORTWINDOW=("supwindow", ""),
    DISPERSION=("disp", "_dispersion"),
    DISPERSIONWINDOW=("dispwindow", ""),
    TREND=("trend", "_trend"),
    TRENDWINDOW=("trendwindow", ""),
    VOIGT=("voigt", "_voigt"),
    VOIGTWINDOW=("voigtwindow", ""),
    TEXTURE=("texture", "_texture"),
    TEXTUREWINDOW=("texturewindow", ""),
    RINGS=("rings", "_rings"),
    RINGSWINDOW=("ringswindow", ""),
    SPREAD=("spread", ""),
    POOL=("pool", ""),
    PROTECTED=("protected", ""),
    PRIORITY=("priority", ""),
    ADEQUATE=("adequate", ""),
    POOLSPREAD=("poolspread", ""),
    NOQ=("nomad_oqmd", ""),
    NMP=("nomad_mp", ""),
    VAF=("viva_aflow", ""),
    VNO=("vnomad", ""),
    VCO=("vcollections", ""),
    VCELL=("vcell", ""),
    VWINDOW=("vwindow", ""),
    LMO=("lemat_oqmd", ""),
)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(root, stem, folder):
    manifest = root / "runs" / f"{stem}.sha256"
    if manifest.is_symlink() or not manifest.is_file():
        raise ValueError("missing or linked manifest")
    files = set()
    for line in manifest.read_text().splitlines():
        value, name = line.split("  ", 1)
        rel = Path(name)
        if (
            not re.fullmatch("[0-9a-f]{64}", value)
            or rel.is_absolute()
            or rel in files
            or ".." in rel.parts
            or not (root / rel).is_file()
            or (root / rel).is_symlink()
            or not (root / rel).resolve().is_relative_to(root.resolve())
            or digest(root / rel) != value
        ):
            raise ValueError("invalid frozen file")
        files.add(rel)
    submitted = root / "runs" / folder
    if not submitted.is_dir() or submitted.is_symlink():
        raise ValueError("missing export")
    if any(path.relative_to(root) not in files for path in submitted.rglob("*") if path.is_file()):
        raise ValueError("unregistered file in submission")
    return digest(manifest)


def decide(prior, options):
    """Prefer fixed earlier entries. Ignore redundant scores and tiny changes."""
    accepted = dict(prior)
    result = {}
    for label, record in options.items():
        if label in accepted or not record:
            raise ValueError("duplicate label or missing predictions")
        row = {"action": "score", "total": len(record)}
        if accepted:
            diffs = {name: compare(prev, record) for name, prev in accepted.items()}
            closest = min(diffs, key=lambda k: diffs[k]["changed"])
            d = diffs[closest]
            row.update(closest=closest, **d)
            if d["changed"] == 0:
                row["action"] = "same"
            elif d["changed"] == 1:
                row["action"] = "withhold"
        if row["action"] == "score":
            accepted[label] = record
        result[label] = row
    return result


def exports(root, tag, methods):
    files, records = {}, {}
    if len(methods) != len(set(methods)):
        raise ValueError("repeated method")
    for method in methods:
        suffix, arm = RUNS[method]
        stem = tag + ("1" if tag == "af" and method == "P" else suffix)
        folder = stem + arm
        label = tag + "-" + method
        files[label] = dict(stem=stem, name=folder, sha256=check(root, stem, folder))
        data = signatures(root / "runs" / folder)
        if len(data) != 2000:
            raise ValueError("expected the full development set")
        records[label] = data
    return files, records


def plan(a):
    base = {}
    for path, tag, header in a.prior:
        if tag not in ("af", "n", "extended", "j", "k", "l", "x") or (tag == a.tag and not a.arms):
            raise ValueError("invalid prior catalogue")
        methods = header.split(",")
        if not set(methods).issubset(RUNS):
            raise ValueError("invalid prior methods")
        _, records = exports(Path(path), tag, methods)
        if set(base).intersection(records):
            raise ValueError("repeated prior prediction")
        base.update(records)
    complete = ("P", "WINDOW", "FB", "FBCA", "FBV", "SUB")
    defaults = {"j": ("P", "FBCA"), "k": complete, "l": complete, "x": complete}
    selected = a.arms or defaults.get(a.tag, PRIMARY)
    files, records = exports(a.root, a.tag, selected)
    eligible = decide(base, records)
    return {key: {**files[key], **row} for key, row in eligible.items()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag", choices=["af", "n", "extended", "j", "k", "l", "x"])
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--arms", nargs="+", choices=list(RUNS))
    p.add_argument(
        "--prior", action="append", nargs=3, metavar=("ROOT", "TAG", "ARMS_CSV"), default=[]
    )
    print(json.dumps(plan(p.parse_args()), indent=2))
