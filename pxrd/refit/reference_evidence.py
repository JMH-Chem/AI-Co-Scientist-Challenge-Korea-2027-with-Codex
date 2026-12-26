"""Aggregate reference-phase recovery after the entire official comparison.

Do not use this for ranking. All response fits, assignments and verdicts stay
in memory. The public output has counts only, never a row for a measurement.
"""

import argparse
import io
import json
import math
import sys
import zipfile
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.refit import curves, kit, partial, report, retry_grade, retry_pack, run
from pxrd.refit.dependence import BANDS, official_data

BANDS_ZIP = "56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859"
PAIRS = (
    ("B40", "A"),
    ("B80", "B40"),
    ("D40", "B40"),
    ("D80", "B80"),
    ("D80", "D40"),
    ("D40", "D0"),
    ("C40", "C0"),
    ("W80", "U80"),
)
INACTIVE = 1e-6


def read_forecast(raw, ids):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        rows = json.loads(z.read("predictions.json"), object_pairs_hook=report.unique)
        if set(rows) != set(ids):
            raise ValueError("wrong forecast population")
        items = {
            name: z.read(name).decode("utf-8")
            for name in z.namelist()
            if name != "predictions.json"
        }
        return {key: tuple(items[name] for name in rr) for key, rr in rows.items()}


def predictions(assets, ids, leader, pin):
    forecasts = {}
    for filename, digest, methods in [
        ("pxrd-retry-submissions.zip", retry_grade.ARCHIVE, retry_pack.ARMS),
        ("pxrd-feature-controls.zip", retry_grade.CONTROL_ARCHIVE, retry_pack.CONTROLS),
    ]:
        path = assets / filename
        if retry_grade.file_hash(path) != digest:
            raise ValueError("unregistered set of retry ZIPs")
        with zipfile.ZipFile(path) as outer:
            for method in methods:
                raw = outer.read(retry_pack.member(method))
                with zipfile.ZipFile(io.BytesIO(raw)) as inner:
                    retry_pack.validate(inner)
                forecasts[method] = read_forecast(raw, ids)
    for method, digest in [(BANDS, BANDS_ZIP), (leader, pin)]:
        bank, name = method.lower().split(" · ")
        stem = bank + name
        folder = Path(bank + "db")
        raw = (assets / f"pxrd-{stem.upper()}-dev.zip").read_bytes()
        if kit.sha(raw) != digest:
            raise ValueError("unregistered late ZIP")
        kit.forecast(raw, (folder / "runs" / (stem + ".sha256")).read_text(), stem)
        forecasts[method] = read_forecast(raw, ids)
    return forecasts


def start():
    curves.init()
    audit.matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)


def assign(references, guesses, verdicts):
    """Reuse repeated CIF comparisons; retain every repeated row and column."""
    targets = [Structure.from_str(raw, fmt="cif") for raw in references]
    candidates = {raw for files in guesses.values() for raw in files}
    cache = {}
    for raw in candidates:
        crystal = Structure.from_str(raw, fmt="cif")
        cache[raw] = [partial.match(s, crystal) for s in targets]
    if guesses.keys() != verdicts.keys():
        raise ValueError("different forecast and verdict columns")
    definite, uncertain = {}, {}
    for method, files in guesses.items():
        matrix = list(zip(*(cache[f] for f in files)))
        total, certain, possible = partial.matching(matrix)
        if (len(targets) == len(files) == total) != verdicts[method]:
            raise ValueError("one-to-one matching inconsistent with official verdict")
        definite[method] = certain
        uncertain[method] = possible - certain
    return [set(s.symbol_set) for s in targets], definite, uncertain


def compare_fit(reference, submitted):
    diff = submitted - reference
    if min(reference, submitted) < 0 or not math.isfinite(diff):
        raise ValueError("invalid profile fit")
    tag = "reference" if diff > 1e-6 else "submission" if diff < -1e-6 else "tie"
    return Counter(
        n=1, **{tag: 1}, large_reference=int(diff > 0.01), large_submission=int(diff < -0.01)
    )


def strata(record, elements):
    """Return exclusive core strata and additional, overlapping diagnostics."""
    a = record["amplitudes"]
    evidence = record["drops"]
    n = len(a)
    if not 1 <= n <= 4 or not len(evidence) == len(elements) == n or not all(elements):
        raise ValueError("missing phase data")
    if not all(math.isfinite(x) and x >= 0 for x in a):
        raise ValueError("invalid intensity estimate")
    top = max(a)
    rows = []
    for i, (amp, e) in enumerate(zip(a, evidence)):
        tags = ["all", f"n{n}"]
        if not all(math.isfinite(e[k]) for k in ("delta", "outside")):
            raise ValueError("invalid leave-one-out evidence")
        if amp <= INACTIVE:
            tags.append("inactive")
        if e["delta"] <= 0:
            tags.append("nonpositive")
        if n == 1:
            tags.append("single")
        else:
            tags.append("multi")
            signal = "unresolved" if top <= INACTIVE else ("weak" if amp / top < 0.10 else "other")
            unique = elements[i] - set().union(*elements[:i], *elements[i + 1 :])
            shared = "distinct" if unique else "shared"
            tags.extend([signal, f"n{n}_{signal}", shared, f"{signal}_{shared}"])
            tags.append("low" if e["delta"] < 300 else "high")
            tags.append("local" if e["outside"] < 120 else "spread")
        rows.append(tags)
    sample = ["all", f"n{n}"]
    if n > 1:
        signal = (
            "unresolved"
            if top <= INACTIVE
            else ("weak" if any("weak" in r for r in rows) else "other")
        )
        sample.extend(["multi", signal, f"n{n}_{signal}"])
        for tag in ("weak_shared", "weak_distinct", "low", "local"):
            if any(tag in r for r in rows):
                sample.append(tag)
    else:
        sample.append("single")
    for tag in ("inactive", "nonpositive"):
        if any(tag in r for r in rows):
            sample.append(tag)
    return rows, sample


def outcome(verdicts, pairs):
    row = Counter(n=1)
    row.update({k: int(v) for k, v in verdicts.items()})
    for new, old in pairs:
        row[f"+ {new} / {old}"] = int(verdicts[new] and not verdicts[old])
        row[f"- {new} / {old}"] = int(verdicts[old] and not verdicts[new])
    return row


def missed(tags, certain, uncertain):
    if uncertain:
        return "ambiguous"
    missing = {i for i in range(len(tags)) if i not in certain}
    weak = {i for i in missing if "weak" in tags[i]}
    if not missing:
        return "excess"
    if not weak:
        return "other_only"
    return "weak_only" if weak == missing else "both"


def one(job):
    y, elements, refs, guesses, valid, leader = job
    symbols, certain, ambiguous = assign(refs, guesses, valid)

    def fit(cifs):
        return curves.fit_submission((y, elements, [(False, txt) for txt in cifs]))

    reference = fit(refs)
    submitted = fit(guesses[leader])
    if not reference["covered"] or not submitted["covered"]:
        raise ValueError("element union mismatch")
    phases, samples = strata(reference, symbols)
    paired = (*PAIRS, (leader, BANDS)) if leader != BANDS else PAIRS
    out = defaultdict(Counter)
    for i, tags in enumerate(phases):
        row = outcome({k: i in group for k, group in certain.items()}, paired)
        row.update({"ambiguous " + k: int(i in group) for k, group in ambiguous.items()})
        for tag in tags:
            out["phase", tag].update(row)
    hits = outcome(valid, paired)
    for new, old in paired:
        if valid[new] != valid[old]:
            loser, sign = (old, "+") if valid[new] else (new, "-")
            reason = missed(phases, certain[loser], ambiguous[loser])
            out["flip", f"{sign} {new} / {old}"][reason] += 1
    gap = compare_fit(reference["scaled"], submitted["scaled"])
    label = (
        "correct"
        if valid[leader]
        else "wrong_same_count"
        if len(guesses[leader]) == len(refs)
        else "wrong_count"
    )
    for tag in samples:
        out["sample", tag].update(hits)
        out["deviance", label + "_" + tag].update(gap)
    return out


def verify(summary, counts):
    phase, sample = summary["phase"], summary["sample"]
    for table, total in ((phase, 3999), (sample, report.TOTAL)):
        if table["all"]["n"] != total:
            raise ValueError("unexpected total")
        for key, value in table["all"].items():
            if (
                sum(
                    table.get(name, {}).get(key, 0)
                    for name in ("single", "weak", "other", "unresolved")
                )
                != value
            ):
                raise ValueError("invalid signal partition")
    if any(sample["all"][name] != hits for name, hits in counts.items()):
        raise ValueError("official totals changed")
    for key, value in sample["all"].items():
        if key.startswith(("+ ", "- ")) and sum(summary["flip"].get(key, {}).values()) != value:
            raise ValueError("unclassified paired changes")
    for row in summary["deviance"].values():
        if sum(row[k] for k in ("submission", "reference", "tie")) != row["n"]:
            raise ValueError("unclassified fit differences")


def analyze(dev, manifest, pin, assets, zip_pin, workers):
    if workers < 1:
        raise ValueError("positive worker count required")
    _, columns = official_data(dev, manifest, pin)
    if (
        len(columns) != 132
        or kit.sha(b"".join(manifest.read_bytes().splitlines(keepends=True)[:114])) != kit.FIRST_114
    ):
        raise ValueError("expected the full post-registration cohort")
    leader = max(columns, key=lambda name: int(columns[name].sum()))
    inputs = dev / "inputs"
    refs = (dev / "reference").resolve(strict=True)
    index = report.read(refs / "target.json")
    ids, elements, y = run.read(inputs)
    if set(index) != set(ids):
        raise ValueError("observations disagree with reference")
    guesses = predictions(assets, ids, leader, zip_pin)
    rows = {sid: i for i, sid in enumerate(sorted(ids))}

    def jobs():
        for i, sid in enumerate(ids):
            texts = []
            for name in index[sid]:
                file = (refs / name).resolve(strict=True)
                if not file.is_relative_to(refs) or file.suffix.lower() != ".cif":
                    raise ValueError("invalid reference path")
                texts.append(file.read_text(encoding="utf-8"))
            yield (
                y[i],
                elements[i],
                texts,
                {k: v[sid] for k, v in guesses.items()},
                {k: bool(columns[k][rows[sid]]) for k in guesses},
                leader,
            )

    result = defaultdict(lambda: defaultdict(Counter))
    with Pool(workers, initializer=start) as pool:
        for i, counts in enumerate(pool.imap_unordered(one, jobs(), chunksize=4), 1):
            for (unit, tag), row in counts.items():
                result[unit][tag].update(row)
            if i % 200 == 0:
                print("checked", i, file=sys.stderr, flush=True)
    verify(result, {k: int(columns[k].sum()) for k in guesses})
    return dict(ledger=pin, leader=leader, zip=zip_pin, **result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dev", type=Path)
    p.add_argument("manifest", type=Path)
    p.add_argument("pin")
    p.add_argument("assets", type=Path)
    p.add_argument("zip_pin")
    p.add_argument("--workers", type=int, default=1)
    print(json.dumps(analyze(**vars(p.parse_args())), ensure_ascii=False, sort_keys=True, indent=2))
