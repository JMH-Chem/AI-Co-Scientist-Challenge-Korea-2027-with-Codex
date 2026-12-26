"""Aggregate use of public coordinates nominated by other observations.

The input-only audit replays the historical public ID requests without a
network call. The post-score analysis uses only matching prediction manifests
and aggregate decisions. Never save any observation-to-public-ID mapping.
"""

import argparse
import hashlib
import json
import re
import sqlite3
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from contextlib import chdir, closing, redirect_stdout
from pathlib import Path

import numpy as np

from pxrd.lattice import acquire, screen, second
from pxrd.refit import lineup, report
from pxrd.refit.curves import INPUTS
from pxrd.refit.lineup import digest
from pxrd.refit.select import read

PIN = "f220e862e3f97c3b05e99f3c669810cccd4ad83aa68b7a0e4c23a25088837fee"
FIRST = "68f9ce452a2decbf039b6348593c97dd1dbb1526749f788416ce1a366ee23b7a"
COD = "c9df53225a2ea3d267abbb011a71328bf4bc23cc5cecb4c55c4ff408220fcb45"
SECOND = "12ea435238c4df81c8ac3d15cd14ca96cd2f93ac6c55f348c37e3e1f70c50cbf"
REQUESTS = {
    "nomad_final": ("first", 27644),
    "nomad_xml": ("first", 90),
    "cod_exp": ("cod", 342),
    "nomad_second": ("second", 16931),
}
EXPOSURES = ("own_only", "own_and_others", "others_only")
CATEGORIES = ("others_only_present", "own_present", "no_direct_request")
BANKS = {
    "jdb": "4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb",
    "ndb": "b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4",
}
FROZEN = {
    "P": "920cca413675520c8731b10aed02977344549b58be1cd21f7c44775686a29e1e",
    "FB": "79347a5ad299a77dbd32ffd726e782d82844919040cdcd98a9c570d779dda6de",
    "BANDS": "235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd",
    "ROUTED": "6667b1a5820f7f25b51cbdf895d165a0de6694c694c129949def1104ccfc9567",
}


def prepare(root, work):
    """Stage only the pinned public screening and pre-existing fit files."""
    manifest = Path(__file__).resolve().parents[2] / "docs/acquisition-inputs.sha256"
    if digest(manifest) != PIN:
        raise ValueError("changed input manifest")
    for line in manifest.read_text().splitlines():
        h, rel = line.split("  ")
        original = root / rel
        dest = work / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        if original.is_file():
            dest.symlink_to(original)
        else:
            with dest.open("xb") as f:
                subprocess.run(["zstd", "-qdc", str(original) + ".zst"], stdout=f, check=True)
        if digest(dest) != h:
            raise ValueError(f"unexpected acquisition input {rel}")
    for folder, pin in BANKS.items():
        bank = root / folder
        if digest(bank / "union.sha256") != pin:
            raise ValueError("different public catalogue")
        subprocess.run(["sha256sum", "--quiet", "--check", "union.sha256"], cwd=bank, check=True)
    if lineup.check(root / "ndb", "nf", "nf_contrast_wls") != (
        "015899cedf4b55d623c08d9617d81db4827cd9b41c9ce42c509fb3723e2d4c95"
    ):
        raise ValueError("different N fit")
    inputs = root / "ndb/pxrd-challenge/inputs"
    if any(digest(inputs / file) != h for file, h in INPUTS.items()):
        raise ValueError("unexpected observation inputs")
    return inputs


def nominations(ids, rows):
    """Invert per-observation public requests, checking sample coverage."""
    owners = defaultdict(set)
    seen = set()
    for key, values in rows:
        if key in seen or len(values) != len(set(values)) or any(not v for v in values):
            raise ValueError("duplicate observation or invalid public IDs")
        seen.add(key)
        for label in values:
            owners[label].add(key)
    if seen != set(ids) or len(seen) != len(ids):
        raise ValueError("observations do not match")
    return dict(owners)


def ranked(folders, fits, picks, *, cod=False):
    limit, narrow = (5, 1) if cod else (160, 10)
    ids, ranked_ids, scores = screen.merge(folders, limit, combined=True)
    if fits.keys() != picks.keys() or set(ids) != fits.keys():
        raise ValueError("wrong fit keys")
    requests = []
    for sid, labels, values in zip(ids, ranked_ids, scores, strict=True):
        n = acquire.budget(fits[sid], picks[sid]["mixed"], limit, narrow)
        selected = [
            k.decode("ascii")
            for k, v in zip(labels[:n], values[:n], strict=True)
            if k and (v > 0 if cod else v >= -np.inf)
        ]
        requests.append((sid, selected))
    owners = nominations(fits, requests)
    if cod:
        with np.load(folders[0] / "keys.npz") as archive:
            index = dict(zip(archive["ids"], archive["ordinal"], strict=True))
        labels = [k for _, k in sorted((int(index[k.encode()]), k) for k in owners)]
    else:
        labels = sorted(owners)
    if len(labels) != (435 if cod else 77198) or hashlib.sha256(
        "\n".join(labels).encode()
    ).hexdigest() != (COD if cod else FIRST):
        raise ValueError("unexpected public shortlist")
    return owners


def reproduce(root, work, jobs):
    inputs = prepare(root, work)
    nomad = work / "nomad"
    folders = sorted(nomad.glob("p[01][0-9]00"))
    paths = [work / "afdb" / f for f in ("af1.jsonl", "af1-pred.jsonl")]
    fits, chosen = map(read, paths)
    if len(fits) != report.TOTAL:
        raise ValueError("missing fits")
    first = ranked(folders, fits, chosen)
    cod = ranked([work / "cod/public"], fits, chosen, cod=True)
    records = []
    args = argparse.Namespace(
        metadata=nomad / "transfer.npy",
        linked=nomad / "linked.npz",
        check=nomad / "sitebank/test.json",
        output=work / "selected.txt",
        model=work / "precision/lattice.txt",
        profiles=paths,
        folders=folders,
        frozen=[work / "ndb" / f for f in ("f-n.jsonl", "f-n-pred.jsonl")],
        inputs=inputs,
        proxies=nomad / "proxy",
        expected=FIRST,
        workers=jobs,
    )
    with chdir(root / "ndb"), redirect_stdout(sys.stderr):
        second.select(args, observe=lambda sid, values: records.append((sid, values)))
    later = nominations(fits, records)
    if (
        digest(args.output) != SECOND
        or digest(nomad / "second-ids.txt") != SECOND
        or len(later) != 21384
        or first.keys() & later.keys()
        or set(args.output.read_text().splitlines()) != later.keys()
    ):
        raise ValueError("second sweep differs")
    return set(fits), {"first": first, "cod": cod, "second": later}


def catalogue(root, requests):
    """Use the original representative, never a duplicate from an alias table."""
    bank = root / "jdb"
    stats = report.read(bank / "source_stats.json")
    result = {}
    begin = 1
    with closing(sqlite3.connect((bank / "expanded.db").as_uri() + "?mode=ro", uri=True)) as db:
        for source, record in stats.items():
            end = begin + record["kept"]
            if source in REQUESTS:
                sweep, expected = REQUESTS[source]
                before = len(result)
                for row, src, label in db.execute(
                    "select id,source,label from systems where id>=? and id<?", (begin, end)
                ):
                    if src != source or not requests[sweep].get(label):
                        raise ValueError("retained row without a matching public request")
                    result[row] = source, requests[sweep][label]
                if len(result) - before != expected or expected != end - begin:
                    raise ValueError("wrong retained source count")
            begin = end
        if db.execute("select max(id) from systems").fetchone()[0] != begin - 1:
            raise ValueError("incomplete catalogue")
    if begin - 1 != 4639427 or len(result) != sum(v for _, v in REQUESTS.values()):
        raise ValueError("wrong catalogue size")
    return result


def aggregate(records, ids, correct, retained):
    if records.keys() != ids or not correct <= ids:
        raise ValueError("unmatched prediction and official result")
    counts = Counter()
    phase = {source: Counter() for source in REQUESTS}
    groups = {g: Counter() for g in CATEGORIES}
    for sid, files in records.items():
        if not isinstance(files, list) or not 1 <= len(files) <= 4:
            raise ValueError("invalid submitted phases")
        status = set()
        for name in files:
            if re.fullmatch(r"cifs/indexed_[0-9]+[.]cif", name):
                counts["generated"] += 1
                continue
            match = re.fullmatch(r"cifs/union_([1-9][0-9]*)[.]cif", name)
            if not match or int(match[1]) > 4639427:
                raise ValueError("unrecognized submission row")
            row = int(match[1])
            if row not in retained:
                counts["other_public"] += 1
                continue
            source, owners = retained[row]
            if not owners or not owners <= ids:
                raise ValueError("invalid observation support")
            key = (
                "others_only"
                if sid not in owners
                else ("own_only" if len(owners) == 1 else "own_and_others")
            )
            status.add(key)
            phase[source][key] += 1
            counts[key] += 1
        index = 0 if "others_only" in status else 1 if status else 2
        group = groups[CATEGORIES[index]]
        group["samples"] += 1
        group["correct"] += int(sid in correct)
    if (
        counts.total() != sum(map(len, records.values()))
        or sum(row["samples"] for row in groups.values()) != len(ids)
        or sum(row["correct"] for row in groups.values()) != len(correct)
    ):
        raise ValueError("request totals do not reconcile")
    return {
        "phases": {k: counts[k] for k in ("generated", "other_public", *EXPOSURES)},
        "sources": {s: {k: c[k] for k in EXPOSURES} for s, c in phase.items()},
        "observations": {
            k: dict(samples=g["samples"], correct=g["correct"]) for k, g in groups.items()
        },
    }


def analyze(root, registry, frozen, ids, retained):
    if digest(registry) != frozen:
        raise ValueError("wrong registry")
    entries = report.registry(registry, root)
    reports = {method: report.read(path) for method, path in entries}
    best = max(reports, key=lambda name: reports[name]["correct"])
    selected = ["J · P", "J · FB", "J · BANDS"]
    if "J · ROUTED" in reports:
        selected.append("J · ROUTED")
    if best.startswith("J · ") and best not in selected:
        selected.append(best)
    bank = root / "jdb"
    result = {}
    for name in selected:
        data = reports[name]
        if data["samples"].keys() != ids:
            raise ValueError("different official input IDs")
        _, correct = report.score(data)
        arm = name.removeprefix("J · ")
        suffix, variant = lineup.RUNS[arm]
        stem = "j" + suffix
        key = stem + variant
        if dict(entries)[name] != bank / (key + "-results.json"):
            raise ValueError("unexpected score path")
        pin = lineup.check(bank, stem, key)
        if arm in FROZEN and pin != FROZEN[arm]:
            raise ValueError("different frozen export")
        rows = report.read(bank / "runs" / key / "predictions.json")
        result[name] = {"manifest": pin, **aggregate(rows, ids, correct, retained)}
    return result


def audit(root, scratch, jobs, registry=None, frozen=None):
    if jobs < 1 or (registry is None) != (frozen is None):
        raise ValueError("expected positive workers and both registry arguments or neither")
    with tempfile.TemporaryDirectory(dir=scratch) as tmp:
        ids, requests = reproduce(root, Path(tmp).resolve(), jobs)
        retained = catalogue(root, requests)
        result = {
            "inputs": PIN,
            "sources": {
                name: {
                    "ids": len(owners),
                    "requests": sum(map(len, owners.values())),
                    "shared": sum(len(row) > 1 for row in owners.values()),
                }
                for name, owners in requests.items()
            },
            "retained": Counter(source for source, _ in retained.values()),
        }
        if registry is not None:
            result["registry"] = frozen
            result["methods"] = analyze(root, registry, frozen, ids, retained)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--registry", type=Path)
    p.add_argument("--sha256")
    a = p.parse_args()
    data = audit(Path.cwd(), a.scratch, a.workers, a.registry, a.sha256)
    print(json.dumps(data, ensure_ascii=False, indent=2))
