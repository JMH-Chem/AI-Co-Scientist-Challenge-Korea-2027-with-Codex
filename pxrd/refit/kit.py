"""Build an offline, aggregate-only guide to the PXRD experiments and forecasts.

Run from the local experiment root after checking the official score registry.
Only named reports and sealed submission ZIPs are included. There are no raw
inputs, reference structures, per-sample marks or training rows in the guide.
"""

import argparse
import hashlib
import io
import json
import re
import tempfile
import zipfile
from html import escape
from pathlib import Path

from pxrd.refit import report, retry_grade

TRIALS = ["A", "B40", "B80", "C0", "C40", "D0", "D40", "D80", "U80", "W80"]
STEPS = [
    "P · 혼합 상 수",
    "AF · P",
    "N · P",
    "J · P",
    "J · FB",
    "J · WINDOW",
    "J · REINDEX",
    "J · VARIANTS",
    "J · BANDS",
]
PAGES = {
    "weak-features": "약한 피크 특징 · 1,200건",
    "weak-pairs": "약한 상의 세기 · 720건",
    "extra-pairs": "약한 상 추가 · 400쌍",
    "public-coverage": "공개 DB 누락 · 두 실험",
    "counting": "광자 수 차이 · 600쌍",
}
ROOT = "https://github.com/JMH-Chem/AI-Co-Scientist-Challenge-Korea-2027-with-Codex"
TARGET = 1450
FIRST_114 = "f71b68d6ec3563bdeb9d00e2b9f1f9de025b4f914d8a4299ce58214845cf3a18"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def select(model):
    names, scores = model["labels"], model["results"]
    best = max(range(len(names)), key=lambda i: sum(scores[i]))
    label = names[best]
    if not re.fullmatch(r"[JN] · [A-Z]+", label):
        raise ValueError("expected a J or N leader")
    show = list(dict.fromkeys([*TRIALS, *STEPS, *names[114:], label]))
    indices = [names.index(k) for k in show]
    if names[0] != "A" or report.TOTAL != 2000 or len(names) < 114:
        raise ValueError("unexpected score registry")
    return dict(
        count=len(names),
        names=show,
        leader=show.index(label),
        groups=model["groups"],
        rows=[scores[k] for k in indices],
        gains=[[model["gained"][i][j] for j in indices] for i in indices],
    )


def forecast(raw, listing, stem):
    """Whitelist files based on the sealed export, without extracting them."""
    expected = {}
    prefix = "runs/" + stem + "/"
    for line in listing.splitlines():
        digest, name = line.split("  ", 1)
        if not name.startswith(prefix):
            continue
        part = name.removeprefix(prefix)
        if part in expected or not re.fullmatch(
            r"predictions\.json|cifs/[a-zA-Z0-9_-]+\.cif", part
        ):
            raise ValueError("unexpected export path")
        expected[part] = digest
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        names = archive.namelist()
        if len(names) != len(expected) or set(names) != expected.keys():
            raise ValueError("archive does not match submitted files")
        if any(sha(archive.read(name)) != expected[name] for name in names):
            raise ValueError("prediction bytes changed")
        rows = json.loads(archive.read("predictions.json"), object_pairs_hook=report.unique)
        if (
            not isinstance(rows, dict)
            or len(rows) != report.TOTAL
            or any(
                not isinstance(files, list) or not 1 <= len(files) <= 4 for files in rows.values()
            )
        ):
            raise ValueError("incomplete forecasts")
        refs = [f for files in rows.values() for f in files]
        if set(refs) != set(names) - {"predictions.json"}:
            raise ValueError("unreferenced or missing CIF")
        return len(refs), len(names) - 1


def collect(manifest, assets, pages):
    prefix = b"".join(manifest.read_bytes().splitlines(keepends=True)[:114])
    if sha(prefix) != FIRST_114:
        raise ValueError("the fixed feature analysis requires the original 114 results")
    arms = report.registry(manifest)
    data = select(report.summary(arms, []))
    name = data["names"][data["leader"]]
    tag, arm = name.lower().split(" · ")
    stem = tag + arm
    bank = Path(tag + "db")
    listing = bank / "runs" / (stem + ".sha256")
    data["registry"] = sha(manifest.read_bytes())
    data["listing"] = sha(listing.read_bytes())
    data["official"] = sha(dict(arms)[name].read_bytes())
    data["bestzip"] = f"pxrd-{stem.upper()}-dev.zip"
    data["study"] = f"pxrd-study-{len(arms)}.html"
    data["curves"] = f"pxrd-{stem.upper()}-curves.html"
    data["pages"] = {f"pxrd-{key}.html": PAGES[key] for key in pages}
    items = {}
    for file in (
        data["bestzip"],
        "pxrd-retry-submissions.zip",
        "pxrd-feature-controls.zip",
        data["study"],
        data["curves"],
        *data["pages"],
    ):
        path = assets / file
        if path.is_symlink() or not path.is_file():
            raise ValueError("expected regular local asset " + file)
        raw = path.read_bytes()
        if file.endswith(".html") and "<html" not in raw.decode().lower():
            raise ValueError("invalid local page")
        items[file] = raw
    if (
        sha(items["pxrd-retry-submissions.zip"]) != retry_grade.ARCHIVE
        or sha(items["pxrd-feature-controls.zip"]) != retry_grade.CONTROL_ARCHIVE
        or items[data["bestzip"]] != (bank / f"{stem}.zip").read_bytes()
    ):
        raise ValueError("archive mismatch")
    data["phases"], data["cifs"] = forecast(items[data["bestzip"]], listing.read_text(), stem)
    data["proposal"] = sha(items[data["bestzip"]])
    return data, items


def archive(output, items):
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    if any(not re.fullmatch("[a-zA-Z0-9_-]+[.](zip|html)", name) for name in items):
        raise ValueError("flat, named pages and forecasts only")
    files = {
        "SHA256SUMS": "".join(sha(raw) + "  " + k + "\n" for k, raw in items.items()).encode(),
        **items,
    }
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        target = Path(tmp) / "bundle.zip"
        with zipfile.ZipFile(target, "x") as handle:
            for name, raw in files.items():
                info = zipfile.ZipInfo(name)
                info.external_attr = 0o100644 << 16
                kind = zipfile.ZIP_STORED if name.endswith(".zip") else zipfile.ZIP_DEFLATED
                handle.writestr(info, raw, compress_type=kind)
        with zipfile.ZipFile(target) as handle:
            if handle.namelist() != list(files) or any(
                handle.read(k) != v for k, v in files.items()
            ):
                raise ValueError("unexpected bundle contents")
        output.hardlink_to(target)


def render(data, commit):
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise ValueError("expected full source commit")
    doc = ROOT + "/blob/" + commit + "/docs/"
    series = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    pages = "\n".join(
        f'<a href="{key}">{escape(title)}</a>' for key, title in data["pages"].items()
    )
    best = data["leader"]
    correct = sum(data["rows"][best])
    values = {
        "doc": doc,
        "label": escape(data["names"][best]),
        "points": f"{correct / 20:.2f}",
        "total": f"{correct:,}",
        "above": f"{correct - TARGET:+,}",
        "score": series,
        "pages": pages,
        "count": data["count"],
        "study": data["study"],
        "curves": data["curves"],
        "bestzip": data["bestzip"],
        "checksum": data["proposal"],
        "registry": data["registry"],
        "phases": f"{data['phases']:,}",
        "cifs": f"{data['cifs']:,}",
    }
    template = Path(__file__).with_name("kit.html").read_text(encoding="utf-8")
    return re.sub(r"\[\[([a-z]+)\]\]", lambda m: str(values[m[1]]), template)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("assets", type=Path)
    parser.add_argument("commit", help="published source and results commit")
    parser.add_argument("output", type=Path)
    parser.add_argument("--pages", nargs="+", choices=PAGES, default=list(PAGES))
    args = parser.parse_args()
    model, files = collect(args.registry, args.assets, args.pages)
    contents = render(model, args.commit).encode()
    archive(args.output, {"index.html": contents, **files})
    print(args.output, args.output.stat().st_size, sha(args.output.read_bytes()))
    print("index.html", len(contents), sha(contents))
