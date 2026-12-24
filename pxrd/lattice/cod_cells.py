"""Download complete public experimental structures selected by lattice score only."""

import argparse
import hashlib
import json
import re
import time
from pathlib import Path

import numpy as np
import requests

from pxrd.expand.cod import REVISION, revisions
from pxrd.lattice.acquire import budget
from pxrd.lattice.screen import merge
from pxrd.refit.select import read

DATASET = "LMucko/crystallography-open-database"
ENDPOINT = "https://datasets-server.huggingface.co/rows"


def select(root, fits, choices):
    ids, ranked, values = merge([root], 5, combined=True)
    data, picks = read(fits), read(choices)
    if data.keys() != picks.keys() or data.keys() != set(ids):
        raise ValueError("different query sets")
    with np.load(root / "keys.npz") as keys:
        index = dict(zip(keys["ids"], keys["ordinal"]))
    selected = set()
    for name, row, scores in zip(ids, ranked, values):
        limit = budget(data[name], picks[name]["mixed"], 5, 1)
        for label, score in zip(row[:limit], scores[:limit]):
            if score > 0 and label:
                selected.add((int(index[label]), label.decode("ascii")))
    return sorted(selected)


def parse(payload, offset, key):
    if len(payload["rows"]) != 1:
        raise ValueError("expected a single public row")
    entry = payload["rows"][0]
    row = entry["row"]
    if entry["row_idx"] != offset or str(row["file"]) != key:
        raise ValueError("unmatched COD file")
    if "cif_text" in entry["truncated_cells"] or not row.get("cif_text"):
        return None
    if not re.search(r"^data_" + re.escape(key) + r"\s*$", row["cif_text"], re.M | re.I):
        raise ValueError("unmatched COD data block")
    return {"file": key, "cellformula": row["cellformula"], "cif_text": row["cif_text"]}


def fetch(client, offset, key):
    params = dict(dataset=DATASET, config="default", split="train", offset=offset, length=1)
    for i in range(6):
        wait = 2 ** (i + 2)
        try:
            r = client.get(ENDPOINT, params=params, timeout=(15, 60))
            if r.status_code == 429 or r.status_code >= 500:
                if r.status_code == 429:
                    wait = max(wait, 120)
                if r.headers.get("Retry-After", "").isdigit():
                    wait = max(wait, int(r.headers["Retry-After"]))
                raise OSError("transient server status")
            r.raise_for_status()
            if r.headers.get("x-revision") != REVISION:
                raise ValueError("mirror revision changed")
            return parse(r.json(), offset, key)
        except (requests.RequestException, OSError):
            if i == 5:
                raise
            print("retry", i + 1, "in", wait, flush=True)
            time.sleep(wait)


def verify_public(text, key, revision, cellformula):
    """The public mirror must serve exactly the COD revision named by the snapshot."""
    rev = re.search(r"^#\$Revision:\s*(\d+)\s*\$", text, re.M)
    if not rev or int(rev[1]) != revision:
        return None
    if not re.search(r"^data_" + re.escape(key) + r"\s*$", text, re.M | re.I):
        raise ValueError("unexpected public data block")
    return {"file": key, "cellformula": cellformula, "cif_text": text}


def public(client, key, revision, formula):
    url = f"https://qiserver.ugr.es/cod/{key}.cif"
    for attempt in range(6):
        delay = 2 ** (attempt + 2)
        try:
            r = client.get(url, timeout=(15, 60))
            if r.status_code == 429 or r.status_code >= 500:
                if r.status_code == 429:
                    delay = max(120, delay)
                if r.headers.get("Retry-After", "").isdigit():
                    delay = max(delay, int(r.headers["Retry-After"]))
                raise OSError("temporary mirror error")
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return verify_public(
                r.content.decode("utf-8", errors="replace"), key, revision, formula
            )
        except (requests.RequestException, OSError):
            if attempt == 5:
                raise
            print("COD mirror retry", attempt + 1, "in", delay, flush=True)
            time.sleep(delay)


def collect(candidates, cache, metadata=None):
    if metadata:
        import pyarrow.parquet as pq

        table = pq.read_table(metadata / "metadata.parquet", columns=["file", "cellformula"])
        numbers = revisions(metadata)
        if len(numbers) != len(table):
            raise ValueError("revision count changed")
    cache.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    skipped = 0
    start = time.monotonic()
    with requests.Session() as client:
        for j, (offset, key) in enumerate(candidates, 1):
            if not re.fullmatch(r"\d{7}", key) or not 0 <= offset < 533486:
                raise ValueError("invalid COD identifier")
            path = cache / (key + ".json")
            if metadata:
                if str(table["file"][offset].as_py()) != key:
                    raise ValueError("public COD order changed")
                formula = table["cellformula"][offset].as_py()
            if not path.is_file():
                if metadata:
                    item = public(client, key, numbers[offset], formula)
                else:
                    item = fetch(client, offset, key)
                temp = path.with_suffix(".partial")
                temp.write_text(json.dumps(item, sort_keys=True, separators=(",", ":")))
                temp.rename(path)
                time.sleep(2.0 if metadata else 4.5)
            raw = path.read_bytes()
            digest.update(key.encode() + raw)
            data = json.loads(raw)
            if data is None:
                skipped += 1
            elif data["file"] != key:
                raise ValueError("unexpected cached material")
            elif metadata and (
                data["cellformula"] != formula
                or verify_public(data["cif_text"], key, numbers[offset], formula) is None
            ):
                raise ValueError("cached revision or composition mismatch")
            if j in (1, 10, len(candidates)) or j % 50 == 0:
                print(
                    j,
                    len(candidates),
                    "incomplete",
                    skipped,
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
    meta = dict(labels=[key for _, key in candidates], revision=REVISION, sha256=digest.hexdigest())
    path = cache / "metadata.json"
    if path.is_file() and json.loads(path.read_bytes()) != meta:
        raise ValueError("public records changed")
    if not path.exists():
        temp = path.with_suffix(".partial")
        temp.write_text(json.dumps(meta))
        temp.rename(path)
    print("public records SHA256", digest.hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("choices", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--public-mirror", type=Path, metavar="METADATA_DIR")
    a = p.parse_args()
    cells = select(a.folder, a.fits, a.choices)
    labels = "\n".join(s for i, s in cells)
    print("unique public IDs", len(cells), hashlib.sha256(labels.encode()).hexdigest(), flush=True)
    collect(cells, a.cache, a.public_mirror)
