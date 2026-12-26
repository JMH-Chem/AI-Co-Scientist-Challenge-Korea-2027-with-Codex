"""Verify the two unordered pools by sample ID, preserving candidate list order."""

import argparse
import hashlib
import json
from pathlib import Path

ORDERED = {
    "count_probs.json": "16242a24c50d39b702b1d74389f2f986d224e1c00fa7c65cbf8ccd80178e2b94",
    "paired.jsonl": "f05c2bf6ccd49fc9539a583b6a02139d76783a982d0d456a83802bfef2694ca5",
}
BY_SAMPLE = {
    "beam.jsonl": "7a496f132ca711ade9f3fbd7c5b0f168de566fc505d454e2562e82dab374368f",
    "stage_fits.json": "b18569878a77600dae47952fde11eb8ef1e010e009c68897cacaa6264964adbd",
}


def unique(pairs):
    entries = {}
    for pair in pairs:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError("expected key and record")
        key, record = pair
        if not isinstance(key, str) or not key or key in entries:
            raise ValueError("duplicate or invalid key")
        entries[key] = record
    return entries


def by_sample(path, size=2000):
    if path.name == "beam.jsonl":
        with path.open(encoding="utf-8") as f:
            data = unique(json.loads(row, object_pairs_hook=unique) for row in f)
    elif path.name == "stage_fits.json":
        data = json.loads(path.read_bytes(), object_pairs_hook=unique)
    else:
        raise ValueError("unexpected unordered stage")
    if not isinstance(data, dict) or len(data) != size:
        raise ValueError("missing sample records")
    # JSON arrays, including each ranked shortlist, must keep their original order.
    raw = json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    return set(data), hashlib.sha256(raw).hexdigest()


def verify(folder):
    values = {}
    ids = None
    for name, pin in BY_SAMPLE.items():
        keys, value = by_sample(folder / name)
        if value != pin or (ids is not None and keys != ids):
            raise ValueError("changed sample records in " + name)
        ids = keys
        values[name] = value
    for name, pin in ORDERED.items():
        with (folder / name).open("rb") as f:
            value = hashlib.file_digest(f, "sha256").hexdigest()
        if value != pin:
            raise ValueError("changed ordered records in " + name)
        values[name] = value
    return dict(samples=len(ids), digests=values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    print(json.dumps(verify(parser.parse_args().folder), sort_keys=True))
