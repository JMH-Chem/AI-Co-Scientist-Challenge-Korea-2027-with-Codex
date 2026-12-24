"""Measure a staged source's overlap with an existing public catalogue."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import pxrd_cpu

from pxrd.expand.append import overlap, readonly
from pxrd.expand.merge import reduced


def signature(z, fractional, cell):
    blob = pxrd_cpu.canonical(z, fractional, cell)
    return hashlib.blake2b(blob, digest_size=16).digest()


def survey(original, shard):
    db, source = readonly(original), readonly(shard)
    try:
        ratios = {reduced(z) for (z,) in source.execute("select z from parts")}
        available = set(
            k for (k,) in db.execute("select distinct formula from systems") if k in ratios
        )
        existing = overlap(db, ratios)
        counts = Counter(unique_formulas=len(ratios), new_formulas=len(ratios - available))
        seen = set()
        for z, f, cell in source.execute("select z,frac,lat from parts order by rowid"):
            key = signature(z, f, cell)
            counts["rows"] += 1
            if key in existing:
                counts["in_bank"] += 1
            elif key in seen:
                counts["repeated_new"] += 1
            else:
                counts["additional"] += 1
                if reduced(z) not in available:
                    counts["novel_ratio"] += 1
            seen.add(key)
        return dict(counts)
    finally:
        db.close()
        source.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("database", type=Path)
    p.add_argument("shard", type=Path)
    args = p.parse_args()
    print(json.dumps(survey(args.database, args.shard), sort_keys=True))
