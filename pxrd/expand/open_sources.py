"""Build disjoint, directly sourced NOMAD and other public crystal collections.

Only the named partitions are considered. The original provider must also
supply an open accession and the attribution. Do not read property tables,
legacy-local identifiers, labels or split definitions from this release.
"""

import argparse
import hashlib
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from pxrd.expand import viva
from pxrd.lattice.public import Z
from pxrd.library import eligible, masks

SOURCES = json.loads(Path(__file__).with_suffix(".json").read_bytes())
GROUPS = {
    "vnomad": (("nomad",), (39, 40, 41, 42, 43)),
    "vcollections": (("camd", "jarvis-qetb", "carolina"), (22, 23, 25, 37, 38, 39)),
}


def credits(row, providers):
    name = row["origin_source"]
    if (
        name not in providers
        or row["origin_open"] is not True
        or row["licence_from"] != name
        or row["licence"] != "CC-BY-4.0"
    ):
        return None
    keys = sorted(
        {
            key
            for key in row["open_source_ids"] or ()
            if isinstance(key, str) and key.startswith(name + ":") and key.split(":", 1)[1].strip()
        }
    )
    if keys:
        return row["licence"], name, json.dumps(keys, separators=(",", ":"))
    return None


def extract(row, providers, allowed, counts):
    counts["rows"] += 1
    attribution = credits(row, providers)
    if not attribution:
        counts["no_attribution"] += 1
        return None
    symbols = row["elements"] or []
    if (
        not 1 <= len(symbols) <= 4
        or not all(s in Z for s in symbols)
        or not eligible(allowed, symbols)
        or not 1 <= (row["n_sites"] or 0) <= 64
    ):
        counts["outside"] += 1
        return None
    try:
        parts = viva.parse(
            row["cif"],
            row["n_sites"],
            row["volume"],
            symbols,
            direct_nomad=attribution[1] == "nomad",
        )
    except (KeyError, ValueError, TypeError, ArithmeticError, AttributeError):
        counts["unsupported"] += 1
        return None
    label = hashlib.sha256(row["cif"].encode() + json.dumps(attribution).encode()).hexdigest()
    if row["volume"] is None:
        counts["volume_from_cif"] += 1
    return (label, *parts), attribution


def import_rows(path, providers, db, allowed, counts, totals, digest):
    local = 0
    with pq.ParquetFile(path) as reader:
        if reader.metadata.num_rows != (
            153588 if path.name == "structures-00043.parquet" else 250000
        ):
            raise ValueError("unexpected public file size")
        for batch in reader.iter_batches(
            batch_size=1024, columns=[*viva.COLUMNS, "origin_open"], use_threads=False
        ):
            field = batch.column(batch.schema.get_field_index("origin_source"))
            keep = pc.is_in(field, value_set=pa.array(providers, type=field.type))
            selected = batch.filter(keep)
            for row in selected.to_pylist():
                entry = extract(row, providers, allowed, counts)
                if entry is None:
                    continue
                parts, attribution = entry
                if local < 5 or local % 10000 == 0:
                    viva.crosscheck(row["cif"], *parts[1:])
                    counts["compared"] += 1
                db.execute("insert into parts values (?,?,?,?)", parts)
                db.execute("insert into attribution values (?,?,?)", attribution)
                digest.update(parts[0].encode() + b"".join(parts[1:]))
                counts["eligible"] += 1
                totals[attribution[1]] += 1
                local += 1
    db.commit()


def stage(group, folder, samples):
    allowed = masks([r["elements"] for r in json.loads(samples.read_bytes())])
    providers, partitions = GROUPS[group]
    counts, totals, digest = Counter(), Counter(), hashlib.sha256()
    if any((folder / (group + s)).exists() for s in (".db", ".lines", ".json")):
        raise FileExistsError(group)
    folder.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=folder) as tmp:
        scratch = Path(tmp) / (group + ".db")
        with closing(sqlite3.connect(scratch)) as db:
            db.execute("create table parts(label text,z blob,frac blob,lat blob)")
            db.execute("create table attribution(licence text,provider text,accessions text)")
            for index in partitions:
                name = f"data/structures-{index:05d}.parquet"
                with TemporaryDirectory(dir=tmp) as part:
                    data = viva.download(name, Path(part), SOURCES)
                    import_rows(data, providers, db, allowed, counts, totals, digest)
                print(name, dict(counts), dict(totals), flush=True)
        if set(totals) != set(providers) or counts["rows"] != sum(
            counts[k] for k in ("eligible", "no_attribution", "outside", "unsupported")
        ):
            raise ValueError("missing provider or inconsistent eligibility totals")
        scratch.rename(folder / scratch.name)
    result = dict(counts, providers=totals, coordinates_credits_sha256=digest.hexdigest())
    with (folder / (group + ".json")).open("x") as out:
        print(json.dumps(result, indent=2), file=out)
    print(group, digest.hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("group", choices=GROUPS)
    p.add_argument("--folder", type=Path, default=Path("staging"))
    p.add_argument("--samples", type=Path, default=Path("pxrd-challenge/inputs/samples.json"))
    args = p.parse_args()
    stage(args.group, args.folder, args.samples)
