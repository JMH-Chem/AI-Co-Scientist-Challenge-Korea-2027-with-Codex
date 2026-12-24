"""Write the chosen development submissions, then hash every CIF before scoring."""

import argparse
import hashlib
import json
from pathlib import Path

from pxrd.library import connect
from pxrd.refit.select import read
from pxrd.select import write_submission


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def chosen(rows, methods, fixed=None):
    out = {name: {} for name in methods}
    for sid, (sample, predictions) in rows.items():
        levels = sample["levels"]
        for method in methods:
            if method == "fixed":
                if fixed is None:
                    raise ValueError("fixed needs previous predicted counts")
                n = len(fixed[sid])
                if n not in range(1, 5) or n > len(levels):
                    raise ValueError("requested fixed depth is unavailable")
                picks = levels[n - 1]["rows"]
            else:
                picks = predictions[method]
            if not 1 <= len(picks) <= 4 or len(picks) != len(set(picks)):
                raise ValueError("invalid prediction")
            if picks not in sample["shortlist"][len(picks) - 1]:
                raise ValueError("answer outside retained states")
            out[method][sid] = [i + 1 for i in picks]
    return out


def freeze(args):
    ids = [v["sample_id"] for v in json.loads((args.inputs / "samples.json").read_text())]
    fits, predictions = read(args.fits), read(args.predictions)
    if set(ids) != set(fits) or set(ids) != set(predictions) or len(set(ids)) != len(ids):
        raise ValueError("unmatched input")
    fixed = json.loads(args.fixed.read_text()) if args.fixed else None
    methods = args.methods + (["fixed"] if fixed else [])
    out = chosen({sid: (fits[sid], predictions[sid]) for sid in ids}, methods, fixed)
    folders = {method: args.prefix + "_" + method for method in methods}
    checksum = Path("runs") / (args.prefix + ".sha256")
    if any((Path("runs") / name).exists() for name in folders.values()) or checksum.exists():
        raise FileExistsError("choose a fresh submission prefix")
    db = connect()
    n = db.execute("select max(id) from systems").fetchone()[0]
    db.close()
    for method, name in folders.items():
        if any(min(row) < 1 or max(row) > n for row in out[method].values()):
            raise ValueError("invalid database row")
        write_submission(name, out[method])
        print(
            name,
            "samples",
            len(out[method]),
            "phases",
            sum(map(len, out[method].values())),
            flush=True,
        )
    files = [args.fits, args.predictions]
    for name in folders.values():
        d = Path("runs") / name
        files.extend([d / "predictions.json", *sorted((d / "cifs").glob("*.cif"))])
    with checksum.open("x") as f:
        for path in files:
            print(digest(path), path, sep="  ", file=f)
    print(checksum, len(files), digest(checksum), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("prefix")
    parser.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    parser.add_argument("--methods", nargs="+", default=["mixed"])
    parser.add_argument("--fixed", type=Path)
    args = parser.parse_args()
    freeze(args)
