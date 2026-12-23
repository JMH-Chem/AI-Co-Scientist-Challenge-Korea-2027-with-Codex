"""Fetch only versioned structural data files, and validate their digests."""

import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SOURCES = json.loads(Path(__file__).with_name("sources.json").read_text())
ROOT = Path("raw")


def download(entry):
    filename, meta = entry
    dest = ROOT / filename
    path = dest if dest.exists() else dest.with_suffix(dest.suffix + ".part")
    if not dest.is_file():
        subprocess.run(
            [
                "curl",
                "--fail",
                "--silent",
                "--show-error",
                "--location",
                "--retry",
                "3",
                "--output",
                str(path),
                meta["url"],
            ],
            check=True,
        )
    with path.open("rb") as f:
        actual = hashlib.file_digest(f, "sha256").hexdigest()
    if actual != meta["sha256"]:
        raise ValueError(f"Checksum mismatch for {filename}")
    if path != dest:
        path.replace(dest)
    print(filename, "OK", flush=True)


if __name__ == "__main__":
    ROOT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download, SOURCES.items()))
