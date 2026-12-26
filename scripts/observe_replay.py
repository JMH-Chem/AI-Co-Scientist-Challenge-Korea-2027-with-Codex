"""Audit successful Linux file opens of a clean PXRD replay and descendants.

Run under the inference virtual environment in a directory without earlier runs.
This is a post-run audit. It imposes no isolation and cannot cover all I/O.
"""

import argparse
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ARCHIVES = (
    "pxrd-db-3983209.tar.zst",
    "pxrd-db-extensions.tar.zst",
    "pxrd-db-j.tar.zst",
    "pxrd-reindex-templates.tar.zst",
    "pxrd-variants-templates.tar.zst",
    "pxrd-wyckoff-templates.tar.zst",
)
MONO = "pxrd-monoclinic-templates.tar.zst"
RESOURCES = {
    "retry": ARCHIVES[:1],
    "bands": ARCHIVES,
    "inclined": (*ARCHIVES, MONO, "pxrd-inclined-templates.tar.zst"),
    "excess": (*ARCHIVES, MONO),
    "routed": (*ARCHIVES, MONO, "pxrd-symprec-templates.tar.zst"),
    "branches": (*ARCHIVES, MONO),
    "fine": ARCHIVES,
    "contact": (*ARCHIVES, "pxrd-contact-templates.tar.zst"),
    "symprec": (*ARCHIVES, "pxrd-symprec-templates.tar.zst"),
    "ensemble": (*ARCHIVES, MONO),
    "replace": ARCHIVES,
    "tilt": (*ARCHIVES, MONO),
}
OPERATIONS = "open,openat,openat2,creat"
OPEN = re.compile(r"^\s*(\d+)\s+(open|openat|openat2|creat)\(.*\)\s+= (\d+)<(.+)>$")
PIPE = re.compile(r"pipe:\[\d+\]$")
SYSTEM = tuple(Path(p) for p in ("/usr", "/proc", "/sys", "/etc", "/var/cache/fontconfig"))


def opened(line):
    """Read the descriptor target printed by -y, not the requested path."""
    match = OPEN.fullmatch(line.rstrip("\n"))
    if not match:
        raise ValueError("unrecognized open record")
    pid, operation, _, target = match.groups()
    if PIPE.fullmatch(target):
        return pid, operation, None
    path = Path(target)
    if (
        not path.is_absolute()
        or str(path) != target
        or ".." in path.parts
        or any(c in target for c in "\\<>")
        or target.endswith("...")
    ):
        raise ValueError("unresolved descriptor target")
    return pid, operation, path


def groups(mode, repo, archives, inputs, dest, native, environment, runtime):
    titles = ("samples.json", "profiles.npz")
    exact = {inputs / name: name for name in titles}
    if mode not in RESOURCES:
        raise ValueError("unknown replay")
    resources = RESOURCES[mode]
    exact.update({archives / name: name for name in resources})
    if mode != "retry":
        for item in ("j-reindex-archives.sha256", "reindex-inputs.sha256"):
            exact[repo / "docs" / item] = "pins"
    if mode in ("ensemble", "branches", "routed"):
        exact[repo / "docs" / "ensemble-inputs.sha256"] = "pins"
    if mode in ("branches", "routed"):
        exact[repo / "docs" / "branches-inputs.sha256"] = "pins"
    if mode == "routed":
        exact[repo / "docs" / "routed-inputs.sha256"] = "pins"
    # Python can enumerate its import roots, including the package parent.
    exact[repo] = "source"
    roots = {
        dest: "replay",
        repo / "pxrd": "source",
        repo / "scripts": "source",
        native: "extension",
        environment: "environment",
        runtime: "runtime",
    }
    expected = set(titles + resources) | {"replay", "source", "extension", "environment"}
    return exact, roots, expected


def classify(path, exact, roots, scope):
    if path is None:
        return "pipe"
    if (
        "reference" in path.parts
        or path.name.endswith(("-results.json", "-results.partial"))
        or path.name in ("target.json", "tune.json", "test.json")
    ):
        return "forbidden"
    if path in exact:
        return exact[path]
    for base, category in roots.items():
        if path.is_relative_to(base):
            return category
    if str(path) in {"/dev/null", "/dev/zero", "/dev/random", "/dev/urandom"}:
        return "device"
    if path.parent == Path("/dev/shm") and path.name.startswith("sem."):
        return "semaphore"
    if not path.is_relative_to(scope) and any(path.is_relative_to(dir_) for dir_ in SYSTEM):
        return "system"
    return "undeclared"


def summarize(trace, allowed, scope):
    exact, roots, required = allowed
    operations, counts = Counter(), Counter()
    processes = set()
    sha = hashlib.sha256()
    invalid, databases, extensions = 0, 0, 0
    for data in trace:
        sha.update(data)
        try:
            pid, operation, path = opened(data.decode("utf-8"))
        except ValueError:
            invalid += 1
            continue
        processes.add(pid)
        operations[operation] += 1
        key = classify(path, exact, roots, scope)
        counts[key] += 1
        if key == "replay" and path.name == "expanded.db":
            databases += 1
        if key == "extension" and path.name.startswith("pxrd_") and path.suffix == ".so":
            extensions += 1
    missing = sorted(required.difference(counts))
    valid = not (
        invalid
        or missing
        or not databases
        or not extensions
        or counts["forbidden"]
        or counts["undeclared"]
    )
    return dict(
        accepted=valid,
        processes_with_open=len(processes),
        successful_opens=counts.total(),
        operations=operations,
        categories=counts,
        expanded_db=databases,
        native_modules=extensions,
        missing=missing,
        unparsed=invalid,
        trace_sha256=sha.hexdigest(),
    )


def execute(args):
    if args.workers < 1 or sys.prefix == sys.base_prefix:
        raise ValueError("expected a dedicated virtual environment and positive worker count")
    repo, scope, inputs, native = (
        p.resolve(strict=True) for p in (args.repo, args.archives, args.inputs, args.native)
    )
    dest = args.dest.parent.resolve(strict=True) / args.dest.name
    failed_trace = args.report.with_name(args.report.name + ".failed.trace.gz")
    if any(p.exists() or p.is_symlink() for p in (dest, args.report, failed_trace)):
        raise ValueError("expected fresh replay and report paths")
    env_root, runtime = Path(sys.prefix).resolve(), Path(sys.base_prefix).resolve()
    for p in (repo, inputs, native, env_root):
        if not p.is_relative_to(scope) or p == scope:
            raise ValueError("expected separate subdirectories of the archive workspace")
    paths = (repo, inputs, native, env_root, dest)
    if any(
        a.is_relative_to(b) for i, a in enumerate(paths) for j, b in enumerate(paths) if i != j
    ) or scope.is_relative_to(runtime):
        raise ValueError("overlapping replay paths")
    policy = groups(args.mode, repo, scope, inputs, dest, native, env_root, runtime)
    env = dict(
        PATH=f"{env_root}/bin:/usr/local/bin:/usr/bin:/bin",
        PYTHONPATH=os.pathsep.join(map(str, (native, repo))),
        PYTHONSAFEPATH="1",
        PYTHONDONTWRITEBYTECODE="1",
        LANG="C.UTF-8",
        TZ="UTC",
    )
    if args.mode == "retry":
        command = ["bash", repo / "scripts/replay_retry.sh", scope / ARCHIVES[0]]
    else:
        command = ["bash", repo / "scripts/replay_j_study.sh", args.mode + "-compact", scope]
    command.extend([inputs, dest, str(args.workers)])
    with tempfile.TemporaryDirectory(prefix="pxrd-opens-") as tmp:
        path = Path(tmp) / "opens"
        scratch = Path(tmp).resolve() / "empty"
        scratch.mkdir()
        policy[1][scratch] = "temporary"
        env.update(
            {name: str(scratch) for name in ("TMPDIR", "HOME", "MPLCONFIGDIR", "XDG_CACHE_HOME")}
        )
        options = [
            "strace",
            "-qq",
            "-z",
            "-f",
            "-y",
            "-s",
            "4096",
            "-e",
            "signal=none",
            "-e",
            "trace=" + OPERATIONS,
            "-o",
            path,
        ]
        result = subprocess.run(options + command, env=env, cwd=dest.parent)
        with path.open("rb") as trace:
            report = summarize(trace, policy, scope)
            if not report["accepted"]:
                trace.seek(0)
                with gzip.open(failed_trace, "xb", compresslevel=1) as diagnostic:
                    shutil.copyfileobj(trace, diagnostic)
    report.update(mode=args.mode, status=result.returncode)
    report["accepted"] &= result.returncode == 0
    with args.report.open("x") as out:
        print(json.dumps(report, indent=2, sort_keys=True), file=out)
    print(json.dumps(report, sort_keys=True), flush=True)
    if not report["accepted"]:
        raise SystemExit("incomplete or unapproved file-open history")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=tuple(RESOURCES))
    for field in ("repo", "archives", "inputs", "native", "dest", "report"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    os.umask(0o077)
    execute(parser.parse_args())
