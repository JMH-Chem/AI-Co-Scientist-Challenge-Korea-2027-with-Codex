"""Optional input-access audit for a clean inference replay.

Copy this module as sitecustomize.py into a dedicated Python guard directory
only for replay. It monitors common CPython events. It is not a sandbox and
does not cover native code or separate non-Python binaries.
"""

import os
import sys
from urllib.parse import unquote, urlsplit


def location(value):
    path = os.fsdecode(value)
    if path.startswith("file:"):
        path = unquote(urlsplit(path).path)
    return os.path.realpath(path)


def below(path, directory):
    return path == directory or path.startswith(directory + os.sep)


def allowed(path, root, bases):
    """Exclude earlier trials even if their paths contain a replay symlink."""
    parts = path.split(os.sep)
    if (
        "reference" in parts
        or parts[-1] in {"target.json", "test.json", "tune.json"}
        or parts[-1].endswith(("-results.json", "-results.partial"))
    ):
        return False
    return not below(path, root) or any(below(path, prefix) for prefix in bases)


def install():
    root = location(os.environ["PXRD_AUDIT_SCOPE"])
    items = os.environ["PXRD_AUDIT_ALLOW"].split(os.pathsep)
    bases = tuple(location(v) for v in items if v)
    if (
        not bases
        or not below(location(os.getcwd()), root)
        or any(below(root, path) for path in bases)
    ):
        raise ValueError("expected a clean working directory and narrow audit paths")

    def observe(event, args):
        if event not in {"open", "sqlite3.connect", "os.listdir", "os.scandir"}:
            return
        value = args[0] if args else None
        if value is None:
            value = "."
        if isinstance(value, int):
            return
        if not allowed(location(value), root, bases):
            print("PXRD_AUDIT_DENIED", event, file=sys.stderr, flush=True)
            raise PermissionError("path outside the declared inference inputs and working area")

    sys.addaudithook(observe)
    print("PXRD_AUDIT_ACTIVE", os.getpid(), file=sys.stderr, flush=True)


if __name__ == "sitecustomize":
    try:
        install()
    except Exception as exc:
        print("PXRD_AUDIT_CONFIGURATION_ERROR", type(exc).__name__, file=sys.stderr, flush=True)
        raise SystemExit(91) from exc
