#!/usr/bin/env bash
# Run the CPU retrieval, recovery, and database tests in the refit environment.
# The older decomposition pipelines have their own PyTorch and Dara environment.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
test -s expanded.db && test -s spans.bin || {
    echo "Run this check inside a prepared catalogue." >&2
    exit 2
}
python - "$repo/tests" <<'PY'
from pathlib import Path
import sys
import unittest

root = Path(sys.argv[1])
loader = unittest.TestLoader()
tests = unittest.TestSuite()
for path in sorted(root.glob("test_*.py")):
    if path.stem not in {"test_core", "test_phase"}:
        tests.addTests(loader.discover(str(root), pattern=path.name))
result = unittest.TextTestRunner().run(tests)
if result.skipped:
    print(result.skipped, file=sys.stderr)
if not result.wasSuccessful() or result.skipped or not result.testsRun:
    raise SystemExit(1)
PY
