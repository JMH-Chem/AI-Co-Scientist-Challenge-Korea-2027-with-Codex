#!/usr/bin/env bash
# Build the CPU extensions for precise search from a clean directory.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
target=${1:?new directory for CPU extensions}
python_exe=${2:-python}
mkdir "$target"
target=$(realpath "$target")
includes=$("$python_exe" -m pybind11 --includes)
read -r -a flags <<<"$includes"
for spec in expand/kernel:cpu refit/response:response lattice/lattice:lattice prototypes/rings:rings prototypes/centering:centering; do
    module=${spec#*:}
    source=${spec%:*}
    "${CXX:-g++}" -O3 -std=c++17 -march=native -fPIC -shared -fvisibility=hidden \
        "${flags[@]}" "$repo/pxrd/$source.cpp" -o "$target/pxrd_$module.so"
done
PYTHONSAFEPATH=1 PYTHONPATH="$target" "$python_exe" - "$target" <<'PY'
from importlib import import_module
from pathlib import Path
import sys

for name, kernels in (
    ("cpu", ("reciprocal", "integrated")),
    ("response", ("render", "information")),
    ("lattice", ("signals",)),
    ("centering", ("index_centered",)),
    ("rings", ("search", "screen", "index_cells", "rank_cells", "index_ortho", "rank_ortho",
               "index_mono", "rank_mono", "rank_cells_root", "rank_ortho_root")),
):
    mod = import_module("pxrd_" + name)
    if Path(mod.__file__).parent != Path(sys.argv[1]) or not all(hasattr(mod, k) for k in kernels):
        raise RuntimeError("incompatible extension " + name)
    print(mod.__name__, "OK")
PY
