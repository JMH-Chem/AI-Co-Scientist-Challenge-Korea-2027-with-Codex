#!/usr/bin/env bash
# Run from a dedicated work directory. Do not put contest data in Git.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
if [[ ! -d pxrd-challenge ]]; then
    unzip -q "${1:?Pass the original competition ZIP as argument 1}" 'pxrd-challenge/*'
fi
printf '%s  %s\n' fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f pxrd-challenge/SHA256SUMS-val | sha256sum -c -
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)

uv venv --allow-existing --python 3.12.14 venv
uv venv --allow-existing --python 3.12.14 work
uv pip install --python venv/bin/python -r pxrd-challenge/requirements.txt
uv pip install --python work/bin/python --index https://download.pytorch.org/whl/cpu --no-deps 'torch==2.10.0+cpu'
uv pip install --python work/bin/python -r "$repo/requirements-cpu.txt"
uv pip check --python work/bin/python

checkout_source() {
    if [[ ! -d "$1/.git" ]]; then
        git clone --quiet "$2" "$1"
        git -C "$1" checkout --quiet --detach "$3"
    fi
    [[ $(git -C "$1" rev-parse HEAD) == "$3" ]]
    git -C "$1" diff --exit-code HEAD
}
checkout_source XDecomposer https://github.com/Licht0812/XDecomposer.git 3aec2505fa7de0f0f1e8b8f01f8b1f4bc8b96bf1
checkout_source PhaseDifformer https://github.com/quantumbeam/PhaseDifformer.git 8bfeb7cac5eb3149b020ea30b1eecb13457bd12e
get_asset() {
    if [[ ! -f "$1" ]]; then
        curl --fail --location --retry 3 --output "$1" "$2"
    fi
    printf '%s  %s\n' "$3" "$1" | sha256sum -c -
}
releases=https://github.com/Licht0812/XDecomposer/releases/download
get_asset MP500.db "$releases/d_0.0.1/MP500.db" 2d48111ef27ffe5a9f2164acb24303cb3aaeda0f547d6489142eb6791f67fb08
get_asset checkpoints.zip "$releases/V_0.0.1/checkpoints.zip" 1a7125e2dddf2deaf29647a20d32349bd011749a2f2611e160fb519390b562b7
get_asset bgmn.zip https://cedergrouphub.github.io/dara/_static/bgmnwin_Linux.zip d0f94224a9d422a7fdd13e8d29626e3e6df6ec0700aefe614414aabede7c1869
unzip -qo checkpoints.zip '*latest.pt' -x '__MACOSX/*'
bgmn=work/lib/python3.12/site-packages/dara/bgmn
unzip -qo bgmn.zip 'BGMNwin/*' -d "$bgmn"
chmod +x "$bgmn"/BGMNwin/{bgmn,teil,eflech,output}
