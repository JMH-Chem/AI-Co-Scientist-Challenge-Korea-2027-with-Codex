#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
g++ -O3 -march=native -std=c++17 -fPIC -shared -fvisibility=hidden \
  -I"$(work/bin/python -c "import sysconfig;print(sysconfig.get_path('include'))")" \
  -Iwork/lib/python3.12/site-packages/torch/include \
  "$repo/pxrd/expand/kernel.cpp" -o pxrd_cpu.so.new
mv pxrd_cpu.so.new pxrd_cpu.so
