#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/fastq-run}
mkdir -p "$out"
out=$(realpath "$out")
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -Xcompiler -fPIC --shared "$src/hybrid.cu" -o "$out/libhybrid.so"
mojo build -I . -I "$src" --Werror "$src/bam_fastq.mojo" -Xlinker "$out/libhybrid.so" -o "$out/convert"
python -B "$src/test_fastq_device.py" "$out/convert"
python -B "$src/benchmark_fastq.py" "$out" "$out/convert" "$@"
