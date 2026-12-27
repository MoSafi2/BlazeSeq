#!/usr/bin/env bash
# Run in the project's Pixi environment with the optional NVIDIA dependency.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/decode-run}
nv=$(realpath "${NVCOMP_ROOT:-.pixi/alignment-gpu/nv/nvidia/libnvcomp}")
trials=${TRIALS:-5}
mkdir -p "$out"
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -I"$nv/include" "$src/inflate.cu" -L"$nv/lib64" -l:libnvcomp.so.6 \
    -Xlinker="-rpath,$nv/lib64" -ldeflate -lz -o "$out/inflate"
mojo build -I . --Werror "$src/inflate_cpu.mojo" -o "$out/inflate_cpu"
python "$src/test_inflate.py" "$out/inflate"
if [[ ${COMPARE:-0} == 1 ]]; then
    mkdir -p "$out/direct"
    "$out/inflate" "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$trials" --compare > "$out/direct/synthetic.csv"
    if [[ $# -ge 1 ]]; then
        "$out/inflate" "$1" "$trials" --compare > "$out/direct/hg.csv"
    fi
    python "$src/report_direct.py" "$out/direct"
    exit 0
fi
measure() {
    "$out/inflate_cpu" "$2" "$trials" > "$out/${1}_cpu.csv"
    "$out/inflate" "$2" "$trials" > "$out/${1}_gpu.csv"
}
measure synthetic "${DATA:-.pixi/alignment-suite/data}/synthetic.bam"
if [[ $# -ge 1 ]]; then
    measure hg "$1"
fi
python "$src/report_inflate.py" "$out"
