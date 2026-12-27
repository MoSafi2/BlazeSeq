#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/hybrid-run}
trials=${TRIALS:-7}
window=${WINDOW_KIB:-32768}
mkdir -p "$out"
out=$(realpath "$out")
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -Xcompiler -fPIC --shared "$src/hybrid.cu" -o "$out/libhybrid.so"
mojo build -I . --Werror "$src/hybrid.mojo" -Xlinker "$out/libhybrid.so" -o "$out/hybrid"
mojo build -I . -I "$src" --Werror "$src/bam_cpu.mojo" -o "$out/bam_cpu"
python -B "$src/test_hybrid.py" "$out/bam_cpu" "$out/hybrid"
measure() {
    local ref="$out/$1.bin"
    "$out/bam_cpu" "$2" "$trials" "$ref" > "$out/${1}_cpu.csv"
    "$out/hybrid" "$2" "$trials" "$ref" "$window" > "$out/${1}_hybrid.csv"
}
measure synthetic "${DATA:-.pixi/alignment-suite/data}/synthetic.bam"
if [[ $# -ge 1 ]]; then
    measure hg "$1"
    if [[ ${SWEEP:-0} == 1 ]]; then
        for size in 8192 16384 32768; do
            "$out/hybrid" "$1" "$trials" "$out/hg.bin" "$size" 16 > "$out/sweep_$size.csv"
        done
    fi
fi
python "$src/report_hybrid.py" "$out"
