#!/usr/bin/env bash
# Run from the repository root in the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/bam-run}
nv=$(realpath "${NVCOMP_ROOT:-.pixi/alignment-gpu/nv/nvidia/libnvcomp}")
trials=${TRIALS:-7}
mkdir -p "$out"
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -I"$nv/include" "$src/bam_device.cu" -L"$nv/lib64" -l:libnvcomp.so.6 \
    -Xlinker="-rpath,$nv/lib64" -ldeflate -lz -o "$out/bam_device"
mojo build -I . -I "$src" --Werror "$src/bam_cpu.mojo" -o "$out/bam_cpu"
python -B "$src/test_bam_device.py" "$out/bam_cpu" "$out/bam_device"
measure() {
    local ref="$out/$1.bin"
    "$out/bam_cpu" "$2" "$trials" "$ref" > "$out/${1}_cpu.csv"
    if ! "$out/bam_device" "$2" "$trials" "$ref" > "$out/${1}_gpu.csv" 2> "$out/${1}_startup.csv"; then
        cat "$out/${1}_startup.csv" >&2
        exit 1
    fi
}
measure synthetic "${DATA:-.pixi/alignment-suite/data}/synthetic.bam"
if [[ $# -ge 1 ]]; then
    measure hg "$1"
fi
python "$src/report_bam.py" "$out"
