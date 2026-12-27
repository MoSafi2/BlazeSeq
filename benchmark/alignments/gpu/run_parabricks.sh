#!/usr/bin/env bash
# Run in the Pixi environment at the repo root, with Docker (CPU Parabricks control).
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/parabricks}
trials=${TRIALS:-3}
image=${IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1}
mkdir -p "$out"
out=$(realpath "$out")
work=$(mktemp -d "$out/work.XXXXXXXX")
mkdir "$work/in" "$work/out"
cp "$src/compare_cli.py" "$work/in/"
cp "${DATA:-.pixi/alignment-suite/data}/synthetic.bam" "$work/in/"
if [[ $# -ge 1 ]]; then cp "$1" "$work/in/hg.bam"; fi
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -Xcompiler -fPIC --shared -DPAIRED_BENCH "$src/hybrid.cu" -lz -o "$out/libpaired.so"
mojo build -I . -I "$src" --Werror "$src/fastq_once.mojo" \
    -Xlinker "$out/libpaired.so" -o "$out/paired"
python "$src/compare_cli.py" "$out/paired" "$work/in" "$work/out" "$trials"
docker run --rm --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$work/in:/inputs:ro" -v "$work/out:/output" -w /output --entrypoint python3 \
    "$image" /inputs/compare_cli.py pbrun /inputs /output "$trials"
for path in "$work/in/"*.bam; do
    name=$(basename "$path" .bam)
    python "$src/check_cli_fastq.py" "$work/out/${name}_blazeseq" "$work/out/${name}_parabricks"
done
cp "$work/out/"*.csv "$out/"
python "$src/report_cli.py" "$out"
echo "Local inputs, logs and outputs retained in $work"
