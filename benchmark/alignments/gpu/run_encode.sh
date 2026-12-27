#!/usr/bin/env bash
# Run from the repo root inside the project Pixi environment.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/encode-run}
nv=$(realpath "${NVCOMP_ROOT:-.pixi/alignment-gpu/nv/nvidia/libnvcomp}")
sam=${SAMTOOLS:-samtools}
trials=${TRIALS:-5}
mkdir -p "$out"
work=$(mktemp -d "$(realpath "$out")/work.XXXXXXXX")
echo "Build, data and logs in $work"
unset BLAZESEQ_SORT_ON_CPU
cuda=("${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" -Xcompiler -fPIC --shared)
"${cuda[@]}" -I"$nv/include" "$src/deflate.cu" -L"$nv/lib64" -l:libnvcomp.so.6 \
    -Xlinker="-rpath,$nv/lib64" -o "$work/libencode.so"
"${cuda[@]}" -DSORT_BENCH "$src/hybrid.cu" -o "$work/libsort.so"
build=(mojo build -I . -I "$src" -I "$work" --Werror)
"${build[@]}" "$src/encode.mojo" -Xlinker "$work/libencode.so" -o "$work/encode"
"${build[@]}" "$src/coordinate_sort.mojo" -Xlinker "$work/libsort.so" -o "$work/cpu_sort"

# Keep the optional CUDA dependency out of the library. Recompile a local
# copy of the exact production writer with just its encoder import changed.
sed -e 's/^from \./from blazeseq.alignment./' \
    -e 's/from blazeseq.io.bgzf_writer import BgzfEncoder, BLOCK/from gpu_bgzf import BgzfEncoder, BLOCK/' \
    blazeseq/alignment/writer.mojo > "$work/device_writer.mojo"
sed -e 's/from blazeseq import BamReader, BamView, BamWriter/from blazeseq import BamReader, BamView\nfrom device_writer import BamWriter/' \
    -e 's/BamWriter(output, h, workers=workers, level=1/BamWriter(output, h, workers=Int(String(argv()[4])), level=Int(String(argv()[5]))/' \
    -e 's/len(a) != 4/len(a) != 6/' "$src/coordinate_sort.mojo" > "$work/gpu_sort.mojo"
grep -q 'from gpu_bgzf import' "$work/device_writer.mojo"
grep -q 'from device_writer import' "$work/gpu_sort.mojo"
grep -Fq 'Int(String(argv()[5]))' "$work/gpu_sort.mojo"
"${build[@]}" "$work/gpu_sort.mojo" -Xlinker "$work/libsort.so" \
    -Xlinker "$work/libencode.so" -o "$work/gpu_sort"
python -B "$src/test_encode.py" "$work/encode"
python -B "$src/sort_fixture.py" "${1:?provide coordinate-sorted BAM}" "$work/shuffled.bam"
"$work/cpu_sort" "$work/shuffled.bam" "$work/reference.bam" 16
python -B "$src/verify_sort.py" "$work/shuffled.bam" "$work/reference.bam"
gzip -dc "$work/reference.bam" > "$work/input.raw"
if [[ ${RESIDENT:-0} == 1 ]]; then
    "${cuda[@]}" -I"$nv/include" "$src/resident.cu" -L"$nv/lib64" -l:libnvcomp.so.6 \
        -Xlinker="-rpath,$nv/lib64" -o "$work/libresident.so"
    "${build[@]}" "$src/resident.mojo" -Xlinker "$work/libresident.so" -o "$work/resident"
    python -B "$src/test_resident.py" "$work/resident" "$work/gpu_sort"
    python -B "$src/benchmark_resident.py" "$work" "$trials" "$sam" "${@:2}"
    python -B "$src/time_sort.py" "$sam" "$work" "$work" "$trials"
    python -B "$src/verify_sort.py" "$work/shuffled.bam" "$work/resident2.bam" "$work/samtools.bam"
    cp "$work/samtools_sort.csv" "$out/"
    cp "$work/resident.csv" "$out/"
    exit 0
fi
python -B "$src/benchmark_encode.py" "$work" "$work/shuffled.bam" "$trials" "$sam" "${@:2}"
cp "$work/encode.csv" "$work/indexed.csv" "$out/"
