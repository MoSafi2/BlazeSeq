#!/usr/bin/env bash
# Run in the project Pixi environment with a local coordinate-sorted fixture.
set -euo pipefail
src=benchmark/alignments/gpu
out=${OUT:-.pixi/alignment-gpu/sort}
trials=${TRIALS:-3}
image=${IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:4.5.1-1}
sam=${SAMTOOLS:-samtools}
profile=${PB_PROFILE:-defaults}
case "$profile" in
    defaults|gpuwrite) pb=parabricks_$profile ;;
    legacy) pb=parabricks ;;
    *) echo "PB_PROFILE must be defaults, gpuwrite or legacy" >&2; exit 2 ;;
esac
mkdir -p "$out"
work=$(mktemp -d "$(realpath "$out")/work.XXXXXXXX")
mkdir "$work/in" "$work/out"
cp "$src/time_sort.py" "$work/in/"
python -B "$src/sort_fixture.py" "${1:?provide coordinate-sorted BAM}" "$work/in/shuffled.bam"
python "$src/sort_reference.py" "$work/in/shuffled.bam" "$work/in/hg"
"${NVCC:-nvcc}" -ccbin "${CXX:-g++-13}" -std=c++17 -O3 -arch="${ARCH:-sm_89}" \
    -Xcompiler -fPIC --shared -DSORT_BENCH "$src/hybrid.cu" -o "$work/libsort.so"
mojo build -I . -I "$src" --Werror "$src/coordinate_sort.mojo" \
    -Xlinker "$work/libsort.so" -o "$work/gpusort"
unset BLAZESEQ_SORT_ON_CPU
docker run --rm --gpus all -e PB_PROFILE="$profile" --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$work/in:/inputs:ro" -v "$work/out:/output" -w /output --entrypoint python3 \
    "$image" /inputs/time_sort.py pbrun /inputs /output "$trials"
time_tool() {
    python "$src/time_sort.py" "$1" "$work/in" "$work/out" "$trials"
}
time_tool "$sam"
time_tool "$work/gpusort"
BLAZESEQ_SORT_ON_CPU=1 time_tool "$work/gpusort"
outputs=("$work/out/$pb.bam" "$work/out/"{blazeseq,cpu_comparator,samtools}.bam)
python -B "$src/verify_sort.py" "$work/in/shuffled.bam" "${outputs[@]}"
"$sam" quickcheck -v "${outputs[@]}"
cmp "$work/out/blazeseq.bam" "$work/out/cpu_comparator.bam"
for region in "${@:2}"; do
    count=$("$sam" view -c "${outputs[0]}" "$region")
    for bam in "${outputs[@]:1}"; do
        [[ $("$sam" view -c "$bam" "$region") == "$count" ]]
    done
    echo "$region $count"
done
cp "$work/out/"*_sort.csv "$out/"
echo "Local inputs, logs and outputs retained in $work"
