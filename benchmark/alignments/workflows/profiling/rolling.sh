#!/usr/bin/env bash
# Collect post-change counters independently of the wall-time benchmark.
set -euo pipefail
export MODULAR_NUM_THREADS=4
unset MODULAR_THREAD_BUSY_WAIT_US
r=${1:-.pixi/workflows/rolling}
for pair in rna:mapq atac:flags rna:junctions ont:hp1 atac:fragments ont:yield; do
    file=${pair%:*}
    mode=${pair#*:}
    ref=$mode
    if [[ $mode == flags ]]; then ref=atac-flags; fi
    for reader in scalar batch; do
        tag=$r/$mode.$reader
        taskset -c 8,6,10,12 perf stat -x, -o "$tag.stat" -e cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/branches/u,cpu_core/branch-misses/u -- "$r/blaze" "$r/$file.bam" "$mode" 4 "$reader" > "$tag.txt"
        diff -q <(LC_ALL=C sort "$tag.txt") <(LC_ALL=C sort "$r/$ref.ref")
        echo "OK $tag"
    done
done
for reader in scalar batch; do
    tag=$r/mapq.$reader.cycles
    taskset -c 8,6,10,12 perf record --user-callchains --call-graph dwarf,8192 -e cpu_core/cycles/upp -c 10000019 -o "$tag.clean.data" -- "$r/blaze" "$r/rna.bam" mapq 4 "$reader" > "$tag.txt"
    diff "$r/mapq.ref" "$tag.txt"
done
out=benchmark/alignments/workflows/profiling
python3 "$out/stacks.py" "$r"/mapq.*.cycles.clean.data
for reader in scalar batch; do
    tag=mapq.$reader.cycles
    perl .pixi/workflows/perf4/flamegraph.pl --hash --width 1550 \
        --title "Rolling BGZF / MAPQ / $reader / cycles / four cores" \
        "$r/$tag.folded" > "$r/$tag.svg"
done
