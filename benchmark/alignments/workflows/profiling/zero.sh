#!/usr/bin/env bash
set -euo pipefail
export MODULAR_THREAD_BUSY_WAIT_US=0 MODULAR_NUM_THREADS=4
x=.pixi/workflows
p=$x/perf4
out=benchmark/alignments/workflows/profiling
taskset -c 18 python3 "$out/threads.py"
for event in instructions cycles; do
    period=32000011
    if [[ $event == cycles ]]; then period=10000019; fi
    tag=mapq.zero.$event
    taskset -c 8,6,10,12 perf record --user-callchains --call-graph dwarf,8192 -e "cpu_core/$event/upp" -c "$period" -o "$p/$tag.clean.data" -- "$p/blaze" "$x/rna.bam" mapq 4 scalar > "$p/$tag.txt"
    diff "$x/mapq.ref" "$p/$tag.txt"
done
