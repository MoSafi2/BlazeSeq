#!/usr/bin/env bash
# Paired control on the same binary. Change only the runtime's busy-wait setting.
set -euo pipefail
export MODULAR_NUM_THREADS=4
x=.pixi/workflows
p=$x/perf4
for pair in rna:mapq atac:flags rna:junctions ont:hp1 atac:fragments ont:yield; do
    file=${pair%:*}
    mode=${pair#*:}
    ref=$mode
    if [[ $mode == flags ]]; then ref=atac-flags; fi
    trials=1
    if [[ $mode == mapq ]]; then trials=3; fi
    for ((i=1;i<=trials;i++)); do
        settings="default zero"
        if [[ $i == 2 ]]; then settings="zero default"; fi
        for opt in $settings; do
            unset MODULAR_THREAD_BUSY_WAIT_US
            if [[ $opt == zero ]]; then export MODULAR_THREAD_BUSY_WAIT_US=0; fi
            for reader in scalar batch; do
                tag=$p/$mode.$reader.$opt$i
                taskset -c 8,6,10,12 perf stat -x, -o "$tag.csv" -e cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/branches/u,cpu_core/branch-misses/u -- "$x/measure" "$p/blaze" "$x/$file.bam" "$mode" 4 "$reader" > "$tag.txt"
                diff -q <(sed '$d' "$tag.txt" | LC_ALL=C sort) <(LC_ALL=C sort "$x/$ref.ref")
                echo "$tag $(tail -1 "$tag.txt")"
            done
        done
    done
done
