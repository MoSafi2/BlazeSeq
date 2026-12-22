#!/usr/bin/env bash
set -euo pipefail
x=.pixi/workflows
p=$x/perf4
mkdir -p "$p"
export MODULAR_NUM_THREADS=4
cpus=8,6,10,12
# Build once before collecting any counters.
if [[ ! -x $p/blaze ]]; then
    pixi run mojo build --Werror -O3 -g2 -I . benchmark/alignments/workflows/blaze.mojo -o "$p/blaze"
fi
if (( $# == 0 )); then set -- stat1 stat2 stat3 instructions cycles; fi
for stage in "$@"; do
    for pair in rna:mapq atac:flags rna:junctions ont:hp1 atac:fragments ont:yield; do
        file=${pair%:*}
        mode=${pair#*:}
        ref=$mode
        if [[ $mode == flags ]]; then ref=atac-flags; fi
        readers="scalar batch"
        if [[ $stage == stat2 || $stage == cycles ]]; then readers="batch scalar"; fi
        for reader in $readers; do
            tag=$p/$mode.$reader.$stage
            case $stage in
                stat*) args=(stat -x, -o "$tag.csv" -e cpu_core/cycles/u,cpu_core/instructions/u,cpu_core/branches/u,cpu_core/branch-misses/u);;
                instructions|cycles) period=32000011; if [[ $stage == cycles ]]; then period=10000019; fi
                    args=(record --user-callchains --call-graph dwarf,8192 -e "cpu_core/$stage/upp" -c "$period" -o "$tag.clean.data");;
                *) exit 2;;
            esac
            taskset -c "$cpus" perf "${args[@]}" -- "$p/blaze" "$x/$file.bam" "$mode" 4 "$reader" > "$tag.txt"
            diff -q <(LC_ALL=C sort "$tag.txt") <(LC_ALL=C sort "$x/$ref.ref")
            echo "OK $tag"
        done
    done
done
