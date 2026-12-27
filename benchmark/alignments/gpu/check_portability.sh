#!/usr/bin/env bash
# Cross-build all public BAM device paths. Does not execute a target binary.
set -euo pipefail
out=${OUT:-.pixi/alignment-gpu/portable}
mkdir -p "$out"
if [[ $# == 0 ]]; then
    set -- gfx942 gfx1100
fi
for target in "$@"; do
    for test in batch fields gather writer; do
        mojo build --Werror -I . --target-accelerator="$target" \
            "tests/gpu/test_bam_$test.mojo" -o "$out/$target-$test"
        echo "$target $test compiled"
    done
done
