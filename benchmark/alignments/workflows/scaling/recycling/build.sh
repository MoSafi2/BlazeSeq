#!/usr/bin/env bash
# Run from the feature checkout with the workflow BAMs and references ready.
set -euo pipefail
w=benchmark/alignments/workflows
s=$w/scaling
b=$s/recycling
x=.pixi/workflows/recycling
mkdir -p "$x/base"
git archive 515060c2 blazeseq | tar -x -C "$x/base"
gcc -O2 "$w/../suite/measure.c" -o "$x/measure"
gcc -O3 -fPIC -shared "$s/kgen.c" -ldl -pthread -o "$x/kgen.so"
build() {
    pixi run mojo build --Werror -O3 -g2 -I "$1" -I "$w" "$2" -o "$x/$3"
}
build "$x/base" "$w/blaze.mojo" baseline
build "$x/base" "$b/hold.mojo" baseline_hold
build . "$w/blaze.mojo" blaze
build . "$b/hold.mojo" hold
build . "$b/cap.mojo" cap
