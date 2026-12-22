#!/usr/bin/env bash
# Change only the traversal in the compiled Mojo probe.
set -euo pipefail
d=.pixi/workflows/scaling/junctions
sed 's/for op in row.cigar():/var cursor = row.cigar().cursor()\n                while case .some(op) = cursor.next_op():/' "$d/scan.mojo" > "$d/cursor.mojo"
grep -q cursor.next_op "$d/cursor.mojo"
pixi run mojo build --Werror -O3 -g2 -I . -Xlinker "$PWD/$d/gate.o" -Xlinker "$PWD/$d/timer.o" -Xlinker -lstdc++ "$d/cursor.mojo" -o "$d/cursor"
s=benchmark/alignments/workflows/scaling
{
    sed '/^def main()/,$d' "$s/../blaze.mojo" | sed 's/for op in r.cigar():/var cursor = r.cigar().cursor()\n            while case .some(op) = cursor.next_op():/'
    cat "$s/variants.inc"
} > "$d/variants_cursor.mojo"
grep -q cursor.next_op "$d/variants_cursor.mojo"
pixi run mojo build --Werror -O3 -g2 -I . -Xlinker "$PWD/$d/gate.o" -Xlinker -lstdc++ "$d/variants_cursor.mojo" -o "$d/variants_cursor"
