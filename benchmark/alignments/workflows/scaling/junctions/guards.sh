#!/usr/bin/env bash
set -euo pipefail
d=.pixi/workflows/scaling/junctions
python3 -B benchmark/alignments/workflows/scaling/junctions/guards.py
for probe in core word both; do
    cp "$d/scan.mojo" "$d/$probe/"
    pixi run mojo build --Werror -O3 -g2 -I "$PWD/$d/$probe" -Xlinker "$PWD/$d/gate.o" -Xlinker "$PWD/$d/timer.o" -Xlinker -lstdc++ "$d/$probe/scan.mojo" -o "$d/$probe/driver"
    strings "$d/$probe/driver" |grep -E 'short (core|word)' > "$d/$probe/markers"
done
