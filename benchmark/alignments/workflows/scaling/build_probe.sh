#!/usr/bin/env bash
set -euo pipefail
s=benchmark/alignments/workflows/scaling
z=.pixi/workflows/scaling
python3 "$s/probe.py" "$z/probe"
gcc -Wall -Werror -fPIC -O3 -c "$s/probe.c" -o "$z/trace.o"
pixi run mojo build --Werror -O3 -g2 -I "$z/probe" -Xlinker "$PWD/$z/trace.o" "$z/probe/probe.mojo" -o "$z/instrumented"
