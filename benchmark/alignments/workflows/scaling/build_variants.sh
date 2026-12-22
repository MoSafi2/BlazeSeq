#!/usr/bin/env bash
set -euo pipefail
s=benchmark/alignments/workflows/scaling
z=.pixi/workflows/scaling
mkdir -p "$z"
sed '/^def main()/,$d' "$s/../blaze.mojo" > "$z/variants.mojo"
cat "$s/variants.inc" >> "$z/variants.mojo"
g++ -std=c++17 -O3 -fPIC -Wall -Werror -c "$s/gate.cpp" -o "$z/gate.o"
pixi run mojo build --Werror -O3 -g2 -I . -Xlinker "$PWD/$z/gate.o" -Xlinker -lstdc++ "$z/variants.mojo" -o "$z/variants"
