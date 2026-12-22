#!/usr/bin/env bash
# Build the public view and batch driver and the dedicated rolling producer B.
set -euo pipefail
s=benchmark/alignments/workflows/scaling
v=.pixi/workflows/scaling/bounds
mkdir -p "$v"
src=${1:-.}
label=${2:-after}
sed '/^def main()/,$d' "$s/../blaze.mojo" > "$v/variants.mojo"
cat "$s/variants.inc" >> "$v/variants.mojo"
g++ -std=c++17 -O3 -fPIC -Wall -Werror -c "$s/gate.cpp" -o "$v/gate.o"
pixi run mojo build --Werror -O3 -g2 -I "$src" -Xlinker "$PWD/$v/gate.o" -Xlinker -lstdc++ "$v/variants.mojo" -o "$v/$label-B"
pixi run mojo build --Werror -O3 -g2 -I "$src" "$s/../blaze.mojo" -o "$v/$label-public"
