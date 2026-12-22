#!/usr/bin/env bash
set -euo pipefail
s=benchmark/alignments/workflows/scaling
j=$s/junctions
d=.pixi/workflows/scaling/junctions
mkdir -p "$d"
gcc -Wall -Werror -fPIC -O3 -c "$j/timer.c" -o "$d/timer.o"
g++ -std=c++17 -Wall -Werror -O3 -fPIC -c "$s/gate.cpp" -o "$d/gate.o"
{
    echo 'from std.sys import argv'
    echo 'from blazeseq import BamReader, CigarKind'
    sed '/^struct Consumer/,$d' "$s/variants.inc" | sed '$d'
    cat "$j/scan.inc"
} > "$d/scan.mojo"
pixi run mojo build --Werror -O3 -g2 -I . -Xlinker "$PWD/$d/gate.o" -Xlinker "$PWD/$d/timer.o" -Xlinker -lstdc++ "$d/scan.mojo" -o "$d/blaze"
h=${HTSLIB_PREFIX:?Set HTSLIB_PREFIX to the stock Bioconda installation}
g++ -std=c++17 -Wall -Wextra -Werror -O3 -g1 "$j/scan.cpp" "$d/timer.o" -I"$h/include" -L"$h/lib" -Wl,-rpath,"$h/lib" -lhts -o "$d/hts"
deps=${NOODLES_DEPS:-.pixi/workflows/rust/release/deps}
externs=()
for crate in noodles_bam noodles_sam noodles_bgzf; do
    libs=("$deps"/lib"$crate"-*.rlib)
    [[ ${#libs[@]} == 1 && -f ${libs[0]} ]]
    externs+=(--extern "$crate=${libs[0]}")
done
rustc -C opt-level=3 -C debuginfo=1 --edition=2024 -L "dependency=$deps" "${externs[@]}" -C link-arg="$PWD/$d/timer.o" "$j/scan.rs" -o "$d/noodles"
