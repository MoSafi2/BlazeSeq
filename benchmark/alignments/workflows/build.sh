#!/usr/bin/env bash
# Run from the project root, pointing at a stock HTSlib installation.
set -euo pipefail
w=benchmark/alignments/workflows
x=${1:-.pixi/workflows}
h=${HTSLIB_PREFIX:?Set HTSLIB_PREFIX to the directory containing include and lib}
mkdir -p "$x"
gcc -O2 benchmark/alignments/suite/measure.c -o "$x/measure"
g++ -std=c++17 -Wall -Wextra -Werror -O3 -g1 "$w/hts.cpp" -I"$h/include" \
    -L"$h/lib" -Wl,-rpath,"$h/lib" -lhts -o "$x/hts"
pixi run mojo build --Werror -O3 -g2 -I . "$w/blaze.mojo" -o "$x/blaze"

# Reuse the comparison suite's pinned dependencies and libdeflate feature.
cargo build --locked --release --manifest-path benchmark/alignments/readers/Cargo.toml \
    --target-dir "$x/rust" --bin suite
deps=$x/rust/release/deps
externs=()
for crate in noodles_bam noodles_sam noodles_bgzf; do
    libs=("$deps"/lib"$crate"-*.rlib)
    if [[ ${#libs[@]} != 1 || ! -f ${libs[0]} ]]; then
        echo "Expected a unique $crate in $deps. Use a fresh build directory." >&2
        exit 1
    fi
    externs+=(--extern "$crate=${libs[0]}")
done
rustc -C opt-level=3 -C debuginfo=1 --edition=2024 -L "dependency=$deps" \
    "${externs[@]}" "$w/noodles.rs" -o "$x/noodles"
