#!/usr/bin/env bash
set -euo pipefail
dst=.pixi/alignment-suite
h=$dst/samtools-1.25/htslib-1.25
g++ -std=c++17 -Wall -Werror -O3 benchmark/alignments/write.cpp -I"$h" "$h/libhts.a" -ldeflate -lz -lbz2 -llzma -lm -pthread -o "$dst/write_hts"
cargo build --locked --release --target-dir "$dst/rust" --manifest-path tests/alignments/readers/Cargo.toml --bin rewrite
mojo build --Werror -I . benchmark/alignments/write.mojo -o "$dst/write_blaze"
