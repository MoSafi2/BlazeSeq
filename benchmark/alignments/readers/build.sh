#!/usr/bin/env bash
# Run from the repository root with the pinned LDC toolchain on PATH.
# Use a fresh clone of Sambamba. Its release target generates build files.
set -euo pipefail
src=benchmark/alignments/readers
s=$(realpath "${1:?pass the Sambamba source directory}")
bin=$(realpath -m "${2:?pass a scratch bin directory}")
test "$(git -C "$s" rev-parse HEAD)" = dba65af68708859203338caa04ac62265fcebeab
mkdir -p "$bin"
pixi run mojo build --Werror -I . "$src/scan.mojo" -o "$bin/blaze"
cargo build --locked --release --manifest-path "$src/Cargo.toml" --target-dir "$bin/rust"
cp "$bin/rust/release/compare-bam" "$bin/noodles"
ldc2 -O3 -release -enable-inlining -boundscheck=off -singleobj \
    -I="$s/BioD" -I="$s/BioD/contrib/msgpack-d/src" -I="$s" -J="$s" -i \
    -L-lz "$src/scan.d" -of="$bin/biod"
make -C "$s" release LDFLAGS= LIBS="-L-lz -L-l:liblz4.so.1"
cp "$s/bin/sambamba-1.0.1" "$bin/sambamba"
standard=$(realpath "${3:?pass the standard samtools 1.25 build directory}")
h="$standard/htslib-1.25"
libs=("$h/libhts.a" -ldeflate -lz -lbz2 -llzma -lm -pthread)
g++ -std=c++17 -Wall -Werror -O3 -I"$h" "$src/hts.cpp" "${libs[@]}" -o "$bin/htslib"
gcc -O3 -I"$h" "$h/test/test_view.c" "${libs[@]}" -o "$bin/test_view"
cp "$standard/samtools" "$bin/samtools"

# Use the locked dependencies and feature selection with the upstream example.
mkdir -p "$bin/control/examples" "$bin/control/src"
cp "$src"/Cargo.{lock,toml} "$bin/control/"
cp "$src/src/main.rs" "$bin/control/src/"
cp "${CARGO_HOME:-$HOME/.cargo}"/registry/src/*/noodles-bam-0.101.0/examples/bam_count.rs "$bin/control/examples/"
cargo build --locked --release --example bam_count --manifest-path "$bin/control/Cargo.toml" --target-dir "$bin/rust"
cp "$bin/rust/release/examples/bam_count" "$bin/bam_count"
