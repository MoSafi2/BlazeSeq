#!/usr/bin/env bash
set -euo pipefail
w=benchmark/alignments/workflows
s=$w/scaling
g=$s/dispatch
u=.pixi/workflows/scaling/dispatch
mkdir -p "$u"
sed '/^def main()/,$d' "$w/blaze.mojo" > "$u/driver.mojo"
sed '/^struct Producer/,$d' "$s/variants.inc" | sed '$d' >> "$u/driver.mojo"
sed -n '/^struct Input/,/^struct Consumer/{ /^struct Input/i @fieldwise_init
/^struct Consumer/d
p
}' "$s/variants.inc" | sed '$d' >> "$u/driver.mojo"
cat "$g/dispatch.inc" >> "$u/driver.mojo"
gcc -Wall -Werror -fPIC -O3 -c "$g/clock.c" -o "$u/clock.o"
g++ -std=c++17 -Wall -Werror -O3 -fPIC -c "$s/gate.cpp" -o "$u/gate.o"
g++ -std=c++17 -Wall -Werror -O3 -fPIC -c "$g/dispatch.cpp" -o "$u/dispatch.o"
flags=(--Werror -O3 -g2)
if [[ ${TARGET:-broadwell} == broadwell ]]; then
    flags+=(--target-cpu broadwell --target-features=-gfni,-vaes,-vpclmulqdq,-avxvnni,-sha,-avx512f)
fi
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$u/gate.o" -Xlinker "$PWD/$u/dispatch.o" -Xlinker "$PWD/$u/clock.o" -Xlinker -lstdc++ "$u/driver.mojo" -o "$u/driver"
python3 -B "$g/peers.py" "$u"
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$u/gate.o" -Xlinker "$PWD/$u/clock.o" -Xlinker -lstdc++ "$u/original.mojo" -o "$u/original"
h=${HTSLIB_PREFIX:?Set HTSLIB_PREFIX to the stock Bioconda installation}
g++ -std=c++17 -Wall -Wextra -Werror -O3 -g1 "$u/hts_time.cpp" "$u/clock.o" -I"$h/include" -L"$h/lib" -Wl,-rpath,"$h/lib" -lhts -o "$u/hts_time"
deps=${NOODLES_DEPS:-.pixi/workflows/rust/release/deps}
externs=()
for crate in noodles_bam noodles_sam noodles_bgzf; do
    libs=("$deps"/lib"$crate"-*.rlib)
    [[ ${#libs[@]} == 1 && -f ${libs[0]} ]]
    externs+=(--extern "$crate=${libs[0]}")
done
rustc -C opt-level=3 -C debuginfo=1 --edition=2024 -L "dependency=$deps" "${externs[@]}" -C link-arg="$PWD/$u/clock.o" "$u/noodles_time.rs" -o "$u/noodles_time"
