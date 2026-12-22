#!/usr/bin/env bash
# Build the original B and the grouped probes. Start with the parent's checked drivers.
set -euo pipefail
s=benchmark/alignments/workflows/scaling
g=$s/dispatch
r=.pixi/workflows/rolling
u=.pixi/workflows/scaling/dispatch
export TARGET=${1:-native}
[[ $TARGET == native || $TARGET == broadwell ]]
v=$u/$TARGET
mkdir -p "$v"
bash "$g/build.sh"
bash "$g/plain.sh"
flags=(--Werror -O3 -g2)
if [[ $TARGET == broadwell ]]; then
    flags+=(--target-cpu broadwell --target-features=-gfni,-vaes,-vpclmulqdq,-avxvnni,-sha,-avx512f)
fi
sed '/^def main()/,$d' "$s/../blaze.mojo" > "$v/variants.mojo"
cat "$s/variants.inc" >> "$v/variants.mojo"
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$u/gate.o" -Xlinker -lstdc++ "$v/variants.mojo" -o "$v/baseline"
cp "$u"/{driver,original,hts_time,noodles_time} "$v/"
cp "$g"/{run.py,execute.sh,profile.py,latency.py} "$v/"
(cd "$v"; sha256sum run.py execute.sh driver original hts_time noodles_time profile.py latency.py plain sampled baseline > dispatch.sha256)
if [[ $TARGET == native ]]; then
    ln -sf "$PWD/$r/"{hts,noodles,measure,*.ref,*.bam} "$PWD/$s/sweep.py" "$v/"
else
    bash "$s/package.sh" > "$u/parent.tar"
    tar -C "$v" -rf "$u/parent.tar" run.py execute.sh driver original hts_time noodles_time profile.py latency.py plain sampled baseline dispatch.sha256
fi
