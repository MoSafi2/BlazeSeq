#!/usr/bin/env bash
# Stage the same binaries and references as the parent sweep plus placement probes.
set -euo pipefail
s=benchmark/alignments/workflows/scaling
a=$s/placement
b=.pixi/workflows/scaling/placement
stage=$(mktemp -d)
trap 'rm -rf -- "$stage"' EXIT
bash "$s/package.sh" | tar -C "$stage" -xf -
cp "$a"/{run.py,execute.sh,sample.py,frequency.py,frequency.sh} "$b"/{traced,variants,sparse} "$stage/"
(cd "$stage"; sha256sum run.py execute.sh sample.py traced variants > placement.sha256)
(cd "$stage"; sha256sum sparse frequency.sh frequency.py > sparse.sha256)
tar -C "$stage" -cf - .
