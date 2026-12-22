#!/usr/bin/env bash
# Apply both guards to the original workload and its cursor counterpart.
set -euo pipefail
d=.pixi/workflows/scaling/junctions
for name in variants variants_cursor; do
    src="$d/variants_cursor.mojo"
    if [[ $name == variants ]]; then src="$d/../variants.mojo"; fi
    cp "$src" "$d/both/$name.mojo"
    pixi run mojo build --Werror -O3 -g2 -I "$PWD/$d/both" -Xlinker "$PWD/$d/gate.o" -Xlinker -lstdc++ "$d/both/$name.mojo" -o "$d/both/$name"
    strings "$d/both/$name" | grep -E 'short (core|word)' > "$d/both/$name.markers"
done
