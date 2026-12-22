#!/usr/bin/env bash
# Run after build_variants.sh. Change only descriptor capacity in a disposable copy.
set -euo pipefail
s=benchmark/alignments/workflows/scaling
z=.pixi/workflows/scaling
d=$z/reserve
mkdir -p "$d"
cp -R blazeseq "$d/"
cp "$s/../blaze.mojo" "$z/variants.mojo" "$d/"
python3 - "$d/blazeseq/bam/batch.mojo" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])
text=p.read_text()
for old,new in [
    ("    var maximum: Int\n","    var maximum: Int\n    var prior_rows: Int\n"),
    ("        self.maximum = maximum\n","        self.maximum = maximum\n        self.prior_rows = 0\n"),
    ("                    self._framer.frame(window)", """                    var last = self._framer.prior_rows
                    window.rows.reserve(last + last // 8)
                    self._framer.frame(window)
                    self._framer.prior_rows = len(window.rows)""")]:
    assert text.count(old)==1,old
    text=text.replace(old,new)
p.write_text(text)
PY
pixi run mojo build --Werror -O3 -g2 -I "$d" "$d/blaze.mojo" -o "$d/blaze"
pixi run mojo build --Werror -O3 -g2 -I "$d" -Xlinker "$PWD/$z/gate.o" -Xlinker -lstdc++ "$d/variants.mojo" -o "$d/variants"
gcc -O3 -Wall -Werror -fPIC -shared "$s/kgen.c" -ldl -pthread -o "$z/kgen.so"
