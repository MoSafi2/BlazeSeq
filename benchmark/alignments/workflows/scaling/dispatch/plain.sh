#!/usr/bin/env bash
# Separate first-record binaries from the unmodified traversal loops.
set -euo pipefail
s=benchmark/alignments/workflows/scaling
u=.pixi/workflows/scaling/dispatch
v=$u/${TARGET:-broadwell}
mkdir -p "$v"
python3 - "$u" "$v" <<'PY'
from pathlib import Path
import sys
u,v=map(Path,sys.argv[1:])
src=(u/'driver.mojo').read_text()
i=src.index('    guard case .some(row) = r.next_view()')
j=src.index('    while case .some(other)',i)
src=(src[:i]+src[j:]).replace('    external_call["begin_open", NoneType]()\n','')
(v/'plain.mojo').write_text(src)
PY
flags=(--Werror -O3 -g2)
if [[ ${TARGET:-broadwell} == broadwell ]]; then
    flags+=(--target-cpu broadwell --target-features=-gfni,-vaes,-vpclmulqdq,-avxvnni,-sha,-avx512f)
fi
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$u/gate.o" -Xlinker "$PWD/$u/dispatch.o" -Xlinker -lstdc++ "$v/plain.mojo" -o "$v/plain"
python3 - "$v" <<'PY'
from pathlib import Path
import sys
v=Path(sys.argv[1])
code=(v/'plain.mojo').read_text()
job='                s.slots.unsafe_offset(i)[].run()'
done='            if count == 0:\n                return'
assert code.count(job)==1 and code.count(done)==1
code=code.replace(job,'                external_call["job_start", NoneType]()\n'+job+'\n                external_call["job_end", NoneType]()')
code=code.replace(done,'            if count == 0:\n                external_call["worker_exit", NoneType]()\n                return')
(v/'sample.mojo').write_text(code)
PY
gcc -O3 -Wall -Werror -fPIC -c "$s/placement/sparse.c" -o "$v/sparse.o"
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$u/gate.o" -Xlinker "$PWD/$u/dispatch.o" -Xlinker "$PWD/$v/sparse.o" -Xlinker -lstdc++ "$v/sample.mojo" -o "$v/sampled"
