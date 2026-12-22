#!/usr/bin/env bash
set -euo pipefail
s=benchmark/alignments/workflows/scaling
a=$s/placement
b=.pixi/workflows/scaling/placement
mkdir -p "$b/src"
cp -R blazeseq "$b/src/"
cp "$s/../blaze.mojo" "$b/src/"
python3 - "$b/src/blazeseq/io/_pool.mojo" <<'PY'
import sys
from pathlib import Path
p=Path(sys.argv[1])
src=p.read_text()
job="    p[].jobs.unsafe_ptr().unsafe_offset(i)[].run()"
for old,new in [
    ('"pthread_cond_wait"', '"timed_wait"'),
    ('"pthread_mutex_lock"', '"timed_lock"'),
    ('"pthread_cond_signal"', '"timed_signal"'),
    (job,'    external_call["job_start", NoneType]()\n'+job+'\n    external_call["job_end", NoneType]()'),
    ("        if p[].stop:\n            _unlock(p)","""            if not p[].stop and not (p[].input.count or p[].fields.count):
                external_call["no_work", NoneType]()
        if p[].stop:
            _unlock(p)
            external_call["worker_exit", NoneType]()""")]:
    assert old in src,old
    src=src.replace(old,new)
p.write_text(src)
PY
flags=(--Werror -O3 -g2 --target-cpu broadwell --target-features=-gfni,-vaes,-vpclmulqdq,-avxvnni,-sha,-avx512f)
gcc -fPIC -O3 -Wall -Werror -c "$a/cpu.c" -o "$b/cpu.o"
pixi run mojo build "${flags[@]}" -I "$b/src" -Xlinker "$PWD/$b/cpu.o" "$b/src/blaze.mojo" -o "$b/traced"
sed '/^def main()/,$d' "$s/../blaze.mojo" > "$b/variants.mojo"
cat "$s/variants.inc" >> "$b/variants.mojo"
g++ -std=c++17 -O3 -fPIC -Wall -Werror -c "$s/gate.cpp" -o "$b/gate.o"
pixi run mojo build "${flags[@]}" -I . -Xlinker "$PWD/$b/gate.o" -Xlinker -lstdc++ "$b/variants.mojo" -o "$b/variants"
gcc -fPIC -O3 -Wall -Werror -c "$a/sparse.c" -o "$b/sparse.o"
pixi run mojo build "${flags[@]}" -I "$b/src" -Xlinker "$PWD/$b/sparse.o" "$b/src/blaze.mojo" -o "$b/sparse"
