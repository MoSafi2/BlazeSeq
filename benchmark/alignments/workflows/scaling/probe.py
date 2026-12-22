"""Instrument a disposable source copy. Abort on changed insertion points."""

from pathlib import Path
import shutil
import sys

here = Path(__file__).parent
tmp = Path(sys.argv[1])
tmp.mkdir(parents=True, exist_ok=True)
root = tmp / "blazeseq"
shutil.copytree("blazeseq", root, dirs_exist_ok=True)
shutil.copy2(here.parent / "blaze.mojo", tmp / "probe.mojo")


def inject(path, specs):
    s = path.read_text()
    if "from std.ffi import external_call" not in s:
        i = s.index("from ")
        s = s[:i] + "from std.ffi import external_call\n" + s[i:]
    for before, after in specs:
        assert s.count(before) == 1, (path, before, s.count(before))
        s = s.replace(before, after)
    path.write_text(s)


clock = 'external_call["probe_time", Int]()'


def add(k, val):
    return f'external_call["probe_add", NoneType]({k}, {val})'


def elapsed(k, t):
    return add(k, clock + " - " + t)


def around(line, k, name):
    indent = line[: len(line) - len(line.lstrip())]
    return (line, f"{indent}var {name} = {clock}\n{line}\n{indent}{elapsed(k,name)}")


inject(
    root / "io/_pool.mojo",
    [
        around("    p[].jobs.unsafe_ptr().unsafe_offset(i)[].run()", 0, "tjob"),
        (
            '            _check(\n                external_call["pthread_cond_wait", Int32](\n                    Pointer(to=p[].work), Pointer(to=p[].mutex)\n                )\n            )',
            "            var tsleep = "
            + clock
            + '\n            _check(\n                external_call["pthread_cond_wait", Int32](\n                    Pointer(to=p[].work), Pointer(to=p[].mutex)\n                )\n            )\n            '
            + elapsed(1, "tsleep"),
        ),
        (
            "        while p[].pending[i]:",
            '        external_call["probe_depth", NoneType](p[].input.count, Int(p[].pending[i]))\n        while p[].pending[i]:',
        ),
        (
            "                _ = p[].input.pop()\n                _unlock(p)\n                _execute(p, i)",
            "                _ = p[].input.pop()\n                _unlock(p)\n                var ta = "
            + clock
            + "\n                _execute(p, i)\n                "
            + elapsed(3, "ta"),
        ),
        (
            "            p[].waiting = i\n",
            "            var tw = " + clock + "\n            p[].waiting = i\n",
        ),
        (
            "            p[].waiting = -1",
            "            p[].waiting = -1\n            " + elapsed(2, "tw"),
        ),
    ],
)
inject(
    root / "io/bgzf.mojo",
    [
        (
            "        self.data.extend(data)",
            "        "
            + add(6, "len(data)")
            + "\n        "
            + add(7, "n")
            + "\n        self.data.extend(data)",
        ),
        around("        self._admit()", 4, "tadmit"),
        (
            "        self._pool.value().wait(i)",
            "        "
            + add(17, "self._members.count")
            + "\n        var tret = "
            + clock
            + "\n        self._pool.value().wait(i)\n        "
            + elapsed(15, "tret"),
        ),
        around("        dst.extend(self._out[self._pos : self._pos + n])", 18, "tcopy"),
        (
            "        self._pos += n",
            "        " + add(8, "n") + "\n        self._pos += n",
        ),
    ],
)
inject(
    root / "bam/batch.mojo",
    [
        around("                self._admit()", 4, "tadmit"),
        (
            "                self._pool.wait(i)\n                self._members.pop()",
            "                "
            + add(17, "self._members.count")
            + "\n                var tret = "
            + clock
            + "\n                self._pool.wait(i)\n                "
            + elapsed(15, "tret")
            + "\n                self._members.pop()",
        ),
        around("                    self._framer.frame(window)", 5, "tframe"),
        (
            "                if len(window.rows):",
            "                "
            + add(16, "len(window.rows)")
            + "\n                if len(window.rows):",
        ),
        (
            "            swap(self.partial, window.split)",
            "            "
            + add(10, "len(self.partial)")
            + "\n            swap(self.partial, window.split)",
        ),
    ],
)
inject(
    tmp / "probe.mojo",
    [
        around(
            "            for row in batch:\n                summary.add(row)",
            11,
            "trows",
        ),
        (
            "        while case .some(row) = r.next_view():\n            summary.add(row)",
            """        var count = 0
        while True:
            count += 1
            var sample = (count & 1023) == 1
            var start = CLOCK if sample else 0
            guard case .some(row) = r.next_view() else:
                break
            var got = CLOCK if sample else 0
            summary.add(row)
            if sample:
                var done = CLOCK
                VIEW
                CONSUMER""".replace("CLOCK", clock)
            .replace("VIEW", add(12, "got - start"))
            .replace("CONSUMER", add(13, "done - got")),
        ),
        around("    summary.emit()", 20, "temit"),
    ],
)
