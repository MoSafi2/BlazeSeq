"""Generate isolated checked-load experiments. Do not edit the library checkout."""

import shutil
from pathlib import Path

d = Path(".pixi/workflows/scaling/junctions")
for name in ["core", "word", "both"]:
    path = d / name / "blazeseq"
    shutil.copytree("blazeseq", path, dirs_exist_ok=True)
    if name in ("core", "both"):
        f = path / "bam/decode.mojo"
        src = f.read_text()
        marker = "    def core(self, d: Span[Byte, _]) -> _Core:\n"
        assert src.count(marker) == 1
        f.write_text(
            src.replace(
                marker,
                marker
                + """        from std.os import abort
        if len(d) < 32:
            abort("short core")
""",
            )
        )
    if name in ("word", "both"):
        f = path / "alignment/fields.mojo"
        src = f.read_text()
        marker = "def _le32(data: Span[Byte, _], p: Int) -> Int:\n"
        assert src.count(marker) == 1
        f.write_text(
            src.replace(
                marker,
                marker
                + """    from std.os import abort
    if p < 0 or p > len(data) - 4:
        abort("short word")
""",
            )
        )
