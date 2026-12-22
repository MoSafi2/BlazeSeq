"""Insert one open-to-first-record clock pair into the existing checked drivers."""

from pathlib import Path
import sys

out = Path(sys.argv[1])
w = Path(__file__).resolve().parents[2]


def splice(src, markers):
    for old, new in markers:
        assert src.count(old) == 1, old
        src = src.replace(old, new)
    return src


hts = splice(
    (w / "hts.cpp").read_text(),
    [
        (
            "int main(",
            'extern "C" void begin_open();\nextern "C" void first_record();\nint main(',
        ),
        ("    auto fp = sam_open", "    begin_open();\n    auto fp = sam_open"),
        (
            "    while ((rc = sam_read1",
            "    if (sam_read1(fp, hdr, r) < 0) return 6;\n    first_record();\n    result.add(r, mode);\n    while ((rc = sam_read1",
        ),
    ],
)
(out / "hts_time.cpp").write_text(hts)
noodles = splice(
    (w / "noodles.rs").read_text(),
    [
        (
            "fn main()",
            'unsafe extern "C" { fn begin_open(); fn first_record(); }\nfn main()',
        ),
        (
            "    let f = File::open",
            "    unsafe { begin_open() };\n    let f = File::open",
        ),
        (
            "    while reader.read_record",
            "    assert_ne!(reader.read_record(&mut row)?, 0);\n    unsafe { first_record() };\n    stats.add(&row, mode)?;\n    while reader.read_record",
        ),
    ],
)
(out / "noodles_time.rs").write_text(noodles)
original = (w / "blaze.mojo").read_text().split("def main()")[0] + (
    w / "scaling/variants.inc"
).read_text()
original = splice(
    original,
    [
        (
            "    var slots = List[Chunk]",
            '    external_call["begin_open", NoneType]()\n    var slots = List[Chunk]',
        ),
        (
            "            while case .some(row) = r.next_view():",
            """            guard case .some(first) = r.next_view() else:
                abort("No records")
            external_call["first_record", NoneType]()
            summary.add(first)
            while case .some(row) = r.next_view():""",
        ),
    ],
)
(out / "original.mojo").write_text(original)
