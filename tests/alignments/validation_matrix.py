"""Probe what each sequential API rejects, without timing or formatting records."""

import argparse
import csv
from pathlib import Path
import struct
import subprocess
import tempfile
import zlib

from common import BIN, command, metadata

HEADER = b"@HD\tVN:1.6\n@SQ\tSN:ref\tLN:1000\n"
DRIVERS = (
    ("blaze", "scan"),
    ("blaze", "encoded"),
    ("blaze", "access"),
    ("blaze", "validate-encoded"),
    ("blaze", "full"),
    ("htslib", "scan"),
    ("htslib", "aux"),
    ("noodles", "scan"),
    ("noodles", "access"),
    ("noodles", "full"),
)


def member(raw, extra=b""):
    payload = zlib.compress(raw, wbits=-15) + extra
    return (
        bytes.fromhex("1f8b08040000000000ff060042430200")
        + struct.pack("<H", len(payload) + 25)
        + payload
        + struct.pack("<II", zlib.crc32(raw), len(raw))
    )


def bam(
    name=b"q\0",
    tid=0,
    pos=0,
    mate=-1,
    mpos=-1,
    flag=0,
    cigar=(32,),
    scores=b"\x1e\x1e",
    tags=b"",
    text=HEADER,
):
    header = (
        b"BAM\x01"
        + struct.pack("<I", len(text))
        + text
        + struct.pack("<II4sI", 1, 4, b"ref\0", 1000)
    )
    core = struct.pack(
        "<iiBBHHHiiii",
        tid,
        pos,
        len(name),
        60,
        4681,
        len(cigar),
        flag,
        2,
        mate,
        mpos,
        0,
    )
    body = (
        core + name + struct.pack(f"<{len(cigar)}I", *cigar) + b"\x12" + scores + tags
    )
    return header + struct.pack("<I", len(body)) + body


def bam_cases():
    eof = member(b"")
    normal = bam()
    yield "valid", member(normal) + eof
    yield "missing_eof_marker", member(normal)
    yield "partial_body", member(normal[:-1]) + eof
    yield "extra_deflate_byte", member(normal, b"\0") + eof
    bad = bytearray(member(normal))
    bad[-8] ^= 1
    yield "crc", bytes(bad) + eof
    for name, fields in {
        "dictionary_length": dict(text=HEADER.replace(b"1000", b"1001")),
        "quality_overrun": dict(scores=b"\x1e"),
        "ref_past_dictionary": dict(tid=1),
        "mate_past_dictionary": dict(mate=1, mpos=0),
        "ref_below_minus_one": dict(tid=-2),
        "pos_below_minus_one": dict(pos=-2),
        "mate_pos_below_minus_one": dict(mpos=-2),
        "qname_missing_nul": dict(name=b"qx"),
        "qname_empty": dict(name=b"\0"),
        "qname_at": dict(name=b"q@r\0"),
        "qname_space": dict(name=b"q r\0"),
        "qname_inner_nul": dict(name=b"q\0r\0"),
        "cigar_opcode": dict(cigar=(32, 31)),  # 2M, then code 15
        "cigar_seq": dict(cigar=(16,)),  # 1M vs two bases
        "unmapped_cigar_seq": dict(flag=4, cigar=(16,)),
        "cg_wrong_type": dict(cigar=(36, 35), tags=b"CGZbad\0"),  # 2S2N
        "cg_empty": dict(cigar=(36, 35), tags=b"CGBI" + struct.pack("<I", 0)),
        "score_94": dict(scores=b"\x1e\x5e"),
        "mixed_missing_first": dict(scores=b"\xff\x1e"),
        "mixed_missing_last": dict(scores=b"\x1e\xff"),
        "all_missing": dict(scores=b"\xff\xff"),
        "duplicate_key": dict(tags=b"NMC\x01NMC\x02"),
        "invalid_key_first": dict(tags=b"0XC\x01"),
        "invalid_key_second": dict(tags=b"X!C\x01"),
        "unknown_type": dict(tags=b"XY?\x01"),
        "incomplete_tag": dict(tags=b"XY"),
        "short_integer": dict(tags=b"XYi\x01"),
        "bad_tail": dict(tags=b"NMC\x01XYi\x01"),
        "cg_bad_tail": dict(cigar=(36, 35), tags=b"NMC\x01XYi\x01"),
        "huge_array": dict(tags=b"XYBI" + struct.pack("<I", 0xFFFFFFFF)),
        "unterminated_string": dict(tags=b"XYZabc"),
        "invalid_character": dict(tags=b"XYA "),
        "odd_hex": dict(tags=b"XYHABC\0"),
        "invalid_hex": dict(tags=b"XYHGZ\0"),
        "lowercase_hex": dict(tags=b"XYHab\0"),
        "unknown_array_type": dict(tags=b"XYB?" + struct.pack("<I", 0)),
        "short_array": dict(tags=b"XYBC" + struct.pack("<I", 2) + b"\x01"),
        "nonprintable_string": dict(tags=b"XYZ\x01\0"),
        "zero_length_op": dict(cigar=(32, 1)),  # 2M0I
    }.items():
        yield name, member(bam(**fields)) + eof


def sam_cases():
    row = b"q\t0\tref\t1\t60\t2M\t*\t0\t0\tAC\t??"
    yield "valid", HEADER + row + b"\n"
    for name, (index, replacement) in {
        "qname_at": (0, b"q@r"),
        "qname_space": (0, b"q r"),
        "qname_empty": (0, b""),
        "unknown_reference": (2, b"unknown"),
        "unknown_mate": (6, b"unknown"),
        "flag_overflow": (1, b"65536"),
        "mapq_overflow": (4, b"256"),
        "cigar_opcode": (5, b"2Q"),
        "cigar_seq": (5, b"1M"),
        "bad_sequence": (9, b"A1"),
        "quality_length": (10, b"?"),
        "quality_space": (10, b"? "),
    }.items():
        parts = row.split(b"\t")
        parts[index] = replacement
        yield name, HEADER + b"\t".join(parts) + b"\n"
    for name, tag in {
        "duplicate_key": b"NM:i:1\tNM:i:2",
        "invalid_key_first": b"0X:i:1",
        "invalid_key_second": b"X!:i:1",
        "invalid_character": b"XY:A: ",
        "odd_hex": b"XY:H:ABC",
        "invalid_hex": b"XY:H:GZ",
        "lowercase_hex": b"XY:H:ab",
        "bad_integer": b"XY:i:z",
        "bad_float": b"XY:f:z",
        "short_tag": b"XY",
        "high_key": b"\x80Y:i:1",
        "high_second_key": b"X\x80:i:1",
        "high_int": b"XY:i:\x81",
        "high_float": b"XY:f:\x81",
        "nul_hex": b"XY:H:ab\x00f",
        "control_before_tab": b"XY:i:1\x01\tNM:i:2",
        "empty_int": b"XY:i:",
        "overflow": b"XY:i:4294967296",
        "unknown_type": b"XY:?:1",
        "unknown_array_type": b"XY:B:?,1",
        "array_range": b"XY:B:C,256",
        "trailing_tab": b"",
        "nonprintable_string": b"XY:Z:\x01",
    }.items():
        yield name, HEADER + row + b"\t" + tag + b"\n"


def probe(reader, mode, path):
    result = subprocess.run(
        command(reader, path, mode), capture_output=True, timeout=10
    )
    if result.returncode == 0:
        if int(result.stdout.split()[0]) != 1:
            raise RuntimeError(f"{reader} {path} did not return one record")
        return "warn" if result.stderr else "read"
    if reader == "blaze":
        rejected = result.returncode == 1 and b"Unhandled exception" in result.stderr
    elif reader == "htslib":
        rejected = result.returncode in (3, 4, 5)
    else:
        rejected = result.returncode == 1 and b"Error:" in result.stderr
    if not rejected:
        raise RuntimeError(f"{reader} {mode} {path}: {result.stderr[:512]!r}")
    return "reject"


# Pin when each probe should fail. A passing peer probe never gives
# BlazeSeq permission to silently lose a stricter check.
READABLE = {"valid", "missing_eof_marker", "all_missing"}
DEFERRED = {
    "bam": {
        "ref_past_dictionary",
        "mate_past_dictionary",
        "ref_below_minus_one",
        "pos_below_minus_one",
        "mate_pos_below_minus_one",
        "qname_missing_nul",
        "qname_empty",
        "qname_at",
        "qname_space",
        "qname_inner_nul",
        "cigar_opcode",
        "cigar_seq",
        "unmapped_cigar_seq",
        "cg_wrong_type",
        "cg_empty",
        "cg_bad_tail",
        "score_94",
        "mixed_missing_first",
        "mixed_missing_last",
        "duplicate_key",
        "invalid_key_first",
        "invalid_key_second",
        "unknown_type",
        "incomplete_tag",
        "short_integer",
        "unterminated_string",
        "invalid_character",
        "odd_hex",
        "invalid_hex",
        "lowercase_hex",
        "unknown_array_type",
        "short_array",
        "bad_tail",
        "huge_array",
    },
    "sam": {
        "duplicate_key",
        "invalid_key_first",
        "invalid_key_second",
        "invalid_hex",
        "lowercase_hex",
        "bad_integer",
        "bad_float",
    },
}


def check(ext, name, results):
    readable = name in READABLE or (
        ext == "bam" and name in {"nonprintable_string", "zero_length_op"}
    )
    for driver, status in results.items():
        reader, mode = driver
        if reader == "blaze":
            encoded = mode in {"scan", "encoded"}
            expected = (
                "read" if readable or (encoded and name in DEFERRED[ext]) else "reject"
            )
            if status != expected:
                raise ValueError(
                    f"{ext}/{name}: expected {mode} to {expected}: {results}"
                )
        elif status == "reject":
            # HTSlib checks some BAM fields during native reads. Encoded
            # BAM follows noodles' read boundary. Both access and decode
            # must still reject all malformed fields caught by either peer.
            boundary = "full"
            if mode == "scan":
                boundary = "access" if (ext, reader) == ("bam", "htslib") else "scan"
            if results["blaze", boundary] != "reject":
                raise ValueError(f"{ext}/{name}: missed {driver} rejection: {results}")
    if name == "valid" and set(results.values()) != {"read"}:
        raise ValueError(f"{ext}: valid control failed: {results}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BIN / "validation-matrix.csv")
    args = parser.parse_args()
    metadata()
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for ext, cases in (("bam", bam_cases()), ("sam", sam_cases())):
            for name, data in cases:
                path = Path(tmp) / f"{name}.{ext}"
                path.write_bytes(data)
                results = {d: probe(*d, path) for d in DRIVERS}
                check(ext, name, results)
                rows.append([ext, name, *results.values()])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["format", "case", *(f"{r}_{m}" for r, m in DRIVERS)])
        writer.writerows(rows)
    print(f"{len(rows)} cases × {len(DRIVERS)} paths written to {args.out}")


if __name__ == "__main__":
    main()
