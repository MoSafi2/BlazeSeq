"""Isolate BAM reader costs on pre-inflated BAM. Run via alignment-profile."""

from blazeseq import BamReader, DecodedAlignment, AlignmentRecord, FileReader
from blazeseq.alignment.fields import CigarOp
from blazeseq.alignment.decoded_tags import _TagStore
from std.pathlib import Path
from std.sys import argv


def main() raises:
    var args = argv()
    var reader = BamReader[FileReader](decoded=FileReader(Path(args[1])))
    var mode = args[2]
    var count = 0
    var total = 0
    if mode == "frame":
        # Internal lower bound, only after an independent checked read.
        while case .some(body) = reader._next_body():
            total += len(body)
            count += 1
    elif mode == "scan":
        while reader.next_view():
            count += 1
    elif mode == "checked":
        while case .some(row) = reader.next_view():
            row.validate()
            total += len(row._data)
            count += 1
    elif mode == "encoded":
        var record = AlignmentRecord()
        while reader.read_into(record):
            total += record.sequence_length()
            count += 1
    elif mode == "bases":
        var bases = List[Byte]()
        while case .some(row) = reader.next_view():
            row.sequence().decode_into(bases)
            total += len(bases)
            count += 1
    elif mode == "scores":
        var scores = List[Byte]()
        while case .some(row) = reader.next_view():
            row.quality().decode_into(scores)
            total += len(scores)
            count += 1
    elif mode == "cigar":
        var ops = List[CigarOp]()
        while case .some(row) = reader.next_view():
            row.cigar().decode_into(ops)
            total += len(ops)
            count += 1
    elif mode == "walk":
        while case .some(row) = reader.next_view():
            for tag in row.tags():
                if not (row._uses_cg() and tag.name() == "CG"):
                    total += 1
            count += 1
    elif mode == "tags":
        var tags = _TagStore()
        while case .some(row) = reader.next_view():
            tags.clear()
            var expanded = row._uses_cg()
            for tag in row.tags():
                if expanded and tag.name() == "CG":
                    continue
                tags.append(tag)
            total += len(tags.entries)
            count += 1
    elif mode == "full":
        var decoded = DecodedAlignment()
        while reader.read_into(decoded):
            total += (
                decoded.sequence_length()
                + len(decoded.quality())
                + len(decoded.cigar())
                + len(decoded.tags())
            )
            count += 1
    else:
        raise Error("Unknown BAM stage")
    print(count, total)
