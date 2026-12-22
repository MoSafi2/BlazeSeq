"""Public alignment reader workloads. Text output is for untimed comparisons."""

from blazeseq import (
    Alignment,
    AlignmentRecord,
    AlignmentHeader,
    BamReader,
    BgzfReader,
    FileReader,
    DecodedAlignment,
    SamReader,
)
from blazeseq.io import BufferedReader, Reader
from std.pathlib import Path
from blazeseq.alignment.reader import _AlignmentReader
from blazeseq.alignment.tags import TagValue
from std.sys import argv


def array_text[d: DType, T: TagValue](tag: T, mut line: String) raises:
    var values = List[Scalar[d]]()
    tag.decode_array_into[d](values)
    for value in values:
        line.write(",", value)


def field(var text: String) -> String:
    if not text:
        return "*"
    return text^


def emit[A: Alignment](ref row: A) raises:
    var line = String()
    line.write(
        field(String(row.qname())),
        "\t",
        row.flags().bits,
        "\t",
        field(String(row.reference_name())),
        "\t",
        row.position().or_else(-1) + 1,
        "\t",
        Int(row.mapping_quality().or_else(255)),
        "\t",
        field(String(row.cigar().checked())),
        "\t",
        field(String(row.mate_reference_name())),
        "\t",
        row.mate_position().or_else(-1) + 1,
        "\t",
        row.template_length(),
        "\t",
        field(String(row.sequence())),
        "\t",
        field(String(row.quality().checked())),
    )
    for tag in row.tags():
        var k = String(tag.kind())
        line.write("\t", tag.name(), ":")
        if k == "B":
            var sub = String(tag.subtype())
            line.write("B:", sub)
            if sub == "c":
                array_text[DType.int8](tag, line)
            elif sub == "C":
                array_text[DType.uint8](tag, line)
            elif sub == "s":
                array_text[DType.int16](tag, line)
            elif sub == "S":
                array_text[DType.uint16](tag, line)
            elif sub == "i":
                array_text[DType.int32](tag, line)
            elif sub == "I":
                array_text[DType.uint32](tag, line)
            elif sub == "f":
                array_text[DType.float32](tag, line)
            else:
                raise Error("Unknown subtype")
        elif k == "Z":
            line.write("Z:", tag.as_string())
        elif k == "H":
            line.write("H:", tag.as_hex())
        elif k == "A":
            line.write("A:", chr(Int(tag.as_char())))
        elif k == "f":
            line.write("f:", tag.as_float())
        else:
            line.write("i:", tag.as_int())
    print(line)


def owners[R: _AlignmentReader](mut reader: R, mode: String) raises:
    var count = 0
    var total = 0
    if mode == "full" or mode == "dump":
        var row = DecodedAlignment()
        var dump = mode == "dump"
        while reader.read_into(row):
            count += 1
            if dump:
                emit(row)
            else:
                total += (
                    row.sequence_length()
                    + len(row.quality())
                    + len(row.cigar())
                    + len(row.tags())
                )
    elif mode == "encoded" or mode == "validate-encoded":
        var record = AlignmentRecord[R.encoding]()
        var validate = mode == "validate-encoded"
        while reader.read_into(record):
            if validate:
                record.validate()
            count += 1
            total += record.sequence_length()
    elif mode == "dump-owned":
        var record = AlignmentRecord[R.encoding]()
        while reader.read_into(record):
            emit(record)
    elif mode == "dump-record":
        while case .some(var record) = reader.next_record():
            emit(record)
    elif mode == "dump-decoded":
        while case .some(var row) = reader.next_decoded():
            emit(row)
    else:
        raise Error("Unknown workload")
    if not mode.startswith("dump"):
        print(count, total)


def dictionary(header: AlignmentHeader):
    for i in range(header.reference_count()):
        print(
            "@SQ\tSN:",
            header.reference(i).value().name,
            "\tLN:",
            header.lengths[i],
            sep="",
        )


def pileup[R: _AlignmentReader](var reader: R) raises:
    var columns = reader^.pileup()
    while case .some(col) = columns.next_column():
        for entry in col:
            print(
                col.reference_id,
                col.position,
                entry.record().qname(),
                entry.query_position().or_else(-1),
                Int(entry.base().or_else(0)),
                Int(entry.quality().or_else(255)),
                Int(entry.is_refskip()),
                entry.indel(),
                Int(entry.is_head()),
                Int(entry.is_tail()),
            )


def scan[R: Reader](var reader: SamReader[R], mode: String) raises:
    if mode == "pileup":
        pileup(reader^)
        return
    if mode == "access":
        var checked = 0
        while case .some(row) = reader.next_view():
            _ = row.tags()
            checked += 1
        print(checked, 0)
        return
    if mode.startswith("dump"):
        dictionary(reader.header())
    if mode != "dump-view" and mode != "filter" and mode != "scan":
        owners(reader, mode)
        return
    var count = 0
    var total = 0
    var dump = mode == "dump-view"
    var filtering = mode == "filter"
    while case .some(view) = reader.next_view():
        count += 1
        if dump:
            emit(view)
        elif filtering:
            if (
                view.flags().bits & 2308
            ) == 0 and view.mapping_quality().or_else(255) >= 30:
                total += 1
    if not mode.startswith("dump"):
        print(count, total)


def scan(var reader: BamReader, mode: String) raises:
    if mode == "header":
        print(0, reader.header().reference_count())
        return
    if mode == "frame":
        # Include the header and size words to check the entire inflated length.
        var count = 0
        var total = reader._buffer.stream_position()
        while case .some(body) = reader._next_body():
            count += 1
            total += 4 + len(body)
        print(count, total)
        return
    if mode == "pileup":
        pileup(reader^)
        return
    if mode == "access":
        var checked = 0
        while case .some(row) = reader.next_view():
            _ = row.qname()
            _ = row.reference_id()
            _ = row.mate_reference_id()
            _ = row.position()
            _ = row.mate_position()
            _ = row.cigar().checked()
            _ = row.quality().checked()
            _ = row.tags()
            checked += 1
        print(checked, 0)
        return
    if mode.startswith("dump"):
        dictionary(reader.header())
    if mode != "dump-view" and mode != "filter" and mode != "scan":
        owners(reader, mode)
        return
    var count = 0
    var total = 0
    var dump = mode == "dump-view"
    var filtering = mode == "filter"
    while case .some(view) = reader.next_view():
        count += 1
        if dump:
            emit(view)
        elif filtering:
            if (
                view.flags().bits & 2308
            ) == 0 and view.mapping_quality().or_else(255) >= 30:
                total += 1
    if not mode.startswith("dump"):
        print(count, total)


def drain(path: String, mode: String) raises:
    var source = BgzfReader(FileReader(Path(path)))
    var total = 0
    if mode == "inflate":
        # Private lower bound. Stop at each verified member before publishing.
        while source._advance():
            total += source._end
    else:
        # Same buffer and read_into path as BamReader, without BAM parsing.
        var buffer = BufferedReader(source^)
        while len(buffer):
            total += buffer.consume(len(buffer))
            _ = buffer.compact_and_fill()
    print(0, total)


def main() raises:
    var args = argv()
    var path = args[1]
    var workers = Int(args[3])
    if args[2] == "idle":
        print(0, 0)
    elif args[2] == "bgzf" or args[2] == "inflate":
        if workers != 1:
            raise Error("Delivery probes require one worker")
        drain(path, args[2])
    elif path.endswith(".bam"):
        scan(BamReader(path, workers=workers), args[2])
    elif path.endswith(".bgz"):
        scan(SamReader.open_bgzf(path, workers=workers), args[2])
    else:
        scan(SamReader(path), args[2])
