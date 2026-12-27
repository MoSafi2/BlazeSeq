"""Construct a SAM record in memory, or filter BAM to SAM or BAM on disk.

    pixi run mojo run -I . examples/example_alignment_writer.mojo
    pixi run mojo run -I . examples/example_alignment_writer.mojo reads.bam mapped.sam
"""
from std.os.path import exists
from std.pathlib import Path
from std.sys import argv
from blazeseq import (
    AlignmentHeader,
    BamReader,
    DecodedAlignment,
    Position,
    SamWriter,
    open_writer,
)


def main() raises:
    var args = argv()
    if len(args) == 1:
        var header = AlignmentHeader()
        header.set_version(1, 6)
        header.add_reference("r", 100)
        header.add_read_group("group1", sample="sample1")
        var row = DecodedAlignment()
        row.set_qname("read1")
        row.set_flags(0)
        row.set_reference(header, "r")
        row.set_position(Position(1))
        row.set_mapping_quality(60)
        row.set_cigar("4M")
        row.set_sequence("ACGT")
        row.set_quality([30, 31, 32, 33])
        row.set_tag("RG", "group1")
        var data = List[Byte]()
        with SamWriter(data, header) as writer:
            writer.write(row)
        print(String(from_utf8=data[:]), end="")
        return

    if len(args) != 3:
        raise Error("Expected an input BAM and a new output path")
    var output = String(args[2])
    if exists(Path(output)):
        raise Error("Choose a new destination")
    var reader = BamReader(String(args[1]))
    var header = reader.header().copy()
    header.add_comment("Kept mapped reads")
    with open_writer(output, header) as writer:
        while case .some(row) = reader.next_view():
            if not row.flags().is_unmapped():
                writer.write(row)
