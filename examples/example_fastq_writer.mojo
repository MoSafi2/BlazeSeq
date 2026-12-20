"""Write a record to memory or stream a FASTQ file to a new destination.

    pixi run mojo run -I . examples/example_fastq_writer.mojo
    pixi run mojo run -I . examples/example_fastq_writer.mojo reads.fq copy.fq.gz
"""

from std.os.path import exists
from std.pathlib import Path
from std.sys import argv
from blazeseq import FastqReader, FastqRecord, open_writer


def main() raises:
    var args = argv()
    if len(args) == 1:
        var data = List[Byte]()
        with open_writer(data) as writer:
            writer.write(FastqRecord("r1", "ACGT", "IIII"))
        print(String(from_utf8=data[:]), end="")
        return

    if len(args) != 3:
        raise Error("Expected an input FASTQ and a new output path")
    var output = String(args[2])
    if exists(Path(output)):
        raise Error("Choose a new output path to avoid overwriting ", output)

    var reader = FastqReader(String(args[1]))
    var count = 0
    # The reader detects gzip from content. The writer uses the output suffix.
    with open_writer(output) as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
            count += 1
    # Report success only after the final drain and any gzip trailer.
    print("Wrote", count, "records to", output)
