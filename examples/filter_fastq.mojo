"""Write reads with at least 20 bases to a new file."""
from std.sys import argv
from std.os.path import exists
from std.pathlib import Path
from blazeseq import FastqReader, open_writer


def main() raises:
    var args = argv()
    if len(args) != 3:
        raise Error("Expected an input path and a new output path")
    var output = String(args[2])
    if exists(Path(output)):
        raise Error("Output already exists")
    var reads = FastqReader(String(args[1]))
    with open_writer(output) as writer:
        while case .some(row) = reads.next_view():
            if len(row) >= 20:
                writer.write(row)
