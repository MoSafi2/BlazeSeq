"""Try one FASTQ access mode per run.

    pixi run mojo run -I . examples/example_parser.mojo reads.fastq views
    pixi run mojo run -I . examples/example_parser.mojo reads.fastq records
    pixi run mojo run -I . examples/example_parser.mojo reads.fastq batches
"""

from std.sys import argv
from blazeseq import FastqBatch, FastqReader


def main() raises:
    var args = argv()
    if len(args) < 2 or len(args) > 3:
        raise Error(
            "Expected a FASTQ path and optionally views, records or batches"
        )
    var mode = String(args[2]) if len(args) == 3 else String("views")
    var reader = FastqReader(String(args[1]), batch_size=4096)
    var reads = 0
    var bases = 0
    if mode == "views":
        # Consume the borrowed fields before advancing.
        while case .some(row) = reader.next_view():
            reads += 1
            bases += len(row)
    elif mode == "records":
        # Each record owns its fields and may outlive the reader.
        while case .some(record) = reader.next_record():
            reads += 1
            bases += len(record)
    elif mode == "batches":
        # Reuse the column allocations, including for the final partial batch.
        var batch = FastqBatch(capacity=256)
        while reader.read_into(batch):
            reads += batch.num_records()
            bases += batch.seq_len()
    else:
        raise Error("Choose views, records or batches")
    print(reads, "reads and", bases, "bases")
