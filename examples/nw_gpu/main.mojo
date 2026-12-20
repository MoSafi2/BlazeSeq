"""Compare GPU alignment scores with an independent CPU pass over FASTQ."""

from std.sys import argv
from max.gpu.host import DeviceContext
from blazeseq import FastqReader, MemoryReader
from blazeseq.fastq.synthetic import generate_synthetic_fastq_buffer
from examples.nw_gpu.execution import check_alignments


def main() raises:
    var args = argv()
    var reference = String("ACGT") * 10
    with DeviceContext() as ctx:
        if len(args) == 1:
            var data = generate_synthetic_fastq_buffer(
                1_000_000, 40, 40, 33, 73, "generic"
            )
            var reader = FastqReader(MemoryReader(data.copy()))
            var check = FastqReader(MemoryReader(data^))
            print(
                check_alignments(ctx, reader, check, reference),
                "scores verified",
            )
        elif len(args) == 2:
            var reader = FastqReader(String(args[1]))
            var check = FastqReader(String(args[1]))
            print(
                check_alignments(ctx, reader, check, reference),
                "scores verified",
            )
        else:
            raise Error("Expected at most one FASTQ path")
