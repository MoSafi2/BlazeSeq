"""Verify sketches for the two generated FASTQ inputs."""
from std.sys import argv
from max.gpu.host import DeviceContext
from blazeseq import FastqReader
from examples.minimizers_gpu.execution import run_gpu


def main() raises:
    var args = argv()
    if len(args) < 2:
        raise Error("Pass generated FASTQ paths")
    with DeviceContext() as ctx:
        for i in range(1, len(args)):
            var reader = FastqReader(String(args[i]))
            var check = FastqReader(String(args[i]))
            # Count, scan, write. Read the same file independently for verification.
            var result = run_gpu[stage=False, verify=True, profile=False](
                ctx, reader, check^
            )
            print(
                args[i],
                result.reads,
                "reads",
                result.bases,
                "bases",
                result.entries,
                "minimizers verified",
            )
