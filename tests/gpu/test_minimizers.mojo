"""Check both compaction paths against the tested CPU deque."""

from std.sys import has_accelerator
from std.testing import assert_equal, TestSuite
from max.gpu.host import DeviceContext
from blazeseq import FastqReader, MemoryReader
from examples.minimizers_gpu.execution import run_gpu
from tests.fastq.test_minimizers import sketch_inputs


def check[
    stage: Bool
](ctx: DeviceContext, data: String, limit: Int, n: Int) raises:
    var reader = FastqReader(MemoryReader(data.copy()))
    var other = FastqReader(MemoryReader(data.copy()))
    var stats = run_gpu[stage, True, False](ctx, reader, other^, limit)
    assert_equal(stats.reads, n)


def test_sketches() raises:
    var queries = sketch_inputs()
    var data = String()
    for q in queries:
        data += (
            String("@r\n") + q + "\n+\n" + String("I") * q.byte_length() + "\n"
        )
    with DeviceContext() as ctx:
        # Tiny record limits force reuse and a partial final batch.
        check[True](ctx, data, 3, len(queries))
        check[False](ctx, data, 3, len(queries))
        # The mixed batch also exercises chunk boundaries and scan groups.
        check[True](ctx, data, 65536, len(queries))
        check[False](ctx, data, 65536, len(queries))


def main() raises:
    comptime assert has_accelerator()
    TestSuite.discover_tests[__functions_in_module()]().run()
