"""Check the benchmark kernel against known scores and the CPU reference."""

from blazeseq import FastqReader, MemoryReader
from max.gpu.host import DeviceContext
from std.sys import has_accelerator
from std.testing import assert_equal, TestSuite
from benchmark.nw_gpu.execution import check_alignments
from benchmark.nw_gpu.kernels import needleman_wunsch_cpu


def assert_alignment(
    reference: String, queries: List[String], expected: List[Int32]
) raises:
    var data = String()
    assert_equal(len(queries), len(expected))
    for i in range(len(queries)):
        var query = queries[i]
        assert_equal(
            needleman_wunsch_cpu(reference, query.as_bytes()), expected[i]
        )
        data += (
            String("@read\n")
            + query
            + "\n+\n"
            + String("I") * query.byte_length()
            + "\n"
        )
    with DeviceContext() as ctx:
        var reader = FastqReader(MemoryReader(data.copy()))
        var check = FastqReader(MemoryReader(data^))
        assert_equal(
            check_alignments(ctx, reader, check^, reference, batch_size=2),
            len(expected),
        )


def test_packed_boundaries_and_partial_batch() raises:
    assert_alignment(
        "A", [String("A") * 31, "NN", String("A") * 257], [-29, -2, -255]
    )


def test_matches_mismatches_and_gaps() raises:
    assert_alignment(
        "ACGT", ["ACGT", "ACGA", "ACG", "ACGTT", "TTTT"], [4, 2, 2, 3, -2]
    )


def test_fast_path_reuse() raises:
    var reference = String("ACGT") * 10
    assert_alignment(
        reference,
        [
            reference.copy(),
            String("N") * 40,
            reference + "A",
            "A",
            reference + reference,
        ],
        [40, -40, 39, -38, 0],
    )


def test_supported_length_boundary() raises:
    assert_alignment(
        String("A") * 256, [String("A") * 256, String("A") * 255], [256, 254]
    )


def main() raises:
    comptime assert has_accelerator(), "GPU tests require an accelerator"
    TestSuite.discover_tests[__functions_in_module()]().run()
