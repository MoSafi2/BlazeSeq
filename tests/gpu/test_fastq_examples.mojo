"""Compare the standalone GPU examples to independent CPU results."""

from std.sys import has_accelerator
from std.testing import TestSuite, assert_equal

from max.gpu.host import DeviceContext

from blazeseq import Encoding, FastqReader, MemoryReader, Seq

from benchmark.nw_gpu.kernels import needleman_wunsch_cpu
from examples.device_batches import count_kmers
from examples.minimizers_gpu.main import count_minimizers
from examples.nw_gpu.main import score_reads
from tests.fastq.test_minimizers import direct, sketch_inputs


def test_single_pass_examples() raises:
    var queries = sketch_inputs()
    var data = String()
    for q in queries:
        data += (
            String("@r\n") + q + "\n+\n" + String("I") * q.byte_length() + "\n"
        )
    var reader = FastqReader(MemoryReader(data^))
    with DeviceContext() as ctx:
        var batches = reader.device_batches[Seq[Encoding.dna2n]](
            ctx, max_records=3
        )
        var index = 0
        while case .some(batch) = batches.next_batch():
            var counts = ctx.enqueue_create_buffer[.int64](len(batch))
            ctx.enqueue_function[count_minimizers](
                batch.view(), counts, grid_dim=1, block_dim=32
            )
            with counts.map_to_host() as host:
                for i in range(len(batch)):
                    var seq = queries[index + i].as_bytes()
                    assert_equal(Int(host[i]), len(direct(seq).hashes))
            ctx.enqueue_function[count_kmers](
                batch.view(), counts, grid_dim=1, block_dim=32
            )
            with counts.map_to_host() as host:
                for i in range(len(batch)):
                    var seq = queries[index + i].as_bytes()
                    var expected = 0
                    for start in range(len(seq) - 14):
                        var valid = True
                        for j in range(start, start + 15):
                            valid = valid and seq[j] != 78
                        expected += Int(valid)
                    assert_equal(Int(host[i]), expected)
            var scores = ctx.enqueue_create_buffer[.int32](len(batch))
            ctx.enqueue_function[score_reads](
                batch.view(), scores, grid_dim=1, block_dim=32
            )
            with scores.map_to_host() as host:
                for i in range(len(batch)):
                    var seq = queries[index + i].as_bytes()
                    assert_equal(
                        host[i], needleman_wunsch_cpu(String("ACGT") * 10, seq)
                    )
            index += len(batch)
        assert_equal(index, len(queries))


def main() raises:
    comptime assert has_accelerator()
    TestSuite.discover_tests[__functions_in_module()]().run()
