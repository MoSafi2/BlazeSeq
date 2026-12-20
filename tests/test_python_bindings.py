"""
Test Python bindings for BlazeSeq FASTQ reader.

Expects the blazeseq package to be installed (e.g. pip install -e python/
after building the Mojo extension, or install a wheel from CI/PyPI).

Run from project root:
  pip install -e python/   # after building .so into python/blazeseq/_extension/
  python tests/test_python_bindings.py

Or with pixi (after building the extension and wheel):
  pixi run python tests/test_python_bindings.py
"""

import os
import gzip
import pytest

_repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

import blazeseq

FASTQ_PATH = os.path.join(
    _repo_root, "tests", "test_data", "fastq_parser", "example.fastq"
)


def test_create_reader_and_next_record():
    """Loop with next_record until EOF; check first record id and sequence."""
    reader = blazeseq.reader(FASTQ_PATH, "generic")
    assert not hasattr(reader, "has_more")

    records = list(reader)
    assert len(records) == 3
    assert records[0].id == "EAS54_6_R1_2_1_413_324"
    assert "CCCTTCTTGTCTTCAGCGTTTCTCC" in records[0].sequence
    assert len(records[0].phred_scores) == len(records[0])


def test_next_batch_and_get_record():
    """Loop with next_batch; check num_records and get_record(i)."""
    reader = blazeseq.reader(FASTQ_PATH, "generic")
    batch = reader.next_batch(2)
    assert batch.num_records() == 2
    first = batch.get_record(0)
    assert first.id == "EAS54_6_R1_2_1_413_324"
    second = batch.get_record(1)
    assert second.id == "EAS54_6_R1_2_1_540_792"

    batch2 = reader.next_batch(10)
    assert batch2.num_records() == 1
    assert batch2.get_record(0).id == "EAS54_6_R1_2_1_443_348"


def test_eof_raises():
    """Calling next_record past EOF raises."""
    reader = blazeseq.reader(FASTQ_PATH, "generic")
    for _ in range(3):
        reader.next_record()
    with pytest.raises(StopIteration):
        reader.next_record()


def test_iteration_keeps_temporary_batch_alive():
    it = iter(blazeseq.reader(FASTQ_PATH).next_batch(2))
    assert len(list(it)) == 2


@pytest.mark.parametrize("threads", [1, 2])
def test_gzip_schema(tmp_path, threads, capfd):
    path = tmp_path / "reads"
    path.write_bytes(gzip.compress(b"@a\nAC\n+\nAB\n"))
    reader = blazeseq.FastqReader(path, "illumina_1.3", threads=threads)
    assert next(reader).phred_scores == [1, 2]
    assert list(reader) == []
    assert "Parallel gzip unavailable" not in capfd.readouterr().err


def test_bad_middle(tmp_path):
    path = tmp_path / "plain.gz"
    path.write_bytes(b"@a\nA\n+\n!\nbad\nA\n+\n!\n@c\nA\n+\n!\n")
    reader = blazeseq.reader(path)
    assert next(reader).id == "a"
    with pytest.raises(Exception, match="Sequence id"):
        next(reader)
    with pytest.raises(Exception, match="Sequence id"):
        list(blazeseq.reader(path).batches)


def test_solexa_phred_conversion(tmp_path):
    import math

    quality = bytes(range(59, 127))
    path = tmp_path / "solexa.fq"
    path.write_bytes(b"@r\n" + b"A" * len(quality) + b"\n+\n" + quality + b"\n")
    expected = [round(10 * math.log10(1 + 10 ** (q / 10))) for q in range(-5, 63)]
    row = next(blazeseq.reader(path, "solexa"))
    assert row.quality == quality.decode()
    assert row.phred_scores == expected
    assert (
        blazeseq.reader(path, "solexa").next_batch(1).get_record(0).phred_scores
        == expected
    )


def test_long_read_and_fixed_limit(tmp_path):
    path = tmp_path / "long.fq"
    path.write_bytes(b"@r\n" + b"A" * 140000 + b"\n+\n" + b"I" * 140000 + b"\n")
    assert len(next(blazeseq.reader(path))) == 140000
    with pytest.raises(Exception, match="maximum buffer capacity"):
        next(blazeseq.FastqReader(path, capacity=4096, max_capacity=4096))
    with pytest.raises(Exception, match="Invalid FASTQ capacity"):
        blazeseq.reader(path, capacity=1024, max_capacity=512)
