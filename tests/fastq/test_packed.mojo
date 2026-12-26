from blazeseq.fastq.packed import (
    Encoding,
    PackedDnaView,
    _elements,
    _pack,
    _valid_dna,
)
from std.testing import assert_equal, TestSuite


def check[e: Int](alphabet: String) raises:
    for n in range(100):
        var data = List[Byte]()
        for i in range(n):
            data.append(alphabet.as_bytes()[i % alphabet.byte_length()])
        var words = List[UInt32](fill=UInt32.max, length=_elements[e](n))
        _pack[e](data[:], Span(words))
        for start in range(n + 1):
            var view = PackedDnaView[e, _](words[:], n - start, start=start)
            assert_equal(len(view), n - start)
            for i in range(len(view)):
                assert_equal(view[i], data[start + i])
                assert_equal(
                    view.code(i), Byte((start + i) % alphabet.byte_length())
                )
                assert_equal(view.is_unknown(i), data[start + i] == 78)
        if n % 32:
            for j in range(2 if e == 1 else 3):
                assert_equal(
                    words[len(words) - 1 - j] >> UInt32(n % 32), UInt32(0)
                )


def test_words() raises:
    check[Encoding.dna2]("ACGT")
    check[Encoding.dna2n]("ACGTN")
    assert_equal(_valid_dna[1]("ACGN".as_bytes()), False)
    assert_equal(_valid_dna[2]("ACGN".as_bytes()), True)
    assert_equal(_valid_dna[2]("n".as_bytes()), False)


def test_validation_vector_boundaries() raises:
    for n in [0, 1, 31, 32, 33, 63, 64, 65, 151]:
        var data = List[Byte](fill=Byte(65), length=n)
        assert_equal(_valid_dna[Encoding.dna2](data), True)
        for i in range(n):
            data[i] = 78
            assert_equal(_valid_dna[Encoding.dna2](data), False)
            assert_equal(_valid_dna[Encoding.dna2n](data), True)
            data[i] = 255
            assert_equal(_valid_dna[Encoding.dna2n](data), False)
            data[i] = 65


def test_validation_alphabet() raises:
    for n in [1, 32, 33]:
        var data = List[Byte](fill=Byte(65), length=n)
        for i in range(256):
            data[n - 1] = Byte(i)
            var canonical = i == 65 or i == 67 or i == 71 or i == 84
            assert_equal(_valid_dna[Encoding.dna2](data), canonical)
            assert_equal(_valid_dna[Encoding.dna2n](data), canonical or i == 78)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
