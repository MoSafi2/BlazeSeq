"""Exercise the same nonthrowing kernel accessors on malformed host spans."""

from blazeseq import DeviceBamBatchView
from test_boundaries import body, frame, put
from std.testing import TestSuite, assert_equal, assert_true


def test_intervals() raises:
    var raw = frame(body())
    for pair in [[-1, 38], [1, 38], [0, 39], [0, 37], [38, 0]]:
        var offsets: List[Int64] = [Int64(pair[0]), Int64(pair[1])]
        assert_true(not DeviceBamBatchView(Span(raw), Span(offsets)).row(0))
    var offsets: List[Int64] = [0, 38]
    var batch = DeviceBamBatchView(Span(raw), Span(offsets))
    assert_true(not batch.row(-1))
    assert_true(not batch.row(1))
    var row = batch.row(0).value()
    assert_true(row.valid_coordinates(0))
    assert_true(not row.mapping_quality())
    assert_equal(len(row.qname().value()), 0)
    assert_equal(len(row.quality().value()), 0)
    assert_equal(len(row.cigar().value()), 0)
    assert_true(not row.tag(78, 77).value().found())
    assert_true(not row.tag(48, 77))
    raw[20] = 2
    assert_true(not DeviceBamBatchView(Span(raw), Span(offsets)).row(0))


def test_deferred() raises:
    var data = body()
    data[0] = 254
    data[32] = 64
    data[12] = 1
    put(data, 25)
    data[16] = 2
    data.extend([18, 255, 1])
    var raw = frame(data)
    var offsets: List[Int64] = [0, Int64(len(raw))]
    var row = DeviceBamBatchView(Span(raw), Span(offsets)).row(0).value()
    assert_true(not row.valid_coordinates(1))
    assert_true(not row.qname())
    assert_true(not row.cigar())
    assert_true(not row.quality())
    assert_equal(row.sequence()[1], Byte(67))


def test_tags() raises:
    var data = body()
    data.extend(
        [
            78,
            77,
            99,
            255,
            88,
            89,
            73,
            255,
            255,
            255,
            255,
            65,
            65,
            66,
            115,
            1,
            0,
            0,
            0,
            1,
            0,
        ]
    )
    var raw = frame(data)
    var offsets: List[Int64] = [0, Int64(len(raw))]
    var row = DeviceBamBatchView(Span(raw), Span(offsets)).row(0).value()
    assert_equal(row.tag(78, 77).value().as_int().value(), -1)
    assert_equal(row.tag(88, 89).value().as_int().value(), 4294967295)
    var array = row.tag(65, 65).value()
    assert_equal(array.subtype, Byte(115))
    assert_equal(len(array.payload), 2)
    assert_true(not array.as_int())


def test_bad_suffix() raises:
    var suffixes: List[List[Byte]] = [
        [78, 77, 67, 1],
        [65, 65, 66, 73, 1, 0, 0, 0],
        [65, 65, 72, 65, 0],
        [65, 65, 90, 65],
    ]
    for suffix in suffixes:
        var data = body()
        data.extend([78, 77, 67, 1])
        data.extend(Span(suffix))
        var raw = frame(data)
        var offsets: List[Int64] = [0, Int64(len(raw))]
        var row = DeviceBamBatchView(Span(raw), Span(offsets)).row(0).value()
        assert_true(not row.tag(78, 77))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
