"""Byte ranges borrow from the supplied buffer."""

from std.testing import TestSuite, assert_equal

from blazeseq.io import ByteRange


def test_buffer_relative_offsets() raises:
    var field = ByteRange(1, 3)
    var data: List[Byte] = [65, 0, 255, 66]
    var selected = field.get(Span(data))
    assert_equal(len(selected), 2)
    assert_equal(selected[0], Byte(0))
    assert_equal(selected[1], Byte(255))
    assert_equal(String(field.text(StringSpan("aéz").as_bytes())), "é")


def test_empty_at_end() raises:
    var data = StringSpan("abc").as_bytes()
    var empty = ByteRange(len(data), len(data))
    assert_equal(len(empty.get(data)), 0)
    assert_equal(String(empty.text(data)), "")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
