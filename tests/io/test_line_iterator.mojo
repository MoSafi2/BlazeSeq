from std.testing import assert_equal, assert_raises, assert_true, assert_false
from blazeseq.CONSTS import (
    DEFAULT_CAPACITY,
    MAX_CAPACITY,
    new_line,
    carriage_return,
)
from blazeseq.io.buffered import LineIterator
from blazeseq.io.readers import MemoryReader
from std.collections.string import StringSpan
from std.testing import TestSuite


# ============================================================================
# Helper Functions
# ============================================================================


def create_memory_reader(content: String) -> MemoryReader:
    """Helper function to create MemoryReader from string content."""
    var content_bytes = content.as_bytes()
    return MemoryReader(content_bytes)


def span_to_string(span: Span[Byte, _]) -> String:
    """Convert a span to a string for comparison."""
    return String(StringSpan(unsafe_from_utf8=span))


# ============================================================================
# Basic next_line() Tests - Normal Cases
# ============================================================================


def test_next_line_single_line() raises:
    """Single line with newline."""
    var content = "Hello World\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line = line_iter.next_line()
    assert_equal(
        span_to_string(line), "Hello World", "Line content should match"
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_single_line passed")


def test_next_line_multiple_lines() raises:
    """Multiple lines, verify each line content."""
    var content = "Line 1\nLine 2\nLine 3\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Line 1", "First line should match")

    var line2 = line_iter.next_line()
    assert_equal(span_to_string(line2), "Line 2", "Second line should match")

    var line3 = line_iter.next_line()
    assert_equal(span_to_string(line3), "Line 3", "Third line should match")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_multiple_lines passed")


def test_next_line_empty_content() raises:
    """Empty content should raise EOF."""
    var content = ""
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_empty_content passed")


def test_next_line_single_line_no_newline() raises:
    """Content with one line but no trailing newline."""
    var content = "Hello World"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line = line_iter.next_line()
    assert_equal(
        span_to_string(line), "Hello World", "Line content should match"
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_single_line_no_newline passed")


# ============================================================================
# Basic next_line() Tests - Lines with Carriage Return
# ============================================================================


def test_next_line_carriage_return() raises:
    """Lines ending with \\r\\n (Windows-style)."""
    var content = "Line 1\r\nLine 2\r\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Line 1", "Line should not include \\r")

    var line2 = line_iter.next_line()
    assert_equal(span_to_string(line2), "Line 2", "Line should not include \\r")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_carriage_return passed")


def test_next_line_mixed_line_endings() raises:
    """Mix of \\n and \\r\\n endings."""
    var content = "Unix line\nWindows line\r\nAnother Unix\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Unix line", "Unix line should match")

    var line2 = line_iter.next_line()
    assert_equal(
        span_to_string(line2),
        "Windows line",
        "Windows line should match",
    )

    var line3 = line_iter.next_line()
    assert_equal(
        span_to_string(line3),
        "Another Unix",
        "Another Unix line should match",
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_mixed_line_endings passed")


def test_next_line_carriage_return_no_newline() raises:
    """Line ending with just \\r (edge case)."""
    var content = "Line with only\r"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line = line_iter.next_line()
    assert_equal(
        span_to_string(line),
        "Line with only",
        "Line should trim trailing \\r",
    )
    _ = line_iter
    print("✓ test_next_line_carriage_return_no_newline passed")


# ============================================================================
# Basic next_line() Tests - Empty Lines
# ============================================================================


def test_next_line_multiple_empty_lines() raises:
    """Multiple consecutive empty lines (\\n\\n\\n)."""
    var content = "\n\n\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(len(line1), 0, "First line should be empty")

    var line2 = line_iter.next_line()
    assert_equal(len(line2), 0, "Second line should be empty")

    var line3 = line_iter.next_line()
    assert_equal(len(line3), 0, "Third line should be empty")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_multiple_empty_lines passed")


def test_next_line_empty_line_at_start() raises:
    """Empty line at content start."""
    var content = "\nLine 2\nLine 3\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(len(line1), 0, "First line should be empty")

    var line2 = line_iter.next_line()
    assert_equal(span_to_string(line2), "Line 2", "Second line should match")

    _ = line_iter
    print("✓ test_next_line_empty_line_at_start passed")


def test_next_line_empty_line_at_end() raises:
    """Empty line at content end."""
    var content = "Line 1\nLine 2\n\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Line 1", "First line should match")

    var line2 = line_iter.next_line()
    assert_equal(span_to_string(line2), "Line 2", "Second line should match")

    var line3 = line_iter.next_line()
    assert_equal(len(line3), 0, "Last line should be empty")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_empty_line_at_end passed")


def test_next_line_empty_line_middle() raises:
    """Empty lines interspersed with content."""
    var content = "Line 1\n\nLine 3\n\nLine 5\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Line 1", "First line should match")

    var line2 = line_iter.next_line()
    assert_equal(len(line2), 0, "Second line should be empty")

    var line3 = line_iter.next_line()
    assert_equal(span_to_string(line3), "Line 3", "Third line should match")

    var line4 = line_iter.next_line()
    assert_equal(len(line4), 0, "Fourth line should be empty")

    var line5 = line_iter.next_line()
    assert_equal(span_to_string(line5), "Line 5", "Fifth line should match")

    print("✓ test_next_line_empty_line_middle passed")


# ============================================================================
# Basic next_line() Tests - Content Without Ending Newline
# ============================================================================


def test_next_line_no_trailing_newline() raises:
    """Content ends without newline separator."""
    var content = "Line 1\nLine 2"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var line1 = line_iter.next_line()
    assert_equal(span_to_string(line1), "Line 1", "First line should match")

    var line2 = line_iter.next_line()
    assert_equal(span_to_string(line2), "Line 2", "Last line should match")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_no_trailing_newline passed")


def test_next_line_no_trailing_newline_empty() raises:
    """Empty content (no data, no newline)."""
    var content = ""
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_no_trailing_newline_empty passed")


# ============================================================================
# Boundary Tests for next_line() - Lines Broken Across Buffer Boundaries
# ============================================================================


def test_next_line_crosses_boundary() raises:
    """Line that spans buffer boundary (requires refill)."""
    # Create a line that will cross buffer boundary
    # Use small buffer (64 bytes), line1=50 chars, line2=30 chars
    var line1 = String("")
    for _ in range(50):
        line1 += "A"
    var line2 = String("")
    for _ in range(30):
        line2 += "B"
    var content = line1 + "\n" + line2 + "\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 50, "First line should have 50 chars")

    var result2 = line_iter.next_line()
    assert_equal(len(result2), 30, "Second line should have 30 chars")

    print("✓ test_next_line_crosses_boundary passed")


def test_next_line_crosses_boundary_multiple() raises:
    """Multiple lines crossing boundaries."""
    var line1 = String("")
    for _ in range(50):
        line1 += "A"
    var line2 = String("")
    for _ in range(30):
        line2 += "B"
    var line3 = String("")
    for _ in range(40):
        line3 += "C"
    var content = line1 + "\n" + line2 + "\n" + line3 + "\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 50, "First line should have 50 chars")

    var result2 = line_iter.next_line()
    assert_equal(len(result2), 30, "Second line should have 30 chars")

    var result3 = line_iter.next_line()
    assert_equal(len(result3), 40, "Third line should have 40 chars")

    print("✓ test_next_line_crosses_boundary_multiple passed")


def test_next_line_crosses_boundary_with_cr() raises:
    """Line with \\r\\n crossing boundary."""
    var line1 = String("")
    for _ in range(50):
        line1 += "A"
    var line2 = String("")
    for _ in range(30):
        line2 += "B"
    var content = line1 + "\r\n" + line2 + "\r\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 50, "First line should have 50 chars")

    var result2 = line_iter.next_line()
    assert_equal(len(result2), 30, "Second line should have 30 chars")

    print("✓ test_next_line_crosses_boundary_with_cr passed")


def test_next_line_newline_at_buffer_end() raises:
    """Newline exactly at last byte of buffer (index capacity-1)."""
    var line1 = String("")
    for _ in range(63):
        line1 += "A"
    var content = line1 + "\n" + "second\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 63, "First line should have 63 chars")
    assert_equal(
        span_to_string(result1), line1, "First line content should match"
    )

    var result2 = line_iter.next_line()
    assert_equal(
        span_to_string(result2), "second", "Second line should be 'second'"
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_newline_at_buffer_end passed")


def test_next_line_small_buffer_multiple_short_lines() raises:
    """Very small buffer forces multiple refills/compacts."""
    var content = "A\nB\nC\nD\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=4)

    var result1 = line_iter.next_line()
    assert_equal(span_to_string(result1), "A", "First line should be 'A'")
    var result2 = line_iter.next_line()
    assert_equal(span_to_string(result2), "B", "Second line should be 'B'")
    var result3 = line_iter.next_line()
    assert_equal(span_to_string(result3), "C", "Third line should be 'C'")
    var result4 = line_iter.next_line()
    assert_equal(span_to_string(result4), "D", "Fourth line should be 'D'")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_small_buffer_multiple_short_lines passed")


def test_next_line_minimal_buffer_two_lines() raises:
    """Buffer size 2; two lines A\\n and B\\n."""
    var content = "A\nB\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=2)

    var result1 = line_iter.next_line()
    assert_equal(span_to_string(result1), "A", "First line should be 'A'")
    var result2 = line_iter.next_line()
    assert_equal(span_to_string(result2), "B", "Second line should be 'B'")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_minimal_buffer_two_lines passed")


def test_next_line_empty_lines_only_small_buffer() raises:
    """Only newlines with tiny buffer; empty spans and EOF."""
    var content = "\n\n\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=2)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 0, "First line should be empty")
    var result2 = line_iter.next_line()
    assert_equal(len(result2), 0, "Second line should be empty")
    var result3 = line_iter.next_line()
    assert_equal(len(result3), 0, "Third line should be empty")

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_empty_lines_only_small_buffer passed")


def test_next_line_crosses_boundary_then_no_trailing_newline() raises:
    """Line that crosses boundary followed by final line without trailing newline.
    """
    var line1 = String("")
    for _ in range(50):
        line1 += "A"
    var line2 = String("")
    for _ in range(30):
        line2 += "B"
    var content = line1 + "\n" + line2

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var result1 = line_iter.next_line()
    assert_equal(len(result1), 50, "First line should have 50 chars")
    var result2 = line_iter.next_line()
    assert_equal(len(result2), 30, "Second line should have 30 chars")
    assert_equal(
        span_to_string(result2), line2, "Second line content should match"
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_line_crosses_boundary_then_no_trailing_newline passed")


# ============================================================================
# Boundary Tests for next_line() - Lines Larger Than Buffer
# ============================================================================


def test_next_line_exceeds_capacity() raises:
    """Line longer than buffer capacity (should raise error)."""
    var long_line = String("")
    for _ in range(100):
        long_line += "A"
    var content = long_line + "\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64, growth_enabled=False)

    with assert_raises(contains="Line exceeds buffer capacity of 64 bytes"):
        _ = line_iter.next_line()

    print("✓ test_next_line_exceeds_capacity passed")


def test_exact_limit_final_line() raises:
    for size in [1, 3]:
        var lines = LineIterator(
            MemoryReader("x\nabc"), capacity=size, growth_enabled=size == 1,
            max_capacity=3,
        )
        assert_equal(span_to_string(lines.next_line()), "x")
        assert_equal(span_to_string(lines.next_line()), "abc")
        assert_equal(lines.get_line_number(), 2)
        assert_equal(lines.get_file_position(), 2)
        assert_false(Bool(lines.read_line()))
        assert_false(Bool(lines.read_line()))


def test_line_limit_retry_preserves_error() raises:
    var lines = LineIterator(MemoryReader("abcd"), capacity=3)
    for _ in range(2):
        with assert_raises(contains="Line exceeds buffer capacity"):
            _ = lines.read_line()
    assert_equal(lines.get_line_number(), 0)


def test_next_line_exceeds_max_capacity() raises:
    """Growth stops at the configured maximum."""
    var long_line = String("")
    for _ in range(200):
        long_line += "A"
    var content = long_line + "\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(
        reader^, capacity=64, growth_enabled=True, max_capacity=150
    )

    with assert_raises(
        contains="Line exceeds max buffer capacity of 150 bytes"
    ):
        _ = line_iter.next_line()

    print("✓ test_next_line_exceeds_max_capacity passed")


# ============================================================================
# Iterator Protocol Tests (Sanity Checks) - Basic Iterator Behavior
# ============================================================================


def test_line_iterator_for_loop() raises:
    """Basic for line in line_iter iteration."""
    var content = "Line 1\nLine 2\nLine 3\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var lines = List[String]()
    for line in line_iter:
        lines.append(span_to_string(line))

    assert_equal(len(lines), 3, "Should iterate over 3 lines")
    assert_equal(lines[0], "Line 1", "First line should match")
    assert_equal(lines[1], "Line 2", "Second line should match")
    assert_equal(lines[2], "Line 3", "Third line should match")

    print("✓ test_line_iterator_for_loop passed")


def test_line_iterator_for_loop_multiple_lines() raises:
    """Iterate over multiple lines."""
    var content = "A\nB\nC\nD\nE\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var lines = List[String]()
    for line in line_iter:
        lines.append(span_to_string(line))

    assert_equal(len(lines), 5, "Should iterate over 5 lines")
    assert_equal(lines[0], "A", "First line should match")
    assert_equal(lines[4], "E", "Last line should match")

    print("✓ test_line_iterator_for_loop_multiple_lines passed")


def test_line_iterator_stop_iteration() raises:
    """Iterator raises StopIteration at EOF."""
    var content = "Line 1\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var lines = List[String]()
    for line in line_iter:
        lines.append(span_to_string(line))

    assert_equal(len(lines), 1, "Should iterate over 1 line")
    assert_equal(lines[0], "Line 1", "Line should match")

    # Next iteration should not execute (StopIteration raised internally)
    var count = 0
    for _ in line_iter:
        count += 1

    assert_equal(count, 0, "Should not iterate after EOF")

    print("✓ test_line_iterator_stop_iteration passed")


# ============================================================================
# Iterator Protocol Tests (Sanity Checks) - has_more() Method
# ============================================================================


def test_has_more_true() raises:
    """Has_more() returns True when lines available."""
    var content = "Line 1\nLine 2\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    assert_true(line_iter.has_more(), "Should have more lines initially")

    _ = line_iter.next_line()
    assert_true(
        line_iter.has_more(), "Should have more lines after reading one"
    )

    print("✓ test_has_more_true passed")


def test_has_more_false() raises:
    """Has_more() returns False at EOF."""
    var content = "Line 1\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    _ = line_iter.next_line()
    assert_false(line_iter.has_more(), "Should not have more lines at EOF")
    _ = line_iter
    print("✓ test_has_more_false passed")


def test_has_more_after_consuming() raises:
    """Has_more() after consuming all lines."""
    var content = "Line 1\nLine 2\nLine 3\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    assert_true(line_iter.has_more(), "Should have more lines initially")

    _ = line_iter.next_line()
    assert_true(line_iter.has_more(), "Should have more lines")

    _ = line_iter.next_line()
    assert_true(line_iter.has_more(), "Should have more lines")

    _ = line_iter.next_line()
    assert_false(
        line_iter.has_more(), "Should not have more lines after consuming all"
    )

    print("✓ test_has_more_after_consuming passed")


# ============================================================================
# Iterator Protocol Tests (Sanity Checks) - position() Method
# ============================================================================


def test_position_initial() raises:
    """Initial position is 0."""
    var content = "Line 1\nLine 2\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    assert_equal(line_iter.stream_position(), 0, "Initial position should be 0")

    print("✓ test_position_initial passed")


def test_position_advances() raises:
    """Position advances after reading lines."""
    var content = "Line 1\nLine 2\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var pos1 = line_iter.stream_position()
    assert_equal(pos1, 0, "Initial position should be 0")

    _ = line_iter.next_line()
    var pos2 = line_iter.stream_position()
    assert_true(pos2 > pos1, "Position should advance after reading line")

    print("✓ test_position_advances passed")


def test_position_after_multiple_lines() raises:
    """Position after reading multiple lines."""
    var content = "A\nB\nC\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    var pos0 = line_iter.stream_position()
    _ = line_iter.next_line()
    var pos1 = line_iter.stream_position()
    _ = line_iter.next_line()
    var pos2 = line_iter.stream_position()
    _ = line_iter.next_line()
    var pos3 = line_iter.stream_position()

    assert_equal(pos0, 0, "Initial position should be 0")
    assert_true(pos1 > pos0, "Position should advance after first line")
    assert_true(pos2 > pos1, "Position should advance after second line")
    assert_true(pos3 > pos2, "Position should advance after third line")

    print("✓ test_position_after_multiple_lines passed")


def test_next_line_position_after_boundary_cross() raises:
    """Position advances correctly after reading a line that required refill."""
    var line1 = String("")
    for _ in range(50):
        line1 += "A"
    var line2 = String("")
    for _ in range(30):
        line2 += "B"
    var content = line1 + "\n" + line2 + "\n"

    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var pos0 = line_iter.stream_position()
    assert_equal(pos0, 0, "Initial position should be 0")

    _ = line_iter.next_line()
    var pos1 = line_iter.stream_position()
    assert_true(pos1 > pos0, "Position should advance after first line")
    assert_equal(
        pos1, 51, "Position after first line should be 51 (50 chars + newline)"
    )

    _ = line_iter.next_line()
    var pos2 = line_iter.stream_position()
    assert_true(pos2 > pos1, "Position should advance after second line")
    assert_equal(
        pos2, 82, "Position after second line should be 82 (51 + 30 + newline)"
    )

    print("✓ test_next_line_position_after_boundary_cross passed")


# ============================================================================
# next_complete_line() Tests
# ============================================================================


def test_next_complete_line_returns_line_when_newline_in_buffer() raises:
    """Next_complete_line returns the line and consumes when newline is in buffer.
    """
    var content = "Hello\n"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^, capacity=64)

    var line = line_iter.next_complete_line()
    assert_equal(
        span_to_string(line), "Hello", "Complete line content should match"
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_complete_line()

    print(
        "✓ test_next_complete_line_returns_line_when_newline_in_buffer passed"
    )


def test_next_complete_line_raises_incomplete_when_no_newline() raises:
    """Next_complete_line raises INCOMPLETE_LINE when no newline in buffer, does not consume.
    """
    var content = "incomplete"
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    with assert_raises(contains="INCOMPLETE_LINE"):
        _ = line_iter.next_complete_line()

    var line = line_iter.next_line()
    assert_equal(
        span_to_string(line),
        "incomplete",
        "next_line should still return full content after fallback",
    )

    with assert_raises(contains="EOF"):
        _ = line_iter.next_line()

    print("✓ test_next_complete_line_raises_incomplete_when_no_newline passed")


def test_next_complete_line_raises_eof_when_empty_buffer_at_eof() raises:
    """Next_complete_line raises EOF when buffer is empty and at EOF."""
    var content = ""
    var reader = create_memory_reader(content)
    var line_iter = LineIterator(reader^)

    with assert_raises(contains="EOF"):
        _ = line_iter.next_complete_line()

    print(
        "✓ test_next_complete_line_raises_eof_when_empty_buffer_at_eof passed"
    )


# ============================================================================
# Main Test Runner
# ============================================================================


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_checked_lines_keep_empty_and_resume_growth() raises:
    var lines = LineIterator(
        MemoryReader("\nabcdef\r\nlast"),
        capacity=2,
        growth_enabled=True,
        max_capacity=16,
    )
    var result = List[String]()
    while case .some(line) = lines.read_line():
        result.append(span_to_string(line))
    assert_equal(len(result), 3)
    assert_equal(result[0], "")
    assert_equal(result[1], "abcdef")
    assert_equal(result[2], "last")


def test_exact_limit_file_eof_probe() raises:
    from blazeseq.io import FileReader
    from std.pathlib import Path

    var lines = LineIterator(
        FileReader(Path("tests/test_data/line_exact_eof.txt")),
        capacity=2,
    )
    assert_equal(span_to_string(lines.next_line()), "ab")
    assert_false(Bool(lines.read_line()))


def test_complete_line_tracks_position_and_refills_at_capacity() raises:
    var lines = LineIterator(create_memory_reader("a\r\nb\nc\n"), capacity=5)
    assert_equal(span_to_string(lines.next_complete_line()), "a")
    assert_equal(span_to_string(lines.next_complete_line()), "b")
    assert_equal(lines.get_file_position(), 3)
    assert_equal(span_to_string(lines.next_complete_line()), "c")
    assert_equal(lines.get_file_position(), 5)
    assert_equal(lines.get_line_number(), 3)
    with assert_raises(contains="EOF"):
        _ = lines.next_complete_line()


def test_scalar_separator_checks_before_consuming() raises:
    var lines = LineIterator(create_memory_reader("x\n+\r\nbad\n"), capacity=5)
    _ = lines.next_line()
    assert_equal(span_to_string(lines.consume_line_scalar()), "+")
    assert_equal(lines.get_file_position(), 2)
    with assert_raises(contains="OTHER"):
        _ = lines.consume_line_scalar()
    assert_equal(lines.get_line_number(), 2)
    assert_equal(span_to_string(lines.next_line()), "bad")


def test_complete_line_handles_known_eof_without_terminator() raises:
    var lines = LineIterator(create_memory_reader("a\ntail"))
    _ = lines.next_complete_line()
    assert_equal(Int(lines.buffer.compact_and_fill()), 0)
    assert_equal(span_to_string(lines.next_complete_line()), "tail")
    assert_equal(lines.get_file_position(), 2)
    assert_equal(lines.get_line_number(), 2)
    with assert_raises(contains="EOF"):
        _ = lines.next_complete_line()
