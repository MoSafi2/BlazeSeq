"""Custom error types for BlazeSeq with contextual information.

Public API:
- FastxErrorCode: trivial enum for hot-path returns (no raise) — FASTQ/FASTA codes
- ParseContext: parser position context (record number, line number, file position)
- ParseError, ValidationError: structs with message and context
- raise_parse_error, raise_validation_error: format + raise helpers (cold path)
- format_parse_error, format_parse_error_from_code, format_validation_error_from_code: build error strings from codes
- buffer_capacity_error: build buffer-capacity message for callers that raise Error(...)
"""

from std.sys import stderr


def _report_diagnostic(message: Some[Writable]):
    print(message, file=stderr)


# ---------------------------------------------------------------------------
# ParseContext: parser position passed to error helpers
# ---------------------------------------------------------------------------


@fieldwise_init
struct ParseContext(Copyable, Movable, TrivialRegisterPassable):
    """Parser position context: record number, line number, file position. Used for error reporting.
    """

    var record_number: Int
    """Record number used for diagnostics."""
    var line_number: Int
    """Source line number used for diagnostics."""
    var file_position: Int64
    """Byte position associated with the current row."""


# ---------------------------------------------------------------------------
# FastxErrorCode: trivial enum for hot-path error returns (no raise)
# ---------------------------------------------------------------------------


struct FastxErrorCode(Copyable, Equatable, TrivialRegisterPassable):
    """Trivial error code returned by low-level parsing/validation; caller builds and raises.
    """

    var value: Int8
    """Numeric parser status."""

    @inline(.always)
    def __init__(out self, value: Int8):
        """Wrap a numeric status. Prefer the named constants for comparisons."""
        self.value = value

    comptime OK = Self(0)
    """Record passed validation."""
    # Parse structure (_validate_fastq_structure)
    comptime ID_NO_AT = Self(1)
    """FASTQ identifier line lacks its @ prefix."""
    comptime SEP_NO_PLUS = Self(2)
    """FASTQ separator lacks its + prefix."""
    comptime SEQ_QUAL_LEN_MISMATCH = Self(3)
    """Sequence and quality lengths disagree."""
    # Validation
    comptime ASCII_INVALID = Self(4)
    """Input contains an invalid ASCII byte."""
    comptime QUALITY_OUT_OF_RANGE = Self(5)
    """Quality byte lies outside the selected schema’s limits."""
    # Refill / EOF
    comptime EOF = Self(6)
    """No more records remain."""
    comptime UNEXPECTED_EOF = Self(7)
    """Input ended partway through a record."""
    comptime BUFFER_EXCEEDED = Self(8)
    """Input exceeds the available buffer."""
    comptime BUFFER_AT_MAX = Self(9)
    """Buffer has reached its configured growth limit."""
    comptime OTHER = Self(10)
    """Failure outside the named parser categories."""

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        """Compare numeric parser status codes."""
        return self.value == other.value

    @inline(.always)
    def __ne__(self, other: Self) -> Bool:
        """Test whether the numeric parser status codes differ."""
        return self.value != other.value

    def message(self) -> String:
        """Return a human-readable message for this error code."""
        return _message_for_code(self)


def _message_for_code(code: FastxErrorCode) -> String:
    """Internal: return default message for a FastxErrorCode. Used when building ParseError/ValidationError.
    """
    match code:
        case == FastxErrorCode.ID_NO_AT:
            return "Sequence id line does not start with '@'"
        case == FastxErrorCode.SEP_NO_PLUS:
            return "Separator line does not start with '+'"
        case == FastxErrorCode.SEQ_QUAL_LEN_MISMATCH:
            return "Quality and sequence line do not match in length"
        case == FastxErrorCode.ASCII_INVALID:
            return "Non ASCII letters found"
        case == FastxErrorCode.QUALITY_OUT_OF_RANGE:
            return (
                "Corrupt quality score according to provided schema. "
                "Check the quality bytes and the reader’s schema setting."
            )
        case == FastxErrorCode.UNEXPECTED_EOF:
            return "Unexpected end of file in FASTQ record"
        case == FastxErrorCode.BUFFER_EXCEEDED:
            return "FASTQ record exceeds buffer capacity"
        case == FastxErrorCode.BUFFER_AT_MAX:
            return (
                "FASTQ record exceeds maximum buffer capacity. Check the "
                "record boundaries before increasing max_capacity."
            )
        case _:
            return "Parse or validation error"


def format_parse_error_from_code(
    code: FastxErrorCode,
    record_number: Int,
    line_number: Int,
    file_position: Int64,
    record_snippet: String = "",
) -> String:
    """Build full ParseError string from error code and context (cold path).

    Returns the full formatted error string, including contextual lines such as
    "Record number", "Line number", "File position", and "Record snippet" when
    that information is available. This is used by callers that raise
    `Error(String)` so that `String(Error)` already contains rich context.
    """
    var parse_err = ParseError(
        _message_for_code(code),
        record_number=record_number,
        line_number=line_number,
        file_position=file_position,
        record_snippet=record_snippet,
    )
    # Use the Writable implementation to build the complete message with
    # contextual fields, instead of returning only the base message.
    return String(parse_err)


def format_validation_error_from_code(
    code: FastxErrorCode,
    record_number: Int,
    field: String = "",
    record_snippet: String = "",
) -> String:
    """Build full ValidationError string from error code and context (cold path).

    Returns the full formatted error string, including contextual lines such as
    "Record number", "Field", and "Record snippet" when that information is
    available.
    """
    var field_name = field
    if field_name.byte_length() == 0 and code == FastxErrorCode.ASCII_INVALID:
        field_name = "ascii"
    elif (
        field_name.byte_length() == 0
        and code == FastxErrorCode.QUALITY_OUT_OF_RANGE
    ):
        field_name = "quality"
    var val_err = ValidationError(
        _message_for_code(code),
        record_number=record_number,
        field=field_name,
        record_snippet=record_snippet,
    )
    return String(val_err)


struct ParseError(Writable):
    """Describe a read or parse failure with the source context available to the
    format reader.

    Record and line numbers are one-based when known. A zero value can mean
    unavailable context. The byte position and input excerpt depend on the
    reader. Use the message even when no location was recorded.
    """

    var message: String
    """Description of the input failure."""
    var record_number: Int  # 1-indexed record number
    """Record number associated with the failure."""
    var line_number: Int  # 1-indexed line number in file
    """Source line associated with the failure."""
    var file_position: Int64  # Byte position in file
    """Source byte position reported by the reader."""
    var record_snippet: String  # First 100-200 chars of problematic record
    """Short input excerpt for identifying the offending record."""

    def __init__(
        out self,
        message: String,
        record_number: Int = 0,
        line_number: Int = 0,
        file_position: Int64 = 0,
        record_snippet: String = "",
    ):
        """Initialize ParseError with message and optional context.

        Args:
            message: The error message.
            record_number: 1-indexed record number where error occurred (0 if unknown).
            line_number: 1-indexed line number in file (0 if unknown).
            file_position: Byte position in file (0 if unknown).
            record_snippet: First 100-200 chars of problematic record (empty if unavailable).
        """
        self.message = message
        self.record_number = record_number
        self.line_number = line_number
        self.file_position = file_position
        self.record_snippet = record_snippet

    def write_to[w: Writer](self, mut writer: w):
        """Write error to writer without building an intermediate String."""
        writer.write(self.message)
        if self.record_number > 0:
            writer.write("\n  Record number: ")
            writer.write(self.record_number)
        if self.line_number > 0:
            writer.write("\n  Line number: ")
            writer.write(self.line_number)
        if self.file_position > 0:
            writer.write("\n  File position: ")
            writer.write(self.file_position)
        if self.record_snippet.byte_length() > 0:
            writer.write("\n  Record snippet: ")
            writer.write(self.record_snippet)


struct ValidationError(Writable):
    """Report an optional FASTQ validation failure. Reader-level parsing errors
    use ParseError with input context.
    """

    var message: String
    """Description of the input failure."""
    var record_number: Int
    """Record number associated with the failure."""
    var field: String  # "header", "sequence", "quality", etc.
    """Name of the field that failed validation."""
    var record_snippet: String
    """Short input excerpt for identifying the offending record."""

    def __init__(
        out self,
        message: String,
        record_number: Int = 0,
        field: String = "",
        record_snippet: String = "",
    ):
        """Initialize ValidationError with message and optional context.

        Args:
            message: The error message.
            record_number: 1-indexed record number where error occurred (0 if unknown).
            field: Field name where validation failed (e.g., "header", "sequence", "quality").
            record_snippet: First 100-200 chars of problematic record (empty if unavailable).
        """
        self.message = message
        self.record_number = record_number
        self.field = field
        self.record_snippet = record_snippet

    def write_to[w: Writer](self, mut writer: w):
        """Write error to writer without building an intermediate String."""
        writer.write(self.message)
        if self.record_number > 0:
            writer.write("\n  Record number: ")
            writer.write(self.record_number)
        if self.field.byte_length() > 0:
            writer.write("\n  Field: ")
            writer.write(self.field)
        if self.record_snippet.byte_length() > 0:
            writer.write("\n  Record snippet: ")
            writer.write(self.record_snippet)


# ---------------------------------------------------------------------------
# Shared error message helpers (for consistent Error strings across modules)
# ---------------------------------------------------------------------------


def buffer_capacity_error(
    capacity: Int,
    max_capacity: Int = 0,
    growth_hint: Bool = False,
    at_max: Bool = False,
) -> String:
    """Build a single "line exceeds buffer" message for use by LineIterator and parser/utils.

    Args:
        capacity: Current buffer capacity in bytes.
        max_capacity: Maximum buffer capacity when growth is enabled (0 if N/A).
        growth_hint: If True, append hint to enable buffer_growth or use larger buffer_capacity.
        at_max: If True and max_capacity > 0, message is about exceeding max capacity.

    Returns:
        A string suitable for raise Error(...).
    """
    var msg: String
    if at_max and max_capacity > 0:
        msg = (
            "Line exceeds max buffer capacity of "
            + String(max_capacity)
            + " bytes"
        )
    else:
        msg = "Line exceeds buffer capacity of " + String(capacity) + " bytes"
    if growth_hint:
        msg += ". Enable buffer_growth or use a larger buffer_capacity."
    return msg


# ---------------------------------------------------------------------------
# format_parse_error: build a formatted string from context + message
# ---------------------------------------------------------------------------


@doc_hidden
def format_parse_error(
    ctx: ParseContext,
    message: String,
    record_snippet: String = "",
    record_offset: Int = 0,
) -> String:
    """Build ParseError from message and parser context; return formatted string for raising Error.
    """
    var parse_err = ParseError(
        message,
        record_number=ctx.record_number + record_offset,
        line_number=ctx.line_number,
        file_position=ctx.file_position,
        record_snippet=record_snippet,
    )
    return String(parse_err)


@doc_hidden
def format_parse_error(
    message: String,
    record_number: Int,
    line_number: Int,
    file_position: Int64,
    record_snippet: String,
) -> String:
    """Legacy 5-arg overload; delegates to ParseContext-based implementation."""
    return format_parse_error(
        ParseContext(record_number, line_number, file_position),
        message,
        record_snippet,
        0,
    )


# ---------------------------------------------------------------------------
# raise_parse_error / raise_validation_error: format + raise (cold path)
# ---------------------------------------------------------------------------


def raise_parse_error(
    ctx: ParseContext,
    message: String,
    snippet: String = "",
) raises:
    """Format a ParseError with context and raise it. Never returns.

    All parsers should call this instead of constructing error strings inline.
    """
    raise Error(
        String(
            ParseError(
                message,
                record_number=ctx.record_number,
                line_number=ctx.line_number,
                file_position=ctx.file_position,
                record_snippet=snippet,
            )
        )
    )


def raise_validation_error(
    ctx: ParseContext,
    message: String,
    field: String = "",
    snippet: String = "",
) raises:
    """Format a ValidationError with context and raise it. Never returns.

    All parsers should call this instead of constructing error strings inline.
    """
    raise Error(
        String(
            ValidationError(
                message,
                record_number=ctx.record_number,
                field=field,
                record_snippet=snippet,
            )
        )
    )
