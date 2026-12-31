"""Checked field conversion shared by tabular readers."""

from std.collections.string import StringSpan
from blazeseq.errors import ParseContext, ParseError


def field_error(ctx: ParseContext, message: String) -> ParseError:
    """Build a parse error carrying the location of the offending field."""
    return ParseError(
        message, ctx.record_number, ctx.line_number, ctx.file_position
    )


@inline(.always)
def unsigned[
    limit: UInt64 = 18446744073709551615
](data: Span[Byte, _], ctx: ParseContext) raises ParseError -> UInt64:
    """Parse an unsigned decimal field and reject invalid digits or values
    exceeding the compile-time limit.
    """
    if not len(data):
        raise field_error(ctx, "Empty integer field")
    var value: UInt64 = 0
    for b in data:
        if b < 48 or b > 57:
            raise field_error(ctx, "Invalid byte in integer field")
        var digit = UInt64(b - 48)
        if value > limit // 10 or (value == limit // 10 and digit > limit % 10):
            raise field_error(ctx, "Integer overflow")
        value = value * 10 + digit
    return value


def feature_score(
    data: Span[Byte, _], ctx: ParseContext
) raises ParseError -> Optional[Float64]:
    """Return None for a dot. Otherwise parse the entire signed decimal or
    exponent token. Trailing characters raise ParseError.
    """
    if len(data) == 1 and data[0] == 46:
        return None
    var i = 0
    var n = len(data)
    if i < n and (data[i] == 43 or data[i] == 45):
        i += 1
    var digits = 0
    while i < n and 48 <= data[i] <= 57:
        digits += 1
        i += 1
    if i < n and data[i] == 46:
        i += 1
        while i < n and 48 <= data[i] <= 57:
            digits += 1
            i += 1
    if not digits:
        raise field_error(ctx, "Invalid score")
    if i < n and (data[i] == 69 or data[i] == 101):
        i += 1
        if i < n and (data[i] == 43 or data[i] == 45):
            i += 1
        if i == n:
            raise field_error(ctx, "Missing score exponent")
        while i < n and 48 <= data[i] <= 57:
            i += 1
    if i != n:
        raise field_error(ctx, "Invalid score")
    try:
        var value = atof(StringSpan(unsafe_from_utf8=data))
        if abs(value) <= 1.7976931348623157e308:
            return value
    except:
        pass
    raise field_error(ctx, "Invalid score")
