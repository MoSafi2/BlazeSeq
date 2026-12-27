"""Buffer-relative byte offsets for parsers and record storage."""


@fieldwise_init
struct ByteRange(ImplicitlyCopyable):
    """A zero-based, half-open byte range that stores no buffer reference.

    Construction is unchecked. Supply a buffer with 0 <= start <= end <= len(data)
    when borrowing the range. Equal offsets select an empty span.
    """

    var start: Int
    """Inclusive byte offset."""

    var end: Int
    """Exclusive byte offset."""

    def get[o: ImmOrigin](self, data: Span[Byte, o]) -> Span[Byte, o]:
        """Borrow the selected bytes from data."""
        return data[self.start : self.end]

    def text[o: ImmOrigin](self, data: Span[Byte, o]) -> StringSpan[origin=o]:
        """Borrow an already validated UTF-8 range without copying."""
        # SAFETY: The caller guarantees that the selected range is valid UTF-8.
        return StringSpan(unsafe_from_utf8=self.get(data))
