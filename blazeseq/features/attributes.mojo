"""Single pass, borrowed attribute scanning. Decode only requested values."""

from blazeseq.byte_string import BString
from blazeseq.errors import ParseContext, ParseError, _report_diagnostic
from blazeseq.io.fields import field_error
from std.collections.string import StringSpan


def _hex(b: Byte) -> Int:
    if 48 <= b <= 57:
        return Int(b) - 48
    if 97 <= (b | 32) <= 102:
        return Int(b | 32) - 87
    return -1


def decode[
    gtf: Bool
](raw: Span[Byte, _], ctx: ParseContext) raises ParseError -> BString:
    """Decode one attribute component according to the selected annotation
    syntax. Report malformed escapes at the supplied source location.
    """
    var start = 0
    var i = 0
    var result = BString()
    while i < len(raw):
        comptime if gtf:
            if raw[i] != 92 or i + 1 == len(raw):
                i += 1
                continue
            var b = raw[i + 1]
            if b == 110:
                b = 10
            elif b == 116:
                b = 9
            elif b == 114:
                b = 13
            elif b != 34 and b != 92:
                i += 2
                continue
            result.extend(raw[start:i])
            result.extend(Span(Array[Byte, 1](fill=b)))
            i += 2
        else:
            if raw[i] != 37:
                i += 1
                continue
            if (
                i + 2 >= len(raw)
                or _hex(raw[i + 1]) < 0
                or _hex(raw[i + 2]) < 0
            ):
                raise field_error(ctx, "Invalid GFF3 percent escape")
            result.extend(raw[start:i])
            var b = Byte(16 * _hex(raw[i + 1]) + _hex(raw[i + 2]))
            result.extend(Span(Array[Byte, 1](fill=b)))
            i += 3
        start = i
    if start == 0:
        return BString(raw)
    result.extend(raw[start:])
    return result^


@fieldwise_init
struct AttributeItems[O: ImmOrigin, gtf: Bool](Movable):
    """Use next_item for checked traversal or iterate for diagnostic-only errors.
    """

    var raw: Span[Byte, Self.O]
    """Borrowed bytes of the attributes column."""
    var ctx: ParseContext
    """Location used to report malformed attributes."""
    var pos: Int
    """Byte offset of the next attribute."""

    def _next_raw(
        mut self,
    ) raises ParseError -> Optional[
        Tuple[Span[Byte, Self.O], Span[Byte, Self.O]]
    ]:
        var s = self.raw
        var n = len(s)
        var i = self.pos
        while i < n and (s[i] == 32 or s[i] == 59):
            i += 1
        if i == n or (i == 0 and n == 1 and s[0] == 46):
            return None
        var begin = i
        comptime sep: Byte = 32 if Self.gtf else 61
        while i < n and s[i] != sep and s[i] != 59:
            i += 1
        if i == begin or i == n or s[i] != sep:
            raise field_error(self.ctx, "Malformed annotation attribute")
        var key = s[begin:i]
        i += 1
        var end: Int
        comptime if Self.gtf:
            while i < n and s[i] == 32:
                i += 1
            if i == n or s[i] == 59:
                raise field_error(self.ctx, "Missing GTF attribute value")
            if s[i] == 34:
                i += 1
                begin = i
                while i < n and s[i] != 34:
                    i += 2 if s[i] == 92 else 1
                if i >= n:
                    raise field_error(self.ctx, "Unterminated GTF quote")
                end = i
                i += 1
                while i < n and s[i] == 32:
                    i += 1
                if i < n and s[i] != 59:
                    raise field_error(self.ctx, "Trailing text after GTF quote")
            else:
                begin = i
                while i < n and s[i] != 59:
                    if s[i] == 34:
                        raise field_error(self.ctx, "Unexpected GTF quote")
                    i += 1
                end = i
                while end > begin and s[end - 1] == 32:
                    end -= 1
        else:
            begin = i
            while i < n and s[i] != 59:
                i += 1
            end = i
        self.pos = min(n, i + 1)
        return (key, s[begin:end])

    def next_item(
        mut self,
    ) raises ParseError -> Optional[Tuple[BString, BString]]:
        """Decode the next pair or return None at the end. Raise ParseError
        for malformed input.
        """
        var item = self._next_raw()
        if not item:
            return None
        var pair = item.take()
        return (
            decode[Self.gtf](pair[0], self.ctx),
            decode[Self.gtf](pair[1], self.ctx),
        )

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> Tuple[BString, BString]:
        """Yield decoded pairs in order. Iteration reports a malformed item and
        stops. Use `next_item()` to propagate ParseError.
        """
        try:
            var item = self.next_item()
            if item:
                return item.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct AttributeValues[O: ImmOrigin, gtf: Bool](Movable):
    """Cursor over the values of one attribute key in a borrowed column."""
    var cursor: AttributeItems[Self.O, Self.gtf]
    """Scanner over the original key and value pairs."""
    var key: String
    """Name to match in the attributes column."""
    var pending: Span[Byte, Self.O]
    """Remaining bytes of a matching multi-value field."""
    var pos: Int
    """Offset of the next value within the pending field."""

    def next_value(mut self) raises ParseError -> Optional[BString]:
        """Decode the next matching value. None means exhaustion. A malformed
        field raises ParseError even after earlier matches succeeded. Ordinary
        iteration reports the error and stops.
        """
        while self.pos > len(self.pending):
            var item = self.cursor._next_raw()
            if not item:
                return None
            var pair = item.take()
            if (
                decode[Self.gtf](pair[0], self.cursor.ctx).as_string_slice()
                != self.key
            ):
                continue
            comptime if Self.gtf:
                return decode[True](pair[1], self.cursor.ctx)
            else:
                self.pending = pair[1]
                self.pos = 0
        var start = self.pos
        while self.pos < len(self.pending) and self.pending[self.pos] != 44:
            self.pos += 1
        self.pos += 1
        return decode[False](
            self.pending[start : self.pos - 1], self.cursor.ctx
        )

    def __iter__(var self) -> Self:
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> BString:
        """Yield matching values in order. Call `next_value()` to handle parsing
        failures separately from exhaustion.
        """
        try:
            var value = self.next_value()
            if value:
                return value.take()
        except err:
            _report_diagnostic(err)
        raise StopIteration()


struct AttributeIndex(Copyable, Movable, Sized):
    """Own decoded attributes for repeated lookup.

    A lazy lookup may find the first value before a malformed later field.
    Building an index scans the whole input. Duplicate keys preserve encounter
    order, so two values for the same key remain available in their original
    order.
    """

    var _values: Dict[String, List[BString]]

    def __init__[
        gtf: Bool
    ](out self, var items: AttributeItems[_, gtf]) raises ParseError:
        """Consume the item cursor and group decoded values by key. An error late
        in the input can fail construction even if the first lookup succeeded.
        """
        self._values = Dict[String, List[BString]]()
        while case .some(pair) = items._next_raw():
            var key = decode[gtf](pair[0], items.ctx).to_string()
            ref values = self._values.setdefault(key, List[BString]())
            var raw = pair[1]
            comptime if gtf:
                values.append(decode[True](raw, items.ctx))
            else:
                var start = 0
                for i in range(len(raw) + 1):
                    if i == len(raw) or raw[i] == 44:
                        values.append(decode[False](raw[start:i], items.ctx))
                        start = i + 1

    def get(self, key: String) -> Optional[BString]:
        """Copy the first value for this key or return None if absent."""
        if case .some(values) = self._values.get(key):
            return values[0].copy()
        return None

    def get_all(self, key: String) -> List[BString]:
        """Copy all matching values in order. An absent key gives an empty
        list.
        """
        if case .some(values) = self._values.get(key):
            return values.copy()
        return List[BString]()

    def __len__(self) -> Int:
        """Count distinct keys, including each repeated key only once."""
        return len(self._values)
