"""Shared structural checks for SAM and BAM auxiliary fields."""

from .fields import _valid_tag_name


def _index(c: Byte) -> Int:
    if c >= 97:
        return Int(c) - 97
    if c >= 65:
        return Int(c) - 65 + 26
    return Int(c) - 48 + 52


struct _TagNames(Movable):
    # First letter selects a word. The second letter or digit selects a bit.
    var seen: Array[UInt64, 52]

    def __init__(out self):
        self.seen = Array[UInt64, 52](fill=0)

    def add(mut self, a: Byte, b: Byte) raises:
        if not _valid_tag_name(a, b):
            raise Error("Invalid alignment tag name")
        var i = _index(a)
        var bit = UInt64(1) << UInt64(_index(b))
        if self.seen[i] & bit:
            raise Error("Duplicate alignment tag")
        self.seen[i] |= bit


def _hex(data: Span[Byte, _]) raises:
    if len(data) % 2:
        raise Error("Odd-length hex tag")
    for ch in data:
        if not (48 <= ch <= 57 or 65 <= ch <= 70):
            raise Error("Invalid hex tag")
