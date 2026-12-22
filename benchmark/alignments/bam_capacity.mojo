"""Untimed single-worker BAM buffer and reusable output capacities in bytes."""

from blazeseq import BamReader, DecodedAlignment
from blazeseq.alignment.decoded_tags import _DTYPES
from std.sys import argv, size_of


def reserved[T: Movable](values: List[T]) -> Int:
    return values.capacity() * size_of[T]()


def output_bytes(row: DecodedAlignment) -> Int:
    var n = (
        reserved(row._names)
        + reserved(row._bases)
        + reserved(row._scores)
        + reserved(row._ops)
        + reserved(row._tags.entries)
        + reserved(row._tags.text)
    )
    comptime for i in range(len(_DTYPES)):
        n += reserved(row._tags.pool[_DTYPES[i]]())
    return n


def main() raises:
    var reader = BamReader(argv()[1])
    var row = DecodedAlignment()
    var records = 0
    var largest = 0
    var retained = 0
    var growth_rows = 0
    var last_growth = 0
    var initial = reader._buffer.capacity()
    while case .some(view) = reader.next_view():
        records += 1
        largest = max(largest, len(view._data))
        row.replace(view)
        var current = output_bytes(row)
        if current > retained:
            growth_rows += 1
            last_growth = records
            retained = current
    print(
        records,
        largest,
        reader._buffer.source._input.capacity(),
        reserved(reader._buffer.source._out),
        initial,
        reader._buffer.capacity(),
        retained,
        growth_rows,
        last_growth,
    )
