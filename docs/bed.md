# BED intervals

Choose the number of **standard** columns when you open the reader.
`BedReader("sites.bed")` interprets the first three as chromosome, start and
end. A file with six standard fields and four experiment-specific columns
needs `BedReader[6]` if you want to interpret its name, score and strand.

## Read and validate an interval

```mojo
from blazeseq import BedReader, MemoryReader

def main() raises:
    var reader = BedReader[6, MemoryReader](
        MemoryReader("chr1\t10\t20\tpeak A\t30\t+\tcustom\n")
    )
    while case .some(row) = reader.next_view():
        row.validate()
        print(row.chrom(), row.chrom_start(), row.chrom_end())
        print(row.name().value(), row.score().value(), len(row.extra(0).value()))
```

The row spans ten bases, positions 11 through 20 on chr1. The second line
prints `peak A 30 6`. The space belongs to the name. The six bytes of
`custom` form the first extra field. With the default BED3 interpretation,
`extra(0)` would contain `peak A` instead.

The example knows its optional fields are present. For unknown input, test
them with `if case .some(score) = row.score():`. Calling `chrom()` alone
does not check the score. Use `validate()` before accepting a whole row.
`strict=True` also checks that chromosome names are printable.

## Choose a schema

| Standard fields | Additional interpretation |
| --- | --- |
| 3 | Zero-based start and exclusive end |
| 4, 5 or 6 | Name, then score, then strand |
| 7, 8 or 9 | Thick start, thick end, then item RGB |
| 12 | Block count, sizes and relative starts |

The first data row sets the expected total width. Use
`BedReader[6, flexible=True]` when the number of extras varies. Each row
still needs six standard columns. Tabs preserve spaces in names. In the
absence of tabs the reader accepts spaces as separators.

## Compare intervals and expand blocks

`row.interval()` describes the boundaries. `row.intersects(region)` also
checks the reference. Keep `row.to_region()` if you need that information
after advancing. An interval with equal start and end contains no bases and
intersects nothing. `thick_interval()` distinguishes absent bounds from
equal bounds, which describe an empty extent.

For BED12, `var sizes, starts = row.blocks()` gives parallel lists. Add
`row.chrom_start()` to each relative start. For a row spanning [100, 150)
with sizes `10,15` and starts `0,35`, the blocks are [100, 110) and
[135, 150). The first start must be zero. Blocks must have positive size,
fit the interval, appear in order and never overlap. The list lengths must
match the block count.

## Write a row

`BedWriter` takes ownership of a movable Mojo writer. Use `write_view(row)`
to validate and materialize a view or `write_record(record)` for an owner.
For a string you need to inspect afterward, pass it directly to the record.

```mojo
var text = String()
var record = row.to_record()
record.write_to(text)
print(text, end="")
```

Serialization uses tabs and preserves the column count. Keep the original
bytes separately if you need the exact input spacing.

[Coordinate conventions](README.md#check-fields-and-coordinates) · [BED tests](../tests/bed/test_bed_parser_correctness.mojo)
