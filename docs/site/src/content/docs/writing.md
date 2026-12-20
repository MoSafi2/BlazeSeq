---
title: Write records
description: Write files, memory buffers and gzip streams with checked completion.
---

## Stream FASTQ to gzip

```mojo
from blazeseq import FastqReader, open_writer

def main() raises:
    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz", level=3) as writer:
        while case .some(record) = reader.next_view():
            writer.write(record)
```

The reader detects gzip from the input bytes. The writer selects gzip for a `.gz` path. Use `compression=.plain` or `compression=.gzip` to override the suffix. Opening an output path truncates it. The standalone CLI example checks for an existing file first.

Use checked reads for conversions. A malformed record raises an error and a healthy writer finishes the records already supplied. A readable gzip file can therefore contain only part of the input. Report success after the `with` block.

## Destinations and levels

Serial gzip accepts levels 0 through 9 and defaults to zlib's setting. Level 0 still creates a gzip
stream. Plain output ignores the level.

Pass an open `FileHandle` or a `List[Byte]` to borrow it instead. Both
default to plain bytes. Files remain open and lists retain their previous
contents with new bytes appended. Leave the destination untouched until
the scope exits.

```mojo
from blazeseq import FastqRecord, open_writer

def main() raises:
    var output = List[Byte]()
    with open_writer(output) as writer:
        writer.write(FastqRecord("r1", "ACGT", "IIII"))
    print(len(output))
```

Records include their own terminators. Strings and `write_bytes(span)`
receive no extra separators. Pass an ID without its FASTQ marker to the
three-field constructor. The four-line string constructor consumes one
leading marker. A record, view or batch can be reused after `write` returns.

## Flush and completion

Use `flush()` for midstream visibility. Automatic drains leave compression
running. `bytes_written()` counts source bytes acknowledged by the backend,
excluding pending bytes. Scope exit drains the buffer and finishes gzip
even on early return. A body exception takes precedence over errors during
cleanup. Failed output is terminal and may be partial. Check for success
after leaving the scope.

## Custom backends

For custom destinations implement `WriterBackend.write_once(mut self,
data: Span[Byte, _]) raises -> Int`. Return the number of source bytes
accepted synchronously. A nonempty span requires positive progress.
Optional `flush` and `close` hooks default to no-ops. Release resources
independently of successful completion. Use `with BufferedWriter(backend^)
as writer` or `with BufferedWriter(GzipEncoder(backend^)) as writer`.
A helper receiving the scoped handle can take `mut writer: WriterHandle[S]`
with `S: WriterBackend`.

The old `buffered_writer_for_*` constructors, `MemoryWriter` and
`GZWriter` are replaced by `open_writer`. Custom backends migrate from
`write_from_buffer` to `write_once`. The output scope is single-use.
Only its handle exposes checked writes.

[open_writer](../api/blazeseq/io/output/open_writer/) · [BufferedWriter](../api/blazeseq/io/writers/bufferedwriter/) · [GzipEncoder](../api/blazeseq/io/encode/gzipencoder/) · [WriterBackend](../api/blazeseq/io/writers/writerbackend/)
