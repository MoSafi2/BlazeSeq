---
title: Reading and writing
description: Choose a record lifetime, handle parse errors and write filtered FASTQ to gzip.
---

Use a borrowed view when you can finish with each row before reading the next. Choose an owned record when the data needs to outlive the reader or its current buffer.

| Task | Checked call | Result |
| --- | --- | --- |
| Inspect or immediately write a row | `next_view()` | Borrowed view |
| Keep the next row | `next_record()` | Independent record |
| Refill a record you already own | `read_into(record)` | Boolean indicating whether a row was read |

Each call advances the reader. To keep a row you already inspected, call `view.to_record()` before advancing. Calling `next_record()` would skip to the following row.

This example keeps the first read so its ID is still available after fetching the second.

```example
keep_read.mojo
```

## Propagate errors

Use checked calls when the result depends on processing the whole file. At clean end of file, `next_view()` and `next_record()` return `None` and `read_into()` returns `False`. A read failure raises an error. The single-reader iterators `views()` and `records()` print a diagnostic to standard error and stop, so the loop can finish with partial results.

Some fields are parsed on demand. A BED scan that only reads coordinates can miss an invalid score. Call `row.validate()` on the view to check all standard fields. See [File formats](../formats/) for the checks specific to each reader.

## Gzip input

Readers detect gzip from the input bytes. For a seekable gzip file, `FastqReader(path, threads=4)` requests four rapidgzip workers. The default `threads=1` uses serial zlib. Use `threads=0` to request all logical cores. Pipes use serial decoding, and plain files ignore this setting.

## Write filtered FASTQ

Save this program as `filter_fastq.mojo`. It writes reads of at least 20 bases directly from borrowed views. The writer consumes each view before the reader advances.

```example
filter_fastq.mojo
```

Run it with [reads.fastq](../reads.fastq) and a new output path. All three sample reads pass the filter.

```bash
pixi run mojo run filter_fastq.mojo reads.fastq kept.fastq.gz
```

Opening a file for writing truncates it, so the example checks the path first. The `.gz` suffix selects gzip. Use `compression=.plain` or `compression=.gzip` to override it.

`flush()` makes buffered output visible. Leaving the `with` block finishes the gzip stream. Report success only after the block exits successfully. If reading fails halfway through, the output can be a valid gzip file containing only the earlier reads.
