# BlazeSeq for Python

Read FASTQ records and batches from plain or gzip paths. The bindings accept strings and pathlib paths.

```bash
python -m pip install --only-binary=:all: blazeseq
```

Save as `read_fastq.py` and run `python read_fastq.py reads.fastq.gz`.

<!-- example: read_fastq.py -->
```python
"""Print read identifiers and lengths from a plain or gzip FASTQ file."""

import sys

import blazeseq

for record in blazeseq.reader(sys.argv[1]):
    print(record.id, len(record))
```

## Count with bounded batches

Save as `batches.py` and pass the same input. A second pass requires a fresh reader.

<!-- example: batches.py -->
```python
"""Count reads in batches of at most 4096 records."""

import sys

import blazeseq

reader = blazeseq.FastqReader(sys.argv[1])
print(sum(batch.num_records() for batch in reader.batches_with_size(4096)))
```

## Behavior

Use `reader(path, quality_schema="generic", threads=1)` for the default buffer limits. The old `parser` and `create_parser` names are removed. A reader advances one stream. Use `.records`, `.batches` (100 records by default), or call `next_record()` and `next_batch(size)` directly. Only clean EOF raises `StopIteration`. Malformed input propagates an exception.

Use `next(reader, None)` or iteration in place of `has_more()`. Input buffers start at 256 KiB and grow up to 256 MiB. Both constructors accept `capacity` and `max_capacity` in bytes. Set both to the same value to disable growth.

With `quality_schema="solexa"`, `row.quality` preserves the original string and `row.phred_scores` converts Solexa log odds to rounded Phred scores.

Gzip decoding defaults to serial zlib (`threads=1`). For seekable gzip files, `threads=4` requests four rapidgzip workers. Explicit `threads=0` requests all detected logical cores per reader. Concurrent readers and Python worker processes each get their own budget, so use a fixed count to leave CPU time for downstream stages. This setting controls decompression only. Plain input ignores it and pipes remain serial.

Run `pixi run -e dev test-python-wheel-build` followed by `pixi run -e dev test-python-wheel-install` from the repository root to exercise a clean install.
