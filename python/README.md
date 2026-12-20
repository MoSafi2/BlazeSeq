# BlazeSeq for Python

Install a matching platform wheel with Python 3.10–3.14. The reader probes the file contents for gzip and accepts ordinary paths and pathlib paths.

```python
import blazeseq

for row in blazeseq.reader("reads.fastq.gz", threads=2):
    print(row.id, row.sequence, row.quality, row.phred_scores)

for batch in blazeseq.FastqReader("reads.fastq").batches_with_size(4096):
    print(batch.num_records(), batch.get_record(0).id)
```

The factory is now `reader(path, quality_schema="generic", threads=1)`. The old `parser` and `create_parser` names are removed. A reader advances one stream. Use `.records`, `.batches` (100 records by default), or call `next_record()` and `next_batch(size)` directly. Only clean EOF raises `StopIteration`. Malformed input propagates an exception.

One worker selects streaming zlib. Zero requests automatic parallelism. Larger budgets use the bundled rapidgzip-mojo shim for seekable gzip. Plain input ignores the budget and pipes remain serial.

Run `pixi run -e dev test-python-wheel-build` followed by `pixi run -e dev test-python-wheel-install` from the repository root to exercise a clean install.
