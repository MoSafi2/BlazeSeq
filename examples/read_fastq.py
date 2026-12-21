"""Print read identifiers and lengths from a plain or gzip FASTQ file."""

import sys

import blazeseq

for record in blazeseq.reader(sys.argv[1]):
    print(record.id, len(record))
