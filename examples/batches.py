"""Count reads in batches of at most 4096 records."""

import sys

import blazeseq

reader = blazeseq.FastqReader(sys.argv[1])
print(sum(batch.num_records() for batch in reader.batches_with_size(4096)))
