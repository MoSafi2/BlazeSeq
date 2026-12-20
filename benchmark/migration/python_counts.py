import sys
from pathlib import Path
import blazeseq

for name in ("valid", "empty", "middle", "short", "missing"):
    for schema in ("generic", "solexa"):
        for batches in (False, True):
            count = 0
            try:
                factory = getattr(blazeseq, "reader", None) or blazeseq.parser
                reader = factory(str(Path(sys.argv[1]) / (name+".fastq")), schema)
                for item in reader.batches_with_size(2) if batches else reader:
                    count += sum(1 for _ in item) if batches else 1
                print(name, schema, batches, count)
            except Exception as exc:
                print(name, schema, batches, count, type(exc).__name__, exc)
