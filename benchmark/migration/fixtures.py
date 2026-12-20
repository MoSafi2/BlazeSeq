"""Generate identical inputs in an external directory for both revisions."""
import gzip
import hashlib
from pathlib import Path
import sys

root = Path(sys.argv[1])
root.mkdir(parents=True, exist_ok=True)
record = b"@read\n" + b"ACGT"*38 + b"\n+\n" + b"I"*152 + b"\n"
large = record * 100000
for name, data in {
    "empty": b"", "valid": record*3, "middle": record + b"!" + record[1:] + record,
    "short": record + record[:-5], "bulk": large, "bulk.gz": gzip.compress(large, mtime=0),
}.items():
    (root/(name+".fastq")).write_bytes(data)
    print(name, len(data), hashlib.sha256(data).hexdigest())
