from std.sys import argv
from std.pathlib import Path
from blazeseq.fastq.reader import FastqReader
from blazeseq.io.readers import FileReader
from std.time import perf_counter_ns


def main() raises:
    var root = String(argv()[1]) + "/"
    for name in ["empty", "valid", "middle", "short", "missing", "bulk"]:
        for schema in ["generic", "solexa"]:
            for mode in ["direct", "records", "views", "batch"]:
                var n = 0
                var start = perf_counter_ns()
                try:
                    var p = FastqReader[FileReader](
                        FileReader(Path(root + name + ".fastq")), String(schema)
                    )
                    if mode == "records":
                        for _ in p.records():
                            n += 1
                    elif mode == "views":
                        for _ in p.views():
                            n += 1
                    elif mode == "batch":
                        for b in p.batches(2):
                            n += len(b)
                    else:
                        while case .some(_) = p.next_record():
                            n += 1
                except e:
                    print(name, schema, mode, n, e)
                    continue
                print(name, schema, mode, n, perf_counter_ns() - start)
