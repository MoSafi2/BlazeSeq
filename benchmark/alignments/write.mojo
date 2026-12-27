"""Time complete alignment rewrites, including final compression and close."""
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import (
    SamReader,
    BamReader,
    open_writer,
    Index,
    IndexFormat,
    BamRecord,
    SamRecord,
)


def main() raises:
    var args = argv()
    if len(args) != 5:
        raise Error(
            "input output checked|raw|index|standalone|preload|preload_raw"
            " workers"
        )
    var src = String(args[1])
    var path = String(args[2])
    var mode = String(args[3])
    var workers = Int(String(args[4]))
    var t = perf_counter_ns()
    var count = 0
    if src.endswith(".bam"):
        var reader = BamReader(src)
        var rows = List[BamRecord]()
        if mode.startswith("preload"):
            while case .some(item) = reader.next_view():
                rows.append(item.to_record())
            t = perf_counter_ns()
        with open_writer(
            path, reader.header(), workers=workers, index=mode == "index"
        ) as writer:
            for i in range(len(rows)):
                if mode == "preload_raw":
                    writer.write_raw(rows[i])
                else:
                    writer.write(rows[i])
                count += 1
            while case .some(row) = reader.next_view():
                if mode == "raw":
                    writer.write_raw(row)
                else:
                    writer.write(row)
                count += 1
    else:
        var reader = SamReader(src)
        var rows = List[SamRecord]()
        if mode.startswith("preload"):
            while case .some(item) = reader.next_view():
                rows.append(item.to_record())
            t = perf_counter_ns()
        with open_writer(
            path, reader.header(), workers=workers, index=mode == "index"
        ) as writer:
            for i in range(len(rows)):
                if mode == "preload_raw":
                    writer.write_raw(rows[i])
                else:
                    writer.write(rows[i])
                count += 1
            while case .some(row) = reader.next_view():
                if mode == "raw":
                    writer.write_raw(row)
                else:
                    writer.write(row)
                count += 1
    if mode == "standalone":
        var idx = Index.build(path)
        idx.write(path + (".csi" if idx.is_csi() else ".bai"))
    print(count, perf_counter_ns() - t)
