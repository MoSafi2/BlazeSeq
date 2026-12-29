"""Time checked FASTQ ingestion with reusable storage and completed transfers."""

from blazeseq import Encoding, FastqBatch, FastqReader, Fastq, Seq
from max.gpu.host import DeviceContext
from std.sys import argv
from std.time import perf_counter_ns


def measure[
    mode: StaticString
](ctx: DeviceContext, path: String, rows: Int, pinned: Int) raises:
    ctx.synchronize()
    var start = perf_counter_ns()
    var reader = FastqReader(path, batch_size=rows)
    var records = 0
    var bases = 0
    var batches = 0
    comptime if mode == "views":
        while case .some(row) = reader.next_view():
            records += 1
            bases += len(row)
    elif mode == "host":
        var host = FastqBatch(capacity=rows)
        while reader.read_into(host):
            records += len(host)
            bases += host.seq_len()
            batches += 1
    else:
        comptime encoding = Encoding.dna2n if mode == "packed" else Encoding.raw
        comptime Layout = Fastq[encoding] if mode == "full" else Seq[encoding]
        var stream = reader.device_batches[Layout](ctx, pinned_bytes=pinned)
        var first = stream.next_batch()
        if first:
            var dst = first.take()
            while True:
                comptime if mode == "full":
                    records += rebind[Fastq[encoding]](dst).num_records
                    bases += Int(rebind[Fastq[encoding]](dst).seq_len)
                else:
                    records += rebind[Seq[encoding]](dst).num_records
                    bases += Int(rebind[Seq[encoding]](dst).seq_len)
                batches += 1
                if not stream.read_into(dst):
                    break
        ctx.synchronize()
    var elapsed = perf_counter_ns() - start
    print(mode, rows, pinned, records, bases, batches, elapsed)


def main() raises:
    var args = argv()
    if len(args) < 3 or len(args) > 6:
        raise Error(
            "Usage: bench FILE views|host|raw|packed|full [repeats [rows"
            " [pinned_bytes]]]"
        )
    var path = String(args[1])
    var mode = String(args[2])
    var repeats = Int(args[3]) if len(args) > 3 else 5
    var rows = Int(args[4]) if len(args) > 4 else 4096
    var pinned = Int(args[5]) if len(args) > 5 else 32 * 1024 * 1024
    if repeats < 1 or rows < 1 or pinned < 2:
        raise Error(
            "Expected positive repetitions and rows and at least two pinned"
            " bytes"
        )
    var ctx = DeviceContext()
    print("mode rows pinned_bytes records bases batches elapsed_ns")
    for _ in range(repeats):
        if mode == "views":
            measure["views"](ctx, path, rows, pinned)
        elif mode == "host":
            measure["host"](ctx, path, rows, pinned)
        elif mode == "raw":
            measure["raw"](ctx, path, rows, pinned)
        elif mode == "packed":
            measure["packed"](ctx, path, rows, pinned)
        elif mode == "full":
            measure["full"](ctx, path, rows, pinned)
        else:
            raise Error("Unknown benchmark mode")
