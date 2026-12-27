"""BAM-order primary FASTQ benchmark with a shared uncompressed file sink."""
from std.ffi import external_call
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import BamReader
from hybrid import produce


def flush(mut buf: List[Byte], n: Int) raises:
    if n and external_call["write_fastq", Int, type_of(buf.unsafe_ptr()), Int](
        buf.unsafe_ptr(), n
    ):
        raise Error("FASTQ write failed")


def cpu(path: String, workers: Int, mut buf: List[Byte]) raises:
    var reader = BamReader(path, workers=workers)
    var pos = 0
    var forward = StringSpan("=ACMGRSVTWYHKDBN").as_bytes()
    var reverse = StringSpan("=TGKCYSBAWRDMHVN").as_bytes()
    while case .some(row) = reader.next_view():
        var flags = Int(row.flags().bits)
        if flags & 0x900:
            continue
        var data = row._data
        var name = Int(data[8]) - 1
        var n = row.sequence_length()
        if name < 1 or data[32 + name] != 0:
            raise Error("Invalid name")
        var length = name + 6 + 2 * n
        if pos + length > len(buf):
            flush(buf, pos)
            pos = 0
            if length > len(buf):
                buf.resize(length, 0)
        buf[pos] = 64
        buf[pos + 1 : pos + 1 + name].copy_from(data[32 : 32 + name])
        buf[pos + 1 + name] = 10
        var bases = pos + 2 + name
        var scores = bases + n + 3
        buf[bases + n] = 10
        buf[bases + n + 1] = 43
        buf[bases + n + 2] = 10
        buf[scores + n] = 10
        var seq = Int(row._layout.seq)
        var qual = Int(row._layout.qual)
        var rev = (flags & 16) != 0
        var alphabet = reverse if rev else forward
        for j in range(n):
            var idx = n - 1 - j if rev else j
            var packed = data[seq + idx // 2]
            var code = (packed & 15) if idx & 1 else (packed >> 4)
            buf[bases + j] = alphabet[Int(code)]
            var q = data[qual + idx]
            if q > 93 and q != 255:
                raise Error("Invalid quality")
            buf[scores + j] = 34 if q == 255 else q + 33
        pos += length
    flush(buf, pos)


def main() raises:
    var a = argv()
    if len(a) != 5:
        raise Error("input.bam temporary_output_prefix trials window_KiB")
    var path = String(a[1])
    var prefix = String(a[2])
    var trials = Int(String(a[3]))
    var cap = Int(String(a[4])) * 1024
    if cap < 65536 or cap > 64 * 1024 * 1024 or trials < 1:
        raise Error("Invalid parameters")
    var buf = List[Byte](length=cap, fill=0)
    var init = perf_counter_ns()
    if external_call["allocate_fastq", Int, Int](cap):
        raise Error("Allocation failed")
    var setup = perf_counter_ns() - init
    print("workers,mode,sink,trial,bytes,wall_ns,setup_ns")
    try:
        for trial in range(trials + 1):
            for i in range(4):
                var w = [1, 4, 8, 16][(i + trial) % 4]
                for k in range(2):
                    var disk = (trial + k) % 2
                    for j in range(2):
                        var gpu = (j + trial + i) % 2
                        var mode = String("gpu" if gpu else "cpu")
                        var output = (
                            prefix
                            + "."
                            + mode
                            + ".fq" if disk else String("/dev/null")
                        )
                        var dest = output.as_bytes()
                        var start = perf_counter_ns()
                        if external_call[
                            "open_fastq",
                            Int,
                            type_of(dest.unsafe_ptr()),
                            Int,
                            Int,
                        ](dest.unsafe_ptr(), len(dest), gpu):
                            raise Error("Cannot open FASTQ")
                        if gpu:
                            _ = produce(path, w, cap)
                        else:
                            cpu(path, w, buf)
                        var size = external_call["close_fastq", Int]()
                        var elapsed = perf_counter_ns() - start
                        if size < 0:
                            raise Error("Closing FASTQ failed")
                        if trial:
                            print(
                                w,
                                mode,
                                "file" if disk else "null",
                                trial,
                                size,
                                elapsed,
                                setup if gpu else 0,
                                sep=",",
                            )
    except e:
        _ = external_call["close_fastq", Int]()
        external_call["release_windows", NoneType]()
        raise e^
    external_call["release_windows", NoneType]()
