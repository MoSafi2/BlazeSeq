"""Sort and compress on device. Validate in the producer's pinned windows."""
from std.ffi import external_call
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import BamReader, BamView
from blazeseq.io.bgzf_writer import BLOCK
from blazeseq.io.writers import FileWriter, _complete
from blazeseq.bam.decode import _BamBounds
from blazeseq.alignment.header import AlignmentHeader
from blazeseq.alignment.fields import _le32
from blazeseq.alignment.encode import check, bam_header
from blazeseq.alignment.writer import _Sidecar, _Mark
from hybrid import produce_observed, WindowObserver, Target

comptime Words = Pointer[UInt32, MutUntrackedOrigin]


@fieldwise_init
struct Validator(WindowObserver):
    var h: AlignmentHeader
    var first: Bool
    var tail: List[Byte]
    var rows: List[_Mark]
    var offset: Int
    var ns: Int

    def record(mut self, raw: Span[Byte, _]) raises:
        var names, locations = self.h._dictionary()
        var body = raw[4:]
        var row = BamView(body, _BamBounds.scan(body), locations, names)
        var id, _ = check(row, self.h)
        self.rows.append(
            _Mark(len(raw), id, row.start().or_else(-1),
                  row.overlap_end().or_else(-1), row.flags().is_unmapped())
        )
        self.offset += len(raw)

    def observe(mut self, data: Span[Byte, _]) raises:
        var start = perf_counter_ns()
        var p = 0
        if self.first:
            self.first = False
            if len(data) < 12:
                raise Error("Missing BAM header")
            p = 12 + Int(_le32(data, 4))
            if p > len(data):
                raise Error("Header must fit first window")
            for _ in range(Int(_le32(data, p - 4))):
                if p + 8 > len(data):
                    raise Error("Missing reference")
                p += 8 + Int(_le32(data, p))
                if p > len(data):
                    raise Error("Incomplete reference")
        if len(self.tail):
            p = min(len(data), max(0, 4 - len(self.tail)))
            self.tail.extend(data[:p])
            if len(self.tail) < 4:
                return
            var need = 4 + Int(_le32(self.tail[:], 0)) - len(self.tail)
            if need > len(data) - p:
                raise Error("Record exceeds two windows")
            if need + len(self.tail) < 36:
                raise Error("Invalid split record size")
            self.tail.extend(data[p:p+need])
            p += need
            var crossed = self.tail.copy()
            self.record(crossed[:])
            self.tail.clear()
        while p + 4 <= len(data):
            var n = Int(_le32(data, p)) + 4
            if n < 36:
                raise Error("Invalid BAM size")
            if n > len(data) - p:
                break
            self.record(data[p:p+n])
            p += n
        self.tail.extend(data[p:])
        self.ns += Int(perf_counter_ns() - start)


def run(path: String, output: String, algo: Int, slots: Int) raises:
    var start = perf_counter_ns()
    var cap = 32 * 1024 * 1024
    if external_call["begin_sort", Int, Int](cap):
        raise Error("Could not start sort")
    var ready = perf_counter_ns()
    var source = BamReader(path)
    var h = source.header().copy()
    var line = String(unsafe_from_utf8=h.line(0))
    var edited = line.replace("SO:unsorted", "SO:coordinate")
    if edited == line:
        raise Error("Expected fixture header with SO:unsorted")
    h.replace_line(0, edited)
    var v = Validator(h.copy(), True, List[Byte](), List[_Mark](capacity=1_000_000), 0, 0)
    _ = produce_observed(path, 16, cap, v)
    var framed = perf_counter_ns()
    if (len(v.tail) or len(v.rows) != external_call["sort_rows", Int]()
            or v.offset != external_call["sort_bytes", Int]()):
        raise Error("Host and device framing disagree")
    if external_call["device_sort", Int]():
        raise Error("GPU sort failed")
    var sorted_at = perf_counter_ns()
    var header = List[Byte]()
    bam_header(header, h)
    var ptr = header.unsafe_ptr()
    if external_call["assemble", Int, type_of(ptr), Int, Int, Int](
        ptr, len(header), algo, slots
    ):
        raise Error("Device assembly failed")
    var assembled = perf_counter_ns()
    var index = _Sidecar(h, output, .bai)
    var order = external_call["sort_order", Words]()
    index.offset = len(header)
    index.marks.append(_Mark(len(header), -2, 0, 0, False))
    index.marks.reserve(len(v.rows) + 1)
    for i in range(len(v.rows)):
        var j = Int(order[unsafe_offset=i])
        var mark = v.rows[j]
        index.offset += mark.limit
        mark.limit = index.offset
        index.marks.append(mark)
    var sink = FileWriter(output)
    var starts = List[Int]()
    var written = 0
    var marked = perf_counter_ns()
    while True:
        var n = external_call["next_batch", Int]()
        if n < 0:
            raise Error("GPU compression failed")
        if not n:
            break
        var offsets = external_call["batch_offsets", Words]()
        for i in range(n):
            starts.append(written + Int(offsets[unsafe_offset=i]))
        var result = external_call["batch_data", Target]()
        var data = Span(unsafe_ptr=result, length=Int(offsets[unsafe_offset=n]))
        _complete(sink, data, written)
    starts.append(written)
    var eof: Array[Byte, 28] = [
        31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0,
        27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ]
    _complete(sink, Span(eof), written)
    sink.close()
    var closed = perf_counter_ns()
    index.resolve(starts, index.offset)
    index^.finish()
    var end = perf_counter_ns()
    print("setup_ns,read_check_ns,sort_ns,assemble_ns,marks_ns,compress_write_ns,index_ns,check_only_ns")
    print(ready-start, framed-ready, sorted_at-framed, assembled-sorted_at,
          marked-assembled, closed-marked, end-closed, v.ns, sep=",")


def main() raises:
    var a = argv()
    if len(a) != 5:
        raise Error("shuffled.bam output.bam algorithm blocks")
    try:
        run(String(a[1]), String(a[2]), Int(String(a[3])), Int(String(a[4])))
    except e:
        external_call["close_resident", NoneType]()
        raise e^
    external_call["close_resident", NoneType]()
