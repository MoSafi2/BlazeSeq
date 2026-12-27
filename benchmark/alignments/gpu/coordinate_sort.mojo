"""One in-memory GPU sort run with BlazeSeq's checked BAM and BAI writer."""
from std.ffi import external_call
from std.sys import argv
from std.time import perf_counter_ns
from blazeseq import BamReader, BamView, BamWriter
from blazeseq.bam.decode import _BamBounds
from blazeseq.alignment.fields import _le32
from hybrid import produce, Target


def sort(path: String, output: String, workers: Int) raises:
    var start = perf_counter_ns()
    var cap = 32 * 1024 * 1024
    if external_call["begin_sort", Int, Int](cap):
        raise Error("CUDA initialization failed")
    var ready = perf_counter_ns()
    var source = BamReader(path)
    var h = source.header().copy()
    var line = String(unsafe_from_utf8=h.line(0))
    var edited = line.replace("SO:unsorted", "SO:coordinate")
    if edited == line:
        raise Error("Expected fixture header with SO:unsorted")
    h.replace_line(0, edited)
    _ = produce(path, workers, cap)
    var framed = perf_counter_ns()
    if external_call["finish_sort", Int]():
        raise Error("GPU sort failed")
    var sorted_at = perf_counter_ns()
    var data = Span(
        unsafe_ptr=external_call["sort_data", Target](),
        length=external_call["sort_bytes", Int](),
    )
    var order = Span(
        unsafe_ptr=external_call[
            "sort_order", Pointer[UInt32, MutUntrackedOrigin]
        ](),
        length=external_call["sort_rows", Int](),
    )
    var names, locations = h._dictionary()
    with BamWriter(output, h, workers=workers, level=1, index=True) as writer:
        for i in range(len(order)):
            var p = Int(order[i])
            var n = Int(_le32(data, p))
            var body = data[p + 4 : p + 4 + n]
            var bounds = _BamBounds.scan(body)
            var row = BamView(body, bounds, locations, names)
            writer.write_raw(row)
    var end = perf_counter_ns()
    print("setup_ns,read_frame_ns,sort_download_ns,write_index_ns,sort_only_ns")
    print(
        ready - start,
        framed - ready,
        sorted_at - framed,
        end - sorted_at,
        external_call["sort_time_ns", Int](),
        sep=",",
    )


def main() raises:
    var a = argv()
    if len(a) != 4:
        raise Error("shuffled.bam output.bam workers")
    try:
        sort(String(a[1]), String(a[2]), Int(String(a[3])))
    except e:
        external_call["close_sort", NoneType]()
        raise e^
    external_call["close_sort", NoneType]()
