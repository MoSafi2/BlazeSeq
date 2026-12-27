"""Single-process hybrid conversion including setup for CLI comparisons."""
from std.ffi import external_call
from std.sys import argv
from hybrid import produce


def main() raises:
    var args = argv()
    if len(args) != 4:
        raise Error("input.bam temporary_output_prefix workers")
    var workers = Int(String(args[3]))
    if workers < 1 or workers > 64:
        raise Error("Expected 1..64 workers")
    var path = String(args[2])
    var dest = path.as_bytes()
    var cap = 32 * 1024 * 1024
    if external_call["allocate_fastq", Int, Int](cap):
        raise Error("Allocation failed")
    try:
        if external_call[
            "open_fastq", Int, type_of(dest.unsafe_ptr()), Int, Int
        ](dest.unsafe_ptr(), len(dest), 1):
            raise Error("Cannot open FASTQ")
        _ = produce(String(args[1]), workers, cap)
        if external_call["close_fastq", Int]() < 0:
            raise Error("Closing FASTQ failed")
    except e:
        _ = external_call["close_fastq", Int]()
        external_call["release_windows", NoneType]()
        raise e^
    external_call["release_windows", NoneType]()
