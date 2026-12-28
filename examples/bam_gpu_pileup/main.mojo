"""Run from the repository root with mojo run -I ."""
from std.sys import argv
from std.sys.info import num_logical_cores
from max.gpu.host import DeviceContext
from blazeseq import BamReader
from examples.bam_gpu_pileup.aggregate import Region, cpu, gpu, finish


def main() raises:
    var args = argv()
    if len(args) < 5:
        raise Error(
            "Expected input.bam reference start end [--pileup] [--baseq N]"
            " [--workers N] [--mapq N] [--gpu-framing] [--cpu|--check]"
        )
    var path = String(args[1])
    var name = String(args[2])
    var first = Int(String(args[3])) - 1
    var end = Int(String(args[4]))
    var workers = min(64, max(1, num_logical_cores()))
    var mapq = 0
    var baseq = 0
    var full = False
    var framing = False
    var mode = String("gpu")
    var i = 5
    while i < len(args):
        var option = String(args[i])
        if option == "--workers" and i + 1 < len(args):
            i += 1
            workers = Int(String(args[i]))
        elif option == "--gpu-framing":
            framing = True
        elif option == "--pileup":
            full = True
        elif option == "--baseq" and i + 1 < len(args):
            i += 1
            baseq = Int(String(args[i]))
        elif option == "--mapq" and i + 1 < len(args):
            i += 1
            mapq = Int(String(args[i]))
        elif option == "--cpu" or option == "--check":
            mode = option
        else:
            raise Error("Invalid option ", option)
        i += 1
    var reader = BamReader(path)
    guard case .some(tid) = reader.header().reference_id(name) else:
        raise Error("Unknown reference")
    if (
        first < 0
        or end <= first
        or end > reader.header().reference(tid).value().length
    ):
        raise Error("Expected a 1-based inclusive region within the reference")
    if workers < 1 or workers > 64 or mapq < 0 or mapq > 255:
        raise Error("Invalid worker count or MAPQ")
    if baseq < 0 or baseq > 93 or (baseq and not full):
        raise Error("Use --baseq 0..93 with --pileup")
    if framing and mode == "--cpu":
        raise Error("--gpu-framing requires a GPU run")
    var r = Region(tid, first, end - first, mapq, baseq)
    if full:
        run[True](path, name, r, workers, mode, framing)
    else:
        run[False](path, name, r, workers, mode, framing)


def run[
    full: Bool
](
    path: String,
    name: String,
    r: Region,
    workers: Int,
    mode: String,
    framing: Bool,
) raises:
    var counts: List[Int64]
    if mode == "--cpu":
        counts = cpu[full](path, r, workers)
    else:
        with DeviceContext() as ctx:
            comptime if full:
                counts = gpu[True, 32](ctx, path, r, workers, framing)
            else:
                counts = gpu[False, 1](ctx, path, r, workers, framing)
        if mode == "--check" and counts != cpu[full](path, r, 1):
            raise Error("GPU and CPU differ")
    finish[full](counts, r)
    for j in range(r.size):
        comptime if full:
            var n = r.size
            var depth = Int64(0)
            for k in range(5):
                depth += counts[k * n + j]
            var reverse = counts[6 * n + j]
            print(
                name,
                r.first + j + 1,
                depth,
                counts[j],
                counts[n + j],
                counts[2 * n + j],
                counts[3 * n + j],
                counts[4 * n + j],
                counts[5 * n + j],
                depth - reverse,
                reverse,
                counts[7 * n + j],
                sep="\t",
            )
        else:
            print(name, r.first + j + 1, counts[j], sep="\t")
