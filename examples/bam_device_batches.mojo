"""Stream native BAM batches to the GPU and inspect the first row of each."""

from std.sys import argv

from max.gpu.host import DeviceContext

from blazeseq import BamReader


def main() raises:
    var args = argv()
    if len(args) != 2:
        raise Error("Expected one BAM path")
    with DeviceContext() as ctx:
        var batches = BamReader(String(args[1])).device_batches(ctx)
        while case .some(batch) = batches.next_batch():
            var host = batch.copy_to_host(ctx)
            var rows = host.view()
            var first = rows.row(0, batches.header())
            print(len(rows), "records, first read", first.qname())
