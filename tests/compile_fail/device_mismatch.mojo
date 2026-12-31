from blazeseq import FastqReader, BytesIO, Seq, Encoding
from max.gpu.host import DeviceContext


def mismatch(mut dst: Seq[Encoding.raw], ctx: DeviceContext) raises:
    var reader = FastqReader(BytesIO(""))
    var batches = reader.device_batches[Seq[Encoding.dna2]](ctx)
    _ = batches.read_into(dst)


def main():
    pass
