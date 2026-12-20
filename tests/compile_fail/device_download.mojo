from blazeseq import Seq, Encoding
from max.gpu.host import DeviceContext


def download(batch: Seq[Encoding.dna2], ctx: DeviceContext) raises:
    _ = batch.copy_to_host(ctx)


def main():
    pass
