from blazeseq import Both, Encoding
from max.gpu.host import DeviceContext


def download(batch: Both[Encoding.raw], ctx: DeviceContext) raises:
    _ = batch.to_records(ctx)


def main():
    pass
