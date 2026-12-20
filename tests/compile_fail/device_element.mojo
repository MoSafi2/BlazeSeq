from blazeseq import Seq, Encoding
from max.gpu.host import DeviceBuffer


def bytes(buf: DeviceBuffer[.uint8]):
    print(len(buf))


def invalid(batch: Seq[Encoding.dna2]):
    bytes(batch.sequence_buffer)


def main():
    pass
