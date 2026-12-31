from blazeseq.fastq import PairedFastqReader
from blazeseq.io import BytesIO


def main() raises:
    var reader = PairedFastqReader(BytesIO(""), BytesIO(""))
    for pair in reader:
        print(pair)
