from blazeseq.io.readers import _FileReader
from blazeseq.io import BgzfDecoder, GzipDecoder, VirtualOffset


def main() raises:
    var r = BgzfDecoder(GzipDecoder[_FileReader]("stream.gz"))
    r.seek(VirtualOffset(0))
