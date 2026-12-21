from blazeseq.io import BgzfReader, GzipReader, FileReader, VirtualOffset


def main() raises:
    var r = BgzfReader(GzipReader[FileReader]("stream.gz"))
    r.seek(VirtualOffset(0))
