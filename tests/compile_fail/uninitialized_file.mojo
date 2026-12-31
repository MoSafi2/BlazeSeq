from blazeseq.io import Readable, ByteSink, BufferedReader


@fieldwise_init
struct Source(Readable):
    comptime requires_init = False
    var file: FileHandle

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        dst.read_from(self.file)


def main() raises:
    var r = BufferedReader(Source(open("README.md", "r")))
    print(len(r))
