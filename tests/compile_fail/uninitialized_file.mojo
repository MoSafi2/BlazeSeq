from blazeseq.io import Reader, ByteSink, BufferedReader


@fieldwise_init
struct Source(Reader):
    comptime requires_init = False
    var file: FileHandle

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        dst.read_from(self.file)


def main() raises:
    var r = BufferedReader(Source(open("README.md", "r")))
    print(len(r))
