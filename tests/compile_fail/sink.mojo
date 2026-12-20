from blazeseq.io.readers import ByteSink


def skip(mut dst: Some[ByteSink]):
    dst.advance(10)


def main():
    pass
