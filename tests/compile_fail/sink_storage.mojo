from blazeseq.io import ByteSink


def raw(mut dst: Some[ByteSink]):
    _ = dst._dst.unsafe_ptr()


def main():
    pass
