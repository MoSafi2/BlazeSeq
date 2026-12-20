from blazeseq import open_writer


def main() raises:
    var data = List[Byte]()
    var scope = open_writer(data)
    scope.write("outside")
