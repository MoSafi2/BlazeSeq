from std.sys import argv
from blazeseq import PairedFastqReader


def main() raises:
    var args = argv()
    with PairedFastqReader(String(args[1]), String(args[2])) as pairs:
        for left, right in pairs:
            print(left.id(), right.id())
