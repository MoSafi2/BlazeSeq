from blazeseq.alignment import SAM
from blazeseq import AlignmentRecord


def main():
    var row = AlignmentRecord[SAM]()
    row.replace(row)
