from blazeseq import parse_base_modifications


def main() raises:
    _ = parse_base_modifications("C+m,0;", "AC")
