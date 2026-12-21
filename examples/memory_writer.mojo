from blazeseq import FastqRecord, open_writer

def main() raises:
    var output = List[Byte]()
    with open_writer(output) as writer:
        writer.write(FastqRecord("r1", "ACGT", "IIII"))
    print(len(output))
