"""Little-endian integers used in BAM and its sidecars."""


@inline(.always)
def put[n: Int](mut data: List[Byte], value: Int):
    comptime for i in range(n):
        data.append(Byte(value >> (8 * i)))


def size32(mut data: List[Byte], n: Int) raises:
    if n < 0 or n > 2147483647:
        raise Error("Alignment length exceeds signed 32-bit range")
    put[4](data, n)
