/* Compare decoded bytes with the same HTSlib builds used by samtools. */
#include <htslib/bgzf.h>
#include <inttypes.h>
#include <stdio.h>

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    BGZF *in = bgzf_open(argv[1], "r");
    if (!in) return 3;
    unsigned char data[65536];
    uint64_t bytes = 0;
    ssize_t got;
    while ((got = bgzf_read(in, data, sizeof(data))) > 0) {
        bytes += (uint64_t)got;
    }
    if (bgzf_close(in) || got < 0) return 4;
    printf("%" PRIu64 "\n", bytes);
    return 0;
}
