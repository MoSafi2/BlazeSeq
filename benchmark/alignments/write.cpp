// Time the same file-to-file and preloaded-record workloads with HTSlib.
#include <htslib/sam.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 5) return 1;
    using clock = std::chrono::steady_clock;
    const bool preload = std::string(argv[3]) == "preload";
    const int workers = std::atoi(argv[4]);
    const bool bam = std::string(argv[2]).find(".bam") != std::string::npos;
    auto start = clock::now();
    auto *src = sam_open(argv[1], "r");
    if (!src) return 1;
    auto *header = sam_hdr_read(src);
    auto *row = bam_init1();
    if (!header || !row) return 1;
    std::vector<bam1_t *> rows;
    int rc = 0;
    if (preload) {
        while ((rc = sam_read1(src, header, row)) >= 0) rows.push_back(bam_dup1(row));
        if (rc != -1) return 1;
        start = clock::now();
    }
    auto *dst = sam_open(argv[2], bam ? "wb6" : "w");
    if (!dst || (workers > 1 && hts_set_threads(dst, workers) < 0)) return 1;
    if (sam_hdr_write(dst, header) < 0) return 1;
    size_t count = 0;
    if (preload) {
        for (auto *r : rows) if (!r || sam_write1(dst, header, r) < 0) return 1;
        count = rows.size();
    } else {
        while ((rc = sam_read1(src, header, row)) >= 0) {
            if (sam_write1(dst, header, row) < 0) return 1;
            ++count;
        }
        if (rc != -1) return 1;
    }
    if (sam_close(dst) < 0) return 1;
    auto ns = std::chrono::duration_cast<std::chrono::nanoseconds>(clock::now()-start);
    std::printf("%zu %lld\n", count, (long long)ns.count());
    for (auto *r : rows) bam_destroy1(r);
    bam_destroy1(row);
    sam_hdr_destroy(header);
    return sam_close(src) != 0;
}
