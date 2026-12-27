#include <htslib/sam.h>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>

// Raw single-source pileup. Do not apply mpileup filters or a depth cap.
static bool pileup(samFile *file, sam_hdr_t *header) {
    struct Source { samFile *file; sam_hdr_t *header; } src{file, header};
    auto next = [](void *ptr, bam1_t *b) {
        auto s = static_cast<Source *>(ptr);
        return sam_read1(s->file, s->header, b);
    };
    auto iter = bam_plp_init(next, &src);
    if (!iter) return false;
    bam_plp_set_maxcnt(iter, INT_MAX);
    int tid, n = 0;
    hts_pos_t pos;
    while (auto column = bam_plp64_auto(iter, &tid, &pos, &n)) {
        for (int i = 0; i < n; ++i) {
            const auto &e = column[i];
            auto b = e.b;
            const int q = e.is_del ? -1 : e.qpos;
            int base = 0, qual = 255;
            if (q >= 0 && q < b->core.l_qseq) {
                base = seq_nt16_str[bam_seqi(bam_get_seq(b), q)];
                qual = bam_get_qual(b)[q];
            }
            std::cout << tid << ' ' << pos << ' ' << bam_get_qname(b) << ' '
                      << q << ' ' << base << ' ' << qual << ' ' << e.is_refskip
                      << ' ' << e.indel << ' ' << e.is_head << ' ' << e.is_tail << '\n';
        }
    }
    bam_plp_destroy(iter);
    return n >= 0 && std::cout.good();
}

int main(int argc, char **argv) {
    if (argc == 2 && std::strcmp(argv[1], "--version") == 0) {
        std::cout << hts_version() << '\n';
        return 0;
    }
    if (argc != 4) return 2;
    const int workers = std::atoi(argv[2]);
    const std::string mode(argv[3]);
    const bool dump = mode == "dump";
    if (!dump && mode != "scan" && mode != "pileup" && mode != "aux") return 2;
    auto fp = sam_open(argv[1], "r");
    if (!fp || (workers > 1 && hts_set_threads(fp, workers) != 0)) return 3;
    auto header = sam_hdr_read(fp);
    if (header && mode == "pileup") {
        const bool ok = pileup(fp, header);
        sam_hdr_destroy(header);
        return sam_close(fp) || !ok ? 5 : 0;
    }
    auto r = bam_init1();
    if (!header || !r) return 4;
    uint64_t count = 0, total = 0;
    int rc;
    kstring_t line = KS_INITIALIZE;
    if (dump) {
        for (int i = 0; i < sam_hdr_nref(header); ++i)
            std::cout << "@SQ\tSN:" << sam_hdr_tid2name(header, i)
                      << "\tLN:" << sam_hdr_tid2len(header, i) << '\n';
    }
    while ((rc = sam_read1(fp, header, r)) >= 0) {
        ++count;
        if (dump) {
            if (sam_format1(header, r, &line) < 0) return 6;
            std::cout << line.s << '\n';
        } else if (mode == "aux") {
            // Observe errors from native tag traversal without the C++ adapter.
            for (auto s = bam_aux_first(r); s; s = bam_aux_next(r, s)) ++total;
            if (errno != ENOENT) {
                rc = -2;
                break;
            }
        }
    }
    ks_free(&line);
    bam_destroy1(r);
    sam_hdr_destroy(header);
    if (sam_close(fp) || rc != -1) return 5;
    if (!dump) std::cout << count << ' ' << total << '\n';
}
