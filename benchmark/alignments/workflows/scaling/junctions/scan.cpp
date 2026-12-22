#include <htslib/sam.h>
#include <array>
#include <cstdlib>
#include <iostream>
#include <unordered_map>

extern "C" void stamp();
using Key = std::array<int64_t, 3>;
struct Hash {
    size_t operator()(const Key &k) const {
        return (k[0] * 1000003ULL + k[1]) * 1000003ULL + k[2];
    }
};

template<int stage>
void scan(samFile *fp, sam_hdr_t *hdr) {
    auto r = bam_init1();
    if (!r) std::abort();
    std::unordered_map<Key, int64_t, Hash> introns;
    int64_t rows=0, ids=0, starts=0, ops=0, ends=0, skips=0, refs=0, left=0, right=0;
    int rc;
    stamp();
    while ((rc = sam_read1(fp, hdr, r)) >= 0) {
        const auto &a = r->core;
        if (a.flag & 0x904) continue;
        if constexpr (stage < 5) ++rows;
        if constexpr (stage >= 1) {
            auto pos = a.pos;
            if constexpr (stage < 5) {
                ids += a.tid;
                starts += pos;
            }
            if constexpr (stage >= 2) {
                const auto cigar = bam_get_cigar(r);
                for (uint32_t j = 0; j < a.n_cigar; ++j) {
                    auto k = bam_cigar_op(cigar[j]), n = bam_cigar_oplen(cigar[j]);
                    if constexpr (stage < 5) ++ops;
                    if constexpr (stage >= 3) {
                        if (k == BAM_CREF_SKIP) {
                            if constexpr (stage < 5) {
                                ++skips;
                                refs += a.tid;
                                left += pos;
                                right += pos + n;
                            }
                            if constexpr (stage >= 4) ++introns[{a.tid, pos, pos+n}];
                        }
                    }
                    if (bam_cigar_type(k) & 2) pos += n;
                }
                if constexpr (stage < 5) ends += pos;
            }
        }
    }
    stamp();
    if (rc != -1) std::abort();
    std::cout << rows << ' ' << ids << ' ' << starts << ' ' << ops << ' ' << ends
              << ' ' << skips << ' ' << refs << ' ' << left << ' ' << right << '\n';
    for (auto &[key,n] : introns)
        std::cout << key[0] << ' ' << key[1] << ' ' << key[2] << ' ' << n << '\n';
    std::cout.flush();
    stamp();
    bam_destroy1(r);
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ios::sync_with_stdio(false);
    auto fp = sam_open(argv[1], "r");
    if (!fp || hts_set_threads(fp, std::atoi(argv[3]))) return 3;
    auto hdr = sam_hdr_read(fp);
    if (!hdr) return 4;
    const auto stage = std::atoi(argv[2]);
    void (*scans[])(samFile *, sam_hdr_t *) = {scan<0>,scan<1>,scan<2>,scan<3>,scan<4>,scan<5>};
    if (stage < 0 || stage > 5) return 5;
    scans[stage](fp, hdr);
    sam_hdr_destroy(hdr);
    return sam_close(fp);
}
