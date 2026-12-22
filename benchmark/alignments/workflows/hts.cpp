// Consume the encoded bam1_t fields through stock HTSlib.
#include <htslib/sam.h>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>

using Key = std::array<int64_t, 3>;
struct Hash {
    size_t operator()(const Key &k) const {
        return (k[0] * 1000003ULL + k[1]) * 1000003ULL + k[2];
    }
};

enum Task { flags, mapq, fragments, junctions, hp1, yield };
struct Summary {
    std::array<int64_t, 2002> c{};
    std::array<int64_t, 4> bases{};
    std::unordered_map<Key, int64_t, Hash> introns;

    void add(const bam1_t *r, Task mode) {
        const auto &a = r->core;
        const int f = a.flag, q = a.qual;
        if (mode == flags) {
            auto b = c.data() + ((f & BAM_FQCFAIL) ? 16 : 0);
            ++b[0];
            b[4] += bool(f & BAM_FDUP);
            b[6] += !(f & BAM_FUNMAP);
            if (f & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) {
                ++b[(f & BAM_FSECONDARY) ? 2 : 3];
                return;
            }
            ++b[1];
            b[5] += bool(f & BAM_FDUP);
            b[7] += !(f & BAM_FUNMAP);
            if (f & BAM_FPAIRED) {
                ++b[8];
                b[9] += bool(f & BAM_FREAD1);
                b[10] += bool(f & BAM_FREAD2);
                b[11] += (f & 6) == 2;
                b[13] += (f & 12) == 8;
                if (!(f & 12)) {
                    ++b[12];
                    if (a.tid != a.mtid) {
                        ++b[14];
                        b[15] += q >= 5;
                    }
                }
            }
        } else if (mode == mapq) {
            if (!(f & 0x900))
                ++c[(f & BAM_FUNMAP) ? 256 : q];
        } else if (mode == fragments) {
            if ((f & 0xf4f) == 0x43 && q >= 30 && q != 255 && a.isize)
                ++c[std::min<int64_t>(std::abs(a.isize), 2001)];
        } else if (mode == junctions) {
            if (f & 0x904)
                return;
            auto p = a.pos;
            const auto ops = bam_get_cigar(r);
            for (uint32_t j = 0; j < a.n_cigar; ++j) {
                auto k = bam_cigar_op(ops[j]), n = bam_cigar_oplen(ops[j]);
                if (k == BAM_CREF_SKIP)
                    ++introns[{a.tid, p, p + n}];
                if (bam_cigar_type(k) & 2)
                    p += n;
            }
        } else {
            if (mode == yield && ((f & 0xf04) || q < 20 || q == 255))
                return;
            auto tag = bam_aux_get(r, "HP");
            auto hp = tag ? bam_aux2i(tag) : 0;
            if (mode == hp1)
                c[0] += hp == 1;
            else {
                auto k = hp >= 0 && hp <= 2 ? hp : 3;
                ++c[k];
                bases[k] += a.l_qseq;
            }
        }
    }

    void emit(Task mode) const {
        if (mode == flags) {
            for (int i = 0; i < 16; ++i)
                std::cout << i << ' ' << c[i] << ' ' << c[16 + i] << '\n';
        } else if (mode == mapq || mode == fragments) {
            for (size_t i = 0; i < c.size(); ++i)
                if (c[i])
                    std::cout << i << ' ' << c[i] << '\n';
        } else if (mode == junctions) {
            for (auto &[key, n] : introns)
                std::cout << key[0] << ' ' << key[1] << ' ' << key[2] << ' '
                          << n << '\n';
        } else if (mode == hp1)
            std::cout << c[0] << '\n';
        else
            for (int i = 0; i < 4; ++i)
                std::cout << i << ' ' << c[i] << ' ' << bases[i] << '\n';
    }
};

int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    std::ios::sync_with_stdio(false);
    const std::array<std::string, 6> names = {"flags",     "mapq", "fragments",
                                              "junctions", "hp1",  "yield"};
    auto it = std::find(names.begin(), names.end(), argv[2]);
    if (it == names.end())
        return 2;
    auto mode = static_cast<Task>(it - names.begin());
    int workers = std::stoi(argv[3]);
    auto fp = sam_open(argv[1], "r");
    if (!fp || (workers > 1 && hts_set_threads(fp, workers)))
        return 3;
    auto hdr = sam_hdr_read(fp);
    auto r = bam_init1();
    if (!hdr || !r)
        return 4;
    int rc;
    Summary result;
    while ((rc = sam_read1(fp, hdr, r)) >= 0)
        result.add(r, mode);
    bam_destroy1(r);
    sam_hdr_destroy(hdr);
    if (sam_close(fp) || rc != -1)
        return 5;
    result.emit(mode);
    return std::cout ? 0 : 6;
}
