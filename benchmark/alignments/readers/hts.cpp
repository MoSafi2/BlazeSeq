// Reusable decoded adapter for the two pinned BAMs. No SAM formatting.
#include <htslib/sam.h>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Tag {
    uint16_t key;
    char type;
    int64_t value;
    size_t size;
};

struct Op {
    char code;
    uint32_t length;
};

struct Decoded {
    bam1_core_t core;
    std::string name, bases, strings;
    std::vector<uint8_t> qual;
    std::vector<Op> cigar;
    std::vector<Tag> tags;

    [[gnu::noinline]] void read(const bam1_t *r) {
        core = r->core;
        name.assign(bam_get_qname(r));
        bases.resize(core.l_qseq);
        const auto seq = bam_get_seq(r);
        for (int i = 0; i < core.l_qseq; ++i)
            bases[i] = seq_nt16_str[bam_seqi(seq, i)];
        const auto q = bam_get_qual(r);
        qual.assign(q, q + (core.l_qseq && q[0] != 255 ? core.l_qseq : 0));
        const auto ops = bam_get_cigar(r);
        cigar.clear();
        for (uint32_t i = 0; i < core.n_cigar; ++i)
            cigar.push_back({bam_cigar_opchr(ops[i]), bam_cigar_oplen(ops[i])});
        tags.clear();
        strings.clear();
        for (auto s = bam_aux_first(r); s; s = bam_aux_next(r, s)) {
            const char *key = bam_aux_tag(s);
            Tag t{uint16_t(key[0] * 256 + key[1]), bam_aux_type(s), 0, 0};
            if (t.type == 'Z') {
                const char *z = bam_aux2Z(s);
                t.value = strings.size();
                t.size = std::strlen(z);
                strings.append(z, t.size);
            } else if (t.type == 'A') {
                t.value = bam_aux2A(s);
            } else if (std::strchr("cCsSiI", t.type)) {
                t.value = bam_aux2i(s);
            } else {
                throw std::runtime_error("unexpected tag type");
            }
            tags.push_back(t);
        }
        if (errno != ENOENT) throw std::runtime_error("invalid tags");
    }
};

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    const int workers = std::atoi(argv[2]);
    const bool full = std::strcmp(argv[3], "full") == 0;
    if (!full && std::strcmp(argv[3], "raw") != 0) return 2;
    auto fp = sam_open(argv[1], "rb");
    if (!fp || (workers > 1 && hts_set_threads(fp, workers) != 0)) return 3;
    auto header = sam_hdr_read(fp);
    auto r = bam_init1();
    if (!header || !r) return 4;
    uint64_t count = 0, total = 0;
    int rc;
    Decoded d;
    while ((rc = sam_read1(fp, header, r)) >= 0) {
        ++count;
        if (full) {
            d.read(r);
            total += d.name.size() + d.bases.size() + d.qual.size() +
                     d.cigar.size() + d.tags.size() + d.core.flag + d.core.qual;
        } else {
            total += 32 + r->l_data - r->core.l_extranul;
        }
    }
    bam_destroy1(r);
    sam_hdr_destroy(header);
    if (sam_close(fp) || rc != -1) return 5;
    std::cout << count << ' ' << total << '\n';
}
