// Reusable decoded adapter. Only dump formats SAM.
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <cerrno>
#include <climits>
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
    std::vector<int64_t> integers;
    std::vector<float> floats;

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
        integers.clear();
        floats.clear();
        for (auto s = bam_aux_first(r); s; s = bam_aux_next(r, s)) {
            const char *key = bam_aux_tag(s);
            Tag t{uint16_t(key[0] * 256 + key[1]), bam_aux_type(s), 0, 0};
            if (t.type == 'Z' || t.type == 'H') {
                const char *z = bam_aux2Z(s);
                t.value = strings.size();
                t.size = std::strlen(z);
                strings.append(z, t.size);
            } else if (t.type == 'f') {
                t.value = floats.size();
                floats.push_back(bam_aux2f(s));
            } else if (t.type == 'B') {
                t.size = bam_auxB_len(s);
                if (s[1] == 'f') {
                    t.value = floats.size();
                    for (size_t j = 0; j < t.size; ++j)
                        floats.push_back(bam_auxB2f(s, j));
                } else {
                    t.value = integers.size();
                    for (size_t j = 0; j < t.size; ++j)
                        integers.push_back(bam_auxB2i(s, j));
                }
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
    if (mode == "idle") {
        std::cout << "0 0\n";
        return 0;
    }
    if (mode == "bgzf") {
        if (workers != 1) return 2;
        auto file = bgzf_open(argv[1], "r");
        if (!file) return 3;
        uint8_t buffer[65536];
        uint64_t bytes = 0;
        ssize_t n;
        while ((n = bgzf_read(file, buffer, sizeof(buffer))) > 0) bytes += n;
        if (bgzf_close(file) || n < 0) return 4;
        std::cout << "0 " << bytes << '\n';
        return 0;
    }
    const bool full = mode == "full" || mode == "decode";
    const bool dump = mode == "dump", filter = mode == "filter", raw = mode == "raw";
    if (!full && !dump && !filter && !raw && mode != "scan"
        && mode != "pileup" && mode != "header" && mode != "aux") return 2;
    auto fp = sam_open(argv[1], "r");
    if (!fp || (workers > 1 && hts_set_threads(fp, workers) != 0)) return 3;
    auto header = sam_hdr_read(fp);
    if (header && mode == "header") {
        std::cout << "0 " << sam_hdr_nref(header) << '\n';
        sam_hdr_destroy(header);
        return sam_close(fp) ? 5 : 0;
    }
    if (header && mode == "pileup") {
        const bool ok = pileup(fp, header);
        sam_hdr_destroy(header);
        return sam_close(fp) || !ok ? 5 : 0;
    }
    auto r = bam_init1();
    if (!header || !r) return 4;
    uint64_t count = 0, total = 0;
    int rc;
    Decoded d;
    kstring_t line = KS_INITIALIZE;
    if (dump) {
        for (int i = 0; i < sam_hdr_nref(header); ++i)
            std::cout << "@SQ\tSN:" << sam_hdr_tid2name(header, i)
                      << "\tLN:" << sam_hdr_tid2len(header, i) << '\n';
    }
    const bool legacy = mode == "full";
    while ((rc = sam_read1(fp, header, r)) >= 0) {
        ++count;
        if (full) {
            d.read(r);
            total += d.bases.size() + d.qual.size() + d.cigar.size() + d.tags.size();
            if (legacy) total += d.name.size() + d.core.flag + d.core.qual;
        } else if (filter) {
            total += !(r->core.flag & 2308) && r->core.qual >= 30;
        } else if (dump) {
            if (sam_format1(header, r, &line) < 0) return 6;
            std::cout << line.s << '\n';
        } else if (mode == "aux") {
            // Observe errors from native tag traversal without the C++ adapter.
            for (auto s = bam_aux_first(r); s; s = bam_aux_next(r, s)) ++total;
            if (errno != ENOENT) {
                rc = -2;
                break;
            }
        } else if (raw) {
            total += 32 + r->l_data - r->core.l_extranul;
        }
    }
    ks_free(&line);
    bam_destroy1(r);
    sam_hdr_destroy(header);
    if (sam_close(fp) || rc != -1) return 5;
    if (!dump) std::cout << count << ' ' << total << '\n';
}
