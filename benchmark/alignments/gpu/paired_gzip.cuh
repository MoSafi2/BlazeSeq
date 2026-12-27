#pragma once
#include <unordered_map>
#include <zlib.h>

// Parabricks comparison only. One primary per mate per QNAME. The GPU
// supplies a one-byte category instead of '@' in each internal record.
struct PairWriter {
    std::unordered_map<std::string,std::string> pending;
    gzFile files[5] = {};
    long bytes = 0;

    void open(const std::string& prefix) {
        const char* suffixes[] = {"_single.fq.gz", "_1.fastq.gz", "_2.fastq.gz",
                                  "_o1.fq.gz", "_o2.fq.gz"};
        for (int i = 0; i < 5; ++i) {
            files[i] = gzopen((prefix + suffixes[i]).c_str(), "wb1");
            require(files[i], "Cannot open gzip output");
        }
    }

    void emit(int category, const char* record, size_t size, size_t name) {
        auto f = files[category];
        require(gzputc(f, '@') >= 0 && gzwrite(f, record+1, name) == int(name),
                "Cannot write name");
        int mate = record[0];
        if (mate) require(gzputs(f, mate == 1 ? "/1" : "/2") == 2, "Cannot write suffix");
        int rest = size - 1 - name;
        require(gzwrite(f, record+1+name, rest) == rest, "Cannot write sequence");
        bytes += size + (mate ? 2 : 0);
    }

    void write(const ByteT* data, size_t n) {
        const char* p = reinterpret_cast<const char*>(data);
        const char* end = p + n;
        while (p < end) {
            const char* next = p;
            size_t name = 0;
            for (int i = 0; i < 4; ++i) {
                auto nl = static_cast<const char*>(memchr(next, '\n', end-next));
                require(nl, "Incomplete GPU FASTQ record");
                if (!i) name = nl - p - 1;
                next = nl + 1;
            }
            int mate = p[0];
            if (!mate) emit(0, p, next-p, name);
            else {
                std::string key(p+1, name);
                auto it = pending.find(key);
                if (it == pending.end()) pending.emplace(std::move(key), std::string(p, next));
                else {
                    auto& other = it->second;
                    require(other[0] != mate, "Duplicate primary mate");
                    emit(mate, p, next-p, name);
                    emit(other[0], other.data(), other.size(), name);
                    pending.erase(it);
                }
            }
            p = next;
        }
    }

    void finish() {
        for (auto& pair : pending)
            emit(2 + pair.second[0], pair.second.data(), pair.second.size(), pair.first.size());
        for (auto& f : files) {
            int rc = gzclose(f);
            f = nullptr;
            require(rc == Z_OK, "Cannot close FASTQ");
        }
    }
    ~PairWriter() { for (auto f : files) if (f) gzclose(f); }
};
