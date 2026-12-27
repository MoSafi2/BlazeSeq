#pragma once
// Trusted-input BGZF experiment. Never submit unverified DEFLATE to nvCOMP.
#include <cuda_runtime.h>
#include <nvcomp/deflate.h>
#include <libdeflate.h>
#include <zlib.h>

#include "cuda_buffers.cuh"

constexpr size_t BLOCK = 65536;
constexpr int THREADS = 512;
constexpr int STRIPE = BLOCK / THREADS;
const auto opts = nvcompBatchedDeflateDecompressDefaultOpts;

void check(nvcompStatus_t s) {
    if (s != nvcompSuccess) throw std::runtime_error("nvCOMP error " + std::to_string(s));
}
struct Member {
    const ByteT* data;
    U compressed, size, crc;
};

// Restrict the experiment to canonical 18-byte BGZF headers. Empty members
// are verified during preflight and produce no bytes in the timed passes.
Member next(const std::vector<ByteT>& file, size_t& pos) {
    const ByteT* p = file.data() + pos;
    require(file.size() - pos >= 28 && le(p, 4) == 0x04088b1f &&
            le(p + 10, 2) == 6 && le(p + 12, 4) == 0x00024342, "Invalid BGZF header");
    U bytes = le(p + 16, 2) + 1;
    require(bytes >= 28 && bytes <= file.size() - pos, "Invalid BSIZE");
    U size = le(p + bytes - 4, 4);
    require(size <= BLOCK, "Invalid ISIZE");
    pos += bytes;
    return {p + 18, bytes - 26, size, le(p + bytes - 8, 4)};
}

std::vector<ByteT> preflight(const std::vector<ByteT>& file) {
    std::unique_ptr<libdeflate_decompressor, decltype(&libdeflate_free_decompressor)>
        decoder(libdeflate_alloc_decompressor(), libdeflate_free_decompressor);
    require(bool(decoder), "Cannot allocate CPU decoder");
    std::vector<ByteT> reference;
    ByteT block[BLOCK];
    for (size_t pos = 0; pos < file.size();) {
        auto m = next(file, pos);
        size_t used, got;
        require(libdeflate_deflate_decompress_ex(decoder.get(), m.data, m.compressed,
                block, BLOCK, &used, &got) == LIBDEFLATE_SUCCESS &&
                used == m.compressed && got == m.size &&
                libdeflate_crc32(0, block, got) == m.crc, "Bad DEFLATE, length or CRC");
        reference.insert(reference.end(), block, block + got);
    }
    require(!reference.empty(), "No decoded bytes");
    return reference;
}

struct Meta {
    U input, compressed, output, size, crc;
};

__global__ void setup(const Meta* m, const ByteT* src, ByteT* dst,
                      const void** inputs, void** outputs, size_t* sizes, size_t* caps, int n) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    inputs[i] = src + m[i].input;
    outputs[i] = dst + i * BLOCK;
    sizes[i] = m[i].compressed;
    caps[i] = BLOCK;
}

__constant__ U shifts[THREADS];
__device__ U table[256];

// Multiply a reflected CRC by x^(8 * suffix_bytes) modulo the CRC polynomial.
__device__ U shifted(U crc, U factor) {
    U result = 0;
    #pragma unroll
    for (int i = 0; i < 32; ++i) {
        if (factor & (0x80000000u >> i)) result ^= crc;
        crc = (crc >> 1) ^ ((0u - (crc & 1)) & 0xedb88320u);
    }
    return result;
}

// Stripes are counted from the end, so the suffix length is always a
// multiple of STRIPE, even for the short first stripe. XOR the shifted CRCs.
__global__ void finish(const Meta* meta, const ByteT* blocks, ByteT* packed,
                       const size_t* actual, const nvcompStatus_t* status, U* error) {
    int i = blockIdx.x, t = threadIdx.x;
    Meta m = meta[i];
    if (status[i] != nvcompSuccess || actual[i] != m.size) {
        if (!t) atomicOr(error, 1u);
        return;
    }
    const ByteT* src = blocks + i * BLOCK;
    for (int j = t; j < m.size; j += THREADS) packed[m.output + j] = src[j];
    int end = int(m.size) - t * STRIPE;
    U crc = ~0u;
    for (int j = max(0, end - STRIPE); j < end; j++)
        crc = table[(crc ^ src[j]) & 255] ^ (crc >> 8);
    crc = shifted(~crc, shifts[t]);
    __shared__ U partial[THREADS];
    partial[t] = crc;
    for (int step = THREADS / 2; step; step /= 2) {
        __syncthreads();
        if (t < step) partial[t] ^= partial[t + step];
    }
    if (!t && partial[0] != m.crc) atomicOr(error, 2u);
}

size_t workspace(int n, cudaStream_t s) {
    size_t bytes;
    check(nvcompBatchedDeflateDecompressGetTempSize(n, BLOCK, opts, &bytes, n * BLOCK, s));
    return bytes;
}

// File-mode rereads must match the preflight snapshot before reaching nvCOMP.
// Read ahead in 4 MiB increments, retaining a contiguous span across boundaries.
struct Source {
    const std::vector<ByteT>& snapshot;
    std::vector<ByteT>& cache;
    std::ifstream input;
    size_t loaded = 0;
    Source(const std::vector<ByteT>& original, std::vector<ByteT>& scratch, const char* path)
        : snapshot(original), cache(scratch) {
        if (path) {
            input.open(path, std::ios::binary);
            require(bool(input), "Cannot reopen file");
        }
    }
    Member read(size_t& pos) {
        if (!input.is_open()) return next(snapshot, pos);
        if (loaded - pos < BLOCK && loaded < snapshot.size()) {
            size_t n = std::min<size_t>(4 << 20, snapshot.size() - loaded);
            require(bool(input.read(reinterpret_cast<char*>(cache.data() + loaded), n))
                && !memcmp(cache.data() + loaded, snapshot.data() + loaded, n), "File changed");
            loaded += n;
        }
        return next(cache, pos);
    }
};

// The next header depends on BSIZE. Follow the exact chain instead of
// searching compressed payloads for possible gzip signatures.
struct Summary {
    U count, consumed, decoded, invalid;
};

__global__ void parse_bgzf(const ByteT* src, U available, U limit, Meta* meta,
                           U* offsets, Summary* summary) {
    U n = 0, pos = 0, bytes = 0, aligned = 0;
    while (n < limit && available - pos >= 18) {
        const auto* p = src + pos;
        U length = le(p + 16, 2) + 1;
        if (le(p, 4) != 0x04088b1f || le(p + 10, 2) != 6 ||
            le(p + 12, 4) != 0x00024342 || length < 28) {
            *summary = {0, 0, 0, 1};
            return;
        }
        if (length > available - pos) break;
        U size = le(p + length - 4, 4);
        if (size > BLOCK) {
            *summary = {0, 0, 0, 1};
            return;
        }
        if (size) {
            offsets[n] = pos + 18;
            meta[n++] = {aligned, length - 26, bytes, size, le(p + length - 8, 4)};
            aligned += (length - 26 + 15) & ~15u;
            bytes += size;
        }
        pos += length;
    }
    *summary = {n, pos, bytes, 0};
}

// nvCOMP requires aligned input. Payloads in an intact BGZF file are
// arbitrarily aligned. Gather into aligned scratch entirely on the GPU.
__global__ void gather(const ByteT* raw, const U* offsets, const Meta* meta,
                       ByteT* aligned, const void** inputs, size_t* sizes,
                       ByteT* blocks, void** outputs, size_t* caps) {
    U i = blockIdx.x;
    Meta m = meta[i];
    for (U j = threadIdx.x; j < m.compressed; j += blockDim.x)
        aligned[m.input + j] = raw[offsets[i] + j];
    if (!threadIdx.x) {
        inputs[i] = aligned + m.input;
        sizes[i] = m.compressed;
        outputs[i] = blocks + i * BLOCK;
        caps[i] = BLOCK;
    }
}

// Two raw buffers keep a split member on device. After each header walk
// the host needs just four counters to submit a variable-size nvCOMP batch.
struct Direct {
    Buffer<ByteT> a, b;
    ByteT *prev, *current;
    U start = 0, remaining = 0;
    Buffer<Summary> summary{1};
    Buffer<Summary, true> reply{1};
    explicit Direct(U max_bytes) : a(max_bytes), b(max_bytes), prev(a.p), current(b.p) {}
};

struct Slot {
    Stream stream;
    int capacity;
    size_t temp_size;
    Buffer<ByteT, true> host, back;
    Buffer<Meta, true> index;
    Buffer<U, true> result{1};
    Buffer<U> error{1};
    Buffer<ByteT> input, blocks, packed, temp;
    Buffer<Meta> meta;
    Buffer<U> offsets;
    Buffer<const void*> inputs;
    Buffer<void*> outputs;
    Buffer<size_t> compressed, caps, actual;
    Buffer<nvcompStatus_t> status;
    cudaEvent_t events[7];
    ByteT* contiguous = nullptr;  // Optional whole-file device output for BAM parsing.
    size_t offset = 0, bytes = 0;
    double host_ms = 0;

    explicit Slot(int n) : capacity(n), temp_size(workspace(n, stream.s)),
        host(n * BLOCK), back(n * BLOCK), index(n), input(n * BLOCK), blocks(n * BLOCK),
        packed(n * BLOCK), temp(temp_size), meta(n), offsets(n), inputs(n), outputs(n),
        compressed(n), caps(n), actual(n), status(n) {
        for (auto& e : events) check(cudaEventCreate(&e));
    }
    ~Slot() {
        cudaStreamSynchronize(stream.s);
        for (auto e : events) cudaEventDestroy(e);
    }

    void retire(const std::vector<ByteT>& reference, bool verify, double* times) {
        if (!bytes) return;
        check(cudaStreamSynchronize(stream.s));
        require(!*result.p, "Device status, size or CRC mismatch");
        if (verify) require(!memcmp(back.p, reference.data() + offset, bytes), "Byte mismatch");
        for (int i = 0; i < 4; i++) {
            float ms;
            check(cudaEventElapsedTime(&ms, events[i], events[i+1]));
            times[i] += ms;
        }
        float upload, parse;
        check(cudaEventElapsedTime(&upload, events[0], events[5]));
        check(cudaEventElapsedTime(&parse, events[5], events[6]));
        times[4] += upload;
        times[5] += parse;
        bytes = 0;
    }

    int send_direct(Source& file, size_t& pos, size_t first, bool download,
                    Direct& d, U chunk) {
        auto s = stream.s;
        auto start = Clock::now();
        offset = first;
        U take = std::min<size_t>(chunk - d.remaining, file.snapshot.size() - pos);
        if (file.input.is_open()) {
            require(bool(file.input.read(reinterpret_cast<char*>(host.p), take))
                    && !memcmp(host.p, file.snapshot.data() + pos, take), "File changed");
        } else {
            memcpy(host.p, file.snapshot.data() + pos, take);
        }
        host_ms = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
        check(cudaEventRecord(events[0], s));
        if (d.remaining)
            check(cudaMemcpyAsync(d.current, d.prev + d.start, d.remaining,
                                  cudaMemcpyDeviceToDevice, s));
        check(cudaMemcpyAsync(d.current + d.remaining, host.p, take, cudaMemcpyHostToDevice, s));
        pos += take;
        U available = d.remaining + take;
        check(cudaEventRecord(events[5], s));
        parse_bgzf<<<1,1,0,s>>>(d.current, available, capacity, meta.p, offsets.p, d.summary.p);
        check(cudaGetLastError());
        check(cudaMemcpyAsync(d.reply.p, d.summary.p, sizeof(Summary), cudaMemcpyDeviceToHost, s));
        check(cudaEventRecord(events[6], s));
        check(cudaStreamSynchronize(s));
        auto info = *d.reply.p;
        require(!info.invalid && info.consumed && info.consumed <= available,
                "Invalid BGZF chain or stalled device parser");
        d.start = info.consumed;
        d.remaining = available - info.consumed;
        std::swap(d.prev, d.current);
        bytes = info.decoded;
        if (!info.count) return 0;
        check(cudaMemsetAsync(error.p, 0, sizeof(U), s));
        gather<<<info.count,256,0,s>>>(d.prev, offsets.p, meta.p, input.p, inputs.p,
                                      compressed.p, blocks.p, outputs.p, caps.p);
        check(cudaGetLastError());
        return decode(info.count, download);
    }

    int send(Source& file, size_t& pos, size_t first, bool download, bool match8) {
        auto start = Clock::now();
        offset = first;
        int n = 0;
        U used = 0;
        // Match gpu8 boundaries exactly, including incomplete trailing members.
        const size_t begin = pos;
        while (pos < file.snapshot.size() && n < capacity) {
            size_t previous = pos;
            auto m = file.read(pos);
            if (match8 && pos - begin > (8u << 20)) {
                pos = previous;
                break;
            }
            if (!m.size) continue;
            index.p[n++] = {used, m.compressed, U(bytes), m.size, m.crc};
            memcpy(host.p + used, m.data, m.compressed);
            used += (m.compressed + 15) & ~15u;
            bytes += m.size;
        }
        if (!n) { host_ms = 0; return 0; }
        auto s = stream.s;
        host_ms = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
        check(cudaEventRecord(events[0], s));
        check(cudaMemcpyAsync(input.p, host.p, used, cudaMemcpyHostToDevice, s));
        check(cudaMemcpyAsync(meta.p, index.p, n * sizeof(Meta), cudaMemcpyHostToDevice, s));
        check(cudaMemsetAsync(error.p, 0, sizeof(U), s));
        check(cudaEventRecord(events[5], s));
        check(cudaEventRecord(events[6], s));
        setup<<<(n+255)/256,256,0,s>>>(meta.p, input.p, blocks.p, inputs.p, outputs.p,
                                      compressed.p, caps.p, n);
        check(cudaGetLastError());
        return decode(n, download);
    }

    int decode(int n, bool download) {
        auto s = stream.s;
        check(cudaEventRecord(events[1], s));
        check(nvcompBatchedDeflateDecompressAsync(inputs.p, compressed.p, caps.p,
              actual.p, n, temp.p, temp_size, outputs.p, opts, status.p, s));
        check(cudaEventRecord(events[2], s));
        auto* destination = contiguous ? contiguous + offset : packed.p;
        finish<<<n,THREADS,0,s>>>(meta.p, blocks.p, destination, actual.p, status.p, error.p);
        check(cudaGetLastError());
        check(cudaEventRecord(events[3], s));
        check(cudaMemcpyAsync(result.p, error.p, sizeof(U), cudaMemcpyDeviceToHost, s));
        if (download) check(cudaMemcpyAsync(back.p, destination, bytes, cudaMemcpyDeviceToHost, s));
        check(cudaEventRecord(events[4], s));
        return n;
    }
};

inline void init_crc() {
    U factors[THREADS], lookup[256];
    for (int i = 0; i < THREADS; i++) factors[i] = crc32_combine_gen(i * STRIPE);
    for (int i = 0; i < 256; i++) lookup[i] = get_crc_table()[i];
    check(cudaMemcpyToSymbol(shifts, factors, sizeof(factors)));
    check(cudaMemcpyToSymbol(table, lookup, sizeof(lookup)));
}
