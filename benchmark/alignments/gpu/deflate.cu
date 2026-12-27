// One stream, two host input slots. The producer fills the next slot while
// nvCOMP compresses the previous one. All offsets are relative to one batch.
#include "cuda_buffers.cuh"
#include <nvcomp/deflate.h>
#include <nvcomp/crc32.h>
#include <cstdlib>

constexpr U block = 65280;
void verify(nvcompStatus_t status) {
    require(status == nvcompSuccess, "nvCOMP compression API failed");
}

__global__ void prepare(ByteT* src, ByteT* dst, void** inputs, void** outputs,
                        size_t* sizes, U bytes, U stride) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i * block >= bytes) return;
    inputs[i] = src + i * block;
    outputs[i] = dst + i * stride;
    sizes[i] = min(block, bytes - i * block);
}

// A single serial scan of a few hundred lengths also checks the batch.
__global__ void offsets(U n, const size_t* sizes, const size_t* compressed,
                        const nvcompStatus_t* ds, const nvcompStatus_t* cs, U* starts) {
    starts[0] = 0;
    for (U i = 0; i < n; ++i) {
        if (ds[i] != nvcompSuccess || cs[i] != nvcompSuccess || !compressed[i]) {
            starts[n] = 0;
            return;
        }
        starts[i+1] = starts[i] + 26 + min(compressed[i], sizes[i]+5);
    }
}

__device__ void little(ByteT* p, U value, int bytes) {
    for (int j = 0; j < bytes; ++j) p[j] = value >> (j*8);
}

__global__ void pack(ByteT* dst, void** src, void** encoded, const size_t* sizes,
                     const size_t* compressed, const U* crc, const U* starts) {
    if (!starts[gridDim.x]) return;
    U i = blockIdx.x, n = sizes[i], length = starts[i+1]-starts[i];
    ByteT* p = dst + starts[i];
    bool stored = compressed[i] >= n+5;
    if (threadIdx.x == 0) {
        const ByteT header[] = {31,139,8,4,0,0,0,0,0,255,6,0,66,67,2,0};
        for (int j=0; j<16; ++j) p[j] = header[j];
        little(p+16, length-1, 2);
        // RFC 1951 final stored block bounds expansion on incompressible data.
        if (stored) {
            p[18] = 1;
            little(p+19, n, 2);
            little(p+21, ~n, 2);
        }
        little(p+length-8, crc[i], 4);
        little(p+length-4, n, 4);
    }
    auto* payload = static_cast<ByteT*>(stored ? src[i] : encoded[i]);
    U bytes = stored ? n : compressed[i];
    for (U j=threadIdx.x; j<bytes; j+=blockDim.x)
        p[(stored ? 23 : 18)+j] = payload[j];
}

struct Encoder {
    U slots, stride;
    Stream stream;
    nvcompBatchedDeflateCompressOpts_t opts{};
    nvcompBatchedCRC32Opts_t crc_opts{};
    size_t scratch = 0;
    Buffer<ByteT,true> host, result;
    Buffer<ByteT> src, packed;
    Buffer<void*> inputs, outputs;
    Buffer<size_t> sizes, compressed;
    Buffer<U> crc, starts;
    Buffer<U,true> index;
    Buffer<nvcompStatus_t> ds, cs;
    std::unique_ptr<Buffer<ByteT>> encoded, temp;

    Encoder(U count, int algo, bool resident=false) : slots(count),
        host(resident ? 0 : 2*count*block), result(count*65536),
        src(resident ? 0 : count*block), packed(count*65536), inputs(count), outputs(count),
        sizes(count), compressed(count), crc(count), starts(count+1), index(count+1),
        ds(count), cs(count) {
        opts.algorithm = algo;
        crc_opts.spec = nvcompCRC32;
        verify(nvcompBatchedCRC32GetHeuristicConf(nullptr, count, &crc_opts.kernel_conf,
                                                 block, stream.s));
        size_t bound;
        verify(nvcompBatchedDeflateCompressGetMaxOutputChunkSize(block, opts, &bound));
        stride = (bound+255) & ~size_t(255);
        verify(nvcompBatchedDeflateCompressGetTempSize(count, block, opts, &scratch,
                                                      count*block, stream.s));
        temp = std::make_unique<Buffer<ByteT>>(scratch);
        encoded = std::make_unique<Buffer<ByteT>>(size_t(count)*stride);
    }
    ~Encoder() { cudaStreamSynchronize(stream.s); }

    void submit(U slot, U bytes) {
        require(slot < 2 && bytes && bytes <= slots*block, "Invalid BGZF submission");
        auto s = stream.s;
        check(cudaMemcpyAsync(src.p, host.p + slot*slots*block, bytes, cudaMemcpyHostToDevice, s));
        compress(src.p, bytes);
    }
    void compress(ByteT* input, U bytes) {
        require(bytes && bytes <= slots*block, "Invalid compression size");
        auto s = stream.s;
        U n = (bytes+block-1)/block;
        prepare<<<(n+127)/128,128,0,s>>>(input, encoded->p, inputs.p, outputs.p, sizes.p, bytes, stride);
        check(cudaGetLastError());
        verify(nvcompBatchedCRC32Async(inputs.p, sizes.p, n, crc.p, crc_opts,
                                       nvcompCRC32OnlySegment, cs.p, s));
        verify(nvcompBatchedDeflateCompressAsync(inputs.p, sizes.p, block, n, temp->p,
               scratch, outputs.p, compressed.p, opts, ds.p, s));
        offsets<<<1,1,0,s>>>(n, sizes.p, compressed.p, ds.p, cs.p, starts.p);
        pack<<<n,256,0,s>>>(packed.p, inputs.p, outputs.p, sizes.p, compressed.p, crc.p, starts.p);
        check(cudaGetLastError());
        check(cudaMemcpyAsync(index.p, starts.p, (n+1)*sizeof(U), cudaMemcpyDeviceToHost, s));
    }
    void finish(U n) {
        check(cudaStreamSynchronize(stream.s));
        require(n && n<=slots && index.p[n] && index.p[n]<=n*65536, "Invalid nvCOMP result");
        check(cudaMemcpyAsync(result.p, packed.p, index.p[n], cudaMemcpyDeviceToHost, stream.s));
        check(cudaStreamSynchronize(stream.s));
    }
};

#define CATCH_ERROR catch (const std::exception& e) { fprintf(stderr, "%s\n", e.what()); return 0; }
extern "C" Encoder* bg_open(long slots, long algo) {
    try {
        require(slots>0 && slots<=2048 && algo>=0 && algo<=5, "Invalid encoder options");
        return new Encoder(slots, algo);
    } CATCH_ERROR
}
extern "C" ByteT* bg_input(Encoder* e) { return e->host.p; }
extern "C" U* bg_index(Encoder* e) { return e->index.p; }
extern "C" long bg_submit(Encoder* e, long slot, long bytes) {
    try { e->submit(slot, bytes); return 1; } CATCH_ERROR
}
extern "C" long bg_finish(Encoder* e, long n) {
    try { e->finish(n); return 1; } CATCH_ERROR
}
extern "C" ByteT* bg_result(Encoder* e) { return e->result.p; }
extern "C" void bg_destroy(Encoder* e) { delete e; }
