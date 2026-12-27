#pragma once
#include "bam_kernels.cuh"
#include <cub/device/device_scan.cuh>

// One FASTQ record per primary alignment. No mate collation or suffixes.
__global__ void fq_sizes(const ByteT* data, const U* starts, State* state,
                         U* lengths, U count) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > count) return;
    U bytes = 0;
    if (i < state->rows) {
        const ByteT* r = data + starts[i] + 4;
        if (!(le(r + 14, 2) & 0x900)) {
            if (r[8] < 2 || r[31 + r[8]]) atomicExch(&state->error, 5u);
            else bytes = r[8] + 5 + 2 * le(r + 16, 4);
        }
    }
    lengths[i] = bytes;
}

__device__ __constant__ char forward_nt[] = "=ACMGRSVTWYHKDBN";
__device__ __constant__ char reverse_nt[] = "=TGKCYSBAWRDMHVN";

__global__ void fq_emit(const ByteT* data, const U* starts, State* state,
                        const U* offsets, ByteT* output) {
    U i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    U lane = threadIdx.x % 32;
    if (i >= state->rows || offsets[i] == offsets[i+1]) return;
    const ByteT* r = data + starts[i] + 4;
    U name = r[8] - 1, n = le(r + 16, 4);
    bool reverse = r[14] & 16;
    const ByteT* seq = r + 32 + r[8] + 4 * le(r + 12, 2);
    const ByteT* qual = seq + (n + 1) / 2;
    ByteT* out = output + offsets[i];
    ByteT* bases = out + name + 2;
    ByteT* scores = bases + n + 3;
    if (!lane) {
#ifdef PAIRED_BENCH
        U flags = le(r + 14, 2);
        out[0] = !(flags & 1) ? 0 : (flags & 64) ? 1 : 2;
#else
        out[0] = '@';
#endif
        out[name+1] = '\n';
        bases[n] = '\n';
        bases[n+1] = '+';
        bases[n+2] = '\n';
        scores[n] = '\n';
    }
    for (U j = lane; j < name; j += 32) out[j+1] = r[32+j];
    for (U j = lane; j < n; j += 32) {
        U k = reverse ? n-1-j : j;
        U code = (seq[k/2] >> ((k & 1) ? 0 : 4)) & 15;
        bases[j] = reverse ? reverse_nt[code] : forward_nt[code];
        U q = qual[k];
        if (q > 93 && q != 255) atomicExch(&state->error, 6u);
        scores[j] = q == 255 ? 34 : q + 33;
    }
}

struct Fastq {
    Buffer<U> offsets;
    Buffer<U,true> bytes{1};
    Buffer<ByteT> device;
    Buffer<ByteT,true> host;
    size_t scratch = 0;
    std::unique_ptr<Buffer<ByteT>> temp;

    Fastq(U slots, U max_size, cudaStream_t s)
        : offsets(slots+1), device(2*max_size), host(2*max_size) {
        check(cub::DeviceScan::ExclusiveSum(nullptr, scratch, offsets.p, offsets.p,
                                             int(slots+1), s));
        temp = std::make_unique<Buffer<ByteT>>(scratch);
    }

    void enqueue(ByteT* data, U* starts, State* state, U count, cudaStream_t s) {
        fq_sizes<<<(count+256)/256,256,0,s>>>(data, starts, state, offsets.p, count);
        check(cudaGetLastError());
        check(cub::DeviceScan::ExclusiveSum(temp->p, scratch, offsets.p, offsets.p,
                                             int(count+1), s));
        check(cudaMemcpyAsync(bytes.p, offsets.p + count, sizeof(U), cudaMemcpyDeviceToHost, s));
        fq_emit<<<(count+7)/8,256,0,s>>>(data, starts, state, offsets.p, device.p);
        check(cudaGetLastError());
    }
};
