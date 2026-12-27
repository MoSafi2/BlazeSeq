#pragma once
#include <cstdlib>
#include <thrust/sort.h>
#include <thrust/sequence.h>
#include <thrust/system/cuda/execution_policy.h>

// One in-memory run for the benchmark. Each complete record stays on
// device until the final permutation is ready, including cross-window rows.
__global__ void append_starts(U* out, const U* local, U count, U base, U first) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) out[i] = base + (local[i] - first);
}

struct CoordinateLess {
    const ByteT* data;
    __host__ __device__ __noinline__ bool operator()(U x, U y) const {
        const auto* a = data + x + 4;
        const auto* b = data + y + 4;
        U ref = le(a, 4), other = le(b, 4);
        if (ref != other) return ref < other; // -1 converts to UINT_MAX
        if (ref != ~0u && le(a+4,4) != le(b+4,4))
            return int(le(a+4,4)) < int(le(b+4,4));
        if ((a[14] ^ b[14]) & 16) return !(a[14] & 16);
        #pragma unroll 1
        for (int j = 0; j < min(int(a[8]), int(b[8])); ++j)
            if (a[32+j] != b[32+j]) return a[32+j] < b[32+j];
        if (a[8] != b[8]) return a[8] < b[8];
        if (le(a+14,2) != le(b+14,2)) return le(a+14,2) < le(b+14,2);
        if (a[9] != b[9]) return a[9] < b[9];
        for (int j = 20; j <= 28; j += 4)
            if (le(a+j,4) != le(b+j,4)) return int(le(a+j,4)) < int(le(b+j,4));
        return x < y;
    }
};

struct CoordinateSort {
    static constexpr U limit = 512u << 20;
    static constexpr U max_rows = 2000000;
    Buffer<ByteT> data{limit};
    Buffer<U> starts{max_rows};
    std::vector<ByteT> host;
    std::vector<U> order;
    U bytes = 0, rows = 0;

    void append(const ByteT* src, const U* offsets, State st, U size, cudaStream_t s) {
        U n = size - st.first - st.tail;
        require(n <= limit - bytes && U(st.rows) <= max_rows - rows, "Sort run exceeds capacity");
        check(cudaMemcpyAsync(data.p + bytes, src + st.first, n, cudaMemcpyDeviceToDevice, s));
        append_starts<<<(st.rows+255)/256,256,0,s>>>(starts.p + rows, offsets, st.rows, bytes, st.first);
        check(cudaGetLastError());
        rows += st.rows;
        bytes += n;
    }

    void finish(cudaStream_t s, bool download = true) {
        require(rows > 0, "Empty input");
        bool cpu = std::getenv("BLAZESEQ_SORT_ON_CPU") != nullptr;
        require(download || !cpu, "Resident output requires GPU sorting");
        check(cudaStreamSynchronize(s));
        auto start = Clock::now();
        std::unique_ptr<Buffer<U>> ordinals;
        if (!download) {
            // Carry input row numbers with the keys. Host index metadata is
            // dense in input order and needs no sparse byte-offset lookup.
            ordinals = std::make_unique<Buffer<U>>(rows);
            auto policy = thrust::cuda::par.on(s);
            thrust::sequence(policy, ordinals->p, ordinals->p+rows);
            thrust::sort_by_key(policy, starts.p, starts.p+rows, ordinals->p,
                                CoordinateLess{data.p});
            check(cudaStreamSynchronize(s));
        } else if (!cpu) {
            thrust::sort(thrust::cuda::par.on(s), starts.p, starts.p+rows, CoordinateLess{data.p});
            check(cudaStreamSynchronize(s));
        }
        auto elapsed = Clock::now() - start;
        order.resize(rows);
        if (download) host.resize(bytes);
        check(cudaMemcpyAsync(order.data(), download ? starts.p : ordinals->p,
                              rows * sizeof(U), cudaMemcpyDeviceToHost, s));
        if (download) check(cudaMemcpyAsync(host.data(), data.p, bytes, cudaMemcpyDeviceToHost, s));
        check(cudaStreamSynchronize(s));
        if (cpu) {
            start = Clock::now();
            std::sort(order.begin(), order.end(), CoordinateLess{host.data()});
            elapsed = Clock::now() - start;
        }
        sort_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
    }
    long sort_ns = 0;
};
static std::unique_ptr<CoordinateSort> sorter;
