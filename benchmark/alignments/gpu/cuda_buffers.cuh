#pragma once
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <vector>

using ByteT = unsigned char;
using U = unsigned;
using Clock = std::chrono::steady_clock;
void check(cudaError_t s) {
    if (s != cudaSuccess) throw std::runtime_error(cudaGetErrorString(s));
}
void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

__host__ __device__ U le(const ByteT* p, int n) {
    U v = 0;
    for (int i = 0; i < n; i++) v |= U(p[i]) << (8 * i);
    return v;
}

template<class T, bool pinned = false>
struct Buffer {
    T* p = nullptr;
    explicit Buffer(size_t count) {
        size_t bytes = std::max<size_t>(1, count * sizeof(T));
        if constexpr (pinned) check(cudaMallocHost(&p, bytes));
        else check(cudaMalloc(&p, bytes));
    }
    Buffer(const Buffer&) = delete;
    ~Buffer() {
        if constexpr (pinned) cudaFreeHost(p);
        else cudaFree(p);
    }
};

struct Stream {
    cudaStream_t s;
    Stream() { check(cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking)); }
    ~Stream() { cudaStreamDestroy(s); }
};
