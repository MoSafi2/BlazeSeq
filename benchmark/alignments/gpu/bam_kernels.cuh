#pragma once
#include "cuda_buffers.cuh"
#include <cub/device/device_select.cuh>

constexpr U WINDOW = 8 << 20;
constexpr U TILE = 8192;
constexpr U MISSING = ~0u;
struct State {
    U first, refs, fallback, error;
    int rows;
    U tail;
};

// Parse the binary dictionary and skip the textual SAM header.
__global__ void header(const ByteT* data, U size, State* state) {
    state->error = 1;
    if (size < 12 || le(data, 4) != 0x014d4142) return;
    U text = le(data + 4, 4);
    if (text > size - 12) return;
    U pos = 12 + text;
    U refs = le(data + pos - 4, 4);
    for (U i = 0; i < refs; ++i) {
        if (size - pos < 8) return;
        U name = le(data + pos, 4);
        if (!name || name > size - pos - 8 || data[pos + 3 + name]) return;
        pos += 8 + name;
    }
    *state = {pos, refs, 0, 0, 0, 0};
}

// Validate block_size and the variable field boundaries through QUAL.
// A proposed anchor also needs dictionary IDs and a terminated QNAME.
template<bool probe>
__device__ U advance(const ByteT* data, U pos, U size, U refs) {
    if (size - pos < 36) return MISSING;
    U length = le(data + pos, 4);
    if (length < 32 || length > size - pos - 4) return MISSING;
    const ByteT* r = data + pos + 4;
    U bases = le(r + 16, 4);
    U seq = 32 + r[8] + 4 * le(r + 12, 2);
    if (bases > length || seq + (bases + 1) / 2 > length - bases) return MISSING;
    if (probe) {
        if (le(r, 4) + 1 > refs || le(r + 20, 4) + 1 > refs ||
            r[8] < 2 || r[31 + r[8]] || !r[32]) return MISSING;
    }
    return pos + 4 + length;
}

// Provisional split points. Missing anchors only lengthen a neighboring walk.
__global__ void find_anchors(const ByteT* data, U size, State* state, U* anchors) {
    __shared__ U best;
    if (!threadIdx.x) best = blockIdx.x ? MISSING : state->first;
    __syncthreads();
    U p = blockIdx.x * TILE + threadIdx.x;
    if (blockIdx.x && p > state->first && p < size && !state->error) {
        U q = advance<true>(data, p, size, state->refs);
        if (q != MISSING && (q == size || advance<true>(data, q, size, state->refs) != MISSING))
            atomicMin(&best, p);
    }
    __syncthreads();
    if (!threadIdx.x) anchors[blockIdx.x] = best;
}

// Every segment must land exactly on the next proposed split or EOF.
// Each valid record occupies at least 36 bytes, so p / 36 is collision free
// for the verified chain. A failed speculative walk is discarded entirely.
__device__ bool partial(const ByteT* data, U p, U size) {
    if (size - p < 4) return true;
    U length = le(data + p, 4);
    return length >= 32 && length <= 0x7fffffffu && length > size - p - 4;
}

__global__ void walk(const ByteT* data, U size, State* state, const U* anchors,
                     U tiles, U* sparse, bool streaming = false) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= tiles || state->error || anchors[i] == MISSING) return;
    U p = anchors[i], j = i + 1;
    while (j < tiles && anchors[j] == MISSING) ++j;
    U end = j < tiles ? anchors[j] : size;
    while (p < end) {
        U next = advance<false>(data, p, size, 0);
        if (streaming && end == size && next == MISSING && partial(data, p, size)) {
            state->tail = size - p;
            return;
        }
        if (next > end) {
            atomicExch(&state->fallback, 1u);
            return;
        }
        sparse[p / 36] = p;
        p = next;
    }
}

// Recover exactly from misleading bytes in names, bases or tags.
__global__ void repair(const ByteT* data, U size, State* state, U* sparse, U slots, bool streaming = false) {
    if (!state->fallback || state->error) return;
    for (U i = threadIdx.x; i < slots; i += blockDim.x) sparse[i] = 0;
    __syncthreads();
    if (threadIdx.x) return;
    state->tail = 0;
    for (U p = state->first; p < size;) {
        U next = advance<false>(data, p, size, 0);
        if (streaming && next == MISSING && partial(data, p, size)) {
            state->tail = size - p;
            return;
        }
        if (next == MISSING) {
            state->error = 2;
            return;
        }
        sparse[p / 36] = p;
        p = next;
    }
}

struct Present {
    __device__ bool operator()(U value) const { return value != 0; }
};

__device__ U gc(U x) { return x == 2 || x == 4; }

template<int task>
__global__ void evaluate(const ByteT* data, const U* starts, State* state, U* output) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= state->rows) return;
    const ByteT* r = data + starts[i] + 4;
    U total = 0;
    if constexpr (task == 0) {
        total = !(le(r + 14, 2) & 0x904) && r[9] >= 30 && r[9] != 255;
    } else {
        U n = le(r + 16, 4), count = le(r + 12, 2);
        const ByteT* cigar = r + 32 + r[8];
        if constexpr (task == 1) {
            const ByteT* seq = cigar + 4 * count;
            for (U j = 0; j < n / 2; ++j)
                total += gc(seq[j] >> 4) + gc(seq[j] & 15);
            if (n & 1) total += gc(seq[n / 2] >> 4);
        } else {
            // Restrict this experiment to inline CIGARs. Reject the long
            // CIGAR sentinel rather than returning a misleading zero.
            if (count == 2 && le(cigar, 4) == ((n << 4) | 4) && (cigar[4] & 15) == 3)
                atomicExch(&state->error, 3u);
            for (U j = 0; j < count; ++j) {
                U op = le(cigar + 4 * j, 4), k = op & 15;
                if (k > 8 || !(op >> 4)) atomicExch(&state->error, 4u);
                if (k == 0 || k == 7 || k == 8) total += op >> 4;
            }
        }
    }
    output[i] = total;
}
