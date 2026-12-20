#pragma once
#include <cstdint>

namespace gemmul8::scaling::calc_sft_common {

__host__ __device__ constexpr uint32_t fixed_sft_mantissa(const double fraction) {
    if (fraction == 0.0) return 0x800000U;
    const double x = fraction * 0x1.62e42fefa39efp-1; // fraction * ln(2)
    double term = 1.0, sum = 1.0;
    for (unsigned i = 1; i <= 18; ++i) {
        term *= x / double(i);
        sum += term;
    }
    return uint32_t((sum - 0x1p-40) * 0x1p23);
}

// 2p = h + r, 0 <= r < 1 for p = table::log2P
// key = (h + 127)*2^23 + floor((2^r - 1)*2^23)
__host__ __device__ constexpr uint32_t make_key(const float p) {
    const uint32_t h = uint32_t(2.0f * p);
    const uint32_t m = fixed_sft_mantissa(2.0 * double(p) - double(h));
    return ((h + 126U) << 23) + m;
}

template <uint32_t KEY>
__device__ __forceinline__ int32_t accurate(float x) {
    const uint32_t u = __float_as_uint(x);
    const int32_t d  = int32_t(KEY - u) >> 24;
    return (u << 1) == 0U ? 0 : d;
}

template <uint32_t KEY>
__device__ __forceinline__ int32_t accurate_int(int32_t a) {
    if (a == 0) return 0;
    constexpr int h      = int(KEY >> 23) - 127;
    constexpr uint32_t t = (KEY << 8) | 0x80000000U;
    const uint32_t u     = uint32_t(a);
    const int q          = __clz(u);
    return (h - 31 + q - int((u << q) > t)) >> 1;
}

template <uint32_t KEY>
__device__ __forceinline__ int32_t fast(float x) {
    int32_t u = __float_as_int(x);
    if (u < 0x00800000) {
        if (u <= 0) return 0;
        const int q = __clz(uint32_t(u)) - 8;
        u           = (u << q) - (q << 23);
    }
    constexpr int32_t key = int32_t(KEY - (1U << 30));
    return 64 + ((key - u) >> 24);
}

template <uint32_t KEY>
__device__ __forceinline__ int32_t fast(double x) {
    int64_t u = __double_as_longlong(x);
    if (u < (int64_t(1) << 52)) {
        if (u <= 0) return 0;
        const int q = __clzll(static_cast<unsigned long long>(u)) - 11;
        u           = (u << q) - (int64_t(q) << 52);
    }
    constexpr int64_t key = (int64_t(KEY) << 29) + (int64_t(1023 - 127) << 52);
    return int32_t((key - u) >> 53);
}

} // namespace gemmul8::scaling::calc_sft_common
