// Optional strip accelerator for scripts/sequence_transition.py. The caller
// supplies the reference display transfer tables and the sampled transition.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace {
using Byte = std::uint8_t;

bool Decode(Byte* row, std::size_t stride) {
    if (row[0] > 1) return false;
    if (row[0] == 1) {
        for (std::size_t i = 5; i < stride; ++i) row[i] += row[i - 4];
        row[0] = 0;
    }
    return true;
}

// Each interval of length 1/4096 contains at most one half-code boundary.
// Refine the lower endpoint using the exact binary64 threshold, preserving
// upper_bound tie breaking even for values exactly on the boundary.
Byte Encode(double value, const Byte* lower, const double* thresholds) {
    const auto bin = static_cast<std::size_t>(std::min(value, 1.) * 4096);
    const Byte code = lower[bin];
    return static_cast<Byte>(code + (code < 255 && value >= thresholds[code]));
}
}  // namespace

#if defined(_WIN32)
#define SIRIUS_BLEND_EXPORT __declspec(dllexport)
#else
#define SIRIUS_BLEND_EXPORT __attribute__((visibility("default")))
#endif

// Versioned C entry point. Both buffers hold size bytes including one PNG
// predictor per row. Weights are constant, per column or per row in this strip.
extern "C" SIRIUS_BLEND_EXPORT int sirius_blend_rgba8_v1(Byte* left, Byte* right, std::size_t size,
                                                         std::size_t stride, const double* weights,
                                                         std::size_t count, int vertical,
                                                         const double* light,
                                                         const double* thresholds,
                                                         const Byte* lower) noexcept {
    if (!left || !right || !weights || !light || !thresholds || !lower || stride < 5 ||
        stride > 4 * 8192 + 1 || stride % 4 != 1 || size == 0 || size % stride != 0)
        return 1;
    const std::size_t width = stride / 4, rows = size / stride;
    if (rows > 8192 || (count != 1 && count != (vertical ? rows : width))) return 1;
    for (std::size_t i = 0; i < count; ++i) {
        if (!(weights[i] >= 0 && weights[i] <= 1)) return 1;
    }
    for (std::size_t y = 0; y < rows; ++y, left += stride, right += stride) {
        if (!Decode(left, stride) || !Decode(right, stride)) return 2;
        for (std::size_t x = 0; x < width; ++x) {
            const double t = weights[count == 1 ? 0 : (vertical ? y : x)];
            if (t == 0) continue;
            Byte* dst = left + 1 + 4 * x;
            const Byte* src = right + 1 + 4 * x;
            if (t == 1) {
                std::copy_n(src, 4, dst);
                continue;
            }
            const double a = dst[3] * (1 - t), b = src[3] * t, alpha = a + b;
            for (int c = 0; c < 3; ++c) {
                const double sum = light[dst[c]] * a + light[src[c]] * b;
                dst[c] = alpha ? Encode(sum / alpha, lower, thresholds) : 0;
            }
            dst[3] = static_cast<Byte>(alpha + .5);
        }
    }
    return 0;
}
