#pragma once

#include "sirius/base/contracts.h"
#include "sirius/core/display_workers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace sirius::core {

namespace halo_detail {
// Reflect about pixel edges. Unlike replicating the edge texel, this
// preserves the sum of a point source even in a corner or a one-row frame.
inline int Reflect(int i, int size) {
    if (i >= 0 && i < size) return i;
    i %= 2 * size;
    if (i < 0) i += 2 * size;
    return i < size ? i : 2 * size - 1 - i;
}

inline std::vector<float> Kernel(double variance) {
    if (variance == 0) return {1};
    const int reach = static_cast<int>(std::ceil(5 * std::sqrt(variance)));
    std::vector<double> taps(reach + 1);
    taps[0] = 1;
    double sum = 1;
    for (int i = 1; i <= reach; ++i) {
        taps[i] = std::exp(-.5 * i * i / variance);
        sum += 2 * taps[i];
    }
    std::vector<float> weights;
    weights.reserve(taps.size());
    for (double tap : taps) weights.push_back(static_cast<float>(tap / sum));
    return weights;
}

// The two input spans may overlap each other. Output is a distinct row.
inline void Accumulate(float* out, const float* left, const float* right, float weight,
                       std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) out[i] += weight * left[i] + weight * right[i];
}
}  // namespace halo_detail

// Add a separable Gaussian to RGB in place. The caller supplies its own
// highlight extraction law and the desired per-axis variance in pixels².
// With redistribute, each pixel first gives up what it scatters, so total
// light is conserved (glare moves energy, it does not create it). That needs
// strength <= 1 and an extraction no larger than the pixel.
template <typename Extract>
void AddGaussianHalo(float* rgba, int width, int height, double variance, float strength,
                     Extract extract, int worker_limit = 1, bool wrap_horizontal = false,
                     bool redistribute = false) {
    SIRIUS_PRE(!redistribute || (strength >= 0 && strength <= 1));
    SIRIUS_PRE(rgba && width > 0 && height > 0);
    SIRIUS_PRE(variance >= 0 && variance <= 256 * 257);
    if (strength == 0) return;
    const auto weights = halo_detail::Kernel(variance);
    const int reach = static_cast<int>(weights.size()) - 1;
    const int workers = display_detail::WorkerCount(width, height, worker_limit);
    const int band = workers == 1 ? 1 : 4 * workers;
    const int rows = std::min(height, 2 * reach + band);
    const std::size_t stride = 3 * static_cast<std::size_t>(width);
    std::vector<float> ring(rows * stride);
    const std::size_t scratch_stride = stride + 6 * reach;
    std::vector<float> scratch(workers * scratch_stride);
    const auto row = [&](int y) { return ring.data() + (y % rows) * stride; };
    const auto pixels = [&](int y) { return rgba + 4 * static_cast<std::size_t>(y) * width; };

    display_detail::RunWorkers(workers, [&](int index, int count, auto synchronize) {
        auto* local = scratch.data() + index * scratch_stride;
        int next = 0;
        for (int first = 0; first < height; first += band) {
            const int end_row = std::min(height, first + band);
            const int read_end = std::min(height, end_row + reach);
            // Each source row is read once before any writes to its band.
            for (int input = next + index; input < read_end; input += count) {
                auto* source = pixels(input);
                auto* centre = local + 3 * reach;
                for (int x = 0; x < width; ++x) {
                    const auto rgb = extract(source + 4 * x);
                    std::copy_n(rgb.begin(), 3, centre + 3 * x);
                }
                const auto column = [=](int x) {
                    if (!wrap_horizontal) return halo_detail::Reflect(x, width);
                    const int reduced = x % width;
                    return reduced < 0 ? reduced + width : reduced;
                };
                for (int d = 1; d <= reach; ++d) {
                    std::copy_n(centre + 3 * column(-d), 3, centre - 3 * d);
                    const int end = width - 1 + d;
                    std::copy_n(centre + 3 * column(end), 3, centre + 3 * end);
                }
                auto* horizontal = row(input);
                for (std::size_t i = 0; i < stride; ++i) horizontal[i] = centre[i] * weights[0];
                for (int d = 1; d <= reach; ++d)
                    halo_detail::Accumulate(horizontal, centre - 3 * d, centre + 3 * d, weights[d],
                                            stride);
            }
            next = read_end;
            synchronize();
            auto* sum = local;
            for (int y = first + index; y < end_row; y += count) {
                const auto* middle = row(y);
                for (std::size_t i = 0; i < stride; ++i) sum[i] = middle[i] * weights[0];
                for (int d = 1; d <= reach; ++d)
                    halo_detail::Accumulate(sum, row(halo_detail::Reflect(y - d, height)),
                                            row(halo_detail::Reflect(y + d, height)), weights[d],
                                            stride);
                auto* output = pixels(y);
                for (int x = 0; x < width; ++x) {
                    std::array<float, 3> own{};
                    if (redistribute) own = extract(output + 4 * x);
                    for (int c = 0; c < 3; ++c)
                        output[4 * x + c] += strength * (sum[3 * x + c] - own[c]);
                }
            }
            // Keep the oldest horizontal row alive through its last vertical tap.
            synchronize();
        }
    });
}

}  // namespace sirius::core
