#include "sirius/render/pixel_sampling.h"

#include "sirius/render/session/sky_texel.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace sirius::render::test {

TEST(PixelSampling, UnalignedSkyTexelsMatchScalarDivisionForEveryByteAndChannel) {
    alignas(16) std::array<unsigned char, 5> bytes{};
    for (int value = 0; value < 256; ++value) {
        for (int c = 0; c < 4; ++c) bytes[c + 1] = static_cast<unsigned char>(value + 59 * c);
        const auto rgba = detail::DecodeSkyTexel(std::span(bytes).last<4>());
        for (int c = 0; c < 4; ++c) EXPECT_EQ(rgba[c], static_cast<float>(bytes[c + 1]) / 255.0f);
    }
}

TEST(PixelSampling, EmitsExactlyEveryRequestedNonSquareCount) {
    for (const int requested : {1, 2, 3, 5, 7, 10, 63, 65}) {
        std::vector<std::pair<float, float>> samples;
        const int emitted =
            ForEachPixelSample(requested, [&](float u, float v) { samples.emplace_back(u, v); });
        EXPECT_EQ(emitted, requested);
        ASSERT_EQ(samples.size(), static_cast<std::size_t>(requested));
        for (const auto& [u, v] : samples) {
            EXPECT_GT(u, 0.0f);
            EXPECT_LT(u, 1.0f);
            EXPECT_GT(v, 0.0f);
            EXPECT_LT(v, 1.0f);
        }
    }
}

TEST(PixelSampling, NonPositiveInputFailsClosed) {
    EXPECT_DEATH(ForEachPixelSample(0, [](float, float) {}), "precondition.*enforced, terminating");
}

TEST(PixelSampling, NonSquareCountsCoverBothAxesWithoutRemainderBias) {
    for (const int requested : {2, 3, 5, 7, 10, 63, 65}) {
        std::vector<std::pair<float, float>> samples;
        ForEachPixelSample(requested, [&](float u, float v) { samples.emplace_back(u, v); });

        double u_sum = 0.0;
        double v_sum = 0.0;
        std::vector<int> u_strata;
        std::vector<int> v_strata;
        for (const auto& [u, v] : samples) {
            u_sum += u;
            v_sum += v;
            u_strata.push_back(
                std::min(requested - 1, static_cast<int>(std::floor(u * requested))));
            v_strata.push_back(
                std::min(requested - 1, static_cast<int>(std::floor(v * requested))));
        }
        std::sort(u_strata.begin(), u_strata.end());
        std::sort(v_strata.begin(), v_strata.end());

        EXPECT_NEAR(u_sum / requested, 0.5, 1e-6);
        EXPECT_NEAR(v_sum / requested, 0.5, 1e-6);
        for (int stratum = 0; stratum < requested; ++stratum) {
            EXPECT_EQ(u_strata[static_cast<std::size_t>(stratum)], stratum);
            EXPECT_EQ(v_strata[static_cast<std::size_t>(stratum)], stratum);
        }
    }
}

TEST(PixelSampling, PatternIsDeterministic) {
    std::vector<std::pair<float, float>> first;
    std::vector<std::pair<float, float>> second;
    ForEachPixelSample(5, [&](float u, float v) { first.emplace_back(u, v); });
    ForEachPixelSample(5, [&](float u, float v) { second.emplace_back(u, v); });
    EXPECT_EQ(first, second);
}

}  // namespace sirius::render::test
