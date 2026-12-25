// Post-processing operator tests: tonemapping curves and dispatch, bloom,
// colour grading. Ported from TSPP001A.cpp; assertions and tolerances unchanged.

#include "sirius/core/postprocess.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <vector>

namespace sirius::test {
using namespace sirius::core;

constexpr float kEps = 1e-5f;

// =============================================================================
// Tonemapping Function Tests
// =============================================================================

class TonemapTests : public ::testing::Test {};

TEST_F(TonemapTests, AcesFitMatchesPublishedRationalSamples) {
    EXPECT_NEAR(sirius::core::tonemap::AcesFit(0.0f), 0.0f, kEps);
    EXPECT_NEAR(sirius::core::tonemap::AcesFit(0.18f), 0.26689892f, 2.0e-7f);
    EXPECT_NEAR(sirius::core::tonemap::AcesFit(1.0f), 0.80379747f, 2.0e-7f);
    EXPECT_NEAR(sirius::core::tonemap::AcesFit(4.0f), 0.97341711f, 2.0e-7f);
}

TEST_F(TonemapTests, AcesFitAnalyticDomainAndSaturationBoundaryArePinned) {
    constexpr double a = 2.51;
    constexpr double b = 0.03;
    constexpr double c = 2.43;
    constexpr double d = 0.59;
    constexpr double e = 0.14;

    // c*x^2+d*x+e is positive for every real x because c>0 and its
    // discriminant is negative. On x>=0 the derivative numerator has three
    // positive coefficients, so the unclipped fit is strictly increasing.
    EXPECT_GT(c, 0.0);
    EXPECT_LT(d * d - 4.0 * c * e, 0.0);
    EXPECT_GT(a * d - b * c, 0.0);
    EXPECT_GT(2.0 * a * e, 0.0);
    EXPECT_GT(b * e, 0.0);

    const double root =
        (d - b + std::sqrt((b - d) * (b - d) + 4.0 * (a - c) * e)) / (2.0 * (a - c));
    constexpr float first_fp32_above_root = 0x1.cf7752p+2f;
    EXPECT_LT(static_cast<double>(std::nextafter(first_fp32_above_root, 0.0f)), root);
    EXPECT_GT(static_cast<double>(first_fp32_above_root), root);
    EXPECT_FLOAT_EQ(sirius::core::tonemap::AcesFit(first_fp32_above_root), 1.0f);
}

TEST_F(TonemapTests, AcesFitIsMonotoneOnNonNegativeRadiance) {
    // Before output saturation, the derivative numerator is
    // (a*d-b*c)x^2 + 2*a*e*x + b*e. All three coefficients are positive for
    // the published fit, so a sampled regression complements that proof.
    float prev = sirius::core::tonemap::AcesFit(0.0f);
    for (float x = 0.1f; x <= 10.0f; x += 0.1f) {
        float val = sirius::core::tonemap::AcesFit(x);
        EXPECT_GE(val, prev - kEps) << "ACES fit not monotone at x = " << x;
        prev = val;
    }
}

TEST_F(TonemapTests, AcesFitIsClippedToDisplayLinearUnitInterval) {
    for (float x = 0.0f; x <= 100.0f; x += 0.5f) {
        float val = sirius::core::tonemap::AcesFit(x);
        EXPECT_GE(val, 0.0f);
        EXPECT_LE(val, 1.0f);
    }
    EXPECT_FLOAT_EQ(sirius::core::tonemap::AcesFit(std::numeric_limits<float>::max()), 1.0f);
    EXPECT_DEATH((void)sirius::core::tonemap::AcesFit(-0.01f),
                 "precondition.*enforced, terminating");
    EXPECT_DEATH((void)sirius::core::tonemap::AcesFit(std::numeric_limits<float>::infinity()),
                 "precondition.*enforced, terminating");
}

TEST_F(TonemapTests, AcesFitNameIsExplicitAndBareAcesDeclines) {
    EXPECT_EQ(sirius::core::ParseTonemapType(sirius::core::kDefaultTonemapperName),
              sirius::core::TonemapType::AcesFit);
    EXPECT_EQ(sirius::core::ParseTonemapType("Uncharted2"), sirius::core::TonemapType::Filmic);
    EXPECT_FALSE(sirius::core::ParseTonemapType("ACES").has_value());
    EXPECT_EQ(sirius::core::SupportedTonemapperNames(),
              "ACESFit, Reinhard, Filmic, Uncharted2, None, Linear");
}

TEST_F(TonemapTests, ReinhardAnalytic) {
    // Reinhard(x) = x / (1 + x)
    EXPECT_NEAR(sirius::core::tonemap::Reinhard(0.0f), 0.0f, kEps);
    EXPECT_NEAR(sirius::core::tonemap::Reinhard(1.0f), 0.5f, kEps);
    EXPECT_NEAR(sirius::core::tonemap::Reinhard(0.5f), 1.0f / 3.0f, kEps);
    EXPECT_NEAR(sirius::core::tonemap::Reinhard(10.0f), 10.0f / 11.0f, kEps);
    EXPECT_NEAR(sirius::core::tonemap::Reinhard(100.0f), 100.0f / 101.0f, kEps);
}

TEST_F(TonemapTests, FilmicAtZero) {
    EXPECT_NEAR(sirius::core::tonemap::Filmic(0.0f), 0.0f, 0.01f);
}

TEST_F(TonemapTests, FilmicMonotone) {
    float prev = sirius::core::tonemap::Filmic(0.0f);
    for (float x = 0.1f; x <= 10.0f; x += 0.1f) {
        float val = sirius::core::tonemap::Filmic(x);
        EXPECT_GE(val, prev - kEps) << "Filmic not monotone at x = " << x;
        prev = val;
    }
}

TEST_F(TonemapTests, FilmicBounded) {
    // Hable/Uncharted 2 Filmic overshoots 1.0 (asymptotes to ~1.29)
    // because curve(inf)/curve(whitePoint) > 1. Verify non-negative
    // and bounded by the analytic asymptotic limit.
    float asymptotic = sirius::core::tonemap::Filmic(1e6f);
    for (float x = 0.0f; x <= 100.0f; x += 1.0f) {
        float val = sirius::core::tonemap::Filmic(x);
        EXPECT_GE(val, -kEps);
        EXPECT_LE(val, asymptotic + kEps);
    }
}

// =============================================================================
// Tonemap::apply Dispatch Tests
// =============================================================================

TEST_F(TonemapTests, ApplyExposureScaling) {
    float r = 0.5f, g = 0.5f, b = 0.5f;
    float exposure = 2.0f;
    // Using None: just clamp after exposure scaling
    sirius::core::tonemap::Apply(r, g, b, sirius::core::TonemapType::None, exposure);
    EXPECT_NEAR(r, 1.0f, kEps);  // 0.5 * 2.0 = 1.0

    r = -1.0f;
    g = std::numeric_limits<float>::max();
    b = 0.25f;
    sirius::core::tonemap::Apply(r, g, b, sirius::core::TonemapType::AcesFit, 100.0f);
    EXPECT_FLOAT_EQ(r, 0.0f);
    EXPECT_FLOAT_EQ(g, 1.0f);
    EXPECT_TRUE(std::isfinite(b));

    EXPECT_DEATH(
        sirius::core::tonemap::Apply(r, g, b, static_cast<sirius::core::TonemapType>(255), 1.0f),
        "violated");
}

TEST_F(TonemapTests, ApplyAcesFitDispatch) {
    float r = 1.0f, g = 1.0f, b = 1.0f;
    sirius::core::tonemap::Apply(r, g, b, sirius::core::TonemapType::AcesFit, 1.0f);
    // All channels should be tonemapped identically for equal input
    EXPECT_NEAR(r, g, kEps);
    EXPECT_NEAR(g, b, kEps);
    EXPECT_GT(r, 0.0f);
    EXPECT_LT(r, 1.0f);
}

TEST_F(TonemapTests, ApplyReinhardDispatch) {
    float r = 1.0f, g = 0.0f, b = 0.0f;
    sirius::core::tonemap::Apply(r, g, b, sirius::core::TonemapType::Reinhard, 1.0f);
    EXPECT_NEAR(r, 0.5f, kEps);
    EXPECT_NEAR(g, 0.0f, kEps);
}

// =============================================================================
// BloomFilter Tests
// =============================================================================

class BloomFilterTests : public ::testing::Test {};

TEST_F(BloomFilterTests, DisabledBloomLeavesBufferUnchanged) {
    int w = 4, h = 4;
    std::vector<float> buffer(w * h * 4, 0.5f);
    std::vector<float> original = buffer;

    sirius::core::PostProcessConfig config;
    config.enable_bloom = false;

    sirius::core::BloomFilter::Apply(buffer, w, h, config);
    EXPECT_EQ(buffer, original);

    config.bloom_threshold = 0.7f;
    EXPECT_FALSE(IsRepresentedPostProcessConfig(config));
    EXPECT_DEATH(sirius::core::BloomFilter::Apply(buffer, w, h, config),
                 "precondition.*enforced, terminating");
}

TEST_F(BloomFilterTests, ZeroIntensityBloomLeavesUnchanged) {
    int w = 4, h = 4;
    std::vector<float> buffer(w * h * 4, 0.5f);
    std::vector<float> original = buffer;

    sirius::core::PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_intensity = 0.0f;

    sirius::core::BloomFilter::Apply(buffer, w, h, config);
    EXPECT_EQ(buffer, original);
}

TEST_F(BloomFilterTests, BrightPixelsCauseBloom) {
    int w = 8, h = 8;
    std::vector<float> buffer(w * h * 4, 0.0f);
    // Place a bright pixel at centre
    int cx = 4, cy = 4;
    int idx = (cy * w + cx) * 4;
    buffer[idx] = 5.0f;
    buffer[idx + 1] = 5.0f;
    buffer[idx + 2] = 5.0f;
    buffer[idx + 3] = 1.0f;

    sirius::core::PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_intensity = 1.0f;
    config.bloom_threshold = 0.5f;
    config.bloom_radius = 2;

    sirius::core::BloomFilter::Apply(buffer, w, h, config);

    // Neighbours should now have non-zero values from bloom spread
    int neighbour = ((cy)*w + (cx + 1)) * 4;
    EXPECT_GT(buffer[neighbour], 0.0f) << "Bloom should spread to neighbours";
}

TEST_F(BloomFilterTests, PointResponseIsRadialAndPreservesEnergyAtEdges) {
    PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_threshold = 0;
    config.bloom_intensity = 1;
    config.bloom_radius = 12;
    constexpr int side = 101;
    for (const int centre : {0, side / 2, side - 1}) {
        std::vector<float> pixels(side * side * 4, 0);
        pixels[4 * (centre * side + centre)] = 1;
        BloomFilter::Apply(pixels, side, side, config);
        double energy = 0;
        for (int i = 0; i < side * side; ++i) {
            energy += pixels[4 * i];
            ASSERT_EQ(pixels[4 * i + 1], 0);
            ASSERT_EQ(pixels[4 * i + 2], 0);
            ASSERT_EQ(pixels[4 * i + 3], 0);
        }
        EXPECT_NEAR(energy, 1., 1e-6);  // Scattered, not added.
        if (centre == side / 2) {
            const auto at = [&](int x, int y) {
                return pixels[4 * ((centre + y) * side + centre + x)];
            };
            EXPECT_GT(at(5, 0), at(10, 0));
            EXPECT_NEAR(at(5, 0), at(3, 4), 1e-9);
            EXPECT_NEAR(at(10, 0), at(-6, -8), 1e-9);
            EXPECT_NEAR(at(10, 0) / at(5, 0), std::exp(-75. / 104.), 1e-6);
            EXPECT_GT(at(13, 0), 0);
        }
    }
}

TEST_F(BloomFilterTests, RollingRowsMatchDirectTwoDimensionalConvolution) {
    PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_threshold = .25f;
    config.bloom_radius = 2;
    config.bloom_intensity = .5f;
    // Variance 2, support ceil(5 sqrt(2)). Use repeated edge reflection
    // and a direct 2D sum independent of the rolling separable implementation.
    for (int width : {1, 5, 19}) {
        const int height = width == 5 ? 1 : 41;
        std::vector<float> pixels(4 * width * height);
        for (int i = 0; i < width * height; ++i) {
            const float level = ((i * 37) % 61) / 16.f;
            for (int c = 0; c < 3; ++c) pixels[4 * i + c] = level;
            pixels[4 * i + 3] = i / 1024.f;
        }
        const auto original = pixels;
        BloomFilter::Apply(pixels, width, height, config);
        const auto mirror = [](int x, int n) {
            while (x < 0 || x >= n) x = x < 0 ? -x - 1 : 2 * n - 1 - x;
            return x;
        };
        for (int y = 0; y < height; ++y)
            for (int x = 0; x < width; ++x) {
                double sum = 0, norm = 0;
                for (int j = -8; j <= 8; ++j)
                    for (int i = -8; i <= 8; ++i) {
                        const double weight = std::exp(-(i * i + j * j) / 4.);
                        const int index = mirror(y + j, height) * width + mirror(x + i, width);
                        sum += weight * std::max(0., original[4 * index] - .25);
                        norm += weight;
                    }
                const int p = 4 * (y * width + x);
                for (int c = 0; c < 3; ++c)
                    ASSERT_NEAR(
                        pixels[p + c],
                        original[p + c] + .5 * (sum / norm - std::max(0., original[p] - .25)),
                        1e-6);
                ASSERT_EQ(pixels[p + 3], original[p + 3]);
            }
    }
    for (int radius : {0, 256}) {
        config.bloom_radius = radius;
        std::vector<float> pixel{2, 2, 2, .75f};
        BloomFilter::Apply(pixel, 1, 1, config);
        EXPECT_NEAR(pixel[0], 2, 1e-5);  // One pixel gets all its light back.
        EXPECT_EQ(pixel[3], .75f);
    }
}

TEST_F(BloomFilterTests, ParallelBandsKeepExactPixelsAcrossRingWrapAndPartialRows) {
    constexpr int width = 817, height = 661;
    ASSERT_EQ(display_detail::WorkerCount(width, height, 4), 4);
    EXPECT_EQ(display_detail::WorkerCount(128, 128, 16), 1);
    EXPECT_EQ(display_detail::WorkerCount(width, height, 1), 1);
    std::vector<float> input(width * height * 4);
    for (int i = 0; i < width * height; ++i) {
        input[4 * i] = static_cast<float>((i * 37) % 1021) / 511;
        input[4 * i + 1] = static_cast<float>(i % 41) / 32;
        input[4 * i + 2] = i % 173 == 0 ? 300.f : .1f;
        input[4 * i + 3] = static_cast<float>(i % 9) / 8;
    }
    PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_radius = 12;
    config.bloom_threshold = .3f;
    for (float gamma : {1.f, 2.2f}) {
        config.gamma = gamma;
        auto expected = input;
        PostProcessor::Process(expected, width, height, config);
        for (int threads : {2, 3, 4}) {
            auto pixels = input;
            PostProcessor::Process(pixels, width, height, config, threads);
            EXPECT_EQ(pixels, expected) << threads;
        }
    }
    // A point kernel has no look-ahead. Each batch still owns its
    // source until all workers finish extraction.
    config.bloom_radius = 0;
    auto pixels = input;
    BloomFilter::Apply(pixels, width, height, config, 3);
    BloomFilter::Apply(input, width, height, config);
    EXPECT_EQ(pixels, input);
}

TEST_F(BloomFilterTests, ExposureAppliesBeforeThresholdAndConservesEnergy) {
    PostProcessConfig config;
    config.tonemapper = TonemapType::None;
    config.gamma = 1;
    config.exposure = 4;
    config.enable_bloom = true;
    config.bloom_threshold = .3f;
    config.bloom_intensity = .5f;
    config.bloom_radius = 2;
    constexpr int side = 21;
    std::vector<float> pixels(4 * side * side, 0);
    const int centre = 4 * (side * (side / 2) + side / 2);
    // Below the threshold as radiance, above it once exposed.
    pixels[centre] = pixels[centre + 1] = pixels[centre + 2] = .2f;
    PostProcessor::Process(pixels, side, side, config);
    EXPECT_GT(pixels[centre + 4], 0);
    double total = 0;
    for (int i = 0; i < side * side; ++i) total += pixels[4 * i];
    EXPECT_NEAR(total, .8, 1e-5);
}

TEST_F(BloomFilterTests, SpreadScalesWithResolution) {
    PostProcessConfig config;
    config.enable_bloom = true;
    config.bloom_threshold = 0;
    config.bloom_intensity = 1;
    config.bloom_radius = 12;
    constexpr int side = 101;
    for (const double scale : {720. / 1080, 1.}) {
        config.bloom_scale = static_cast<float>(scale);
        std::vector<float> pixels(4 * side * side, 0);
        pixels[4 * (side * 50 + 50)] = 1;
        BloomFilter::Apply(pixels, side, side, config);
        double second = 0;
        for (int y = 0; y < side; ++y)
            for (int x = 0; x < side; ++x)
                second += pixels[4 * (y * side + x)] * (x - 50.) * (x - 50.);
        // Per-axis variance r(r + 1)/3 = 52 pixels^2 at scale 1.
        EXPECT_NEAR(second / (scale * scale), 52., .1) << scale;
    }
}

// =============================================================================
// ColourGrading Tests
// =============================================================================

class ColourGradingTests : public ::testing::Test {};

TEST_F(ColourGradingTests, IdentityParametersPreserveValues) {
    sirius::core::PostProcessConfig config;
    config.saturation = 1.0f;
    config.contrast = 1.0f;
    config.gain = 1.0f;

    float r = 0.5f, g = 0.3f, b = 0.7f;
    float r0 = r, g0 = g, b0 = b;
    sirius::core::ColourGrading::Apply(r, g, b, config);
    EXPECT_NEAR(r, r0, kEps);
    EXPECT_NEAR(g, g0, kEps);
    EXPECT_NEAR(b, b0, kEps);
}

TEST_F(ColourGradingTests, ZeroSaturationProducesGrey) {
    sirius::core::PostProcessConfig config;
    config.saturation = 0.0f;
    config.contrast = 1.0f;
    config.gain = 1.0f;

    float r = 0.8f, g = 0.2f, b = 0.5f;
    sirius::core::ColourGrading::Apply(r, g, b, config);
    // All channels should be the luminance value
    EXPECT_NEAR(r, g, kEps);
    EXPECT_NEAR(g, b, kEps);
}

TEST_F(ColourGradingTests, OutputClamped) {
    sirius::core::PostProcessConfig config;
    config.gain = 10.0f;  // extreme gain
    config.saturation = 1.0f;
    config.contrast = 1.0f;

    float r = 0.8f, g = 0.8f, b = 0.8f;
    sirius::core::ColourGrading::Apply(r, g, b, config);
    EXPECT_LE(r, 1.0f);
    EXPECT_GE(r, 0.0f);
}

}  // namespace sirius::test
