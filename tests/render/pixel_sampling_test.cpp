#include "sirius/render/pixel_sampling.h"

#include "sirius/render/session/sky_texel.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

namespace sirius::render::test {

namespace {

using detail::SkyColour;
using detail::SkyFootprint;
using detail::SkyImage;
using detail::SkyVector;
constexpr double kPi = std::numbers::pi;

// IEC 61966-2-1, written out here so the expectation does not use the renderer's.
double DecodeIec(int byte) {
    const double c = byte / 255.;
    return c <= .04045 ? c / 12.92 : std::pow((c + .055) / 1.055, 2.4);
}

// Direction shown at image coordinates (u, v): longitude grows to the left.
SkyVector Towards(double u, double v) {
    const double phi = 2 * kPi * (1 - u), theta = kPi * v;
    return {std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)};
}

template <class Value>
SkyImage LinearSky(int width, int height, Value&& value) {
    const std::shared_ptr<float[]> rgb(new float[static_cast<std::size_t>(width) * height * 3]);
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x)
            for (int c = 0; c < 3; ++c)
                rgb[3 * (static_cast<std::ptrdiff_t>(y) * width + x) + c] =
                    static_cast<float>(value(x, y, c));
    return SkyImage(std::shared_ptr<const float[]>(rgb), width, height);
}

}  // namespace

TEST(SkyImage, BytesDecodeFromSrgbToLinearLight) {
    constexpr int w = 256, h = 128;
    const std::shared_ptr<unsigned char[]> rgba(new unsigned char[4 * w * h]);
    for (int i = 0; i < w * h; ++i) {
        const int x = i % w;
        rgba[4 * i] = static_cast<unsigned char>(x);
        rgba[4 * i + 1] = static_cast<unsigned char>(255 - x);
        rgba[4 * i + 2] = static_cast<unsigned char>(7 * x);
        rgba[4 * i + 3] = static_cast<unsigned char>(i);
    }
    const SkyImage image(std::shared_ptr<const unsigned char[]>(rgba), w, h);
    for (int x = 0; x < w; ++x) {
        const auto value = image.Filter(Towards((x + .5) / w, .5 + .5 / h), {});
        EXPECT_NEAR(value[0], DecodeIec(x), 1e-6) << x;
        EXPECT_NEAR(value[1], DecodeIec(255 - x), 1e-6) << x;
        EXPECT_NEAR(value[2], DecodeIec(7 * x % 256), 1e-6) << x;
    }
}

TEST(SkyImage, LongitudeGrowsToTheLeftAsSeenFromInside) {
    // Looking along +X with +Z up, +Y is on the left. A viewer reads the image
    // the same way round, so +Y lies a quarter turn left of +X.
    const auto image = LinearSky(8, 4, [](int x, int, int) { return x; });
    const auto at = [&](SkyVector d) { return image.Filter(d, {})[0]; };
    EXPECT_NEAR(at({-1, 0, 0}), 3.5, 1e-6);  // Centre: columns 3 and 4.
    EXPECT_NEAR(at({0, 1, 0}), 5.5, 1e-6);
    EXPECT_NEAR(at({0, -1, 0}), 1.5, 1e-6);
    const auto rows = LinearSky(8, 4, [](int, int y, int) { return y; });
    EXPECT_NEAR(rows.Filter({0, 0, 1}, {})[0], 0, 1e-6);
    EXPECT_NEAR(rows.Filter({0, 0, -1}, {})[0], 3, 1e-6);
}

TEST(SkyImage, SeamAndPolesAreContinuous) {
    const auto image =
        LinearSky(16, 8, [](int x, int y, int c) { return ((x * 7 + y * 3 + c) % 11) / 10.; });
    const double e = 1e-7;
    for (double width : {0., .2, .9}) {
        const SkyFootprint round{width, width, {0, 0, 1}};
        for (double z : {-.6, 0., .7}) {
            const double r = std::sqrt(1 - z * z);
            const auto above = image.Filter({r, e, z}, round);
            const auto below = image.Filter({r, -e, z}, round);
            for (int c = 0; c < 3; ++c) EXPECT_NEAR(above[c], below[c], 1e-5) << width;
        }
        for (double pole : {-1., 1.})
            for (double phi : {.1, .9, 2.}) {
                const double x = e * std::cos(phi), y = e * std::sin(phi);
                const auto here = image.Filter({x, y, pole}, round);
                const auto across = image.Filter({-x, -y, pole}, round);
                for (int c = 0; c < 3; ++c) EXPECT_NEAR(here[c], across[c], 1e-5) << width;
            }
    }
    // At the seam a plain lookup is the mean of the first and last columns.
    const auto columns = LinearSky(8, 4, [](int x, int, int) {
        return x == 0 ? 1 : x == 7 ? 3 : 0;
    });
    EXPECT_NEAR(columns.Filter({1, 0, 0}, {})[0], 2, 1e-6);
}

TEST(SkyImage, FilteringKeepsAUniformSkyAndTheSphericalMean) {
    const auto flat = LinearSky(50, 25, [](int, int, int c) { return .25 * (c + 1); });
    for (double u : {.0, .13, .5, .97})
        for (double v : {0., .02, .4, .99, 1.})
            for (double major : {0., .01, .3, 4.})
                for (double ratio : {.01, 1.}) {
                    const auto d = Towards(u, v);
                    const auto axis = *detail::UnitSkyVector(detail::Cross(
                        d, std::abs(d[0]) < .7 ? SkyVector{1, 0, 0} : SkyVector{0, 1, 0}));
                    const auto value = flat.Filter(d, {major, major * ratio, axis});
                    for (int c = 0; c < 3; ++c) EXPECT_NEAR(value[c], .25 * (c + 1), 1e-6);
                }
    // Weight each row by its solid angle, 2 pi (cos top - cos bottom).
    constexpr int h = 32;
    const auto rows = LinearSky(2 * h, h, [](int, int y, int) { return y * y; });
    double mean = 0;
    for (int y = 0; y < h; ++y)
        mean += y * y * (std::cos(kPi * y / h) - std::cos(kPi * (y + 1) / h)) / 2;
    EXPECT_NEAR(rows.Filter({0, 1, 0}, {kPi, kPi, {0, 0, 1}})[0], mean, 1e-4 * mean);
}

TEST(SkyImage, WideFootprintsNeitherMissNorOverstateAStar) {
    // One lit texel beside the equator. A lookup eight texels wide covers an
    // eight by eight block, so it can hold at most 1/64 of the peak, and it must
    // see the star from anywhere within three texels.
    constexpr int w = 256, h = 128, sx = 101, sy = 66;
    const auto image =
        LinearSky(w, h, [](int x, int y, int) { return x == sx && y == sy ? 1. : 0.; });
    const double width = 8 * kPi / h;
    int missed = 0;
    for (int dx = -3; dx <= 3; ++dx)
        for (int dy = -3; dy <= 3; ++dy) {
            const auto d = Towards((sx + dx + .5) / w, (sy + dy + .5) / h);
            const double wide = image.Filter(d, {width, width, {0, 0, 1}})[0];
            EXPECT_GT(wide, 0);
            // Solid angle varies by under one per cent this close to the equator.
            EXPECT_LT(wide, 1.01 / 64);
            missed += image.Filter(d, {})[0] < 1e-6;
        }
    EXPECT_EQ(missed, 48) << "a point lookup sees the star from its own texel only";
}

TEST(SkyFootprint, WidthsAreTheSingularValuesOfTheCell) {
    // [p q] = [[3, 4], [0, 5]] has squared singular values 45 and 5, with the
    // larger along (1, 1).
    const auto f = detail::MeasureSkyFootprint({3e-3, 0, 0}, {4e-3, 5e-3, 0});
    EXPECT_NEAR(f.major, std::sqrt(45.) * 1e-3, 1e-15);
    EXPECT_NEAR(f.minor, std::sqrt(5.) * 1e-3, 1e-15);
    EXPECT_NEAR(std::abs(f.axis[0] + f.axis[1]), std::numbers::sqrt2, 1e-12);
    EXPECT_NEAR(f.axis[2], 0, 1e-15);
    EXPECT_EQ(detail::MeasureSkyFootprint({}, {}).major, 0);
}

TEST(SkyFootprint, NeighboursAndProbesMeasureTheSameLinearMap) {
    const auto film = [](double u, double v) { return SkyVector{1, .02 * u + .01 * v, .03 * v}; };
    // Squared singular values of [[.02, .01], [0, .03]] solve t^2 - 14e-4 t + 36e-8.
    const double major = std::sqrt(7e-4 + std::sqrt(13e-8)),
                 minor = std::sqrt(7e-4 - std::sqrt(13e-8));
    for (int samples : {1, 4, 16, 25}) {
        const detail::SkyStencil stencil(samples, true);
        EXPECT_EQ(stencil.NeedsProbes(), samples < 4);
        std::vector<std::array<double, 2>> positions;
        std::vector<SkyVector> arrivals;
        ForEachPixelSample(samples, [&](float u, float v) {
            positions.push_back({u, v});
            arrivals.push_back(film(u, v));
        });
        for (std::size_t j = 0; j < arrivals.size(); ++j) {
            const auto find = [&](std::size_t k) { return &arrivals[k]; };
            const auto probe = [&](double du, double dv) {
                return std::optional(film(positions[j][0] + du, positions[j][1] + dv));
            };
            const auto f = stencil.Footprint(j, arrivals[j], find, probe);
            // One sample stands for 1 / N of the pixel, 1 / sqrt(N) on a side.
            EXPECT_NEAR(f.major * std::sqrt(samples), major, 1e-8);
            EXPECT_NEAR(f.minor * std::sqrt(samples), minor, 1e-8);
        }
    }
}

TEST(SkyFootprint, SavedFormKeepsWidthsAxisAndSheet) {
    for (const auto& d : {SkyVector{1, 0, 0}, SkyVector{0, 0, -1}, SkyVector{.48, -.6, .64}})
        for (double turn : {0., .4, 1.6, 3.1})
            for (bool opposite : {false, true}) {
                const auto a = *detail::UnitSkyVector(detail::Cross(d, {.3, .5, .81}));
                const auto b = detail::Cross(d, a);
                const SkyFootprint f{3e-2, 4e-6,
                                     detail::Combine(std::cos(turn), a, std::sin(turn), b)};
                using Packed = detail::PackedSkyFootprint;
                const auto bits = Packed::Pack(d, f, opposite);
                const auto back = Packed::Unpack(d, bits);
                EXPECT_EQ(Packed::Opposite(bits), opposite);
                EXPECT_NEAR(back.major / f.major, 1, 1e-5);
                EXPECT_NEAR(back.minor / f.minor, 1, 1e-5);
                const auto off = detail::Cross(back.axis, f.axis);
                EXPECT_LT(std::sqrt(detail::Dot(off, off)), 2e-6);
            }
    const auto none = detail::PackedSkyFootprint::Unpack(
        {1, 0, 0}, detail::PackedSkyFootprint::Pack({1, 0, 0}, {}, false));
    EXPECT_EQ(none.major, 0);
    EXPECT_EQ(none.minor, 0);
}

TEST(SkyFrequency, ShiftFollowsPlanckRadianceAndLeavesUnityAlone) {
    // B(T, wavelength) up to a factor that cancels. White is 6504 K.
    const std::array wavelength{611.4e-9, 549.1e-9, 464.2e-9};
    const auto planck = [&](double kelvin, std::size_t c) {
        return 1 / std::expm1(1.438776877e-2 / (wavelength[c] * kelvin));
    };
    const SkyColour colour{.3, .02, .7};
    EXPECT_EQ(detail::ShiftSkyColour(colour, 1), colour);
    for (double g : {.4, .9, 1.1, 2.}) {
        const auto white = detail::ShiftSkyColour({1, 1, 1}, g);
        for (std::size_t c = 0; c < 3; ++c)
            EXPECT_NEAR(white[c], planck(6504 * g, c) / planck(6504, c), 1e-9 * white[c]);
        // A warm star. At 4000 K the Wien limit misreads temperature by under one
        // per cent. With x = c2 / (wavelength T) that error changes the
        // logarithm of the ratio by at most x |1 / g - 1| per cent.
        SkyColour warm;
        for (std::size_t c = 0; c < 3; ++c) warm[c] = planck(4000, c) / planck(6504, c);
        const auto shifted = detail::ShiftSkyColour(warm, g);
        for (std::size_t c = 0; c < 3; ++c) {
            const double expected = planck(4000 * g, c) / planck(6504, c);
            const double x = 1.438776877e-2 / (wavelength[c] * 4000);
            EXPECT_NEAR(std::log(shifted[c] / expected), 0, .01 * x * std::abs(1 / g - 1))
                << g << ' ' << c;
        }
    }
    EXPECT_EQ(detail::ShiftSkyColour({}, 2), SkyColour{});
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
