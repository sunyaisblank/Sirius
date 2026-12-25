// Statistical disk structure: exact mean flux, prescribed amplitude, Kerr
// advection, bounded winding, continuity and footprint filtering. Bounds come
// from the stated statistics and orbital mechanics, never from sampled output.

#include "sirius/core/disk/surface_structure.h"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>

namespace {

using namespace sirius::core;

constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kOuter = 30.0;

double Isco(double spin) { return *relativity::TryKerrIscoRadius(1.0, spin); }

std::optional<DiskSurfaceStructure> MakeField(double sigma, double spin = 0.9,
                                              std::uint32_t seed = 1) {
    DiskStructureConfig config;
    config.temperature_sigma_dex = sigma;
    config.seed = seed;
    return DiskSurfaceStructure::Create(config, spin, Isco(spin), kOuter);
}

// Scattered but repeatable events outside every tested ISCO.
DiskSurfacePoint Event(int i) {
    return {9.0 + 10.0 * std::fmod(0.618 * i, 1.0), 0.37 * i, 1000.0 + 7.3 * i};
}

// Root mean square difference of ln T between events and moved events, in
// units of the field's standard deviation. Independent values give sqrt(2).
template <typename Move>
double Difference(const DiskSurfaceStructure& field, const Move& move, int count = 2000) {
    double sum = 0.0;
    for (int i = 0; i < count; ++i) {
        const auto event = Event(i);
        const double change =
            std::log(field.TemperatureRatio(move(event)) / field.TemperatureRatio(event));
        sum += change * change;
    }
    return std::sqrt(sum / count) / (std::numbers::ln10 * field.Config().temperature_sigma_dex);
}

TEST(DiskSurfaceStructureTest, ZeroAmplitudeReturnsExactlyOne) {
    const auto field = MakeField(0.0);
    ASSERT_TRUE(field.has_value());
    EXPECT_FALSE(field->Active());
    for (int i = 0; i < 100; ++i) EXPECT_EQ(field->TemperatureRatio(Event(i)), 1.0);
}

TEST(DiskSurfaceStructureTest, UnrepresentedInputsDecline) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(MakeField(-0.1).has_value());
    EXPECT_FALSE(MakeField(0.6).has_value());
    EXPECT_FALSE(MakeField(nan).has_value());
    const DiskStructureConfig config{.temperature_sigma_dex = 0.1};
    EXPECT_FALSE(DiskSurfaceStructure::Create(config, 0.0, 5.0, kOuter).has_value());
    EXPECT_FALSE(DiskSurfaceStructure::Create(config, 0.0, 6.0, 6.0).has_value());
    EXPECT_FALSE(DiskSurfaceStructure::Create(config, 1.1, 6.0, kOuter).has_value());

    const auto field = MakeField(0.1);
    ASSERT_TRUE(field.has_value());
    EXPECT_TRUE(std::isnan(field->TemperatureRatio({2.0, 0.0, 0.0})));
    EXPECT_TRUE(std::isnan(field->TemperatureRatio({31.0, 0.0, 0.0})));
    EXPECT_TRUE(std::isnan(field->TemperatureRatio({9.0, nan, 0.0})));
    EXPECT_TRUE(std::isnan(field->TemperatureRatio({9.0, 0.0, nan})));
    EXPECT_TRUE(std::isnan(field->TemperatureRatio({9.0, 0.0, 0.0}, {-1.0, 0.0, 0.0})));
}

TEST(DiskSurfaceStructureTest, SeedAloneDecidesTheField) {
    const auto first = MakeField(0.1), same = MakeField(0.1), other = MakeField(0.1, 0.9, 2);
    ASSERT_TRUE(first && same && other);
    int equal = 0;
    for (int i = 0; i < 200; ++i) {
        EXPECT_EQ(first->TemperatureRatio(Event(i)), same->TemperatureRatio(Event(i)));
        equal += first->TemperatureRatio(Event(i)) == other->TemperatureRatio(Event(i));
    }
    EXPECT_EQ(equal, 0);
}

// Over independent seeds the flux mean is one and log10 T has the requested
// deviation, with and without a footprint. For a normal log the flux variance is
// exp(s^2) - 1, and the bounded variates used here cannot exceed it.
TEST(DiskSurfaceStructureTest, EnsembleKeepsMeanFluxAndAmplitude) {
    constexpr int kSeeds = 20000;
    constexpr double kSigma = 0.1;
    const double log_flux = 4.0 * std::numbers::ln10 * kSigma;
    const double flux_error = std::sqrt((std::exp(log_flux * log_flux) - 1.0) / kSeeds);
    for (const double variance : {0.0, 1.0e-4}) {
        double flux = 0.0, sum = 0.0, square = 0.0;
        for (int i = 0; i < kSeeds; ++i) {
            const auto field = MakeField(kSigma, 0.9, static_cast<std::uint32_t>(i));
            ASSERT_TRUE(field.has_value());
            const double ratio = field->TemperatureRatio(Event(i % 500), {variance, 0.0, variance});
            flux += std::pow(ratio, 4.0) / kSeeds;
            sum += std::log10(ratio) / kSeeds;
            square += std::log10(ratio) * std::log10(ratio) / kSeeds;
        }
        EXPECT_NEAR(flux, 1.0, 5.0 * flux_error);
        const double deviation = std::sqrt(square - sum * sum);
        // A standard deviation from n samples is uncertain by 1/sqrt(2 n).
        if (variance == 0.0)
            EXPECT_NEAR(deviation / kSigma, 1.0, 5.0 / std::sqrt(2.0 * kSeeds));
        else
            EXPECT_LT(deviation, kSigma);
    }
}

TEST(DiskSurfaceStructureTest, AzimuthIsPeriodic) {
    const auto field = MakeField(0.2);
    ASSERT_TRUE(field.has_value());
    for (int i = 0; i < 500; ++i) {
        const auto event = Event(i);
        const double value = field->TemperatureRatio(event);
        EXPECT_NEAR(field->TemperatureRatio({event.radius, event.azimuth + kTwoPi, event.time}),
                    value, 1.0e-9 * value);
    }
}

// Follow the gas for a tenth of an orbit. The pattern keeps most of its shape
// at the Kerr rate, while a fixed azimuth has moved on by three of the thirty
// largest features and is close to independent.
TEST(DiskSurfaceStructureTest, PatternOrbitsAtTheKerrRate) {
    for (const double spin : {0.9, 0.0, -0.5}) {
        const auto field = MakeField(0.1, spin);
        ASSERT_TRUE(field.has_value());
        const auto advance = [spin](double rate) {
            return [spin, rate](const DiskSurfacePoint& event) {
                const double omega = 1.0 / (std::pow(event.radius, 1.5) + spin);
                const double step = 0.1 * kTwoPi / omega;
                return DiskSurfacePoint{event.radius, event.azimuth + rate * omega * step,
                                        event.time + step};
            };
        };
        const double moving = Difference(*field, advance(1.0));
        EXPECT_GT(Difference(*field, advance(0.0)), 1.2) << spin;
        EXPECT_LT(moving, 0.5) << spin;
        EXPECT_LT(moving, 0.7 * Difference(*field, advance(0.9))) << spin;
        EXPECT_LT(moving, 0.7 * Difference(*field, advance(1.1))) << spin;
    }
}

// Unlimited shear by t = 1e8 M would turn a 0.001 step in ln r into thousands of
// radians. A finite life caps the turn at 0.02 radians, a tenth of the largest
// feature, whatever the time.
TEST(DiskSurfaceStructureTest, WindingStaysBounded) {
    const auto field = MakeField(0.1);
    ASSERT_TRUE(field.has_value());
    for (const double start : {0.0, 1.0e4, 1.0e8}) {
        double sum = 0.0;
        for (int i = 0; i < 1000; ++i) {
            auto event = Event(i);
            event.time += start;
            const double before = field->TemperatureRatio(event);
            event.radius *= 1.001;
            const double change = std::log(field->TemperatureRatio(event) / before);
            sum += change * change;
        }
        EXPECT_LT(std::sqrt(sum / 1000) / (std::numbers::ln10 * 0.1), 0.25) << start;
    }
}

// Inner gas runs ahead, so a ridge falls back in azimuth as radius grows.
TEST(DiskSurfaceStructureTest, SpiralsTrail) {
    const auto field = MakeField(0.1);
    ASSERT_TRUE(field.has_value());
    // Halfway through a one-orbit life the winding is 3 pi / 2 per unit ln r.
    const auto along = [](double sign) {
        return [sign](const DiskSurfacePoint& event) {
            return DiskSurfacePoint{event.radius * std::exp(0.02),
                                    event.azimuth + sign * 1.5 * std::numbers::pi * 0.02,
                                    event.time};
        };
    };
    EXPECT_LT(Difference(*field, along(-1.0)), 0.7 * Difference(*field, along(1.0)));
}

TEST(DiskSurfaceStructureTest, ContinuousAcrossBandsAndGenerations) {
    const auto field = MakeField(0.1);
    ASSERT_TRUE(field.has_value());
    // Steps this small change a smooth field by far less than the bound, while a
    // seam between independent layers would jump by about the deviation, 0.2.
    for (int band = 1; band < 10; ++band) {
        const double edge = Isco(0.9) * std::exp(0.25 * band);
        for (int i = 0; i < 40; ++i) {
            const double below = field->TemperatureRatio({edge * (1.0 - 1.0e-10), 0.1 * i, 55.0});
            const double above = field->TemperatureRatio({edge * (1.0 + 1.0e-10), 0.1 * i, 55.0});
            EXPECT_NEAR(above / below, 1.0, 1.0e-6);
        }
    }
    // Twenty orbits in steps of 1/5000 orbit cross every renewal at this radius.
    constexpr double kRadius = 6.0;
    const double step = kTwoPi * (std::pow(kRadius, 1.5) + 0.9) / 5000.0;
    double previous = field->TemperatureRatio({kRadius, 1.0, 0.0});
    for (int i = 1; i <= 100000; ++i) {
        const double value = field->TemperatureRatio({kRadius, 1.0, i * step});
        ASSERT_NEAR(value / previous, 1.0, 0.05) << i;
        previous = value;
    }
}

TEST(DiskSurfaceStructureTest, FootprintRemovesUnresolvedStructure) {
    const auto field = MakeField(0.1);
    ASSERT_TRUE(field.has_value());
    double previous = std::numeric_limits<double>::infinity();
    for (const double variance : {0.0, 1.0e-4, 1.0e-3, 1.0e-2}) {
        double sum = 0.0;
        for (int i = 0; i < 1000; ++i) {
            const double value =
                std::log(field->TemperatureRatio(Event(i), {variance, 0.0, variance}));
            sum += value * value;
        }
        EXPECT_LT(sum, 0.7 * previous) << variance;
        previous = sum;
    }
    // Half a radian spans several of the largest features: nothing is left.
    for (int i = 0; i < 100; ++i)
        EXPECT_EQ(field->TemperatureRatio(Event(i), {0.0, 0.0, 0.25}), 1.0);
}

TEST(DiskFootprintTest, NeighbourSpacingBecomesABoxInTheOrbitingFrame) {
    const double omega = 1.0 / (27.0 + 0.5);  // r = 9, a = 0.5.
    const DiskSurfacePoint centre{9.0, 3.1, 100.0};
    // The first neighbour crosses the azimuth cut. The second differs only by
    // the angle the gas turns between the two emission times.
    const DiskSurfacePoint right{9.0 * std::exp(0.02), 3.14 - kTwoPi, 100.0};
    const DiskSurfacePoint up{9.0, 3.1 + 5.0 * omega, 105.0};
    const auto footprint = DiskFootprint::FromNeighbours(0.5, centre, right, up);
    EXPECT_NEAR(footprint.radial, 0.02 * 0.02 / 12.0, 1.0e-15);
    EXPECT_NEAR(footprint.cross, 0.02 * 0.04 / 12.0, 1.0e-15);
    EXPECT_NEAR(footprint.azimuthal, 0.04 * 0.04 / 12.0, 1.0e-15);
    EXPECT_TRUE(footprint.Valid());
    EXPECT_FALSE(DiskFootprint::FromNeighbours(0.5, {-1.0, 0.0, 0.0}, right, up).Valid());
}

}  // namespace
