// Spectral emission pipeline validation. Ported from TSIN007A.cpp.
//
// Validates the blackbody and relativistic-emission transforms used downstream
// of the disk model. The independent Page-Thorne flux oracle lives in the
// oracle suite rather than in this render-linked binary.

#include "sirius/core/spectral/blackbody.h"
#include "sirius/core/spectral/colour_modes.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

// =========================================================================
// Blackbody colour direction tests.
// =========================================================================

TEST(SpectralEmissionTest, FixedNodesMatchDirectVisibleBandIntegrationExactly) {
    using namespace sirius::core;
    using namespace sirius::core::spectral;
    constexpr double step =
        (constants::spectral::kLambdaMax - constants::spectral::kLambdaMin) / 32;
    for (int index = 0; index <= 512; ++index) {
        const double temperature = std::exp2(-6. + index / 16.);
        Xyz integral;
        for (int i = 0; i < 32; ++i) {
            const double wavelength = constants::spectral::kLambdaMin + (i + .5) * step;
            const auto intensity = TryPlanckSpectralRadiancePerMetre(wavelength, temperature);
            ASSERT_TRUE(intensity);
            integral += WavelengthToXyz(wavelength * 1e9) * static_cast<float>(*intensity * step);
        }
        const auto reference = XyzToLinearRgb(integral);
        const auto result = BlackbodyBandRgb(temperature);
        ASSERT_TRUE(result);
        EXPECT_EQ(result->r, std::max(reference.r, 0.f)) << temperature;
        EXPECT_EQ(result->g, std::max(reference.g, 0.f)) << temperature;
        EXPECT_EQ(result->b, std::max(reference.b, 0.f)) << temperature;
    }
}

TEST(SpectralEmissionTest, EveryVisibleWeightMatchesScalarIncludingRoundingBoundaries) {
    using namespace sirius::core;
    namespace spec = sirius::core::spectral;
    namespace band = sirius::core::spectral::detail;
    const band::VisibleBand nodes;
    const auto check = [&](double t) {
        band::BandWeights weights{};
        ASSERT_TRUE(band::VisibleWeights(nodes, t, weights));
#if defined(__GNUC__) && defined(__linux__) && defined(__x86_64__)
        // Exercise both vector widths even when runtime dispatch prefers
        // eight lanes. Both must agree on the scalar retry decision.
        if (t >= 140 && t <= 1.e9 && __builtin_cpu_supports("avx2") &&
            __builtin_cpu_supports("fma") && __builtin_cpu_supports("avx512f")) {
            band::BandWeights narrow{}, wide{};
            const bool accepted = band::PackedBandWeights(nodes, t, narrow);
            ASSERT_EQ(band::WideBandWeights(nodes, t, wide), accepted) << t;
            if (accepted) {
                EXPECT_EQ(wide, narrow);
                EXPECT_EQ(wide, weights);
            }
        }
#endif
        for (int i = 0; i < band::kBandNodes; ++i) {
            const auto ref = spec::TryPlanckSpectralRadiancePerMetre(nodes.metres[i], t);
            ASSERT_TRUE(ref);
            ASSERT_EQ(weights[i], static_cast<float>(*ref * band::kBandWidth))
                << "node " << i << " kelvin " << std::setprecision(17) << t;
        }
    };
    for (int i = 0; i <= 16384; ++i) check(400. * std::exp2(i / 768.));
    for (int i = 0; i <= 4096; ++i) check(140. + 260. * i / 4096.);
    for (double t : {139.999, 140., 399.999, 400., 1.e9, 1.e9 + 1., 1.e-8, 1.e13}) check(t);
    // Exercise both reductions at ties in x / log(2), including the
    // n = 0 reconstruction and the coldest representable weights.
    for (int i = 0; i < band::kBandNodes; ++i) {
        for (int n : {0, 1, 2, 7, 31, 63, 127, 191, 255, 383}) {
            const double t =
                constants::physical::kPlanckC2 / (nodes.metres[i] * ((n + .5) * std::log(2.)));
            check(std::nextafter(t, 0.));
            check(t);
            check(std::nextafter(t, 2 * t));
        }
    }
    // Invert the Planck law halfway between adjacent binary32 weights.
    // These cases exercise the scalar retry even on packed builds.
    for (int i = 0; i < band::kBandNodes; ++i) {
        for (float weight :
             {std::numeric_limits<float>::denorm_min(), std::numeric_limits<float>::min(), 1.e-28f,
              1.e-6f, 1.f, 1234.f, 1.e7f}) {
            const double midpoint = .5 * (double(weight) + std::nextafter(weight, 2 * weight));
            const double x = std::log1p(constants::physical::kPlanckC1 * band::kBandWidth /
                                        (nodes.fifth[i] * midpoint));
            const double t = constants::physical::kPlanckC2 / (nodes.metres[i] * x);
            check(t);
            check(std::nextafter(t, 0.));
            check(std::nextafter(t, 2 * t));
        }
    }
}

TEST(SpectralEmissionTest, BlackbodyColourDirection) {
    using namespace sirius::core::spectral;

    // Hot region (inner disk ~20000K): blue-white.
    Rgb hot = BlackbodyToRgb(20000.0);
    EXPECT_GT(hot.b, 0.7f) << "Hot inner disk should have strong blue";

    // Cool region (outer disk ~5000K): yellowish.
    Rgb cool = BlackbodyToRgb(5000.0);
    EXPECT_GT(cool.r, cool.b) << "Cool outer disk should be redder than blue";

    // Very cool (3000K): distinctly red.
    Rgb cold = BlackbodyToRgb(3000.0);
    EXPECT_GT(cold.r, 0.8f) << "3000K should be red-dominant";

    using sirius::core::color_modes::ApplyColorMode;
    using sirius::core::color_modes::Mode;
    EXPECT_DEATH(static_cast<void>(ApplyColorMode(Mode::Polarisation, 1.0f, 1.0f, 1.0f)),
                 "violated");
    EXPECT_DEATH(static_cast<void>(ApplyColorMode(static_cast<Mode>(255), 1.0f, 1.0f, 1.0f)),
                 "violated");
}

// =========================================================================
// Doppler shift direction tests.
// =========================================================================

TEST(SpectralEmissionTest, DopplerShiftDirection) {
    using namespace sirius::core::spectral;

    double T_emit = 10000.0;

    double g_approach = 1.3;
    double T_blue = T_emit * g_approach;
    Rgb blueShifted = BlackbodyToRgb(T_blue);

    double g_recede = 0.7;
    double T_red = T_emit * g_recede;
    Rgb redShifted = BlackbodyToRgb(T_red);

    float blueRatio = blueShifted.b / std::max(blueShifted.r, 0.01f);
    float redRatio = redShifted.b / std::max(redShifted.r, 0.01f);
    EXPECT_GT(blueRatio, redRatio) << "Blue-shifted should have higher b/r ratio";
}

TEST(SpectralEmissionTest, BolometricModeAppliesExactlyOneGFourthIntensityFactor) {
    using sirius::core::color_modes::ApplyColorMode;
    using sirius::core::color_modes::Mode;
    using sirius::core::spectral::BlackbodyToRgb;

    constexpr float emitted_temperature = 0.4f;
    constexpr float redshift = 1.25f;
    constexpr float emitted_intensity = 0.37f;
    constexpr float temperature_scale = 50000.0f;
    const float g4 = std::pow(redshift, 4.0f);
    const auto blackbody = BlackbodyToRgb(emitted_temperature * redshift * temperature_scale);
    const auto actual = ApplyColorMode(Mode::Bolometric, emitted_temperature, redshift,
                                       emitted_intensity, nullptr, temperature_scale);

    EXPECT_FLOAT_EQ(actual.r, blackbody.r * emitted_intensity * g4);
    EXPECT_FLOAT_EQ(actual.g, blackbody.g * emitted_intensity * g4);
    EXPECT_FLOAT_EQ(actual.b, blackbody.b * emitted_intensity * g4);
}

TEST(SpectralEmissionTest, BolometricDiskAuthorityAppliesExactlyOneGFourthFactor) {
    using sirius::core::color_modes::ObservedBolometricIntensity;
    constexpr float emitted = 0.37f;
    constexpr float g = 1.25f;
    EXPECT_FLOAT_EQ(ObservedBolometricIntensity(emitted, g), emitted * g * g * g * g);
}

TEST(SpectralEmissionTest, MotionBlurAveragesNonlinearTemporalRadiance) {
    using sirius::core::color_modes::ApplyColorMode;
    using sirius::core::color_modes::AverageTemporalColorMode;
    using sirius::core::color_modes::Mode;

    constexpr float emitted_temperature = 0.4f;
    constexpr float emitted_intensity = 0.37f;
    constexpr float temperature_scale = 50000.0f;
    constexpr std::array<float, 2> redshifts = {0.5f, 1.5f};

    const auto actual = AverageTemporalColorMode(Mode::TrueColor, emitted_temperature, redshifts,
                                                 emitted_intensity, temperature_scale);
    const auto first = ApplyColorMode(Mode::TrueColor, emitted_temperature, redshifts[0],
                                      emitted_intensity, nullptr, temperature_scale);
    const auto second = ApplyColorMode(Mode::TrueColor, emitted_temperature, redshifts[1],
                                       emitted_intensity, nullptr, temperature_scale);
    EXPECT_FLOAT_EQ(actual.r, (first.r + second.r) * 0.5f);
    EXPECT_FLOAT_EQ(actual.g, (first.g + second.g) * 0.5f);
    EXPECT_FLOAT_EQ(actual.b, (first.b + second.b) * 0.5f);

    constexpr float averaged_redshift = (redshifts[0] + redshifts[1]) * 0.5f;
    const auto biased = ApplyColorMode(Mode::TrueColor, emitted_temperature, averaged_redshift,
                                       emitted_intensity, nullptr, temperature_scale);
    EXPECT_GT(std::abs(actual.r - biased.r) + std::abs(actual.g - biased.g) +
                  std::abs(actual.b - biased.b),
              0.01f)
        << "averaging g before the nonlinear radiance transform was not detected";
}

// =========================================================================
// Spin display format test.
// =========================================================================

TEST(SpectralEmissionTest, SpinDisplayFormat) {
    double spin = 0.998;
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(3) << spin;
    EXPECT_EQ(ss.str(), "0.998") << "Spin 0.998 must display as 0.998, not 1.00";

    std::ostringstream ss2;
    ss2 << std::fixed << std::setprecision(2) << spin;
    EXPECT_EQ(ss2.str(), "1.00") << "2-decimal precision rounds 0.998 to 1.00";
}
