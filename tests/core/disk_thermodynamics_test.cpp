// Eddington-scaled Page-Thorne temperatures, colour correction and limb
// darkening. Expected temperatures come from a separate calculation using the
// Page & Thorne (1974) integral over textbook E, L and Omega with numerical
// derivatives, not from the factored form in the renderer.

#include "sirius/core/disk/disk_thermodynamics.h"

#include <gtest/gtest.h>

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

namespace {

using namespace sirius::core;

TEST(DiskThermodynamicsTest, EfficiencyMatchesKnownBindingEnergies) {
    // 1 - 2 sqrt(2)/3 for Schwarzschild (Bardeen, Press & Teukolsky 1972).
    ASSERT_TRUE(KerrRadiativeEfficiency(0.0).has_value());
    EXPECT_NEAR(*KerrRadiativeEfficiency(0.0), 1.0 - 2.0 * std::numbers::sqrt2 / 3.0, 1.0e-14);
    // 1 - E(r) of the circular orbit at the ISCO, evaluated separately.
    EXPECT_NEAR(*KerrRadiativeEfficiency(0.5), 0.082117993, 1.0e-8);
    EXPECT_NEAR(*KerrRadiativeEfficiency(0.998), 0.320994166, 1.0e-8);
    EXPECT_NEAR(*KerrRadiativeEfficiency(-0.998), 0.037773625, 1.0e-8);
}

TEST(DiskThermodynamicsTest, UnrepresentedInputsDecline) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double spin : {0.9981, -1.0, nan}) {
        EXPECT_FALSE(KerrRadiativeEfficiency(spin).has_value());
        EXPECT_FALSE((EddingtonDisk{10.0, 0.1, spin}.ReferenceTemperature().has_value()));
    }
    for (const double mass : {0.0, -1.0, 1.0e12, nan})
        EXPECT_FALSE((EddingtonDisk{mass, 0.1, 0.0}.Model().has_value()));
    for (const double ratio : {0.0, -0.1, 1.5, nan})
        EXPECT_FALSE((EddingtonDisk{10.0, ratio, 0.0}.Model().has_value()));
    EXPECT_FALSE((EddingtonDisk{10.0, 0.1, 0.0}.Model(5.0).has_value()));
}

TEST(DiskThermodynamicsTest, EddingtonLuminosityMatchesTheStandardValue) {
    // 1.26e38 erg/s per solar mass, quoted to three figures.
    EXPECT_NEAR(EddingtonLuminosity(1.0) / 1.0e31, 1.26, 0.005);
    EXPECT_DOUBLE_EQ(EddingtonLuminosity(20.0), 2.0 * EddingtonLuminosity(10.0));
}

TEST(DiskThermodynamicsTest, TemperaturesMatchTheIndependentPageThorneIntegral) {
    struct Case {
        double mass, spin, reference, at_twenty;
    };
    for (const auto& c :
         {Case{10.0, 0.0, 3933037.8, 3027230.4}, Case{10.0, 0.9, 6858308.6, 2685330.4},
          Case{10.0, 0.998, 10664780.0, 2311277.4}, Case{10.0, -0.5, 3466958.1, 3020374.4},
          Case{10.0, -0.998, 3155240.6, 2966737.7}, Case{1.0e8, 0.0, 69940.401, 53832.614},
          Case{1.0e8, -0.998, 56108.995, 52756.886}}) {
        const EddingtonDisk source{c.mass, 0.1, c.spin};
        const auto reference = source.ReferenceTemperature();
        const auto disk = source.Model();
        ASSERT_TRUE(reference.has_value());
        ASSERT_TRUE(disk.has_value());
        // The 16-point rule contributes at most 1e-4 in flux at this spin range.
        EXPECT_NEAR(*reference / c.reference, 1.0, 5.0e-5) << c.mass << ' ' << c.spin;
        EXPECT_NEAR(disk->Temperature(20.0) / c.at_twenty, 1.0, 5.0e-5) << c.mass << ' ' << c.spin;
    }
}

TEST(DiskThermodynamicsTest, TemperatureScalesAsRatioOverMassToTheQuarter) {
    const auto base = EddingtonDisk{10.0, 0.01, 0.7}.ReferenceTemperature();
    const auto bright = EddingtonDisk{10.0, 0.16, 0.7}.ReferenceTemperature();
    const auto heavy = EddingtonDisk{160.0, 0.01, 0.7}.ReferenceTemperature();
    ASSERT_TRUE(base && bright && heavy);
    EXPECT_NEAR(*bright / *base, 2.0, 1.0e-12);
    EXPECT_NEAR(*heavy / *base, 0.5, 1.0e-12);
}

// Energy conservation: both faces radiate, seen at infinity, exactly the binding
// energy released, integral of 4 pi r E F dr = ratio L_Edd.
TEST(DiskThermodynamicsTest, RadiatedPowerClosesOnTheEddingtonRatio) {
    constexpr double kOuter = 1000.0;
    for (const double spin : {0.0, 0.9, 0.998, -0.998}) {
        const EddingtonDisk source{10.0, 0.1, spin};
        const auto disk = source.Model(kOuter + 1.0);
        ASSERT_TRUE(disk.has_value());
        const double gravitational_radius = 0.5 * disk->SchwarzschildRadius();
        constexpr int kIntervals = 4000;
        const double start = std::log(1.0011 * disk->InnerRadius());
        const double width = (std::log(kOuter) - start) / kIntervals;
        double sum = 0.0;
        for (int i = 0; i <= kIntervals; ++i) {
            const double r = std::exp(start + i * width);
            const double weight = i == 0 || i == kIntervals ? 1.0 : (i % 2 ? 4.0 : 2.0);
            const double energy = (r * r - 2.0 * r + spin * std::sqrt(r)) /
                                  (r * std::sqrt(r * r - 3.0 * r + 2.0 * spin * std::sqrt(r)));
            sum += weight * 4.0 * std::numbers::pi * r * r * energy * disk->Flux(r);
        }
        const double luminosity = 0.1 * EddingtonLuminosity(10.0);
        const double inside =
            sum * width / 3.0 * gravitational_radius * gravitational_radius / luminosity;
        // Beyond the integration the leading Newtonian term is 1.5 Mdot c^2 / r;
        // its first correction, sqrt(r_in/r), is below 0.3 per cent of the total.
        const double outside = 1.5 / kOuter / *KerrRadiativeEfficiency(spin);
        EXPECT_NEAR(inside + outside, 1.0, 5.0e-3) << spin;
    }
}

TEST(DiskAtmosphereTest, ColourCorrectionFollowsThePublishedFit) {
    const ColourCorrection fit{ColourCorrection::Model::Done2012};
    EXPECT_DOUBLE_EQ(fit.Factor(0.0), 1.0);
    EXPECT_DOUBLE_EQ(fit.Factor(3.0e4), 1.0);
    // (5/3)^0.82 and (72 keV / 0.0861733 keV)^(1/9), worked by hand.
    EXPECT_NEAR(fit.Factor(5.0e4), 1.52026, 1.0e-4);
    EXPECT_NEAR(fit.Factor(1.0e6), 2.11188, 1.0e-4);
    // Continuous where the branches meet.
    double previous = fit.Factor(2.9e4);
    for (double kelvin = 2.9e4; kelvin < 2.0e5; kelvin *= 1.001) {
        const double factor = fit.Factor(kelvin);
        EXPECT_NEAR(factor, previous, 3.0e-3);
        previous = factor;
    }
    EXPECT_DOUBLE_EQ((ColourCorrection{ColourCorrection::Model::Fixed, 1.8}.Factor(10.0)), 1.8);
    EXPECT_FALSE((ColourCorrection{ColourCorrection::Model::Fixed, 0.9}.Valid()));
}

TEST(DiskAtmosphereTest, DilutionPreservesTheTotalFlux) {
    ThinDiskAtmosphere atmosphere;
    atmosphere.colour.model = ColourCorrection::Model::Done2012;
    for (const double kelvin : {1.0e4, 5.0e4, 2.0e5, 4.0e6}) {
        const auto emission = atmosphere.Evaluate(kelvin, 0.3f);
        ASSERT_TRUE(emission.has_value());
        const double hot = kelvin * static_cast<double>(emission->temperature_ratio);
        // Stefan-Boltzmann: dilution times (f T)^4 must return T^4.
        EXPECT_NEAR(emission->radiance_scale * std::pow(hot / kelvin, 4.0), 1.0, 1.0e-6);
    }
}

TEST(DiskAtmosphereTest, LimbDarkeningConservesFluxAndMatchesChandrasekhar) {
    ThinDiskAtmosphere atmosphere;
    atmosphere.limb_darkening = true;
    double flux = 0.0;
    constexpr int kSamples = 1000;
    for (int i = 0; i < kSamples; ++i) {
        const double mu = (i + 0.5) / kSamples;
        const auto emission = atmosphere.Evaluate(5.0e4, static_cast<float>(mu));
        ASSERT_TRUE(emission.has_value());
        EXPECT_EQ(emission->temperature_ratio, 1.0f);
        flux += 2.0 * mu * emission->radiance_scale / kSamples;
    }
    // The midpoint rule errs by 1/(6 n^2); binary32 dominates.
    EXPECT_NEAR(flux, 1.0, 1.0e-6);
    // Chandrasekhar (1960), Table XXIV: exact I/F at the limb and centre. The
    // linear fit is good to two per cent.
    EXPECT_NEAR(atmosphere.Evaluate(5.0e4, 0.0f)->radiance_scale, 0.41441, 0.02 * 0.41441);
    EXPECT_NEAR(atmosphere.Evaluate(5.0e4, 1.0f)->radiance_scale, 1.26938, 0.02 * 1.26938);
    EXPECT_FALSE(atmosphere.Evaluate(5.0e4, 1.5f).has_value());
    EXPECT_FALSE(atmosphere.Evaluate(std::numeric_limits<double>::quiet_NaN(), 0.5f).has_value());
}

TEST(DiskAtmosphereTest, DisabledAtmosphereIsBitIdentical) {
    const ThinDiskAtmosphere atmosphere;
    EXPECT_FALSE(atmosphere.Active());
    const auto emission = atmosphere.Evaluate(5.0e4, 0.2f);
    ASSERT_TRUE(emission.has_value());
    for (const float value : {0.0f, 1.0e-38f, 0.1f, 1.7f, 3.0e30f}) {
        EXPECT_EQ(std::bit_cast<std::uint32_t>(value * emission->temperature_ratio),
                  std::bit_cast<std::uint32_t>(value));
        EXPECT_EQ(std::bit_cast<std::uint32_t>(value * emission->radiance_scale),
                  std::bit_cast<std::uint32_t>(value));
    }
}

}  // namespace
