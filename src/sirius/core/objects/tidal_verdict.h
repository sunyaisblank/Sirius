#pragma once

// Whether a real body of the authored size could survive on its orbit. The
// result only informs: nothing here changes the scene.

#include "sirius/core/objects/orbiting_sphere.h"

#include <cmath>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

namespace sirius::core::objects {

struct TidalVerdict {
    enum class State {
        DensityUnknown,  // No density was given; compare the limits by hand.
        Survives,
        NeedsStrength,  // A fluid body would be torn apart; a rigid one holds.
        Disrupted,      // Loose surface material lifts off even a rigid sphere.
    };
    State state = State::DensityUnknown;
    double radius_km = 0;
    double fluid_density = 0;  // Least density of a surviving fluid body, kg/m^3.
    double loose_density = 0;  // Least density that holds loose surface material.
    // R^2 times the largest tidal curvature, the relative size of the terms that
    // the rigid sphere neglects.
    double shape_error = 0;
    std::optional<double> mass_ratio;  // Body mass over hole mass.
    std::vector<std::string> warnings;
};

// (L - aE)^2 / r^2 of a circular equatorial geodesic. From Bardeen, Press &
// Teukolsky, ApJ 178, 347 (1972), equations 2.12 and 2.13, with M = 1,
//   L - aE = (sqrt(r) - a) / sqrt(1 - 3/r + 2a/r^(3/2)).
[[nodiscard]] inline double OrbitalTideFactor(double radius, double spin) {
    const double root = std::sqrt(radius);
    const double numerator = root - spin;
    return numerator * numerator /
           (radius * radius * (1 - 3 / radius + 2 * spin / (radius * root)));
}

// Physical model for the tide: on a circular equatorial Kerr geodesic the
// radial stretching of a body that keeps one face to the hole, centrifugal term
// included, is 3 (M/r^3)(1 + K/r^2) per unit length with K = (L - aE)^2 (Marck,
// Proc. R. Soc. A 385, 431 (1983)). Its Newtonian limit is 3 M/r^3.
//
// Loose material stays when m/R^2 exceeds that stretching times R. With
// m = 4 pi rho R^3 / 3 this is rho > (9 / 4 pi)(M/r^3)(1 + K/r^2).
//
// Approximation for a fluid: Roche's Newtonian limit d = 2.44 R (M/m)^(1/3)
// gives rho > (3 / 4 pi) 2.44^3 M/d^3 = 3.47 M/d^3, scaled here by the same
// relativistic factor.
[[nodiscard]] inline TidalVerdict AssessSphere(const SphereFrame& frame, const HoleScale& scale,
                                               std::optional<double> density_kg_m3 = {}) {
    constexpr double kRocheCoefficient = 2.44;
    // Criteria for a warning, not limits of the renderer.
    constexpr double kShapeWarning = 1e-3, kMassWarning = 1e-3;
    constexpr double kSphere = 4 * std::numbers::pi / 3;
    const auto& body = frame.Body();
    const double r = body.orbit_radius;
    const double tide = OrbitalTideFactor(r, frame.Spin());
    const double metres = scale.MetresPerM();
    const double mass_kg = scale.mass_solar * constants::physical::kSolarMass;
    const double orbit = r * metres;
    const double mean = mass_kg / (orbit * orbit * orbit) * (1 + tide);

    TidalVerdict verdict;
    verdict.radius_km = body.radius * metres / 1000;
    verdict.fluid_density =
        kRocheCoefficient * kRocheCoefficient * kRocheCoefficient / kSphere * mean;
    verdict.loose_density = 3 / kSphere * mean;
    verdict.shape_error = body.radius * body.radius * (2 + 3 * tide) / (r * r * r);
    if (verdict.shape_error > kShapeWarning)
        verdict.warnings.push_back(std::format(
            "the sphere is large for its orbit: tidal curvature across it is {:.1e}, so "
            "its drawn shape is approximate",
            verdict.shape_error));
    if (!density_kg_m3) return verdict;

    const double density = *density_kg_m3;
    verdict.mass_ratio = kSphere * body.radius * body.radius * body.radius * density * metres *
                         metres * metres / mass_kg;
    if (*verdict.mass_ratio > kMassWarning)
        verdict.warnings.push_back(
            std::format("the body has {:.1e} of the hole's mass; its own gravity is not included",
                        *verdict.mass_ratio));
    if (density >= verdict.fluid_density) {
        verdict.state = TidalVerdict::State::Survives;
    } else if (density >= verdict.loose_density) {
        verdict.state = TidalVerdict::State::NeedsStrength;
        verdict.warnings.push_back(std::format(
            "a fluid body needs {:.3g} kg/m^3 to survive here but has {:.3g}; only a body with "
            "material strength holds together",
            verdict.fluid_density, density));
    } else {
        verdict.state = TidalVerdict::State::Disrupted;
        verdict.warnings.push_back(
            std::format("tides would disrupt this body: it needs {:.3g} kg/m^3 but has {:.3g}",
                        verdict.fluid_density, density));
    }
    return verdict;
}

}  // namespace sirius::core::objects
