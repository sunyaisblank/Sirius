#pragma once

#include "sirius/core/kerr_orbits.h"

#include <cmath>
#include <numbers>
#include <optional>

namespace sirius::core {

// Prescribed Gaussian temperature perturbation on an opaque thin disk.
// Time and azimuth use ingoing Kerr-Schild t and atan2(y,x). The pattern
// rotates rigidly at the circular frequency of its centre. The underlying
// matter keeps the local circular velocity used by the tracer.
struct OrbitingSpot {
    double radius_m;
    double radial_sigma_m;
    double angular_sigma;
    double initial_azimuth;
    double temperature_ratio;
    double time_per_frame_m;

    bool ValidShape() const {
        return std::isfinite(radius_m) && radius_m > 0 && radius_m < 20 &&
               std::isfinite(radial_sigma_m) && radial_sigma_m > 0 && angular_sigma > 0 &&
               angular_sigma <= std::numbers::pi && std::isfinite(initial_azimuth) &&
               std::abs(initial_azimuth) <= 2 * std::numbers::pi &&
               std::isfinite(temperature_ratio) && temperature_ratio >= 1 &&
               std::isfinite(time_per_frame_m) && time_per_frame_m > 0;
    }

    std::optional<double> Frequency(double spin) const {
        const auto inner = relativity::TryKerrIscoRadius(1, spin);
        if (!ValidShape() || !inner || radius_m <= *inner) return std::nullopt;
        return relativity::TryKerrCircularOrbitAngularVelocity(1, spin, radius_m);
    }

    // The terminal event belongs to a trace launched at central time zero.
    // Translate it by the absolute shutter time, preserving the signed delay.
    double TemperatureFactor(double omega, double observer_time_m, double event_time_m,
                             double radius, double azimuth) const {
        const double phase = initial_azimuth + omega * (observer_time_m + event_time_m);
        const double angle = std::remainder(azimuth - phase, 2 * std::numbers::pi);
        const double dr = (radius - radius_m) / radial_sigma_m;
        const double da = angle / angular_sigma;
        return 1 + (temperature_ratio - 1) * std::exp(-0.5 * (dr * dr + da * da));
    }
};

}  // namespace sirius::core
