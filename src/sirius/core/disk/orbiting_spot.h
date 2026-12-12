#pragma once

#include "sirius/core/kerr_orbits.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <vector>

namespace sirius::core {

// Prescribed Gaussian temperature perturbation on an opaque thin disk.
// Time and azimuth use ingoing Kerr-Schild t and atan2(y,x). The pattern
// can rotate rigidly or advect with each annulus. Matter always retains
// the local circular velocity used by the tracer.
struct OrbitingSpot {
    double radius_m;
    double radial_sigma_m;
    double angular_sigma;
    double initial_azimuth;
    double temperature_ratio;
    double time_per_frame_m;

    enum class Rotation { Rigid, Keplerian };
    enum class Curve { Linear, Smooth, Hold };
    struct Key {
        double time_m;
        double strength;
        Curve outgoing = Curve::Linear;
    };
    Rotation rotation = Rotation::Rigid;
    double epoch_m = 0;
    std::vector<Key> envelope{};

    bool ValidShape() const {
        if ((rotation != Rotation::Rigid && rotation != Rotation::Keplerian) ||
            !std::isfinite(epoch_m))
            return false;
        for (std::size_t i = 0; i < envelope.size(); ++i) {
            const auto& key = envelope[i];
            if (!std::isfinite(key.time_m) || !(key.strength >= 0 && key.strength <= 1) ||
                (key.outgoing != Curve::Linear && key.outgoing != Curve::Smooth &&
                 key.outgoing != Curve::Hold))
                return false;
            if (i > 0) {
                const double duration = key.time_m - envelope[i - 1].time_m;
                if (!(duration > 0) || !std::isfinite(duration)) return false;
            }
        }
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

    // Keys are in absolute emission time, independent of camera cuts and
    // the epoch at which the annuli have equal azimuth.
    double Strength(double time_m) const {
        if (envelope.empty()) return 1;
        const auto right =
            std::upper_bound(envelope.begin(), envelope.end(), time_m,
                             [](double t, const Key& key) { return t < key.time_m; });
        if (right == envelope.begin()) return right->strength;
        const auto& left = *(right - 1);
        if (right == envelope.end() || left.outgoing == Curve::Hold) return left.strength;
        double t = (time_m - left.time_m) / (right->time_m - left.time_m);
        if (left.outgoing == Curve::Smooth) t = t * t * (3 - 2 * t);
        return std::lerp(left.strength, right->strength, t);
    }

    // The terminal event belongs to a trace launched at central time zero.
    // Translate it by the absolute shutter time, preserving the signed delay.
    double TemperatureFactor(double centre_frequency, double spin, double observer_time_m,
                             double event_time_m, double radius, double azimuth) const {
        const double time = observer_time_m + event_time_m;
        if (!std::isfinite(time)) return std::numeric_limits<double>::quiet_NaN();
        const double strength = Strength(time);
        if (strength == 0 || temperature_ratio == 1) return 1;
        double omega = centre_frequency;
        if (rotation == Rotation::Keplerian) {
            const auto local = relativity::TryKerrCircularOrbitAngularVelocity(1, spin, radius);
            if (!local) return std::numeric_limits<double>::quiet_NaN();
            omega = *local;
        }
        const double phase = initial_azimuth + omega * (time - epoch_m);
        const double angle = std::remainder(azimuth - phase, 2 * std::numbers::pi);
        const double dr = (radius - radius_m) / radial_sigma_m;
        const double da = angle / angular_sigma;
        return 1 + (temperature_ratio - 1) * strength * std::exp(-0.5 * (dr * dr + da * da));
    }
};

// Independent heating sources add excess bolometric flux at one emission
// event. The steady disk contributes exactly once. Scale by the hottest
// factor before taking fourth powers to keep large finite ratios usable.
inline double DiskTemperatureFactor(std::span<const OrbitingSpot> spots,
                                    std::span<const double> frequencies, double spin,
                                    double observer_time_m, double event_time_m, double radius,
                                    double azimuth) {
    if (spots.size() != frequencies.size()) return std::numeric_limits<double>::quiet_NaN();
    const auto fourth = [](double x) {
        const double square = x * x;
        return square * square;
    };
    double peak = 1;
    double flux = 1;
    for (std::size_t i = 0; i < spots.size(); ++i) {
        const double factor = spots[i].TemperatureFactor(frequencies[i], spin, observer_time_m,
                                                         event_time_m, radius, azimuth);
        if (!(factor >= 1) || !std::isfinite(factor))
            return std::numeric_limits<double>::quiet_NaN();
        if (factor == 1) continue;
        if (peak == 1) {
            peak = factor;
            continue;
        }
        if (factor > peak) {
            flux = 1 + (flux - fourth(1 / peak)) * fourth(peak / factor);
            peak = factor;
        } else {
            // Factoring f^4 - 1 preserves the excess close to unity.
            const double u = factor / peak, v = 1 / peak;
            flux += ((factor - 1) / peak) * (u + v) * (u * u + v * v);
        }
    }
    return flux == 1 ? peak : peak * std::sqrt(std::sqrt(flux));
}

}  // namespace sirius::core
