#pragma once

#include "sirius/core/disk/disk_defaults.h"
#include "sirius/core/kerr_orbits.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <vector>

namespace sirius::core {

// Absolute ingoing emission times in units of M. Both spot envelopes
// and disk-wide temperature ratios use the same endpoint and cut rules.
struct EmissionCurve {
    enum class Curve { Linear, Smooth, Hold };
    struct Key {
        double time_m;
        double strength;
        Curve outgoing = Curve::Linear;
    };

    static bool Valid(std::span<const Key> envelope, double maximum) {
        for (std::size_t i = 0; i < envelope.size(); ++i) {
            const auto& key = envelope[i];
            if (!std::isfinite(key.time_m) || !(key.strength >= 0 && key.strength <= maximum) ||
                (key.outgoing != Curve::Linear && key.outgoing != Curve::Smooth &&
                 key.outgoing != Curve::Hold))
                return false;
            if (i > 0) {
                const double duration = key.time_m - envelope[i - 1].time_m;
                if (!(duration > 0) || !std::isfinite(duration)) return false;
            }
        }
        return true;
    }

    static double Sample(std::span<const Key> envelope, double time_m) {
        if (envelope.empty()) return 1;
        // A travelling pulse often leaves both neighbouring rings on
        // their endpoint holds throughout a shutter interval.
        if (time_m < envelope.front().time_m) return envelope.front().strength;
        if (time_m >= envelope.back().time_m) return envelope.back().strength;
        const auto right =
            std::upper_bound(envelope.begin(), envelope.end(), time_m,
                             [](double t, const Key& key) { return t < key.time_m; });
        const auto& left = *(right - 1);
        if (right == envelope.end() || left.outgoing == Curve::Hold) return left.strength;
        double t = (time_m - left.time_m) / (right->time_m - left.time_m);
        if (left.outgoing == Curve::Smooth) t = t * t * (3 - 2 * t);
        return std::lerp(left.strength, right->strength, t);
    }
};

// Prescribed radial temperature field, sampled at the ray's first opaque
// crossing. Interpolate the two neighbouring rings at the same emission
// time before applying local spot heating and the bolometric fourth power.
struct DiskEmission {
    struct Ring {
        double radius_m;
        std::vector<EmissionCurve::Key> temperature_ratio;
    };
    double time_per_frame_m;
    std::vector<Ring> rings;

    bool Valid(double outer_m = kDefaultDiskOuterM) const {
        if (!(time_per_frame_m > 0 && std::isfinite(time_per_frame_m)) || rings.empty())
            return false;
        double previous = 0;
        for (const auto& ring : rings) {
            if (!(ring.radius_m > previous && ring.radius_m <= outer_m) ||
                ring.temperature_ratio.empty() ||
                !EmissionCurve::Valid(ring.temperature_ratio, std::numeric_limits<double>::max()))
                return false;
            previous = ring.radius_m;
        }
        return true;
    }

    // Borrow the two bounding curves for one radius. The profile must
    // remain alive and unchanged while a shutter uses the pair.
    struct RadialPair {
        const Ring* left = nullptr;
        const Ring* right = nullptr;
        double fraction = 0;

        double Sample(double time_m) const {
            if (!left || !std::isfinite(time_m)) return std::numeric_limits<double>::quiet_NaN();
            const double a = EmissionCurve::Sample(left->temperature_ratio, time_m);
            if (!right) return a;
            return std::lerp(a, EmissionCurve::Sample(right->temperature_ratio, time_m), fraction);
        }
    };

    RadialPair AtRadius(double radius_m) const& {
        if (!std::isfinite(radius_m) || rings.empty()) return {};
        const auto right =
            std::upper_bound(rings.begin(), rings.end(), radius_m,
                             [](double r, const Ring& ring) { return r < ring.radius_m; });
        if (right == rings.begin()) return {&rings.front()};
        const auto& left = *(right - 1);
        if (right == rings.end()) return {&left};
        return {&left, &*right, (radius_m - left.radius_m) / (right->radius_m - left.radius_m)};
    }
    RadialPair AtRadius(double) const&& = delete;

    double TemperatureFactor(double time_m, double radius_m) const {
        return AtRadius(radius_m).Sample(time_m);
    }
};

// Prescribed Gaussian temperature perturbation on an opaque thin disk.
// Time and azimuth use ingoing Kerr-Schild t and atan2(y,x). The pattern
// can rotate rigidly or advect with each annulus. Matter always retains
// the local circular velocity used by the tracer.
struct OrbitingSpot {
    // Reuse one annulus across shutter phases and co-located heating sources.
    // The frequency is independent of the emission clock and source epoch.
    class LocalFrequency {
      public:
        std::optional<double> At(double spin, double radius) {
            if (omega_ > 0 && radius == radius_ && spin == spin_) return omega_;
            auto omega = relativity::TryKerrCircularOrbitAngularVelocity(1, spin, radius);
            if (omega) {
                spin_ = spin;
                radius_ = radius;
                omega_ = *omega;
            }
            return omega;
        }

      private:
        double spin_ = 0, radius_ = -1, omega_ = 0;
    };

    double radius_m;
    double radial_sigma_m;
    double angular_sigma;
    double initial_azimuth;
    double temperature_ratio;
    double time_per_frame_m;

    enum class Rotation { Rigid, Keplerian };
    using Curve = EmissionCurve::Curve;
    using Key = EmissionCurve::Key;
    Rotation rotation = Rotation::Rigid;
    double epoch_m = 0;
    std::vector<Key> envelope{};

    bool ValidShape(double outer_m = kDefaultDiskOuterM) const {
        if ((rotation != Rotation::Rigid && rotation != Rotation::Keplerian) ||
            !std::isfinite(epoch_m))
            return false;
        if (!EmissionCurve::Valid(envelope, 1)) return false;
        return std::isfinite(radius_m) && radius_m > 0 && radius_m < outer_m &&
               std::isfinite(radial_sigma_m) && radial_sigma_m > 0 && angular_sigma > 0 &&
               angular_sigma <= std::numbers::pi && std::isfinite(initial_azimuth) &&
               std::abs(initial_azimuth) <= 2 * std::numbers::pi &&
               std::isfinite(temperature_ratio) && temperature_ratio >= 1 &&
               std::isfinite(time_per_frame_m) && time_per_frame_m > 0;
    }

    std::optional<double> Frequency(double spin, double outer_m = kDefaultDiskOuterM) const {
        const auto inner = relativity::TryKerrIscoRadius(1, spin);
        if (!ValidShape(outer_m) || !inner || radius_m <= *inner) return std::nullopt;
        return relativity::TryKerrCircularOrbitAngularVelocity(1, spin, radius_m);
    }

    // Keys are in absolute emission time, independent of camera cuts and
    // the epoch at which the annuli have equal azimuth.
    double Strength(double time_m) const { return EmissionCurve::Sample(envelope, time_m); }

    // The terminal event belongs to a trace launched at central time zero.
    // Translate it by the absolute shutter time, preserving the signed delay.
    double TemperatureFactor(double centre_frequency, double spin, double observer_time_m,
                             double event_time_m, double radius, double azimuth,
                             LocalFrequency* cache = nullptr) const {
        const double time = observer_time_m + event_time_m;
        if (!std::isfinite(time)) return std::numeric_limits<double>::quiet_NaN();
        const double strength = Strength(time);
        if (strength == 0 || temperature_ratio == 1) return 1;
        double omega = centre_frequency;
        if (rotation == Rotation::Keplerian) {
            const auto local =
                cache ? cache->At(spin, radius)
                      : relativity::TryKerrCircularOrbitAngularVelocity(1, spin, radius);
            if (!local) return std::numeric_limits<double>::quiet_NaN();
            omega = *local;
        }
        const double phase = initial_azimuth + omega * (time - epoch_m);
        const double delta = azimuth - phase;
        const double angle = std::abs(delta) <= std::numbers::pi
                                 ? delta
                                 : std::remainder(delta, 2 * std::numbers::pi);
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
                                    double azimuth, OrbitingSpot::LocalFrequency* cache = nullptr) {
    if (spots.size() != frequencies.size()) return std::numeric_limits<double>::quiet_NaN();
    const auto fourth = [](double x) {
        const double square = x * x;
        return square * square;
    };
    double peak = 1;
    double flux = 1;
    for (std::size_t i = 0; i < spots.size(); ++i) {
        const double factor = spots[i].TemperatureFactor(frequencies[i], spin, observer_time_m,
                                                         event_time_m, radius, azimuth, cache);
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
