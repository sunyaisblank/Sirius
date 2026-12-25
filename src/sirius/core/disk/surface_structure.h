#pragma once

// Statistical temperature structure on an opaque thin disk. This is a random
// field with prescribed statistics, not a fluid or GRMHD simulation.
//
//   Physical model  Every feature moves at the local Kerr circular rate, so
//                   differential rotation shears it into a trailing spiral.
//   Approximation   Log-temperature fluctuations about the steady profile, as
//                   in Dexter & Agol (2011, ApJ 727, L24): 0.35 to 0.50 dex in
//                   100 to 1000 zones per octave of radius for quasars. Power
//                   falls as k^(-11/3) and features live for one local orbit,
//                   as in the random-field disks of Lee & Gammie (2021, ApJ
//                   906, 39). The sum of bounded variates used here is close to
//                   Gaussian, not exactly so.
//   Art             Any amplitude below the quasar range, chosen for looks.
//
// Features are born round in (ln r, azimuth) and sheared for a finite life.
// Halfway through a one-orbit life the pattern makes atan(1/(3 pi / 2)) = 12
// degrees with the orbit, near the 6 to 16 degree tilts measured in shearing
// boxes by Guan et al. (2009, ApJ 694, 1010). Fading out afterwards is what
// stops the winding; the replacement is independent.
//
// Multiply the effective temperature by TemperatureRatio. Its fourth power has
// ensemble mean one at every point, so bolometric flux is unchanged on average.
// Visible-band flux is not a fourth power and may shift.

#include "sirius/core/kerr_orbits.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>

namespace sirius::core {

struct DiskStructureConfig {
    // Standard deviation of log10 temperature. Zero disables the field.
    double temperature_sigma_dex = 0.0;
    // Birth to extinction, in orbits at the centre of each radial band.
    double lifetime_orbits = 1.0;
    // Largest features per turn. Thirty gives 100 zones per octave of radius.
    std::uint32_t azimuthal_cells = 30;
    std::uint32_t octaves = 4;
    std::uint32_t seed = 1;

    friend bool operator==(const DiskStructureConfig&, const DiskStructureConfig&) = default;

    [[nodiscard]] bool Valid() const {
        return temperature_sigma_dex >= 0.0 && temperature_sigma_dex <= 0.5 &&
               lifetime_orbits >= 0.25 && lifetime_orbits <= 4.0 && azimuthal_cells >= 4 &&
               azimuthal_cells <= 256 && octaves >= 1 && octaves <= 6;
    }
};

// One disk event: ingoing Kerr-Schild azimuth and emission time, in units of M.
struct DiskSurfacePoint {
    double radius = 0.0;
    double azimuth = 0.0;
    double time = 0.0;
};

// Gaussian covariance of the sampling footprint in (ln r, co-rotating azimuth).
// Zero is a point sample, which may alias in strongly compressed images.
struct DiskFootprint {
    double radial = 0.0;     // Variance of ln r.
    double cross = 0.0;      // Covariance of ln r and azimuth.
    double azimuthal = 0.0;  // Variance of azimuth [rad^2].

    // Box footprint from the events of the rays one sample spacing away in each
    // image direction. The emission-time difference matters because the pattern
    // turns between the two events. A neighbour that misses the disk, or lies on
    // another image of it, must be replaced by the sample on the other side.
    [[nodiscard]] static DiskFootprint FromNeighbours(double spin, const DiskSurfacePoint& centre,
                                                      const DiskSurfacePoint& right,
                                                      const DiskSurfacePoint& up) {
        DiskFootprint result;
        const auto omega =
            relativity::TryKerrCircularOrbitAngularVelocity(1.0, spin, centre.radius);
        for (const auto* point : {&right, &up}) {
            const double x = std::log(point->radius / centre.radius);
            const double y =
                std::remainder(point->azimuth - centre.azimuth, 2.0 * std::numbers::pi) -
                omega.value_or(std::numeric_limits<double>::quiet_NaN()) *
                    (point->time - centre.time);
            // A unit box has variance 1/12 along each edge.
            result.radial += x * x / 12.0;
            result.cross += x * y / 12.0;
            result.azimuthal += y * y / 12.0;
        }
        return result;
    }

    [[nodiscard]] bool Valid() const {
        return std::isfinite(radial) && radial >= 0.0 && std::isfinite(cross) &&
               std::isfinite(azimuthal) && azimuthal >= 0.0;
    }
};

class DiskSurfaceStructure {
  public:
    // Radii and spin are in units of M. The pattern is anchored to the inner
    // edge, and extends without a boundary to every radius up to the outer edge.
    [[nodiscard]] static std::optional<DiskSurfaceStructure> Create(
        const DiskStructureConfig& config, double spin, double inner_radius, double outer_radius) {
        const auto isco = relativity::TryKerrIscoRadius(1.0, spin);
        if (!config.Valid() || !isco || !(inner_radius >= *isco) || !std::isfinite(outer_radius) ||
            !(outer_radius > inner_radius) ||
            std::log(outer_radius / inner_radius) > (kMaximumBands - 2) * kBandWidth) {
            return std::nullopt;
        }
        DiskSurfaceStructure field;
        field.config_ = config;
        field.spin_ = spin;
        field.inner_ = inner_radius;
        field.outer_ = outer_radius;
        for (std::size_t band = 0; band < kMaximumBands; ++band) {
            const double centre = inner_radius * std::exp(static_cast<double>(band) * kBandWidth);
            const auto omega = relativity::TryKerrCircularOrbitAngularVelocity(1.0, spin, centre);
            if (!omega) return std::nullopt;
            // Two half-overlapping generations share one lifetime.
            field.half_life_[band] = config.lifetime_orbits * std::numbers::pi / *omega;
            // Offset the clocks so that neighbouring bands do not renew together.
            field.phase_[band] = 0.5 + 0.5 * Variate(Mix(config.seed + kBandStep * Word(band)));
        }
        double variance = 0.0;
        for (std::uint32_t octave = 0; octave < config.octaves; ++octave)
            variance += std::pow(2.0, -5.0 / 3.0 * octave);
        // Flux varies as the fourth power of temperature.
        const double sigma_log_flux = 4.0 * std::numbers::ln10 * config.temperature_sigma_dex;
        for (std::uint32_t octave = 0; octave < config.octaves; ++octave) {
            // Two-dimensional k^(-11/3) power holds k^(-5/3) variance per octave.
            field.amplitude_[octave] =
                sigma_log_flux * std::sqrt(std::pow(2.0, -5.0 / 3.0 * octave) / variance);
        }
        return field;
    }

    [[nodiscard]] const DiskStructureConfig& Config() const { return config_; }
    [[nodiscard]] bool Active() const { return config_.temperature_sigma_dex > 0.0; }

    // Pass the event's emission time, not the observer time. The result depends
    // only on the arguments, seed and geometry, so any thread or frame may ask
    // in any order. An unrepresented event returns NaN, never a plausible value.
    [[nodiscard]] double TemperatureRatio(const DiskSurfacePoint& event,
                                          const DiskFootprint& footprint = {}) const {
        if (!Active()) return 1.0;
        constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
        // The time bound keeps the clock far inside exact double integers.
        if (!(event.radius >= inner_ && event.radius <= outer_) || !std::isfinite(event.azimuth) ||
            !(std::abs(event.time) <= kMaximumTime) || !footprint.Valid()) {
            return kNan;
        }
        const double root = std::sqrt(event.radius);
        const double keplerian = event.radius * root;
        const double omega = 1.0 / (keplerian + spin_);
        const double log_radius = std::log(event.radius / inner_);
        const double band_coordinate = log_radius / kBandWidth;
        const double lower_band = std::floor(band_coordinate);
        const double upper_share = Fade(band_coordinate - lower_band);

        double exponent = 0.0;
        double mean = 1.0;
        for (std::size_t side = 0; side < 2; ++side) {
            const std::size_t band = static_cast<std::size_t>(lower_band) + side;
            const double band_share = side == 0 ? 1.0 - upper_share : upper_share;
            if (!(band_share > 0.0)) continue;
            const double clock = event.time / half_life_[band] + phase_[band];
            const double latest = std::floor(clock);
            const double fraction = clock - latest;
            const double newest_share = Fade(fraction);
            for (int elder = 0; elder < 2; ++elder) {
                const double share = band_share * (elder == 0 ? newest_share : 1.0 - newest_share);
                if (!(share > 0.0)) continue;
                const double age = (fraction + elder) * half_life_[band];
                const auto generation = static_cast<std::int64_t>(latest) - elder;
                const std::uint32_t key =
                    Mix(Mix(config_.seed + kBandStep * Word(band)) + Word(generation));
                AddGeneration(log_radius, event.azimuth - omega * age,
                              // -dOmega/dln r times age: azimuth gained per unit ln r.
                              1.5 * keplerian * omega * omega * age, share, key, footprint,
                              exponent, mean);
            }
        }
        // flux ratio = exp(sum) / E[exp(sum)]; temperature is its fourth root.
        return std::sqrt(std::sqrt(std::exp(exponent) / mean));
    }

  private:
    static constexpr std::size_t kMaximumBands = 32;
    static constexpr std::size_t kMaximumOctaves = 6;
    static constexpr double kBandWidth = 0.25;  // In ln r.
    static constexpr double kMaximumTime = 1.0e12;
    // Odd multipliers with well-spread bits, for the integer hash.
    static constexpr std::uint32_t kBandStep = 0x9E3779B1u;
    static constexpr std::uint32_t kRadialStep = 0x85EBCA77u;
    static constexpr std::uint32_t kAzimuthalStep = 0xC2B2AE3Du;

    DiskSurfaceStructure() = default;

    template <typename Integer>
    static constexpr std::uint32_t Word(Integer value) {
        return static_cast<std::uint32_t>(value);
    }

    // Avalanche finaliser of MurmurHash3 (Appleby, public domain).
    static constexpr std::uint32_t Mix(std::uint32_t h) {
        h = (h ^ (h >> 16)) * 0x85EBCA6Bu;
        h = (h ^ (h >> 13)) * 0xC2B2AE35u;
        return h ^ (h >> 16);
    }

    // Uniform on (-1, 1), symmetric about zero.
    static constexpr double Variate(std::uint32_t h) {
        return (static_cast<double>(h) + 0.5) / 2147483648.0 - 1.0;
    }

    // Quintic step. Square roots of it and of its complement still join with
    // continuous slope, so blending by variance leaves no creases.
    static constexpr double Fade(double t) {
        return std::clamp(t * t * t * (t * (t * 6.0 - 15.0) + 10.0), 0.0, 1.0);
    }

    // sinh(y)/y from z = y^2, the exact mean of exp(y u) for u uniform on
    // (-1, 1). Twelve terms leave a relative error below 1e-6 at the largest
    // admitted amplitude, z = 64.
    static constexpr double MeanExponential(double z) {
        double sum = 1.0;
        for (int n = 12; n > 0; --n) sum = 1.0 + z * sum * kInverseFactors[n - 1];
        return sum;
    }
    static constexpr std::array<double, 12> kInverseFactors = [] {
        std::array<double, 12> factors{};
        for (int n = 1; n <= 12; ++n) factors[n - 1] = 1.0 / ((2.0 * n) * (2.0 * n + 1.0));
        return factors;
    }();

    // Value noise whose squared corner weights sum to one, so its variance is
    // the same everywhere instead of dipping between lattice points.
    void AddGeneration(double log_radius, double phase, double shear, double share,
                       std::uint32_t key, const DiskFootprint& footprint, double& exponent,
                       double& mean) const {
        // The footprint in the frame where this generation is unsheared.
        const double azimuthal_variance =
            std::max(0.0, footprint.azimuthal + 2.0 * shear * footprint.cross +
                              shear * shear * footprint.radial);
        const double turns = phase / (2.0 * std::numbers::pi);
        std::uint32_t cells = config_.azimuthal_cells;
        for (std::uint32_t octave = 0; octave < config_.octaves; ++octave, cells *= 2) {
            // Cells are square in (ln r, azimuth). Half their wavenumber span
            // sets the cut-off: an approximate band limit, not an exact filter.
            const double scale = static_cast<double>(cells) / (2.0 * std::numbers::pi);
            const double cutoff = std::numbers::pi * scale;
            const double response =
                std::exp(-0.5 * cutoff * cutoff * (footprint.radial + azimuthal_variance));
            // Reach zero continuously, so skipping an octave cannot leave an edge.
            constexpr double kNegligible = 1.0e-3;
            if (!(response > kNegligible)) break;
            const double strength =
                amplitude_[octave] * (response - kNegligible) / (1.0 - kNegligible);

            const std::uint32_t octave_key = Mix(key + octave);
            // Random offsets keep the lattices of separate layers from lining up.
            const double x = log_radius * scale + Variate(Mix(octave_key ^ kRadialStep));
            const double turn = turns + Variate(Mix(octave_key ^ kAzimuthalStep));
            const double y = (turn - std::floor(turn)) * cells;
            const double x_cell = std::floor(x);
            const double y_cell = std::floor(y);
            const double x_share = Fade(x - x_cell);
            const double y_share = Fade(y - y_cell);
            const auto column = static_cast<std::int64_t>(x_cell);
            const auto row = static_cast<std::uint32_t>(y_cell);
            // Uniform variates on (-1, 1) have variance 1/3.
            const double budget = 3.0 * share * strength * strength;
            for (std::uint32_t corner = 0; corner < 4; ++corner) {
                const std::uint32_t dx = corner & 1u;
                const std::uint32_t dy = corner >> 1u;
                const double z =
                    budget * (dx ? x_share : 1.0 - x_share) * (dy ? y_share : 1.0 - y_share);
                // The last row joins the first: the disk is periodic.
                const std::uint32_t hash = Mix(octave_key + kRadialStep * Word(column + dx) +
                                               kAzimuthalStep * ((row + dy) % cells));
                exponent += std::sqrt(z) * Variate(hash);
                mean *= MeanExponential(z);
            }
        }
    }

    DiskStructureConfig config_{};
    double spin_ = 0.0;
    double inner_ = 0.0;
    double outer_ = 0.0;
    std::array<double, kMaximumBands> half_life_{};
    std::array<double, kMaximumBands> phase_{};
    std::array<double, kMaximumOctaves> amplitude_{};
};

}  // namespace sirius::core
