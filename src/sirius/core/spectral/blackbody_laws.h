#pragma once

// Single host authority for the represented blackbody laws. Quantities are
// named with their physical measure and units:
//
//   B_lambda(lambda, T)  spectral radiance per metre [W sr^-1 m^-3]
//   lambda_max(T)        Wien peak wavelength [m]
//   M(T)                 hemispheric radiant exitance [W m^-2]
//
// Malformed inputs and finite inputs whose result cannot be represented as a
// finite double decline. A physically valid radiance below the double range is
// represented by zero rather than by a substituted wavelength or temperature.

#include "sirius/core/constants.h"

#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
#include <immintrin.h>
#define SIRIUS_PACK_PLANCK
#endif

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <utility>

namespace sirius::core::spectral {

// Keep the same operation order for scalar and outward-rounded interval use.
// The caller establishes that the wavelength-temperature product is positive.
template <typename Number>
[[nodiscard]] inline Number PlanckExponentFromWavelengthTemperature(Number product) {
    return Number(constants::physical::kPlanckC2) / product;
}

// Apply the Rayleigh-Jeans prefactor to an already integrated lambda^-4 band.
// Keep multiplication and division separate so interval callers enclose each.
template <typename Number>
[[nodiscard]] inline Number ScaleRayleighJeansSpectralBand(Number band, Number temperature_factor,
                                                           Number brightness) {
    return band * Number(constants::physical::kPlanckC1) * temperature_factor * brightness /
           Number(constants::physical::kPlanckC2);
}

namespace detail {
// Separate wavelength-only factors for repeated quadrature. Keep the
// denominator product and all overflow handling in one Planck evaluator.
struct PlanckWavelength {
    explicit PlanckWavelength(double wavelength)
        : metres(wavelength),
          logarithm(std::log(wavelength)),
          fifth_power(std::pow(wavelength, 5.0)) {}
    const double metres;
    const double logarithm;
    const double fifth_power;
};

struct PlanckTemperature {
    explicit PlanckTemperature(double temperature)
        : kelvin(temperature), logarithm(std::log(temperature)) {}
    const double kelvin;
    const double logarithm;
};
}  // namespace detail

// Prepared nodes share the scalar law and its range handling. Construct
// factors only after checking that the inputs are positive and finite.
[[nodiscard]] inline std::optional<double> TryPlanckSpectralRadiancePerMetre(
    const detail::PlanckWavelength& wavelength, const detail::PlanckTemperature& temperature) {
    if (!std::isfinite(wavelength.metres) || !(wavelength.metres > 0.0) ||
        !std::isfinite(temperature.kelvin) || !(temperature.kelvin > 0.0))
        return std::nullopt;
    const double log_temperature = temperature.logarithm;
    const double temperature_kelvin = temperature.kelvin;
    const double log_wavelength = wavelength.logarithm;
    const double log_exponent =
        std::log(constants::physical::kPlanckC2) - log_wavelength - log_temperature;
    const double log_maximum = std::log(std::numeric_limits<double>::max());

    // If the dimensionless Planck exponent itself exceeds the finite range,
    // its exponential dominates every representable lambda^-5 numerator.
    if (log_exponent > log_maximum) return 0.0;

    const double wavelength_temperature = wavelength.metres * temperature_kelvin;
    const double exponent = std::isfinite(wavelength_temperature) && wavelength_temperature > 0.0
                                ? PlanckExponentFromWavelengthTemperature(wavelength_temperature)
                                : std::exp(log_exponent);

    double exponential_minus_one = std::numeric_limits<double>::infinity();
    if (exponent <= log_maximum) exponential_minus_one = std::expm1(exponent);

    // Preserve the direct expression in its stable range. This also keeps the
    // common physical domain as close as possible to the defining equation.
    const double denominator = wavelength.fifth_power * exponential_minus_one;
    if (std::isfinite(denominator) && denominator > 0.0) {
        const double radiance = constants::physical::kPlanckC1 / denominator;
        if (std::isfinite(radiance) && radiance >= 0.0) return radiance;
    }

    // Resolve intermediate overflow/underflow without changing the law. For
    // large x, log(expm1(x)) = x + log(1-exp(-x)); for an exponent that rounded
    // to zero, log(x) remains available from the input logarithms.
    double log_exponential_minus_one = log_exponent;
    if (exponent > 50.0) {
        log_exponential_minus_one = exponent + std::log1p(-std::exp(-exponent));
    } else if (exponential_minus_one > 0.0) {
        log_exponential_minus_one = std::log(exponential_minus_one);
    }
    const double log_radiance =
        std::log(constants::physical::kPlanckC1) - 5.0 * log_wavelength - log_exponential_minus_one;
    if (!std::isfinite(log_radiance) || log_radiance > log_maximum) {
        return std::nullopt;
    }
    const double radiance = std::exp(log_radiance);
    if (!std::isfinite(radiance) || radiance < 0.0) return std::nullopt;
    return radiance;
}

[[nodiscard]] inline std::optional<double> TryPlanckSpectralRadiancePerMetre(
    double wavelength_metres, double temperature_kelvin) {
    if (!std::isfinite(wavelength_metres) || !(wavelength_metres > 0.0) ||
        !std::isfinite(temperature_kelvin) || !(temperature_kelvin > 0.0)) {
        return std::nullopt;
    }

    return TryPlanckSpectralRadiancePerMetre(detail::PlanckWavelength(wavelength_metres),
                                             detail::PlanckTemperature(temperature_kelvin));
}

[[nodiscard]] inline std::optional<double> TryWienPeakWavelength(double temperature_kelvin) {
    if (!std::isfinite(temperature_kelvin) || !(temperature_kelvin > 0.0)) {
        return std::nullopt;
    }
    const double wavelength = constants::physical::kWienB / temperature_kelvin;
    if (!std::isfinite(wavelength) || !(wavelength > 0.0)) return std::nullopt;
    return wavelength;
}

[[nodiscard]] inline std::optional<double> TryStefanBoltzmannExitance(double temperature_kelvin) {
    if (!std::isfinite(temperature_kelvin) || !(temperature_kelvin > 0.0)) {
        return std::nullopt;
    }
    const double temperature_squared = temperature_kelvin * temperature_kelvin;
    const double exitance =
        constants::physical::kStefanBoltzmann * temperature_squared * temperature_squared;
    if (!std::isfinite(exitance) || exitance < 0.0) return std::nullopt;
    return exitance;
}

namespace detail {
inline constexpr int kBandNodes = 32;
inline constexpr double kBandWidth =
    (constants::spectral::kLambdaMax - constants::spectral::kLambdaMin) / kBandNodes;

struct PlanckBand {
    std::array<double, kBandNodes> metres{}, fifth{};
    std::array<PlanckWavelength, kBandNodes> nodes;

    template <std::size_t... I>
    explicit PlanckBand(std::index_sequence<I...>)
        : nodes{PlanckWavelength(constants::spectral::kLambdaMin + (I + .5) * kBandWidth)...} {
        for (int i = 0; i < kBandNodes; ++i) {
            metres[i] = nodes[i].metres;
            fifth[i] = nodes[i].fifth_power;
        }
    }
};
using BandWeights = std::array<float, kBandNodes>;

#ifdef SIRIUS_PACK_PLANCK
// Evaluate four independent wavelengths per vector. Only publish a group
// if the uncertainty interval fits one binary32 rounding bin at every node.
// The scalar law handles all extreme temperatures and ambiguous boundaries.
__attribute__((target("avx2,fma"), optimize("fp-contract=off"))) inline bool PackedBandWeights(
    const PlanckBand& band, double kelvin, BandWeights& weights) {
    const auto one = _mm256_set1_pd(1.);
    const auto t = _mm256_set1_pd(kelvin);
    auto ambiguous = _mm_setzero_ps();
#pragma GCC unroll 4
    for (int i = 0; i < kBandNodes; i += 4) {
        const auto product = _mm256_mul_pd(t, _mm256_loadu_pd(band.metres.data() + i));
        const auto x = _mm256_div_pd(_mm256_set1_pd(constants::physical::kPlanckC2), product);
        // x = n ln(2) + r, |r| < .347, 0 <= n <= 135. Taylor through
        // degree 14 has remainder below 2e-19 here. Reconstruct expm1
        // directly so that n=0 never subtracts nearly equal values.
        const auto n = _mm256_round_pd(_mm256_mul_pd(x, _mm256_set1_pd(0x1.71547652b82fep+0)),
                                       _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
        const auto r = _mm256_fnmadd_pd(n, _mm256_set1_pd(0x1.62e42fefa39efp-1), x);
        const auto scale = _mm256_castsi256_pd(_mm256_slli_epi64(
            _mm256_cvtepi32_epi64(_mm256_cvttpd_epi32(_mm256_add_pd(n, _mm256_set1_pd(1023.)))),
            52));
        static constexpr auto coefficients = [] {
            std::array<double, 15> c{};
            double factorial = 1;
            for (int j = 1; j <= 14; ++j) c[j] = 1. / (factorial *= j);
            return c;
        }();
        auto p = _mm256_set1_pd(coefficients[14]);
#pragma GCC unroll 13
        for (int j = 13; j >= 1; --j) p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(coefficients[j]));
        const auto em1 = _mm256_fmadd_pd(scale, _mm256_mul_pd(p, r), _mm256_sub_pd(scale, one));
        const auto denominator = _mm256_mul_pd(_mm256_loadu_pd(band.fifth.data() + i), em1);
        const auto value = _mm256_mul_pd(
            _mm256_set1_pd(kBandWidth),
            _mm256_div_pd(_mm256_set1_pd(constants::physical::kPlanckC1), denominator));
        // n times the rounded ln(2) contributes < 4e-15 absolute error.
        // Allow 2^-42 relative for reduction, reconstruction, division
        // and rounding differences with the scalar libm implementation.
        const auto margin = _mm256_set1_pd(0x1p-42);
        const auto lo = _mm256_cvtpd_ps(_mm256_fnmadd_pd(margin, value, value));
        const auto hi = _mm256_cvtpd_ps(_mm256_fmadd_pd(margin, value, value));
        ambiguous = _mm_or_ps(ambiguous, _mm_cmpneq_ps(lo, hi));
        _mm_storeu_ps(weights.data() + i, lo);
    }
    return _mm_movemask_ps(ambiguous) == 0;
}
#endif

inline bool TryPackedPlanckBand(const PlanckBand& band, double kelvin, BandWeights& weights) {
#ifdef SIRIUS_PACK_PLANCK
#undef SIRIUS_PACK_PLANCK
    return kelvin >= 400 && kelvin <= 1e9 && __builtin_cpu_supports("avx2") &&
           __builtin_cpu_supports("fma") && _MM_GET_ROUNDING_MODE() == _MM_ROUND_NEAREST &&
           PackedBandWeights(band, kelvin, weights);
#else
    (void)band;
    (void)kelvin;
    (void)weights;
    return false;
#endif
}
}  // namespace detail

}  // namespace sirius::core::spectral
