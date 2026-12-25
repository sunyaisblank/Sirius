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
#include "sirius/core/twofold_lanes.h"

#if defined(__GNUC__) && defined(__linux__) && defined(__x86_64__)
#include <immintrin.h>
#define SIRIUS_PACK_PLANCK
#define SIRIUS_PLANCK_ENTRY __attribute__((target("avx2,fma")))
#elif defined(_MSC_VER) && defined(SIRIUS_PACK_VARIATIONS)
// MSVC packs four lanes only; AVX-512 dispatch remains with the GNU build.
#define SIRIUS_PACK_PLANCK
#define SIRIUS_PLANCK_ENTRY SIRIUS_LANE_ENTRY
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

// k_B T. One electronvolt is exactly 1.602176634e-19 J.
[[nodiscard]] constexpr double ThermalEnergyKiloElectronVolts(double temperature_kelvin) {
    return temperature_kelvin * constants::physical::kBoltzmann / 1.602176634e-16;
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
    // Separate the wavelength-only factors for packed midpoint quadrature.
    std::array<double, kBandNodes> exponent_kelvin{}, numerator{};
    std::array<PlanckWavelength, kBandNodes> nodes;

    template <std::size_t... I>
    explicit PlanckBand(std::index_sequence<I...>)
        : nodes{PlanckWavelength(constants::spectral::kLambdaMin + (I + .5) * kBandWidth)...} {
        for (int i = 0; i < kBandNodes; ++i) {
            metres[i] = nodes[i].metres;
            fifth[i] = nodes[i].fifth_power;
            exponent_kelvin[i] = constants::physical::kPlanckC2 / metres[i];
            numerator[i] = (constants::physical::kPlanckC1 * kBandWidth) / fifth[i];
        }
    }
};
using BandWeights = std::array<float, kBandNodes>;

#ifdef SIRIUS_PACK_PLANCK
inline constexpr auto kExpm1Coefficients = [] {
    std::array<double, 13> c{};
    double factorial = 1;
    for (int j = 1; j <= 12; ++j) c[j] = 1. / (factorial *= j);
    return c;
}();

inline constexpr double kWeightMargin = 0x1p-41;
// Evaluate four independent wavelengths per vector. Only publish a group
// if the uncertainty interval fits one binary32 rounding bin at every node.
// The scalar law handles all extreme temperatures and ambiguous boundaries.
SIRIUS_PLANCK_ENTRY inline bool PackedBandWeights(const PlanckBand& band, double kelvin,
                                                  BandWeights& weights) {
    const auto one = _mm256_set1_pd(1.);
    const auto inverse = _mm256_set1_pd(1. / kelvin);
    auto certain = _mm_set1_epi32(-1);
#ifdef __GNUC__
#pragma GCC unroll 4
#endif
    for (int i = 0; i < kBandNodes; i += 4) {
        const auto x = _mm256_mul_pd(inverse, _mm256_loadu_pd(band.exponent_kelvin.data() + i));
        // x = n ln(2) + r, |r| < .347, 0 <= n <= 384. At the bias,
        // binary64 spacing is one. Round x/log(2) to the nearest integer
        // and use the low significand bits of bias+n to construct 2^n.
        const auto bias = _mm256_set1_pd(0x1.8p52);
        const auto rounded = _mm256_fmadd_pd(x, _mm256_set1_pd(0x1.71547652b82fep+0), bias);
        const auto n = _mm256_sub_pd(rounded, bias);
        const auto r = _mm256_fnmadd_pd(n, _mm256_set1_pd(0x1.62e42fefa39efp-1), x);
        const auto scale = _mm256_castsi256_pd(_mm256_slli_epi64(
            _mm256_add_epi64(_mm256_castpd_si256(rounded), _mm256_set1_epi64x(1023)), 52));
        // Degree 12 leaves exp(.347)*.347^13/13! < 2.5e-16 absolute
        // truncation error. Reconstruct expm1 directly near zero.
        auto p = _mm256_set1_pd(kExpm1Coefficients[12]);
#ifdef __GNUC__
#pragma GCC unroll 11
#endif
        for (int j = 11; j >= 1; --j)
            p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(kExpm1Coefficients[j]));
        const auto em1 = _mm256_fmadd_pd(scale, _mm256_mul_pd(p, r), _mm256_sub_pd(scale, one));
        const auto value = _mm256_div_pd(_mm256_loadu_pd(band.numerator.data() + i), em1);
        // Factoring C2/(lambda*T) changes x by at most six binary64
        // rounding units relative to the scalar expression. With x < 267
        // the relative sensitivity x/(1-exp(-x)) is below 268. Allow
        // 2^-41 for that amplification, n*log(2) error (< 1e-14),
        // polynomial evaluation, numerator factoring and scalar libm.
        const auto margin = _mm256_set1_pd(kWeightMargin);
        const auto lo = _mm256_cvtpd_ps(_mm256_fnmadd_pd(margin, value, value));
        const auto hi = _mm256_cvtpd_ps(_mm256_fmadd_pd(margin, value, value));
        certain =
            _mm_and_si128(certain, _mm_cmpeq_epi32(_mm_castps_si128(lo), _mm_castps_si128(hi)));
        _mm_storeu_ps(weights.data() + i, lo);
    }
    return _mm_movemask_epi8(certain) == 0xffff;
}

#ifdef __GNUC__
// Eight lanes use the same reduction, polynomial, and rounding guard.
// Use zero-masked conversions to avoid undefined passthrough lanes.
__attribute__((target("avx512f,avx2,fma"))) inline bool WideBandWeights(const PlanckBand& band,
                                                                        double kelvin,
                                                                        BandWeights& weights) {
    const auto one = _mm512_set1_pd(1.);
    const auto inverse = _mm512_set1_pd(1. / kelvin);
    const auto bias = _mm512_set1_pd(0x1.8p52);
    const auto margin = _mm512_set1_pd(kWeightMargin);
    auto certain = _mm256_set1_epi32(-1);
#pragma GCC unroll 4
    for (int i = 0; i < kBandNodes; i += 8) {
        const auto x = _mm512_mul_pd(inverse, _mm512_loadu_pd(band.exponent_kelvin.data() + i));
        const auto rounded = _mm512_fmadd_pd(x, _mm512_set1_pd(0x1.71547652b82fep+0), bias);
        const auto n = _mm512_sub_pd(rounded, bias);
        const auto r = _mm512_fnmadd_pd(n, _mm512_set1_pd(0x1.62e42fefa39efp-1), x);
        const auto scale = _mm512_castsi512_pd(_mm512_maskz_slli_epi64(
            0xff, _mm512_add_epi64(_mm512_castpd_si512(rounded), _mm512_set1_epi64(1023)), 52));
        auto p = _mm512_set1_pd(kExpm1Coefficients[12]);
#pragma GCC unroll 11
        for (int j = 11; j >= 1; --j)
            p = _mm512_fmadd_pd(p, r, _mm512_set1_pd(kExpm1Coefficients[j]));
        const auto em1 = _mm512_fmadd_pd(scale, _mm512_mul_pd(p, r), _mm512_sub_pd(scale, one));
        const auto value = _mm512_div_pd(_mm512_loadu_pd(band.numerator.data() + i), em1);
        const auto lo = _mm512_maskz_cvtpd_ps(0xff, _mm512_fnmadd_pd(margin, value, value));
        const auto hi = _mm512_maskz_cvtpd_ps(0xff, _mm512_fmadd_pd(margin, value, value));
        certain = _mm256_and_si256(
            certain, _mm256_cmpeq_epi32(_mm256_castps_si256(lo), _mm256_castps_si256(hi)));
        _mm256_storeu_ps(weights.data() + i, lo);
    }
    return _mm256_movemask_epi8(certain) == -1;
}
#endif
#endif

inline bool TryPackedPlanckBand(const PlanckBand& band, double kelvin, BandWeights& weights) {
#ifdef SIRIUS_PACK_PLANCK
#undef SIRIUS_PACK_PLANCK
    if (!(kelvin > 0 && kelvin <= 1e9) || _MM_GET_ROUNDING_MODE() != _MM_ROUND_NEAREST)
        return false;
    if (kelvin < 140) {
        // Even combining the largest numerator (380 nm) and smallest
        // exponent (780 nm) gives < 1.3e-49, below half a binary32 subnormal.
        weights.fill(0);
        return true;
    }
#ifdef __GNUC__
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) return false;
    if (__builtin_cpu_supports("avx512f")) return WideBandWeights(band, kelvin, weights);
#else
    if (!sirius::core::detail::CanPackVariations()) return false;
#endif
    return PackedBandWeights(band, kelvin, weights);
#else
    (void)band;
    (void)kelvin;
    (void)weights;
    return false;
#endif
}
}  // namespace detail

}  // namespace sirius::core::spectral

#undef SIRIUS_PLANCK_ENTRY
