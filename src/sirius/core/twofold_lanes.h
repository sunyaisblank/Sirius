#pragma once

#include "sirius/core/twofold.h"

// The Linux GCC CPU build disables implicit contraction. Keep both
// instructions and vector ABI local to explicitly targeted functions.
#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
#include <immintrin.h>

#include <array>
#define SIRIUS_PACK_VARIATIONS
namespace sirius::core::detail {
inline bool CanPackVariations() {
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
}

// One lane per independent contraction. No horizontal reductions:
// contractions visit the same components in the same order as Twofold.
#define SIRIUS_PACKED __attribute__((target("avx2,fma"), optimize("fp-contract=off")))
struct TwofoldLanes {
    __m256d hi, lo;
    SIRIUS_PACKED static TwofoldLanes Load(const std::array<Twofold, 4>& values) {
        return {_mm256_setr_pd(values[0].hi, values[1].hi, values[2].hi, values[3].hi),
                _mm256_setr_pd(values[0].lo, values[1].lo, values[2].lo, values[3].lo)};
    }
    SIRIUS_PACKED std::array<Twofold, 4> Store() const {
        std::array<Twofold, 4> values;
        for (int i = 0; i < 4; ++i) {
            values[i].hi = hi[i];
            values[i].lo = lo[i];
        }
        return values;
    }

    // Match Twofold * double, including canonical zero tails and the
    // extended-product fallback for nonzero values that underflow.
    SIRIUS_PACKED TwofoldLanes Scaled(double factor) const {
        const auto zero = _mm256_setzero_pd();
        const auto b = _mm256_set1_pd(factor);
        const auto scaled = hi * b;
        const auto zeros = _mm256_and_pd(
            _mm256_cmp_pd(scaled, zero, _CMP_EQ_OQ),
            _mm256_or_pd(_mm256_cmp_pd(hi, zero, _CMP_EQ_OQ), _mm256_cmp_pd(b, zero, _CMP_EQ_OQ)));
        if (_mm256_movemask_pd(_mm256_or_pd(NormalProducts(scaled), zeros)) != 15)
            return ScalarScale(factor);
        if (factor == 0) return {zero, zero};
        const double magnitude = std::abs(factor);
        TwofoldLanes result;
        if (magnitude == 1) {
            result = {scaled, lo * b};
        } else if (magnitude == .5 || magnitude == 2) {
            const auto low = lo * b;
            result = {scaled, _mm256_andnot_pd(_mm256_cmp_pd(low, zero, _CMP_EQ_OQ), low)};
        } else {
            result = FastSum(scaled, _mm256_fmadd_pd(lo, b, _mm256_fmsub_pd(hi, b, scaled)));
        }
        return {_mm256_andnot_pd(zeros, result.hi), _mm256_andnot_pd(zeros, result.lo)};
    }
    SIRIUS_PACKED TwofoldLanes Halved() const { return Scaled(.5); }

  private:
    SIRIUS_PACKED __attribute__((noinline)) TwofoldLanes ScalarScale(double factor) const {
        auto values = Store();
        for (auto& v : values) v = v * factor;
        return Load(values);
    }
    SIRIUS_PACKED static __m256d NormalProducts(__m256d p) {
        const auto mag = _mm256_andnot_pd(_mm256_set1_pd(-0.), p);
        return _mm256_and_pd(
            _mm256_cmp_pd(mag, _mm256_set1_pd(Twofold::kProductMinimum), _CMP_GE_OQ),
            _mm256_cmp_pd(mag, _mm256_set1_pd(Twofold::kProductMaximum), _CMP_LE_OQ));
    }
    SIRIUS_PACKED static TwofoldLanes Sum(__m256d a, __m256d b) {
        const auto s = a + b, z = s - a;
        return {s, (a - (s - z)) + (b - z)};
    }
    SIRIUS_PACKED static TwofoldLanes FastSum(__m256d a, __m256d b) {
        const auto s = a + b;
        return {s, b - (s - a)};
    }
    SIRIUS_PACKED friend TwofoldLanes operator+(TwofoldLanes a, TwofoldLanes b) {
        const auto s = Sum(a.hi, b.hi), t = Sum(a.lo, b.lo);
        const auto v = FastSum(s.hi, s.lo + t.hi);
        TwofoldLanes result = FastSum(v.hi, t.lo + v.lo);
        // The scalar identity operation preserves even the sign of a
        // nonzero operand's zero tail. An exact cancellation returns +0.
        const auto zero = _mm256_setzero_pd();
        result.lo = _mm256_blendv_pd(result.lo, a.lo, _mm256_cmp_pd(b.hi, zero, _CMP_EQ_OQ));
        result.lo = _mm256_blendv_pd(result.lo, b.lo, _mm256_cmp_pd(a.hi, zero, _CMP_EQ_OQ));
        const auto cancelled = _mm256_cmp_pd(result.hi, zero, _CMP_EQ_OQ);
        return {_mm256_andnot_pd(cancelled, result.hi), _mm256_andnot_pd(cancelled, result.lo)};
    }
    SIRIUS_PACKED friend TwofoldLanes operator-(TwofoldLanes a, TwofoldLanes b) {
        return a + TwofoldLanes{-b.hi, -b.lo};
    }
    SIRIUS_PACKED friend TwofoldLanes operator*(Twofold a, TwofoldLanes b) {
        const auto ah = _mm256_set1_pd(a.hi);
        const auto p = ah * b.hi;
        const auto normal = NormalProducts(p);
        // A stationary derivative can be identically zero in just one lane.
        // Require a zero input as well as a zero product so underflow and
        // nonfinite operands still take the full scalar path.
        const auto zero = _mm256_setzero_pd();
        const auto exact_zero = _mm256_and_pd(_mm256_cmp_pd(p, zero, _CMP_EQ_OQ),
                                              _mm256_or_pd(_mm256_cmp_pd(ah, zero, _CMP_EQ_OQ),
                                                           _mm256_cmp_pd(b.hi, zero, _CMP_EQ_OQ)));
        if (_mm256_movemask_pd(_mm256_or_pd(normal, exact_zero)) != 15) return ScalarProduct(a, b);
        if (a.hi == 0) return {zero, zero};
        auto result = GuardedProduct(a, b, p);
        return {_mm256_andnot_pd(exact_zero, result.hi), _mm256_andnot_pd(exact_zero, result.lo)};
    }
    SIRIUS_PACKED static TwofoldLanes GuardedProduct(Twofold a, TwofoldLanes b, __m256d p) {
        const auto ah = _mm256_set1_pd(a.hi), al = _mm256_set1_pd(a.lo);
        // Match the single-rounding cross term for one-limb inputs.
        // With two full inputs, retain the separate cross-term rounding
        // and the low-low residual, including sparse cancellation.
        const auto e = _mm256_fmsub_pd(ah, b.hi, p);
        if (a.lo == 0) return FastSum(p, _mm256_fmadd_pd(ah, b.lo, e));
        const auto cross = ah * b.lo + al * b.hi;
        const auto both = _mm256_fmadd_pd(al, b.lo, e + cross);
        const auto single = _mm256_fmadd_pd(al, b.hi, e);
        return FastSum(p, _mm256_blendv_pd(both, single,
                                           _mm256_cmp_pd(b.lo, _mm256_setzero_pd(), _CMP_EQ_OQ)));
    }
    SIRIUS_PACKED __attribute__((noinline)) static TwofoldLanes ScalarProduct(Twofold a,
                                                                              TwofoldLanes b) {
        TwofoldLanes result{};
        for (int k = 0; k < 4; ++k) {
            Twofold v;
            v.hi = b.hi[k];
            v.lo = b.lo[k];
            const auto p = a * v;
            result.hi[k] = p.hi;
            result.lo[k] = p.lo;
        }
        return result;
    }
};

#undef SIRIUS_PACKED
}  // namespace sirius::core::detail
#endif
