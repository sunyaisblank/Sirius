#pragma once
#include <bit>
#include <cmath>
#include <cstdint>

#if defined(_MSC_VER)
#define SIRIUS_TWOFOLD_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
#define SIRIUS_TWOFOLD_INLINE inline __attribute__((always_inline))
#else
#define SIRIUS_TWOFOLD_INLINE inline
#endif

namespace sirius::core {
// A normalized sum of two binary64 values. Error-free sums/products retain
// arithmetic lost when large coordinate terms cancel into small covariant
// variations. This is extra working precision, not an interval enclosure.
// Operations require ordinary IEEE arithmetic (no reassociation/fast-math);
// callers reject nonfinite results before publishing a physical state.
struct Twofold {
    static constexpr double kProductMinimum = 0x1p-900;
    static constexpr double kProductMaximum = 0x1p900;
    double hi = 0, lo = 0;
    Twofold(double value = 0) : hi(value) {}
    // Establish the normalized representation once, including a leading zero.
    Twofold(double high, double low) { *this = Sum(high, low); }

  private:
    struct RawTag {};
    Twofold(RawTag, double high, double low) : hi(high), lo(low) {}
    static SIRIUS_TWOFOLD_INLINE Twofold Raw(double high, double low) {
        return {RawTag{}, high, low};
    }

  public:
    double Rounded() const { return hi + lo; }
    static SIRIUS_TWOFOLD_INLINE Twofold Sum(double a, double b) {
        const double s = a + b, z = s - a;
        return Raw(s, (a - (s - z)) + (b - z));
    }
    static SIRIUS_TWOFOLD_INLINE Twofold Product(double a, double b) {
        const double p = a * b;
        // Exact zero factors have no residual. Keep the signed high zero and
        // avoid an FMA call for the many zero metric/variation coefficients.
        // Nonzero factors that underflow, and nonfinite products, still use
        // the error-free transform below.
        if (p == 0 && (a == 0 || b == 0)) return Raw(p, 0);
        return Raw(p, std::fma(a, b, -p));
    }

  private:
    static SIRIUS_TWOFOLD_INLINE Twofold FastSum(double a, double b) {
        const double s = a + b;
        const double e = b - (s - a);
        return Raw(s, e);
    }
    // The short product keeps its leading error-free transform away from
    // overflow and underflow. Extreme products retain the general fallback.
    static bool ProductRange(double p) {
        // Positive IEEE binary64 encodings are ordered by magnitude. The
        // unsigned subtraction also excludes zero, subnormals and NaNs.
        constexpr auto low = std::bit_cast<std::uint64_t>(kProductMinimum);
        constexpr auto high = std::bit_cast<std::uint64_t>(kProductMaximum);
        const auto magnitude = std::bit_cast<std::uint64_t>(p) & 0x7fffffffffffffffULL;
        return magnitude - low <= high - low;
    }

    // Keep the exceptional four-product path out of the inlined stage
    // contractions. Its independently rounded terms cover extreme scales.
    static Twofold ExtendedProduct(Twofold a, Twofold b) {
        return (Product(a.hi, b.hi) + Product(a.hi, b.lo)) +
               (Product(a.lo, b.hi) + Product(a.lo, b.lo));
    }

  public:
    // Accurate double-word addition: Joldes, Muller and Popescu (2017),
    // Algorithm 5. Renormalize both the high and low error-free sums.
    friend SIRIUS_TWOFOLD_INLINE Twofold operator+(Twofold a, Twofold b) {
        if (a.hi == 0 && std::isfinite(b.hi)) return b.hi == 0 ? Twofold{} : b;
        if (b.hi == 0 && std::isfinite(a.hi)) return a;
        const auto s = Sum(a.hi, b.hi), t = Sum(a.lo, b.lo);
        const auto v = FastSum(s.hi, s.lo + t.hi);
        // Only the published sum needs canonical zero. Guarded products
        // have a nonzero normal leading limb and cannot cancel it.
        const auto result = FastSum(v.hi, t.lo + v.lo);
        if (result.hi == 0 && result.lo == 0) return {};
        return result;
    }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator-(Twofold a) { return Raw(-a.hi, -a.lo); }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator-(Twofold a, Twofold b) { return a + -b; }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator*(Twofold a, Twofold b) {
        const double high = a.hi * b.hi;
        if (ProductRange(high)) {
            // A nonzero normal product proves both factors finite and
            // nonzero. Only the fallback needs the signed-zero checks.
            const auto leading = Raw(high, std::fma(a.hi, b.hi, -high));
            if (a.lo == 0 && b.lo == 0) return leading;
            if (a.lo == 0) return FastSum(leading.hi, std::fma(a.hi, b.lo, leading.lo));
            if (b.lo == 0) return FastSum(leading.hi, std::fma(a.lo, b.hi, leading.lo));
            // Keep the low*low term even when the two cross terms cancel:
            // sparse limbs can carry a represented tail far below 106 bits.
            const double cross = a.hi * b.lo + a.lo * b.hi;
            return FastSum(leading.hi, std::fma(a.lo, b.lo, leading.lo + cross));
        }
        if (high == 0 && (a.hi == 0 || b.hi == 0)) return {};
        return ExtendedProduct(a, b);
    }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator*(Twofold a, double b) {
        const double scaled = a.hi * b;
        if (ProductRange(scaled)) {
            const double magnitude = std::abs(b);
            if (magnitude == 1) return b == 1 ? a : -a;
            if (magnitude == .5 || magnitude == 2) {
                const double low = a.lo * b;
                return Raw(scaled, low == 0 ? 0 : low);
            }
            return FastSum(scaled, std::fma(a.lo, b, std::fma(a.hi, b, -scaled)));
        }
        if ((a.hi == 0 || b == 0) && std::isfinite(a.hi) && std::isfinite(b)) return {};
        if (b == 1 && std::isfinite(a.hi)) return a;
        if (b == -1 && std::isfinite(a.hi)) return -a;
        return Product(a.hi, b) + Product(a.lo, b);
    }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator*(double a, Twofold b) { return b * a; }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator/(Twofold a, Twofold b) {
        Twofold q(a.hi / b.hi);
        const auto residual = a - b * q;
        return q + Twofold(residual.Rounded() / b.hi);
    }
    friend SIRIUS_TWOFOLD_INLINE Twofold operator/(Twofold a, double b) {
        const Twofold q(a.hi / b);
        const auto residual = a - q * b;
        return q + Twofold(residual.Rounded() / b);
    }
    SIRIUS_TWOFOLD_INLINE Twofold& operator+=(Twofold b) { return *this = *this + b; }
    SIRIUS_TWOFOLD_INLINE Twofold& operator-=(Twofold b) { return *this = *this - b; }
};

inline Twofold sqrt(Twofold value) {
    const Twofold initial(std::sqrt(value.Rounded()));
    if (initial.hi == 0.0 && value.hi == 0.0 && value.lo == 0.0) return initial;
    return initial + (value - initial * initial) / (initial * 2.0);
}
}  // namespace sirius::core

#undef SIRIUS_TWOFOLD_INLINE
