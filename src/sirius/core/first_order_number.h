#pragma once

#include <array>
#include <cmath>

// Specialize the explicit fused residuals in retained Cartesian jets on
// capable CPUs. Keep the ordinary expression contraction policy unchanged.
#if defined(__GNUC__) && !defined(__clang__) && defined(__linux__) && defined(__x86_64__)
#define SIRIUS_JET_FMA __attribute__((target_clones("fma", "default"), optimize("fp-contract=off")))
#else
#define SIRIUS_JET_FMA
#endif

namespace sirius::core {

// Differentiate three Cartesian coordinates while retaining the arithmetic
// precision of Scalar in both the value and its gradient.
template <typename Scalar>
struct FirstOrder3 {
    Scalar value;
    std::array<Scalar, 3> gradient{};

    FirstOrder3(Scalar scalar = 0) : value(scalar) {}
    static FirstOrder3 Variable(Scalar scalar, int axis) {
        FirstOrder3 result(scalar);
        result.gradient[axis] = 1;
        return result;
    }
    friend FirstOrder3 operator+(const FirstOrder3& a, const FirstOrder3& b) {
        FirstOrder3 result(a.value + b.value);
        for (int i = 0; i < 3; ++i) result.gradient[i] = a.gradient[i] + b.gradient[i];
        return result;
    }
    friend FirstOrder3 operator-(const FirstOrder3& a, const FirstOrder3& b) {
        FirstOrder3 result(a.value - b.value);
        for (int i = 0; i < 3; ++i) result.gradient[i] = a.gradient[i] - b.gradient[i];
        return result;
    }
    friend SIRIUS_JET_FMA FirstOrder3 operator*(const FirstOrder3& a, const FirstOrder3& b) {
        FirstOrder3 result(a.value * b.value);
        for (int i = 0; i < 3; ++i)
            result.gradient[i] = a.gradient[i] * b.value + a.value * b.gradient[i];
        return result;
    }
    friend SIRIUS_JET_FMA FirstOrder3 operator/(const FirstOrder3& a, const FirstOrder3& b) {
        FirstOrder3 result(a.value / b.value);
        for (int i = 0; i < 3; ++i)
            result.gradient[i] = (a.gradient[i] - result.value * b.gradient[i]) / b.value;
        return result;
    }
    friend SIRIUS_JET_FMA FirstOrder3 sqrt(const FirstOrder3& a) {
        using std::sqrt;
        FirstOrder3 result(sqrt(a.value));
        for (int i = 0; i < 3; ++i) result.gradient[i] = a.gradient[i] / (result.value * Scalar(2));
        return result;
    }
};

}  // namespace sirius::core

#undef SIRIUS_JET_FMA
