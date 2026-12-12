#pragma once

#include "sirius/core/metrics/morris_thorne_family.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>

namespace sirius::core::relativity {

// An endpoint direction only. The Cartesian tracer remains responsible for
// requests that need a trajectory, travel time or transported variations.
struct EllisSky {
    Vec4 direction{};
    bool opposite = false;
};

namespace ellis_detail {

// Carlson's symmetric first integral R_F(x,y,1), 0 <= x,y <= 1.
// Duplication leaves the integral invariant. At small relative spread,
// integrate the Taylor expansion about the common mean through cubic order.
// The omitted terms are O(spread^4); the cutoff puts them below 1e-16.
inline double SymmetricFirst(double x, double y) {
    double z = 1;
    for (int i = 0; i < 24; ++i) {
        const double mean = (x + y + z) / 3;
        if (z - std::min(x, y) < 0.00008 * mean) {
            const double a = (mean - x) / mean, b = (mean - y) / mean, c = (mean - z) / mean;
            return (1 - (a * b + b * c + c * a) / 10 + a * b * c / 14) / std::sqrt(mean);
        }
        const double sx = std::sqrt(x), sy = std::sqrt(y);
        const double lambda = sx * sy + (sx + sy) * std::sqrt(z);
        x = (x + lambda) / 4;
        y = (y + lambda) / 4;
        z = (z + lambda) / 4;
    }
    return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace ellis_detail

// Exact separated null geodesic of the zero-tidal Ellis metric. With
// areal radius R, impact parameter h and u=1/R, each monotone leg obeys
// |d phi| = h |du| / sqrt((1-b0^2 u^2)(1-h^2 u^2)). Evaluate its primitive
// from u=0 at both finite endpoints. The sky itself is never moved to infinity.
[[nodiscard]] inline std::optional<EllisSky> EllisFiniteSky(const Vec4& position,
                                                            const Vec4& tangent, double b0,
                                                            double escape_rho) {
    const double rho = std::hypot(position(1), position(2), position(3));
    const double speed = std::hypot(tangent(1), tangent(2), tangent(3));
    if (!(b0 >= kMinMorrisThorneThroatRadius && b0 <= kMaxMorrisThorneThroatRadius &&
          rho > b0 / 2 && rho < escape_rho && std::isfinite(escape_rho) &&
          std::isfinite(position(0)) && tangent(0) < 0 && speed > 0))
        return {};
    const double radius = EllisArealRadiusFromIsotropic(b0, rho);
    const double far = EllisArealRadiusFromIsotropic(b0, escape_rho);
    if (!(std::abs((radius / rho) * speed / -tangent(0) - 1) < 1e-11 && far > radius)) return {};

    std::array<double, 3> n, v;
    for (int i = 0; i < 3; ++i) {
        n[i] = position(i + 1) / rho;
        v[i] = tangent(i + 1) / speed;
    }
    const auto cross = [](const auto& a, const auto& b) {
        return std::array{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                          a[0] * b[1] - a[1] * b[0]};
    };
    const auto normal = cross(n, v);
    const double sine = std::hypot(normal[0], normal[1], normal[2]);
    const double cosine = n[0] * v[0] + n[1] * v[1] + n[2] * v[2];
    const double h = radius * sine;
    // The inward integral diverges logarithmically at h=b0. Do not turn
    // roundoff in the launch into a sheet decision or a large angular error.
    if (cosine < 0 && std::abs(h - b0) <= 1e-7 * radius) return {};
    EllisSky result;
    result.opposite = cosine < 0 && h < b0;
    if (sine == 0) {
        for (int i = 0; i < 3; ++i) result.direction(i + 1) = n[i];
        return result;
    }

    const double l = EllisProperRadialDistanceFromIsotropic(b0, rho) / radius;
    const double start = sine * ellis_detail::SymmetricFirst(l * l, cosine * cosine);
    const double exit_sine = h / far;
    if (!(exit_sine < 1)) return {};
    const double end = exit_sine * ellis_detail::SymmetricFirst(1 - (b0 / far) * (b0 / far),
                                                                1 - exit_sine * exit_sine);
    double sweep = start - end;
    if (cosine < 0) {
        // A reflected ray reaches R=h. A transmitted ray reaches R=b0.
        // Both legs meet at the same upper integration limit.
        const double limit = std::max(h, b0);
        const double complement = (std::abs(h - b0) / limit) * ((h + b0) / limit);
        const double half = (h / limit) * ellis_detail::SymmetricFirst(0, complement);
        sweep = 2 * half - start - end;
    }
    // In the second chart the inversion flips the radial component and
    // preserves the tangential one. Both terminal rays are therefore
    // outward at the same areal radius and make angle asin(h/R) with n_end.
    const double angle = sweep + std::asin(exit_sine);
    if (!std::isfinite(angle)) return {};
    const auto along = cross(normal, n);
    const double radial = std::cos(angle), transverse = std::sin(angle) / sine;
    for (int i = 0; i < 3; ++i) result.direction(i + 1) = radial * n[i] + transverse * along[i];
    return result;
}

}  // namespace sirius::core::relativity
