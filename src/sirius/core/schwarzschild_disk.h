#pragma once

#include "sirius/core/schwarzschild_sky.h"

#include <numbers>

namespace sirius::core::relativity {

struct SchwarzschildDiskEvent {
    Vec4 position{};
    Vec4 tangent{};
    bool hit = false;
};

namespace schwarzschild_detail {

// u = M/r, v = du/dphi, in the fixed plane of the ray. Advance the
// Binet equation u'' = 3u²-u through a turn without changing roots.
// The coefficients already include powers of the angular step.
struct Orbit {
    double u, v, integral = 0;

    bool Advance(double step, double b) {
        constexpr int order = 18;
        std::array<double, order + 1> a{}, inv{};
        a[0] = u;
        a[1] = v * step;
        for (int k = 0; k <= order - 2; ++k) {
            double square = 0;
            for (int j = 0; j <= k; ++j) square += a[j] * a[k - j];
            a[k + 2] = step * step * (3 * square - a[k]) / ((k + 1) * (k + 2));
        }
        // For w = dr/dlambda / E = -b v, remove the two asymptotic
        // primitives from Schwarzschild time before integration.
        // d(t_S/M + w/u + 2 atanh(w))/dphi = -b u - 6/[b(1-2u)].
        inv[0] = 1 / (1 - 2 * u);
        for (int k = 1; k <= order; ++k) {
            double product = 0;
            for (int j = 1; j <= k; ++j) product += a[j] * inv[k - j];
            inv[k] = 2 * product * inv[0];
        }
        if (!(std::abs(a[order]) + std::abs(a[order - 1]) + std::abs(inv[order]) +
                  std::abs(inv[order - 1]) <
              1e-13))
            return false;
        double next = 0, slope = 0, dt = 0;
        for (int k = order; k >= 0; --k) {
            next += a[k];
            slope += k * a[k];
            dt += (b * a[k] + 6 * inv[k] / b) / (k + 1);
        }
        u = next;
        v = slope / step;
        integral += step * dt;
        return u > 0 && u < .5 && std::isfinite(integral) &&
               std::abs(b * b * (v * v + u * u * (1 - 2 * u)) - 1) < 1e-10;
    }

    double Primitive(double b) const {
        const double w = -b * v;
        // asinh avoids loss of precision for nearly radial launches.
        return -w / u - 2 * std::asinh(w / (b * u * std::sqrt(1 - 2 * u))) +
               2 * std::log((1 - 2 * u) / u);
    }
};
}  // namespace schwarzschild_detail

// The supplied vacuum solution bounds the search at the finite outer
// sphere. A miss leaves that solution intact. A declined event requires
// the Cartesian tracer, including coplanar rays and ambiguous radial edges.
[[nodiscard]] inline std::optional<SchwarzschildDiskEvent> SchwarzschildFirstDisk(
    const Vec4& position, const Vec4& tangent, double mass, double inner, double outer,
    const SchwarzschildSky& sky) {
    const double r = std::hypot(position(1), position(2), position(3));
    if (!(mass > 0 && r > 3 * mass && inner > 3 * mass && outer > inner &&
          (sky.captured || (sky.sweep > 0 && std::isfinite(sky.sweep)))))
        return {};
    using Vector = SphericalSkyFrame::Vector;
    const Vector n{position(1) / r, position(2) / r, position(3) / r};
    const double radial = n[0] * tangent(1) + n[1] * tangent(2) + n[2] * tangent(3);
    const double u = mass / r;
    const double energy = 2 * u * radial - (1 - 2 * u) * tangent(0);
    Vector t;
    for (int i = 0; i < 3; ++i) t[i] = tangent(i + 1) - radial * n[i];
    const double transverse = std::hypot(t[0], t[1], t[2]);
    const double b = transverse / (energy * u);
    if (!(b > 1e-6 && std::isfinite(b))) return {};
    // Even a turning ray cannot reach the annulus beyond this impact.
    if (b > (outer / mass) / std::sqrt(1 - 2 * mass / outer) + 1e-8)
        return SchwarzschildDiskEvent{};
    for (double& x : t) x /= transverse;
    if (std::hypot(n[2], t[2]) < 1e-10) return {};
    // Plane crossings recur every pi, including the one at launch.
    constexpr double pi = std::numbers::pi;
    double node = std::atan2(-n[2], t[2]);
    if (node < 0) node += pi;
    if (std::abs(position(3)) < 1e-13) node = 0;
    schwarzschild_detail::Orbit orbit{u, -radial / (b * energy)};
    const double start = orbit.Primitive(b);
    double phi = 0;
    int steps = 0;
    for (int index = 0; index < 16; ++index, node += pi) {
        if (!sky.captured && node > sky.sweep) return SchwarzschildDiskEvent{};
        while (phi < node) {
            if (sky.captured && orbit.u > mass / inner) return SchwarzschildDiskEvent{};
            const double step = std::min({node - phi, .25, .04 * b});
            if (++steps > 256 || !orbit.Advance(step, b)) return {};
            phi += step;
        }
        const double radius = mass / orbit.u;
        if (std::min(std::abs(radius - inner), std::abs(radius - outer)) < 1e-8 * mass) return {};
        if (radius < inner || radius > outer) continue;
        const double cs = std::cos(node), sn = std::sin(node);
        const double w = -b * orbit.v;
        SchwarzschildDiskEvent result;
        result.position(0) = position(0) + mass * (orbit.Primitive(b) - start - orbit.integral);
        result.tangent(0) = energy * (2 * orbit.u * w - 1) / (1 - 2 * orbit.u);
        for (int i = 0; i < 3; ++i) {
            const double axis = cs * n[i] + sn * t[i];
            result.position(i + 1) = radius * axis;
            result.tangent(i + 1) = energy * (w * axis + b * orbit.u * (cs * t[i] - sn * n[i]));
        }
        if (!(std::isfinite(result.position(0)) && result.position(0) <= position(0))) return {};
        result.position(3) = 0;
        result.hit = true;
        return result;
    }
    return {};
}

}  // namespace sirius::core::relativity
