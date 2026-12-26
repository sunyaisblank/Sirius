#pragma once

#include "sirius/core/carlson.h"
#include "sirius/core/spherical_sky_frame.h"

#include <cmath>
#include <optional>

namespace sirius::core::relativity {

// Spatial escape data only. No coordinate time or transported beam is implied.
struct SchwarzschildSky {
    Vec4 position{};
    Vec4 direction{};
    double sweep = 0;
    bool captured = false;
};

// Past-directed ingoing Kerr-Schild launch, observer outside the photon sphere.
// b = L/(M E), q = b M/r. In the ray plane (dq/dphi)^2 = 1-q²+2q³/b.
// An inward ray with b > sqrt(27) turns at the smaller positive root.
[[nodiscard]] inline std::optional<SchwarzschildSky> SchwarzschildFiniteSky(const Vec4& position,
                                                                            const Vec4& tangent,
                                                                            double mass,
                                                                            double boundary) {
    const double r = std::hypot(position(1), position(2), position(3));
    if (!(mass > 0 && r > 3 * mass && boundary > r && std::isfinite(boundary) &&
          std::isfinite(position(0)) && tangent(0) < 0))
        return {};
    using Vector = SphericalSkyFrame::Vector;
    const Vector n{position(1) / r, position(2) / r, position(3) / r};
    const Vector v{tangent(1), tangent(2), tangent(3)};
    const auto cross = [](const Vector& a, const Vector& b) {
        return Vector{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                      a[0] * b[1] - a[1] * b[0]};
    };
    const auto normal = cross(n, v);
    const double h = 2 * mass / r;
    const double radial = n[0] * v[0] + n[1] * v[1] + n[2] * v[2];
    const double energy = h * radial - (1 - h) * tangent(0);
    const double transverse = std::hypot(normal[0], normal[1], normal[2]);
    if (!(energy > 0 && std::isfinite(energy))) return {};
    const double q = transverse / energy, w = radial / energy;
    if (!(std::abs(w * w + (1 - h) * q * q - 1) < 1e-11)) return {};
    const double b = q * (r / mass);
    const double critical = std::sqrt(27.);
    if (!(std::isfinite(b) && std::abs(b - critical) > 1e-7 * (r / mass))) return {};
    SchwarzschildSky sky;
    if (b < critical) {
        if (!(w < 0)) return {};
        sky.captured = true;
        return sky;
    }

    // Roots a < 0 < c < d. Recover the two small roots by factoring
    // out d so the weak-field limit never subtracts two large numbers.
    const double d = b * (.5 + std::cos((2. / 3) * std::asin(critical / b))) / 3;
    const double p = .5 * (b / d) / d;
    const double c = .5 * (std::sqrt(p * p + 2 * (b / d)) + p), a = p - c;
    const double end = q * (r / boundary);
    if (!(end < q && end < c && q < d && d > c && transverse > 0)) return {};
    // Integral from x to c. Set t²=c-q, then scale Carlson's R_F
    // arguments by (d-c)/(d-x) so its largest argument is one.
    const auto leg = [&](double x, double gap) {
        const double scale = (d - c) / (d - x);
        return std::sqrt((2 * (b / (d - x))) * (gap / (c - a))) *
               CarlsonRFUnit(scale * ((x - a) / (c - a)), scale);
    };
    // Use the radial first integral for the small gap at grazing launch.
    const double start_gap = (.5 * b / (d - q)) * w * w / (q - a);
    const double sweep = leg(end, c - end) - std::copysign(leg(q, start_gap), w);
    if (!std::isfinite(sweep)) return {};
    sky.sweep = sweep;
    const auto along = cross(normal, n);
    const double cs = std::cos(sweep), sn = std::sin(sweep);
    const double H = 2 * mass / boundary;
    const double dr = std::sqrt(1 - (1 - H) * end * end);
    // Project the outgoing ray into the public ingoing Eulerian frame.
    // For unit Killing energy k^t = (H dr - 1)/(1-H).
    const double frequency = (1 - H * dr) / ((1 - H) * std::sqrt(1 + H));
    const double projected = (dr - H) / ((1 - H) * (1 + H));
    Vector axis, ray;
    for (int i = 0; i < 3; ++i) {
        const double t = along[i] / transverse;
        axis[i] = cs * n[i] + sn * t;
        sky.position(i + 1) = boundary * axis[i];
        ray[i] = (projected * axis[i] + end * (cs * t - sn * n[i])) / frequency;
    }
    sky.direction = SphericalSkyFrame::LocalDirection(axis, H, ray);
    for (int i = 1; i <= 3; ++i)
        if (!std::isfinite(sky.direction(i))) return {};
    return sky;
}

}  // namespace sirius::core::relativity
