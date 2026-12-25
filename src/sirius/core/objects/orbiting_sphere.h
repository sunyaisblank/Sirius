#pragma once

// A small rigid sphere on a circular equatorial Kerr geodesic.
//
// Physical model: the centre follows the exact geodesic, and the surface is at
// rest in the frame co-rotating with it. The body is a test body; its own
// gravity is not included. Approximation: the surface is the sphere of proper
// radius R in second-order normal coordinates of the co-rotating rest space
// (Landau & Lifshitz, The Classical Theory of Fields, section 84), so its shape
// error is of order R^2 times the local curvature. Tides do not deform it.
//
// Lengths and times are in units of M (G = c = 1), angles are in radians and
// the chart is ingoing Kerr-Schild Cartesian unless a name says otherwise.

#include "sirius/base/error.h"
#include "sirius/core/constants.h"
#include "sirius/core/dual_number.h"
#include "sirius/core/kerr_orbits.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include <utility>

namespace sirius::core::objects {

using Vector = std::array<double, 3>;
using Matrix = std::array<Vector, 3>;

[[nodiscard]] inline double Dot(const Vector& a, const Vector& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// SI size of one unit of M for a hole of the stated mass.
struct HoleScale {
    double mass_solar;

    [[nodiscard]] double MetresPerM() const {
        using namespace constants::physical;
        return mass_solar * kGmSun / (kSpeedOfLight * kSpeedOfLight);
    }
    [[nodiscard]] double SecondsPerM() const {
        return MetresPerM() / constants::physical::kSpeedOfLight;
    }
    [[nodiscard]] double RadiusFromKilometres(double kilometres) const {
        return 1000 * kilometres / MetresPerM();
    }
    // Rate of a body whose noon-to-noon day, with the hole overhead at noon,
    // lasts the given hours on its own clock. Negative hours turn westwards.
    [[nodiscard]] double RotationFromDay(double hours) const {
        return 2 * std::numbers::pi * SecondsPerM() / (3600 * hours);
    }
};

struct OrbitingSphere {
    double orbit_radius;  // Boyer-Lindquist r of the centre.
    double azimuth;       // atan2(y, x) of the centre at the epoch, as for disk spots.
    double radius;        // Proper radius of the surface.
    double epoch = 0;     // Ingoing Kerr-Schild time.
    // Eastward turning rate per unit of the body's proper time, about the orbit
    // normal and relative to the direction of the hole. Zero is tidally locked.
    double rotation_rate = 0;
    double central_longitude = 0;  // Longitude facing the hole at the epoch.
};

struct SurfaceCoordinates {
    double longitude;  // East positive, in [-pi, pi].
    double latitude;   // North, along +z, positive.

    // Equirectangular texture position with north at v = 0 and east to the
    // right as seen from outside.
    [[nodiscard]] double U() const { return .5 + longitude / (2 * std::numbers::pi); }
    [[nodiscard]] double V() const { return .5 - latitude / std::numbers::pi; }
};

// The geometry of one sphere in the chart that co-rotates with its orbit. The
// orbit is a symmetry of Kerr, so every member is constant in time. The centre
// lies on the +x axis of this chart. Rest-frame components are ordered radially
// outwards, along the orbit and north.
class SphereFrame {
  public:
    [[nodiscard]] static base::Expected<SphereFrame> Create(const OrbitingSphere& body,
                                                            double spin);

    [[nodiscard]] const OrbitingSphere& Body() const { return body_; }
    [[nodiscard]] double Spin() const { return spin_; }
    [[nodiscard]] double AngularVelocity() const { return omega_; }
    // dt/dtau of the centre.
    [[nodiscard]] double TimeComponent() const { return time_component_; }
    [[nodiscard]] double CentreDistance() const { return centre_; }
    // Coordinate ball around the centre that encloses the surface, and the
    // Boyer-Lindquist radii that enclose the ball.
    [[nodiscard]] double Reach() const { return reach_; }
    [[nodiscard]] double MinimumRadius() const { return minimum_radius_; }
    [[nodiscard]] double MaximumRadius() const { return maximum_radius_; }
    // Within this coordinate distance the rest-frame map cannot fold back.
    [[nodiscard]] double MapRange() const { return map_range_; }
    // Causal curves obey |dx/dt| <= 1 in this chart, since the metric is flat
    // plus a non-negative square. A ray therefore approaches the moving centre
    // no faster than this.
    [[nodiscard]] double ClosingSpeed() const { return 1 + omega_ * centre_; }

    // Azimuth of the centre at an ingoing Kerr-Schild time.
    [[nodiscard]] double Azimuth(double time) const {
        return std::remainder(body_.azimuth + omega_ * (time - body_.epoch), 2 * std::numbers::pi);
    }

    // The second-order part of the normal coordinates, Gamma^i_jk p^j q^k.
    template <class T>
    [[nodiscard]] std::array<T, 3> Connect(const std::array<T, 3>& p,
                                           const std::array<T, 3>& q) const {
        std::array<T, 3> result{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    if (connection_[i][j][k] != 0)
                        result[i] = result[i] + connection_[i][j][k] * (p[j] * q[k]);
        return result;
    }

    template <class T>
    [[nodiscard]] std::array<T, 3> ToRest(const std::array<T, 3>& v) const {
        return {axes_[0][0] * v[0], axes_[1][0] * v[0] + axes_[1][1] * v[1], axes_[2][2] * v[2]};
    }

    // Rest-frame position of a co-rotating offset from the centre. The surface
    // is where its length equals the proper radius.
    [[nodiscard]] Vector RestPosition(const Vector& offset) const {
        const auto bend = Connect(offset, offset);
        return ToRest(
            Vector{offset[0] + .5 * bend[0], offset[1] + .5 * bend[1], offset[2] + .5 * bend[2]});
    }

    // Texture coordinates of a rest-frame direction at an ingoing time.
    [[nodiscard]] SurfaceCoordinates SurfaceAt(const Vector& normal, double time) const {
        const double proper_time = (time - body_.epoch) / time_component_;
        // Longitude is counted from the direction of the hole.
        const double local = std::atan2(-normal[1], -normal[0]);
        return {std::remainder(local + body_.central_longitude - body_.rotation_rate * proper_time,
                               2 * std::numbers::pi),
                std::asin(std::clamp(normal[2], -1., 1.))};
    }

  private:
    SphereFrame() = default;

    OrbitingSphere body_{};
    double spin_ = 0, omega_ = 0, time_component_ = 0, centre_ = 0;
    double reach_ = 0, minimum_radius_ = 0, maximum_radius_ = 0, map_range_ = 0;
    Matrix axes_{};
    std::array<Matrix, 3> connection_{};
};

namespace detail {

using Scalar = Dual<double>;

struct RestSpace {
    std::array<std::array<Scalar, 3>, 3> metric;
    Scalar time_time;
};

// Rest-space metric h_ij = g_ij - g_ti g_tj / g_tt of observers fixed in the
// chart rotating at omega, from g = eta + H l l with l = (1, n) (Kerr-Schild).
[[nodiscard]] inline RestSpace CoRotatingRestSpace(const std::array<Scalar, 3>& y, double spin,
                                                   double omega) {
    const double aa = spin * spin;
    const Scalar one(1.0);
    const Scalar d = y[0] * y[0] + y[1] * y[1] + y[2] * y[2] - Scalar(aa);
    const Scalar r2 = 0.5 * (d + sqrt(d * d + (4 * aa) * (y[2] * y[2])));
    const Scalar r = sqrt(r2);
    const Scalar scale = one / (r2 + Scalar(aa));
    const std::array<Scalar, 3> n{(r * y[0] + spin * y[1]) * scale,
                                  (r * y[1] - spin * y[0]) * scale, y[2] / r};
    const Scalar h = 2.0 * (r2 * r) / (r2 * r2 + aa * (y[2] * y[2]));
    const Scalar drag = one + omega * (n[1] * y[0] - n[0] * y[1]);
    const std::array<Scalar, 3> shift{h * drag * n[0] - omega * y[1],
                                      h * drag * n[1] + omega * y[0], h * drag * n[2]};
    RestSpace space;
    space.time_time = h * drag * drag + (omega * omega) * (y[0] * y[0] + y[1] * y[1]) - one;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            space.metric[i][j] = Scalar(i == j ? 1.0 : 0.0) + h * n[i] * n[j] -
                                 shift[i] * shift[j] / space.time_time;
    return space;
}

}  // namespace detail

inline base::Expected<SphereFrame> SphereFrame::Create(const OrbitingSphere& body, double spin) {
    const auto reject = [](std::string reason) {
        return std::unexpected(
            base::Error(base::ErrorDomain::kPhysics, "orbiting sphere", std::move(reason)));
    };
    if (!(std::abs(spin) <= .998)) return reject("spin a/M must lie within +/-0.998");
    if (!(std::isfinite(body.orbit_radius) && std::isfinite(body.azimuth) &&
          std::isfinite(body.epoch) && std::isfinite(body.rotation_rate) &&
          std::isfinite(body.central_longitude)))
        return reject("orbit and rotation values must be finite");
    const auto isco = relativity::TryKerrIscoRadius(1, spin);
    if (!isco || !(body.orbit_radius >= *isco))
        return reject("no stable circular orbit exists inside the ISCO");
    const auto omega = relativity::TryKerrCircularOrbitAngularVelocity(1, spin, body.orbit_radius);
    if (!omega) return reject("the circular orbit has no angular velocity");
    // Rays carry a relative position error near 1e-12, so a smaller body would
    // have an unresolved surface.
    if (!(body.radius >= 1e-8 * body.orbit_radius && std::isfinite(body.radius)))
        return reject("the radius is below 1e-8 of the orbit radius");
    if (!(std::abs(body.rotation_rate) * body.radius < 1))
        return reject("the equator would turn faster than light");

    SphereFrame frame;
    frame.body_ = body;
    frame.spin_ = spin;
    frame.omega_ = *omega;
    frame.centre_ = std::hypot(body.orbit_radius, spin);
    Matrix h{};
    std::array<Matrix, 3> derivative{};
    for (int axis = 0; axis < 3; ++axis) {
        std::array<detail::Scalar, 3> y{frame.centre_, 0.0, 0.0};
        y[axis].dual = 1;
        const auto space = detail::CoRotatingRestSpace(y, spin, *omega);
        if (!(space.time_time.real < 0)) return reject("the orbit is not timelike");
        frame.time_component_ = 1 / std::sqrt(-space.time_time.real);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                h[i][j] = space.metric[i][j].real;
                derivative[axis][i][j] = space.metric[i][j].dual;
            }
    }
    // Reflection in the equator removes h_xz and h_yz at the centre.
    const double determinant = h[0][0] * h[1][1] - h[0][1] * h[0][1];
    if (!(determinant > 0 && h[1][1] > 0 && h[2][2] > 0))
        return reject("the rest space is not regular");
    Matrix inverse{};
    inverse[0][0] = h[1][1] / determinant;
    inverse[1][1] = h[0][0] / determinant;
    inverse[0][1] = inverse[1][0] = -h[0][1] / determinant;
    inverse[2][2] = 1 / h[2][2];
    // Rows are the unit one-forms along dr, the orbit and z. The orbit direction
    // is the y axis here, and dr is orthogonal to it.
    frame.axes_[0][0] = 1 / std::sqrt(inverse[0][0]);
    frame.axes_[1][0] = h[0][1] / std::sqrt(h[1][1]);
    frame.axes_[1][1] = std::sqrt(h[1][1]);
    frame.axes_[2][2] = std::sqrt(h[2][2]);
    double norm = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) {
                double sum = 0;
                for (int l = 0; l < 3; ++l)
                    sum += .5 * inverse[i][l] *
                           (derivative[j][l][k] + derivative[k][l][j] - derivative[l][j][k]);
                frame.connection_[i][j][k] = sum;
                norm += sum * sum;
            }
    norm = std::sqrt(norm);
    // |X| >= s (|d| - norm |d|^2 / 2) for a coordinate offset d, where s^2 is
    // the least eigenvalue of h. Its smaller root bounds the surface, and the
    // right-hand side increases up to |d| = 1 / norm.
    const double least = std::sqrt(
        std::min(h[2][2], .5 * (h[0][0] + h[1][1] - std::hypot(h[0][0] - h[1][1], 2 * h[0][1]))));
    const double fold = 1 - 2 * norm * body.radius / least;
    if (!(fold > .5)) return reject("the sphere is too large for a local rest frame on this orbit");
    frame.map_range_ = 1 / norm;
    frame.reach_ = 2 * body.radius / (least * (1 + std::sqrt(fold)));
    // |x|^2 = r^2 + a^2 sin^2(theta) lies between r^2 and r^2 + a^2.
    const double closest = frame.centre_ - frame.reach_;
    const double horizon = 1 + std::sqrt(1 - spin * spin);
    if (!(closest > std::hypot(horizon, spin))) return reject("the sphere would reach the horizon");
    frame.minimum_radius_ = std::sqrt(closest * closest - spin * spin);
    frame.maximum_radius_ = frame.centre_ + frame.reach_;
    return frame;
}

}  // namespace sirius::core::objects
