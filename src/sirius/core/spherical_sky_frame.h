#pragma once

#include "sirius/core/camera.h"
#include "sirius/core/metrics/kerr_schild_family.h"

#include <array>
#include <cmath>
#include <optional>

namespace sirius::core::relativity {

// In spherical Kerr-Schild coordinates the spatial metric is I + h n n^T,
// h = 2M/r - Q²/r² + Lambda r²/3. Store the radial axis and the spatial ray in chart coordinates.
// Both rotate as ordinary vectors. The symmetric sky axes use the metric's
// inverse square root at the rotated escape event, so the local sky direction
// rotates with them.
struct SphericalSkyFrame {
    using Vector = std::array<double, 3>;
    using Record = std::array<double, 4>;
    double h;
    Record axes;

    static std::optional<SphericalSkyFrame> FromEscape(const Vec4& position, const Vec4& local,
                                                       const KerrSchildFamily& metric) {
        const double r = std::hypot(position(1), position(2), position(3));
        const auto params = metric.GetParams();
        if (!(r > 0) || !std::isfinite(r) || params.a != 0) return std::nullopt;
        // Preserve the original Schwarzschild map arithmetic. Other sectors
        // use the physical charge and Lambda from the constructed metric.
        const double h = params.Q == 0 && params.Lambda == 0 ? 2 * params.M / r
                                                             : metric.ComputeH(r, position(3));
        if (!(h > 0) || !std::isfinite(h)) return std::nullopt;
        const Vector n{position(1) / r, position(2) / r, position(3) / r};
        const auto ray = Frame(n, h).Chart({local(1), local(2), local(3)});
        if (ray == Vector{}) return std::nullopt;
        const auto a = Encode(n), b = Encode(ray);
        const SphericalSkyFrame result{h, {a[0], a[1], b[0], b[1]}};
        if (!result.Valid()) return std::nullopt;
        return result;
    }

    static Vec4 LocalDirection(Vector n, double h, Vector ray) {
        const auto direction = Frame(n, h).Local(ray);
        Vec4 result{};
        for (int i = 0; i < 3; ++i) result(i + 1) = direction[i];
        return result;
    }

    bool Valid() const {
        if (!(h > 0) || !std::isfinite(h)) return false;
        for (double x : axes)
            if (!(std::abs(x) <= 1)) return false;
        return true;
    }

    // From the equator at longitude zero, roll about X, rotate about Y by theta - pi/2
    // and then about Z by phi. Scale of the ray cancels in texture lookup.
    static Vector RotateVector(Vector v, double cy, double sy, double cz, double sz,
                               const FilmRoll& roll = {}) {
        roll.Apply(v[1], v[2]);
        const double x = cy * v[0] + sy * v[2];
        return {cz * x - sz * v[1], sz * x + cz * v[1], cy * v[2] - sy * v[0]};
    }

    std::optional<Vec4> Rotate(double cy, double sy, double cz, double sz,
                               const FilmRoll& roll = {}) const {
        const auto n = RotateVector(Decode(axes[0], axes[1]), cy, sy, cz, sz, roll);
        const auto ray = RotateVector(Decode(axes[2], axes[3]), cy, sy, cz, sz, roll);
        const auto direction = Frame(n, h).Local(ray);
        Vec4 result;
        for (int i = 0; i < 3; ++i) {
            if (!std::isfinite(direction[i])) return std::nullopt;
            result(i + 1) = direction[i];
        }
        return result;
    }

  private:
    // Symmetric root S = I + (s - 1) n n^T of the spatial metric, s = sqrt(1 + h),
    // and its inverse. S maps chart components onto the symmetric sky axes
    // e_i = delta_i - (1 - 1/s) n_i n and stretches only the radial part.
    struct Frame {
        Vector n;
        double local, chart;
        Frame(Vector axis, double h) : n(axis) {
            const double s = std::sqrt(1 + h);
            local = h / (s + 1);
            chart = -local / s;
        }
        Vector Chart(Vector v) const { return Stretch(v, chart); }
        Vector Local(Vector v) const { return Stretch(v, local); }

      private:
        Vector Stretch(Vector v, double factor) const {
            const double radial = factor * (n[0] * v[0] + n[1] * v[1] + n[2] * v[2]);
            return {v[0] + radial * n[0], v[1] + radial * n[1], v[2] + radial * n[2]};
        }
    };

    // Octahedral coordinates keep both directions in four doubles with
    // no polar singularity and no extra per-sample storage.
    static std::array<double, 2> Fold(double x, double y) {
        return {std::copysign(1 - std::abs(y), x), std::copysign(1 - std::abs(x), y)};
    }
    static std::array<double, 2> Encode(Vector v) {
        const double length = std::abs(v[0]) + std::abs(v[1]) + std::abs(v[2]);
        const double x = v[0] / length, y = v[1] / length;
        return v[2] < 0 ? Fold(x, y) : std::array{x, y};
    }
    static Vector Decode(double x, double y) {
        const double z = 1 - std::abs(x) - std::abs(y);
        const auto xy = z < 0 ? Fold(x, y) : std::array{x, y};
        const double length = std::sqrt(xy[0] * xy[0] + xy[1] * xy[1] + z * z);
        return {xy[0] / length, xy[1] / length, z / length};
    }
};

}  // namespace sirius::core::relativity
