#pragma once

#include "sirius/core/camera.h"
#include "sirius/core/tensor.h"

#include <array>
#include <cmath>

namespace sirius::core::relativity {

// In spherical Kerr-Schild coordinates the spatial metric is I + h n n^T,
// h = 2M/r - Q²/r² + Lambda r²/3. The symmetric sky axes use its inverse square
// root, so a local sky direction rotates with the escape event as a vector.
struct SphericalSkyFrame {
    using Vector = std::array<double, 3>;

    static Vec4 LocalDirection(Vector n, double h, Vector ray) {
        const auto direction = Local(n, h, ray);
        Vec4 result{};
        for (int i = 0; i < 3; ++i) result(i + 1) = direction[i];
        return result;
    }

    // From the equator at longitude zero, roll about X, rotate about Y by theta - pi/2
    // and then about Z by phi.
    static Vector RotateVector(Vector v, double cy, double sy, double cz, double sz,
                               const FilmRoll& roll = {}) {
        roll.Apply(v[1], v[2]);
        const double x = cy * v[0] + sy * v[2];
        return {cz * x - sz * v[1], sz * x + cz * v[1], cy * v[2] - sy * v[0]};
    }

  private:
    // Symmetric root S = I + (s - 1) n n^T of the spatial metric, s = sqrt(1 + h).
    // It maps chart components onto the symmetric sky axes
    // e_i = delta_i - (1 - 1/s) n_i n and stretches only the radial part.
    static Vector Local(Vector n, double h, Vector v) {
        const double radial =
            h / (std::sqrt(1 + h) + 1) * (n[0] * v[0] + n[1] * v[1] + n[2] * v[2]);
        return {v[0] + radial * n[0], v[1] + radial * n[1], v[2] + radial * n[2]};
    }
};

}  // namespace sirius::core::relativity
