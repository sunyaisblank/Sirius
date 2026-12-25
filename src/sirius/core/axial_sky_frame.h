#pragma once

#include "sirius/core/tensor.h"

#include <array>
#include <cmath>
#include <optional>

namespace sirius::core::relativity {

// Transport the Eulerian sky components under a chart rotation about Z.
// The symmetric Kerr-Schild sky axes rotate with that isometry, so the local
// components rotate as an ordinary vector. Orbit records keep the shear and
// scale fields that described the former Gram-Schmidt axes. They now hold
// exactly 0 and 1; any other pair belongs to those axes and is declined.
struct AxialSkyFrame {
    double shear = 0;
    double scale = 0;  // One for a valid sky.

    static std::optional<AxialSkyFrame> FromMetric(const Metric4d& metric) {
        const double xx = metric(1, 1).real;
        if (!(xx > 0) || !std::isfinite(xx)) return std::nullopt;
        const double shear = metric(1, 2).real / xx;
        const double square = metric(2, 2).real / xx - shear * shear;
        if (!(square > 0) || !std::isfinite(square)) return std::nullopt;
        return AxialSkyFrame{0, 1};
    }

    [[nodiscard]] std::optional<Vec4> Rotate(const std::array<double, 3>& local, double cosine,
                                             double sine) const {
        if (shear != 0 || scale != 1) return std::nullopt;
        Vec4 result;
        result(1) = cosine * local[0] - sine * local[1];
        result(2) = sine * local[0] + cosine * local[1];
        result(3) = local[2];
        if (!std::isfinite(result(1)) || !std::isfinite(result(2)) || !std::isfinite(result(3)))
            return std::nullopt;
        return result;
    }
};

}  // namespace sirius::core::relativity
