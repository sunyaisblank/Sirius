#pragma once

#include "sirius/core/tensor.h"

#include <array>
#include <cmath>
#include <optional>

namespace sirius::core::relativity {

// Transport the Eulerian sky components under a chart rotation about Z.
// The time normal and the XY plane rotate covariantly. The orthonormal
// axes within that plane are seeded anew from fixed Cartesian X then Y.
// In the original orthonormal basis, after dividing both seeds by |X|,
// they have components X=(1,0), Y=(shear,scale). These follow from the
// spatial Gram matrix since both coordinate seeds lie in the time slice.
struct AxialSkyFrame {
    double shear = 0;
    double scale = 0;  // A valid sky always has positive scale.

    static std::optional<AxialSkyFrame> FromMetric(const Metric4d& metric) {
        const double xx = metric(1, 1).real;
        if (!(xx > 0) || !std::isfinite(xx)) return std::nullopt;
        const double shear = metric(1, 2).real / xx;
        const double square = metric(2, 2).real / xx - shear * shear;
        if (!(square > 0) || !std::isfinite(square)) return std::nullopt;
        return AxialSkyFrame{shear, std::sqrt(square)};
    }

    [[nodiscard]] std::optional<Vec4> Rotate(const std::array<double, 3>& local, double cosine,
                                             double sine) const {
        // Pull back the new fixed X seed by the inverse rotation. The
        // second axis is its positive perpendicular. Gram-Schmidt removes
        // the same XY plane from Z at both events, preserving local Z.
        const double x = cosine - sine * shear;
        const double y = -sine * scale;
        const double norm = std::sqrt(x * x + y * y);
        if (!(scale > 0) || !(norm > 0) || !std::isfinite(norm)) return std::nullopt;
        Vec4 result;
        result(1) = (x * local[0] + y * local[1]) / norm;
        result(2) = (x * local[1] - y * local[0]) / norm;
        result(3) = local[2];
        if (!std::isfinite(result(1)) || !std::isfinite(result(2)) || !std::isfinite(result(3)))
            return std::nullopt;
        return result;
    }
};

}  // namespace sirius::core::relativity
