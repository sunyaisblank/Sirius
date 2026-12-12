#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

namespace sirius::core::relativity {

// Carlson's symmetric first integral R_F(x,y,1), 0 <= x,y <= 1.
// Duplication leaves the integral invariant. At small relative spread,
// integrate the Taylor expansion about the common mean through cubic order.
// The omitted terms are O(spread^4); the cutoff puts them below 1e-16.
inline double CarlsonRFUnit(double x, double y) {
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

}  // namespace sirius::core::relativity
