#pragma once

#include "sirius/core/metrics/registry.h"
#include "sirius/core/tensor.h"

#include <cmath>
#include <numbers>
#include <optional>
#include <string_view>

namespace sirius::core {

// Unwrapped degrees allow multi-turn animation. Orient the texture in the
// fixed Cartesian sky frame by Rz(yaw) Ry(pitch) Rx(roll).
struct SkyAngles {
    double yaw = 0, pitch = 0, roll = 0;
    bool operator==(const SkyAngles&) const = default;
    bool Active() const { return *this != SkyAngles{}; }
    bool Valid() const { return std::isfinite(yaw) && std::isfinite(pitch) && std::isfinite(roll); }
};

inline bool SkyRotationNeedsCpu(MetricId metric) {
    return metric == MetricId::MorrisThorne || metric == MetricId::Alcubierre;
}

inline std::optional<std::string_view> SkyRotationIssue(const SkyAngles& sky,
                                                        const SkyAngles& opposite, MetricId metric,
                                                        bool two_sheet, bool texture_radiance,
                                                        bool vulkan) {
    if (!sky.Valid() || !opposite.Valid()) return "non-finite sky orientation";
    if (opposite.Active() && (metric != MetricId::MorrisThorne || !two_sheet))
        return "opposite sky rotation requires a two-sheet Morris-Thorne scene";
    if (sky.Active() || opposite.Active()) {
        if (!texture_radiance) return "sky rotation requires a TrueColor texture sky";
        if (vulkan && SkyRotationNeedsCpu(metric))
            return "sky rotation for this metric requires the CPU tracer";
    }
    return std::nullopt;
}

class SkyOrientation {
  public:
    SkyOrientation() = default;
    explicit SkyOrientation(SkyAngles angles)
        : yaw_(angles.yaw), pitch_(angles.pitch), roll_(angles.roll) {}

    bool operator==(const SkyOrientation&) const = default;

    // A world-space escape direction samples the inverse rotation. Leave
    // identity directions untouched, including signed zeros at the seam.
    Vec4 TextureDirection(Vec4 direction) const {
        yaw_.Undo(direction(1), direction(2));
        pitch_.Undo(direction(3), direction(1));
        roll_.Undo(direction(2), direction(3));
        return direction;
    }

  private:
    struct Axis {
        double c = 1, s = 0;
        Axis() = default;
        explicit Axis(double degrees) {
            const double angle = std::remainder(degrees, 360.) * (std::numbers::pi / 180.);
            c = std::cos(angle);
            s = std::sin(angle);
        }
        bool operator==(const Axis&) const = default;
        void Undo(double& x, double& y) const {
            if (c == 1 && s == 0) return;
            const double before = x;
            x = c * x + s * y;
            y = c * y - s * before;
        }
    };
    Axis yaw_, pitch_, roll_;
};

}  // namespace sirius::core
