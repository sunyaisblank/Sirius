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
struct SkySettings {
    double yaw = 0, pitch = 0, roll = 0;
    double gain = 1;
    bool operator==(const SkySettings&) const = default;
    bool Active() const { return *this != SkySettings{}; }
    bool Rotated() const { return yaw != 0 || pitch != 0 || roll != 0; }
    bool ValidAngles() const {
        return std::isfinite(yaw) && std::isfinite(pitch) && std::isfinite(roll);
    }
};

inline bool SkySettingsNeedCpu(MetricId metric) {
    return metric == MetricId::MorrisThorne || metric == MetricId::Alcubierre;
}

inline std::optional<std::string_view> SkySettingsIssue(const SkySettings& sky,
                                                        const SkySettings& opposite,
                                                        MetricId metric, bool two_sheet,
                                                        bool texture_radiance, bool vulkan) {
    // Allow darkness through the largest finite half-float radiance.
    const auto valid_gain = [](double gain) { return gain >= 0 && gain <= 65504; };
    if (!valid_gain(sky.gain) || !valid_gain(opposite.gain))
        return "sky gain must be between 0 and 65504";
    if (!sky.ValidAngles() || !opposite.ValidAngles()) return "non-finite sky orientation";
    if (opposite.Active() && (metric != MetricId::MorrisThorne || !two_sheet))
        return "opposite sky adjustment requires a two-sheet Morris-Thorne scene";
    if (sky.Active() || opposite.Active()) {
        if (!texture_radiance) return "sky adjustment requires a TrueColor texture sky";
        if (vulkan && SkySettingsNeedCpu(metric))
            return "sky adjustment for this metric requires the CPU tracer";
    }
    return std::nullopt;
}

class SkyOrientation {
  public:
    SkyOrientation() = default;
    explicit SkyOrientation(SkySettings angles)
        : yaw_(angles.yaw),
          pitch_(angles.pitch),
          roll_(angles.roll),
          gain_(static_cast<float>(angles.gain)) {}
    float Gain() const { return gain_; }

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
    float gain_ = 1;
};

}  // namespace sirius::core
