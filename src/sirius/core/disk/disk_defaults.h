#pragma once

// Operator-visible accretion-disk defaults shared across the JSON boundary and
// typed render session. Keeping the physical temperature scale here prevents a
// disabled disk from carrying a seemingly meaningful but unconsumed override.

namespace sirius::core {

// Even for a retrograde ISCO at 9 M, leave more than one 2 M device
// step across the annulus. Stay inside the minimum 200 M escape sphere.
inline constexpr float kDefaultDiskOuterM = 20.0f;
inline constexpr float kDiskEscapeFloorM = 200.0f;
inline constexpr bool ValidDiskOuterM(double radius) {
    return radius > 11 && radius < kDiskEscapeFloorM;
}

inline constexpr float kDefaultDiskTemperatureKelvin = 50000.0f;

}  // namespace sirius::core
