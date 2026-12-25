#pragma once

// Version 1 of the *.sirius.json scene. A scene is read into the existing
// configuration and camera-sequence forms, so there is no second renderer.
// docs/SCENES.md is the reference.

#include "sirius/app/config/config_schema.h"

#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace sirius::app::scene {

inline constexpr int kSceneVersion = 1;

// One GM/c^3 for the IAU 2015 nominal solar mass parameter and the SI c.
inline constexpr double kSecondsPerSolarMassM =
    1.3271244e20 / (299792458.0 * 299792458.0 * 299792458.0);

struct SceneOptions {
    // Folders a scene may name files in, besides its own.
    std::vector<std::filesystem::path> roots;
};

struct LoadedScene {
    // Version 1 defaults with the scene applied. Lengths are in M.
    SiriusConfig config;
    // Camera-sequence JSON, present when the scene needs frame sampling:
    // animation, shutter, hot spots or rings. Pass it to CameraSequence::Read.
    std::optional<std::string> sequence;
    // The animation clock and, when spacetime.mass_solar is set, the physical scale.
    std::optional<double> time_m_per_second;
    std::optional<double> seconds_per_m;
};

// Errors name the field, the problem and an example.
[[nodiscard]] std::expected<LoadedScene, std::string> LoadScene(const std::filesystem::path& file,
                                                                const SceneOptions& options = {});

// As LoadScene, for text whose relative paths start at `directory`.
[[nodiscard]] std::expected<LoadedScene, std::string> ParseScene(
    std::string_view text, const std::filesystem::path& directory,
    const SceneOptions& options = {});

// Replace everything a scene describes. Backend, tile size and thread count
// describe the machine and stay as they were. Apply command-line flags after.
void ApplyScene(const LoadedScene& scene, SiriusConfig& config);

struct ConvertedScene {
    std::string text;
    std::vector<std::string> notes;  // Settings the scene does not carry.
};

// Write an existing configuration, and optionally a camera sequence, as a scene.
[[nodiscard]] std::expected<ConvertedScene, std::string> ConvertToScene(
    const SiriusConfig& base, std::optional<std::string_view> sequence = std::nullopt);

}  // namespace sirius::app::scene
