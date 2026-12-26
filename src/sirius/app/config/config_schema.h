#pragma once

// Operator-facing configuration belongs to the app layer. Its C++ names follow
// the Sirius style guide; the explicit JSON codec preserves the established
// camelCase file format without leaking those legacy spellings downstream.

#include "sirius/core/camera.h"
#include "sirius/core/disk/disk_defaults.h"
#include "sirius/core/disk/surface_structure.h"
#include "sirius/core/feature_defaults.h"
#include "sirius/core/metrics/registry.h"
#include "sirius/core/point_starfield_config.h"
#include "sirius/core/postprocess.h"
#include "sirius/core/sky_orientation.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace sirius::app {

// Named size and sampling presets. Fewer samples only means more sampling
// noise; the physics is the same at every quality.
struct QualityPreset {
    std::string_view name;
    int width, height, samples_per_pixel;
};
inline constexpr std::array<QualityPreset, 3> kQualityPresets{{
    {"draft", 1280, 720, 16},
    {"standard", 1920, 1080, 64},
    {"final", 3840, 2160, 256},
}};

struct RenderConfig {
    // The default is the draft preset, so a first image arrives quickly.
    int width = kQualityPresets[0].width;
    int height = kQualityPresets[0].height;
    int samples_per_pixel = kQualityPresets[0].samples_per_pixel;
    int tile_size = 64;
    int thread_count = 0;
    std::string output_path = "sirius.png";
};

struct MetricConfig {
    static constexpr double kMinMass = 0.1;
    static constexpr double kMaxMass = 100.0;
    static constexpr double kMaxSpin = 0.998;
    std::string name = "Schwarzschild";
    double mass = 1.0;  // Geometric coordinate length; zero when M is not a parameter.
    double spin = 0.0;
    double charge = 0.0;
    double cosmological_constant = 0.0;
    std::string temperature_model = "NovikovThorne";
    float disk_outer_m = core::kDefaultDiskOuterM;
    float disk_temperature = core::kDefaultDiskTemperatureKelvin;
    double throat_radius = core::kDefaultMorrisThorneThroatRadius;
    std::string wormhole_topology = "OneSheetCapture";
    double warp_velocity = core::kDefaultAlcubierreWarpVelocity;
    double bubble_radius = core::kDefaultAlcubierreBubbleRadius;
    double bubble_sigma = core::kDefaultAlcubierreBubbleSigma;  // Inverse coordinate length.
};

struct ObserverConfig {
    core::SkySettings sky, opposite_sky;
    double distance = 50.0;     // Coordinate radius r, not the dimensionless ratio r/M.
    double inclination = 80.0;  // Framing choice: just above the disk plane, not inside it.
    double azimuth = 0.0;
    double fov = 60.0;
    double camera_beta_forward = 0.0;
    double camera_beta_up = 0.0;
    double camera_beta_right = 0.0;
    double camera_roll = 0.0;
    std::string lens_model = "Pinhole";
    float focal_length = core::kDefaultCameraFocalLength;
    float aperture = core::kDefaultCameraAperture;
    float focus_distance =
        core::kDefaultCameraFocusDistance;  // Geometric coordinate length from the camera.
};

inline void ApplyCompatibleLensDefaults(ObserverConfig& observer) {
    const auto lens = core::ParseLensType(observer.lens_model);
    if (!lens.has_value() || *lens == core::LensType::ThinLens) return;
    observer.focal_length = core::kDefaultCameraFocalLength;
    observer.aperture = core::kDefaultCameraAperture;
    observer.focus_distance = core::kDefaultCameraFocusDistance;
}

struct PostProcessConfig {
    bool enable_bloom = true;
    float bloom_intensity = core::kDefaultBloomIntensity;
    float bloom_threshold = core::kDefaultBloomThreshold;
    float exposure = 1.0f;
    float contrast = 1.0f;
    float saturation = 1.0f;
    std::string tonemapper = std::string{core::kDefaultTonemapperName};
};

struct VolumetricConfig {
    bool enabled = false;
    float h_over_r = core::kDefaultVolumetricHOverR;  // H/r at the disk inner edge.
    float h_power = core::kDefaultVolumetricHPower;   // Radial exponent before saturation.
    float tau_midplane =
        core::kDefaultVolumetricTauMidplane;  // Baseline full vertical depth at the inner edge.
    int samples = core::kDefaultVolumetricSamples;
    bool enable_turbulence = false;
    bool enable_corona = false;
};

// Thin-disk physics beyond the steady blackbody. Every default is off.
struct DiskAppearanceConfig {
    // Above zero, luminosity over Eddington sets the disk temperature from
    // mass_solar and the metric spin, in place of metric.diskTemperature.
    double eddington_ratio = 0.0;
    double mass_solar = 10.0;
    std::string colour_correction = "None";  // None, Fixed or Done2012.
    double colour_correction_factor = 1.7;   // Used by Fixed only.
    bool limb_darkening = false;
    core::DiskStructureConfig structure;

    friend bool operator==(const DiskAppearanceConfig&, const DiskAppearanceConfig&) = default;
};

struct MotionBlurConfig {
    bool enabled = false;
    float shutter_time = core::kDefaultMotionBlurShutterTime;
    int samples = core::kDefaultMotionBlurSamples;
};

struct FilmFinishConfig {
    bool enabled = false;
    std::string preset = "Interstellar";
    // Absent means inherit the selected preset. This distinction is required:
    // a concrete default here would overwrite every non-default preset even
    // when the operator supplied no override.
    std::optional<float> grain_intensity;
    std::optional<float> halation_strength;
    std::optional<float> vignette_strength;
};

struct BackendConfig {
    std::string preferred = "auto";
    bool enable_denoiser = false;
    int cuda_device = 0;
};

struct SiriusConfig {
    RenderConfig render;
    MetricConfig metric;
    ObserverConfig observer;
    PostProcessConfig postprocess;
    BackendConfig backend;
    VolumetricConfig volumetric;
    DiskAppearanceConfig disk_appearance;
    MotionBlurConfig motion_blur;
    FilmFinishConfig film;
    bool disk_enabled = true;
    bool doppler_beaming = true;
    bool point_starfield = false;
    core::PointStarfieldConfig point_starfield_config;
    std::string sky_file;  // Texture sky image; empty is the bundled Milky Way.
    bool ray_bundles = false;
    std::string color_mode = "TrueColor";

    [[nodiscard]] static SiriusConfig Defaults() { return {}; }
    [[nodiscard]] double inclination_radians() const {
        return observer.inclination * std::numbers::pi_v<double> / 180.0;
    }
    [[nodiscard]] double fov_radians() const {
        return observer.fov * std::numbers::pi_v<double> / 180.0;
    }
};

namespace detail {

template <class T>
concept JsonDeserializable = requires(const nlohmann::json& json, T& value) { json.get_to(value); };

template <JsonDeserializable T>
void Read(const nlohmann::json& json, const char* key, T& value) {
    if (const auto item = json.find(key); item != json.end()) {
        item->get_to(value);
    }
}

// The JSON library would truncate 1.5 to 1 and read true as 1.
inline void ReadInteger(const nlohmann::json& json, const char* section, const char* key,
                        int& value) {
    if (const auto item = json.find(key); item != json.end()) {
        const double number = item->is_number() ? item->get<double>() : 0.5;
        if (std::trunc(number) != number || number < std::numeric_limits<int>::min() ||
            number > std::numeric_limits<int>::max())
            throw std::invalid_argument(std::string(section) + "." + key +
                                        " must be a whole number, got " + item->dump());
        value = static_cast<int>(number);
    }
}

// Catalogue identities must not wrap negative/oversized integers or truncate
// fractional JSON numbers into a different deterministic catalogue.
inline void ReadPointStarfieldIndex(const nlohmann::json& json, const char* key,
                                    std::uint32_t& value) {
    if (const auto item = json.find(key); item != json.end()) {
        const double number = item->is_number() ? item->get<double>() : -1;
        if (!std::isfinite(number) || number < 0 ||
            number > std::numeric_limits<std::uint32_t>::max() || std::trunc(number) != number)
            throw std::invalid_argument(std::string("pointStarfieldConfig.") + key +
                                        " must be an integer between 0 and 4294967295");
        // Every admitted uint32_t is exactly represented by double.
        value = static_cast<std::uint32_t>(number);
    }
}

inline void ReadStructureIndex(const nlohmann::json& json, const char* key, std::uint32_t& value) {
    if (const auto item = json.find(key); item != json.end()) {
        const double number = item->is_number() ? item->get<double>() : -1;
        if (!(number >= 0) || number > std::numeric_limits<std::uint32_t>::max() ||
            std::trunc(number) != number)
            throw std::invalid_argument(std::string("diskAppearance.") + key +
                                        " must be an integer between 0 and 4294967295");
        value = static_cast<std::uint32_t>(number);
    }
}

inline nlohmann::json PointStarfieldJson(const core::PointStarfieldConfig& config) {
    return {{"starCount", config.star_count},
            {"minDistancePc", config.min_distance_pc},
            {"maxDistancePc", config.max_distance_pc},
            {"brightnessScale", config.brightness_scale},
            {"seed", config.seed}};
}

inline void ReadPointStarfield(const nlohmann::json& json, core::PointStarfieldConfig& config) {
    if (!json.is_object()) throw std::invalid_argument("pointStarfieldConfig must be an object");
    ReadPointStarfieldIndex(json, "starCount", config.star_count);
    ReadPointStarfieldIndex(json, "seed", config.seed);
    Read(json, "minDistancePc", config.min_distance_pc);
    Read(json, "maxDistancePc", config.max_distance_pc);
    Read(json, "brightnessScale", config.brightness_scale);
}

}  // namespace detail

inline void to_json(nlohmann::json& json, const RenderConfig& config) {
    json = {{"width", config.width},
            {"height", config.height},
            {"samplesPerPixel", config.samples_per_pixel},
            {"tileSize", config.tile_size},
            {"threadCount", config.thread_count},
            {"outputPath", config.output_path}};
}

inline void from_json(const nlohmann::json& json, RenderConfig& config) {
    config = {};
    detail::ReadInteger(json, "render", "width", config.width);
    detail::ReadInteger(json, "render", "height", config.height);
    detail::ReadInteger(json, "render", "samplesPerPixel", config.samples_per_pixel);
    detail::ReadInteger(json, "render", "tileSize", config.tile_size);
    detail::ReadInteger(json, "render", "threadCount", config.thread_count);
    detail::Read(json, "outputPath", config.output_path);
}

inline void to_json(nlohmann::json& json, const MetricConfig& config) {
    json = {{"name", config.name},
            {"mass", config.mass},
            {"spin", config.spin},
            {"charge", config.charge},
            {"lambda", config.cosmological_constant},
            {"temperatureModel", config.temperature_model},
            {"diskOuterM", config.disk_outer_m},
            {"diskTemperature", config.disk_temperature},
            {"throatRadius", config.throat_radius},
            {"wormholeTopology", config.wormhole_topology},
            {"warpVelocity", config.warp_velocity},
            {"bubbleRadius", config.bubble_radius},
            {"bubbleSigma", config.bubble_sigma}};
}

inline void from_json(const nlohmann::json& json, MetricConfig& config) {
    config = {};
    detail::Read(json, "name", config.name);
    detail::Read(json, "mass", config.mass);
    detail::Read(json, "spin", config.spin);
    detail::Read(json, "charge", config.charge);
    detail::Read(json, "lambda", config.cosmological_constant);
    detail::Read(json, "temperatureModel", config.temperature_model);
    detail::Read(json, "diskOuterM", config.disk_outer_m);
    detail::Read(json, "diskTemperature", config.disk_temperature);
    detail::Read(json, "throatRadius", config.throat_radius);
    detail::Read(json, "wormholeTopology", config.wormhole_topology);
    detail::Read(json, "warpVelocity", config.warp_velocity);
    detail::Read(json, "bubbleRadius", config.bubble_radius);
    detail::Read(json, "bubbleSigma", config.bubble_sigma);
}

inline void to_json(nlohmann::json& json, const ObserverConfig& config) {
    json = {{"distance", config.distance},
            {"inclination", config.inclination},
            {"azimuth", config.azimuth},
            {"skyGain", config.sky.gain},
            {"oppositeSkyGain", config.opposite_sky.gain},
            {"skyYaw", config.sky.yaw},
            {"skyPitch", config.sky.pitch},
            {"skyRoll", config.sky.roll},
            {"oppositeSkyYaw", config.opposite_sky.yaw},
            {"oppositeSkyPitch", config.opposite_sky.pitch},
            {"oppositeSkyRoll", config.opposite_sky.roll},
            {"fov", config.fov},
            {"cameraBetaForward", config.camera_beta_forward},
            {"cameraBetaUp", config.camera_beta_up},
            {"cameraBetaRight", config.camera_beta_right},
            {"cameraRoll", config.camera_roll},
            {"lensModel", config.lens_model},
            {"focalLength", config.focal_length},
            {"aperture", config.aperture},
            {"focusDistance", config.focus_distance}};
}

inline void from_json(const nlohmann::json& json, ObserverConfig& config) {
    config = {};
    detail::Read(json, "distance", config.distance);
    detail::Read(json, "inclination", config.inclination);
    detail::Read(json, "azimuth", config.azimuth);
    detail::Read(json, "skyGain", config.sky.gain);
    detail::Read(json, "oppositeSkyGain", config.opposite_sky.gain);
    detail::Read(json, "skyYaw", config.sky.yaw);
    detail::Read(json, "skyPitch", config.sky.pitch);
    detail::Read(json, "skyRoll", config.sky.roll);
    detail::Read(json, "oppositeSkyYaw", config.opposite_sky.yaw);
    detail::Read(json, "oppositeSkyPitch", config.opposite_sky.pitch);
    detail::Read(json, "oppositeSkyRoll", config.opposite_sky.roll);
    detail::Read(json, "fov", config.fov);
    detail::Read(json, "cameraBetaForward", config.camera_beta_forward);
    detail::Read(json, "cameraBetaUp", config.camera_beta_up);
    detail::Read(json, "cameraBetaRight", config.camera_beta_right);
    detail::Read(json, "cameraRoll", config.camera_roll);
    detail::Read(json, "lensModel", config.lens_model);
    detail::Read(json, "focalLength", config.focal_length);
    detail::Read(json, "aperture", config.aperture);
    detail::Read(json, "focusDistance", config.focus_distance);
}

inline void to_json(nlohmann::json& json, const PostProcessConfig& config) {
    json = {{"enableBloom", config.enable_bloom},
            {"bloomIntensity", config.bloom_intensity},
            {"bloomThreshold", config.bloom_threshold},
            {"exposure", config.exposure},
            {"contrast", config.contrast},
            {"saturation", config.saturation},
            {"tonemapper", config.tonemapper}};
}

inline void from_json(const nlohmann::json& json, PostProcessConfig& config) {
    config = {};
    detail::Read(json, "enableBloom", config.enable_bloom);
    detail::Read(json, "bloomIntensity", config.bloom_intensity);
    detail::Read(json, "bloomThreshold", config.bloom_threshold);
    detail::Read(json, "exposure", config.exposure);
    detail::Read(json, "contrast", config.contrast);
    detail::Read(json, "saturation", config.saturation);
    detail::Read(json, "tonemapper", config.tonemapper);
}

inline void to_json(nlohmann::json& json, const VolumetricConfig& config) {
    json = {{"enabled", config.enabled},
            {"hOverR", config.h_over_r},
            {"hPower", config.h_power},
            {"tauMidplane", config.tau_midplane},
            {"samples", config.samples},
            {"enableTurbulence", config.enable_turbulence},
            {"enableCorona", config.enable_corona}};
}

inline void from_json(const nlohmann::json& json, VolumetricConfig& config) {
    config = {};
    detail::Read(json, "enabled", config.enabled);
    detail::Read(json, "hOverR", config.h_over_r);
    detail::Read(json, "hPower", config.h_power);
    detail::Read(json, "tauMidplane", config.tau_midplane);
    detail::ReadInteger(json, "volumetric", "samples", config.samples);
    detail::Read(json, "enableTurbulence", config.enable_turbulence);
    detail::Read(json, "enableCorona", config.enable_corona);
}

inline void to_json(nlohmann::json& json, const MotionBlurConfig& config) {
    json = {{"enabled", config.enabled},
            {"shutterTime", config.shutter_time},
            {"samples", config.samples}};
}

inline void from_json(const nlohmann::json& json, MotionBlurConfig& config) {
    config = {};
    detail::Read(json, "enabled", config.enabled);
    detail::Read(json, "shutterTime", config.shutter_time);
    detail::ReadInteger(json, "motionBlur", "samples", config.samples);
}

inline void to_json(nlohmann::json& json, const FilmFinishConfig& config) {
    json = {{"enabled", config.enabled}, {"preset", config.preset}};
    if (config.grain_intensity.has_value()) json["grainIntensity"] = *config.grain_intensity;
    if (config.halation_strength.has_value()) json["halationStrength"] = *config.halation_strength;
    if (config.vignette_strength.has_value()) json["vignetteStrength"] = *config.vignette_strength;
}

inline void from_json(const nlohmann::json& json, FilmFinishConfig& config) {
    config = {};
    detail::Read(json, "enabled", config.enabled);
    detail::Read(json, "preset", config.preset);
    if (const auto value = json.find("grainIntensity"); value != json.end())
        config.grain_intensity = value->get<float>();
    if (const auto value = json.find("halationStrength"); value != json.end())
        config.halation_strength = value->get<float>();
    if (const auto value = json.find("vignetteStrength"); value != json.end())
        config.vignette_strength = value->get<float>();
}

inline void to_json(nlohmann::json& json, const DiskAppearanceConfig& config) {
    json = {{"eddingtonRatio", config.eddington_ratio},
            {"massSolar", config.mass_solar},
            {"colourCorrection", config.colour_correction},
            {"colourCorrectionFactor", config.colour_correction_factor},
            {"limbDarkening", config.limb_darkening},
            {"structureSigmaDex", config.structure.temperature_sigma_dex},
            {"structureLifetimeOrbits", config.structure.lifetime_orbits},
            {"structureCells", config.structure.azimuthal_cells},
            {"structureOctaves", config.structure.octaves},
            {"structureSeed", config.structure.seed}};
}

inline void from_json(const nlohmann::json& json, DiskAppearanceConfig& config) {
    config = {};
    detail::Read(json, "eddingtonRatio", config.eddington_ratio);
    detail::Read(json, "massSolar", config.mass_solar);
    detail::Read(json, "colourCorrection", config.colour_correction);
    detail::Read(json, "colourCorrectionFactor", config.colour_correction_factor);
    detail::Read(json, "limbDarkening", config.limb_darkening);
    detail::Read(json, "structureSigmaDex", config.structure.temperature_sigma_dex);
    detail::Read(json, "structureLifetimeOrbits", config.structure.lifetime_orbits);
    detail::ReadStructureIndex(json, "structureCells", config.structure.azimuthal_cells);
    detail::ReadStructureIndex(json, "structureOctaves", config.structure.octaves);
    detail::ReadStructureIndex(json, "structureSeed", config.structure.seed);
}

inline void to_json(nlohmann::json& json, const BackendConfig& config) {
    json = {{"preferred", config.preferred}};
    // Retain unsupported values through a configuration merge so
    // validation can report them. Current defaults omit both fields.
    if (config.enable_denoiser) json["enableDenoiser"] = true;
    if (config.cuda_device != 0) json["cudaDevice"] = config.cuda_device;
}

inline void from_json(const nlohmann::json& json, BackendConfig& config) {
    config = {};
    detail::Read(json, "preferred", config.preferred);
    detail::Read(json, "enableDenoiser", config.enable_denoiser);
    detail::ReadInteger(json, "backend", "cudaDevice", config.cuda_device);
}

inline void to_json(nlohmann::json& json, const SiriusConfig& config) {
    json = {{"render", config.render},
            {"metric", config.metric},
            {"observer", config.observer},
            {"postprocess", config.postprocess},
            {"backend", config.backend},
            {"volumetric", config.volumetric},
            {"motionBlur", config.motion_blur},
            {"film", config.film},
            {"diskEnabled", config.disk_enabled},
            {"dopplerBeaming", config.doppler_beaming},
            {"pointStarfield", config.point_starfield},
            {"pointStarfieldConfig", detail::PointStarfieldJson(config.point_starfield_config)},
            {"rayBundles", config.ray_bundles},
            {"colorMode", config.color_mode}};
    // Saved configurations stay unchanged until the section is used.
    if (config.disk_appearance != DiskAppearanceConfig{})
        json["diskAppearance"] = config.disk_appearance;
    if (!config.sky_file.empty()) json["skyFile"] = config.sky_file;
}

inline void from_json(const nlohmann::json& json, SiriusConfig& config) {
    config = {};
    detail::Read(json, "render", config.render);
    detail::Read(json, "metric", config.metric);
    detail::Read(json, "observer", config.observer);
    detail::Read(json, "postprocess", config.postprocess);
    detail::Read(json, "backend", config.backend);
    detail::Read(json, "volumetric", config.volumetric);
    detail::Read(json, "diskAppearance", config.disk_appearance);
    detail::Read(json, "motionBlur", config.motion_blur);
    detail::Read(json, "film", config.film);
    detail::Read(json, "diskEnabled", config.disk_enabled);
    detail::Read(json, "dopplerBeaming", config.doppler_beaming);
    detail::Read(json, "pointStarfield", config.point_starfield);
    if (const auto point = json.find("pointStarfieldConfig"); point != json.end())
        detail::ReadPointStarfield(*point, config.point_starfield_config);
    detail::Read(json, "skyFile", config.sky_file);
    detail::Read(json, "rayBundles", config.ray_bundles);
    detail::Read(json, "colorMode", config.color_mode);
}

struct GlobalOptions {
    bool verbose = false;
    bool json_output = false;
    bool no_color = false;
    std::string config_path;
    bool show_help = false;
    bool show_version = false;
};

}  // namespace sirius::app
