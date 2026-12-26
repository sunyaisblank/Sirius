#include "sirius/app/config/session_config_adapter.h"

#include "sirius/app/config/config_loader.h"
#include "sirius/core/constants.h"
#include "sirius/core/disk/disk_thermodynamics.h"
#include "sirius/core/metrics/registry.h"
#include "sirius/core/postprocess.h"
#include "sirius/render/vulkan_renderer.h"

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"
#endif

#include <algorithm>
#include <cstdlib>
#include <optional>
#include <string>

namespace sirius::app {

namespace {

std::optional<render::DiskTemperatureModel> ParseTemperatureModel(const std::string& value) {
    if (value == "NovikovThorne" || value == "NT") {
        return render::DiskTemperatureModel::NovikovThorne;
    }
    if (value == "ShakuraSunyaev" || value == "SS") {
        return render::DiskTemperatureModel::ShakuraSunyaev;
    }
    return std::nullopt;
}

std::optional<core::color_modes::Mode> ParseColorMode(const std::string& value) {
    if (value == "TrueColor") return core::color_modes::Mode::TrueColor;
    if (value == "Bolometric") return core::color_modes::Mode::Bolometric;
    if (value == "TemperatureMap") return core::color_modes::Mode::TemperatureMap;
    if (value == "RedshiftMap") return core::color_modes::Mode::RedshiftMap;
    if (value == "Polarisation") return core::color_modes::Mode::Polarisation;
    return std::nullopt;
}

std::optional<core::WormholeTopology> ParseWormholeTopology(const std::string& value) {
    if (value == "OneSheetCapture") return core::WormholeTopology::OneSheetCapture;
    if (value == "TwoSheet") return core::WormholeTopology::TwoSheet;
    return std::nullopt;
}

struct BackendChoice {
    render::RenderBackend backend;
    std::string reason;
};

// 'auto' picks the fast CPU path when the scene has one, otherwise the fastest
// backend that renders it correctly.
base::Expected<BackendChoice> ResolveAutoBackend(const render::SessionConfig& session) {
    const auto cpu = [](std::string why) {
        return BackendChoice{render::RenderBackend::Cpu, "CPU, " + std::move(why)};
    };
    const bool fast = UsesFastCpuImagePath(session);
    const char* const kFast = "the scene qualifies for the fast image path";
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto& metric = core::MetricInfoFor(session.metric_id);
    if (!metric.gpu_supported) {
        return cpu(fast ? std::string(kFast)
                        : "metric '" + std::string(metric.canonical_name) +
                              "' is CPU-only (registry)");
    }
    if (auto compatible = render::ValidateVulkanRenderConfig(session); !compatible) {
        return cpu(fast ? std::string(kFast) : std::string(compatible.error().detail()));
    }
    // Explicit precision and device requests are checked even when the CPU
    // wins, so a mistyped one never passes silently.
    const auto precision = render::ResolveVulkanPrecisionRequest();
    if (!precision) return std::unexpected(precision.error());
    const auto devices = backend::EnumerateVulkanDevices();
    const char* selector = std::getenv("SIRIUS_VULKAN_DEVICE");
    const bool explicit_selector = selector && *selector != '\0';
    std::optional<std::size_t> selected;
    if (devices && (!devices->empty() || explicit_selector)) {
        const auto index = backend::ResolveVulkanDeviceIndex(*devices);
        if (!index) return std::unexpected(index.error());
        selected = *index;
    }
    // An explicit adapter identity cannot be resolved after an enumeration
    // failure. Preserve that failure rather than ignoring the selection.
    if (!devices && explicit_selector) return std::unexpected(devices.error());
    if (fast) return cpu(kFast);
    // The Vulkan route for these metrics shades on the host and is measured
    // hundreds of times slower than the CPU tracer.
    if (session.metric_id == core::MetricId::Minkowski ||
        session.metric_id == core::MetricId::Schwarzschild ||
        session.metric_id == core::MetricId::Kerr) {
        return cpu("its tracer is faster than the Vulkan route for this metric");
    }
    if (!devices) return cpu(std::string(devices.error().detail()));
    if (!selected) return cpu("no Vulkan device is visible");
    if (*precision == render::PrecisionRung::Fp64 && !(*devices)[*selected].supports_fp64) {
        return cpu("SIRIUS_PRECISION=fp64 requested but the device lacks shaderFloat64");
    }
    return BackendChoice{render::RenderBackend::Vulkan, "Vulkan, the scene has no fast CPU path"};
#else
    return cpu(fast ? kFast : "this build has no Vulkan backend");
#endif
}

}  // namespace

bool UsesFastCpuImagePath(const render::SessionConfig& session) {
    if (render::UsesFlatTextureEscape(session)) return true;
    if (session.point_starfield || session.ray_bundles || session.enable_polarisation ||
        !core::color_modes::IsLinearLight(session.color_mode))
        return false;
    switch (session.metric_id) {
        case core::MetricId::MorrisThorne:
            return !session.enable_disk;
        case core::MetricId::Schwarzschild:
            return true;
        case core::MetricId::Kerr: {
            // The Kerr image kernel declines every ray once the disk reaches
            // three quarters of the trace boundary, max(200 M, 1.25 r).
            const double mass = session.black_hole_mass;
            return !session.enable_disk ||
                   session.disk_outer_m * mass <
                       0.75 * std::max(200.0 * mass, 1.25 * session.observer_distance);
        }
        default:
            return false;
    }
}

base::Expected<render::FilmConfig> ProjectFilmFinishConfig(const FilmFinishConfig& config) {
    render::FilmConfig film;
    if (config.preset == "Interstellar") {
        film = render::FilmConfig::Interstellar();
    } else if (config.preset == "SpaceOdyssey2001") {
        film = render::FilmConfig::SpaceOdyssey2001();
    } else if (config.preset == "LiftedShadows") {
        film = render::FilmConfig::LiftedShadows();
    } else {
        return base::Fail(base::ErrorDomain::kConfiguration, "project film finish",
                          "unknown film finish preset '" + config.preset + "'");
    }
    if (config.grain_intensity.has_value()) film.grain_intensity = *config.grain_intensity;
    if (config.halation_strength.has_value()) film.halation_strength = *config.halation_strength;
    if (config.vignette_strength.has_value()) film.vignette_strength = *config.vignette_strength;
    return film;
}

base::Expected<render::SessionCamera> MakeSessionCamera(const SiriusConfig& config) {
    render::SessionCamera session;
    session.disk_temperature_scale = config.metric.disk_temperature;
    if (const auto& disk = config.disk_appearance; disk.eddington_ratio > 0) {
        const auto kelvin =
            core::EddingtonDisk{disk.mass_solar, disk.eddington_ratio, config.metric.spin}
                .ReferenceTemperature();
        if (!kelvin)
            return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                              "the Eddington ratio and mass give no disk temperature");
        session.disk_temperature_scale = static_cast<float>(*kelvin);
    }
    session.volumetric_h_over_r = config.volumetric.h_over_r;
    session.volumetric_h_power = config.volumetric.h_power;
    session.volumetric_tau_midplane = config.volumetric.tau_midplane;
    session.sky = config.observer.sky;
    session.opposite_sky = config.observer.opposite_sky;
    session.observer_distance = config.observer.distance;
    session.observer_inclination = config.inclination_radians();
    session.observer_azimuth = config.observer.azimuth * core::constants::math::kPi / 180.0;
    session.camera_fov = static_cast<float>(config.observer.fov);
    session.camera_beta_forward = config.observer.camera_beta_forward;
    session.camera_beta_up = config.observer.camera_beta_up;
    session.camera_beta_right = config.observer.camera_beta_right;
    session.camera_roll_degrees = config.observer.camera_roll;
    const auto lens_type = core::ParseLensType(config.observer.lens_model);
    if (!lens_type) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          "unknown lens model '" + config.observer.lens_model + "'");
    }
    session.lens_type = *lens_type;
    session.camera_focal_length = config.observer.focal_length;
    session.camera_aperture = config.observer.aperture;
    session.camera_focus_distance = config.observer.focus_distance;

    return session;
}

base::Expected<render::SessionConfig> MakeSessionConfig(const SiriusConfig& config,
                                                        std::ostream* log) {
    if (const auto errors = ConfigLoader::Validate(config); !errors.empty()) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          errors.front());
    }

    render::SessionConfig session;
    session.width = config.render.width;
    session.height = config.render.height;
    session.samples_per_pixel = config.render.samples_per_pixel;
    session.tile_size = config.render.tile_size;
    session.thread_count = config.render.thread_count;
    session.output_path = config.render.output_path;
    session.enable_disk = config.disk_enabled;
    session.disk_outer_m = config.metric.disk_outer_m;
    session.disk_structure = config.disk_appearance.structure;
    using Correction = core::ColourCorrection::Model;
    const auto& correction = config.disk_appearance.colour_correction;
    session.disk_atmosphere = {{correction == "Fixed"      ? Correction::Fixed
                                : correction == "Done2012" ? Correction::Done2012
                                                           : Correction::None,
                                config.disk_appearance.colour_correction_factor},
                               config.disk_appearance.limb_darkening};

    const auto metric_id = core::ParseMetricName(config.metric.name);
    if (!metric_id.has_value()) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          "unknown metric name '" + config.metric.name + "'");
    }
    session.metric_id = *metric_id;
    session.black_hole_mass = config.metric.mass;
    session.black_hole_spin = config.metric.spin;
    session.black_hole_charge = config.metric.charge;
    session.cosmological_constant = config.metric.cosmological_constant;
    const auto temperature_model = ParseTemperatureModel(config.metric.temperature_model);
    if (!temperature_model) {
        return base::Fail(
            base::ErrorDomain::kConfiguration, "create render session",
            "unknown disk temperature model '" + config.metric.temperature_model + "'");
    }
    session.temperature_model = *temperature_model;
    session.throat_radius = config.metric.throat_radius;
    const auto wormhole_topology = ParseWormholeTopology(config.metric.wormhole_topology);
    if (!wormhole_topology) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          "unknown wormhole topology '" + config.metric.wormhole_topology + "'");
    }
    session.wormhole_topology = *wormhole_topology;
    session.warp_velocity = config.metric.warp_velocity;
    session.bubble_radius = config.metric.bubble_radius;
    session.bubble_sigma = config.metric.bubble_sigma;

    auto camera = MakeSessionCamera(config);
    if (!camera) return std::unexpected(camera.error());
    static_cast<render::SessionCamera&>(session) = *camera;
    session.sky_path = config.sky_file;

    const auto tonemapper = core::ParseTonemapType(config.postprocess.tonemapper);
    if (!tonemapper) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          "unknown tonemapper '" + config.postprocess.tonemapper + "'");
    }
    session.tonemapper = *tonemapper;
    session.enable_bloom = config.postprocess.enable_bloom;
    session.bloom_intensity = config.postprocess.bloom_intensity;
    session.bloom_threshold = config.postprocess.bloom_threshold;
    session.exposure = config.postprocess.exposure;
    session.contrast = config.postprocess.contrast;
    session.saturation = config.postprocess.saturation;

    session.enable_volumetric_disk = config.volumetric.enabled;
    session.volumetric_samples = config.volumetric.samples;
    session.enable_turbulence = config.volumetric.enable_turbulence;
    session.enable_corona = config.volumetric.enable_corona;
    session.enable_motion_blur = config.motion_blur.enabled;
    session.shutter_time = config.motion_blur.shutter_time;
    session.motion_blur_samples = config.motion_blur.samples;

    session.enable_film_finish = config.film.enabled;
    const auto film_config = ProjectFilmFinishConfig(config.film);
    if (!film_config) {
        return std::unexpected(film_config.error());
    }
    session.film_config = *film_config;
    session.doppler_beaming = config.doppler_beaming;
    session.point_starfield = config.point_starfield;
    session.point_starfield_config = config.point_starfield_config;
    session.ray_bundles = config.ray_bundles;
    const auto color_mode = ParseColorMode(config.color_mode);
    if (!color_mode) {
        return base::Fail(base::ErrorDomain::kConfiguration, "create render session",
                          "unknown color mode '" + config.color_mode + "'");
    }
    session.color_mode = *color_mode;
    session.enable_polarisation = session.color_mode == core::color_modes::Mode::Polarisation;

    session.backend = render::RenderBackend::Cpu;
    if (config.backend.preferred == "vulkan") {
        session.backend = render::RenderBackend::Vulkan;
    } else if (config.backend.preferred == "auto") {
        const auto choice = ResolveAutoBackend(session);
        if (!choice) return std::unexpected(choice.error());
        session.backend = choice->backend;
        if (log) *log << "[Session] backend auto: " << choice->reason << '\n';
    }
    return session;
}

}  // namespace sirius::app
