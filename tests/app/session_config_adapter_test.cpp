#include "sirius/app/config/session_config_adapter.h"

#include "sirius/backend/cpu/geodesic_tracer.h"
#include "sirius/core/trace_boundary.h"
#include "sirius/render/exr_writer.h"
#include "sirius/render/session/render_session.h"
#include "sirius/render/trace_domain.h"

#include "support/scoped_environment.h"

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"
#endif

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <limits>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>

namespace sirius::app::test {

using render::RenderSession;
using render::SessionConfig;
using render::SessionState;

TEST(RenderSessionProbe, TraceDomainScalesWithMassAndEnclosesTheObserver) {
    const auto request = [](core::MetricId metric_id, double mass, double observer,
                            double lambda = 0.0,
                            double throat = core::kDefaultMorrisThorneThroatRadius,
                            double radius = core::kDefaultAlcubierreBubbleRadius,
                            double sigma = core::kDefaultAlcubierreBubbleSigma) {
        return render::TraceDomainRequest{
            .metric_id = metric_id,
            .metric_mass = mass,
            .cosmological_constant = lambda,
            .observer_radius = observer,
            .throat_radius = throat,
            .bubble_radius = radius,
            .bubble_sigma = sigma,
        };
    };
    const render::TraceDomainParameters baseline =
        render::BuildTraceDomainParameters(request(core::MetricId::Kerr, 1.0, 50.0));
    EXPECT_FLOAT_EQ(baseline.escape_radius, 200.0f);
    EXPECT_FLOAT_EQ(baseline.cpu_initial_step, 0.1f);
    EXPECT_FLOAT_EQ(baseline.cpu_min_step, 1.0e-5f);
    EXPECT_FLOAT_EQ(baseline.vulkan_min_step, 0.02f);
    EXPECT_FLOAT_EQ(baseline.max_step, 2.0f);

    const render::TraceDomainParameters small =
        render::BuildTraceDomainParameters(request(core::MetricId::Kerr, 0.1, 100.0));
    EXPECT_GT(small.escape_radius, 100.0f);
    EXPECT_FLOAT_EQ(small.escape_radius, 125.0f);
    EXPECT_FLOAT_EQ(small.max_step, 0.2f);

    const render::TraceDomainParameters large =
        render::BuildTraceDomainParameters(request(core::MetricId::Kerr, 100.0, 100000.0));
    EXPECT_GT(large.escape_radius, 100000.0f);
    EXPECT_FLOAT_EQ(large.escape_radius, 125000.0f);
    EXPECT_FLOAT_EQ(large.cpu_initial_step, 10.0f);
    EXPECT_FLOAT_EQ(large.cpu_min_step, 1.0e-3f);
    EXPECT_FLOAT_EQ(large.vulkan_min_step, 2.0f);
    EXPECT_FLOAT_EQ(large.max_step, 200.0f);

    const render::TraceDomainParameters massless =
        render::BuildTraceDomainParameters(request(core::MetricId::DeSitter, 0.0, 50.0, 0.001));
    const double de_sitter_horizon = core::KottlerCosmologicalHorizonRadius(0.0, 0.001);
    EXPECT_GT(massless.escape_radius, 50.0f);
    EXPECT_NEAR(massless.escape_radius, de_sitter_horizon, 1.0e-5);
    EXPECT_LE(static_cast<double>(massless.escape_radius), de_sitter_horizon);
    EXPECT_TRUE(massless.finite_causal_boundary);
    EXPECT_FLOAT_EQ(massless.max_step, 2.0f);

    const render::TraceDomainParameters kottler = render::BuildTraceDomainParameters(
        request(core::MetricId::SchwarzschildDeSitter, 2.0, 50.0, 0.001));
    EXPECT_GT(kottler.escape_radius, 50.0f);
    EXPECT_NEAR(kottler.escape_radius, core::KottlerCosmologicalHorizonRadius(2.0, 0.001), 1.0e-5);
    EXPECT_LE(static_cast<double>(kottler.escape_radius),
              core::KottlerCosmologicalHorizonRadius(2.0, 0.001));
    EXPECT_TRUE(kottler.finite_causal_boundary);
    EXPECT_FLOAT_EQ(kottler.cpu_initial_step, 0.2f);
    EXPECT_FLOAT_EQ(kottler.max_step, 4.0f);

    const render::TraceDomainParameters non_mass_geometry = render::BuildTraceDomainParameters(
        request(core::MetricId::MorrisThorne, 0.0, 50.0, 0.0, 4.0));
    EXPECT_FLOAT_EQ(non_mass_geometry.escape_radius, 800.0f);
    EXPECT_FLOAT_EQ(non_mass_geometry.cpu_initial_step, 0.4f);
    EXPECT_FLOAT_EQ(non_mass_geometry.max_step, 8.0f);
    EXPECT_FALSE(non_mass_geometry.finite_causal_boundary);

    core::Vec4 boundary_start;
    boundary_start(1) = 50.0;
    core::Vec4 boundary_end;
    boundary_end(1) = 56.0;
    core::Vec4 boundary_tangent;
    boundary_tangent(1) = 6.0;
    const auto boundary =
        core::FindCausalBoundaryEvent(boundary_start, boundary_tangent, boundary_end,
                                      boundary_tangent, 1.0, massless.escape_radius);
    ASSERT_TRUE(boundary.has_value());
    EXPECT_GT(boundary->fraction, 0.0);
    EXPECT_LT(boundary->fraction, 1.0);
    EXPECT_NEAR(boundary->fraction, (static_cast<double>(massless.escape_radius) - 50.0) / 6.0,
                1.0e-12);
    EXPECT_LE(std::hypot(boundary->position(1), boundary->position(2), boundary->position(3)),
              static_cast<double>(massless.escape_radius));
    EXPECT_NEAR(boundary->position(1), massless.escape_radius, 1.0e-12);

    const render::TraceDomainParameters sharp_warp = render::BuildTraceDomainParameters(
        request(core::MetricId::Alcubierre, 0.0, 20.0, 0.0, 1.0, 2.0, 4.0));
    EXPECT_FLOAT_EQ(sharp_warp.escape_radius, 400.0f);
    EXPECT_FLOAT_EQ(sharp_warp.cpu_initial_step, 0.025f);
    EXPECT_FLOAT_EQ(sharp_warp.vulkan_min_step, 0.005f);
    EXPECT_FLOAT_EQ(sharp_warp.max_step, 4.0f);

    const render::TraceDomainParameters diffuse_warp = render::BuildTraceDomainParameters(
        request(core::MetricId::Alcubierre, 0.0, 100.0, 0.0, 1.0, 2.0, 0.05));
    EXPECT_FLOAT_EQ(diffuse_warp.escape_radius, 4000.0f);
    EXPECT_FLOAT_EQ(diffuse_warp.cpu_initial_step, 0.2f);
    EXPECT_FLOAT_EQ(diffuse_warp.max_step, 40.0f);

    SessionConfig non_mass_session;
    non_mass_session.metric_id = core::MetricId::MorrisThorne;
    non_mass_session.enable_disk = false;
    EXPECT_EQ(render::SessionConfigIssue(non_mass_session),
              "metrics without a mass parameter require mass to be zero");
    non_mass_session.black_hole_mass = 0.0;
    EXPECT_FALSE(render::SessionConfigIssue(non_mass_session).has_value());
    non_mass_session.throat_radius = 2.0;
    EXPECT_FALSE(render::SessionConfigIssue(non_mass_session).has_value());
    non_mass_session.throat_radius = 20.0;
    non_mass_session.observer_distance = 99.0;
    EXPECT_EQ(render::SessionConfigIssue(non_mass_session),
              "observer distance, angles, or field of view is outside the represented domain");
    non_mass_session.observer_distance = 100.0;
    EXPECT_FALSE(render::SessionConfigIssue(non_mass_session).has_value());
    non_mass_session.throat_radius = 2.0;
    non_mass_session.observer_distance = 50.0;
    non_mass_session.warp_velocity = 1.0;
    EXPECT_EQ(render::SessionConfigIssue(non_mass_session),
              "warp velocity, bubble radius, and bubble sigma apply only to Alcubierre");

    SessionConfig warp_session;
    warp_session.metric_id = core::MetricId::Alcubierre;
    warp_session.black_hole_mass = 0.0;
    warp_session.enable_disk = false;
    warp_session.warp_velocity = 1.0;
    warp_session.bubble_radius = 2.0;
    EXPECT_FALSE(render::SessionConfigIssue(warp_session).has_value());
    warp_session.bubble_sigma = 0.05;
    warp_session.observer_distance = 99.0;
    EXPECT_EQ(render::SessionConfigIssue(warp_session),
              "observer distance, angles, or field of view is outside the represented domain");
    warp_session.observer_distance = 100.0;
    EXPECT_FALSE(render::SessionConfigIssue(warp_session).has_value());
    warp_session.bubble_sigma = 0.04;
    const auto unresolved_wall = render::SessionConfigIssue(warp_session);
    ASSERT_TRUE(unresolved_wall.has_value());
    EXPECT_NE(unresolved_wall->find("bubble_sigma*bubble_radius"), std::string::npos);
    warp_session.bubble_sigma = 0.5;
    warp_session.observer_distance = 50.0;
    warp_session.throat_radius = 2.0;
    EXPECT_EQ(render::SessionConfigIssue(warp_session),
              "throat radius and wormhole topology apply only to Morris-Thorne");

    SessionConfig cosmological_session;
    cosmological_session.metric_id = core::MetricId::DeSitter;
    cosmological_session.black_hole_mass = 0.0;
    cosmological_session.cosmological_constant = 0.001;
    cosmological_session.enable_disk = false;
    EXPECT_FALSE(render::SessionConfigIssue(cosmological_session).has_value());
    cosmological_session.observer_distance = 55.0;
    EXPECT_EQ(render::SessionConfigIssue(cosmological_session),
              "positive-lambda observer must remain inside the cosmological trace boundary");
    cosmological_session.metric_id = core::MetricId::SchwarzschildDeSitter;
    cosmological_session.black_hole_mass = 2.0;
    cosmological_session.observer_distance = 50.0;
    EXPECT_FALSE(render::SessionConfigIssue(cosmological_session).has_value());
    cosmological_session.cosmological_constant = 0.02;
    EXPECT_EQ(render::SessionConfigIssue(cosmological_session),
              "positive-lambda observer must remain inside the cosmological trace boundary");
}

TEST(RenderSessionProbe, GeometricMetadataNeverInventsPhysicalLengthUnits) {
    render::EXRMetadata metadata;
    metadata.black_hole_mass = 2.0;
    metadata.black_hole_spin = 0.5;
    metadata.observer_distance = 100.0;
    const std::string header = render::EXRWriter::GenerateMetadataHeader(metadata);

    EXPECT_NE(header.find("Metric Mass Parameter: 2 coordinate units"), std::string::npos);
    EXPECT_NE(header.find("Dimensionless Spin a/M: 0.5"), std::string::npos);
    EXPECT_NE(header.find("Observer Coordinate Radius: 100 coordinate units"), std::string::npos);
    EXPECT_EQ(header.find("M_sun"), std::string::npos);
}

TEST(RenderSessionProbe, DiskExtentRoundTripsAndRequiresAnEnabledSupportedAnnulus) {
    auto input = SiriusConfig::Defaults();
    input.backend.preferred = "cpu";
    input.metric.disk_outer_m = 42.5f;
    const auto copy = nlohmann::json(input).get<SiriusConfig>();
    const auto projected = MakeSessionConfig(copy);
    ASSERT_TRUE(projected) << projected.error().Description();
    EXPECT_EQ(projected->disk_outer_m, 42.5f);
    auto scene = *projected;
    for (float radius : {11.f, 200.f, std::numeric_limits<float>::quiet_NaN()}) {
        input.metric.disk_outer_m = scene.disk_outer_m = radius;
        EXPECT_FALSE(MakeSessionConfig(input));
        EXPECT_TRUE(render::SessionConfigIssue(scene));
    }
    input.metric.disk_outer_m = scene.disk_outer_m = 48;
    input.disk_enabled = scene.enable_disk = false;
    EXPECT_FALSE(MakeSessionConfig(input));
    EXPECT_TRUE(render::SessionConfigIssue(scene));
}

TEST(RenderSessionProbe, FeatureSpecificControlsRequireOwnersAtTypedBoundary) {
    SiriusConfig app_defaults = SiriusConfig::Defaults();
    app_defaults.backend.preferred = "cpu";
    const auto projected_defaults = MakeSessionConfig(app_defaults);
    ASSERT_TRUE(projected_defaults.has_value()) << projected_defaults.error().Description();
    const SessionConfig typed_defaults;
    EXPECT_FLOAT_EQ(projected_defaults->bloom_intensity, typed_defaults.bloom_intensity);
    EXPECT_FLOAT_EQ(projected_defaults->bloom_threshold, typed_defaults.bloom_threshold);
    EXPECT_FLOAT_EQ(projected_defaults->volumetric_h_over_r, typed_defaults.volumetric_h_over_r);
    EXPECT_FLOAT_EQ(projected_defaults->volumetric_h_power, typed_defaults.volumetric_h_power);
    EXPECT_FLOAT_EQ(projected_defaults->volumetric_tau_midplane,
                    typed_defaults.volumetric_tau_midplane);
    EXPECT_EQ(projected_defaults->volumetric_samples, typed_defaults.volumetric_samples);
    EXPECT_EQ(projected_defaults->film_config, typed_defaults.film_config);

    SessionConfig config;
    config.lens_type = core::LensType::Pinhole;
    config.camera_focal_length = 85.0f;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "focal length, aperture, and focus distance apply only to ThinLens");

    config.lens_type = core::LensType::ThinLens;
    EXPECT_FALSE(render::SessionConfigIssue(config).has_value());

    config = SessionConfig{};
    config.enable_disk = false;
    EXPECT_FALSE(render::SessionConfigIssue(config).has_value());
    config.temperature_model = render::DiskTemperatureModel::ShakuraSunyaev;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "disk temperature model and scale require disk emission");

    config.temperature_model = render::DiskTemperatureModel::NovikovThorne;
    config.disk_temperature_scale = 42000.0f;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "disk temperature model and scale require disk emission");

    config.disk_temperature_scale = core::kDefaultDiskTemperatureKelvin;
    config.doppler_beaming = false;
    EXPECT_EQ(render::SessionConfigIssue(config), "Doppler-beaming control requires disk emission");

    config.doppler_beaming = true;
    config.color_mode = core::color_modes::Mode::RedshiftMap;
    EXPECT_EQ(render::SessionConfigIssue(config), "diagnostic colour modes require disk emission");

    config = SessionConfig{};
    config.enable_bloom = false;
    config.bloom_threshold = 0.8f;
    EXPECT_EQ(render::SessionConfigIssue(config), "bloom intensity and threshold require bloom");

    config = SessionConfig{};
    config.volumetric_h_power = 0.5f;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "volumetric parameters require volumetric transfer");

    config = SessionConfig{};
    config.shutter_time = 0.25f;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "motion-blur parameters require temporal integration");

    config = SessionConfig{};
    config.film_config.grain_intensity = 0.4f;
    EXPECT_EQ(render::SessionConfigIssue(config), "film-finish parameters require the film finish");

    config = SessionConfig{};
    config.point_starfield_config.brightness_scale = 200.0f;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "point-starfield parameters require point-starfield mode");

    config = SessionConfig{};
    config.height = 1;
    config.ray_bundles = true;
    EXPECT_EQ(render::SessionConfigIssue(config),
              "ray-bundle angular extent exceeds the represented linear-deviation domain");
}

TEST(RenderSessionProbe, LowLevelTracerRejectsUnownedOrPartialFeatureControls) {
    backend::TracerConfig config;
    EXPECT_TRUE(backend::IsRepresentedTracerConfig(config));

    config.strong_field_radius = 5.0f;
    EXPECT_FALSE(backend::IsRepresentedTracerConfig(config));

    config = {};
    config.bundle_point_source = true;
    EXPECT_FALSE(backend::IsRepresentedTracerConfig(config));

    config = {};
    config.volumetric_tau_max = 0.5f;
    EXPECT_FALSE(backend::IsRepresentedTracerConfig(config));

    config = {};
    config.enable_disk = false;
    config.disk_outer = 21.0f;
    EXPECT_FALSE(backend::IsRepresentedTracerConfig(config));
}

TEST(RenderSessionProbe, FilmFinishPresetsRetainUnspecifiedPresetControls) {
    FilmFinishConfig request;
    request.enabled = true;
    request.preset = "SpaceOdyssey2001";

    const auto preset = ProjectFilmFinishConfig(request);
    ASSERT_TRUE(preset.has_value()) << preset.error().Description();
    EXPECT_EQ(*preset, render::FilmConfig::SpaceOdyssey2001());

    request.grain_intensity = 0.2f;
    const auto overridden = ProjectFilmFinishConfig(request);
    ASSERT_TRUE(overridden.has_value()) << overridden.error().Description();
    EXPECT_FLOAT_EQ(overridden->grain_intensity, 0.2f);
    EXPECT_FLOAT_EQ(overridden->halation_strength,
                    render::FilmConfig::SpaceOdyssey2001().halation_strength);
    EXPECT_FLOAT_EQ(overridden->vignette_strength,
                    render::FilmConfig::SpaceOdyssey2001().vignette_strength);
}

TEST(RenderSessionProbe, LiftedShadowsPresetIsAcceptedAndProjected) {
    SiriusConfig config = SiriusConfig::Defaults();
    config.backend.preferred = "cpu";
    config.film.enabled = true;
    config.film.preset = "LiftedShadows";
    const auto session = MakeSessionConfig(config);
    ASSERT_TRUE(session) << session.error().Description();
    EXPECT_EQ(session->film_config, render::FilmConfig::LiftedShadows());
}

TEST(RenderSessionProbe, BackendAutoResolvesByDeviceRegistryAndCapabilities) {
    sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", nullptr);
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SiriusConfig config = SiriusConfig::Defaults();
    config.metric.name = "Kerr";
    config.backend.preferred = "cpu";
    EXPECT_EQ(MakeSessionConfig(config)->backend, render::RenderBackend::Cpu)
        << "'cpu' must pin the CPU path";

    // 'auto' keeps every Kerr-Schild scene on the CPU: the fast image path
    // where it applies, otherwise the tracer that outruns the Vulkan route.
    config.backend.preferred = "auto";
    for (const char* mode : {"fp32", "fp32-comp", "fp64"}) {
        sirius::test::ScopedEnvironmentVariable requested("SIRIUS_PRECISION", mode);
        for (const bool point_stars : {false, true}) {
            config.point_starfield = point_stars;
            std::ostringstream log;
            const auto adapted = MakeSessionConfig(config, &log);
            ASSERT_TRUE(adapted) << adapted.error().Description();
            EXPECT_EQ(adapted->backend, render::RenderBackend::Cpu) << mode;
            const std::string line = log.str();
            EXPECT_EQ(std::ranges::count(line, '\n'), 1) << line;
        }
    }
    config.point_starfield = false;

    // A wormhole without a disk has the fast CPU path.
    config.metric.name = "Morris-Thorne";
    config.metric.mass = 0;
    config.disk_enabled = false;
    EXPECT_EQ(MakeSessionConfig(config)->backend, render::RenderBackend::Cpu);

    // Alcubierre has none, so the Vulkan kernel keeps its precision admission.
    config.metric.name = "Alcubierre";
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto devices = backend::EnumerateVulkanDevices();
    for (const char* mode : {"fp32", "fp32-comp", "fp64"}) {
        sirius::test::ScopedEnvironmentVariable requested("SIRIUS_PRECISION", mode);
        const bool admitted = devices && !devices->empty() &&
                              (std::string_view(mode) != "fp64" || devices->front().supports_fp64);
        const auto adapted = MakeSessionConfig(config);
        ASSERT_TRUE(adapted) << adapted.error().Description();
        EXPECT_EQ(adapted->backend,
                  admitted ? render::RenderBackend::Vulkan : render::RenderBackend::Cpu)
            << "legacy precision admission changed for " << mode;
    }
#else
    EXPECT_EQ(MakeSessionConfig(config)->backend, render::RenderBackend::Cpu)
        << "auto must resolve CPU when the Vulkan backend is not compiled in";
#endif

    config = SiriusConfig::Defaults();
    config.metric.name = "Reissner-Nordstrom";
    config.disk_enabled = false;
    EXPECT_EQ(MakeSessionConfig(config)->backend, render::RenderBackend::Cpu)
        << "auto must resolve CPU for a metric the registry marks CPU-only";
}

TEST(RenderSessionProbe, FastCpuImagePathFollowsTheSeparatedSkyConditions) {
    SessionConfig scene;
    scene.metric_id = core::MetricId::Kerr;
    scene.black_hole_spin = 0.9;
    EXPECT_TRUE(UsesFastCpuImagePath(scene));
    // r = 50 M: the trace boundary is 200 M, so the kernel admits disks below 150 M.
    scene.disk_outer_m = 180.0f;
    EXPECT_FALSE(UsesFastCpuImagePath(scene));
    scene.disk_outer_m = 20.0f;
    scene.point_starfield = true;
    EXPECT_FALSE(UsesFastCpuImagePath(scene));
    scene.point_starfield = false;
    scene.ray_bundles = true;
    EXPECT_FALSE(UsesFastCpuImagePath(scene));
    scene.ray_bundles = false;
    scene.color_mode = core::color_modes::Mode::RedshiftMap;
    EXPECT_FALSE(UsesFastCpuImagePath(scene));
    scene.color_mode = core::color_modes::Mode::TrueColor;
    scene.metric_id = core::MetricId::Alcubierre;
    EXPECT_FALSE(UsesFastCpuImagePath(scene));
}

TEST(RenderSessionProbe, BackendAutoPreservesStrictDeviceAndPrecisionRequests) {
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SiriusConfig config = SiriusConfig::Defaults();
    config.metric.name = "Kerr";
    config.backend.preferred = "auto";
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto devices = backend::EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    for (const auto& invalid :
         {std::string("-1"), std::string("1tail"), std::to_string(devices->size())}) {
        sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", invalid.c_str());
        const auto adapted = MakeSessionConfig(config);
        ASSERT_FALSE(adapted) << "auto silently ignored selector " << invalid;
        EXPECT_EQ(adapted.error().domain(), base::ErrorDomain::kConfiguration);
        EXPECT_EQ(adapted.error().operation(), "select Vulkan device");
    }
    {
        sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", nullptr);
        sirius::test::ScopedEnvironmentVariable invalid_precision("SIRIUS_PRECISION", "fp128");
        const auto adapted = MakeSessionConfig(config);
        ASSERT_FALSE(adapted);
        EXPECT_EQ(adapted.error().domain(), base::ErrorDomain::kConfiguration);
        EXPECT_EQ(adapted.error().operation(), "select precision rung");
    }
#endif
    // Forced CPU and CPU-only scenes do not consult unrelated GPU controls.
    sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", "invalid");
    sirius::test::ScopedEnvironmentVariable invalid_precision("SIRIUS_PRECISION", "fp128");
    config.backend.preferred = "cpu";
    const auto pinned = MakeSessionConfig(config);
    ASSERT_TRUE(pinned) << pinned.error().Description();
    EXPECT_EQ(pinned->backend, render::RenderBackend::Cpu);
    config.backend.preferred = "auto";
    config.metric.name = "Reissner-Nordstrom";
    config.disk_enabled = false;
    const auto cpu_only = MakeSessionConfig(config);
    ASSERT_TRUE(cpu_only) << cpu_only.error().Description();
    EXPECT_EQ(cpu_only->backend, render::RenderBackend::Cpu);
}

TEST(RenderSessionProbe, BackendAutoUsesCpuWithNoIcdAndKeepsExplicitVulkanIntent) {
    sirius::test::ScopedEnvironmentVariable packaged_provider("SIRIUS_PACKAGED_SOFTWARE_VULKAN",
                                                              nullptr);
    sirius::test::ScopedEnvironmentVariable icd("VK_ICD_FILENAMES", "/sirius/missing-icd.json");
    sirius::test::ScopedEnvironmentVariable drivers("VK_DRIVER_FILES", "/sirius/missing-icd.json");
    sirius::test::ScopedEnvironmentVariable additional("VK_ADD_DRIVER_FILES", "");
    sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", nullptr);
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SiriusConfig config = SiriusConfig::Defaults();
    config.metric.name = "Kerr";
    config.backend.preferred = "auto";
    const auto automatic = MakeSessionConfig(config);
    ASSERT_TRUE(automatic) << automatic.error().Description();
    EXPECT_EQ(automatic->backend, render::RenderBackend::Cpu);
    config.backend.preferred = "vulkan";
    const auto explicit_gpu = MakeSessionConfig(config);
    ASSERT_TRUE(explicit_gpu) << explicit_gpu.error().Description();
    EXPECT_EQ(explicit_gpu->backend, render::RenderBackend::Vulkan);
}

TEST(RenderSessionProbe, ConfigurationConversionPreservesObserverAndDiskControls) {
    SiriusConfig config = SiriusConfig::Defaults();
    config.backend.preferred = "cpu";
    config.observer.azimuth = 37.5;
    config.metric.temperature_model = "ShakuraSunyaev";
    config.metric.disk_temperature = 42000.0f;
    config.render.thread_count = 7;
    config.observer.camera_beta_forward = 0.1;
    config.observer.lens_model = "ThinLens";
    config.observer.focal_length = 85.0f;
    config.observer.aperture = 1.4f;
    config.observer.focus_distance = 40.0f;
    config.color_mode = "Polarisation";

    const auto adapted = MakeSessionConfig(config);
    ASSERT_TRUE(adapted.has_value()) << adapted.error().Description();
    const SessionConfig session = *adapted;
    EXPECT_NEAR(session.observer_azimuth, 37.5 * std::numbers::pi / 180.0, 1e-12);
    EXPECT_EQ(session.temperature_model, render::DiskTemperatureModel::ShakuraSunyaev);
    EXPECT_FLOAT_EQ(session.disk_temperature_scale, 42000.0f);
    EXPECT_EQ(session.thread_count, 7);
    EXPECT_DOUBLE_EQ(session.camera_beta_forward, 0.1);
    EXPECT_EQ(session.lens_type, core::LensType::ThinLens);
    EXPECT_FLOAT_EQ(session.camera_focal_length, 85.0f);
    EXPECT_FLOAT_EQ(session.camera_aperture, 1.4f);
    EXPECT_FLOAT_EQ(session.camera_focus_distance, 40.0f);
    EXPECT_EQ(session.tonemapper, core::TonemapType::AcesFit);
    EXPECT_EQ(session.color_mode, core::color_modes::Mode::Polarisation);
    EXPECT_TRUE(session.enable_polarisation);

    config.metric.temperature_model = "UnknownTemperature";
    EXPECT_FALSE(MakeSessionConfig(config).has_value());
    config.metric.temperature_model = "NovikovThorne";
    config.observer.lens_model = "UnknownLens";
    EXPECT_FALSE(MakeSessionConfig(config).has_value());
    config.observer.lens_model = "Pinhole";
    config.film.preset = "UnknownFilm";
    EXPECT_FALSE(MakeSessionConfig(config).has_value());
    config.film.preset = "Interstellar";
    config.observer.lens_model = "Fisheye";
    config.observer.focal_length = core::kDefaultCameraFocalLength;
    config.observer.aperture = core::kDefaultCameraAperture;
    config.observer.focus_distance = core::kDefaultCameraFocusDistance;
    EXPECT_EQ(MakeSessionConfig(config)->lens_type, core::LensType::Fisheye);

    SessionConfig malformed = session;
    malformed.width = 1;
    malformed.height = 1;
    malformed.tile_size = 1;
    malformed.samples_per_pixel = 1;
    malformed.enable_parallel_rendering = false;
    malformed.thread_count = 0;
    malformed.temperature_model = static_cast<render::DiskTemperatureModel>(255);
    RenderSession cpu_session;
    const auto invalid_temperature = cpu_session.Configure(malformed);
    ASSERT_FALSE(invalid_temperature);
    EXPECT_EQ(invalid_temperature.error().domain(), base::ErrorDomain::kConfiguration);
    EXPECT_NE(invalid_temperature.error().detail().find("temperature model"), std::string::npos);

    malformed.temperature_model = render::DiskTemperatureModel::NovikovThorne;
    malformed.color_mode = core::color_modes::Mode::TrueColor;
    malformed.enable_polarisation = true;
    RenderSession polarisation_session;
    EXPECT_FALSE(polarisation_session.Configure(malformed));

    malformed.color_mode = core::color_modes::Mode::Polarisation;
    malformed.enable_polarisation = false;
    RenderSession polarisation_colour_session;
    EXPECT_FALSE(polarisation_colour_session.Configure(malformed));

    malformed.color_mode = static_cast<core::color_modes::Mode>(255);
    RenderSession invalid_colour_session;
    EXPECT_FALSE(invalid_colour_session.Configure(malformed));

    malformed.color_mode = core::color_modes::Mode::TrueColor;
    malformed.tonemapper = static_cast<core::TonemapType>(255);
    RenderSession invalid_tonemapper_session;
    EXPECT_FALSE(invalid_tonemapper_session.Configure(malformed));

    malformed.tonemapper = core::TonemapType::AcesFit;
    malformed.metric_id = core::MetricId::Schwarzschild;
    malformed.black_hole_spin = 0.4;
    RenderSession mismatched_metric_session;
    EXPECT_FALSE(mismatched_metric_session.Configure(malformed));

    malformed.metric_id = core::MetricId::KerrNewman;
    malformed.black_hole_spin = 0.4;
    malformed.black_hole_charge = 0.2;
    malformed.enable_disk = true;
    RenderSession charged_disk_session;
    EXPECT_FALSE(charged_disk_session.Configure(malformed));

    malformed.metric_id = core::MetricId::Minkowski;
    malformed.black_hole_mass = 0.0;
    malformed.black_hole_spin = 0.0;
    malformed.black_hole_charge = 0.0;
    malformed.enable_disk = true;
    RenderSession inapplicable_disk_session;
    EXPECT_FALSE(inapplicable_disk_session.Configure(malformed));

    malformed.metric_id = core::MetricId::Schwarzschild;
    malformed.black_hole_mass = 1.0;
    malformed.black_hole_spin = 0.0;
    malformed.black_hole_charge = 0.0;
    malformed.enable_disk = true;
    malformed.width = 0;
    RenderSession invalid_dimensions_session;
    EXPECT_FALSE(invalid_dimensions_session.Configure(malformed));
}

TEST(RenderSessionProbe, BolometricDiskLookIsSelectedOnlyByName) {
    SiriusConfig config = SiriusConfig::Defaults();
    config.backend.preferred = "cpu";
    const auto standard = MakeSessionConfig(config);
    ASSERT_TRUE(standard.has_value()) << standard.error().Description();
    EXPECT_EQ(standard->color_mode, core::color_modes::Mode::TrueColor);
    config.color_mode = "Bolometric";
    const auto named = MakeSessionConfig(config);
    ASSERT_TRUE(named.has_value()) << named.error().Description();
    EXPECT_EQ(named->color_mode, core::color_modes::Mode::Bolometric);
}

TEST(RenderSessionProbe, InMemoryPreviewRejectsInactiveOutputPath) {
    const auto preview_path =
        std::filesystem::temp_directory_path() / "sirius_in_memory_preview_must_not_exist.ppm";
    std::filesystem::remove(preview_path);
    SessionConfig preview;
    preview.width = 8;
    preview.height = 8;
    preview.tile_size = 8;
    preview.samples_per_pixel = 1;
    preview.enable_parallel_rendering = false;
    preview.metric_id = core::MetricId::Minkowski;
    preview.black_hole_mass = 0.0;
    preview.enable_disk = false;
    preview.write_output = false;
    preview.output_path = preview_path.string();
    RenderSession preview_session;
    EXPECT_FALSE(preview_session.Configure(preview));
    EXPECT_FALSE(std::filesystem::exists(preview_path));
}

}  // namespace sirius::app::test
