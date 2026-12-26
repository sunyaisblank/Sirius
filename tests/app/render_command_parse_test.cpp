// Render-command argument parsing tests. These are the CLI parsing tests the
// July ledger (item 8) recorded as never linked to the CLI objects; they are
// linked here. The parse path is driven through the public Execute contract: a
// trailing unrecognised option stops parsing before any render runs, leaving the
// config populated for inspection. Every case that can dispatch a render lives
// in the structurally separate render-test executable.

#include "sirius/app/cli/render_command.h"
#include "sirius/app/cli/view_command.h"
#include "sirius/app/config/config_loader.h"
#include "sirius/app/config/config_schema.h"
#include "sirius/app/config/session_config_adapter.h"
#include "sirius/app/viewer/interactive_viewer.h"

#include <gtest/gtest.h>

#include "support/scoped_temporary_directory.h"
#include <nlohmann/json.hpp>

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <mutex>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace sirius::app::test {

// Drive Execute with a trailing sentinel option so parsing populates the config
// then declines before validation or rendering.
constexpr const char* kStopSentinel = "--stop-before-render";

TEST(RenderCommandParse, UsageNamesTheFitWithoutAdvertisingAnAcesTransform) {
    const std::string usage = RenderCommand{}.Usage();
    EXPECT_NE(usage.find("Tonemapper: ACESFit"), std::string::npos);
    EXPECT_NE(usage.find("not an ACES Output Transform"), std::string::npos);
    EXPECT_EQ(usage.find("Tonemapper: ACES,"), std::string::npos);
}

TEST(RenderCommandParse, UsageDeclaresTemporalTransferFailClosed) {
    const std::string usage = RenderCommand{}.Usage();
    EXPECT_NE(usage.find("Temporal Disk (declared but fail-closed)"), std::string::npos);
    EXPECT_NE(usage.find("not represented; rejected"), std::string::npos);
    EXPECT_EQ(usage.find("Enable CPU temporal integration"), std::string::npos);
}

TEST(RenderCommandParse, SkyFileReachesTheSessionAndExcludesPointStars) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_NE(cmd.Execute({"--sky", "chosen.exr", kStopSentinel}, globals, config), 0);
    EXPECT_EQ(config.sky_file, "chosen.exr");
    const auto session = MakeSessionConfig(config);
    ASSERT_TRUE(session);
    EXPECT_EQ(session->sky_path, "chosen.exr");
    EXPECT_TRUE(ConfigLoader::Validate(config).empty());
    config.point_starfield = true;
    EXPECT_FALSE(ConfigLoader::Validate(config).empty());
}

TEST(RenderCommandParse, BasicFlagsMapToConfig) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    std::vector<std::string> args = {
        "-w",  "640", "-h", "360",   "-s", "16",    "-m",           "Kerr",         "-a",
        "0.9", "-d",  "40", "--fov", "75", "--cpu", "--color-mode", "Polarisation", kStopSentinel};

    int rc = cmd.Execute(args, globals, config);

    EXPECT_EQ(rc, 1);  // Sentinel stops the run.
    EXPECT_EQ(config.render.width, 640);
    EXPECT_EQ(config.render.height, 360);
    EXPECT_EQ(config.render.samples_per_pixel, 16);
    EXPECT_EQ(config.metric.name, "Kerr");
    EXPECT_DOUBLE_EQ(config.metric.spin, 0.9);
    EXPECT_DOUBLE_EQ(config.observer.distance, 40.0);
    EXPECT_DOUBLE_EQ(config.observer.fov, 75.0);
    EXPECT_EQ(config.backend.preferred, "cpu");
    EXPECT_EQ(config.color_mode, "Polarisation");
}

TEST(RenderCommandParse, RepresentedVolumetricAndFilmFlagsSetEnables) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    std::vector<std::string> args = {"--volumetric",  "--turbulence", "--corona",  "--film",
                                     "--film-preset", "Interstellar", "--no-disk", kStopSentinel};

    int rc = cmd.Execute(args, globals, config);

    EXPECT_EQ(rc, 1);
    EXPECT_TRUE(config.volumetric.enabled);
    EXPECT_TRUE(config.volumetric.enable_turbulence);
    EXPECT_TRUE(config.volumetric.enable_corona);
    EXPECT_TRUE(config.film.enabled);
    EXPECT_EQ(config.film.preset, "Interstellar");
    EXPECT_FALSE(config.disk_enabled);
}

TEST(RenderCommandParse, FeatureParametersSelectTheirOwningModels) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    config.disk_enabled = false;
    config.postprocess.enable_bloom = false;

    EXPECT_EQ(cmd.Execute({"--focal-length",
                           "85",
                           "--h-power",
                           "0.3",
                           "--tau",
                           "12",
                           "--vol-samples",
                           "8",
                           "--grain",
                           "0.2",
                           "--halation",
                           "0.1",
                           "--vignette",
                           "0.4",
                           "--bloom-threshold",
                           "0.2",
                           "--disk-temperature",
                           "42000",
                           "--doppler-beaming",
                           "off",
                           "--color-mode",
                           "RedshiftMap",
                           kStopSentinel},
                          globals, config),
              1);
    EXPECT_EQ(config.observer.lens_model, "ThinLens");
    EXPECT_TRUE(config.volumetric.enabled);
    EXPECT_TRUE(config.film.enabled);
    EXPECT_TRUE(config.postprocess.enable_bloom);
    EXPECT_TRUE(config.disk_enabled);

    config.observer.focal_length = 85.0f;
    config.observer.aperture = 1.4f;
    config.observer.focus_distance = 40.0f;
    EXPECT_EQ(cmd.Execute({"--lens", "Fisheye", kStopSentinel}, globals, config), 1);
    EXPECT_EQ(config.observer.lens_model, "Fisheye");
    EXPECT_FLOAT_EQ(config.observer.focal_length, core::kDefaultCameraFocalLength);
    EXPECT_FLOAT_EQ(config.observer.aperture, core::kDefaultCameraAperture);
    EXPECT_FLOAT_EQ(config.observer.focus_distance, core::kDefaultCameraFocusDistance);
}

TEST(RenderCommandParse, MotionBlurAndWormholeTopologyReachTheValidatedSchema) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    EXPECT_EQ(cmd.Execute({"--motion-blur", "--shutter-time", "0.25", "--motion-samples", "7",
                           "--wormhole-topology", "two-sheet", kStopSentinel},
                          globals, config),
              1);
    EXPECT_TRUE(config.motion_blur.enabled);
    EXPECT_FLOAT_EQ(config.motion_blur.shutter_time, 0.25f);
    EXPECT_EQ(config.motion_blur.samples, 7);
    EXPECT_EQ(config.metric.wormhole_topology, "TwoSheet");
}

TEST(RenderCommandParse, ExoticMetricScalesReachTheValidatedSchema) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    EXPECT_EQ(cmd.Execute({"--throat-radius", "4", "--warp-velocity", "2", "--bubble-radius", "3",
                           "--bubble-sigma", "5", kStopSentinel},
                          globals, config),
              1);
    EXPECT_DOUBLE_EQ(config.metric.throat_radius, 4.0);
    EXPECT_DOUBLE_EQ(config.metric.warp_velocity, 2.0);
    EXPECT_DOUBLE_EQ(config.metric.bubble_radius, 3.0);
    EXPECT_DOUBLE_EQ(config.metric.bubble_sigma, 5.0);
}

TEST(RenderCommandParse, UnknownMetricFailsValidation) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    // Parses cleanly, then validation rejects the unknown metric name.
    int rc = cmd.Execute({"--cpu", "-m", "NotAMetric"}, globals, config);
    EXPECT_EQ(rc, 1);
    EXPECT_EQ(config.metric.name, "NotAMetric");
}

TEST(RenderCommandParse, UnknownOptionRejected) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    int rc = cmd.Execute({"--not-a-flag"}, globals, config);
    EXPECT_EQ(rc, 1);

    globals.json_output = true;
    ::testing::internal::CaptureStdout();
    rc = cmd.Execute({"--not-a-flag"}, globals, config);
    const auto report = nlohmann::json::parse(::testing::internal::GetCapturedStdout());
    EXPECT_EQ(rc, 1);
    EXPECT_EQ(report.at("success"), false);
    EXPECT_EQ(report.at("state"), "Failed");
    EXPECT_EQ(report.at("phase"), "arguments");
    EXPECT_EQ(report.at("error"), "Unknown option: --not-a-flag");
}

TEST(RenderCommandParse, MissingOutputDirectoryDeclinesBeforeRendering) {
    RenderCommand cmd;
    GlobalOptions globals;
    globals.json_output = true;
    SiriusConfig config = SiriusConfig::Defaults();
    ::testing::internal::CaptureStdout();
    const int rc = cmd.Execute(
        {"--cpu", "-w", "128", "-h", "128", "-s", "1", "-o", "sirius-absent-directory/x.ppm"},
        globals, config);
    const auto report = nlohmann::json::parse(::testing::internal::GetCapturedStdout());
    EXPECT_EQ(rc, 1);
    EXPECT_EQ(report.at("phase"), "arguments");
}

TEST(RenderCommandParse, TrailingNumericGarbageRejected) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--width", "512junk"}, globals, config), 1);
}

TEST(RenderCommandParse, NonFiniteNumericValueRejected) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--spin", "nan"}, globals, config), 1);
}

TEST(RenderCommandParse, UnexpectedPositionalArgumentRejected) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"unclaimed-scene-name"}, globals, config), 1);
}

TEST(RenderCommandParse, MetricOverrideDefaultsMassWithoutDiscardingExplicitInput) {
    GlobalOptions globals;
    for (const char* metric : {"Minkowski", "Morris-Thorne", "Alcubierre"}) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        EXPECT_NE(cmd.Execute({"--cpu", "--metric", metric, "--mass", "1", "--no-disk", "--width",
                               "128", "--height", "128", "--samples", "1"},
                              globals, config),
                  0)
            << metric;
        EXPECT_DOUBLE_EQ(config.metric.mass, 1.0) << metric;
    }

    RenderCommand cmd;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(
        cmd.Execute({"--metric", "Morris-Thorne", "--no-disk", "--width", "64"}, globals, config),
        1);
    EXPECT_DOUBLE_EQ(config.metric.mass, 0.0);

    config = SiriusConfig::Defaults();
    config.metric.mass = 10.0;
    EXPECT_EQ(cmd.Execute({"--metric", "Kerr", "--width", "64"}, globals, config), 1);
    EXPECT_DOUBLE_EQ(config.metric.mass, 10.0);
}

TEST(RenderCommandParse, BareMetricSelectionGivesAValidConfiguration) {
    GlobalOptions globals;
    for (const char* metric :
         {"Minkowski", "Schwarzschild", "Kerr", "ReissnerNordstrom", "KerrNewman", "DeSitter",
          "SchwarzschildDeSitter", "MorrisThorne", "Alcubierre"}) {
        SCOPED_TRACE(metric);
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        // The narrow width stops the command at validation, before any render.
        EXPECT_EQ(cmd.Execute({"--metric", metric, "--width", "64"}, globals, config), 1);
        config.render.width = SiriusConfig::Defaults().render.width;
        const auto errors = ConfigLoader::Validate(config);
        EXPECT_TRUE(errors.empty()) << errors.front();
        const std::string name = metric;
        EXPECT_EQ(config.disk_enabled, name == "Schwarzschild" || name == "Kerr");
    }
}

TEST(RenderCommandParse, MetricDefaultsDoNotReplaceExplicitDiskOrLambda) {
    GlobalOptions globals;
    for (const std::vector<std::string>& extra :
         {std::vector<std::string>{"--disk-temperature", "6000"},
          {"--volumetric"},
          {"--cinematic"},
          {"--doppler-beaming", "on"}}) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        std::vector<std::string> args = {"--metric", "Kerr-Newman"};
        args.insert(args.end(), extra.begin(), extra.end());
        EXPECT_EQ(cmd.Execute(args, globals, config), 1) << extra.front();
        EXPECT_TRUE(config.disk_enabled) << extra.front();
    }
    RenderCommand cmd;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--metric", "de-Sitter", "--lambda", "0"}, globals, config), 1);
    EXPECT_DOUBLE_EQ(config.metric.cosmological_constant, 0.0);

    config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--metric", "Kerr", "--no-disk", "--width", "64"}, globals, config), 1);
    EXPECT_FALSE(config.disk_enabled);
}

// An invalid tile size stops each command at validation, before any render.
TEST(RenderCommandParse, SpinAloneSelectsKerrAndRetrogradeNegatesIt) {
    GlobalOptions globals;
    const auto parse = [&globals](std::vector<std::string> args) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        args.insert(args.end(), {"-t", "7"});
        EXPECT_EQ(cmd.Execute(args, globals, config), 1);
        return config;
    };
    EXPECT_EQ(parse({"-a", "0.9"}).metric.name, "Kerr");
    EXPECT_EQ(parse({"--spin", "-0.5"}).metric.name, "Kerr");
    EXPECT_EQ(parse({"-a", "0"}).metric.name, "Schwarzschild");
    EXPECT_EQ(parse({"-a", "0.9", "-m", "Schwarzschild"}).metric.name, "Schwarzschild");
    for (const auto& args : {std::vector<std::string>{"--retrograde", "-a", "0.9"},
                             std::vector<std::string>{"-a", "-0.9", "--retrograde"}}) {
        const auto config = parse(args);
        EXPECT_EQ(config.metric.name, "Kerr");
        EXPECT_DOUBLE_EQ(config.metric.spin, -0.9);
    }
}

TEST(RenderCommandParse, QualityPresetsYieldToExplicitOptionsInAnyOrder) {
    GlobalOptions globals;
    for (const auto& args :
         {std::vector<std::string>{"--quality", "final", "-s", "3", "-t", "7"},
          std::vector<std::string>{"-s", "3", "--quality", "final", "-t", "7"}}) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        EXPECT_EQ(cmd.Execute(args, globals, config), 1);
        EXPECT_EQ(config.render.width, 3840);
        EXPECT_EQ(config.render.height, 2160);
        EXPECT_EQ(config.render.samples_per_pixel, 3);
    }
    RenderCommand cmd;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--quality", "best"}, globals, config), 1);
}

TEST(RenderCommandParse, CinematicKeepsExplicitValuesInAnyOrder) {
    GlobalOptions globals;
    nlohmann::json first;
    for (const auto& args :
         {std::vector<std::string>{"--exposure", "2", "--no-bloom", "--cinematic", "-t", "7"},
          std::vector<std::string>{"--cinematic", "--exposure", "2", "--no-bloom", "-t", "7"}}) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        EXPECT_EQ(cmd.Execute(args, globals, config), 1);
        EXPECT_FLOAT_EQ(config.postprocess.exposure, 2.0f);
        EXPECT_FALSE(config.postprocess.enable_bloom);
        EXPECT_FLOAT_EQ(config.postprocess.contrast, 1.1f);
        EXPECT_TRUE(config.volumetric.enabled);
        if (first.is_null())
            first = config;
        else
            EXPECT_EQ(nlohmann::json(config), first);
    }
}

TEST(RenderCommandParse, IntegerOptionsRejectFractionsAndBooleans) {
    GlobalOptions globals;
    globals.json_output = true;
    for (const char* value : {"1.5", "true", "", "99999999999"}) {
        RenderCommand cmd;
        SiriusConfig config = SiriusConfig::Defaults();
        ::testing::internal::CaptureStdout();
        const int rc = cmd.Execute({"--samples", value}, globals, config);
        const auto report = nlohmann::json::parse(::testing::internal::GetCapturedStdout());
        EXPECT_EQ(rc, 1);
        EXPECT_NE(report.at("error").get<std::string>().find("whole number"), std::string::npos);
    }
}

#if defined(_WIN32)
TEST(RenderCommandParse, AdmissionDemandFollowsTheResolvedSession) {
    render::SessionConfig session;
    session.width = 640;
    session.height = 360;
    session.samples_per_pixel = 16;
    session.backend = render::RenderBackend::Cpu;
    auto demand = SessionDemand(session);
    EXPECT_EQ(demand.width, 640);
    EXPECT_EQ(demand.height, 360);
    EXPECT_EQ(demand.samples, 16);
    EXPECT_FALSE(demand.vulkan);
    EXPECT_GT(demand.sky_texels, 0U);
    EXPECT_EQ(demand.catalogue_stars, 0U);
    session.backend = render::RenderBackend::Vulkan;
    session.point_starfield = true;
    demand = SessionDemand(session);
    EXPECT_TRUE(demand.vulkan);
    EXPECT_EQ(demand.sky_texels, 0U);
    EXPECT_EQ(demand.catalogue_stars, session.point_starfield_config.star_count);
}
#endif

TEST(ViewCommandOperational, StrictParsingAndSessionProjection) {
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    ViewCommand view;
    EXPECT_EQ(view.Execute({"--width", "512junk"}, globals, config), 1);
    EXPECT_EQ(view.Execute({"--unknown-view-option"}, globals, config), 1);

    ViewerConfig viewer_config;
    viewer_config.backend = render::RenderBackend::Vulkan;
    viewer_config.metric_id = core::MetricId::Kerr;
    viewer_config.enable_volumetric = true;
    viewer_config.session_template.tile_size = 8;
    viewer_config.session_template.thread_count = 7;
    viewer_config.session_template.enable_parallel_rendering = false;
    viewer_config.session_template.enable_bloom = false;
    viewer_config.session_template.exposure = 1.25f;
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(viewer_config));
    viewer.SetCameraPosition(40.0, 1.0, 0.25);
    const render::SessionConfig projected = viewer.CreateSessionConfig(320, 180, 3);
    EXPECT_EQ(projected.backend, render::RenderBackend::Vulkan);
    EXPECT_EQ(projected.metric_id, core::MetricId::Kerr);
    EXPECT_DOUBLE_EQ(projected.observer_azimuth, 0.25);
    EXPECT_TRUE(projected.enable_disk);
    EXPECT_TRUE(projected.enable_volumetric_disk);
    EXPECT_FALSE(projected.enable_jets);
    EXPECT_FALSE(projected.write_output);
    EXPECT_EQ(projected.tile_size, render::SessionConfig{}.tile_size);
    EXPECT_EQ(projected.thread_count, 0);
    EXPECT_TRUE(projected.enable_parallel_rendering);
    EXPECT_FALSE(projected.enable_bloom);
    EXPECT_FLOAT_EQ(projected.exposure, 1.25f);

    viewer.SetCameraPosition(40.0, 1.0, 10.0 * core::constants::math::kPi + 0.5);
    const render::SessionConfig wrapped = viewer.CreateSessionConfig(320, 180, 3);
    EXPECT_NEAR(wrapped.observer_azimuth, 0.5, 1.0e-12);
    EXPECT_FALSE(render::SessionConfigIssue(wrapped).has_value());

    ViewerConfig invalid = viewer_config;
    invalid.refinement_levels = 0;
    InteractiveViewer invalid_viewer;
    EXPECT_FALSE(invalid_viewer.Initialise(invalid));

    invalid = viewer_config;
    invalid.session_template.exposure = std::numeric_limits<float>::infinity();
    EXPECT_FALSE(invalid_viewer.Initialise(invalid));

    invalid = viewer_config;
    invalid.enable_disk = false;
    EXPECT_FALSE(invalid_viewer.Initialise(invalid));
}

TEST(ViewCommandOperational, RelativisticJetsDeclineBeforeViewerInitialisation) {
    ViewCommand view;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(view.Execute({"--jets"}, globals, config), 1);
}

TEST(ViewCommandOperational, RefinementLadderPreservesRequestedDimensions) {
    const auto check = [](const ViewerConfig& config) {
        InteractiveViewer viewer;
        ASSERT_TRUE(viewer.Initialise(config));
        int previous_width = config.preview_width;
        int previous_height = config.preview_height;
        for (int level = 0; level < config.refinement_levels; ++level) {
            SCOPED_TRACE(level);
            int width = 0;
            int height = 0;
            viewer.GetResolutionForLevel(level, width, height);
            EXPECT_GE(width, previous_width);
            EXPECT_GE(height, previous_height);
            EXPECT_LE(width, config.final_width);
            EXPECT_LE(height, config.final_height);
            if (level == config.refinement_levels - 1) {
                EXPECT_EQ(width, config.final_width);
                EXPECT_EQ(height, config.final_height);
            } else if (level == 0) {
                EXPECT_EQ(width, config.preview_width);
                EXPECT_EQ(height, config.preview_height);
            }
            const auto session = viewer.CreateSessionConfig(width, height, 1);
            EXPECT_EQ(session.width, width);
            EXPECT_EQ(session.height, height);
            EXPECT_FALSE(render::SessionConfigIssue(session).has_value());
            previous_width = width;
            previous_height = height;
        }
    };
    ASSERT_NO_FATAL_FAILURE(check(ViewerConfig{}));

    ViewerConfig vulkan;
    vulkan.backend = render::RenderBackend::Vulkan;
    vulkan.preview_width = 32;
    vulkan.preview_height = 24;
    vulkan.final_width = 1024;
    vulkan.final_height = 768;
    ASSERT_NO_FATAL_FAILURE(check(vulkan));

    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 257;
    config.final_height = 129;
    ASSERT_NO_FATAL_FAILURE(check(config));

    config.final_width = 67;
    config.final_height = 65;
    config.refinement_levels = 1;
    ASSERT_NO_FATAL_FAILURE(check(config));

    config.preview_width = 67;
    config.preview_height = 65;
    config.final_width = 69;
    config.final_height = 67;
    config.refinement_levels = 32;
    ASSERT_NO_FATAL_FAILURE(check(config));

    config.final_width = 8192;
    config.final_height = 8192;
    ASSERT_NO_FATAL_FAILURE(check(config));
}

TEST(ViewCommandOperational, EquidistantViewerCanZoomToTheAntipode) {
    ViewerConfig config;
    config.observer_fov = 360;
    InteractiveViewer viewer;
    EXPECT_FALSE(viewer.Initialise(config));
    config.session_template.lens_type = core::LensType::Fisheye;
    ASSERT_TRUE(viewer.Initialise(config));
    viewer.ProcessScroll(2);
    EXPECT_FLOAT_EQ(viewer.GetCameraState().fov, 356);
    viewer.ProcessScroll(-3);
    EXPECT_FLOAT_EQ(viewer.GetCameraState().fov, 360);
}

TEST(ViewCommandOperational, InputStateHandlesPressRepeatReleaseMouseAndScroll) {
    ViewerConfig config;
    config.move_speed = 2.0f;
    config.mouse_sensitivity = 0.01f;
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(config));

    const auto initial = viewer.GetCameraState();
    viewer.ProcessKey(87, 1);  // W press.
    viewer.UpdateCamera(0.5f);
    const auto pressed = viewer.GetCameraState();
    EXPECT_LT(pressed.r, initial.r);
    EXPECT_TRUE(viewer.GetRefinementState().needs_restart)
        << "camera input did not request progressive-refinement restart";

    viewer.ProcessKey(87, 2);  // W repeat must remain held.
    viewer.UpdateCamera(0.5f);
    const auto repeated = viewer.GetCameraState();
    EXPECT_LT(repeated.r, pressed.r);

    viewer.ProcessKey(87, 0);  // W release.
    viewer.UpdateCamera(0.5f);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().r, repeated.r);
    viewer.UpdateCamera(std::numeric_limits<float>::quiet_NaN());
    viewer.UpdateCamera(-1.0f);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().r, repeated.r);

    viewer.ProcessMouseMove(100.0, 100.0, false);
    viewer.ProcessMouseMove(110.0, 105.0, true);
    const auto mouse = viewer.GetCameraState();
    EXPECT_GT(mouse.phi, repeated.phi);
    EXPECT_GT(mouse.theta, repeated.theta);

    viewer.ProcessMouseMove(std::numeric_limits<double>::quiet_NaN(), 0.0, true);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().phi, mouse.phi);

    viewer.ProcessScroll(1000.0);
    EXPECT_FLOAT_EQ(viewer.GetCameraState().fov, 10.0f);
    viewer.ProcessScroll(-1000.0);
    EXPECT_FLOAT_EQ(viewer.GetCameraState().fov, 120.0f);
    viewer.ProcessScroll(std::numeric_limits<double>::infinity());
    EXPECT_FLOAT_EQ(viewer.GetCameraState().fov, 120.0f);

    viewer.SetCameraPosition(std::numeric_limits<double>::infinity(), 1.0, 0.0);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().r, repeated.r);
    viewer.SetCameraPosition(1.0, 0.0, 0.5);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().r, 5.0);
    EXPECT_DOUBLE_EQ(viewer.GetCameraState().theta, 0.1);

    // A stopped window may never deliver its final key release. Reinitialising
    // must begin a fresh input epoch without moving the new camera.
    for (const int key : {87, 83, 65, 68, 81, 69}) {
        viewer.ProcessKey(key, 1);
        viewer.Stop();
        ASSERT_TRUE(viewer.Initialise(config));
        const auto reset = viewer.GetCameraState();
        EXPECT_FALSE(reset.move_forward);
        EXPECT_FALSE(reset.move_backward);
        EXPECT_FALSE(reset.move_left);
        EXPECT_FALSE(reset.move_right);
        EXPECT_FALSE(reset.move_up);
        EXPECT_FALSE(reset.move_down);
        viewer.UpdateCamera(0.5f);
        const auto idle = viewer.GetCameraState();
        EXPECT_DOUBLE_EQ(idle.r, config.observer_distance);
        EXPECT_DOUBLE_EQ(idle.theta, config.observer_inclination);
        EXPECT_DOUBLE_EQ(idle.phi, config.observer_azimuth);
        EXPECT_FLOAT_EQ(idle.fov, config.observer_fov);
        EXPECT_FALSE(viewer.GetRefinementState().needs_restart);
    }

    viewer.ProcessKey(87, 1);
    viewer.UpdateCamera(0.5f);
    EXPECT_LT(viewer.GetCameraState().r, config.observer_distance);
    viewer.ProcessKey(87, 0);

    ViewerConfig scaled = config;
    scaled.black_hole_mass = 10.0;
    scaled.observer_distance = 50.0;
    InteractiveViewer scaled_viewer;
    ASSERT_TRUE(scaled_viewer.Initialise(scaled));
    scaled_viewer.SetCameraPosition(1.0, 1.0, 0.0);
    EXPECT_DOUBLE_EQ(scaled_viewer.GetCameraState().r, 50.0);
    scaled_viewer.SetCameraPosition(20000.0, 1.0, 0.0);
    EXPECT_DOUBLE_EQ(scaled_viewer.GetCameraState().r, 10000.0);
}

TEST(ViewCommandOperational, SpinRenamesOnlyTheVacuumMetrics) {
    MetricConfig metric;
    ApplyViewSpin(metric, -0.5);
    EXPECT_EQ(metric.name, "Kerr");
    EXPECT_DOUBLE_EQ(metric.spin, -0.5);
    ApplyViewSpin(metric, 0.0);
    EXPECT_EQ(metric.name, "Schwarzschild");
    metric.name = "KerrNewman";
    ApplyViewSpin(metric, 0.5);
    EXPECT_EQ(metric.name, "KerrNewman");

    ViewerConfig config;
    config.black_hole_spin = -0.5;
    InteractiveViewer viewer;
    EXPECT_TRUE(viewer.Initialise(config));
    config.metric_id = core::MetricId::Schwarzschild;
    EXPECT_FALSE(viewer.Initialise(config));
}

TEST(ViewCommandOperational, AutoPreviewsOnCpuAndLeavesThreadsFree) {
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_TRUE(PreviewsOnCpu(config));
    config.metric.name = "Kerr";
    EXPECT_TRUE(PreviewsOnCpu(config));
    config.ray_bundles = true;
    EXPECT_FALSE(PreviewsOnCpu(config));
    config.ray_bundles = false;
    config.backend.preferred = "vulkan";
    EXPECT_FALSE(PreviewsOnCpu(config));

    EXPECT_EQ(ViewerThreads(0), 1);
    EXPECT_EQ(ViewerThreads(2), 1);
    EXPECT_EQ(ViewerThreads(8), 6);
    EXPECT_EQ(ViewerThreads(32), 28);
#if defined(_WIN32)
    render::SessionConfig session;
    EXPECT_FALSE(ViewerRenderDemand(session, 1).vulkan);
    session.backend = render::RenderBackend::Vulkan;
    EXPECT_TRUE(ViewerRenderDemand(session, 1).vulkan);
#endif
}

TEST(ViewCommandOperational, PassSizesFollowTheRateAndAreTracedOnce) {
    // 1920x1080: no measurement gives the 64-pixel floor; a tenth of a second
    // at 1,296,000 samples/s is 480x270 pixels.
    EXPECT_EQ(MotionResolution(0, 1920, 1080, 64), std::pair(64, 36));
    EXPECT_EQ(MotionResolution(1296000, 1920, 1080, 64), std::pair(480, 270));
    EXPECT_EQ(MotionResolution(1e12, 1920, 1080, 64), std::pair(1920, 1080));

    ViewerConfig config;
    config.preview_width = 480;
    config.preview_height = 270;
    EXPECT_EQ(RefinementAfter(config, 0, 0).level, 0);
    EXPECT_EQ(RefinementAfter(config, 480, 270).level, 1);
    const auto last = RefinementAfter(config, 1920, 1080);
    EXPECT_EQ(last.level, 3);
    EXPECT_EQ(last.pass, 1);
    EXPECT_FALSE(last.complete);
    config.samples_per_level = 1;
    EXPECT_TRUE(RefinementAfter(config, 1920, 1080).complete);

    // Unfinished tiles (alpha zero) show the previous frame.
    std::vector<float> partial{0, 0, 0, 0, 0.5f, 0.5f, 0.5f, 1};
    FillUnfinished(partial, 2, 1, {0.25f, 0.5f, 0.75f, 1}, 1, 1);
    EXPECT_EQ(partial, (std::vector<float>{0.25f, 0.5f, 0.75f, 0, 0.5f, 0.5f, 0.5f, 1}));
}

// The pass renderer stands in for tracing in the three schedule tests below.
ViewerConfig ScheduleConfig() {
    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 128;
    config.final_height = 128;
    config.refinement_levels = 2;
    return config;
}

std::string FillPass(const render::SessionConfig& config, std::vector<float>& pixels) {
    pixels.assign(static_cast<std::size_t>(config.width) * config.height * 4, 0.0f);
    return {};
}

bool WaitUntil(const std::function<bool()>& done) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    while (!done()) {
        if (std::chrono::steady_clock::now() > deadline) return false;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return true;
}

TEST(ViewCommandOperational, RefinementTracesEachPassOnce) {
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(ScheduleConfig()));
    std::mutex mutex;
    std::vector<std::tuple<int, int>> passes;
    viewer.SetPassRenderer([&](const render::SessionConfig& config, const std::function<bool()>&,
                               std::vector<float>& pixels) {
        std::lock_guard lock(mutex);
        passes.emplace_back(config.width, config.samples_per_pixel);
        return FillPass(config, pixels);
    });
    ASSERT_TRUE(viewer.Start());
    EXPECT_TRUE(WaitUntil([&] { return viewer.GetRefinementState().complete; }));
    viewer.Stop();
    EXPECT_EQ(passes, (std::vector<std::tuple<int, int>>{{64, 1}, {128, 1}, {128, 4}}));
}

TEST(ViewCommandOperational, HeldKeyStillPublishesFrames) {
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(ScheduleConfig()));
    viewer.SetPassRenderer([](const render::SessionConfig& config, const std::function<bool()>&,
                              std::vector<float>& pixels) {
        // Longer than the gap between input ticks.
        std::this_thread::sleep_for(std::chrono::milliseconds(40));
        return FillPass(config, pixels);
    });
    std::atomic<int> moving_frames{0};
    viewer.SetFrameCallback([&](const float*, int, int) {
        if (viewer.GetRefinementState().moving) ++moving_frames;
    });
    viewer.ProcessKey(87, 1);  // W stays held.
    viewer.UpdateCamera(0.016f);
    ASSERT_TRUE(viewer.Start());
    EXPECT_TRUE(WaitUntil([&] {
        viewer.UpdateCamera(0.016f);
        return moving_frames >= 3;
    }));
    viewer.Stop();
}

TEST(ViewCommandOperational, FailedPassKeepsTheLastPictureAndTheViewer) {
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(ScheduleConfig()));
    std::atomic<int> calls{0};
    viewer.SetPassRenderer([&](const render::SessionConfig& config, const std::function<bool()>&,
                               std::vector<float>& pixels) {
        if (++calls == 2) return std::string("injected failure");
        return FillPass(config, pixels);
    });
    ASSERT_TRUE(viewer.Start());
    EXPECT_TRUE(WaitUntil([&] { return !viewer.GetLastError().empty(); }));
    EXPECT_EQ(viewer.GetLastError(), "injected failure");
    EXPECT_TRUE(viewer.IsRunning());
    EXPECT_EQ(viewer.GetFrameWidth(), 64);
    viewer.ProcessScroll(1);  // New input tries again.
    EXPECT_TRUE(WaitUntil([&] { return viewer.GetLastError().empty(); }));
    viewer.Stop();
}

TEST(ViewCommandOperational, SavedViewReloadsAndNeverOverwrites) {
    const sirius::test::ScopedTemporaryDirectory directory("sirius-view");
    SiriusConfig config = SiriusConfig::Defaults();
    const CameraState camera{.r = 37.5, .theta = 1.1, .phi = -2.5, .fov = 42.0f};
    const auto first = SaveView(config, camera, render::RenderBackend::Cpu, directory.path());
    ASSERT_TRUE(first) << first.error().Description();
    const auto read = [](const std::filesystem::path& path) {
        std::ifstream file(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    const std::string written = read(first->config_path);
    const auto loaded = ConfigLoader::LoadFromFile(first->config_path);
    ASSERT_TRUE(loaded) << loaded.error().Description();
    const auto session = MakeSessionConfig(*loaded);
    ASSERT_TRUE(session) << session.error().Description();
    EXPECT_DOUBLE_EQ(session->observer_distance, 37.5);
    EXPECT_NEAR(session->observer_inclination, 1.1, 1e-12);
    EXPECT_NEAR(session->observer_azimuth, -2.5, 1e-12);
    EXPECT_FLOAT_EQ(session->camera_fov, 42.0f);
    EXPECT_EQ(session->backend, render::RenderBackend::Cpu);
    EXPECT_EQ(loaded->render.output_path, first->image_path.string());
    EXPECT_EQ(loaded->render.samples_per_pixel, config.render.samples_per_pixel);

    const auto second = SaveView(config, camera, render::RenderBackend::Cpu, directory.path());
    ASSERT_TRUE(second) << second.error().Description();
    EXPECT_NE(second->config_path, first->config_path);
    EXPECT_EQ(read(first->config_path), written);
    EXPECT_NE(RenderCommandLine(*first).find("render -o"), std::string::npos);
}

TEST(RenderCommandParse, RetiredBackendNamesAreNotRemapped) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--backend", "optix"}, globals, config), 1);
    EXPECT_EQ(config.backend.preferred, "optix");
}

TEST(RenderCommandParse, MalformedCameraBetaRejected) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(cmd.Execute({"--camera-beta", "0.1,,0.2"}, globals, config), 1);
    EXPECT_EQ(cmd.Execute({"--camera-beta", "0.1,0.2,0.3,0.4"}, globals, config), 1);
}

}  // namespace sirius::app::test
