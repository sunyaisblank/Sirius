#include "support/moving_kerr_detector_scene.h"
#include "support/point_source_band_reference.h"
#include "support/scoped_environment.h"
#include "support/separated_geodesic_reference.h"
// End-to-end CPU render-session checks, including a full Kerr EXR and
// small moving-Kerr frames through the PNG and PPM output paths.

#include "sirius/core/camera_launch.h"
#include "sirius/core/camera_sampling.h"
#include "sirius/core/metrics/kerr_schild_family.h"
#include "sirius/render/render_evidence.h"
#include "sirius/render/session/render_session.h"
#include "sirius/render/trace_domain.h"
#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"
#include "sirius/render/vulkan_renderer.h"
#endif

#include <gtest/gtest.h>

#include "support/scoped_temporary_directory.h"
#include <nlohmann/json.hpp>
#include <stb_image.h>
#include <tinyexr.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using sirius::render::RenderSession;
using sirius::render::SessionConfig;
using sirius::render::SessionState;
using sirius::test::ScopedTemporaryDirectory;

SessionConfig ProbeConfig(const std::string& output_path) {
    SessionConfig cfg;
    cfg.width = 64;
    cfg.height = 64;
    cfg.samples_per_pixel = 4;
    cfg.tile_size = 64;
    cfg.enable_parallel_rendering = false;  // Deterministic single-thread for the probe.
    cfg.metric_id = sirius::core::MetricId::Kerr;
    cfg.black_hole_mass = 1.0;
    cfg.black_hole_spin = 0.9;
    cfg.output_path = output_path;
    return cfg;
}

SessionState RenderTo(SessionConfig config, const std::string& output_path) {
    config.output_path = output_path;
    config.write_output = true;
    RenderSession session;
    if (!session.Configure(config)) {
        return SessionState::Failed;
    }
    return session.Execute();
}

template <typename Sample>
bool HasSpatialRgbVariation(const Sample* pixels, int width, int height, int channels) {
    for (int pixel = 1; pixel < width * height; ++pixel) {
        if (!std::equal(pixels, pixels + 3, pixels + pixel * channels)) return true;
    }
    return false;
}

}  // namespace

namespace {
namespace disk_reference = sirius::test::separated_reference;
namespace disk_band_reference = sirius::test::point_source_band_reference;

SessionConfig DiskCompositionConfig(double spin) {
    SessionConfig config;
    config.width = config.height = 3;
    config.samples_per_pixel = 1;
    config.tile_size = 4;
    config.enable_parallel_rendering = false;
    config.write_output = false;
    config.metric_id =
        spin == 0 ? sirius::core::MetricId::Schwarzschild : sirius::core::MetricId::Kerr;
    config.black_hole_mass = 1;
    config.black_hole_spin = spin;
    config.observer_distance = 50;
    config.observer_inclination = std::numbers::pi / 3;
    config.observer_azimuth = .31;
    config.camera_fov = 32;
    if (spin != 0) {
        config.camera_beta_forward = .03;
        config.camera_beta_up = -.01;
        config.camera_beta_right = .02;
    }
    config.temperature_model = sirius::render::DiskTemperatureModel::ShakuraSunyaev;
    config.disk_temperature_scale = 12000;
    config.enable_disk = true;
    config.doppler_beaming = true;
    config.enable_bloom = false;
    config.enable_film_finish = false;
    config.tonemapper = sirius::core::TonemapType::None;
    config.exposure = config.contrast = config.saturation = 1;
    return config;
}

SessionConfig OuterDiskConfig() {
    auto config = DiskCompositionConfig(.7);
    config.black_hole_mass = 2;
    config.camera_fov = 55;
    config.observer_distance = 110;
    config.observer_azimuth = 0;
    return config;
}

// The declared model is a Newtonian zero-torque radial flux profile carried
// by a relativistic circular emitter. This test does not call the production
// ISCO, temperature, frequency-transfer or colour helpers for its expectation.
long double IndependentDiskInner(double spin) {
    const long double a = spin;
    const long double z1 = 1 + std::cbrt(1 - a * a) * (std::cbrt(1 + a) + std::cbrt(1 - a));
    const long double z2 = std::sqrt(3 * a * a + z1 * z1);
    return 3 + z2 - (a >= 0 ? 1 : -1) * std::sqrt((3 - z1) * (3 + z1 + 2 * z2));
}

struct DiskCompositionExpected {
    disk_reference::Result event;
    long double radius, temperature, frequency_ratio;
    disk_band_reference::Channels rgb;
};

DiskCompositionExpected IndependentDiskPixel(const SessionConfig& config,
                                             const sirius::core::CameraLaunch& launch,
                                             long double step_fraction) {
    const long double mass = config.black_hole_mass;
    const long double spin = config.black_hole_spin * mass;
    const long double inner = IndependentDiskInner(config.black_hole_spin) * mass;
    auto event = disk_reference::Trace(launch, static_cast<double>(mass), static_cast<double>(spin),
                                       200 * static_cast<double>(mass), step_fraction,
                                       static_cast<double>(inner),
                                       config.disk_outer_m * static_cast<double>(mass));
    if (event.fate != disk_reference::Fate::Disk)
        throw std::runtime_error("declared disk composition witness missed its first disk event");
    const auto geometry = disk_reference::At(event.x, mass, spin);
    const long double r = geometry.radius;
    const long double omega = std::sqrt(mass) / (std::pow(r, 1.5L) + spin * std::sqrt(mass));
    // Fixed-r circular coordinate velocity agrees in BL and Cartesian KS.
    const long double gtt = -1 + 2 * mass / r;
    const long double gtphi = -2 * mass * spin / r;
    const long double gphiphi = r * r + spin * spin + 2 * mass * spin * spin / r;
    const long double norm = -(gtt + 2 * omega * gtphi + omega * omega * gphiphi);
    if (!(r > inner && r < config.disk_outer_m * mass && norm > 0))
        throw std::runtime_error("disk witness outside stable timelike circular-emitter domain");
    // The reference carries the past-directed tangent: E=-p_t, L=p_phi.
    // The physical future photon has constants (-E,-L), camera frequency one.
    const long double emitted_frequency =
        (-event.energy + omega * event.angular_momentum) / std::sqrt(norm);
    if (!(emitted_frequency > 0)) throw std::runtime_error("invalid independent disk frequency");
    const long double g = 1 / emitted_frequency;
    const auto flux = [inner](long double radius) {
        const long double q = inner / radius;
        return q * q * q * (1 - std::sqrt(q));
    };
    long double temperature = std::pow(flux(r) / flux(1.5L * inner), .25L);
    long double total_flux = 1;
    for (const auto& spot : config.disk_spots) {
        // The independent separated orbit supplies both coordinate time
        // and azimuth. Use the shortest angle via atan2, independently of
        // the production phase reduction and circular orbit authority.
        using Spot = sirius::core::OrbitingSpot;
        const long double time = config.observer_time_m + event.x[0] / mass;
        const long double orbit =
            spot.rotation == Spot::Rotation::Keplerian ? r / mass : spot.radius_m;
        const long double phase =
            spot.initial_azimuth +
            (time - spot.epoch_m) / (orbit * std::sqrt(orbit) + config.black_hole_spin);
        // The evolving fixture ramps smoothly from zero at -100 M to
        // full heating at +100 M. Evaluate the cubic independently.
        long double strength = 1;
        if (!spot.envelope.empty()) {
            const long double u = std::clamp((time + 100) / 200, 0.L, 1.L);
            strength = 3 * u * u - 2 * u * u * u;
        }
        const long double delta = std::atan2(event.x[2], event.x[1]) - phase;
        const long double arc = std::atan2(std::sin(delta), std::cos(delta));
        const long double distance =
            std::hypot((r / mass - spot.radius_m) / spot.radial_sigma_m, arc / spot.angular_sigma);
        const long double ratio =
            1 + strength * (spot.temperature_ratio - 1) * std::exp(-distance * distance / 2);
        total_flux += std::pow(ratio, 4) - 1;
    }
    temperature *= std::pow(total_flux, .25L);
    if (config.disk_emission) {
        // Independent analytic evaluation of EmissionRings at the
        // separated reference event. Times and radii scale with mass.
        const long double u =
            std::clamp((config.observer_time_m + event.x[0] / mass + 100) / 200, 0.L, 1.L);
        const long double inner_ratio = .5L + 3 * u * u - 2 * u * u * u;
        const long double outer_ratio = 1.5L - .5L * u;
        temperature *= inner_ratio + (outer_ratio - inner_ratio) * (r / mass - 2) / 18;
    }
    // The represented thin-disk colour is visible-band radiance at g T, relative
    // to the brightest channel of the unshifted disk at its temperature scale.
    auto rgb = disk_band_reference::Rgb(disk_band_reference::Integrate(
        temperature * g * config.disk_temperature_scale, 1, 32, false, false));
    const auto unit = disk_band_reference::Rgb(
        disk_band_reference::Integrate(config.disk_temperature_scale, 1, 32, false, false));
    const long double peak = std::max({unit[0], unit[1], unit[2]});
    for (auto& channel : rgb) channel /= peak;
    return {std::move(event), r, temperature, g, rgb};
}

struct DiskCompositionWitness {
    int x, y;
    DiskCompositionExpected expected;
    long double reference_gap;
    long double event_gap;
    long double frequency_gap;
};

std::vector<DiskCompositionWitness> DiskCompositionWitnesses(const SessionConfig& config) {
    sirius::core::CameraConfig camera_config;
    camera_config.r = config.observer_distance;
    camera_config.theta = config.observer_inclination;
    camera_config.phi = config.observer_azimuth;
    camera_config.fov = config.camera_fov;
    camera_config.width = config.width;
    camera_config.height = config.height;
    camera_config.beta_x = config.camera_beta_forward;
    camera_config.beta_y = config.camera_beta_up;
    camera_config.beta_z = config.camera_beta_right;
    camera_config.focal_length = config.camera_focal_length;
    camera_config.aperture = config.camera_aperture;
    camera_config.focus_distance = config.camera_focus_distance;
    const auto camera = sirius::core::CreateCamera(config.lens_type, camera_config);
    sirius::core::KerrSchildFamily metric(sirius::core::KerrSchildParams::Kerr(
        config.black_hole_mass, config.black_hole_spin * config.black_hole_mass));
    std::vector<DiskCompositionWitness> witnesses;
    for (const int x : {0, 2}) {
        // Public camera projections and LaunchCameraRay are measured boundary
        // inputs. Their independent analytic qualification is P1; all complete
        // trajectories and all emitter/spectral physics below are independent.
        const auto film = camera->ProjectFilmForObserver(x + .5, 2.5, .2f, 1.f / 7);
        if (!film) throw std::runtime_error("disk witness camera projection declined");
        const auto launch = sirius::core::LaunchCameraRay(
            metric, config.black_hole_spin * config.black_hole_mass, film->ray);
        if (!launch) throw std::runtime_error("disk witness measured camera launch declined");
        auto coarse = IndependentDiskPixel(config, *launch, .002L);
        auto fine = IndependentDiskPixel(config, *launch, .001L);
        const long double peak = std::max({fine.rgb[0], fine.rgb[1], fine.rgb[2]});
        long double gap = 0;
        for (int channel = 0; channel < 3; ++channel)
            gap = std::max(gap, std::abs(coarse.rgb[channel] - fine.rgb[channel]) / peak);
        long double event_gap = 0;
        for (int mu = 0; mu < 4; ++mu)
            event_gap = std::max(event_gap, std::abs(coarse.event.x[mu] - fine.event.x[mu]) /
                                                config.black_hole_mass);
        const long double frequency_gap =
            std::abs(coarse.frequency_ratio - fine.frequency_ratio) / fine.frequency_ratio;
        witnesses.push_back({x, 2, std::move(fine), gap, event_gap, frequency_gap});
    }
    return witnesses;
}

void CheckDiskComposition(const SessionConfig& config, const std::vector<float>& pixels,
                          const std::vector<DiskCompositionWitness>& witnesses,
                          const std::string& backend) {
    ASSERT_EQ(pixels.size(), static_cast<std::size_t>(config.width * config.height * 4));
    for (const auto& witness : witnesses) {
        const auto& expected = witness.expected;
        SCOPED_TRACE(backend + " spin=" + std::to_string(config.black_hole_spin) +
                     " pixel=" + std::to_string(witness.x) + "," + std::to_string(witness.y));
        ASSERT_EQ(expected.event.fate, disk_reference::Fate::Disk);
        ASSERT_LT(witness.reference_gap, 1e-6L);
        ASSERT_LT(witness.event_gap, 1e-6L);
        ASSERT_LT(witness.frequency_gap, 1e-6L);
        ASSERT_LE(std::abs(expected.event.x[3]) / config.black_hole_mass, 1e-12L);
        ASSERT_EQ(expected.event.radial_turns, 0u);
        // These are transverse first crossings, away from either disk edge;
        // this finite witness makes no near-edge or caustic conditioning claim.
        ASSERT_GT(
            expected.radius / config.black_hole_mass - IndependentDiskInner(config.black_hole_spin),
            1);
        ASSERT_GT(config.disk_outer_m - expected.radius / config.black_hole_mass, 1);
        ASSERT_GT(std::abs(expected.event.k[3]), .1L);
        const long double peak = std::max({expected.rgb[0], expected.rgb[1], expected.rgb[2]});
        ASSERT_GT(peak, 1e-3L);
        const std::size_t index = (witness.y * config.width + witness.x) * 4;
        long double error = 0;
        for (int channel = 0; channel < 3; ++channel) {
            ASSERT_TRUE(std::isfinite(pixels[index + channel]));
            ASSERT_GE(pixels[index + channel], 0);
            error =
                std::max(error, std::abs(pixels[index + channel] - expected.rgb[channel]) / peak);
        }
        // Fixed session controller abs/rel=5e-6, float film inputs and channels;
        // use the existing central-trajectory 1e-4 envelope without fitting it
        // to the observed result. The oracle spends at most 1% of that budget.
        EXPECT_LE(error + witness.reference_gap, 1e-4L);
        EXPECT_EQ(pixels[index + 3], 1);
        const auto key = backend + "_a" + std::to_string(config.black_hole_spin) + "_x" +
                         std::to_string(witness.x);
        ::testing::Test::RecordProperty(
            key, std::format("radius/M={:.12g},temperature/profile={:.12g},g={:.12g},"
                             "rgb=[{:.12g},{:.12g},{:.12g}],relative_channel_error={:.12g},"
                             "reference_relative_gap={:.12g},reference_endpoint_gap/M={:.12g},"
                             "reference_frequency_gap={:.12g},reference_steps={}",
                             expected.radius / config.black_hole_mass, expected.temperature,
                             expected.frequency_ratio, expected.rgb[0], expected.rgb[1],
                             expected.rgb[2], error, witness.reference_gap, witness.event_gap,
                             witness.frequency_gap, expected.event.steps));
    }
}
}  // namespace

TEST(RenderSessionProbe, ExtendedDiskCrossingsMatchIndependentRaysAndInvalidateCachedSky) {
    using namespace sirius::render;
    auto config = OuterDiskConfig();
    ASSERT_EQ(config.disk_outer_m, 20);
    config.orbit_cache = std::make_shared<OrbitCache>(2 * OrbitCache::RequiredBytes(3, 3, 1));
    const auto render = [&] {
        RenderSession session;
        EXPECT_TRUE(session.Configure(config));
        std::vector<float> linear;
        session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> rgba) {
            linear.assign(rgba.begin(), rgba.end());
        });
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return linear;
    };
    const auto original = render();
    config.disk_outer_m = 48;
    const auto witnesses = DiskCompositionWitnesses(config);
    for (const auto& w : witnesses) ASSERT_GT(w.expected.radius / config.black_hole_mass, 20);
    const auto extended = render();
    ASSERT_NE(extended, original);
    ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(config, extended, witnesses, "extended"));
    EXPECT_EQ(render(), extended);
    config.disk_outer_m = 20;
    EXPECT_EQ(render(), original);
    EXPECT_EQ(config.orbit_cache->Builds(), 2u);
    EXPECT_EQ(config.orbit_cache->Hits(), 2u);
}

TEST(RenderSessionProbe, CpuThinDiskPublishedLinearChannelsMatchIndependentFirstEventPhysics) {
    RecordProperty("scope",
                   "typed CPU RenderSession; published pre-grade tile radiance; "
                   "first opaque disk Carter event; moving Kerr observer; no output");
    for (const double spin : {0., .7}) {
        auto config = DiskCompositionConfig(spin);
        const auto witnesses = DiskCompositionWitnesses(config);
        RenderSession session;
        const auto configured = session.Configure(config);
        ASSERT_TRUE(configured) << configured.error().Description();
        std::vector<float> linear, tile_linear;
        session.SetCompletedTileCallback(
            [&](int x, int y, int width, int height, std::span<const float> rgba) {
                EXPECT_EQ(x, 0);
                EXPECT_EQ(y, 0);
                EXPECT_EQ(width, config.width);
                EXPECT_EQ(height, config.height);
                EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 1);
                EXPECT_TRUE(std::all_of(rgba.begin(), rgba.end(),
                                        [](float value) { return std::isfinite(value); }));
                tile_linear.assign(rgba.begin(), rgba.end());
                // Callback replacement and snapshots reenter owner APIs safely.
                session.SetCompletedTileCallback({});
                EXPECT_EQ(session.GetDisplayBuffer().SnapshotFloatData(), tile_linear);
            });
        // CPU UpdateTile publishes complete physical radiance before reporting
        // completion. The final in-memory display later receives fixed shadow
        // lift/clipping even when output and tonemapping are disabled.
        session.SetProgressCallback([&](float, int done, int total, double) {
            if (done == total) linear = session.GetDisplayBuffer().SnapshotFloatData();
        });
        ASSERT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        EXPECT_EQ(tile_linear, linear);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(config, linear, witnesses, "cpu"));
        EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 1);
    }
}

TEST(RenderSessionProbe, CpuThinDiskDisplacedKerrPupilMatchesIndependentLinearRadiance) {
    auto config = DiskCompositionConfig(.7);
    config.lens_type = sirius::core::LensType::ThinLens;
    config.camera_focus_distance = 45;
    const auto witnesses = DiskCompositionWitnesses(config);
    RenderSession session;
    ASSERT_TRUE(session.Configure(config));
    std::vector<float> linear;
    session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> pixels) {
        linear.assign(pixels.begin(), pixels.end());
    });
    ASSERT_EQ(session.Execute(), SessionState::Complete);
    CheckDiskComposition(config, linear, witnesses, "thin_lens");
}

TEST(RenderSessionProbe, VulkanThinDiskPublishedLinearChannelsMatchIndependentFirstEventPhysics) {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto devices = sirius::backend::EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "Vulkan unavailable; disk session unqualified";
    const sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    RecordProperty("scope",
                   "production RenderVulkanToDisplay -> retained executor -> internal "
                   "RenderSession shared shading -> linear publication; no output");
    auto extended = OuterDiskConfig();
    extended.disk_outer_m = 48;
    for (auto config : {DiskCompositionConfig(0), DiskCompositionConfig(.7), extended}) {
        config.backend = sirius::render::RenderBackend::Vulkan;
        // Device batching accepts the Vulkan defaults, rather than CPU tile
        // and thread controls from the shared composition fixture.
        const SessionConfig defaults;
        config.tile_size = defaults.tile_size;
        config.enable_parallel_rendering = defaults.enable_parallel_rendering;
        const auto witnesses = DiskCompositionWitnesses(config);
        sirius::render::DisplayBuffer display;
        display.Initialise(config.width, config.height);
        const auto rendered = sirius::render::RenderVulkanToDisplay(config, display);
        ASSERT_TRUE(rendered) << rendered.error().Description();
        ASSERT_TRUE(rendered->retained_intervals);
        EXPECT_GT(rendered->camera_batches, 0u);
        EXPECT_GT(rendered->accepted_intervals, 0u);
        EXPECT_EQ(rendered->precision, sirius::render::PrecisionRung::Fp32);
        RecordProperty("device", rendered->device_name);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(config, display.SnapshotFloatData(), witnesses,
                                 config.disk_outer_m > 20 ? "vulkan_extended" : "vulkan_fp32"));
    }
#else
    GTEST_SKIP() << "Vulkan backend absent; disk session unqualified";
#endif
}

static void SetShearingSpot(SessionConfig& config) {
    using Spot = sirius::core::OrbitingSpot;
    config.disk_spots.front().rotation = Spot::Rotation::Keplerian;
    config.disk_spots.front().epoch_m = -22;
    config.disk_spots.front().envelope = {{-100, 0, Spot::Curve::Smooth}, {100, 1}};
}

static sirius::core::DiskEmission EmissionRings() {
    using Curve = sirius::core::EmissionCurve::Curve;
    return {2, {{2, {{-100, .5, Curve::Smooth}, {100, 1.5}}}, {20, {{-100, 1.5}, {100, 1}}}}};
}

TEST(RenderSessionProbe, RollingShutterMatchesIndividualExposuresAcrossUnevenBands) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-scan");
    auto texture = std::make_shared<StarfieldTexture>();
    int index = 0;
    const auto render = [&](SessionConfig shot) {
        shot.write_output = true;
        shot.output_path = (directory.path() / (std::to_string(++index) + ".exr")).string();
        RenderSession session(texture);
        if (auto configured = session.Configure(shot); !configured) {
            ADD_FAILURE() << configured.error().Description();
            return std::vector<float>{};
        }
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    auto a = DiskCompositionConfig(.7);
    a.observer_azimuth = 0;
    a.disk_emission = EmissionRings();
    a.observer_time_m = 8;
    auto b = a;
    b.observer_time_m = 100;
    auto shot = a;
    shot.frame_timing = {27, 24, 180, {a, b}};
    shot.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
    auto expected = render(shot);
    shot.frame_timing->camera_samples = {b, a};
    auto lower = render(shot);
    ASSERT_NE(expected, lower);
    ASSERT_EQ(expected.size(), 36u);
    ASSERT_EQ(lower.size(), 36u);
    std::copy(lower.begin() + 24, lower.end(), expected.begin() + 24);
    shot.frame_timing->camera_samples = {a, b, b, a};
    shot.frame_timing->bands = 2;
    EXPECT_TRUE(SessionConfigIssue(shot));
    shot.frame_timing->readout_frames = -.75;
    EXPECT_EQ(render(shot), expected);
    shot.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 1));
    EXPECT_EQ(render(shot), expected);
    EXPECT_EQ(render(shot), expected);
    const auto meta = nlohmann::json::parse(SequenceFrameJson(shot));
    EXPECT_EQ(meta["shutter"]["poses"][2]["band"], 1);
    EXPECT_EQ(meta["shutter"]["samples"], 2);

    // A lens change splits the upper band into two reusable views.
    // The lower band mixes a singleton, a repeated hold and a view return.
    auto c = a, d = b;
    c.camera_fov = d.camera_fov = 46;
    shot.orbit_cache.reset();
    shot.frame_timing->camera_samples = {a, b, c, c, d, c, a, a, b, d};
    shot.frame_timing->shutter_profile = {{.1, .17}, {.3, 1.3}, {.5, 2.9}, {.7, .7}, {.9, 5.1}};
    const auto separate = render(shot);
    ASSERT_EQ(separate.size(), 36u);
    shot.stream_groups = true;
    EXPECT_EQ(render(shot), separate);
    // Alternate grouped and independent generations on the same workers.
    // The two-row band uses private scanlines, the last uses plain tiles.
    shot.enable_parallel_rendering = true;
    shot.thread_count = 4;
    shot.tile_size = 4;
    EXPECT_EQ(render(shot), separate);
    shot.tile_size = 1;
    EXPECT_EQ(render(shot), separate);
    EXPECT_TRUE(nlohmann::json::parse(SequenceFrameJson(shot)).at("streamed_orbit_groups"));
    shot.stream_orbit = true;
    EXPECT_TRUE(SessionConfigIssue(shot));
}

TEST(RenderSessionProbe, RetardedRingsMatchIndependentDiskTransferAndCachedShutter) {
    using namespace sirius::render;
    auto texture = std::make_shared<StarfieldTexture>();
    const auto render = [&](const SessionConfig& shot) {
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(shot));
        std::vector<float> pixels;
        session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> rgba) {
            pixels.assign(rgba.begin(), rgba.end());
        });
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return pixels;
    };
    for (double spin : {0., .7}) {
        auto config = DiskCompositionConfig(spin);
        config.black_hole_mass = 2;
        config.observer_distance = 100;
        // Compare identical launch coordinates at the map's reference
        // meridian. A rotated launch has its own rounding at the pupil.
        config.observer_azimuth = 0;
        config.observer_time_m = 8;
        config.disk_emission = EmissionRings();
        const auto direct = render(config);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(config, direct, DiskCompositionWitnesses(config), "rings_direct"));
        config.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 1));
        EXPECT_EQ(direct, render(config));
        auto later = config;
        later.observer_time_m = 100;
        const auto replay = render(later);
        EXPECT_NE(direct, replay);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(later, replay, DiskCompositionWitnesses(later), "rings_replay"));
        auto mixed = later;
        mixed.observer_azimuth = .31;
        mixed.disk_spots = {{11, 5, 1.3, 1.8, 1.6, 2}};
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(
            mixed, render(mixed), DiskCompositionWitnesses(mixed), "rings_mixed"));
        mixed.disk_spots.front().time_per_frame_m = 1;
        EXPECT_TRUE(SessionConfigIssue(mixed));
        config.frame_timing = {27, 24, 180, {config, later}};
        const auto meta = nlohmann::json::parse(SequenceFrameJson(config));
        EXPECT_EQ(meta["scene"]["disk_emission"]["rings"][0]["temperature_ratio_m"][0][2],
                  "smooth");
        EXPECT_EQ(meta["shutter"]["poses"][1]["observer_time_m"], 100);
        // Request the scene-linear publication before display shadow lift.
        const ScopedTemporaryDirectory directory("sirius-ring-shutter");
        config.write_output = true;
        config.output_path = (directory.path() / "exposure.exr").string();
        RenderSession shutter(texture);
        ASSERT_TRUE(shutter.Configure(config));
        ASSERT_EQ(shutter.Execute(), SessionState::Complete);
        const auto linear = shutter.GetDisplayBuffer().SnapshotFloatData();
        ASSERT_EQ(linear.size(), direct.size());
        for (std::size_t i = 0; i < linear.size(); ++i)
            EXPECT_EQ(linear[i],
                      static_cast<float>((static_cast<double>(direct[i]) + replay[i]) / 2));
        EXPECT_EQ(config.orbit_cache->Builds(), 1u);
        EXPECT_GE(config.orbit_cache->Hits(), 3u);
    }
}

TEST(RenderSessionProbe, DiskSpotRetardedRadianceMatchesIndependentEventsAndCachedShutter) {
    using namespace sirius::render;
    auto texture = std::make_shared<StarfieldTexture>();
    for (double spin : {0., .7}) {
        auto config = DiskCompositionConfig(spin);
        config.disk_spots = {{11, 5, 1.3, 1.8, 1.6, 2}};
        config.observer_time_m = 8;
        auto cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 1));
        const auto render = [&](SessionConfig shot) {
            RenderSession session(texture);
            if (auto configured = session.Configure(shot); !configured) {
                ADD_FAILURE() << configured.error().Description();
                return std::vector<float>{};
            }
            std::vector<float> pixels;
            session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> rgba) {
                pixels.assign(rgba.begin(), rgba.end());
            });
            EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
            return pixels;
        };
        const auto independent = DiskCompositionWitnesses(config);
        const auto direct = render(config);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(config, direct, independent, "spot_direct"));
        config.orbit_cache = cache;
        const auto first = render(config);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(config, first, independent, "spot_build"));
        auto later = config;
        later.observer_time_m += 92;
        const auto second = render(later);
        EXPECT_NE(first, second);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(later, second, DiskCompositionWitnesses(later), "spot_hit"));
        EXPECT_EQ(cache->Builds(), 1u);
        EXPECT_EQ(cache->Hits(), 1u);
        // Same camera at two distinct emission times. The sum is formed in
        // scene-linear light and the shutter cannot coalesce the two times.
        config.frame_timing = {27, 24, 180, {config, later}};
        config.frame_timing->scene_frame = 24.5;
        config.frame_timing->scene_samples = {25, 24};
        auto malformed = config;
        malformed.frame_timing->scene_samples.pop_back();
        EXPECT_FALSE(RenderSession(texture).Configure(malformed));
        malformed.frame_timing->scene_samples.push_back(-1);
        EXPECT_FALSE(RenderSession(texture).Configure(malformed));
        config.frame_timing->camera_frame = 5;
        config.frame_timing->camera_source_samples = {4.5, 5.5};
        config.frame_timing->grade_frame = 7;
        malformed = config;
        malformed.frame_timing->camera_frame.reset();
        EXPECT_FALSE(RenderSession(texture).Configure(malformed));
        malformed = config;
        malformed.frame_timing->camera_source_samples.pop_back();
        EXPECT_FALSE(RenderSession(texture).Configure(malformed));
        malformed = config;
        malformed.frame_timing->grade_frame = -1;
        EXPECT_FALSE(RenderSession(texture).Configure(malformed));
        const auto metadata = nlohmann::json::parse(SequenceFrameJson(config));
        EXPECT_EQ(metadata["camera_frame"], 5);
        EXPECT_EQ(metadata["shutter"]["poses"][1]["camera_frame"], 5.5);
        EXPECT_EQ(metadata["grade_frame"], 7);
        EXPECT_EQ(metadata["scene_frame"], 24.5);
        EXPECT_EQ(metadata["shutter"]["poses"][1]["scene_frame"], 24);
        EXPECT_EQ(metadata["scene"]["disk_spot"]["observer_time_m"], 8);
        EXPECT_EQ(metadata["shutter"]["poses"][1]["observer_time_m"], 100);
        const ScopedTemporaryDirectory directory("sirius-disk-spot");
        config.write_output = true;
        config.output_path = (directory.path() / "exposure.exr").string();
        RenderSession shutter(texture);
        ASSERT_TRUE(shutter.Configure(config));
        ASSERT_EQ(shutter.Execute(), SessionState::Complete);
        EXPECT_EQ(cache->Hits(), 3u);
        EXPECT_EQ(cache->Builds(), 1u);
        auto streamed = config;
        streamed.write_output = false;
        streamed.output_path = SessionConfig{}.output_path;
        streamed.orbit_cache.reset();
        streamed.stream_orbit = true;
        streamed.samples_per_pixel = 9;
        streamed.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
        auto resident = streamed;
        resident.stream_orbit = false;
        resident.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 9));
        const auto stream_meta = nlohmann::json::parse(SequenceFrameJson(streamed));
        EXPECT_EQ(stream_meta.at("streamed_orbit"), true);
        EXPECT_EQ(stream_meta.at("orbit_reference_azimuth_radians"), 0.);
        const auto integrated = render(resident);
        ASSERT_FALSE(integrated.empty());
        EXPECT_EQ(render(streamed), integrated);
        auto shear = later;
        shear.observer_azimuth += .55;
        SetShearingSpot(shear);
        const auto sheared = render(shear);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(shear, sheared, DiskCompositionWitnesses(shear), "spot_shear"));
        EXPECT_EQ(cache->Builds(), 1u);
        EXPECT_EQ(cache->Hits(), 4u);
        shear.orbit_cache.reset();
        const auto fresh = render(shear);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(shear, fresh, DiskCompositionWitnesses(shear),
                                                     "spot_shear_direct"));
        shear.frame_timing = {50, 24, 0, {}};
        const auto evidence = nlohmann::json::parse(SequenceFrameJson(shear))["scene"]["disk_spot"];
        EXPECT_EQ(evidence["epoch_m"], -22);
        EXPECT_EQ(evidence["model"], "keplerian_gaussian_temperature_v1");
        EXPECT_EQ(evidence["envelope_m"][0][2], "smooth");
        auto mixed = shear;
        mixed.frame_timing.reset();
        mixed.disk_spots.push_back({8, 4, 1.7, -.3, 2.1, 2});
        mixed.orbit_cache = cache;
        const auto combined = render(mixed);
        EXPECT_NE(combined, sheared);
        ASSERT_NO_FATAL_FAILURE(
            CheckDiskComposition(mixed, combined, DiskCompositionWitnesses(mixed), "spot_mixed"));
        EXPECT_EQ(cache->Builds(), 1u);
        mixed.orbit_cache.reset();
        const auto independent_mixed = render(mixed);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(
            mixed, independent_mixed, DiskCompositionWitnesses(mixed), "spot_mixed_direct"));
        mixed.frame_timing = {50, 24, 0, {}};
        const auto description = nlohmann::json::parse(SequenceFrameJson(mixed))["scene"];
        EXPECT_EQ(description["disk_heating_model"], "additive_excess_flux_v1");
        EXPECT_EQ(description["disk_spots"].size(), 2u);
        EXPECT_EQ(description["disk_spots"][0]["epoch_m"], -22);
        EXPECT_EQ(description["disk_spots"][1]["radius_m"], 8);
        mixed.disk_spots.back().time_per_frame_m = 1;
        EXPECT_TRUE(SessionConfigIssue(mixed));
        mixed.disk_spots.back().time_per_frame_m = 2;
        mixed.disk_spots.back().radius_m = 1;
        EXPECT_TRUE(SessionConfigIssue(mixed));
        auto neutral = later;
        neutral.disk_spots.front().temperature_ratio = 1;
        const auto unchanged = render(neutral);
        EXPECT_EQ(cache->Hits(), 6u);
        neutral.disk_spots.clear();
        EXPECT_EQ(unchanged, render(neutral));
        EXPECT_EQ(cache->Builds(), 2u);
        auto linear = shutter.GetDisplayBuffer().SnapshotFloatData();
        ASSERT_EQ(linear.size(), first.size());
        for (std::size_t i = 0; i < linear.size(); ++i)
            EXPECT_EQ(linear[i],
                      static_cast<float>((static_cast<double>(first[i]) + second[i]) / 2))
                << i;
    }
}

TEST(RenderSessionProbe, RollingShutterVulkanMatchesFullRetainedFrames) {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    using namespace sirius::render;
    const auto devices = sirius::backend::EnumerateVulkanDevices();
    ASSERT_TRUE(devices);
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device";
    const sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    const ScopedTemporaryDirectory directory("sirius-vulkan-scan");
    auto texture = std::make_shared<StarfieldTexture>();
    int index = 0;
    const auto render = [&](SessionConfig shot) {
        shot.write_output = true;
        shot.output_path = (directory.path() / (std::to_string(++index) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(shot));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    SessionConfig scene;
    scene.backend = RenderBackend::Vulkan;
    scene.metric_id = sirius::core::MetricId::Minkowski;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = 9;
    scene.height = 11;
    scene.samples_per_pixel = 3;
    scene.observer_distance = 30;
    auto moved = scene;
    moved.camera_roll_degrees = 45;
    moved.camera_fov = 48;
    moved.sky.gain = .5;
    auto expected = render(scene);
    const auto middle = render(moved);
    ASSERT_EQ(expected.size(), 9u * 11 * 4);
    ASSERT_EQ(middle.size(), expected.size());
    // Three bands span rows [0,4), [4,8), [8,11).
    auto before = expected;
    std::copy(middle.begin() + 4 * 9 * 4, middle.begin() + 8 * 9 * 4, expected.begin() + 4 * 9 * 4);
    ASSERT_NE(before, expected);
    scene.frame_timing = {1, 24, 0, {scene, moved, scene}};
    scene.frame_timing->bands = 3;
    scene.frame_timing->readout_frames = -.8;
    EXPECT_EQ(render(scene), expected);
#else
    GTEST_SKIP() << "no Vulkan backend";
#endif
}

TEST(RenderSessionProbe, DiskSpotVulkanRetainsEmissionTimeOnMapHits) {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    using namespace sirius::render;
    const auto devices = sirius::backend::EnumerateVulkanDevices();
    ASSERT_TRUE(devices);
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device";
    auto config = DiskCompositionConfig(.7);
    config.backend = RenderBackend::Vulkan;
    config.tile_size = SessionConfig{}.tile_size;
    config.enable_parallel_rendering = true;
    config.disk_spots = {{11, 5, 1.3, 1.8, 1.6, 2}};
    config.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 1));
    DisplayBuffer display;
    display.Initialise(3, 3);
    auto texture = std::make_shared<StarfieldTexture>();
    std::uint64_t traced_intervals = 0;
    for (double t : {8., 100., 65., 66., 67.}) {
        if (t == 66) config.disk_spots.push_back({8, 4, 1.7, -.3, 2.1, 2});
        if (t == 67) config.disk_emission = EmissionRings();
        if (t == 65) {
            SetShearingSpot(config);
            config.observer_azimuth += .55;
        }
        config.observer_time_m = t;
        auto result = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(result) << result.error().Description();
        if (t == 8) traced_intervals = result->accepted_intervals;
        EXPECT_EQ(result->camera_batches == 0, t != 8);
        ASSERT_NO_FATAL_FAILURE(CheckDiskComposition(config, display.SnapshotFloatData(),
                                                     DiskCompositionWitnesses(config),
                                                     t == 8     ? "spot_vk_build"
                                                     : t == 100 ? "spot_vk_hit"
                                                     : t == 65  ? "spot_vk_shear"
                                                     : t == 66  ? "spot_vk_mixed"
                                                                : "spot_vk_rings"));
    }
    EXPECT_EQ(config.orbit_cache->Builds(), 1u);
    EXPECT_EQ(config.orbit_cache->Hits(), 4u);
    // The over-budget route should launch the same device geometry once
    // and resolve both weighted row bands before advancing to another pixel.
    {
        auto scan = config;
        auto early = config;
        early.observer_time_m -= 35;
        early.observer_azimuth -= .3;
        scan.frame_timing = {2, 24, 180, {early, early, config, config, early, config}};
        scan.frame_timing->shutter_profile = {{.1, 1}, {.4, 2}, {.9, 5}};
        scan.frame_timing->bands = 2;
        scan.frame_timing->readout_frames = -.75;
        const auto replay = RenderVulkanToDisplay(scan, display, {}, {}, {}, texture);
        ASSERT_TRUE(replay) << replay.error().Description();
        EXPECT_EQ(replay->queue_submissions, 0u);
        const auto expected = display.SnapshotFloatData();
        scan.orbit_cache.reset();
        scan.stream_orbit = true;
        const auto streamed = RenderVulkanToDisplay(scan, display, {}, {}, {}, texture);
        ASSERT_TRUE(streamed) << streamed.error().Description();
        EXPECT_TRUE(streamed->retained_intervals);
        EXPECT_GT(streamed->camera_batches, 0u);
        EXPECT_GT(streamed->queue_submissions, 0u);
        EXPECT_GT(traced_intervals, 0u);
        EXPECT_EQ(streamed->accepted_intervals, traced_intervals);
        EXPECT_EQ(display.SnapshotFloatData(), expected);
        const auto evidence = nlohmann::json::parse(VulkanRenderEvidenceJson(scan, *streamed));
        EXPECT_EQ(evidence.at("streamed_orbit").at("event_bytes_per_worker"), 40);
        EXPECT_FALSE(evidence.contains("orbit_cache"));
        // Stream each band through its own device session. The bottom
        // row must use the original camera coordinates and a local sum.
        auto grouped = scan;
        grouped.stream_orbit = false;
        grouped.stream_groups = true;
        // Compare the same linear boundary as RenderVulkanToDisplay.
        const ScopedTemporaryDirectory output("sirius-grouped-scan");
        grouped.write_output = true;
        grouped.output_path = (output.path() / "scan.exr").string();
        RenderSession grouped_session(texture);
        ASSERT_TRUE(grouped_session.Configure(grouped));
        ASSERT_EQ(grouped_session.Execute(), SessionState::Complete)
            << grouped_session.GetErrorMessage();
        EXPECT_EQ(grouped_session.GetDisplayBuffer().SnapshotFloatData(), expected);
        scan.frame_timing->camera_samples.back().camera_fov += 1;
        EXPECT_FALSE(ValidateVulkanRenderConfig(scan));
        // Restore the single-pose reference for the file round trip.
        ASSERT_TRUE(RenderVulkanToDisplay(config, display, {}, {}, {}, texture));
    }
    if (OrbitCache::ResolveVulkanDevice()) {
        const ScopedTemporaryDirectory directory("sirius-vulkan-disk");
        const auto file = (directory.path() / "events.map").string();
        ASSERT_FALSE(config.orbit_cache->Save(file));
        const auto previous = display.SnapshotFloatData();
        config.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 3, 1));
        ASSERT_FALSE(config.orbit_cache->Load(config, file));
        auto replay = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(replay) << replay.error().Description();
        EXPECT_EQ(replay->queue_submissions, 0u);
        EXPECT_EQ(replay->initialization_dispatches, 0);
        EXPECT_EQ(previous, display.SnapshotFloatData());
        EXPECT_EQ(config.orbit_cache->Hits(), 1u);
        EXPECT_EQ(config.orbit_cache->Builds(), 0u);
        auto earlier = config;
        earlier.observer_time_m -= 28;
        earlier.observer_azimuth -= .4;
        ASSERT_TRUE(RenderVulkanToDisplay(earlier, display, {}, {}, {}, texture));
        const auto before = display.SnapshotFloatData();
        ASSERT_NE(previous, before);
        config.frame_timing = {2, 24, 180, {earlier, earlier, config}};
        const auto shutter = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(shutter) << shutter.error().Description();
        EXPECT_EQ(shutter->queue_submissions, 0u);
        EXPECT_EQ(shutter->initialization_dispatches, 0);
        EXPECT_EQ(config.orbit_cache->Hits(), 4u);
        const auto mean = display.SnapshotFloatData();
        ASSERT_EQ(mean.size(), previous.size());
        for (std::size_t i = 0; i < mean.size(); ++i)
            EXPECT_EQ(mean[i], static_cast<float>((2. * before[i] + previous[i]) / 3.)) << i;
        config.frame_timing->shutter_profile = {{.1, 1}, {.4, 2}, {.9, 5}};
        const auto weighted = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(weighted) << weighted.error().Description();
        EXPECT_EQ(weighted->queue_submissions, 0u);
        const auto pixels = display.SnapshotFloatData();
        ASSERT_EQ(pixels.size(), previous.size());
        for (std::size_t i = 0; i < pixels.size(); ++i)
            EXPECT_EQ(pixels[i], static_cast<float>((3. * before[i] + 5. * previous[i]) / 8.)) << i;
        config.frame_timing = {2, 24, 0, {earlier, config}};
        config.frame_timing->bands = 2;
        config.frame_timing->readout_frames = .75;
        const auto scan = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(scan) << scan.error().Description();
        EXPECT_EQ(scan->queue_submissions, 0u);
        auto expected = before;
        std::copy(previous.begin() + 24, previous.end(), expected.begin() + 24);
        EXPECT_EQ(display.SnapshotFloatData(), expected);
    }

#else
    GTEST_SKIP() << "no Vulkan backend";
#endif
}

TEST(RenderSessionProbe, CpuKerrRenderProducesValidPngAndExr) {
    namespace fs = std::filesystem;
    const ScopedTemporaryDirectory temporary_directory("sirius-render-probe");
    const fs::path& dir = temporary_directory.path();

    const std::string png_path = (dir / "probe_kerr.png").string();
    const std::string exr_path = (dir / "probe_kerr.exr").string();

    const auto writer_scene = DiskCompositionConfig(.7);
    ASSERT_EQ(RenderTo(writer_scene, png_path), SessionState::Complete)
        << "PNG render did not complete";
    ASSERT_TRUE(fs::exists(png_path)) << "PNG file was not written";

    int pw = 0, ph = 0, pc = 0;
    const std::unique_ptr<stbi_uc, decltype(&stbi_image_free)> png(
        stbi_load(png_path.c_str(), &pw, &ph, &pc, 3), stbi_image_free);
    ASSERT_NE(png, nullptr) << "PNG failed to decode: " << stbi_failure_reason();
    ASSERT_EQ(pw, writer_scene.width);
    ASSERT_EQ(ph, writer_scene.height);
    EXPECT_TRUE(HasSpatialRgbVariation(png.get(), pw, ph, 3)) << "PNG pixels are uniform";

    auto full_scene = ProbeConfig(exr_path);
    full_scene.tile_size = 8;
    full_scene.enable_parallel_rendering = true;
    ASSERT_EQ(RenderTo(full_scene, exr_path), SessionState::Complete)
        << "EXR render did not complete";
    ASSERT_TRUE(fs::exists(exr_path)) << "EXR file was not written";

    float* decoded = nullptr;
    int ew = 0, eh = 0;
    const char* err = nullptr;
    const int ret = LoadEXR(&decoded, &ew, &eh, exr_path.c_str(), &err);
    const std::unique_ptr<const char, decltype(&FreeEXRErrorMessage)> error(err,
                                                                            FreeEXRErrorMessage);
    const std::unique_ptr<float, decltype(&std::free)> exr(decoded, std::free);
    ASSERT_EQ(ret, TINYEXR_SUCCESS) << (error ? error.get() : "unknown tinyexr error");
    ASSERT_NE(exr, nullptr);
    ASSERT_EQ(ew, full_scene.width);
    ASSERT_EQ(eh, full_scene.height);
    EXPECT_TRUE(std::all_of(exr.get(), exr.get() + ew * eh * 4, [](float value) {
        return std::isfinite(value);
    })) << "EXR contains non-finite samples";
    EXPECT_TRUE(HasSpatialRgbVariation(exr.get(), ew, eh, 4)) << "EXR pixels are uniform";
}

TEST(RenderSessionProbe, CpuKerrRenderProducesValidPpmThroughTheOwnedWriter) {
    namespace fs = std::filesystem;
    const ScopedTemporaryDirectory temporary_directory("sirius-ppm-probe");
    const fs::path output = temporary_directory.path() / "probe_kerr.ppm";

    const auto writer_scene = DiskCompositionConfig(.7);
    ASSERT_EQ(RenderTo(writer_scene, output.string()), SessionState::Complete)
        << "PPM render did not complete";
    std::ifstream file(output, std::ios::binary);
    ASSERT_TRUE(file) << "PPM file was not written";
    std::string magic;
    int width = 0;
    int height = 0;
    int maximum = 0;
    ASSERT_TRUE(file >> magic >> width >> height >> maximum);
    EXPECT_EQ(magic, "P6");
    ASSERT_EQ(width, writer_scene.width);
    ASSERT_EQ(height, writer_scene.height);
    EXPECT_EQ(maximum, 255);
    ASSERT_EQ(file.get(), '\n');

    std::vector<unsigned char> pixels(static_cast<std::size_t>(width) * height * 3);
    file.read(reinterpret_cast<char*>(pixels.data()), static_cast<std::streamsize>(pixels.size()));
    ASSERT_EQ(file.gcount(), static_cast<std::streamsize>(pixels.size()));
    EXPECT_EQ(file.peek(), std::char_traits<char>::eof())
        << "PPM has an unexpected trailing payload";
    EXPECT_TRUE(HasSpatialRgbVariation(pixels.data(), width, height, 3))
        << "PPM pixels are uniform";
}

TEST(RenderSessionProbe, PhysicalPointDetectorCompletesAMovingThinLensKerrFrame) {
    const ScopedTemporaryDirectory temporary_directory("sirius-point-detector-probe");
    SessionConfig config;
    // Keep the original aspect ratio and physical scene while exercising a
    // full 512-pixel shared region rather than the former eight-pixel witness.
    config.width = 32;
    config.height = 16;
    config.samples_per_pixel = 1;
    config.tile_size = 32;
    config.enable_parallel_rendering = false;
    // Inspect linear radiance: display grading can legitimately suppress this
    // deliberately faint catalogue. EXR also exercises the connected writer.
    config.output_path = (temporary_directory.path() / "detector.exr").string();
    sirius::test::ConfigureMovingKerrDetector(config);
    RenderSession session;
    const auto configured = session.Configure(config);
    ASSERT_TRUE(configured) << configured.error().Description();
    ASSERT_EQ(session.Execute(), SessionState::Complete);
    const auto pixels = session.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 32u * 16u * 4u);
    double total = 0;
    bool varies = false;
    for (std::size_t i = 0; i < pixels.size(); ++i) {
        ASSERT_TRUE(std::isfinite(pixels[i]));
        if (i % 4 == 3) continue;
        total += pixels[i];
        varies = varies || pixels[i] != pixels[0];
    }
    EXPECT_GT(total, 0);
    EXPECT_TRUE(varies);

    // The sampler must use each worker's tracer and keep packet caches local.
    config.enable_parallel_rendering = true;
    config.thread_count = 2;
    config.tile_size = 16;
    config.output_path = (temporary_directory.path() / "detector-parallel.exr").string();
    RenderSession parallel;
    ASSERT_TRUE(parallel.Configure(config));
    ASSERT_EQ(parallel.Execute(), SessionState::Complete);
    EXPECT_EQ(parallel.GetDisplayBuffer().SnapshotFloatData(), pixels);
    EXPECT_EQ(parallel.GetTileScheduler().GetTileCount(), (config.width + 15) / 16);
}

TEST(RenderSessionProbe, PhysicalPointRollPreservesQuarterTurnAndShutterRadiance) {
    const ScopedTemporaryDirectory directory("sirius-point-roll");
    SessionConfig config;
    sirius::test::ConfigureMovingKerrDetector(config);
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.width = config.height = 8;
    config.lens_type = sirius::core::LensType::Pinhole;
    config.samples_per_pixel = 1;
    config.ray_bundles = true;
    config.enable_parallel_rendering = false;
    int index = 0;
    const auto render = [&](SessionConfig scene) {
        scene.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session;
        EXPECT_TRUE(session.Configure(scene));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    const auto before = render(config);
    auto turned = config;
    turned.camera_roll_degrees = 90;
    const auto after = render(turned);
    config.frame_timing = {1, 24, 180, {config, turned}};
    config.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
    const auto mean = render(config);
    ASSERT_EQ(before.size(), 256u);
    ASSERT_EQ(after.size(), before.size());
    ASSERT_EQ(mean.size(), before.size());
    double signal = 0, error = 0, motion = 0;
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 8; ++x)
            for (int c = 0; c < 3; ++c) {
                const int i = 4 * (8 * y + x) + c;
                const int j = 4 * (8 * (7 - x) + y) + c;
                signal += before[j];
                error += std::abs(double(before[j]) - after[i]);
                motion += std::abs(double(before[i]) - after[i]);
                EXPECT_EQ(mean[i], static_cast<float>((before[i] + 3. * after[i]) / 4));
            }
    // All three bands cut through a canonical detector block. Preserve its
    // full-frame anchor even when the worker stores only two or three rows.
    config.frame_timing = {1, 24, 0, {config, turned, config}};
    config.frame_timing->bands = 3;
    config.frame_timing->readout_frames = .8;
    auto expected = before;
    std::copy(after.begin() + 3 * 8 * 4, after.begin() + 6 * 8 * 4, expected.begin() + 3 * 8 * 4);
    EXPECT_EQ(render(config), expected);
    ASSERT_GT(signal, 0);
    EXPECT_GT(motion / signal, .1);
    EXPECT_LT(error / signal, 1e-4);
    RecordProperty("relative_quarter_turn_error", std::format("{:.17g}", error / signal));
}

TEST(RenderSessionProbe, PhysicalPointBlocksPreservePartialEdgesAndNonSquareSamples) {
    const ScopedTemporaryDirectory directory("sirius-point-block-edges");
    SessionConfig config;
    sirius::test::ConfigureMovingKerrDetector(config);
    // Flat transport keeps this scheduling regression bounded. A full block
    // and a one-pixel edge exercise cache replacement and scalar fallback;
    // three SPP retain distinct film/pupil samples and their accumulation order.
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0;
    config.black_hole_spin = 0;
    config.width = 33;
    config.height = 1;
    config.camera_fov = 1;
    config.point_starfield_config.star_count = 10000;
    config.samples_per_pixel = 3;
    config.tile_size = 64;
    config.enable_parallel_rendering = false;
    config.output_path = (directory.path() / "serial.exr").string();
    RenderSession serial;
    const auto configured = serial.Configure(config);
    ASSERT_TRUE(configured) << configured.error().Description();
    ASSERT_EQ(serial.Execute(), SessionState::Complete) << serial.GetErrorMessage();
    const auto pixels = serial.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 132u);
    double total = 0;
    for (std::size_t i = 0; i < pixels.size(); ++i) {
        ASSERT_TRUE(std::isfinite(pixels[i]));
        if (i % 4 == 3)
            EXPECT_EQ(pixels[i], 1);
        else
            total += pixels[i];
    }
    EXPECT_GT(total, 0);
    // A tile boundary through the shared block must not change discovery,
    // kernel ownership or the partial block at the image edge.
    config.enable_parallel_rendering = true;
    config.thread_count = 2;
    config.tile_size = 16;
    config.output_path = (directory.path() / "parallel.exr").string();
    RenderSession parallel;
    ASSERT_TRUE(parallel.Configure(config));
    ASSERT_EQ(parallel.Execute(), SessionState::Complete) << parallel.GetErrorMessage();
    EXPECT_EQ(parallel.GetDisplayBuffer().SnapshotFloatData(), pixels);
    EXPECT_EQ(parallel.GetTileScheduler().GetTileCount(), (config.width + 15) / 16);
}

TEST(RenderSessionProbe, FilmAffectsDisplayOutputButNeverLinearExr) {
    namespace fs = std::filesystem;
    const ScopedTemporaryDirectory temporary_directory("sirius-film-probe");
    const fs::path& dir = temporary_directory.path();

    auto render = [&](bool film, const std::string& extension) {
        SessionConfig cfg;
        cfg.width = 16;
        cfg.height = 12;
        cfg.samples_per_pixel = 1;
        cfg.tile_size = 16;
        cfg.enable_parallel_rendering = false;
        cfg.metric_id = sirius::core::MetricId::Minkowski;
        cfg.black_hole_mass = 0.0;
        cfg.enable_disk = false;
        cfg.enable_bloom = false;
        cfg.enable_film_finish = film;
        cfg.film_config = sirius::render::FilmConfig::Interstellar();
        cfg.output_path = (dir / ("film_probe_" + std::to_string(film) + extension)).string();
        RenderSession session;
        EXPECT_TRUE(session.Configure(cfg));
        EXPECT_EQ(session.Execute(), SessionState::Complete);
        std::vector<float> copy = session.GetDisplayBuffer().SnapshotFloatData();
        fs::remove(cfg.output_path);
        return copy;
    };

    const auto display_plain = render(false, ".png");
    const auto display_film = render(true, ".png");
    ASSERT_EQ(display_plain.size(), display_film.size());
    double display_difference = 0.0;
    for (std::size_t i = 0; i < display_plain.size(); ++i) {
        display_difference += std::abs(static_cast<double>(display_plain[i] - display_film[i]));
    }
    EXPECT_GT(display_difference, 1.0e-4) << "enabled film pipeline was inert";

    const auto exr_plain = render(false, ".exr");
    const auto exr_film = render(true, ".exr");
    ASSERT_EQ(exr_plain.size(), exr_film.size());
    EXPECT_EQ(exr_plain, exr_film)
        << "film finish contaminated the untouched linear-HDR EXR branch";
}

TEST(RenderSessionProbe, StartIsAsynchronousAndCancellationIsTerminalWithoutOutput) {
    namespace fs = std::filesystem;
    const ScopedTemporaryDirectory temporary_directory("sirius-cancellation-probe");
    const fs::path output = temporary_directory.path() / "cancelled-render-must-not-exist.ppm";

    SessionConfig config = ProbeConfig(output.string());
    config.width = 512;
    config.height = 512;
    config.samples_per_pixel = 4;
    config.tile_size = 64;
    config.enable_parallel_rendering = false;

    RenderSession session;
    ASSERT_TRUE(session.Configure(config));
    const auto start = std::chrono::steady_clock::now();
    ASSERT_TRUE(session.Start());
    const double launch_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    EXPECT_LT(launch_seconds, 0.25) << "Start performed render work synchronously";

    EXPECT_TRUE(session.Cancel());
    session.WaitForCompletion();
    EXPECT_EQ(session.GetState(), SessionState::Cancelled);
    EXPECT_FALSE(fs::exists(output));
    EXPECT_FALSE(session.Start()) << "a terminal session must not be silently restarted";

    const auto tile_output = temporary_directory.path() / "cancelled-completed-tile.ppm";
    SessionConfig tile_config;
    tile_config.width = tile_config.height = 4;
    tile_config.tile_size = 1;
    tile_config.thread_count = 2;
    tile_config.samples_per_pixel = 1;
    tile_config.metric_id = sirius::core::MetricId::Minkowski;
    tile_config.black_hole_mass = tile_config.black_hole_spin = 0;
    tile_config.enable_disk = false;
    tile_config.output_path = tile_output.string();
    RenderSession tile_session;
    ASSERT_TRUE(tile_session.Configure(tile_config));
    std::atomic<unsigned> delivered{0};
    std::atomic<bool> callback_cancelled{false}, callback_wait_returned{false};
    tile_session.SetCompletedTileCallback(
        [&](int x, int y, int width, int height, std::span<const float> rgba) {
            EXPECT_GE(x, 0);
            EXPECT_GE(y, 0);
            EXPECT_EQ(rgba.size(), static_cast<std::size_t>(width) * height * 4);
            EXPECT_TRUE(std::all_of(rgba.begin(), rgba.end(),
                                    [](float value) { return std::isfinite(value); }));
            if (delivered.fetch_add(1) == 0) {
                tile_session.SetCompletedTileCallback({});
                callback_cancelled = tile_session.Cancel();
                tile_session.WaitForCompletion();  // A tile worker cannot join its owner.
                callback_wait_returned = true;
            }
        });
    ASSERT_EQ(tile_session.Execute(), SessionState::Cancelled);
    EXPECT_GT(delivered.load(), 0U);
    EXPECT_TRUE(callback_cancelled.load());
    EXPECT_TRUE(callback_wait_returned.load());
    EXPECT_FALSE(fs::exists(tile_output));
}

TEST(RenderSessionProbe, FailingTilePreviewReportsOneWarningAndKeepsRendering) {
    SessionConfig config;
    config.width = config.height = 4;
    config.tile_size = 1;
    config.thread_count = 2;
    config.samples_per_pixel = 1;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.enable_disk = false;
    config.write_output = false;

    RenderSession session;
    ASSERT_TRUE(session.Configure(config));
    std::atomic<unsigned> callbacks{0};
    session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float>) {
        ++callbacks;
        throw std::runtime_error("preview consumer unavailable");
    });
    testing::internal::CaptureStderr();
    const auto terminal = session.Execute();
    const auto log = testing::internal::GetCapturedStderr();
    EXPECT_EQ(terminal, SessionState::Complete);
    EXPECT_EQ(callbacks.load(), 16U);

    std::istringstream lines(log);
    std::string line;
    constexpr std::string_view prefix = "SIRIUS_EVENT ";
    unsigned warnings = 0;
    while (std::getline(lines, line)) {
        if (!line.starts_with(prefix)) continue;
        const auto event = nlohmann::json::parse(line.substr(prefix.size()), nullptr, false);
        ASSERT_TRUE(event.is_object()) << line;
        EXPECT_EQ(event.at("schema"), "sirius-runtime-event-v1");
        EXPECT_EQ(event.at("severity"), "warning");
        EXPECT_EQ(event.at("component"), "render_session");
        EXPECT_EQ(event.at("event"), "tile_preview_degraded");
        EXPECT_EQ(event.at("stage"), "callback");
        EXPECT_EQ(event.at("radiance_retained"), true);
        ++warnings;
    }
    EXPECT_EQ(warnings, 1U) << log;
}

TEST(RenderSessionProbe, CancellationInterruptsAnActivePrivateRayBeforePublication) {
    struct BlockingExecutor final : sirius::backend::TraceStepExecutor {
        std::promise<void> entered, resume;
        std::shared_future<void> resumed = resume.get_future().share();
        int steps = 0, rejected = 0;
        std::optional<sirius::core::CameraLaunch> Launch(
            sirius::core::IMetric& metric, double spin,
            const sirius::core::CameraRay& camera) override {
            return sirius::core::LaunchCameraRay(metric, spin, camera);
        }
        bool Step(sirius::core::Lightray& ray, sirius::core::IMetric& metric,
                  const sirius::core::IntegratorConfig& config,
                  sirius::core::Rk45CoupledState& coupled,
                  sirius::core::Rk45CoupledComparison& comparison) override {
            if (++steps == 1) entered.set_value();
            resumed.wait();
            return sirius::core::Geodesic::IntegrateStepRk45(ray, &metric, config, &coupled,
                                                             &comparison);
        }
        void RejectLastInterval() override { ++rejected; }
    } executor;
    auto entered = executor.entered.get_future();
    SessionConfig config;
    // Exercise cancellation inside an actual interval. Flat texture rays
    // without variations now terminate immediately after their device launch.
    config.ray_bundles = true;
    config.camera_fov = 20;
    config.width = config.height = 4;
    config.samples_per_pixel = 1;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.enable_disk = false;
    config.write_output = false;
    RenderSession session(executor, 1, 1);
    config.backend = sirius::render::RenderBackend::Vulkan;
    const auto configured = session.Configure(config);
    ASSERT_TRUE(configured) << configured.error().Description();
    std::atomic<unsigned> tile_deliveries{0};
    session.SetCompletedTileCallback(
        [&](int, int, int, int, std::span<const float>) { ++tile_deliveries; });
    ASSERT_TRUE(session.Start());
    // Wait for the ray or for the session to end without one. Loading the sky
    // takes an arbitrary time on a busy machine; CTest bounds a true hang.
    while (entered.wait_for(std::chrono::milliseconds(10)) != std::future_status::ready &&
           !sirius::render::IsTerminal(session.GetState())) {
    }
    const bool active = entered.wait_for(std::chrono::seconds(0)) == std::future_status::ready;
    const bool cancelled = session.Cancel();
    executor.resume.set_value();
    session.WaitForCompletion();
    ASSERT_TRUE(active) << "the session ended before the private ray started: "
                        << session.GetErrorMessage();
    EXPECT_TRUE(cancelled);
    EXPECT_EQ(session.GetState(), SessionState::Cancelled);
    EXPECT_EQ(tile_deliveries.load(), 0U);
    EXPECT_EQ(executor.steps, 1);
    EXPECT_EQ(executor.rejected, 1);
    EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 0);
}

TEST(RenderSessionProbe, OnePointRegionFeedsConcurrentDeviceProbesAndCancelsPrivately) {
    struct BlockingExecutor final : sirius::backend::TraceStepExecutor {
        std::promise<void> entered, resume;
        std::shared_future<void> resumed = resume.get_future().share();
        std::atomic<int> steps{0}, rejected{0};
        std::optional<sirius::core::CameraLaunch> Launch(
            sirius::core::IMetric& metric, double spin,
            const sirius::core::CameraRay& camera) override {
            return sirius::core::LaunchCameraRay(metric, spin, camera);
        }
        bool Step(sirius::core::Lightray& ray, sirius::core::IMetric& metric,
                  const sirius::core::IntegratorConfig& config,
                  sirius::core::Rk45CoupledState& coupled,
                  sirius::core::Rk45CoupledComparison& comparison) override {
            if (++steps == 2) entered.set_value();
            resumed.wait();
            return sirius::core::Geodesic::IntegrateStepRk45(ray, &metric, config, &coupled,
                                                             &comparison);
        }
        void RejectLastInterval() override { ++rejected; }
    } executor;
    struct Capture {
        std::ostringstream output;
        std::streambuf* previous = std::clog.rdbuf(output.rdbuf());
        ~Capture() { std::clog.rdbuf(previous); }
    } capture;
    auto entered = executor.entered.get_future();
    SessionConfig config;
    sirius::test::ConfigureMovingKerrDetector(config);
    // Exercise the disk-free detector queue in a horizonless metric. Kerr
    // can resolve vacuum probes at launch without taking any RK intervals.
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0;
    config.black_hole_spin = 0;
    config.width = config.height = 4;
    config.samples_per_pixel = 1;
    config.write_output = false;
    config.backend = sirius::render::RenderBackend::Vulkan;
    RenderSession session(executor, 2, sirius::render::kPointDetectorBlockEdge);
    const auto configured = session.Configure(config);
    ASSERT_TRUE(configured) << configured.error().Description();
    ASSERT_TRUE(session.Start());
    const bool active = entered.wait_for(std::chrono::seconds(5)) == std::future_status::ready;
    EXPECT_EQ(session.GetActivePointDetectorBatches(), 1U);
    const bool cancelled = session.Cancel();
    executor.resume.set_value();
    session.WaitForCompletion();
    EXPECT_TRUE(active) << "one detector region did not submit concurrent independent rays\n"
                        << capture.output.str();
    EXPECT_TRUE(cancelled);
    EXPECT_EQ(session.GetState(), SessionState::Cancelled);
    EXPECT_EQ(session.GetActivePointDetectorBatches(), 0U);
    EXPECT_EQ(executor.steps.load(), 2);
    EXPECT_EQ(executor.rejected.load(), 2);
    EXPECT_EQ(session.GetTileScheduler().GetTileCount(), 1);
    EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 0);
    const auto output = capture.output.str();
    for (const std::string_view setup :
         {"[Session] Starting ", "  Metric:", "  Observer:", "  Disk:", "Color mode:",
          "Point-source star field:", "render worker(s)"}) {
        EXPECT_EQ(output.find(setup), std::string::npos) << output;
    }
    EXPECT_EQ(output.find(sirius::render::kSceneEvidencePrefix), std::string::npos);
    EXPECT_EQ(output.find(sirius::render::kVulkanEvidencePrefix), std::string::npos);
    const auto prefix = sirius::render::kSourceSceneEvidencePrefix;
    const auto source = output.find(prefix);
    ASSERT_NE(source, std::string::npos);
    EXPECT_EQ(output.find(prefix, source + prefix.size()), std::string::npos);
    const auto record = nlohmann::json::parse(
        output.substr(source + prefix.size(), output.find('\n', source) - source - prefix.size()));
    EXPECT_EQ(record["point_star_count"], 100000);
    EXPECT_EQ(record["point_seed"], 42);
    EXPECT_EQ(record["backend"], "Vulkan");
    EXPECT_EQ(record["width"], 4);
}

TEST(RenderSessionProbe, CompletionCallbackCanReenterLifecycleWithoutDeadlock) {
    SessionConfig config = ProbeConfig("unused.ppm");
    config.width = 8;
    config.height = 8;
    config.tile_size = 8;
    config.samples_per_pixel = 1;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0.0;
    config.black_hole_spin = 0.0;
    config.enable_disk = false;
    config.write_output = false;
    config.output_path = SessionConfig{}.output_path;

    RenderSession session;
    const auto issue = sirius::render::SessionConfigIssue(config);
    ASSERT_FALSE(issue.has_value()) << *issue;
    ASSERT_TRUE(session.Configure(config));
    bool callback_completed = false;
    bool callback_configured = true;
    session.SetCompletionCallback([&](SessionState state, const std::string&) {
        EXPECT_EQ(state, SessionState::Complete);
        callback_configured = session.Configure(config).has_value();
        session.WaitForCompletion();
        callback_completed = true;
    });

    EXPECT_EQ(session.Execute(), SessionState::Complete);
    EXPECT_TRUE(callback_completed);
    EXPECT_FALSE(callback_configured);
}

TEST(RenderSessionProbe, SequenceCatalogueSharesImmutableSnapshotsAndRejectsInvalidRequests) {
    sirius::render::StarfieldTexture texture;
    sirius::core::PointStarfieldConfig request;
    request.star_count = 100000;
    auto concurrent =
        std::async(std::launch::async, [&texture, request] { return texture.Catalogue(request); });
    const auto first = texture.Catalogue(request);
    ASSERT_TRUE(first);
    EXPECT_EQ(first, concurrent.get());
    ASSERT_EQ(first->Size(), request.star_count);
    const auto initial_direction = first->Stars().front().direction_x;
    auto invalid = request;
    invalid.star_count = 0;
    EXPECT_FALSE(texture.Catalogue(invalid));
    EXPECT_EQ(first, texture.Catalogue(request));
    ++request.seed;
    const auto changed = texture.Catalogue(request);
    ASSERT_TRUE(changed);
    EXPECT_NE(first, changed);
    EXPECT_NE(initial_direction, changed->Stars().front().direction_x);
    EXPECT_EQ(initial_direction, first->Stars().front().direction_x);
    request.max_distance_pc /= 2;
    const auto nearer = texture.Catalogue(request);
    ASSERT_TRUE(nearer);
    EXPECT_NE(changed, nearer);
    EXPECT_LT(nearer->Stars().front().distance_pc, changed->Stars().front().distance_pc);
}

TEST(RenderSessionProbe, PointStarfieldRejectsValuesItsGeneratorWouldClamp) {
    SessionConfig config;
    config.point_starfield = true;
    config.point_starfield_config.star_count = std::numeric_limits<std::uint32_t>::max();
    const auto issue = sirius::render::SessionConfigIssue(config);
    ASSERT_TRUE(issue.has_value());
    EXPECT_NE(issue->find("point-starfield"), std::string::npos);

    config.point_starfield_config = sirius::core::PointStarfieldConfig{};
    config.point_starfield_config.min_distance_pc = std::numeric_limits<float>::quiet_NaN();
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config).has_value());
}

TEST(RenderSessionProbe, SceneEvidenceBindsCanonicalTypedConfiguration) {
    SessionConfig config;
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.9;
    config.width = 5616;
    config.height = 4096;
    config.samples_per_pixel = 4;
    config.camera_fov = 60.0f;
    config.enable_disk = false;
    config.ray_bundles = true;
    config.point_starfield = true;
    config.point_starfield_config.seed = 4294967295u;
    config.point_starfield_config.min_distance_pc = 2.5f;
    config.point_starfield_config.max_distance_pc = 9000.0f;
    config.camera_beta_forward = 0.1;
    config.camera_beta_up = 0.02;
    config.camera_beta_right = -0.01;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.camera_focal_length = 50.0f;
    config.camera_aperture = 2.8f;
    config.camera_focus_distance = 30.0f;

    const std::string evidence = sirius::render::SessionSceneEvidenceJson(config, 100000);
    EXPECT_TRUE(
        evidence.starts_with("{\"schema\":\"sirius-render-scene-v1\",\"backend\":\"Vulkan\","));
    for (const char* field : {
             "\"metric\":\"Kerr\"",
             "\"width\":5616",
             "\"height\":4096",
             "\"samples_per_pixel\":4",
             "\"field_of_view\":60",
             "\"disk_enabled\":false",
             "\"ray_bundles\":true",
             "\"point_starfield\":true",
             "\"point_star_count\":100000",
             "\"point_brightness_scale\":100",
             "\"point_seed\":4294967295",
             "\"point_min_distance_pc\":2.5",
             "\"point_max_distance_pc\":9000",
             "\"camera_beta\":[",
             "\"lens\":\"ThinLens\"",
             "\"focal_length\":50",
             "\"aperture\":",
             "\"focus_distance\":30",
         }) {
        EXPECT_NE(evidence.find(field), std::string::npos) << field;
    }
    EXPECT_EQ(evidence.back(), '}');
}

TEST(RenderSessionProbe, TypedNumericBoundariesMatchTheExternalConfigurationBoundary) {
    SessionConfig config;

    config.camera_focal_length = 10000.1f;
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config).has_value());
    config.camera_focal_length = 50.0f;

    config.volumetric_tau_midplane = 1.0e6f + 1.0f;
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config).has_value());
    config.volumetric_tau_midplane = 10.0f;

    config.enable_turbulence = true;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "turbulence requires volumetric transfer");
    config.enable_turbulence = false;

    config.exposure = 100.1f;
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config).has_value());
    config.exposure = 3.0f;

    config.enable_motion_blur = true;
    config.shutter_time = 1000.1f;
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config).has_value());
    config.enable_motion_blur = false;
    config.shutter_time = sirius::core::kDefaultMotionBlurShutterTime;

    config.enable_film_finish = true;
    config.film_config.halation_radius = std::numeric_limits<float>::infinity();
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "film-finish parameters are outside the represented domain");
    config.film_config.halation_radius = 257.0f;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "film-finish parameters are outside the represented domain");
    config.film_config.halation_radius = 8.0f;
    EXPECT_FALSE(sirius::render::SessionConfigIssue(config).has_value());

    config.enable_disk = false;
    config.metric_id = sirius::core::MetricId::DeSitter;
    config.black_hole_mass = 0.0;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config), "de-Sitter requires positive lambda");
    config.cosmological_constant = 0.001;
    EXPECT_FALSE(sirius::render::SessionConfigIssue(config).has_value());
    config.observer_distance = 55.0;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "positive-lambda observer must remain inside the cosmological trace boundary");
    config.observer_distance = 50.0;

    config.metric_id = sirius::core::MetricId::SchwarzschildDeSitter;
    config.black_hole_mass = 2.0;
    EXPECT_FALSE(sirius::render::SessionConfigIssue(config).has_value());
    config.cosmological_constant = 0.02;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "positive-lambda observer must remain inside the cosmological trace boundary");
    config.cosmological_constant = 0.03;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "Schwarzschild-de-Sitter requires 9*lambda*mass^2 < 1 (sub-Nariai sector)");
}

TEST(RenderSessionProbe, PolarisedRequestsDeclineAndTwoSheetIsRepresented) {
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.7;
    config.color_mode = sirius::core::color_modes::Mode::Polarisation;
    config.enable_polarisation = true;

    config.enable_volumetric_disk = true;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "polarisation is not represented for volumetric transfer");

    config.enable_volumetric_disk = false;
    config.enable_motion_blur = true;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "polarisation is not represented with temporal disk motion blur");

    config.enable_motion_blur = false;
    config.color_mode = sirius::core::color_modes::Mode::TrueColor;
    config.enable_polarisation = false;
    config.enable_disk = false;
    config.metric_id = sirius::core::MetricId::MorrisThorne;
    config.black_hole_spin = 0.0;
    config.black_hole_mass = 1.0;
    config.wormhole_topology = sirius::render::WormholeTopology::OneSheetCapture;
    EXPECT_EQ(sirius::render::SessionConfigIssue(config),
              "metrics without a mass parameter require mass to be zero");

    config.black_hole_mass = 0.0;
    config.wormhole_topology = sirius::render::WormholeTopology::TwoSheet;
    EXPECT_FALSE(sirius::render::SessionConfigIssue(config).has_value());
}

TEST(DisplayBuffer, NonFiniteRadianceIsIdentifiedBeforeEncoding) {
    sirius::render::DisplayBuffer display;
    display.Initialise(1, 1);
    const float invalid[] = {0.0f, std::numeric_limits<float>::quiet_NaN(), 0.0f, 1.0f};
    display.UpdateTile(0, 0, 1, 1, invalid);
    const auto bad = display.FirstNonFiniteIndex();
    ASSERT_TRUE(bad.has_value());
    EXPECT_TRUE(display.AdoptFiniteFrame(1, 1, {1, 2, 3, 1}));
    EXPECT_FALSE(display.AdoptFiniteFrame(1, 2, {0, 0, 0, 1}));
    EXPECT_FALSE(display.AdoptFiniteFrame(1, 1, {0, 0, std::numeric_limits<float>::infinity(), 1}));
    EXPECT_EQ(display.SnapshotFloatData(), (std::vector<float>{1, 2, 3, 1}));
    EXPECT_EQ(*bad, 1u);
}

TEST(DisplayBuffer, MalformedDimensionsAndTilesFailClosed) {
    sirius::render::DisplayBuffer display;
    EXPECT_DEATH(display.Initialise(-1, 1), "precondition.*enforced, terminating");

    display.Initialise(1, 1);
    EXPECT_DEATH(display.UpdateTile(0, 0, 1, 1, nullptr), "precondition.*enforced, terminating");
    const float pixel[] = {0.0f, 0.0f, 0.0f, 1.0f};
    EXPECT_DEATH(display.UpdateTile(1, 0, 1, 1, pixel), "precondition.*enforced, terminating");
    EXPECT_EQ(display.GetUpdateCounter(), 0u);
}

TEST(RenderSessionProbe, CpuPolarisationModeConsumesTransportedDiskStokes) {
    auto render = [](sirius::core::color_modes::Mode mode) {
        SessionConfig cfg;
        cfg.width = 24;
        cfg.height = 24;
        cfg.tile_size = 32;
        cfg.samples_per_pixel = 1;
        cfg.enable_parallel_rendering = false;
        cfg.write_output = false;
        cfg.metric_id = sirius::core::MetricId::Kerr;
        cfg.black_hole_mass = 1.0;
        cfg.black_hole_spin = 0.7;
        cfg.observer_inclination = 75.0 * std::numbers::pi / 180.0;
        cfg.color_mode = mode;
        cfg.enable_polarisation = mode == sirius::core::color_modes::Mode::Polarisation;
        cfg.enable_bloom = false;
        cfg.tonemapper = sirius::core::TonemapType::None;
        cfg.exposure = 1.0f;
        cfg.contrast = 1.0f;
        cfg.saturation = 1.0f;

        RenderSession session;
        EXPECT_TRUE(session.Configure(cfg));
        EXPECT_EQ(session.Execute(), SessionState::Complete);
        return session.GetDisplayBuffer().SnapshotFloatData();
    };

    const auto true_color = render(sirius::core::color_modes::Mode::TrueColor);
    const auto polarisation = render(sirius::core::color_modes::Mode::Polarisation);
    ASSERT_EQ(true_color.size(), polarisation.size());

    double difference = 0.0;
    bool finite = true;
    for (std::size_t i = 0; i < polarisation.size(); ++i) {
        finite = finite && std::isfinite(polarisation[i]);
        if ((i % 4) != 3) {
            difference += std::abs(static_cast<double>(polarisation[i] - true_color[i]));
        }
    }
    EXPECT_TRUE(finite);
    EXPECT_GT(difference, 1.0e-3)
        << "transported disk Stokes data did not reach the rendered colour branch";
}

// The Morris-Thorne wormhole renders on the CPU path through the exact isotropic
// Cartesian Ellis chart: the session must complete (not decline), and the frame must show
// the one-sheet wormhole structure - some rays captured at the throat (the
// dark centre) and some escaping past it (the lensed background), so the
// image is non-constant with genuinely dark pixels present.
TEST(RenderSessionProbe, CpuMorrisThorneRenderCompletes) {
    namespace fs = std::filesystem;
    const ScopedTemporaryDirectory temporary_directory("sirius-wormhole-probe");
    const fs::path& dir = temporary_directory.path();
    const std::string png_path = (dir / "probe_wormhole.png").string();

    SessionConfig cfg;
    cfg.width = 64;
    cfg.height = 64;
    cfg.samples_per_pixel = 4;
    cfg.tile_size = 64;
    cfg.enable_parallel_rendering = false;
    cfg.metric_id = sirius::core::MetricId::MorrisThorne;
    cfg.black_hole_mass = 0.0;
    cfg.enable_disk = false;
    // Throat large enough that its shadow spans several pixels at 64x64 with
    // the default observer distance; a b0 = 1 throat subtends ~1 pixel and
    // vanishes under sample jitter and tonemapping.
    cfg.throat_radius = 5.0;
    // The probe asserts trace physics (captured versus escaped rays), so the
    // film bloom stays off: at these scales it floods the throat shadow with
    // light from the surrounding Einstein ring.
    cfg.enable_bloom = false;
    cfg.output_path = png_path;

    RenderSession session;
    ASSERT_TRUE(session.Configure(cfg)) << "Session must accept the CPU wormhole config";
    ASSERT_EQ(session.Execute(), SessionState::Complete)
        << "Morris-Thorne must render on the CPU path, not decline";
    ASSERT_TRUE(fs::exists(png_path));

    int pw = 0, ph = 0, pc = 0;
    unsigned char* png = stbi_load(png_path.c_str(), &pw, &ph, &pc, 3);
    ASSERT_NE(png, nullptr) << stbi_failure_reason();
    EXPECT_EQ(pw, 64);
    EXPECT_EQ(ph, 64);

    bool varies = false;
    int dark_pixels = 0;
    for (int p = 0; p < pw * ph; ++p) {
        unsigned char r = png[3 * p], g = png[3 * p + 1], b = png[3 * p + 2];
        if (r != png[0] || g != png[1] || b != png[2]) varies = true;
        if (r < 8 && g < 8 && b < 8) ++dark_pixels;
    }
    EXPECT_TRUE(varies) << "Wormhole frame is constant (nothing rendered)";
    EXPECT_GT(dark_pixels, 0) << "No throat shadow: no rays were captured";
    EXPECT_LT(dark_pixels, pw * ph) << "Frame entirely dark: no rays escaped";
    stbi_image_free(png);
}

TEST(RenderSessionProbe, EveryRegisteredCpuMetricCompletesAFrame) {
    std::size_t advertised_cpu_metrics = 0;
    for (const auto& info : sirius::core::MetricRegistry()) {
        if (!info.cpu_supported) continue;
        ++advertised_cpu_metrics;
        SCOPED_TRACE(info.canonical_name);

        SessionConfig cfg;
        cfg.width = 4;
        cfg.height = 4;
        cfg.samples_per_pixel = 1;
        cfg.tile_size = 8;
        cfg.enable_parallel_rendering = false;
        cfg.write_output = false;
        cfg.enable_disk = false;
        cfg.enable_bloom = false;
        cfg.metric_id = info.id;

        switch (info.id) {
            case sirius::core::MetricId::Minkowski:
                cfg.black_hole_mass = 0.0;
                break;
            case sirius::core::MetricId::Kerr:
                cfg.black_hole_spin = 0.5;
                break;
            case sirius::core::MetricId::ReissnerNordstrom:
                cfg.black_hole_charge = 0.3;
                break;
            case sirius::core::MetricId::KerrNewman:
                cfg.black_hole_spin = 0.3;
                cfg.black_hole_charge = 0.3;
                break;
            case sirius::core::MetricId::DeSitter:
                cfg.black_hole_mass = 0.0;
                cfg.cosmological_constant = 0.001;
                break;
            case sirius::core::MetricId::SchwarzschildDeSitter:
                cfg.cosmological_constant = 0.001;
                break;
            case sirius::core::MetricId::Schwarzschild:
                break;
            case sirius::core::MetricId::MorrisThorne:
            case sirius::core::MetricId::Alcubierre:
                cfg.black_hole_mass = 0.0;
                break;
        }

        RenderSession session;
        ASSERT_TRUE(session.Configure(cfg));
        EXPECT_EQ(session.Execute(), SessionState::Complete);
    }
    EXPECT_EQ(advertised_cpu_metrics, 9u);
}

TEST(RenderSessionProbe, NumericalRayFailureKeepsCpuTilesPrivateAndPreventsOutput) {
    const ScopedTemporaryDirectory temporary_directory("sirius-cpu-ray-failure");
    for (bool parallel : {false, true}) {
        for (bool with_callback : {false, true}) {
            SCOPED_TRACE(with_callback);
            SCOPED_TRACE(parallel);
            auto config = ProbeConfig(
                (temporary_directory.path() / (parallel ? "parallel.ppm" : "sequential.ppm"))
                    .string());
            config.width = 1;
            config.height = 1;
            config.tile_size = 1;
            config.enable_parallel_rendering = parallel;
            config.thread_count = parallel ? 2 : 0;
            // A charged rotating hole uses the Cartesian tracer even when the
            // separated Kerr solver could resolve the same boosted camera.
            config.metric_id = sirius::core::MetricId::KerrNewman;
            config.black_hole_charge = 0.1;
            config.observer_distance = 30.0;
            config.observer_inclination = 80.0 * std::numbers::pi / 180.0;
            config.enable_disk = false;
            // A represented timelike observer whose highly boosted rays reach the
            // integrator's minimum step. This exercises the real tracer failure,
            // rather than substituting a failed shading callback.
            config.camera_beta_forward = -0.9999999999;
            // Obtain the diagnostic values from the real tracer independently of
            // the session's error formatting and callback routing.
            sirius::core::KerrSchildFamily metric(sirius::core::KerrSchildParams::KerrNewman(
                config.black_hole_mass, config.black_hole_spin * config.black_hole_mass,
                config.black_hole_charge * config.black_hole_mass));
            const auto domain = sirius::render::BuildTraceDomainParameters(
                {.metric_id = config.metric_id,
                 .metric_mass = config.black_hole_mass,
                 .cosmological_constant = 0.0,
                 .observer_radius = config.observer_distance,
                 .throat_radius = 1.0,
                 .bubble_radius = 1.0,
                 .bubble_sigma = 1.0});
            sirius::backend::TracerConfig trace;
            trace.enable_disk = false;
            trace.escape_radius = domain.escape_radius;
            trace.horizon_factor = 1.0f;
            trace.max_steps = sirius::render::kRenderTraceMaximumAttempts;
            trace.integrator.initial_step = domain.cpu_initial_step;
            trace.integrator.max_step = domain.max_step;
            trace.integrator.min_step = domain.cpu_min_step;
            trace.integrator.abs_tolerance = 5e-6f;
            trace.integrator.rel_tolerance = 5e-6f;
            sirius::backend::GeodesicTracer tracer(&metric, trace);
            sirius::core::CameraConfig camera_config;
            camera_config.r = config.observer_distance;
            camera_config.theta = config.observer_inclination;
            camera_config.fov = config.camera_fov;
            camera_config.width = config.width;
            camera_config.height = config.height;
            camera_config.beta_x = config.camera_beta_forward;
            sirius::core::PinholeCamera camera(camera_config);
            std::optional<sirius::backend::TraceResult> first;
            sirius::core::ForEachCameraSample(config.samples_per_pixel, [&](const auto& sample) {
                if (first) return;
                const auto projection = camera.ProjectFilmForObserver(
                    sample.image_u, sample.image_v, sample.pupil_u, sample.pupil_v);
                ASSERT_TRUE(projection);
                first = tracer.Trace(projection->ray);
            });
            ASSERT_TRUE(first.has_value());
            ASSERT_TRUE(first->numerical_failure);
            ASSERT_NE(first->coupled_failure, sirius::core::CoupledStepFailure::WorkLimit);
            const auto diagnostic = std::format(
                "numerical ray failure (coupled failure: {}, integrator termination: {}, attempts: "
                "{}, "
                "accepted affine distance: {})",
                sirius::core::CoupledStepFailureName(first->coupled_failure),
                first->integrator_termination, first->steps_taken, first->affine_length);
            RenderSession session;
            SessionState callback_state = SessionState::Idle;
            std::string message;
            if (with_callback) {
                session.SetCompletionCallback([&](SessionState state, const std::string& detail) {
                    callback_state = state;
                    message = detail;
                });
            }
            ASSERT_TRUE(session.Configure(config));
            testing::internal::CaptureStderr();
            const auto terminal = session.Execute();
            const auto stderr_output = testing::internal::GetCapturedStderr();
            EXPECT_EQ(terminal, SessionState::Failed);
            EXPECT_NE(stderr_output.find(diagnostic), std::string::npos) << stderr_output;
            EXPECT_NE(stderr_output.find("sample 0"), std::string::npos) << stderr_output;
            if (with_callback) {
                EXPECT_EQ(callback_state, SessionState::Failed);
                EXPECT_NE(message.find(diagnostic), std::string::npos) << message;
                EXPECT_NE(stderr_output.find(message), std::string::npos) << stderr_output;
            } else {
                EXPECT_EQ(callback_state, SessionState::Idle);
                EXPECT_TRUE(message.empty());
            }
            EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 0);
            EXPECT_FALSE(std::filesystem::exists(config.output_path));
            const auto frame = session.GetDisplayBuffer().SnapshotFloatData();
            ASSERT_EQ(frame.size(), 4u);
            EXPECT_EQ(frame, std::vector<float>(4, 0.0f));
            if (parallel && !with_callback) {
                // A later generation must discard the successful first pose
                // and propagate the same physical failure to the parent.
                auto good = config;
                good.camera_beta_forward = 0;
                config.frame_timing = {1, 24, 180, {good, config}};
                RenderSession exposure;
                ASSERT_TRUE(exposure.Configure(config));
                int finished = 0;
                exposure.SetProgressCallback(
                    [&](float, int done, int, double) { finished = done; });
                ASSERT_EQ(exposure.Execute(), SessionState::Failed);
                EXPECT_EQ(finished, 1);
                EXPECT_NE(exposure.GetErrorMessage().find(diagnostic), std::string::npos);
                EXPECT_TRUE(exposure.GetDisplayBuffer().SnapshotFloatData().empty());
                EXPECT_FALSE(std::filesystem::exists(config.output_path));
            }
        }
    }
}

TEST(RenderSessionProbe, ExhaustedNonKerrRayCannotPublishACompletedBlackFrame) {
    const ScopedTemporaryDirectory temporary_directory("sirius-cpu-work-limit");
    for (const bool parallel : {false, true}) {
        SCOPED_TRACE(parallel);
        SessionConfig config;
        config.width = config.height = config.tile_size = 1;
        config.samples_per_pixel = 1;
        config.enable_parallel_rendering = parallel;
        config.thread_count = parallel ? 2 : 0;
        config.metric_id = sirius::core::MetricId::ReissnerNordstrom;
        config.black_hole_mass = 1.0;
        config.black_hole_spin = 0.0;
        config.black_hole_charge = 0.5;
        config.enable_disk = false;
        config.enable_bloom = false;
        config.observer_distance = 1000.0;
        config.camera_beta_forward = 0.9999;
        config.output_path =
            (temporary_directory.path() / (parallel ? "parallel.ppm" : "sequential.ppm")).string();
        // A charged static hole uses the Cartesian tracer rather than a
        // separated sky solver. This receding observer gives the central past
        // ray coordinate speed sqrt((1-beta)/(1+beta)), about 0.0071, so it
        // cannot reach either the horizon or enclosing escape sphere in 20000
        // attempts. This exercises the production work envelope without
        // reducing it or replacing the tracer with a failed callback.
        RenderSession session;
        SessionState callback_state = SessionState::Idle;
        std::string message;
        session.SetCompletionCallback([&](SessionState state, const std::string& detail) {
            callback_state = state;
            message = detail;
        });
        ASSERT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Failed);
        EXPECT_EQ(callback_state, SessionState::Failed);
        EXPECT_NE(message.find("ray work limit exhausted"), std::string::npos) << message;
        EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 0);
        EXPECT_FALSE(std::filesystem::exists(config.output_path));
        EXPECT_EQ(session.GetDisplayBuffer().SnapshotFloatData(), std::vector<float>(4, 0.0f));

        // A completed capture remains a valid dark image on the same route.
        config.observer_distance = 30.0;
        config.camera_beta_forward = 0.0;
        config.write_output = false;
        config.output_path = SessionConfig{}.output_path;
        RenderSession captured;
        ASSERT_TRUE(captured.Configure(config));
        EXPECT_EQ(captured.Execute(), SessionState::Complete);
        EXPECT_EQ(captured.GetTileScheduler().GetCompletedCount(), 1);
    }
}

TEST(RenderSessionProbe, LaterGoodCameraSampleCannotEraseCpuNumericalFailure) {
    const ScopedTemporaryDirectory temporary_directory("sirius-cpu-sample-failure");
    auto config = ProbeConfig((temporary_directory.path() / "mixed.ppm").string());
    config.width = 1;
    config.height = 1;
    config.tile_size = 1;
    config.samples_per_pixel = 3;
    config.observer_distance = 30.0;
    config.observer_inclination = 80.0 * std::numbers::pi / 180.0;
    config.camera_fov = 170.0f;
    config.camera_beta_forward = 0.999999;
    config.enable_disk = false;

    // Independently trace the unchanged deterministic sample packets. The
    // receding observer makes the central past ray too slow to reach capture
    // within the production attempt envelope; both off-axis rays escape.
    // Thus a later success must not erase the middle ray's numerical failure.
    // The older extreme approaching boost now makes all three rays decline
    // under coupled accuracy checks and cannot witness this ordering contract.
    sirius::core::KerrSchildFamily metric(sirius::core::KerrSchildParams::Kerr(1.0, 0.9));
    const auto domain =
        sirius::render::BuildTraceDomainParameters({.metric_id = config.metric_id,
                                                    .metric_mass = config.black_hole_mass,
                                                    .cosmological_constant = 0.0,
                                                    .observer_radius = config.observer_distance,
                                                    .throat_radius = 1.0,
                                                    .bubble_radius = 1.0,
                                                    .bubble_sigma = 1.0});
    sirius::backend::TracerConfig trace;
    trace.enable_disk = false;
    trace.escape_radius = domain.escape_radius;
    trace.horizon_factor = 1.0f;
    trace.max_steps = sirius::render::kRenderTraceMaximumAttempts;
    trace.integrator.initial_step = domain.cpu_initial_step;
    trace.integrator.max_step = domain.max_step;
    trace.integrator.min_step = domain.cpu_min_step;
    trace.integrator.abs_tolerance = 5e-6f;
    trace.integrator.rel_tolerance = 5e-6f;
    sirius::backend::GeodesicTracer tracer(&metric, trace);
    sirius::core::CameraConfig camera_config;
    camera_config.r = config.observer_distance;
    camera_config.theta = config.observer_inclination;
    camera_config.fov = config.camera_fov;
    camera_config.width = config.width;
    camera_config.height = config.height;
    camera_config.beta_x = config.camera_beta_forward;
    sirius::core::PinholeCamera camera(camera_config);
    std::vector<bool> failures;
    std::vector<sirius::backend::TraceResult::Outcome> outcomes;
    std::vector<sirius::core::CoupledStepFailure> reasons;
    sirius::core::ForEachCameraSample(config.samples_per_pixel, [&](const auto& sample) {
        const auto ray = camera.GenerateRayForObserver(0, 0, sample.image_u, sample.image_v,
                                                       sample.pupil_u, sample.pupil_v);
        const auto result = tracer.Trace(ray);
        failures.push_back(result.numerical_failure);
        outcomes.push_back(result.outcome);
        reasons.push_back(result.coupled_failure);
    });
    ASSERT_EQ(failures, (std::vector<bool>{false, true, false}));
    using Outcome = sirius::backend::TraceResult::Outcome;
    ASSERT_EQ(outcomes,
              (std::vector<Outcome>{Outcome::Escaped, Outcome::MaxSteps, Outcome::Escaped}));
    ASSERT_EQ(reasons[1], sirius::core::CoupledStepFailure::WorkLimit);

    for (bool parallel : {false, true}) {
        SCOPED_TRACE(parallel);
        config.enable_parallel_rendering = parallel;
        config.thread_count = parallel ? 2 : 0;
        RenderSession session;
        std::string message;
        session.SetCompletionCallback(
            [&](SessionState, const std::string& detail) { message = detail; });
        ASSERT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Failed);
        EXPECT_NE(message.find("sample 1"), std::string::npos) << message;
        EXPECT_NE(message.find("ray work limit exhausted"), std::string::npos) << message;
        EXPECT_EQ(session.GetTileScheduler().GetCompletedCount(), 0);
        EXPECT_FALSE(std::filesystem::exists(config.output_path));
        EXPECT_EQ(session.GetDisplayBuffer().SnapshotFloatData(), std::vector<float>(4, 0.0f));
    }
}

TEST(RenderSessionProbe, FlatTextureRefusesFailedDeviceLaunchWithoutPublishing) {
    struct RefusingExecutor final : sirius::backend::TraceStepExecutor {
        int launches = 0;
        std::optional<sirius::core::CameraLaunch> Launch(sirius::core::IMetric&, double,
                                                         const sirius::core::CameraRay&) override {
            ++launches;
            return std::nullopt;
        }
        bool Step(sirius::core::Lightray&, sirius::core::IMetric&,
                  const sirius::core::IntegratorConfig&, sirius::core::Rk45CoupledState&,
                  sirius::core::Rk45CoupledComparison&) override {
            ADD_FAILURE() << "flat texture rays require no adaptive interval";
            return false;
        }
    } executor;
    SessionConfig config;
    config.width = config.height = config.samples_per_pixel = 1;
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0;
    config.enable_disk = false;
    config.write_output = false;
    RenderSession session(executor, 1, 1);
    ASSERT_TRUE(session.Configure(config));
    session.SetCompletedTileCallback([](int, int, int, int, std::span<const float>) {
        ADD_FAILURE() << "published failed ray";
    });
    EXPECT_EQ(session.Execute(), SessionState::Failed);
    EXPECT_EQ(executor.launches, 1);
    EXPECT_NE(session.GetErrorMessage().find("invalid flat-space camera launch"),
              std::string::npos);
}

// Write a linear RGB sky.
template <class Value>
void WriteSky(const std::string& path, int width, int height, Value&& value) {
    std::vector<float> rgb;
    for (int y = 0; y < height; ++y)
        for (int x = 0; x < width; ++x)
            for (int c = 0; c < 3; ++c) rgb.push_back(static_cast<float>(value(x, y, c)));
    const char* reason = nullptr;
    ASSERT_EQ(SaveEXR(rgb.data(), width, height, 3, 0, path.c_str(), &reason), TINYEXR_SUCCESS);
}

SessionConfig FlatSkyConfig() {
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.enable_disk = false;
    config.write_output = false;
    config.observer_inclination = std::numbers::pi / 2;
    config.samples_per_pixel = 1;
    config.width = config.height = 4;
    config.camera_fov = 40;
    return config;
}

TEST(SessionSky, ChosenImageAppearsTheRightWayRound) {
    const ScopedTemporaryDirectory directory("sirius-chosen-sky");
    auto config = FlatSkyConfig();
    config.width = config.height = 8;
    config.sky_path = (directory.path() / "quadrants.exr").string();
    config.write_output = true;  // EXR keeps the frame linear.
    config.output_path = (directory.path() / "frame.exr").string();
    // Red on the left, blue on the right, green added to the upper half. The
    // camera on +X looks along -X, at the centre of the image.
    ASSERT_NO_FATAL_FAILURE(WriteSky(config.sky_path, 256, 128, [](int x, int y, int c) {
        return c == 0 ? (x < 128 ? 3. : 0.) : c == 1 ? (y < 64 ? 5. : 0.) : (x < 128 ? 0. : 7.);
    }));
    RenderSession session;
    ASSERT_TRUE(session.Configure(config));
    ASSERT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
    const auto pixels = session.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 256u);
    // Outer pixels lie over 16 degrees from the edges between quadrants.
    for (int y : {0, 7})
        for (int x : {0, 7}) {
            const auto* rgb = &pixels[static_cast<std::size_t>(4 * (8 * y + x))];
            EXPECT_NEAR(rgb[0], x == 0 ? 3 : 0, 1e-5) << x << ' ' << y;
            EXPECT_NEAR(rgb[1], y == 0 ? 5 : 0, 1e-5) << x << ' ' << y;
            EXPECT_NEAR(rgb[2], x == 0 ? 0 : 7, 1e-5) << x << ' ' << y;
        }
    EXPECT_EQ(session.GetFailedSamples(), 0u);

    const auto scene = nlohmann::json::parse(sirius::render::SessionSceneEvidenceJson(config, 0));
    EXPECT_EQ(scene.at("sky_image").at("file"), "quadrants.exr");
}

TEST(SessionSky, UnusableImagesAreRefusedByName) {
    const ScopedTemporaryDirectory directory("sirius-bad-sky");
    auto config = FlatSkyConfig();
    const auto refused = [&](const std::string& name, const std::string& reason) {
        config.sky_path = (directory.path() / name).string();
        RenderSession session;
        ASSERT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Failed);
        EXPECT_NE(session.GetErrorMessage().find(name), std::string::npos);
        EXPECT_NE(session.GetErrorMessage().find(reason), std::string::npos)
            << session.GetErrorMessage();
    };
    refused("missing.exr", "missing or unreadable");
    std::ofstream(directory.path() / "text.png") << "not an image";
    refused("text.png", "not a PNG, JPEG, HDR or EXR image");
    const auto write = [&](const char* name, int width, float value) {
        ASSERT_NO_FATAL_FAILURE(WriteSky((directory.path() / name).string(), width, 32,
                                         [&](int, int, int) { return value; }));
    };
    write("square.exr", 32, 1);
    refused("square.exr", "twice as wide");
    write("negative.exr", 64, -1);
    refused("negative.exr", "negative or non-finite");
    config.point_starfield = true;
    EXPECT_TRUE(sirius::render::SessionConfigIssue(config));
}

TEST(SessionSky, OneLostRayIsCountedAndASecondStopsTheFrame) {
    // 10240 samples allow one failure at one in ten thousand.
    struct LosingExecutor final : sirius::backend::TraceStepExecutor {
        int launches = 0, first = 0, last = 0;
        std::optional<sirius::core::CameraLaunch> Launch(
            sirius::core::IMetric& metric, double spin,
            const sirius::core::CameraRay& camera) override {
            if (++launches >= first && launches <= last) return std::nullopt;
            return sirius::core::LaunchCameraRay(metric, spin, camera);
        }
        bool Step(sirius::core::Lightray& ray, sirius::core::IMetric& metric,
                  const sirius::core::IntegratorConfig& config,
                  sirius::core::Rk45CoupledState& coupled,
                  sirius::core::Rk45CoupledComparison& comparison) override {
            return sirius::core::Geodesic::IntegrateStepRk45(ray, &metric, config, &coupled,
                                                             &comparison);
        }
    };
    const ScopedTemporaryDirectory directory("sirius-lost-ray");
    auto config = FlatSkyConfig();
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.ray_bundles = true;  // Integrate each ray instead of the flat shortcut.
    config.sky_path = (directory.path() / "uniform.exr").string();
    ASSERT_NO_FATAL_FAILURE(
        WriteSky(config.sky_path, 64, 32, [](int, int, int c) { return .25 * (c + 1); }));
    for (const int samples : {1, 4}) {
        SCOPED_TRACE(samples);
        config.samples_per_pixel = samples;
        config.width = samples == 1 ? 128 : 64;
        config.height = samples == 1 ? 80 : 40;
        LosingExecutor one;
        one.first = one.last = 77;
        RenderSession session(one, 1, 64);
        ASSERT_TRUE(session.Configure(config));
        ASSERT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        EXPECT_EQ(session.GetFailedSamples(), 1u);
        EXPECT_EQ(session.GetLostPixels(), samples == 1 ? 1u : 0u);
        // Losing a ray neither ends its pixel early nor traces it again.
        EXPECT_EQ(one.launches, config.width * config.height * samples);
        EXPECT_TRUE(session.GetTileScheduler().AllComplete());
        const auto pixels = session.GetDisplayBuffer().SnapshotFloatData();
        int magenta = 0;
        for (std::size_t i = 0; i < pixels.size(); i += 4) {
            if (pixels[i] == 1 && pixels[i + 1] == 0 && pixels[i + 2] == 1) {
                ++magenta;
                continue;
            }
            // Leaving a ray out must not darken the mean of the others.
            for (std::size_t c = 0; c < 3; ++c)
                ASSERT_NEAR(pixels[i + c], .25 * (static_cast<double>(c) + 1), 1e-6) << i;
        }
        EXPECT_EQ(magenta, samples == 1 ? 1 : 0);

        LosingExecutor two;
        two.first = 77;
        two.last = 78;
        RenderSession stopped(two, 1, 64);
        ASSERT_TRUE(stopped.Configure(config));
        EXPECT_EQ(stopped.Execute(), SessionState::Failed);
        EXPECT_NE(stopped.GetErrorMessage().find("numerical ray failure"), std::string::npos)
            << stopped.GetErrorMessage();
        EXPECT_EQ(two.launches, two.last);
    }
}

TEST(SessionSky, RefusedDeviceWorkIsNeverALostRay) {
    // 10240 samples would tolerate one numerical failure.
    struct StoppingExecutor final : sirius::backend::TraceStepExecutor {
        std::function<void()> stop;
        bool aborted = false;
        int launches = 0;
        bool Aborted() const override { return aborted; }
        std::optional<sirius::core::CameraLaunch> Launch(
            sirius::core::IMetric& metric, double spin,
            const sirius::core::CameraRay& camera) override {
            if (++launches >= 77) {
                stop();
                return std::nullopt;
            }
            return sirius::core::LaunchCameraRay(metric, spin, camera);
        }
        bool Step(sirius::core::Lightray& ray, sirius::core::IMetric& metric,
                  const sirius::core::IntegratorConfig& config,
                  sirius::core::Rk45CoupledState& coupled,
                  sirius::core::Rk45CoupledComparison& comparison) override {
            return sirius::core::Geodesic::IntegrateStepRk45(ray, &metric, config, &coupled,
                                                             &comparison);
        }
    };
    const ScopedTemporaryDirectory directory("sirius-refused-ray");
    auto config = FlatSkyConfig();
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.ray_bundles = true;  // Integrate each ray instead of the flat shortcut.
    config.width = 128;
    config.height = 80;
    config.sky_path = (directory.path() / "uniform.exr").string();
    ASSERT_NO_FATAL_FAILURE(WriteSky(config.sky_path, 64, 32, [](int, int, int) { return .5; }));
    for (const bool cancel : {false, true}) {
        SCOPED_TRACE(cancel);
        StoppingExecutor executor;
        RenderSession session(executor, 1, 64);
        executor.stop = [&] {
            if (cancel)
                session.Cancel();
            else
                executor.aborted = true;
        };
        ASSERT_TRUE(session.Configure(config));
        testing::internal::CaptureStderr();
        const auto state = session.Execute();
        const auto log = testing::internal::GetCapturedStderr();
        EXPECT_EQ(state, cancel ? SessionState::Cancelled : SessionState::Failed);
        EXPECT_EQ(executor.launches, 77);
        EXPECT_EQ(session.GetFailedSamples(), 0u);
        EXPECT_EQ(session.GetLostPixels(), 0u);
        EXPECT_EQ(log.find("Left out a failed ray"), std::string::npos) << log;
        if (!cancel) {
            EXPECT_NE(session.GetErrorMessage().find("device work stopped"), std::string::npos)
                << session.GetErrorMessage();
        }
    }
}

TEST(SkyFrequency, RatioMatchesStaticAndMovingObservers) {
    using namespace sirius::core;
    const auto ratio = [](SessionConfig config, double u) {
        CameraConfig camera;
        camera.r = config.observer_distance;
        camera.theta = config.observer_inclination;
        camera.fov = config.camera_fov;
        camera.width = camera.height = 4;
        camera.beta_x = config.camera_beta_forward;
        const PinholeCamera pinhole(camera);
        const auto film = pinhole.ProjectFilmForObserver(u, 2);
        const auto metric = sirius::render::detail::CreateSessionMetric(config);
        const auto launch = film ? LaunchCameraRay(*metric, 0, film->ray) : std::nullopt;
        if (!launch) return 0.;
        return sirius::render::detail::SkyFrequencyRatio(*metric, config, launch->position,
                                                         launch->tangent)
            .value_or(0);
    };
    auto config = FlatSkyConfig();
    EXPECT_NEAR(ratio(config, .3), 1, 1e-6);
    // Motion along the line of sight: sqrt((1 + beta) / (1 - beta)).
    config.camera_beta_forward = .6;
    EXPECT_NEAR(ratio(config, 2), 2, 1e-6);
    config.camera_beta_forward = -.6;
    EXPECT_NEAR(ratio(config, 2), .5, 1e-6);
    // An unboosted camera is the Eulerian observer of the horizon-penetrating
    // chart, which falls inward past the static observer at speed 2M / r. Along
    // the radial line of sight the static shift 1 / sqrt(1 - 2M / r) gains the
    // Doppler factor sqrt((1 + 2M / r) / (1 - 2M / r)).
    config.camera_beta_forward = 0;
    config.metric_id = MetricId::Schwarzschild;
    config.black_hole_mass = 1;
    config.observer_distance = 10;
    EXPECT_NEAR(ratio(config, 2), std::sqrt(1.2) / .8, 1e-6);
    // Moving outward at that speed makes the camera static. It then sees
    // infinity shifted by the same factor in every direction.
    config.camera_beta_forward = -.2;
    for (double u : {.4, 2., 3.7}) EXPECT_NEAR(ratio(config, u), 1 / std::sqrt(.8), 1e-6);
}

TEST(RenderSessionProbe, FullFisheyeMatchesIntegratedRaysAndMasksOnlyBeyondAntipode) {
    const ScopedTemporaryDirectory directory("sirius-fisheye");
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.enable_disk = false;
    config.width = config.height = 65;
    config.samples_per_pixel = 1;
    config.camera_fov = 360;
    config.camera_beta_forward = .15;
    config.camera_roll_degrees = 37;
    config.lens_type = sirius::core::LensType::Fisheye;
    config.output_path = (directory.path() / "sphere.exr").string();
    RenderSession analytic;
    ASSERT_TRUE(analytic.Configure(config));
    ASSERT_EQ(analytic.Execute(), SessionState::Complete) << analytic.GetErrorMessage();
    const auto pixels = analytic.GetDisplayBuffer().SnapshotFloatData();
    config.ray_bundles = true;
    config.output_path = (directory.path() / "integrated.exr").string();
    RenderSession integrated;
    ASSERT_TRUE(integrated.Configure(config));
    ASSERT_EQ(integrated.Execute(), SessionState::Complete) << integrated.GetErrorMessage();
    const auto reference = integrated.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 65u * 65 * 4);
    ASSERT_EQ(reference.size(), pixels.size());
    double rear = 0;
    for (int y = 0; y < 65; ++y) {
        for (int x = 0; x < 65; ++x) {
            const auto radius = std::hypot(x - 32, y - 32);
            for (int c = 0; c < 3; ++c) {
                const auto i = (65 * y + x) * 4 + c;
                EXPECT_NEAR(pixels[i], reference[i], 1e-6) << i;
                if (radius > 32.5) {
                    EXPECT_EQ(pixels[i], 0) << i;
                } else if (radius > 16.25) {
                    rear += pixels[i];
                }
            }
        }
    }
    EXPECT_GT(rear, 0);
}

TEST(RenderSessionProbe, FlatTextureMatchesIntegratedMovingThinLens) {
    const ScopedTemporaryDirectory directory("sirius-flat-texture");
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0;
    config.black_hole_spin = 0;
    config.enable_disk = false;
    config.width = 7;
    config.height = 5;
    config.camera_fov = 24;
    config.camera_beta_forward = 0.15;
    config.camera_beta_up = 0.4;
    config.camera_beta_right = -0.1;
    config.observer_azimuth = 0.72;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.samples_per_pixel = 3;
    config.enable_parallel_rendering = false;
    config.output_path = (directory.path() / "analytic.exr").string();
    RenderSession analytic;
    ASSERT_TRUE(analytic.Configure(config));
    ASSERT_EQ(analytic.Execute(), SessionState::Complete) << analytic.GetErrorMessage();
    const auto pixels = analytic.GetDisplayBuffer().SnapshotFloatData();

    // Bundles force the independent adaptive trajectory through the finite
    // boundary. Texture shading uses only its central Eulerian direction.
    config.ray_bundles = true;
    config.output_path = (directory.path() / "integrated.exr").string();
    RenderSession integrated;
    ASSERT_TRUE(integrated.Configure(config));
    ASSERT_EQ(integrated.Execute(), SessionState::Complete) << integrated.GetErrorMessage();
    const auto reference = integrated.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 140u);
    ASSERT_EQ(reference.size(), pixels.size());
    double total = 0;
    for (std::size_t i = 0; i < reference.size(); ++i) {
        EXPECT_NEAR(pixels[i], reference[i], 1e-6) << i;
        if (i % 4 != 3) total += reference[i];
    }
    EXPECT_GT(total, 0);
}

TEST(RenderSessionProbe, CameraShutterResolvesLinearStillsBeforeDisplayAndCancelsCleanly) {
    const ScopedTemporaryDirectory directory("sirius-shutter");
    SessionConfig config;
    config.width = 4;
    config.height = 3;
    config.samples_per_pixel = 1;
    config.thread_count = 3;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.8;
    config.observer_inclination = 1.2;
    config.observer_distance = 20;
    auto left = config;
    auto right = config;
    left.camera_fov = 40;
    right.camera_fov = 80;
    left.output_path = (directory.path() / "left.exr").string();
    right.output_path = (directory.path() / "right.exr").string();
    RenderSession first;
    RenderSession second;
    ASSERT_TRUE(first.Configure(left));
    ASSERT_TRUE(second.Configure(right));
    ASSERT_EQ(first.Execute(), SessionState::Complete);
    ASSERT_EQ(second.Execute(), SessionState::Complete);
    auto mean = first.GetDisplayBuffer().SnapshotFloatData();
    const auto other = second.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_NE(mean, other);
    ASSERT_EQ(mean.size(), other.size());
    for (std::size_t i = 0; i < mean.size(); ++i)
        mean[i] = static_cast<float>((static_cast<double>(mean[i]) + other[i]) / 2);

    config.frame_timing = {1, 24, 180, {left, left, right, right}};
    config.output_path = (directory.path() / "mean.exr").string();
    RenderSession linear;
    ASSERT_TRUE(linear.Configure(config));
    ASSERT_EQ(linear.Execute(), SessionState::Complete);
    EXPECT_EQ(linear.GetDisplayBuffer().SnapshotFloatData(), mean);

    auto weighted = config;
    weighted.output_path = (directory.path() / "weighted.exr").string();
    auto& profile = weighted.frame_timing->shutter_profile;
    profile = {{.05, 1}, {.15, 2}, {.65, 4}, {.95, 5}};
    RenderSession shaped;
    ASSERT_TRUE(shaped.Configure(weighted));
    ASSERT_EQ(shaped.Execute(), SessionState::Complete);
    const auto actual = shaped.GetDisplayBuffer().SnapshotFloatData();
    const auto original = first.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(actual.size(), original.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
        EXPECT_EQ(actual[i], static_cast<float>((3. * original[i] + 9. * other[i]) / 12.)) << i;
    const auto evidence = nlohmann::json::parse(SequenceFrameJson(weighted)).at("shutter");
    EXPECT_EQ(evidence.at("filter"), "weighted_samples");
    EXPECT_EQ(evidence.at("profile"),
              nlohmann::json::parse("[[0.05,1],[0.15,2],[0.65,4],[0.95,5]]"));
    profile[0].weight = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(SessionConfigIssue(weighted));
    profile[0].weight = 1;
    profile.pop_back();
    EXPECT_TRUE(SessionConfigIssue(weighted));

    config.output_path = (directory.path() / "display.png").string();
    ApplySessionDisplayPipeline(mean, config.width, config.height, config);
    RenderSession display;
    ASSERT_TRUE(display.Configure(config));
    ASSERT_EQ(display.Execute(), SessionState::Complete);
    EXPECT_EQ(display.GetDisplayBuffer().SnapshotFloatData(), mean);

    config.output_path = (directory.path() / "cancel.exr").string();
    RenderSession cancelled;
    ASSERT_TRUE(cancelled.Configure(config));
    cancelled.SetProgressCallback([&](float, int done, int total, double) {
        EXPECT_EQ(total, 4);
        EXPECT_EQ(done, 1);
        EXPECT_TRUE(cancelled.Cancel());
    });
    EXPECT_EQ(cancelled.Execute(), SessionState::Cancelled);
    EXPECT_FALSE(std::filesystem::exists(config.output_path));
    auto scan = config;
    scan.frame_timing->bands = 2;
    scan.frame_timing->readout_frames = .75;
    RenderSession partial;
    ASSERT_TRUE(partial.Configure(scan));
    partial.SetProgressCallback([&](float, int done, int, double) {
        if (done == 2) {
            EXPECT_TRUE(partial.Cancel());
        }
    });
    EXPECT_EQ(partial.Execute(), SessionState::Cancelled);
    EXPECT_TRUE(partial.GetDisplayBuffer().SnapshotFloatData().empty());
    EXPECT_FALSE(std::filesystem::exists(scan.output_path));
    config.color_mode = SessionConfig::ColorMode::TemperatureMap;
    EXPECT_TRUE(SessionConfigIssue(config).has_value());
    config.color_mode = SessionConfig::ColorMode::TrueColor;
    config.frame_timing->camera_samples[1].camera_beta_forward = 1;
    RenderSession invalid;
    EXPECT_FALSE(invalid.Configure(config));
}

TEST(RenderSessionProbe, OrbitCacheSkyFrameMatchesFullEulerianProjection) {
    using namespace sirius::core;
    using sirius::backend::GeodesicTracer;
    EXPECT_EQ(sirius::render::OrbitCache::RequiredBytes(1, 1, 1), 40u);
    std::array<Vec4, 3> seeds{};
    for (int i = 0; i < 3; ++i) seeds[i](i + 1) = 1;
    for (double spin : {-0.999, 0.0, 0.9}) {
        KerrSchildFamily metric(KerrSchildParams::Kerr(1.0, spin));
        for (const auto& xyz : {std::array{2.5, -1.2, 0.0}, std::array{-3.1, 2.3, 4.0},
                                std::array{1e-8, -1e-9, 50.0}, std::array{27.0, 31.0, -48.0}}) {
            Vec4 position;
            for (int i = 0; i < 3; ++i) position(i + 1) = xyz[i];
            Metric4d g, inverse;
            Tensor<Dual<double>, 4, 4, 4> derivatives;
            metric.Evaluate(position, g, derivatives);
            ASSERT_TRUE(metric.InverseMetric(position, inverse));
            const auto observer = relativity::EulerianObserverFrame(g, inverse, seeds);
            ASSERT_TRUE(observer);
            for (const auto& direction :
                 {std::array{0.7, -0.4, 0.1}, std::array{0., 0., -1.}, std::array{-1., 0., 0.}}) {
                const auto k = relativity::PastDirectedCameraRay(*observer, direction);
                ASSERT_TRUE(k);
                const auto d = GeodesicTracer::ProjectTerminalSky(metric, position, *k);
                ASSERT_TRUE(d);
                for (int step = -16; step <= 16; ++step) {
                    const double angle = step * std::numbers::pi / 8;
                    const double c = std::cos(angle), s = std::sin(angle);
                    const auto rotate = [&](const Vec4& v) {
                        auto result = v;
                        result(1) = c * v(1) - s * v(2);
                        result(2) = s * v(1) + c * v(2);
                        return result;
                    };
                    const auto reference =
                        GeodesicTracer::ProjectTerminalSky(metric, rotate(position), rotate(*k));
                    ASSERT_TRUE(reference);
                    // The sky axes share the metric's axial symmetry.
                    const auto sky = relativity::SphericalSkyFrame::RotateVector(
                        {(*d)(1), (*d)(2), (*d)(3)}, 1, 0, c, s);
                    for (int i = 1; i <= 3; ++i)
                        EXPECT_NEAR((*reference)(i), sky[static_cast<std::size_t>(i - 1)], 2e-14)
                            << spin << " " << step;
                }
            }
        }
    }
}

TEST(RenderSessionProbe, OrbitCacheSphericalFrameMatchesRotatedEulerianRays) {
    using namespace sirius::core;
    using relativity::SphericalSkyFrame;
    using sirius::backend::GeodesicTracer;
    std::array<Vec4, 3> seeds{};
    for (int i = 0; i < 3; ++i) seeds[i](i + 1) = 1;
    for (const auto params :
         {KerrSchildParams::Schwarzschild(2), KerrSchildParams::ReissnerNordstrom(2, 1.7),
          KerrSchildParams::DeSitter(.0004), KerrSchildParams{2, 0, 0, .0004}}) {
        KerrSchildFamily metric(params);
        for (const auto& xyz : {std::array{5., 0., 0.}, std::array{0., 0., -6.},
                                std::array{3., 5., -4.}, std::array{1e-10, -2e-8, 80.}}) {
            Vec4 x;
            for (int i = 0; i < 3; ++i) x(i + 1) = xyz[i];
            Metric4d g, inverse;
            Tensor<Dual<double>, 4, 4, 4> dg;
            metric.Evaluate(x, g, dg);
            ASSERT_TRUE(metric.InverseMetric(x, inverse));
            const auto observer = relativity::EulerianObserverFrame(g, inverse, seeds);
            ASSERT_TRUE(observer);
            for (const auto& d : {std::array{1., 0., 0.}, std::array{0., 0., -1.},
                                  std::array{.2, -.5, .7}, std::array{-.9, .3, -.2}}) {
                const auto k = relativity::PastDirectedCameraRay(*observer, d);
                ASSERT_TRUE(k);
                const auto local = GeodesicTracer::ProjectTerminalSky(metric, x, *k);
                ASSERT_TRUE(local);
                for (double tilt : {-1.56, -.4, 0., 1.2, 1.56})
                    for (double phi : {-3.1, -.4, 0., .7, 2.4}) {
                        double c = std::cos(tilt), s = std::sin(tilt), u = std::cos(phi),
                               v = std::sin(phi);
                        auto rotate = [&](Vec4 t) {
                            const auto x1 = c * t(1) + s * t(3), y = t(2), z = c * t(3) - s * t(1);
                            t(1) = u * x1 - v * y;
                            t(2) = v * x1 + u * y;
                            t(3) = z;
                            return t;
                        };
                        const auto expected =
                            GeodesicTracer::ProjectTerminalSky(metric, rotate(x), rotate(*k));
                        ASSERT_TRUE(expected);
                        const auto actual = SphericalSkyFrame::RotateVector(
                            {(*local)(1), (*local)(2), (*local)(3)}, c, s, u, v);
                        for (int j = 1; j < 4; ++j)
                            EXPECT_NEAR((*expected)(j), actual[static_cast<std::size_t>(j - 1)],
                                        2e-14);
                    }
            }
        }
    }
}

TEST(RenderSessionProbe, OrbitCacheSphericalShutterMatchesIndependentThinLensAndFile) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-spherical");
    auto texture = std::make_shared<StarfieldTexture>();
    SessionConfig scene;
    scene.width = 5;
    scene.height = 4;
    scene.tile_size = 2;
    scene.samples_per_pixel = 2;
    scene.metric_id = sirius::core::MetricId::Schwarzschild;
    scene.black_hole_spin = 0;
    scene.enable_disk = false;
    scene.camera_beta_up = .07;
    scene.camera_beta_right = -.1;
    scene.lens_type = sirius::core::LensType::ThinLens;
    scene.observer_distance = 30;
    scene.observer_inclination = .4;
    scene.observer_azimuth = .31;
    auto second = scene;
    second.observer_inclination = 2.43;
    int index = 0;
    const auto render = [&](SessionConfig config) {
        config.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    const auto a = render(scene);
    const auto b = render(second);
    ASSERT_EQ(a.size(), 80u);
    ASSERT_EQ(b.size(), a.size());
    ASSERT_NE(a, b);
    auto shutter = scene;
    shutter.frame_timing = {1, 24, 180, {scene, second}};
    const auto bytes = OrbitCache::RequiredBytes(5, 4, 2);
    ASSERT_EQ(bytes, 1600u);
    auto cache = std::make_shared<OrbitCache>(bytes);
    shutter.orbit_cache = cache;
    const auto mean = render(shutter);
    ASSERT_EQ(mean.size(), a.size());
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 1u);
    for (std::size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(mean[i], .5 * (a[i] + b[i]), 1e-5) << i;
    const auto path = (directory.path() / "sphere.map").string();
    ASSERT_FALSE(cache->Save(path));
    second.orbit_cache = cache;
    const auto replay = render(second);
    ASSERT_EQ(replay.size(), b.size());
    for (std::size_t i = 0; i < b.size(); ++i) EXPECT_NEAR(replay[i], b[i], 1e-5) << i;
    auto loaded = std::make_shared<OrbitCache>(bytes);
    second.orbit_cache = loaded;
    ASSERT_FALSE(loaded->Load(second, path));
    EXPECT_EQ(render(second), replay);
    shutter.orbit_cache = loaded;
    EXPECT_EQ(render(shutter), mean);
    EXPECT_EQ(loaded->Builds(), 0u);
    EXPECT_EQ(loaded->Hits(), 3u);
    second.enable_disk = true;
    EXPECT_TRUE(loaded->Load(second, path));
    second.enable_disk = false;
    second.observer_distance += 1;
    EXPECT_TRUE(loaded->Load(second, path));
}

TEST(RenderSessionProbe, OrbitCacheRollReusesOnlySymmetricCameraGeometry) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-roll");
    auto texture = std::make_shared<StarfieldTexture>();
    SessionConfig scene;
    scene.width = 5;
    scene.height = 4;
    scene.samples_per_pixel = 1;
    scene.enable_disk = false;
    scene.black_hole_spin = 0;
    scene.observer_distance = 30;
    scene.observer_inclination = 1.2;
    scene.observer_azimuth = .31;
    scene.camera_beta_forward = .08;
    int index = 0;
    const auto render = [&](SessionConfig config) {
        config.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    for (const auto metric :
         {sirius::core::MetricId::Schwarzschild, sirius::core::MetricId::MorrisThorne}) {
        scene.metric_id = metric;
        if (metric == sirius::core::MetricId::MorrisThorne) {
            scene.black_hole_mass = 0;
            scene.throat_radius = 5;
            scene.wormhole_topology = WormholeTopology::TwoSheet;
        }
        auto turn = scene;
        turn.camera_roll_degrees = 103;
        const auto a = render(scene), b = render(turn);
        ASSERT_EQ(a.size(), 80u);
        ASSERT_EQ(b.size(), a.size());
        ASSERT_NE(a, b);
        auto shutter = turn;
        shutter.frame_timing = {1, 24, 180, {scene, turn}};
        shutter.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
        auto cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(5, 4, 1));
        shutter.orbit_cache = cache;
        const auto mean = render(shutter);
        ASSERT_EQ(mean.size(), a.size());
        for (std::size_t i = 0; i < mean.size(); ++i)
            EXPECT_NEAR(mean[i], (a[i] + 3. * b[i]) / 4, 1e-5) << i;
        EXPECT_EQ(cache->Builds(), 1u);
        EXPECT_EQ(cache->Hits(), 1u);
        const auto frame = nlohmann::json::parse(SequenceFrameJson(shutter));
        EXPECT_EQ(frame.at("orbit_reference_roll_degrees"), 0);
        EXPECT_EQ(frame.at("scene").at("camera_roll_degrees"), 103);
        EXPECT_EQ(frame.at("shutter").at("poses")[1].at("camera_roll_degrees"), 103);
        EXPECT_EQ(OrbitCache::ReferenceCamera(turn, false).camera_roll_degrees, 103);
        turn.camera_beta_up = .1;
        EXPECT_EQ(OrbitCache::ReferenceCamera(turn, true).camera_roll_degrees, 103);
        turn.camera_beta_up = 0;
        turn.lens_type = sirius::core::LensType::ThinLens;
        EXPECT_EQ(OrbitCache::ReferenceCamera(turn, true).camera_roll_degrees, 103);
    }
}

TEST(RenderSessionProbe, OrbitCacheSkyRotationsAreSheetLocalAndIntegrateBeforeDisplay) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-two-skies");
    auto texture = std::make_shared<StarfieldTexture>();
    SessionConfig scene;
    scene.metric_id = sirius::core::MetricId::MorrisThorne;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = scene.height = 5;
    scene.samples_per_pixel = 1;
    scene.observer_distance = 30;
    scene.throat_radius = 5;
    scene.camera_fov = 40;
    scene.observer_inclination = .82;
    scene.observer_azimuth = -.37;
    scene.wormhole_topology = WormholeTopology::TwoSheet;
    int index = 0;
    const auto render = [&](SessionConfig config) {
        config.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    auto far = scene, near = scene;
    far.opposite_sky = {81, -27, 16};
    near.sky = {-43, 29, 65};
    const auto baseline = render(scene), distant = render(far), local = render(near);
    ASSERT_EQ(baseline.size(), 100u);
    ASSERT_EQ(distant.size(), baseline.size());
    ASSERT_EQ(local.size(), baseline.size());
    bool centre_changed = false, corner_changed = false;
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(distant[i], baseline[i]);
        EXPECT_EQ(local[48 + i], baseline[48 + i]);
        centre_changed |= distant[48 + i] != baseline[48 + i];
        corner_changed |= local[i] != baseline[i];
    }
    EXPECT_TRUE(centre_changed && corner_changed);

    auto cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(5, 5, 1));
    for (const auto* variant : {&far, &near}) {
        auto shutter = scene;
        shutter.frame_timing = {1, 24, 180, {scene, *variant}};
        shutter.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
        const auto separate = render(shutter);
        shutter.orbit_cache = cache;
        const auto batched = render(shutter);
        ASSERT_EQ(separate.size(), baseline.size());
        ASSERT_EQ(batched.size(), separate.size());
        const auto& changed = variant == &far ? distant : local;
        for (std::size_t i = 0; i < baseline.size(); ++i) {
            EXPECT_EQ(separate[i], static_cast<float>((baseline[i] + 3. * changed[i]) / 4));
            EXPECT_NEAR(batched[i], separate[i], 1e-5);
        }
        const auto frame = nlohmann::json::parse(SequenceFrameJson(shutter));
        const auto& pose = frame.at("shutter").at("poses").at(1);
        EXPECT_TRUE(pose.contains(variant == &far ? "opposite_sky_yaw_pitch_roll_degrees"
                                                  : "sky_yaw_pitch_roll_degrees"));
    }
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 3u);

    auto fade = scene;
    fade.sky.gain = 2;
    fade.opposite_sky.gain = 0;
    const auto bright = render(fade);
    ASSERT_EQ(bright.size(), baseline.size());
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(bright[i], 2 * baseline[i]);
        EXPECT_EQ(bright[48 + i], 0);
    }
    auto gain_only = scene;
    gain_only.orbit_cache = cache;
    gain_only.frame_timing = {1, 24, 180, {scene, fade}};
    gain_only.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
    const auto integrated = render(gain_only);
    ASSERT_EQ(integrated.size(), baseline.size());
    for (std::size_t i = 0; i < baseline.size(); ++i)
        EXPECT_NEAR(integrated[i], (baseline[i] + 3. * bright[i]) / 4, 1e-5);
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 5u);  // Both shutter poses reuse the same map.
    const auto timing = nlohmann::json::parse(SequenceFrameJson(gain_only));
    const auto& last = timing.at("shutter").at("poses").at(1);
    EXPECT_EQ(last.at("sky_gain"), 2);
    EXPECT_EQ(last.at("opposite_sky_gain"), 0);
    EXPECT_FALSE(last.contains("sky_yaw_pitch_roll_degrees"));
    for (double invalid : {-1., 65505., std::numeric_limits<double>::quiet_NaN()}) {
        fade.sky.gain = invalid;
        EXPECT_TRUE(SessionConfigIssue(fade));
    }
    far.wormhole_topology = WormholeTopology::OneSheetCapture;
    EXPECT_TRUE(SessionConfigIssue(far));
    near.sky.roll = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(SessionConfigIssue(near));
}

TEST(RenderSessionProbe, OrbitCacheEllisMatchesBothSheetsAndRejectsChangedGeometry) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-ellis-map");
    auto texture = std::make_shared<StarfieldTexture>();
    SessionConfig scene;
    scene.metric_id = sirius::core::MetricId::MorrisThorne;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.write_output = false;
    scene.width = scene.height = 5;
    scene.samples_per_pixel = 1;
    scene.observer_distance = 30;
    scene.throat_radius = 5;
    scene.camera_fov = 40;
    scene.observer_inclination = .82;
    scene.observer_azimuth = -.37;
    int index = 0;
    const auto render = [&](SessionConfig config) {
        // Shutter integration precedes nonlinear display processing.
        config.write_output = true;
        config.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(config));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    const auto bytes = OrbitCache::RequiredBytes(5, 5, 1);
    const auto cache = std::make_shared<OrbitCache>(bytes);
    for (const auto topology : {WormholeTopology::OneSheetCapture, WormholeTopology::TwoSheet}) {
        const bool through = topology == WormholeTopology::TwoSheet;
        scene.wormhole_topology = topology;
        auto second = scene;
        second.observer_inclination = 2.27;
        second.observer_azimuth = 1.14;
        const auto a = render(scene);
        const auto b = render(second);
        ASSERT_EQ(a.size(), 100u);
        ASSERT_EQ(b.size(), a.size());
        EXPECT_NE(a, b);
        // The central ray meets the dark boundary or reaches the opposite sky.
        constexpr int centre = 12 * 4;
        EXPECT_EQ(a[centre] + a[centre + 1] + a[centre + 2] > 0, through);
        auto shutter = scene;
        shutter.frame_timing = {1, 24, 180, {scene, second}};
        shutter.orbit_cache = cache;
        const auto mean = render(shutter);
        ASSERT_EQ(mean.size(), a.size());
        for (std::size_t i = 0; i < mean.size(); ++i)
            EXPECT_NEAR(mean[i], .5 * (a[i] + b[i]), 1e-5) << i;
        EXPECT_EQ(cache->Builds(), through ? 2u : 1u);
        EXPECT_EQ(cache->Hits(), through ? 2u : 1u);
        const auto path = (directory.path() / (through ? "two.map" : "one.map")).string();
        ASSERT_FALSE(cache->Save(path));
        auto loaded = std::make_shared<OrbitCache>(bytes);
        second.orbit_cache = loaded;
        ASSERT_FALSE(loaded->Load(second, path));
        const auto replay = render(second);
        ASSERT_EQ(replay.size(), b.size());
        for (std::size_t i = 0; i < b.size(); ++i) EXPECT_NEAR(replay[i], b[i], 1e-5) << i;
        shutter.orbit_cache = loaded;
        EXPECT_EQ(render(shutter), mean);
        EXPECT_EQ(loaded->Builds(), 0u);
        EXPECT_EQ(loaded->Hits(), 3u);
        auto other = second;
        other.throat_radius = 4;
        EXPECT_TRUE(loaded->Load(other, path));
        second.wormhole_topology =
            through ? WormholeTopology::OneSheetCapture : WormholeTopology::TwoSheet;
        EXPECT_TRUE(loaded->Load(second, path));
    }
    scene.orbit_cache = cache;
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    EXPECT_FALSE(ValidateVulkanRenderConfig(scene));
#endif
    scene.backend = RenderBackend::Vulkan;
    EXPECT_TRUE(SessionConfigIssue(scene));
    scene.orbit_cache.reset();
    EXPECT_FALSE(SessionConfigIssue(scene));
}

TEST(RenderSessionProbe, OrbitCacheChargedAndCosmologicalMapsFollowThePhysicalScene) {
    using namespace sirius::render;
    using sirius::core::MetricId;
    const ScopedTemporaryDirectory directory("sirius-charged-sky");
    auto texture = std::make_shared<StarfieldTexture>();
    const auto bytes = OrbitCache::RequiredBytes(4, 2, 1);
    const auto render = [&](SessionConfig scene) {
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(scene));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    for (auto id : {MetricId::ReissnerNordstrom, MetricId::KerrNewman, MetricId::DeSitter,
                    MetricId::SchwarzschildDeSitter}) {
        SCOPED_TRACE(static_cast<int>(id));
        const bool charged = id == MetricId::ReissnerNordstrom || id == MetricId::KerrNewman;
        SessionConfig scene;
        scene.metric_id = id;
        scene.width = 4;
        scene.height = 2;
        scene.tile_size = 2;
        scene.samples_per_pixel = 1;
        scene.enable_disk = false;
        scene.write_output = false;
        scene.black_hole_mass = id == MetricId::DeSitter ? 0 : 2;
        scene.black_hole_spin = id == MetricId::KerrNewman ? .5 : 0;
        scene.black_hole_charge = charged ? .6 : 0;
        scene.cosmological_constant = charged ? 0 : .0005;
        scene.observer_distance = 30;
        scene.observer_inclination = .91;
        scene.camera_beta_right = -.05;
        const bool spherical = id != MetricId::KerrNewman;
        EXPECT_EQ(OrbitCache::Spherical(scene), spherical);
        auto cache = std::make_shared<OrbitCache>(bytes);
        scene.orbit_cache = cache;
        const auto first = render(scene);
        ASSERT_EQ(first.size(), 32u);
        const auto file =
            (directory.path() / (std::to_string(static_cast<int>(id)) + ".map")).string();
        ASSERT_FALSE(cache->Save(file));

        scene.observer_azimuth = 1.3;
        if (spherical) scene.observer_inclination = 2.21;
        const auto replay = render(scene);
        EXPECT_NE(first, replay);
        EXPECT_EQ(cache->Hits(), 1u);
        scene.orbit_cache.reset();
        const auto fresh = render(scene);
        ASSERT_EQ(fresh.size(), first.size());
        ASSERT_EQ(replay.size(), fresh.size());
        for (std::size_t i = 0; i < fresh.size(); ++i) EXPECT_NEAR(replay[i], fresh[i], 1e-5) << i;

        scene.orbit_cache = std::make_shared<OrbitCache>(bytes);
        ASSERT_FALSE(scene.orbit_cache->Load(scene, file));
        EXPECT_EQ(render(scene), replay);
        EXPECT_EQ(scene.orbit_cache->Builds(), 0u);
        if (!spherical) {
            auto tilted = scene;
            tilted.observer_inclination += .1;
            EXPECT_TRUE(scene.orbit_cache->Load(tilted, file));
            tilted.black_hole_spin = 0;
            EXPECT_TRUE(OrbitCache::Spherical(tilted));
        }
        if (charged)
            scene.black_hole_charge = .4;
        else
            scene.cosmological_constant = .0004;
        ASSERT_FALSE(SessionConfigIssue(scene));
        EXPECT_TRUE(scene.orbit_cache->Load(scene, file));
        // An explicit import stays bound to the requested file, whereas a
        // sequence-local cache can rebuild for the changed physical scene.
        RenderSession stale(texture);
        ASSERT_TRUE(stale.Configure(scene));
        EXPECT_EQ(stale.Execute(), SessionState::Failed);
        EXPECT_NE(stale.GetErrorMessage().find("orbit map no longer matches"), std::string::npos);
        EXPECT_EQ(scene.orbit_cache->Builds(), 0u);
        scene.orbit_cache = cache;
        EXPECT_EQ(render(scene).size(), first.size());
        EXPECT_EQ(cache->Builds(), 2u);
    }
}

TEST(RenderSessionProbe, OrbitCacheMatchesIndependentRotatedKerrCameraAndShutter) {
    using sirius::render::OrbitCache;
    const ScopedTemporaryDirectory directory("sirius-orbit");
    auto texture = std::make_shared<sirius::render::StarfieldTexture>();
    auto cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(5, 4, 3));
    SessionConfig config;
    config.width = 5;
    config.height = 4;
    config.samples_per_pixel = 3;
    config.thread_count = 4;
    config.tile_size = 2;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.9;
    config.observer_distance = 30;
    config.observer_inclination = 1.38;
    config.camera_beta_up = 0.04;
    config.camera_beta_right = -0.1;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.orbit_cache = cache;
    const auto render = [&](SessionConfig scene, const char* file) {
        scene.output_path = (directory.path() / file).string();
        RenderSession session(texture);
        if (auto configured = session.Configure(scene); !configured) {
            ADD_FAILURE() << configured.error().Description();
            return std::vector<float>{};
        }
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    const auto centre = render(config, "reference.exr");
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 0u);
    config.observer_azimuth = -0.7;
    const auto rotated = render(config, "rotated.exr");
    EXPECT_NE(centre, rotated);
    EXPECT_EQ(cache->Hits(), 1u);
    auto direct = config;
    direct.orbit_cache.reset();
    const auto independent = render(direct, "independent.exr");
    ASSERT_EQ(independent.size(), 80u);
    ASSERT_EQ(rotated.size(), independent.size());
    for (std::size_t i = 0; i < rotated.size(); ++i)
        EXPECT_NEAR(rotated[i], independent[i], 1e-5 * std::max(1.0f, independent[i])) << i;

    auto other = config;
    other.observer_azimuth = 0;
    config.frame_timing = {1, 24, 180, {config, other}};
    const auto mean = render(config, "mean.exr");
    ASSERT_EQ(mean.size(), centre.size());
    for (std::size_t i = 0; i < mean.size(); ++i)
        EXPECT_EQ(mean[i], static_cast<float>((static_cast<double>(rotated[i]) + centre[i]) / 2));
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 3u);
    config.frame_timing.reset();
    config.observer_inclination += 0.05;
    EXPECT_NE(render(config, "changed.exr"), rotated);
    EXPECT_EQ(cache->Builds(), 2u);
    EXPECT_EQ(cache->Hits(), 3u);
}

static void CheckOrbitShutterMeans(int spp) {
    using namespace sirius::render;
    auto config = DiskCompositionConfig(.7);
    config.width = 5;
    config.height = 4;
    config.samples_per_pixel = spp;
    config.tile_size = 2;
    config.enable_parallel_rendering = true;
    config.thread_count = 3;
    config.disk_spots = {{11, 5, 1.3, 1.8, 1.6, 2}};
    SetShearingSpot(config);
    auto texture = std::make_shared<StarfieldTexture>();
    const auto fresh = [&] {
        return std::make_shared<OrbitCache>(
            OrbitCache::RequiredBytes(config.width, config.height, config.samples_per_pixel));
    };
    const ScopedTemporaryDirectory directory("sirius-orbit-shutter");
    int sequence = 0;
    const auto render = [&](SessionConfig scene) {
        scene.write_output = true;
        scene.output_path = (directory.path() / (std::to_string(sequence++) + ".exr")).string();
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(scene));
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    auto left = config;
    left.orbit_cache = fresh();
    left.observer_time_m = 8;
    left.observer_azimuth = -.22;
    auto right = left;
    right.observer_time_m = 70;
    right.observer_azimuth = .7;
    const auto first = render(left);
    const auto second = render(right);
    ASSERT_NE(first, second);
    ASSERT_EQ(first.size(), 80u);
    ASSERT_EQ(first.size(), second.size());
    auto expected = first;
    for (std::size_t i = 0; i < first.size(); ++i)
        expected[i] = static_cast<float>((2. * first[i] + 3. * second[i] + first[i]) / 6.);
    config.orbit_cache = fresh();
    config.frame_timing = {1, 24, 180, {left, left, right, right, right, left}};
    EXPECT_EQ(render(config), expected);
    EXPECT_EQ(config.orbit_cache->Builds(), 1u);
    EXPECT_EQ(config.orbit_cache->Hits(), 2u);
    config.thread_count = 1;
    config.tile_size = 4;
    EXPECT_EQ(render(config), expected);
    EXPECT_EQ(config.orbit_cache->Hits(), 5u);
    auto weighted = config;
    weighted.orbit_cache = fresh();
    weighted.frame_timing->shutter_profile = {{.1, .5}, {.2, 1}, {.4, 2},
                                              {.5, 3},  {.6, 2}, {.9, .25}};
    auto shaped = first;
    for (std::size_t i = 0; i < first.size(); ++i)
        shaped[i] = static_cast<float>((1.5 * first[i] + 7. * second[i] + .25 * first[i]) / 8.75);
    ASSERT_NE(shaped, expected);
    EXPECT_EQ(render(weighted), shaped);
    EXPECT_EQ(render(weighted), shaped);
    EXPECT_EQ(weighted.orbit_cache->Builds(), 1u);
    EXPECT_EQ(weighted.orbit_cache->Hits(), 5u);
    config.frame_timing->camera_samples.assign(4096, right);
    EXPECT_EQ(render(config), second);
    EXPECT_EQ(config.orbit_cache->Hits(), 6u);

    // Changing the projection still requires a fresh integration.
    right.camera_fov += 6;
    const auto changed = render(right);
    for (std::size_t i = 0; i < first.size(); ++i)
        expected[i] = static_cast<float>((static_cast<double>(second[i]) + changed[i]) / 2.);
    config.frame_timing->camera_samples.resize(2);
    config.frame_timing->camera_samples.back() = right;
    EXPECT_EQ(render(config), expected);
    EXPECT_EQ(config.orbit_cache->Builds(), 2u);
    EXPECT_EQ(config.orbit_cache->Hits(), 7u);
}

TEST(RenderSessionProbe, OrbitCacheShutterMatchesOrderedSpatialMeansOnBuildAndReplay) {
    // Cover both inline scratch and a high-sample exposure.
    for (int spp : {3, 16}) {
        SCOPED_TRACE(spp);
        ASSERT_NO_FATAL_FAILURE(CheckOrbitShutterMeans(spp));
    }
}

TEST(RenderSessionProbe, OrbitCacheFileVerifiesAndReplaysLinearDiskAndSky) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-orbit-file");
    auto texture = std::make_shared<StarfieldTexture>();
    const auto bytes = OrbitCache::RequiredBytes(3, 3, 1);
    for (bool evolving : {false, true}) {
        auto config = DiskCompositionConfig(.7);
        if (evolving) config.disk_spots = {{11, 5, 1.3, 1.8, 1.6, 2}};
        const auto file = (directory.path() / (evolving ? "spot.map" : "static.map")).string();
        const auto render = [&] {
            RenderSession session(texture);
            EXPECT_TRUE(session.Configure(config));
            std::vector<float> pixels;
            session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> rgba) {
                pixels.assign(rgba.begin(), rgba.end());
            });
            EXPECT_EQ(session.Execute(), SessionState::Complete);
            return pixels;
        };
        config.orbit_cache = std::make_shared<OrbitCache>(bytes);
        EXPECT_TRUE(config.orbit_cache->Save(file));
        ASSERT_FALSE(render().empty());
        ASSERT_FALSE(config.orbit_cache->Save(file));
        EXPECT_TRUE(config.orbit_cache->Save(file));
        EXPECT_FALSE(std::filesystem::exists(file + ".partial"));
        config.observer_time_m = 100;
        config.observer_azimuth = .91;
        const auto expected = render();
        config.orbit_cache = std::make_shared<OrbitCache>(bytes - 1);
        EXPECT_TRUE(config.orbit_cache->Load(config, file));
        auto cache = std::make_shared<OrbitCache>(bytes);
        config.orbit_cache = cache;
        auto other = config;
        other.camera_beta_up += .01;
        EXPECT_TRUE(cache->Load(other, file));
        other = config;
        other.black_hole_spin = .6;
        EXPECT_TRUE(cache->Load(other, file));
        other = config;
        other.disk_outer_m = 36;
        EXPECT_TRUE(cache->Load(other, file));
        if (evolving) {
            other = config;
            other.disk_spots.clear();
            EXPECT_TRUE(cache->Load(other, file));
        }
        ASSERT_FALSE(cache->Load(config, file, true));
        EXPECT_TRUE(cache->Save(file + ".copy"));
        ASSERT_FALSE(cache->Load(config, file));
        EXPECT_EQ(render(), expected);
        EXPECT_EQ(cache->Builds(), 0u);
        EXPECT_EQ(cache->Hits(), 1u);
        auto mismatched = config;
        mismatched.observer_distance += 1;
        RenderSession incompatible(texture);
        ASSERT_TRUE(incompatible.Configure(mismatched));
        EXPECT_EQ(incompatible.Execute(), SessionState::Failed);
        EXPECT_EQ(cache->Builds(), 0u);
        EXPECT_EQ(render(), expected);

        const auto size = std::filesystem::file_size(file);
        std::ofstream(file, std::ios::binary | std::ios::app).put('x');
        EXPECT_TRUE(cache->Load(config, file));
        std::filesystem::resize_file(file, size);
        {
            std::fstream data(file, std::ios::in | std::ios::out | std::ios::binary);
            data.seekg(-1, std::ios::end);
            const int byte = data.get();
            data.seekp(-1, std::ios::end);
            data.put(static_cast<char>(byte ^ 1));
        }
        EXPECT_TRUE(cache->Load(config, file, true));
        EXPECT_TRUE(cache->Load(config, file));
        EXPECT_TRUE(cache->Save(file + ".failed"));
        std::filesystem::resize_file(file, size - 1);
        EXPECT_TRUE(cache->Load(config, file));
    }
}

TEST(RenderSessionProbe, OrbitCacheBoundsPlanMetadataAndPromotesRecentViews) {
    sirius::render::OrbitMapSet<int, int> views(1000);
    for (int key = 0; key < 32; ++key) {
        EXPECT_FALSE(views.Select(key, 1));
        views.Current() = key;
    }
    EXPECT_TRUE(views.Select(0, 1));
    EXPECT_FALSE(views.Select(32, 1));
    EXPECT_FALSE(views.Contains(1));
    EXPECT_TRUE(views.Select(0, 1));
    EXPECT_EQ(views.Current(), 0);
    EXPECT_EQ(views.PeakBytes(), 32u);
    EXPECT_FALSE(views.Select(33, 1000));
    EXPECT_EQ(views.PeakBytes(), 1000u);
    EXPECT_FALSE(views.Contains(0));
    views.DiscardCurrent();
    EXPECT_TRUE(views.Empty());
}

TEST(RenderSessionProbe, OrbitCacheRevisitsViewsAndEvictsByBytesInAccessOrder) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-orbit-residency");
    auto texture = std::make_shared<StarfieldTexture>();
    SessionConfig scene;
    scene.metric_id = sirius::core::MetricId::MorrisThorne;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = scene.height = 3;
    scene.tile_size = 1;
    scene.samples_per_pixel = 1;
    scene.enable_parallel_rendering = false;
    scene.write_output = false;
    const auto unit = OrbitCache::RequiredBytes(3, 3, 1);
    const auto cache = std::make_shared<OrbitCache>(3 * unit);
    scene.orbit_cache = cache;
    auto render = [&](float fov, int spp, bool cancel = false) {
        scene.camera_fov = fov;
        scene.samples_per_pixel = spp;
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(scene));
        if (cancel)
            session.SetProgressCallback([&](float, int, int, double) { (void)session.Cancel(); });
        EXPECT_EQ(session.Execute(), cancel ? SessionState::Cancelled : SessionState::Complete)
            << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    const auto a = render(40, 1);
    const auto b = render(45, 1);
    EXPECT_NE(a, b);
    EXPECT_EQ(render(40, 1), a);
    const auto c = render(40, 2);  // Evicts B, leaving A resident.
    EXPECT_NE(a, c);
    EXPECT_EQ(render(40, 1), a);
    EXPECT_EQ(cache->Builds(), 3u);
    EXPECT_EQ(cache->Hits(), 2u);
    EXPECT_EQ(render(45, 1), b);  // Evicts the two-sample map.
    EXPECT_EQ(cache->Builds(), 4u);
    render(50, 1, true);
    EXPECT_TRUE(cache->Save((directory.path() / "cancelled.map").string()));
    EXPECT_EQ(render(40, 1), a);
    EXPECT_EQ(cache->Hits(), 3u);
    render(50, 1);
    EXPECT_EQ(cache->Builds(), 5u);
    EXPECT_EQ(render(45, 1), b);
    const auto file = (directory.path() / "current.map").string();
    ASSERT_FALSE(cache->Save(file));
    ASSERT_FALSE(cache->Load(scene, file, true));
    EXPECT_EQ(render(40, 1), a);
    EXPECT_EQ(cache->Hits(), 5u);
    scene.camera_fov = 45;
    ASSERT_FALSE(cache->Load(scene, file));
    scene.camera_fov = 40;
    RenderSession mismatch(texture);
    ASSERT_TRUE(mismatch.Configure(scene));
    EXPECT_EQ(mismatch.Execute(), SessionState::Failed);
    EXPECT_EQ(render(45, 1), b);
    EXPECT_EQ(cache->Hits(), 6u);
    EXPECT_EQ(cache->Builds(), 5u);
}

TEST(RenderSessionProbe, OrbitCacheThermalShutterMatchesIndependentLinearExposures) {
    using namespace sirius::render;
    auto texture = std::make_shared<StarfieldTexture>();
    const ScopedTemporaryDirectory directory("sirius-thermal-shutter");
    int index = 0;
    const auto render = [&](SessionConfig scene) {
        scene.write_output = true;
        scene.output_path = (directory.path() / (std::to_string(index++) + ".exr")).string();
        RenderSession session(texture);
        if (auto result = session.Configure(scene); !result) {
            ADD_FAILURE() << result.error().Description();
            return std::vector<float>{};
        }
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return session.GetDisplayBuffer().SnapshotFloatData();
    };
    for (bool volume : {false, true}) {
        auto frame = DiskCompositionConfig(.7);
        frame.width = frame.height = 6;
        frame.tile_size = 8;
        frame.observer_azimuth = 0;
        frame.enable_volumetric_disk = volume;
        if (volume) frame.volumetric_samples = 8;
        auto cool = frame, hot = frame;
        cool.disk_temperature_scale = 3500;
        hot.disk_temperature_scale = 9000;
        if (volume) {
            hot.volumetric_tau_midplane = 1.5f;
            hot.volumetric_h_over_r = .2f;
            hot.volumetric_h_power = -.5f;
        }
        const auto a = render(cool);
        const auto b = render(hot);
        ASSERT_EQ(a.size(), 6u * 6 * 4);
        ASSERT_EQ(a.size(), b.size());
        ASSERT_NE(a, b);
        auto expected = a;
        for (std::size_t i = 0; i < a.size(); ++i)
            expected[i] = static_cast<float>((a[i] + 3. * b[i]) / 4.);
        frame.frame_timing = {1, 24, 180, {cool, hot}};
        frame.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
        const auto metadata = nlohmann::json::parse(SequenceFrameJson(frame));
        const auto& poses = metadata.at("shutter").at("poses");
        EXPECT_EQ(poses[0]["disk_temperature_kelvin"], 3500);
        EXPECT_EQ(poses[1]["disk_temperature_kelvin"], 9000);
        if (volume) {
            EXPECT_EQ(poses[1]["atmosphere"]["tau_midplane"], 1.5);
        }
        EXPECT_EQ(render(frame), expected);
        frame.cache_disk_events = !volume;
        frame.orbit_cache =
            std::make_shared<OrbitCache>(2 * OrbitCache::RequiredBytes(6, 6, 1, volume));
        EXPECT_EQ(render(frame), expected);
        EXPECT_EQ(render(frame), expected);
        EXPECT_EQ(frame.orbit_cache->Builds(), volume ? 2u : 1u);
        EXPECT_EQ(frame.orbit_cache->Hits(), volume ? 2u : 3u);
        auto streamed = frame;
        streamed.stream_orbit = true;
        EXPECT_TRUE(SessionConfigIssue(streamed));
        streamed.orbit_cache.reset();
        if (!volume) {
            EXPECT_EQ(render(streamed), expected);
        }
        // A changed atmosphere or camera geometry requires separate rays.
        if (!volume) streamed.frame_timing->camera_samples[1].observer_distance += 1;
        RenderSession rejected(texture);
        EXPECT_FALSE(rejected.Configure(streamed));
        streamed.backend = RenderBackend::Vulkan;
        EXPECT_TRUE(SessionConfigIssue(streamed));
        auto invalid = frame;
        invalid.frame_timing->camera_samples[1].disk_temperature_scale = 99;
        EXPECT_TRUE(SessionConfigIssue(invalid));
    }
}

TEST(RenderSessionProbe, OrbitCacheVolumePreservesForegroundAndRejectsChangedAtmosphere) {
    using namespace sirius::render;
    const ScopedTemporaryDirectory directory("sirius-volume-map");
    auto texture = std::make_shared<StarfieldTexture>();
    auto config = DiskCompositionConfig(.8);
    config.enable_volumetric_disk = true;
    config.volumetric_samples = 16;
    config.volumetric_tau_midplane = 1.25f;
    config.width = 8;
    config.height = 6;
    config.camera_fov = 57;
    config.observer_distance = 35;
    config.tile_size = 8;
    config.samples_per_pixel = 2;
    const auto render = [&](const SessionConfig& scene) {
        RenderSession session(texture);
        EXPECT_TRUE(session.Configure(scene));
        std::vector<float> data;
        session.SetCompletedTileCallback([&](int, int, int, int, std::span<const float> rgba) {
            data.assign(rgba.begin(), rgba.end());
        });
        EXPECT_EQ(session.Execute(), SessionState::Complete) << session.GetErrorMessage();
        return data;
    };
    const auto budget = OrbitCache::RequiredBytes(8, 6, 2, true);
    ASSERT_EQ(budget, 8u * 6 * 2 * 56);
    EXPECT_EQ(OrbitCache::RequiredBytes(3840, 2160, 4, true), 1857945600u);
    config.orbit_cache = std::make_shared<OrbitCache>(budget - 1);
    EXPECT_TRUE(SessionConfigIssue(config));
    config.orbit_cache = std::make_shared<OrbitCache>(budget);
    ASSERT_FALSE(SessionConfigIssue(config));
    auto unsupported = config;
    unsupported.enable_turbulence = true;
    EXPECT_TRUE(SessionConfigIssue(unsupported));
    unsupported = config;
    unsupported.backend = RenderBackend::Vulkan;
    EXPECT_TRUE(SessionConfigIssue(unsupported));
    const auto first = render(config);
    ASSERT_EQ(first.size(), 8u * 6 * 4);
    const auto file = (directory.path() / "volume.map").string();
    ASSERT_FALSE(config.orbit_cache->Save(file));
    EXPECT_EQ(std::filesystem::file_size(file), OrbitCache::FileIdentity(config, {}).second);
    config.observer_azimuth = 1.43;
    config.sky.gain = .15;
    const auto replay = render(config);
    ASSERT_NE(replay, first);
    EXPECT_EQ(config.orbit_cache->Builds(), 1u);
    EXPECT_EQ(config.orbit_cache->Hits(), 1u);
    auto direct = config;
    direct.orbit_cache.reset();
    const auto reference = render(direct);
    ASSERT_EQ(replay.size(), reference.size());
    for (std::size_t i = 0; i < replay.size(); ++i) EXPECT_NEAR(replay[i], reference[i], 2e-5) << i;
    config.orbit_cache = std::make_shared<OrbitCache>(budget);
    ASSERT_FALSE(config.orbit_cache->Load(config, file, true));
    ASSERT_FALSE(config.orbit_cache->Load(config, file));
    EXPECT_EQ(render(config), replay);
    auto rotated = config;
    rotated.observer_azimuth += .4;
    auto scan = config;
    scan.frame_timing = {1, 24, 180, {config, rotated, rotated, config}};
    scan.frame_timing->bands = 2;
    scan.frame_timing->readout_frames = .5;
    scan.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
    const auto exposure = render(scan);
    scan.orbit_cache.reset();
    scan.stream_orbit = true;
    EXPECT_EQ(render(scan), exposure);
    // A v1 file still has two padded 40-byte records per spatial sample.
    // Re-exporting the resident 56-byte representation must reproduce every bit.
    const auto copy = file + ".copy";
    ASSERT_FALSE(config.orbit_cache->Save(copy));
    const auto contents = [](const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(in), {});
    };
    const auto original = contents(file);
    ASSERT_EQ(original.size(), original.find('\n') + 1 + 8u * 6 * 2 * 80 + 32);
    EXPECT_EQ(original, contents(copy));
    // The LRU charges resident bytes even when a thin map and an
    // atmosphere share one cache. One byte less must evict the first.
    const auto combined = budget + OrbitCache::RequiredBytes(8, 6, 2);
    for (auto limit : {combined, combined - 1}) {
        auto atmosphere = config;
        atmosphere.orbit_cache = std::make_shared<OrbitCache>(limit);
        auto thin = atmosphere;
        thin.enable_volumetric_disk = false;
        thin.volumetric_samples = SessionConfig{}.volumetric_samples;
        thin.volumetric_tau_midplane = SessionConfig{}.volumetric_tau_midplane;
        EXPECT_EQ(render(atmosphere), replay);
        EXPECT_NE(render(thin), replay);
        EXPECT_EQ(render(atmosphere), replay);
        EXPECT_EQ(atmosphere.orbit_cache->Builds(), limit == combined ? 2u : 3u);
        EXPECT_EQ(atmosphere.orbit_cache->Hits(), limit == combined ? 1u : 0u);
    }
    for (int change = 0; change < 4; ++change) {
        auto other = config;
        if (change == 0) other.volumetric_samples++;
        if (change == 1) other.volumetric_tau_midplane += .1f;
        if (change == 2) other.volumetric_h_power += .1f;
        if (change == 3) other.volumetric_h_over_r += .01f;
        EXPECT_TRUE(config.orbit_cache->Load(other, file, true));
    }
}

TEST(RenderSessionProbe, OrbitCacheRejectsUnsupportedScenesAndDiscardsCancelledMap) {
    using sirius::render::OrbitCache;
    SessionConfig config;
    config.width = config.height = 2;
    config.tile_size = config.samples_per_pixel = 1;
    config.enable_parallel_rendering = false;
    config.write_output = false;
    const auto bytes = OrbitCache::RequiredBytes(2, 2, 1);
    config.orbit_cache = std::make_shared<OrbitCache>(bytes - 1);
    EXPECT_TRUE(SessionConfigIssue(config));
    const auto cache = std::make_shared<OrbitCache>(bytes);
    config.orbit_cache = cache;
    config.point_starfield = true;
    EXPECT_TRUE(SessionConfigIssue(config));
    config.point_starfield = false;
    config.enable_volumetric_disk = true;
    EXPECT_TRUE(SessionConfigIssue(config));
    config.enable_volumetric_disk = false;
    auto texture = std::make_shared<sirius::render::StarfieldTexture>();
    RenderSession cancelled(texture);
    ASSERT_TRUE(cancelled.Configure(config));
    cancelled.SetProgressCallback([&](float, int, int, double) { (void)cancelled.Cancel(); });
    ASSERT_EQ(cancelled.Execute(), SessionState::Cancelled);
    EXPECT_EQ(cache->Builds(), 0u);
    RenderSession next(texture);
    ASSERT_TRUE(next.Configure(config));
    ASSERT_EQ(next.Execute(), SessionState::Complete);
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 0u);
    config.observer_azimuth = 1.1;
    RenderSession rotated(texture);
    ASSERT_TRUE(rotated.Configure(config));
    ASSERT_EQ(rotated.Execute(), SessionState::Complete);
    EXPECT_EQ(cache->Hits(), 1u);
    auto direct = config;
    direct.orbit_cache.reset();
    RenderSession independent(texture);
    ASSERT_TRUE(independent.Configure(direct));
    ASSERT_EQ(independent.Execute(), SessionState::Complete);
    const auto cached = rotated.GetDisplayBuffer().SnapshotFloatData();
    const auto reference = independent.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(reference.size(), 16u);
    ASSERT_EQ(cached.size(), reference.size());
    for (std::size_t i = 0; i < cached.size(); ++i)
        EXPECT_NEAR(cached[i], reference[i], 1e-5 * std::max(1.0f, reference[i])) << i;

    config.disk_temperature_scale *= 0.9f;
    RenderSession colour(texture);
    ASSERT_TRUE(colour.Configure(config));
    ASSERT_EQ(colour.Execute(), SessionState::Complete);
    EXPECT_EQ(cache->Builds(), 2u);
    EXPECT_EQ(cache->Hits(), 1u);
}

TEST(RenderSessionProbe, SharedCpuRowsPublishWholeClippedTilesOnce) {
    const ScopedTemporaryDirectory directory("sirius-shared-rows");
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = config.black_hole_spin = 0;
    config.enable_disk = false;
    config.width = 17;
    config.height = 11;
    config.tile_size = 8;
    config.samples_per_pixel = 3;
    config.camera_beta_up = 0.15;
    config.enable_parallel_rendering = false;
    config.output_path = (directory.path() / "serial.exr").string();
    RenderSession serial;
    ASSERT_TRUE(serial.Configure(config));
    ASSERT_EQ(serial.Execute(), SessionState::Complete);
    const auto reference = serial.GetDisplayBuffer().SnapshotFloatData();

    config.enable_parallel_rendering = true;
    config.thread_count = 8;
    config.output_path = (directory.path() / "parallel.exr").string();
    RenderSession parallel;
    ASSERT_TRUE(parallel.Configure(config));
    std::array<std::atomic<int>, 6> deliveries{};
    parallel.SetCompletedTileCallback(
        [&](int x, int y, int width, int height, std::span<const float> rgba) {
            ASSERT_GE(x, 0);
            ASSERT_GE(y, 0);
            ASSERT_LT(x, config.width);
            ASSERT_LT(y, config.height);
            ASSERT_EQ(x % 8, 0);
            ASSERT_EQ(y % 8, 0);
            ASSERT_EQ(width, std::min(8, config.width - x));
            ASSERT_EQ(height, std::min(8, config.height - y));
            ASSERT_EQ(rgba.size(), static_cast<std::size_t>(width * height * 4));
            ++deliveries[(y / 8) * 3 + x / 8];
            for (int row = 0; row < height; ++row)
                for (int i = 0; i < width * 4; ++i)
                    EXPECT_EQ(rgba[row * width * 4 + i],
                              reference[((y + row) * config.width + x) * 4 + i]);
        });
    ASSERT_EQ(parallel.Execute(), SessionState::Complete) << parallel.GetErrorMessage();
    EXPECT_EQ(parallel.GetDisplayBuffer().SnapshotFloatData(), reference);
    EXPECT_EQ(parallel.GetTileScheduler().GetCompletedCount(), 6);
    for (auto& count : deliveries) EXPECT_EQ(count.load(), 1);

    // The centre pixel reproduces the minimum-step failure even when another
    // worker has already finished a different row of this same tile.
    // A charged rotating hole uses the Cartesian tracer even when the
    // separated Kerr solver could resolve the same boosted camera.
    auto bad = ProbeConfig((directory.path() / "failed.exr").string());
    bad.metric_id = sirius::core::MetricId::KerrNewman;
    bad.black_hole_charge = 0.1;
    bad.width = 1;
    bad.height = 3;
    bad.tile_size = 4;
    bad.thread_count = 2;
    bad.enable_parallel_rendering = true;
    bad.enable_disk = false;
    bad.observer_distance = 30.0;
    bad.observer_inclination = 80.0 * std::numbers::pi / 180.0;
    bad.camera_beta_forward = -0.9999999999;
    RenderSession failure;
    ASSERT_TRUE(failure.Configure(bad));
    std::atomic<int> published{0};
    failure.SetCompletedTileCallback(
        [&](int, int, int, int, std::span<const float>) { ++published; });
    EXPECT_EQ(failure.Execute(), SessionState::Failed);
    EXPECT_EQ(published.load(), 0);
    EXPECT_EQ(failure.GetTileScheduler().GetCompletedCount(), 0);
    EXPECT_FALSE(std::filesystem::exists(bad.output_path));
    EXPECT_EQ(failure.GetDisplayBuffer().SnapshotFloatData(), std::vector<float>(12, 0.0f));
}
