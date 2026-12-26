#include "support/test_resource.h"

// Vulkan render-path gates (specification programmes 3 and 4). Three concerns:
//   1. a Kerr render through the RenderSession Vulkan path yields finite,
//      non-constant radiance with a bounded horizon shadow (64x64 and 160x120,
//      exercising >1 governed tile), while a budget below the mandatory scene
//      residency declines instead of changing the scene;
//   2. the same kernel dispatched directly agrees with the CPU reference tracer
//      on the same scene geometry within statistical bounds (the two integrators
//      differ by design, docs/ARCHITECTURE.md section 3, so the gate is on
//      radiance statistics, not bitwise equality);
//   3. everything skips cleanly where no Vulkan device or no compiled kernel is
//      present.
//
// All comparisons are on LINEAR radiance (the kernel and the CPU tracer both
// return linear radiance; tonemapping is host-side and out of scope here). The
// parity scene disables the disk and the starfield so the comparison isolates
// the integrator + camera geometry against the shared analytic gradient
// background. Disk physics is independently governed by the non-render P4
// kernel-parity probes, so this scene does not duplicate that programme.

#include <gtest/gtest.h>

#include "kerr_shadow_oracle.h"
#include "support/moving_kerr_detector_scene.h"
#include "support/scoped_environment.h"
#include "support/scoped_temporary_directory.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/cpu/geodesic_tracer.h"
#include "sirius/backend/device.h"
#include "sirius/base/sha256.h"
#include "sirius/core/camera.h"
#include "sirius/core/disk/novikov_thorne_disk.h"
#include "sirius/core/metrics/kerr_schild_family.h"
#include "sirius/core/metrics/morris_thorne_family.h"
#include "sirius/render/session/display_buffer.h"
#include "sirius/render/session/render_session.h"
#include "sirius/render/vulkan_renderer.h"

#include "../support/trace_continuation_probe.h"
#endif

namespace {

#ifdef SIRIUS_HAS_VULKAN_BACKEND
using sirius::test::ScopedEnvironmentVariable;

using sirius::backend::BufferHandle;
using sirius::backend::BufferUsage;
using sirius::backend::ComputeDevice;
using sirius::backend::CreateVulkanDevice;
using sirius::backend::EnumerateVulkanDevices;
using sirius::backend::GeodesicTracer;
using sirius::backend::ResolveVulkanDeviceIndex;
using sirius::backend::TracerConfig;
using sirius::backend::TraceResult;
using sirius::core::CameraConfig;
using sirius::core::CameraRay;
using sirius::core::KerrSchildFamily;
using sirius::core::KerrSchildParams;
using sirius::core::PinholeCamera;
using sirius::render::test::BardeenShadowPoint;
using sirius::render::test::KerrShadowScreenPoint;
using sirius::render::test::MakeStationaryKerrObserver;
using sirius::render::test::ProjectBardeenAtFiniteObserver;

constexpr double kPi = std::numbers::pi;

// These are the renderer's zero-active software preparations. Film Camera is
// unused; DP sampling participates in preparation, reuse and recovery.
using RetainedKernelStage = sirius::backend::RetainedCompute::KernelStage;
constexpr std::array kSoftwarePreparationStages{
    static_cast<std::size_t>(RetainedKernelStage::kRayCamera),
    static_cast<std::size_t>(RetainedKernelStage::kInitialize),
    static_cast<std::size_t>(RetainedKernelStage::kTransport),
    static_cast<std::size_t>(RetainedKernelStage::kEndpoint),
    static_cast<std::size_t>(RetainedKernelStage::kDense),
    static_cast<std::size_t>(RetainedKernelStage::kDopriPhase)};

std::vector<std::uint32_t> LoadSpirv(const std::string& path) {
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    if (!file) return {};
    const auto size = static_cast<std::size_t>(file.tellg());
    std::vector<std::uint32_t> words(size / sizeof(std::uint32_t));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(words.data()), static_cast<std::streamsize>(size));
    return words;
}

// A scene shared by the kernel-integration gate: Kerr M=1, a=0.9 seen from 30M
// at 80 degrees, with disk and starfield disabled so the geometric comparison
// isolates camera and trajectory behavior.
struct Scene {
    int width = 96;
    int height = 96;
    float M = 1.0f;
    float spin = 0.9f;  // a/M
    double distance = 30.0;
    double inclination_deg = 80.0;
    float fov_deg = 50.0f;
};

// The analytic gradient background the kernel and the CPU reference both sample
// (matches trace.slang SampleBackgroundGradient): 0.5 + 0.5 * dir_hat.
void GradientBackground(double dx, double dy, double dz, float& r, float& g, float& b) {
    const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (len < 1e-10) {
        r = g = b = 0.001f;
        return;
    }
    r = static_cast<float>(0.5 + 0.5 * dx / len);
    g = static_cast<float>(0.5 + 0.5 * dy / len);
    b = static_cast<float>(0.5 + 0.5 * dz / len);
}

float Luminance(float r, float g, float b) { return 0.2126f * r + 0.7152f * g + 0.0722f * b; }

// Builds the trace params for `scene` as a full single tile, disk and starfield
// disabled, with the same camera frame the Vulkan renderer builds.
std::vector<float> BuildTraceParams(const Scene& scene) {
    const double theta = scene.inclination_deg * kPi / 180.0;
    const double st = std::sin(theta);
    const double ct = std::cos(theta);
    const double r = scene.distance;
    const double absolute_spin = scene.spin * scene.M;
    const double x = r * st;
    const double y = absolute_spin * st;
    const double cartesian_phi = std::atan2(y, x);
    const double sp = std::sin(cartesian_phi);
    const double cp = std::cos(cartesian_phi);

    std::vector<float> p(sirius::render::kTraceParameterCount, 0.0f);
    p[44] = 0.5f;
    p[45] = 0.5f;
    p[66] = 0.5f;
    p[67] = 0.5f;
    p[51] = 1.0f;
    p[0] = static_cast<float>(scene.width);
    p[1] = static_cast<float>(scene.height);
    p[2] = 0.0f;  // Kerr-Schild dispatch
    p[3] = scene.M;
    p[4] = scene.spin * scene.M;  // absolute a
    p[7] = static_cast<float>(x);
    p[8] = static_cast<float>(y);
    p[9] = static_cast<float>(r * ct);
    p[10] = static_cast<float>(-st * cp);
    p[11] = static_cast<float>(-st * sp);
    p[12] = static_cast<float>(-ct);
    p[13] = static_cast<float>(-sp);
    p[14] = static_cast<float>(cp);
    p[15] = 0.0f;
    p[16] = static_cast<float>(ct * cp);
    p[17] = static_cast<float>(ct * sp);
    p[18] = static_cast<float>(-st);
    p[19] = static_cast<float>(scene.fov_deg * kPi / 180.0);
    p[20] = static_cast<float>(scene.width) / static_cast<float>(scene.height);
    p[21] = 3000.0f;  // max_steps
    p[22] = 0.08f;    // stepScale
    p[23] = 0.02f;    // min_step
    p[24] = 2.0f;     // max_step
    p[25] = 200.0f;   // escape_radius
    p[26] = 1.0f;     // exact Kerr-Schild horizon capture surface
    p[27] = 0.0f;     // disk disabled
    p[31] = 0.0f;     // tileOriginX
    p[32] = 0.0f;     // tileOriginY
    p[33] = static_cast<float>(scene.width);
    p[34] = static_cast<float>(scene.height);
    p[35] = 0.0f;  // starfield disabled -> gradient background
    p[36] = 1.0f;
    p[37] = 1.0f;
    return p;
}

// Opens the first Vulkan device and the trace kernel, or leaves `ready` false so
// the caller GTEST_SKIPs.
struct KernelFixture {
    std::unique_ptr<ComputeDevice> device;
    sirius::backend::KernelHandle kernel;
    bool ready = false;
};

KernelFixture OpenKernel() {
    KernelFixture f;
#ifdef SIRIUS_TEST_HAS_KERNELS
    const auto devices = EnumerateVulkanDevices();
    if (!devices.has_value() || devices->empty()) return f;
    const auto selected = ResolveVulkanDeviceIndex(*devices);
    if (!selected.has_value()) return f;
    auto device = CreateVulkanDevice(*selected);
    if (!device.has_value()) return f;
    const auto spirv = LoadSpirv(sirius::test::ResourcePath("kernels/trace.spv"));
    if (spirv.empty()) return f;
    auto kernel = (*device)->LoadKernel(spirv);
    if (!kernel.has_value()) return f;
    f.device = std::move(*device);
    f.kernel = *kernel;
    f.ready = true;
#endif
    return f;
}

using VulkanScreenPoint = KerrShadowScreenPoint;

// --- Session Vulkan path smoke ----------------------------------------------

// Renders a Kerr scene through the RenderSession Vulkan path to an EXR (which
// leaves the display buffer's linear radiance untouched), returning the linear
// RGBA buffer, or an empty vector when the session declines.
std::vector<float> RenderSessionVulkan(
    int width, int height, const std::string& out_path,
    const std::function<void(sirius::render::SessionConfig&)>& configure = {}) {
    const auto devices = EnumerateVulkanDevices();
    if (!devices.has_value() || devices->empty()) return {};

    sirius::render::SessionConfig config;
    config.width = width;
    config.height = height;
    config.samples_per_pixel = 1;
    config.tile_size = 64;
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_mass = 1.0;
    config.black_hole_spin = 0.9;
    config.observer_distance = 30.0;
    config.observer_inclination = 80.0 * kPi / 180.0;
    config.camera_fov = 50.0f;
    config.output_path = out_path;
    if (configure) configure(config);

    sirius::render::RenderSession session;
    const auto configured = session.Configure(config);
    if (!configured) {
        ADD_FAILURE() << configured.error().Description();
        return {};
    }
    const sirius::render::SessionState state = session.Execute();
    if (state != sirius::render::SessionState::Complete) return {};

    sirius::render::DisplayBuffer& display = session.GetDisplayBuffer();
    return display.SnapshotFloatData();
}

void ExpectFiniteNonConstantWithShadow(const std::vector<float>& rgba, int width, int height,
                                       const char* tag) {
    ASSERT_EQ(rgba.size(), static_cast<std::size_t>(width) * height * 4) << tag;
    float min_lum = std::numeric_limits<float>::max();
    float max_lum = 0.0f;
    std::size_t shadow = 0;
    for (int p = 0; p < width * height; ++p) {
        const float r = rgba[p * 4 + 0];
        const float g = rgba[p * 4 + 1];
        const float b = rgba[p * 4 + 2];
        ASSERT_TRUE(std::isfinite(r) && std::isfinite(g) && std::isfinite(b))
            << tag << " non-finite radiance";
        const float lum = Luminance(r, g, b);
        min_lum = std::min(min_lum, lum);
        max_lum = std::max(max_lum, lum);
        if (r < 1e-4f && g < 1e-4f && b < 1e-4f) ++shadow;
    }
    const double fraction = static_cast<double>(shadow) / (width * height);
    std::cout << "[ " << tag << " ] shadow fraction=" << fraction << " luminance range=[" << min_lum
              << ", " << max_lum << "]\n";
    EXPECT_GT(max_lum - min_lum, 1e-3f) << tag << " radiance field is constant";
    EXPECT_GE(fraction, 0.005) << tag << " shadow fraction too small";
    EXPECT_LE(fraction, 0.60) << tag << " shadow fraction too large";
}

void ExpectFiniteResolvedPointField(const std::vector<float>& rgba, int width, int height,
                                    const char* tag) {
    ASSERT_EQ(rgba.size(), static_cast<std::size_t>(width) * height * 4) << tag;
    float minimum_luminance = std::numeric_limits<float>::max();
    float maximum_luminance = 0.0f;
    std::size_t lit_pixels = 0;
    for (int pixel = 0; pixel < width * height; ++pixel) {
        const float r = rgba[pixel * 4 + 0];
        const float g = rgba[pixel * 4 + 1];
        const float b = rgba[pixel * 4 + 2];
        ASSERT_TRUE(std::isfinite(r) && std::isfinite(g) && std::isfinite(b))
            << tag << " non-finite radiance";
        const float luminance = Luminance(r, g, b);
        minimum_luminance = std::min(minimum_luminance, luminance);
        maximum_luminance = std::max(maximum_luminance, luminance);
        if (luminance > 1.0e-4f) ++lit_pixels;
    }
    const double lit_fraction = static_cast<double>(lit_pixels) / (width * height);
    std::cout << "[ " << tag << " ] lit fraction=" << lit_fraction << " luminance range=["
              << minimum_luminance << ", " << maximum_luminance << "]\n";
    EXPECT_GT(maximum_luminance - minimum_luminance, 1.0e-2f)
        << tag << " point radiance does not survive display quantisation";
    EXPECT_GE(lit_fraction, 0.02) << tag << " has too few resolved point-source pixels";
    EXPECT_LE(lit_fraction, 0.50) << tag << " collapsed into a diffuse background";
}

TEST(VulkanRenderSession, CapabilityBoundaryAcceptsRepresentedSceneSemantics) {
    sirius::render::SessionConfig config;
    config.samples_per_pixel = 7;
    config.temperature_model = sirius::render::DiskTemperatureModel::ShakuraSunyaev;
    config.doppler_beaming = false;
    config.camera_beta_forward = 0.1;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.enable_volumetric_disk = true;
    config.enable_turbulence = true;
    config.volumetric_samples = 64;
    EXPECT_TRUE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.color_mode = sirius::core::color_modes::Mode::Bolometric;
    EXPECT_TRUE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
}

TEST(VulkanRenderSession, CapabilityBoundaryRejectsUnrepresentedSceneSemantics) {
    sirius::render::SessionConfig config;
    config.enable_volumetric_disk = true;
    config.volumetric_samples = 129;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());

    config.volumetric_samples = 64;
    config.point_starfield = true;
    EXPECT_TRUE(sirius::render::ValidateVulkanRenderConfig(config).has_value());

    config.temperature_model = static_cast<sirius::render::DiskTemperatureModel>(255);
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.temperature_model = sirius::render::DiskTemperatureModel::NovikovThorne;
    config.lens_type = sirius::core::LensType::Fisheye;
    config.camera_fov = 360;
    EXPECT_TRUE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.camera_fov = 361;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.camera_fov = 60;
    config.lens_type = static_cast<sirius::core::LensType>(255);
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.lens_type = sirius::core::LensType::Pinhole;
    config.enable_polarisation = true;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.enable_polarisation = false;
    config.metric_id = sirius::core::MetricId::KerrNewman;
    config.enable_disk = true;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0.0;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.metric_id = sirius::core::MetricId::Schwarzschild;
    config.black_hole_mass = 1.0;
    config.black_hole_spin = 0.4;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.black_hole_spin = 0.0;
    config.enable_jets = true;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.enable_jets = false;
    config.enable_corona = true;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.enable_corona = false;
    config.enable_motion_blur = true;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
    config.enable_motion_blur = false;
    config.color_mode = sirius::core::color_modes::Mode::RedshiftMap;
    EXPECT_FALSE(sirius::render::ValidateVulkanRenderConfig(config).has_value());
}

TEST(VulkanRenderSession, ProceduralVolumetricTurbulenceReachesLiveKernel) {
    if (const auto devices = EnumerateVulkanDevices(); !devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    const auto baseline = RenderSessionVulkan(16, 10, root + "/sirius_vk_volume_baseline.exr",
                                              [](sirius::render::SessionConfig& config) {
                                                  config.enable_volumetric_disk = true;
                                                  config.volumetric_samples = 4;
                                              });
    const auto represented = RenderSessionVulkan(16, 10, root + "/sirius_vk_volume_turbulence.exr",
                                                 [](sirius::render::SessionConfig& config) {
                                                     config.enable_volumetric_disk = true;
                                                     config.enable_turbulence = true;
                                                     config.volumetric_samples = 4;
                                                 });
    ASSERT_FALSE(baseline.empty());
    ASSERT_EQ(represented.size(), baseline.size());
    double absoluteDifference = 0.0;
    for (std::size_t i = 0; i < represented.size(); ++i) {
        ASSERT_TRUE(std::isfinite(represented[i]));
        absoluteDifference += std::abs(static_cast<double>(represented[i] - baseline[i]));
    }
    EXPECT_GT(absoluteDifference, 1.0e-5)
        << "Vulkan procedural turbulence did not affect live volumetric transfer";
}

TEST(VulkanRenderSession, ThinAndVolumetricDopplerSuppressionAffectLiveEmission) {
    if (const auto devices = EnumerateVulkanDevices(); !devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    auto render = [&](const char* suffix, bool volumetric, bool doppler) {
        return RenderSessionVulkan(16, 10, root + "/sirius_vk_doppler_" + suffix + ".exr",
                                   [=](sirius::render::SessionConfig& config) {
                                       config.enable_volumetric_disk = volumetric;
                                       if (volumetric) config.volumetric_samples = 4;
                                       config.doppler_beaming = doppler;
                                   });
    };
    const auto thin_beamed = render("thin_on", false, true);
    const auto thin_gravity = render("thin_off", false, false);
    const auto volume_beamed = render("volume_on", true, true);
    const auto volume_gravity = render("volume_off", true, false);

    auto absolute_difference = [](const std::vector<float>& lhs, const std::vector<float>& rhs) {
        EXPECT_FALSE(lhs.empty());
        EXPECT_EQ(lhs.size(), rhs.size());
        double difference = 0.0;
        for (std::size_t i = 0; i < std::min(lhs.size(), rhs.size()); ++i) {
            EXPECT_TRUE(std::isfinite(lhs[i]));
            EXPECT_TRUE(std::isfinite(rhs[i]));
            difference += std::abs(static_cast<double>(lhs[i] - rhs[i]));
        }
        return difference;
    };

    EXPECT_GT(absolute_difference(thin_beamed, thin_gravity), 1.0e-5)
        << "the Doppler toggle did not reach live Vulkan thin-disk emission";
    EXPECT_GT(absolute_difference(volume_beamed, volume_gravity), 1.0e-5)
        << "the Doppler toggle did not reach live Vulkan volumetric emission";
}

TEST(VulkanRenderSession, NonSquareMultisamplingCameraAndLensReachLiveKernel) {
    if (const auto d = EnumerateVulkanDevices(); !d.has_value() || d->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    const auto baseline = RenderSessionVulkan(18, 12, root + "/sirius_vk_semantics_baseline.exr");
    const auto represented = RenderSessionVulkan(
        18, 12, root + "/sirius_vk_semantics_represented.exr",
        [](sirius::render::SessionConfig& config) {
            config.samples_per_pixel = 3;
            config.camera_beta_forward = 0.1;
            config.lens_type = sirius::core::LensType::ThinLens;
            config.camera_aperture = 2.8f;
            config.camera_focal_length = 50.0f;
            config.camera_focus_distance = 30.0f;
            config.temperature_model = sirius::render::DiskTemperatureModel::ShakuraSunyaev;
            config.doppler_beaming = false;
        });
    ASSERT_FALSE(baseline.empty());
    ASSERT_EQ(represented.size(), baseline.size());
    double absolute_difference = 0.0;
    for (std::size_t i = 0; i < represented.size(); ++i) {
        ASSERT_TRUE(std::isfinite(represented[i]));
        absolute_difference += std::abs(static_cast<double>(represented[i] - baseline[i]));
    }
    EXPECT_GT(absolute_difference, 1.0e-4)
        << "represented Vulkan sampling/camera/lens controls did not affect the live output";
}

TEST(VulkanRenderSession, IndexedPointCatalogueReachesLiveKernel) {
    if (const auto devices = EnumerateVulkanDevices(); !devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    const auto texture = RenderSessionVulkan(
        16, 10, root + "/sirius_vk_texture_stars.exr",
        [](sirius::render::SessionConfig& config) { config.enable_disk = false; });
    const auto points = RenderSessionVulkan(
        16, 10, root + "/sirius_vk_point_stars.exr", [](sirius::render::SessionConfig& config) {
            config.point_starfield = true;
            config.ray_bundles = true;
            config.enable_disk = false;
            config.point_starfield_config.star_count = 100000;
            config.point_starfield_config.brightness_scale = 100.0f;
        });
    ASSERT_FALSE(texture.empty());
    ASSERT_EQ(points.size(), texture.size());
    double point_energy = 0.0;
    double absolute_difference = 0.0;
    double minimum_luminance = std::numeric_limits<double>::infinity();
    double maximum_luminance = 0.0;
    for (std::size_t i = 0; i < points.size(); i += 4) {
        ASSERT_TRUE(std::isfinite(points[i]) && std::isfinite(points[i + 1]) &&
                    std::isfinite(points[i + 2]));
        point_energy += points[i] + points[i + 1] + points[i + 2];
        const double luminance = Luminance(points[i], points[i + 1], points[i + 2]);
        minimum_luminance = std::min(minimum_luminance, luminance);
        maximum_luminance = std::max(maximum_luminance, luminance);
        absolute_difference += std::abs(static_cast<double>(points[i] - texture[i])) +
                               std::abs(static_cast<double>(points[i + 1] - texture[i + 1])) +
                               std::abs(static_cast<double>(points[i + 2] - texture[i + 2]));
    }
    EXPECT_GT(point_energy, 1.0e-2) << "indexed point catalogue produced no visible radiance";
    EXPECT_GT(maximum_luminance - minimum_luminance, 1.0e-4)
        << "indexed point catalogue collapsed to a display-invisible constant field";
    EXPECT_GT(absolute_difference, 1.0e-3)
        << "point-catalogue request appears to have sampled the texture path";
}

TEST(VulkanRenderSession, CombinedParitySceneRetainsResolvedImageStructure) {
    if (const auto devices = EnumerateVulkanDevices(); !devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    // The star count keeps 100000 stars over 192x128 pixels in proportion.
    constexpr int kWidth = 16;
    constexpr int kHeight = 12;
    const auto represented =
        RenderSessionVulkan(kWidth, kHeight, root + "/sirius_vk_combined_p3_p5.exr",
                            [](sirius::render::SessionConfig& config) {
                                config.samples_per_pixel = 3;
                                config.camera_fov = 60.0f;
                                config.camera_beta_forward = 0.1;
                                config.camera_beta_up = 0.02;
                                config.camera_beta_right = -0.01;
                                config.lens_type = sirius::core::LensType::ThinLens;
                                config.camera_focal_length = 50.0f;
                                config.camera_aperture = 2.8f;
                                config.camera_focus_distance = 30.0f;
                                config.point_starfield = true;
                                config.ray_bundles = true;
                                config.enable_disk = false;
                                config.point_starfield_config.star_count = 781;
                            });
    ASSERT_FALSE(represented.empty());
    ExpectFiniteResolvedPointField(represented, kWidth, kHeight, "combined P3/P5 scene");
}

TEST(VulkanRenderSession, CpuVulkanPointCatalogueAgreeOnFlatScene) {
    if (const auto devices = EnumerateVulkanDevices(); !devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    auto configure_points = [](sirius::render::SessionConfig& config) {
        config.metric_id = sirius::core::MetricId::Minkowski;
        config.black_hole_mass = 0.0;
        config.black_hole_spin = 0.0;
        config.enable_disk = false;
        config.observer_distance = 20.0;
        config.observer_inclination = 1.1;
        config.camera_fov = 30.0f;
        config.point_starfield = true;
        config.ray_bundles = false;
        config.point_starfield_config.star_count = 100000;
        config.point_starfield_config.brightness_scale = 1.0f;
    };
    const auto gpu =
        RenderSessionVulkan(32, 20, root + "/sirius_vk_point_flat.exr", configure_points);
    const auto cpu = RenderSessionVulkan(32, 20, root + "/sirius_cpu_point_flat.exr",
                                         [&](sirius::render::SessionConfig& config) {
                                             configure_points(config);
                                             config.backend = sirius::render::RenderBackend::Cpu;
                                         });
    ASSERT_EQ(gpu.size(), cpu.size());
    ASSERT_FALSE(gpu.empty());
    double absolute_sum = 0.0;
    double signal_sum = 0.0;
    double maximum = 0.0;
    std::size_t channels = 0;
    for (std::size_t i = 0; i < gpu.size(); i += 4) {
        for (int channel = 0; channel < 3; ++channel) {
            const double difference = std::abs(static_cast<double>(gpu[i + channel]) -
                                               static_cast<double>(cpu[i + channel]));
            absolute_sum += difference;
            maximum = std::max(maximum, difference);
            signal_sum += std::abs(static_cast<double>(cpu[i + channel]));
            ++channels;
        }
    }
    const double mean = absolute_sum / static_cast<double>(channels);
    std::cout << "[ point-star parity ] mean|d|=" << mean << " max|d|=" << maximum
              << " relative L1=" << absolute_sum / std::max(signal_sum, 1.0e-20) << "\n";
    EXPECT_GT(signal_sum, 1.0e-5);
    EXPECT_LT(mean, 2.0e-5);
    EXPECT_LT(absolute_sum / signal_sum, 0.02);
}

void CheckMovingKerrDetector(double roll, const std::string& name) {
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32-comp");
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string root = scratch.path().string();
    const auto configure = [roll](sirius::render::SessionConfig& config) {
        sirius::test::ConfigureMovingKerrDetector(config);
        config.camera_roll_degrees = roll;
    };
    const auto gpu =
        RenderSessionVulkan(4, 2, root + "/sirius_retained_" + name + "_kerr.exr", configure);
    const auto cpu = RenderSessionVulkan(4, 2, root + "/sirius_cpu_" + name + "_kerr.exr",
                                         [&](sirius::render::SessionConfig& config) {
                                             configure(config);
                                             config.backend = sirius::render::RenderBackend::Cpu;
                                             config.tile_size = 1;
                                             config.thread_count = 8;
                                         });
    ASSERT_EQ(gpu.size(), 32U);
    ASSERT_EQ(cpu.size(), gpu.size());
    double signal = 0, error = 0;
    for (std::size_t i = 0; i < gpu.size(); ++i) {
        ASSERT_TRUE(std::isfinite(gpu[i]));
        ASSERT_TRUE(std::isfinite(cpu[i]));
        if (i % 4 == 3) continue;
        signal += std::abs(cpu[i]);
        error += std::abs(double(gpu[i]) - cpu[i]);
    }
    EXPECT_GT(signal, 0);
    EXPECT_LT(error / signal, .02);
    ::testing::Test::RecordProperty("relative_linear_radiance_error",
                                    std::format("{:.17g}", error / signal));
}

TEST(VulkanRenderSession, RetainedMovingThinLensKerrDetectorMatchesCpuLinearRadiance) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingKerrDetector(0, "moving"));
}

TEST(VulkanRenderSession, RetainedRolledThinLensKerrDetectorMatchesCpuLinearRadiance) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingKerrDetector(31, "rolled"));
}

TEST(VulkanRenderSession, ConstrainedBudgetDeclinesRatherThanChangingBackground) {
    if (const auto d = EnumerateVulkanDevices(); !d.has_value() || d->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    ScopedEnvironmentVariable budget("SIRIUS_MEMORY_BUDGET_MB",
                                     "1");  // Less than the mandatory device buffers.
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string out = scratch.path().string() + "/sirius_vk_smoke_64.exr";
    const auto rgba = RenderSessionVulkan(64, 64, out);
    EXPECT_TRUE(rgba.empty())
        << "the Vulkan path must not substitute an analytic background under pressure";
}

// The fp64 rung end to end: SIRIUS_PRECISION=fp64 must select trace_fp64.spv
// on a shaderFloat64 device and complete with a finite, non-constant frame
// carrying the same shadow structure as the fp32 rung. On devices without
// shaderFloat64 the session must fail (decline), never silently render fp32.
TEST(VulkanRenderSession, Fp64RungRendersOrDeclinesLoudly) {
    const auto devices = EnumerateVulkanDevices();
    if (!devices.has_value() || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const auto selected = ResolveVulkanDeviceIndex(*devices);
    ASSERT_TRUE(selected.has_value()) << selected.error().Description();
    auto device = CreateVulkanDevice(*selected);
    ASSERT_TRUE(device.has_value());
    const bool fp64_supported = (*device)->Info().supports_fp64;
    device->reset();

    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp64");
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string out = scratch.path().string() + "/sirius_vk_fp64_64.exr";
    const auto rgba = RenderSessionVulkan(24, 24, out);

    if (fp64_supported) {
        ASSERT_FALSE(rgba.empty()) << "fp64 rung requested and supported but did not complete";
        ExpectFiniteNonConstantWithShadow(rgba, 24, 24, "vk-session-fp64");
    } else {
        EXPECT_TRUE(rgba.empty()) << "fp64 request must decline on a device without shaderFloat64";
        sirius::render::SessionConfig config;
        config.width = 64;
        config.height = 64;
        config.backend = sirius::render::RenderBackend::Vulkan;
        sirius::render::DisplayBuffer display;
        display.Initialise(config.width, config.height);
        const auto refused = sirius::render::RenderVulkanToDisplay(config, display);
        ASSERT_FALSE(refused.has_value());
        EXPECT_EQ(refused.error().domain(), sirius::base::ErrorDomain::kDevice);
        EXPECT_EQ(refused.error().operation(), "select precision rung");
        EXPECT_NE(refused.error().detail().find("shaderFloat64"), std::string::npos);
        RecordProperty("fp64_evidence", "unsupported_render_declined");
    }
}

// The compensated rung end to end: SIRIUS_PRECISION=fp32-comp selects
// trace_fp32comp.spv on any device and completes with a finite, non-constant
// frame carrying the shadow structure.
TEST(VulkanRenderSession, CompensatedRungRendersOnAnyDevice) {
    if (const auto d = EnumerateVulkanDevices(); !d.has_value() || d->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32-comp");
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string out = scratch.path().string() + "/sirius_vk_comp_64.exr";
    const auto rgba = RenderSessionVulkan(24, 24, out);
    ASSERT_FALSE(rgba.empty()) << "compensated rung did not complete";
    ExpectFiniteNonConstantWithShadow(rgba, 24, 24, "vk-session-comp");
}

TEST(VulkanRenderSession, Kerr160x120CompletesAcrossMultipleGovernedTiles) {
    if (const auto d = EnumerateVulkanDevices(); !d.has_value() || d->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }
    const sirius::test::ScopedTemporaryDirectory scratch("sirius-vulkan");
    const std::string out = scratch.path().string() + "/sirius_vk_smoke_160.exr";
    const auto rgba = RenderSessionVulkan(160, 120, out);
    ASSERT_FALSE(rgba.empty()) << "session Vulkan render did not complete";
    ExpectFiniteNonConstantWithShadow(rgba, 160, 120, "vk-session-160");
}

// Exercise the product scheduler with two different partitions, including both
// horizontal and vertical tails. The exact comparison includes the beam alpha
// channel and every film/pupil sample's accumulation order.
TEST(VulkanRenderSession, DispatchSubdivisionPreservesExactCameraAndCatalogueOutput) {
    const auto devices = EnumerateVulkanDevices();
    if (!devices || devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    const auto selected = ResolveVulkanDeviceIndex(*devices);
    ASSERT_TRUE(selected.has_value());
    const bool software = (*devices)[*selected].kind == sirius::backend::DeviceKind::kSoftware;
    const auto check_initialization = [software](const auto& stats) {
        EXPECT_EQ(stats.initialization_dispatches,
                  software ? (stats.retained_intervals
                                  ? static_cast<int>(kSoftwarePreparationStages.size())
                                  : 1)
                           : 0);
        EXPECT_TRUE(std::isfinite(stats.initialization_seconds));
        EXPECT_TRUE(std::isfinite(stats.initialization_submit_wait_ms));
        EXPECT_GE(stats.initialization_seconds, 0.0);
        EXPECT_GE(stats.initialization_submit_wait_ms, 0.0);
        EXPECT_GE(stats.seconds, stats.initialization_seconds);
        if (stats.retained_intervals) {
            EXPECT_EQ(stats.retained_preparation.stages[0].attempts, 0U);
            EXPECT_EQ(stats.retained_preparation.stages[0].completed_dispatches, 0U);
            for (const auto i : kSoftwarePreparationStages) {
                const auto& stage = stats.retained_preparation.stages[i];
                EXPECT_EQ(stage.completed_dispatches, software ? 1U : 0U);
                EXPECT_EQ(stage.completed, software ? 1U : 0U);
                EXPECT_EQ(stage.write_buffer_bytes, software ? 8U : 0U);
                EXPECT_EQ(stage.header_restored, software);
            }
        }
        if (!software && !stats.retained_intervals) {
            EXPECT_EQ(stats.initialization_seconds, 0.0);
            EXPECT_EQ(stats.initialization_submit_wait_ms, 0.0);
        }
    };
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    sirius::render::SessionConfig config;
    config.width = 17;
    config.height = 11;
    config.samples_per_pixel = 3;
    config.backend = sirius::render::RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.9;
    config.enable_disk = false;
    config.ray_bundles = true;
    config.point_starfield = true;
    config.point_starfield_config.star_count = 100000;
    config.camera_beta_forward = 0.08;
    config.camera_beta_up = 0.02;
    config.camera_beta_right = 0.01;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.camera_focal_length = 50.0f;
    config.camera_aperture = 2.8f;
    config.camera_focus_distance = 30.0f;

    sirius::render::DisplayBuffer minimum;
    minimum.Initialise(config.width, config.height);
    sirius::render::DisplayBuffer blocks;
    blocks.Initialise(config.width, config.height);
    std::int64_t minimum_dispatches = 0;
    {
        ScopedEnvironmentVariable target("SIRIUS_DISPATCH_TARGET_MS", "0.000000001");
        const auto result = sirius::render::RenderVulkanToDisplay(config, minimum);
        ASSERT_TRUE(result.has_value()) << result.error().Description();
        check_initialization(*result);
        if (result->retained_intervals) {
            EXPECT_LE(result->maximum_dispatch_rays, result->continuation_capacity);
            EXPECT_GT(result->dispatch_subdivisions, 0);
        } else {
            EXPECT_LE(result->maximum_dispatch_rays, config.width);
        }
        minimum_dispatches = result->band_dispatches;
    }
    {
        ScopedEnvironmentVariable target("SIRIUS_DISPATCH_TARGET_MS", "0");
        const auto result = sirius::render::RenderVulkanToDisplay(config, blocks);
        ASSERT_TRUE(result.has_value()) << result.error().Description();
        check_initialization(*result);
        if (result->retained_intervals) {
            EXPECT_LE(result->maximum_dispatch_rays, result->continuation_capacity);
            EXPECT_GT(result->maximum_dispatch_rays, 1);
        } else {
            EXPECT_LE(result->maximum_dispatch_rays, config.width * 4);
            EXPECT_GT(result->maximum_dispatch_rays, config.width);
        }
        EXPECT_LT(result->band_dispatches, minimum_dispatches);
    }
    const auto first = minimum.SnapshotFloatData();
    const auto second = blocks.SnapshotFloatData();
    ASSERT_EQ(first.size(), static_cast<std::size_t>(config.width * config.height * 4));
    ASSERT_EQ(second.size(), first.size());
    EXPECT_EQ(std::memcmp(first.data(), second.data(), first.size() * sizeof(float)), 0);
    EXPECT_TRUE(std::all_of(first.begin(), first.end(), [](float x) { return std::isfinite(x); }));
    float minimum_rgb = std::numeric_limits<float>::max();
    float maximum_rgb = 0.0f;
    for (std::size_t pixel = 0; pixel < first.size(); pixel += 4) {
        for (std::size_t channel = 0; channel < 3; ++channel) {
            minimum_rgb = std::min(minimum_rgb, first[pixel + channel]);
            maximum_rgb = std::max(maximum_rgb, first[pixel + channel]);
        }
    }
    EXPECT_GT(maximum_rgb, 0.0f);
    EXPECT_GT(maximum_rgb, minimum_rgb)
        << "two blank or constant frames are not an invariance witness";
}

TEST(VulkanRenderSession, ZeroActiveTracePreservesRadianceAcrossPrecisionRungs) {
#ifdef SIRIUS_TEST_HAS_KERNELS
    KernelFixture fixture = OpenKernel();
    if (!fixture.ready) GTEST_SKIP() << "Vulkan device or trace kernel unavailable";
    auto& device = *fixture.device;
    auto params = BuildTraceParams(Scene{});
    std::array<float, 128 * 4> sentinel{};
    for (std::size_t i = 0; i < sentinel.size(); ++i)
        sentinel[i] = -123.25f - static_cast<float>(i);
    const auto radiance = device.CreateBuffer(sizeof(sentinel), BufferUsage::kStorage);
    const auto parameters =
        device.CreateBuffer(params.size() * sizeof(float), BufferUsage::kStorage);
    ASSERT_TRUE(radiance.has_value());
    ASSERT_TRUE(parameters.has_value());
    std::array<BufferHandle, 7> bindings{*radiance, *parameters};
    const std::array<std::uint32_t, 1> zero{};
    for (std::size_t i = 2; i < 6; ++i) {
        const auto buffer = device.CreateBuffer(sizeof(zero), BufferUsage::kStorage);
        ASSERT_TRUE(buffer.has_value());
        bindings[i] = *buffer;
        ASSERT_TRUE(device.WriteBuffer(*buffer, std::as_bytes(std::span(zero))));
    }
    for (const char* module : {"trace.spv", "trace_fp32comp.spv", "trace_fp64.spv"}) {
        SCOPED_TRACE(module);
        const auto spirv = LoadSpirv(sirius::test::ResourcePath(std::string("kernels/") + module));
        ASSERT_FALSE(spirv.empty());
        const auto kernel = device.LoadKernel(spirv);
        if (std::string_view(module) == "trace_fp64.spv" && !device.Info().supports_fp64) {
            ASSERT_FALSE(kernel.has_value()) << "unsupported fp64 must decline before dispatch";
            RecordProperty("fp64_evidence", "unsupported_kernel_declined");
            continue;
        }
        ASSERT_TRUE(kernel.has_value());
        const auto run = [&]<typename Real>() {
            using Record = sirius::render::TraceContinuationRecord<Real>;
            using Action = sirius::render::TraceAction;
            const auto state = device.CreateBuffer(128 * sizeof(Record), BufferUsage::kStorage);
            ASSERT_TRUE(state.has_value());
            bindings[6] = *state;
            const std::vector<std::byte> state_sentinel(128 * sizeof(Record), std::byte{0xa5});
            std::uint32_t epoch =
                0x7fc00000u;  // Exercise a NaN float payload as opaque uint identity.
            params[69] = std::bit_cast<float>(epoch);
            params[33] = params[34] = 0.0f;
            ASSERT_TRUE(device.WriteBuffer(*radiance, std::as_bytes(std::span(sentinel))));
            ASSERT_TRUE(device.WriteBuffer(*state, state_sentinel));
            // Every action must return before reading or touching either buffer
            // at zero active width/height, even with invalid sentinel records.
            // These no-ray submissions include the software initialization.
            for (const auto action : {Action::Initialise, Action::Advance, Action::Finalize}) {
                params[68] = static_cast<float>(action);
                ASSERT_TRUE(device.WriteBuffer(*parameters, std::as_bytes(std::span(params))));
                sirius::backend::DispatchTiming timing;
                ASSERT_TRUE(device.Dispatch(*kernel, bindings, 1, 1, 1, &timing));
                EXPECT_TRUE(std::isfinite(timing.submit_wait_ms));
                EXPECT_GT(timing.submit_wait_ms, 0.0);
                auto result = sentinel;
                auto state_result = state_sentinel;
                ASSERT_TRUE(
                    device.ReadBuffer(*radiance, std::as_writable_bytes(std::span(result))));
                ASSERT_TRUE(device.ReadBuffer(*state, state_result));
                EXPECT_EQ(std::memcmp(sentinel.data(), result.data(), sizeof(sentinel)), 0);
                EXPECT_EQ(state_result, state_sentinel);
            }
            // Same actual buffers and modules: complete the unchanged positive
            // scenes through bounded phases, validating active records and both
            // radiance/state canaries after every individual submit.
            const auto render_active =
                [&](int width, int height) -> sirius::base::Expected<std::array<float, 128 * 4>> {
                const auto fail = [](const char* why) {
                    return sirius::base::Fail(sirius::base::ErrorDomain::kKernel,
                                              "trace sentinel continuation", why);
                };
                params[33] = static_cast<float>(width);
                params[34] = static_cast<float>(height);
                params[69] = std::bit_cast<float>(++epoch);
                auto written = device.WriteBuffer(*radiance, std::as_bytes(std::span(sentinel)));
                if (!written) return std::unexpected(written.error());
                written = device.WriteBuffer(*state, state_sentinel);
                if (!written) return std::unexpected(written.error());
                const auto active = static_cast<std::size_t>(width * height);
                const auto maximum = static_cast<std::uint32_t>(params[21]);
                std::array<Record, 128> records{};
                std::array<float, 128 * 4> result = sentinel;
                sirius::render::BandController bands(64, 0.0, 1, 64);
                const auto phase = [&](Action action) -> sirius::base::Expected<bool> {
                    const auto previous = records;
                    const auto previous_output = result;
                    params[68] = static_cast<float>(action);
                    auto upload = device.WriteBuffer(*parameters, std::as_bytes(std::span(params)));
                    if (!upload) return std::unexpected(upload.error());
                    sirius::backend::DispatchTiming timing;
                    auto dispatched = device.Dispatch(*kernel, bindings, (width + 7) / 8,
                                                      (height + 7) / 8, 1, &timing);
                    if (!dispatched) return std::unexpected(dispatched.error());
                    if (!bands.Record(static_cast<std::int64_t>(active), timing.submit_wait_ms) ||
                        timing.submit_wait_ms <= 0.0 ||
                        timing.submit_wait_ms > sirius::render::kDispatchStopMs)
                        return fail("invalid or over-budget physical phase");
                    auto read =
                        device.ReadBuffer(*state, std::as_writable_bytes(std::span(records)));
                    if (!read) return std::unexpected(read.error());
                    read = device.ReadBuffer(*radiance, std::as_writable_bytes(std::span(result)));
                    if (!read) return std::unexpected(read.error());
                    if (std::memcmp(reinterpret_cast<const std::byte*>(records.data()) +
                                        active * sizeof(Record),
                                    state_sentinel.data() + active * sizeof(Record),
                                    (128 - active) * sizeof(Record)) != 0 ||
                        std::memcmp(result.data() + active * 4, sentinel.data() + active * 4,
                                    sizeof(sentinel) - active * 4 * sizeof(float)) != 0)
                        return fail("inactive radiance/state sentinel changed");
                    if (action == Action::Advance && result != previous_output)
                        return fail("advance published radiance before finalization");
                    bool terminal = true;
                    for (std::size_t index = 0; index < active; ++index) {
                        const std::array<std::uint32_t, 4> identity{
                            static_cast<std::uint32_t>(params[31]) +
                                static_cast<std::uint32_t>(index % width),
                            static_cast<std::uint32_t>(params[32]) +
                                static_cast<std::uint32_t>(index / width),
                            0, epoch};
                        auto checked = sirius::render::ValidateTraceContinuation(
                            records[index],
                            action == Action::Initialise ? nullptr : &previous[index], action,
                            identity, maximum);
                        if (!checked) return std::unexpected(checked.error());
                        terminal = terminal && *checked;
                    }
                    return terminal;
                };
                auto initial = phase(Action::Initialise);
                if (!initial) return std::unexpected(initial.error());
                bool terminal = *initial;
                for (std::uint32_t attempt = 0; !terminal && attempt < maximum; ++attempt) {
                    auto advanced = phase(Action::Advance);
                    if (!advanced) return std::unexpected(advanced.error());
                    terminal = *advanced;
                }
                if (!terminal) return fail("active witness did not physically terminate");
                auto finalized = phase(Action::Finalize);
                if (!finalized) return std::unexpected(finalized.error());
                return result;
            };
            params[31] = params[32] = 0.0f;
            const auto one = render_active(1, 1);
            ASSERT_TRUE(one.has_value()) << one.error().Description();
            EXPECT_NE(std::memcmp(sentinel.data(), one->data(), 4 * sizeof(float)), 0);
            EXPECT_TRUE(std::all_of(one->begin(), one->begin() + 4,
                                    [](float value) { return std::isfinite(value); }));
            EXPECT_EQ(std::memcmp(sentinel.data() + 4, one->data() + 4,
                                  sizeof(sentinel) - 4 * sizeof(float)),
                      0);

            params[31] = 2.0f;
            params[32] = 3.0f;
            const auto reference = render_active(9, 3);
            ASSERT_TRUE(reference.has_value()) << reference.error().Description();
            for (int width : {1, 3, 7, 9}) {
                SCOPED_TRACE(width);
                const auto result = render_active(width, 3);
                ASSERT_TRUE(result.has_value()) << result.error().Description();
                for (int row = 0; row < 3; ++row) {
                    EXPECT_EQ(std::memcmp(result->data() + row * width * 4,
                                          reference->data() + row * 9 * 4,
                                          static_cast<std::size_t>(width) * 4 * sizeof(float)),
                              0);
                }
                const auto active_floats = static_cast<std::size_t>(width * 3 * 4);
                EXPECT_TRUE(std::all_of(result->begin(), result->begin() + active_floats,
                                        [](float value) { return std::isfinite(value); }));
                EXPECT_NE(
                    std::memcmp(result->data(), sentinel.data(), active_floats * sizeof(float)), 0);
                EXPECT_EQ(
                    std::memcmp(result->data() + active_floats, sentinel.data() + active_floats,
                                sizeof(sentinel) - active_floats * sizeof(float)),
                    0);
            }
        };
        if (std::string_view(module) == "trace_fp64.spv") {
            ASSERT_NO_FATAL_FAILURE(run.template operator()<double>());
            RecordProperty("fp64_evidence", "actual_continuation_canaries_executed");
        } else {
            ASSERT_NO_FATAL_FAILURE(run.template operator()<float>());
        }
    }
#else
    GTEST_SKIP() << "trace kernels unavailable";
#endif
}

// --- CPU-versus-Vulkan parity -----------------------------------------------

TEST(VulkanRenderSession, CpuVulkanAgreeOnKerrGeometryWithinStatisticalBounds) {
    KernelFixture f = OpenKernel();
    if (!f.ready) GTEST_SKIP() << "no Vulkan device or trace kernel absent";

    const Scene scene;
    const int w = scene.width;
    const int h = scene.height;

    // --- Vulkan render (direct kernel dispatch, disk + starfield off) --------
    std::vector<float> params = BuildTraceParams(scene);
    const auto gpu_result = sirius::test::TraceContinuationImage<float>(
        *f.device, f.kernel, params, static_cast<std::uint32_t>(w), static_cast<std::uint32_t>(h));
    ASSERT_TRUE(gpu_result.has_value()) << gpu_result.error().Description();
    const auto& vk = *gpu_result;

    // --- CPU reference (the geodesic tracer on the same scene) ---------------
    KerrSchildParams kp;
    kp.M = scene.M;
    kp.a = scene.spin * scene.M;
    KerrSchildFamily metric(kp);

    TracerConfig tc;
    tc.escape_radius = 200.0f;
    tc.horizon_factor = 1.0f;
    tc.max_steps = 20000;
    tc.enable_disk = false;
    tc.integrator.initial_step = 0.1f;
    tc.integrator.max_step = 2.0f;
    tc.integrator.min_step = 1e-5f;
    tc.integrator.abs_tolerance = 5e-6f;
    tc.integrator.rel_tolerance = 5e-6f;
    GeodesicTracer tracer(&metric, tc);

    CameraConfig cc;
    cc.r = scene.distance;
    cc.theta = scene.inclination_deg * kPi / 180.0;
    cc.phi = 0.0;
    cc.fov = scene.fov_deg;
    cc.width = w;
    cc.height = h;
    PinholeCamera camera(cc);

    std::vector<float> cpu(static_cast<std::size_t>(w) * h * 4, 0.0f);
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            const CameraRay ray = camera.GenerateRay(x, y, 0.5f, 0.5f);
            const TraceResult res = tracer.Trace(ray);
            float r = 0.0f, g = 0.0f, b = 0.0f;
            if (res.outcome == TraceResult::Outcome::Escaped) {
                GradientBackground(res.final_direction(1), res.final_direction(2),
                                   res.final_direction(3), r, g, b);
            }  // Horizon or numerical work-bound outcome -> black
            const int idx = (y * w + x) * 4;
            cpu[idx + 0] = r;
            cpu[idx + 1] = g;
            cpu[idx + 2] = b;
        }
    }

    // --- Statistics ----------------------------------------------------------
    // Shadow fractions per backend, and per-pixel luminance agreement over the
    // background (both non-shadow) region. Disk-off + shared gradient background
    // isolate the integrator + camera geometry.
    std::size_t shadow_vk = 0, shadow_cpu = 0, bg_pixels = 0;
    double abs_sum = 0.0, max_rel = 0.0;
    constexpr float kShadowLum = 0.02f;  // below this luminance a pixel is shadow-like
    constexpr float kRelFloor = 0.05f;   // relative-diff denominator floor
    for (int p = 0; p < w * h; ++p) {
        const float lv = Luminance(vk[p * 4], vk[p * 4 + 1], vk[p * 4 + 2]);
        const float lc = Luminance(cpu[p * 4], cpu[p * 4 + 1], cpu[p * 4 + 2]);
        ASSERT_TRUE(std::isfinite(lv) && std::isfinite(lc));
        if (lv < kShadowLum) ++shadow_vk;
        if (lc < kShadowLum) ++shadow_cpu;
        if (lv >= kShadowLum && lc >= kShadowLum) {
            ++bg_pixels;
            const float d = std::abs(lv - lc);
            abs_sum += d;
            max_rel = std::max<double>(max_rel, d / std::max(lc, kRelFloor));
        }
    }

    const double frac_vk = static_cast<double>(shadow_vk) / (w * h);
    const double frac_cpu = static_cast<double>(shadow_cpu) / (w * h);
    const double mean_abs = bg_pixels > 0 ? abs_sum / static_cast<double>(bg_pixels) : 0.0;
    std::cout << "[ cpu-vulkan-parity ] shadow_vk=" << frac_vk << " shadow_cpu=" << frac_cpu
              << " |dfrac|=" << std::abs(frac_vk - frac_cpu) << " bg_pixels=" << bg_pixels
              << " mean|dlum|=" << mean_abs << " max_rel_dlum=" << max_rel << "\n";

    ASSERT_GT(bg_pixels, static_cast<std::size_t>(w * h) / 4)
        << "too few shared background pixels to compare";

    // Primary parity gate: the shared analytic background agrees on luminance.
    // This is the geometry gate the task specifies (mean abs diff, max rel diff);
    // it is tight because an identical camera frame makes both backends sample
    // the same escape directions where lensing is weak. A camera-mapping
    // regression blows these by orders of magnitude. Achieved on Lavapipe:
    // mean|dlum| ~6e-7, max_rel ~3e-5 (printed above); the bounds carry a wide
    // margin for transcendental-library and integrator drift.
    EXPECT_LT(mean_abs, 5e-3)
        << "mean background luminance difference too large (camera mismatch?)";
    EXPECT_LT(max_rel, 0.2) << "worst-case background luminance disagreement too large";

    // Secondary gate: each backend renders a horizon shadow within the broad
    // band kernel_trace_test uses, and the two fractions agree closely. The
    // historical 0.24-vs-0.11 gap (bounded loosely at 0.25) was not integrator
    // divergence: the CPU trace loop was terminating rays at their first
    // RK45 step rejection (outcome MaxSteps, luminance 0.01, classified as
    // shadow here), which near-critical photon-ring rays always hit. With
    // rejections retried, the measured gap on Lavapipe is ~1e-3; the bound
    // carries a 20x margin for driver and transcendental-library variation
    // while still failing a reintroduced ray-kill decisively.
    EXPECT_GE(frac_vk, 0.005);
    EXPECT_LE(frac_vk, 0.40) << "Vulkan shadow fraction outside the broad band";
    EXPECT_GE(frac_cpu, 0.005);
    EXPECT_LE(frac_cpu, 0.40) << "CPU shadow fraction outside the broad band";
    EXPECT_LT(std::abs(frac_vk - frac_cpu), 0.02)
        << "shadow fractions diverge: a capture-semantics or ray-kill regression";
}

TEST(VulkanRenderSession, KerrNearExtremalBardeenBoundaryAt1080p) {
    KernelFixture fixture = OpenKernel();
    if (!fixture.ready) GTEST_SKIP() << "no Vulkan device or trace kernel absent";

    Scene scene;
    scene.width = 1920;
    scene.height = 1080;
    scene.spin = 0.998f;
    scene.distance = 50.0;
    scene.inclination_deg = 60.0;
    scene.fov_deg = 100.0f;
    std::vector<float> params = BuildTraceParams(scene);
    params[21] = 30000.0f;
    params[22] = 0.02f;
    params[24] = 0.25f;
    params[33] = 1.0f;
    params[34] = 1.0f;

    KerrSchildParams metric_parameters;
    metric_parameters.M = scene.M;
    metric_parameters.a = scene.spin * scene.M;
    KerrSchildFamily oracle_metric(metric_parameters);
    constexpr double kInclination = 60.0 * kPi / 180.0;
    const auto stationary_observer = MakeStationaryKerrObserver(oracle_metric, scene.spin * scene.M,
                                                                scene.distance, kInclination);
    ASSERT_TRUE(stationary_observer.has_value());
    params[47] = static_cast<float>(stationary_observer->screen_beta[0]);
    params[48] = static_cast<float>(stationary_observer->screen_beta[1]);
    params[49] = static_cast<float>(stationary_observer->screen_beta[2]);

    sirius::test::TraceContinuationProbe<float> probe(*fixture.device, fixture.kernel);
    const auto prepared = probe.Prepare();
    ASSERT_TRUE(prepared.has_value()) << prepared.error().Description();

    constexpr VulkanScreenPoint kAnalyticCentre{2.1573218480479185, 0.0};
    const double tan_half_fov = std::tan(scene.fov_deg * kPi / 360.0);
    const double aspect = static_cast<double>(scene.width) / scene.height;
    const double pixels_per_screen_unit = 0.5 * scene.height / (scene.distance * tan_half_fov);

    auto is_captured = [&](const VulkanScreenPoint& point) -> sirius::base::Expected<bool> {
        const double image_x =
            0.5 * scene.width * (1.0 + point.alpha / (scene.distance * tan_half_fov * aspect));
        const double image_y =
            0.5 * scene.height * (1.0 - point.beta / (scene.distance * tan_half_fov));
        const int pixel_x = static_cast<int>(std::floor(image_x));
        const int pixel_y = static_cast<int>(std::floor(image_y));
        params[31] = static_cast<float>(pixel_x);
        params[32] = static_cast<float>(pixel_y);
        params[44] = static_cast<float>(image_x - pixel_x);
        params[45] = static_cast<float>(image_y - pixel_y);
        const auto output = probe.RunRegion(params);
        if (!output) return std::unexpected(output.error());
        const auto& radiance = *output;
        return std::max({radiance[0], radiance[1], radiance[2]}) < 1.0e-6f;
    };

    // Same full-curve sample set as the independent CPU classifier.
    for (const double photon_radius : {1.12, 1.2, 1.35, 1.5, 1.8, 2.1, 2.5, 3.0, 3.5, 3.7}) {
        const auto analytic = BardeenShadowPoint(photon_radius, scene.spin, kInclination);
        ASSERT_TRUE(analytic.has_value());
        const auto finite_observer =
            ProjectBardeenAtFiniteObserver(*analytic, *stationary_observer, scene.M,
                                           scene.spin * scene.M, scene.distance, kInclination);
        ASSERT_TRUE(finite_observer.has_value());
        const VulkanScreenPoint camera_convention = *finite_observer;
        const VulkanScreenPoint delta{camera_convention.alpha - kAnalyticCentre.alpha,
                                      camera_convention.beta - kAnalyticCentre.beta};
        auto scaled = [&](double scale) {
            return VulkanScreenPoint{kAnalyticCentre.alpha + scale * delta.alpha,
                                     kAnalyticCentre.beta + scale * delta.beta};
        };

        double inside = 0.70;
        double outside = 1.30;
        const auto inner_result = is_captured(scaled(inside));
        ASSERT_TRUE(inner_result.has_value()) << inner_result.error().Description();
        ASSERT_TRUE(*inner_result);
        const auto outer_result = is_captured(scaled(outside));
        ASSERT_TRUE(outer_result.has_value()) << outer_result.error().Description();
        ASSERT_FALSE(*outer_result);
        for (int iteration = 0; iteration < 14; ++iteration) {
            const double middle = 0.5 * (inside + outside);
            const auto middle_result = is_captured(scaled(middle));
            ASSERT_TRUE(middle_result.has_value()) << middle_result.error().Description();
            if (*middle_result) {
                inside = middle;
            } else {
                outside = middle;
            }
        }
        const VulkanScreenPoint measured = scaled(0.5 * (inside + outside));
        const double displacement = std::hypot(measured.alpha - camera_convention.alpha,
                                               measured.beta - camera_convention.beta) *
                                    pixels_per_screen_unit;
        EXPECT_LT(displacement, 1.0) << "Vulkan photon orbit r/M=" << photon_radius
                                     << ", scale bracket=[" << inside << ", " << outside << "]";
    }
}

// --- CPU-versus-Vulkan Morris-Thorne parity ----------------------------------
// The exact isotropic Ellis chart runs on both backends (MorrisThorneCartesian
// on the CPU, gr_metrics GetMorrisThorneCartesian* under dispatch id 3 on the
// device); same one-output-sheet chart, accepted-segment throat event, and
// analytic gradient background. The gate mirrors the Kerr parity test:
// background luminance agreement plus throat-shadow fractions within the
// tightened band.
TEST(VulkanRenderSession, CpuVulkanAgreeOnMorrisThorneGeometryWithinStatisticalBounds) {
    KernelFixture f = OpenKernel();
    if (!f.ready) GTEST_SKIP() << "no Vulkan device or trace kernel absent";

    constexpr int w = 96;
    constexpr int h = 96;
    constexpr float kThroat = 4.0f;
    constexpr double kDistance = 30.0;
    constexpr double kInclinationDeg = 80.0;
    constexpr float kFovDeg = 50.0f;

    // --- Vulkan render (direct kernel dispatch, disk + starfield off) --------
    const double theta = kInclinationDeg * kPi / 180.0;
    const double st = std::sin(theta);
    const double ct = std::cos(theta);
    std::vector<float> params(sirius::render::kTraceParameterCount, 0.0f);
    params[44] = 0.5f;
    params[45] = 0.5f;
    params[66] = 0.5f;
    params[67] = 0.5f;
    params[51] = 1.0f;
    params[0] = w;
    params[1] = h;
    params[2] = 3.0f;  // Morris-Thorne dispatch
    params[7] = static_cast<float>(kDistance * st);
    params[9] = static_cast<float>(kDistance * ct);
    params[10] = static_cast<float>(-st);
    params[12] = static_cast<float>(-ct);
    params[14] = 1.0f;
    params[16] = static_cast<float>(ct);
    params[18] = static_cast<float>(-st);
    params[19] = static_cast<float>(kFovDeg * kPi / 180.0);
    params[20] = 1.0f;
    params[21] = 3000.0f;
    params[22] = 0.08f;
    params[23] = 0.02f;
    params[24] = 2.0f;
    params[25] = 200.0f;
    params[26] = 1.05f;
    params[33] = w;
    params[34] = h;
    params[36] = 1.0f;
    params[37] = 1.0f;
    params[42] = kThroat;
    params[43] = 0.0f;  // Ellis

    const auto gpu_result = sirius::test::TraceContinuationImage<float>(
        *f.device, f.kernel, params, static_cast<std::uint32_t>(w), static_cast<std::uint32_t>(h));
    ASSERT_TRUE(gpu_result.has_value()) << gpu_result.error().Description();
    const auto& vk = *gpu_result;

    // --- CPU reference (the geodesic tracer on the same scene) ---------------
    sirius::core::MorrisThorneCartesian metric(sirius::core::MorrisThorneParams::Ellis(kThroat));

    TracerConfig tc;
    tc.escape_radius = 200.0f;
    tc.horizon_factor = 1.05f;
    tc.max_steps = 20000;
    tc.enable_disk = false;
    tc.integrator.initial_step = 0.1f;
    tc.integrator.max_step = 2.0f;
    tc.integrator.min_step = 1e-5f;
    tc.integrator.abs_tolerance = 5e-6f;
    tc.integrator.rel_tolerance = 5e-6f;
    GeodesicTracer tracer(&metric, tc);

    CameraConfig cc;
    cc.r = kDistance;
    cc.theta = theta;
    cc.phi = 0.0;
    cc.fov = kFovDeg;
    cc.width = w;
    cc.height = h;
    PinholeCamera camera(cc);

    std::vector<float> cpu(static_cast<std::size_t>(w) * h * 4, 0.0f);
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            const CameraRay ray = camera.GenerateRay(x, y, 0.5f, 0.5f);
            const TraceResult res = tracer.Trace(ray);
            float r = 0.0f, g = 0.0f, b = 0.0f;
            if (res.outcome == TraceResult::Outcome::Escaped) {
                GradientBackground(res.final_direction(1), res.final_direction(2),
                                   res.final_direction(3), r, g, b);
            }  // Explicit throat boundary or numerical work-bound outcome -> black
            const int idx = (y * w + x) * 4;
            cpu[idx + 0] = r;
            cpu[idx + 1] = g;
            cpu[idx + 2] = b;
        }
    }

    // --- Statistics -----------------------------------------------------------
    std::size_t shadow_vk = 0, shadow_cpu = 0, bg_pixels = 0;
    double abs_sum = 0.0, max_rel = 0.0;
    constexpr float kShadowLum = 0.02f;
    constexpr float kRelFloor = 0.05f;
    for (int p = 0; p < w * h; ++p) {
        const float lv = Luminance(vk[p * 4], vk[p * 4 + 1], vk[p * 4 + 2]);
        const float lc = Luminance(cpu[p * 4], cpu[p * 4 + 1], cpu[p * 4 + 2]);
        ASSERT_TRUE(std::isfinite(lv) && std::isfinite(lc));
        if (lv < kShadowLum) ++shadow_vk;
        if (lc < kShadowLum) ++shadow_cpu;
        if (lv >= kShadowLum && lc >= kShadowLum) {
            ++bg_pixels;
            const float d = std::abs(lv - lc);
            abs_sum += d;
            max_rel = std::max<double>(max_rel, d / std::max(lc, kRelFloor));
        }
    }

    const double frac_vk = static_cast<double>(shadow_vk) / (w * h);
    const double frac_cpu = static_cast<double>(shadow_cpu) / (w * h);
    const double mean_abs = bg_pixels > 0 ? abs_sum / static_cast<double>(bg_pixels) : 0.0;
    std::cout << "[ mt-parity ] shadow_vk=" << frac_vk << " shadow_cpu=" << frac_cpu
              << " |dfrac|=" << std::abs(frac_vk - frac_cpu) << " bg_pixels=" << bg_pixels
              << " mean|dlum|=" << mean_abs << " max_rel_dlum=" << max_rel << "\n";

    ASSERT_GT(bg_pixels, static_cast<std::size_t>(w * h) / 4)
        << "too few shared background pixels to compare";
    EXPECT_LT(mean_abs, 5e-3) << "mean background luminance difference too large";
    EXPECT_LT(max_rel, 0.2) << "worst-case background luminance disagreement too large";
    EXPECT_GE(frac_vk, 0.005);
    EXPECT_LE(frac_vk, 0.40);
    EXPECT_GE(frac_cpu, 0.005);
    EXPECT_LE(frac_cpu, 0.40);
    EXPECT_LT(std::abs(frac_vk - frac_cpu), 0.02)
        << "throat-shadow fractions diverge between the backends";
}

TEST(VulkanRenderSession, DirectSequenceRefreshesSameSizePointCatalogue) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SessionConfig scene;
    scene.backend = RenderBackend::Vulkan;
    scene.metric_id = sirius::core::MetricId::Alcubierre;
    scene.warp_velocity = 0;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = scene.height = 8;
    scene.samples_per_pixel = 1;
    scene.point_starfield = true;
    scene.point_starfield_config.star_count = 4096;
    DisplayBuffer display;
    display.Initialise(scene.width, scene.height);
    auto texture = std::make_shared<StarfieldTexture>();
    const auto first = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(first) << first.error().Description();
    ASSERT_TRUE(first->point_catalogue_uploaded);
    const auto original = display.SnapshotFloatData();
    const auto repeat = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(repeat) << repeat.error().Description();
    if (OrbitCache::ResolveVulkanDevice()) {
        EXPECT_FALSE(repeat->point_catalogue_uploaded);
    }
    EXPECT_EQ(original, display.SnapshotFloatData());
    ++scene.point_starfield_config.seed;
    const auto changed = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(changed) << changed.error().Description();
    EXPECT_TRUE(changed->point_catalogue_uploaded);
    EXPECT_EQ(first->explicit_buffer_allocation_bytes, changed->explicit_buffer_allocation_bytes);
    EXPECT_NE(original, display.SnapshotFloatData());
}

TEST(VulkanRenderSession, DirectEllisRollAndSheetGainsFollowEachEscape) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SessionConfig scene;
    scene.backend = RenderBackend::Vulkan;
    scene.metric_id = sirius::core::MetricId::MorrisThorne;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = scene.height = 8;
    scene.samples_per_pixel = 1;
    scene.observer_distance = 30;
    scene.throat_radius = 5;
    scene.wormhole_topology = WormholeTopology::TwoSheet;
    scene.camera_fov = 32;
    scene.sky = {11, -33, 22};
    scene.opposite_sky = {-10, 14, 42};
    DisplayBuffer display;
    display.Initialise(scene.width, scene.height);
    auto texture = std::make_shared<StarfieldTexture>();
    const auto original = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(original) << original.error().Description();
    EXPECT_FALSE(original->point_catalogue_uploaded);
    EXPECT_FALSE(original->retained_intervals);
    const auto before = display.SnapshotFloatData();
    const auto first = scene;
    scene.camera_roll_degrees = 450;
    scene.sky.gain = 2;
    scene.opposite_sky.gain = 0;
    const auto rolled = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(rolled) << rolled.error().Description();
    EXPECT_EQ(rolled->explicit_buffer_allocation_bytes, original->explicit_buffer_allocation_bytes);
    if (OrbitCache::ResolveVulkanDevice()) {
        EXPECT_EQ(rolled->initialization_dispatches, 0);
    }
    const auto after = display.SnapshotFloatData();
    ASSERT_EQ(before.size(), 256u);
    ASSERT_EQ(after.size(), before.size());
    // At this distance the central 4x4 impact parameters lie inside b0.
    // The other 48 return to the observer's asymptotic end.
    double near_signal = 0, far_signal = 0, motion = 0;
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 8; ++x)
            for (int c = 0; c < 3; ++c) {
                const int i = 4 * (8 * y + x) + c, j = 4 * (8 * (7 - x) + y) + c;
                if (x >= 2 && x <= 5 && y >= 2 && y <= 5) {
                    far_signal += before[j];
                    EXPECT_EQ(after[i], 0);
                } else {
                    near_signal += before[j];
                    motion += std::abs(before[i] - before[j]);
                    EXPECT_NEAR(after[i], 2 * before[j], 1e-5);
                }
            }
    EXPECT_GT(near_signal, 0);
    EXPECT_GT(far_signal, 0);
    EXPECT_GT(motion, 0);

    // Exercise the real exposure path with a shared device and dissimilar
    // sky parameters. Only the complete, weighted linear frame is published.
    scene.frame_timing = {1, 24, 180, {first, scene}};
    scene.frame_timing->shutter_profile = {{.25, 1}, {.75, 3}};
    const sirius::test::ScopedTemporaryDirectory directory("sirius-ellis-roll");
    scene.output_path = (directory.path() / "exposure.exr").string();
    RenderSession exposure(texture);
    ASSERT_TRUE(exposure.Configure(scene));
    ASSERT_EQ(exposure.Execute(), SessionState::Complete) << exposure.GetErrorMessage();
    const auto combined = exposure.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(combined.size(), before.size());
    for (std::size_t i = 0; i < combined.size(); ++i)
        if (i % 4 != 3) {
            EXPECT_EQ(combined[i], static_cast<float>((before[i] + 3. * after[i]) / 4));
        }

    // Reuse the direct kernel and both full-frame references for an uneven
    // readout. The middle band starts inside the tile and crosses both sheets.
    scene.frame_timing = {1, 24, 0, {first, scene, first}};
    scene.frame_timing->bands = 3;
    scene.frame_timing->readout_frames = -.8;
    scene.output_path = (directory.path() / "readout.exr").string();
    RenderSession scan(texture);
    ASSERT_TRUE(scan.Configure(scene));
    ASSERT_EQ(scan.Execute(), SessionState::Complete) << scan.GetErrorMessage();
    auto expected = before;
    std::copy(after.begin() + 3 * 8 * 4, after.begin() + 6 * 8 * 4, expected.begin() + 3 * 8 * 4);
    EXPECT_EQ(scan.GetDisplayBuffer().SnapshotFloatData(), expected);
}

TEST(VulkanRenderSession, DirectEllisSkyMatchesCpuFootprintsOnBothSheets) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SessionConfig scene;
    scene.metric_id = sirius::core::MetricId::MorrisThorne;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = scene.height = 12;
    scene.observer_distance = 30;
    scene.throat_radius = 5;
    scene.wormhole_topology = WormholeTopology::TwoSheet;
    scene.camera_fov = 40;
    scene.camera_beta_up = .1;
    scene.opposite_sky = {-10, 14, 42};
    // One sample takes its footprint from probe rays, four from their neighbours.
    for (const int samples : {1, 4}) {
        SCOPED_TRACE(samples);
        scene.samples_per_pixel = samples;
        scene.backend = RenderBackend::Vulkan;
        DisplayBuffer display;
        display.Initialise(scene.width, scene.height);
        const auto frame = RenderVulkanToDisplay(scene, display);
        ASSERT_TRUE(frame) << frame.error().Description();
        EXPECT_FALSE(frame->retained_intervals);
        const auto actual = display.SnapshotFloatData();
        scene.backend = RenderBackend::Cpu;
        const sirius::test::ScopedTemporaryDirectory directory("sirius-ellis-sky");
        scene.output_path = (directory.path() / "reference.exr").string();
        RenderSession cpu;
        ASSERT_TRUE(cpu.Configure(scene));
        ASSERT_EQ(cpu.Execute(), SessionState::Complete) << cpu.GetErrorMessage();
        const auto reference = cpu.GetDisplayBuffer().SnapshotFloatData();
        ASSERT_EQ(actual.size(), reference.size());
        double error = 0, signal = 0;
        for (std::size_t i = 0; i < actual.size(); ++i)
            if (i % 4 != 3) {
                error += std::abs(double(actual[i]) - reference[i]);
                signal += reference[i];
            }
        ASSERT_GT(signal, 0);
        // The bound already used for this kernel's other CPU comparisons.
        EXPECT_LT(error / signal, .02);
    }
}

static void CheckMovingFlatSky(sirius::core::LensType lens, bool retained) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    SessionConfig scene;
    scene.backend = RenderBackend::Vulkan;
    scene.metric_id =
        retained ? sirius::core::MetricId::Minkowski : sirius::core::MetricId::Alcubierre;
    if (!retained) scene.warp_velocity = 0;
    scene.black_hole_mass = 0;
    scene.enable_disk = false;
    scene.width = 10;
    scene.height = 8;
    scene.samples_per_pixel = lens == sirius::core::LensType::ThinLens ? 1 : 3;
    scene.lens_type = lens;
    scene.camera_roll_degrees = -397;
    scene.sky = {421, -23, 15, 1.75};
    scene.camera_beta_up = .21;
    scene.camera_beta_right = -.17;
    scene.camera_fov =
        lens == sirius::core::LensType::ThinLens ? 42 : sirius::core::MaximumRenderFov(lens);
    DisplayBuffer display;
    display.Initialise(scene.width, scene.height);
    const auto frame = RenderVulkanToDisplay(scene, display);
    ASSERT_TRUE(frame) << frame.error().Description();
    EXPECT_EQ(frame->retained_intervals, retained);
    const auto actual = display.SnapshotFloatData();
    // At zero bubble speed the exact flat-space launch supplies an independent reference.
    scene.metric_id = sirius::core::MetricId::Minkowski;
    scene.warp_velocity = SessionConfig{}.warp_velocity;
    scene.backend = RenderBackend::Cpu;
    const sirius::test::ScopedTemporaryDirectory directory("sirius-warp-roll");
    scene.output_path = (directory.path() / "reference.exr").string();
    RenderSession cpu;
    ASSERT_TRUE(cpu.Configure(scene));
    ASSERT_EQ(cpu.Execute(), SessionState::Complete) << cpu.GetErrorMessage();
    const auto reference = cpu.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(actual.size(), reference.size());
    if (lens == sirius::core::LensType::Fisheye) {
        // At every subpixel the corner lies outside the equidistant image.
        for (int c = 0; c < 3; ++c) {
            EXPECT_EQ(actual[c], 0);
            EXPECT_EQ(reference[c], 0);
        }
        if (retained) {
            EXPECT_EQ(actual, reference);
        }
    }
    double error = 0, signal = 0;
    for (std::size_t i = 0; i < actual.size(); ++i)
        if (i % 4 != 3) {
            error += std::abs(actual[i] - reference[i]);
            signal += reference[i];
        }
    ASSERT_GT(signal, 0);
    ::testing::Test::RecordProperty("relative_linear_radiance_error",
                                    std::format("{:.17g}", error / signal));
    EXPECT_LT(error / signal, .02);
}

TEST(VulkanRenderSession, DirectWarpMovingThinLensMatchesRotatedFlatSky) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingFlatSky(sirius::core::LensType::ThinLens, false));
}

TEST(VulkanRenderSession, DirectWarpPanoramaMatchesRotatedFlatSky) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingFlatSky(sirius::core::LensType::Equirectangular, false));
}

TEST(VulkanRenderSession, RetainedPanoramaMatchesRotatedFlatSky) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingFlatSky(sirius::core::LensType::Equirectangular, true));
}

TEST(VulkanRenderSession, DirectWarpFullFisheyeMatchesRotatedFlatSky) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingFlatSky(sirius::core::LensType::Fisheye, false));
}

TEST(VulkanRenderSession, RetainedFullFisheyeMatchesRotatedFlatSky) {
    ASSERT_NO_FATAL_FAILURE(CheckMovingFlatSky(sirius::core::LensType::Fisheye, true));
}

TEST(VulkanRenderSession, OrbitCacheSphericalTiltReplaysWithoutDeviceDispatch) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    SessionConfig scene;
    scene.backend = RenderBackend::Vulkan;
    scene.metric_id = sirius::core::MetricId::Schwarzschild;
    scene.black_hole_spin = 0;
    scene.enable_disk = false;
    scene.width = 2;
    scene.height = 1;
    scene.samples_per_pixel = 1;
    scene.write_output = false;
    auto texture = std::make_shared<StarfieldTexture>();
    scene.orbit_cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(2, 1, 1));
    DisplayBuffer display;
    display.Initialise(2, 1);
    const auto initial = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(initial) << initial.error().Description();
    EXPECT_GT(initial->camera_batches, 0u);
    const auto original = display.SnapshotFloatData();
    scene.observer_inclination = .51;
    scene.observer_azimuth = -.87;
    const auto replay = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(replay) << replay.error().Description();
    EXPECT_EQ(scene.orbit_cache->Builds(), 1u);
    EXPECT_EQ(scene.orbit_cache->Hits(), 1u);
    EXPECT_EQ(replay->queue_submissions, 0u);
    EXPECT_EQ(replay->camera_batches, 0u);
    const auto rotated = display.SnapshotFloatData();
    EXPECT_NE(original, rotated);
    const auto cache = scene.orbit_cache;
    scene.orbit_cache.reset();
    const auto direct = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(direct) << direct.error().Description();
    const auto independent = display.SnapshotFloatData();
    ASSERT_EQ(independent.size(), 8u);
    ASSERT_EQ(rotated.size(), independent.size());
    for (std::size_t i = 0; i < rotated.size(); ++i)
        EXPECT_NEAR(rotated[i], independent[i], 1e-5) << i;

    scene.orbit_cache = cache;
    scene.camera_roll_degrees = -72;
    const auto turn = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(turn) << turn.error().Description();
    EXPECT_EQ(turn->queue_submissions, 0u);
    EXPECT_EQ(turn->camera_batches, 0u);
    const auto rolled = display.SnapshotFloatData();
    EXPECT_NE(rolled, rotated);
    EXPECT_EQ(cache->Builds(), 1u);
    EXPECT_EQ(cache->Hits(), 2u);
    scene.orbit_cache.reset();
    const auto fresh = RenderVulkanToDisplay(scene, display, {}, {}, {}, texture);
    ASSERT_TRUE(fresh) << fresh.error().Description();
    const auto traced = display.SnapshotFloatData();
    ASSERT_EQ(rolled.size(), traced.size());
    for (std::size_t i = 0; i < rolled.size(); ++i) EXPECT_NEAR(rolled[i], traced[i], 1e-5) << i;
}

TEST(VulkanRenderSession, OrbitCacheSeparatesDeviceTransportFromCpuAndReusesEscapes) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    SessionConfig config;
    config.metric_id = sirius::core::MetricId::Kerr;
    config.black_hole_spin = 0.5;
    config.enable_disk = false;
    config.width = 3;
    config.height = 2;
    config.samples_per_pixel = 1;
    config.write_output = false;
    const auto cache = std::make_shared<OrbitCache>(OrbitCache::RequiredBytes(3, 2, 2));
    config.orbit_cache = cache;
    auto texture = std::make_shared<StarfieldTexture>();
    RenderSession cpu(texture);
    ASSERT_TRUE(cpu.Configure(config));
    ASSERT_EQ(cpu.Execute(), SessionState::Complete);
    ASSERT_EQ(cache->Builds(), 1u);
    config.backend = RenderBackend::Vulkan;
    DisplayBuffer display;
    display.Initialise(config.width, config.height);
    const auto initial = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
    ASSERT_TRUE(initial) << initial.error().Description();
    EXPECT_GT(initial->camera_batches, 0u);
    EXPECT_EQ(cache->Builds(), 2u);
    const auto first = display.SnapshotFloatData();
    // Promote the older CPU map, then request the device map again.
    auto host = config;
    host.backend = RenderBackend::Cpu;
    RenderSession revisit(texture);
    ASSERT_TRUE(revisit.Configure(host));
    ASSERT_EQ(revisit.Execute(), SessionState::Complete);
    EXPECT_EQ(revisit.GetDisplayBuffer().SnapshotFloatData(),
              cpu.GetDisplayBuffer().SnapshotFloatData());
    EXPECT_EQ(cache->Hits(), 1u);
    EXPECT_EQ(cache->Builds(), 2u);
    config.observer_azimuth = 0.43;
    const auto reused = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
    ASSERT_TRUE(reused) << reused.error().Description();
    EXPECT_EQ(cache->Hits(), 2u);
    EXPECT_EQ(reused->camera_batches, 0u);
    EXPECT_EQ(reused->accepted_intervals, 0u);
    EXPECT_EQ(reused->initialization_dispatches, 0);
    EXPECT_EQ(reused->queue_submissions, 0u);
    EXPECT_EQ(reused->work_tile_edge, 32);
    const auto rotated = display.SnapshotFloatData();
    EXPECT_NE(first, rotated);
    const sirius::test::ScopedTemporaryDirectory directory("sirius-vulkan-orbit");
    const auto path = (directory.path() / "sky.map").string();
    const auto index = ResolveVulkanDeviceIndex(*devices);
    ASSERT_TRUE(index);
    const auto& selected = (*devices)[*index];
    const auto missing = std::array<std::uint8_t, 16>{};
    const bool unique = selected.device_uuid != missing && selected.driver_uuid != missing &&
                        std::count_if(devices->begin(), devices->end(), [&](const auto& other) {
                            return other.device_uuid == selected.device_uuid &&
                                   other.driver_uuid == selected.driver_uuid;
                        }) == 1;
    const auto identity = OrbitCache::ResolveVulkanDevice();
    if (!unique) {
        EXPECT_FALSE(identity);
        // Some inventories lack persistent device UUIDs. They must still
        // support session-local maps and independent camera comparison.
        EXPECT_TRUE(cache->Save(path));
    } else {
        ASSERT_TRUE(identity) << identity.error().Description();
        ASSERT_FALSE(cache->Save(path));
        const auto [digest, bytes] = OrbitCache::FileIdentity(config, *identity);
        EXPECT_EQ(bytes, std::filesystem::file_size(path));
        std::string header;
        ASSERT_TRUE(std::getline(std::ifstream(path, std::ios::binary), header));
        EXPECT_EQ(digest, sirius::base::Sha256Hex(header + "\n").value());
        EXPECT_NE(digest, OrbitCache::FileIdentity(config, std::nullopt).first);
        config.orbit_cache = std::make_shared<OrbitCache>(cache->Budget());
        auto cpu_config = config;
        cpu_config.backend = RenderBackend::Cpu;
        EXPECT_TRUE(config.orbit_cache->Load(cpu_config, path));
        {
            ScopedEnvironmentVariable alternate(
                "SIRIUS_PRECISION", identity->precision == "fp32" ? "fp32-comp" : "fp32");
            EXPECT_TRUE(config.orbit_cache->Load(config, path));
        }
        ASSERT_FALSE(config.orbit_cache->Load(config, path, true));
        EXPECT_FALSE(config.orbit_cache->CanReplay(config, *identity));
        ASSERT_FALSE(config.orbit_cache->Load(config, path));
        EXPECT_TRUE(config.orbit_cache->CanReplay(config, *identity));
        auto changed = *identity;
        changed.info.driver_uuid[0] ^= 1;
        EXPECT_FALSE(config.orbit_cache->CanReplay(config, changed));
        changed = *identity;
        changed.certified_escape = !changed.certified_escape;
        EXPECT_FALSE(config.orbit_cache->CanReplay(config, changed));
        auto replay = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
        ASSERT_TRUE(replay) << replay.error().Description();
        EXPECT_EQ(display.SnapshotFloatData(), rotated);
        EXPECT_EQ(config.orbit_cache->Builds(), 0u);
        EXPECT_EQ(config.orbit_cache->Hits(), 1u);
        EXPECT_EQ(replay->initialization_dispatches, 0);
        EXPECT_EQ(replay->camera_batches, 0u);
        EXPECT_EQ(replay->accepted_intervals, 0u);
        EXPECT_EQ(replay->queue_submissions, 0u);
    }
    config.orbit_cache.reset();
    const auto direct = RenderVulkanToDisplay(config, display, {}, {}, {}, texture);
    ASSERT_TRUE(direct) << direct.error().Description();
    const auto independent = display.SnapshotFloatData();
    ASSERT_EQ(independent.size(), 24u);
    ASSERT_EQ(rotated.size(), independent.size());
    for (std::size_t i = 0; i < rotated.size(); ++i)
        EXPECT_NEAR(rotated[i], independent[i], 1e-5) << i;
}

TEST(VulkanRenderSession, FlatTextureUsesDeviceLaunchAndMatchesIntegratedMovingThinLens) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    const auto index = ResolveVulkanDeviceIndex(*devices);
    ASSERT_TRUE(index) << index.error().Description();
    const sirius::test::ScopedTemporaryDirectory directory("sirius-flat-launch");
    SessionConfig config;
    config.backend = RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0;
    config.enable_disk = false;
    config.width = 7;
    config.height = 5;
    config.samples_per_pixel = 3;
    config.camera_fov = 24;
    config.camera_beta_forward = 0.15;
    config.camera_beta_up = 0.4;
    config.camera_beta_right = -0.1;
    config.observer_azimuth = 0.72;
    config.lens_type = sirius::core::LensType::ThinLens;
    DisplayBuffer display;
    display.Initialise(config.width, config.height);
    const auto frame = RenderVulkanToDisplay(config, display);
    ASSERT_TRUE(frame) << frame.error().Description();
    ASSERT_TRUE(frame->retained_intervals);
    EXPECT_EQ(frame->retained_timing.camera_rows, 1u);
    EXPECT_EQ(frame->retained_timing.projection_capacity, 1u);
    EXPECT_EQ(frame->continuation_capacity, 1u);
    EXPECT_EQ(frame->tiles_rendered, 1);
    EXPECT_EQ(frame->camera_batches, 1u);
    EXPECT_EQ(frame->accepted_intervals, 0u);
    EXPECT_EQ(frame->retained_timing.interval_rows, 0u);
    constexpr auto camera = static_cast<std::size_t>(RetainedKernelStage::kRayCamera);
    EXPECT_EQ(frame->retained_stage_dispatches[camera], frame->band_dispatches);
    if ((*devices)[*index].kind == sirius::backend::DeviceKind::kSoftware) {
        EXPECT_EQ(frame->initialization_dispatches, 1);
        EXPECT_TRUE(frame->retained_preparation.stages[camera].header_restored);
    }

    // Force full adaptive integration for the independent reference.
    config.backend = RenderBackend::Cpu;
    config.ray_bundles = true;
    config.output_path = (directory.path() / "integrated.exr").string();
    RenderSession reference;
    ASSERT_TRUE(reference.Configure(config));
    ASSERT_EQ(reference.Execute(), SessionState::Complete) << reference.GetErrorMessage();
    const auto actual = display.SnapshotFloatData();
    const auto expected = reference.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(actual.size(), 140u);
    ASSERT_EQ(actual.size(), expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i) EXPECT_NEAR(actual[i], expected[i], 1e-6) << i;
}

TEST(VulkanRenderSession, ContinuationRendererPublishesOnlyCompleteFramesWithinActualBudget) {
    using namespace sirius::render;
    const auto devices = EnumerateVulkanDevices();
    ASSERT_TRUE(devices.has_value()) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    // Texture skies stay on the host, outside device residency.
    ScopedEnvironmentVariable budget("SIRIUS_MEMORY_BUDGET_MB", "192");
    ScopedEnvironmentVariable target("SIRIUS_DISPATCH_TARGET_MS", "250");
    SessionConfig config;
    config.backend = RenderBackend::Vulkan;
    config.metric_id = sirius::core::MetricId::Minkowski;
    config.black_hole_mass = 0.0;
    config.enable_disk = false;
    config.width = config.height = 8;
    // Require real transport work in this continuation and residency gate.
    config.ray_bundles = true;
    config.camera_fov = 40;
    config.samples_per_pixel = 4;
    config.camera_beta_forward = 0.08;
    config.camera_beta_up = 0.02;
    config.camera_beta_right = 0.01;
    config.lens_type = sirius::core::LensType::ThinLens;
    config.camera_focus_distance = 30.0f;
    DisplayBuffer display;
    display.Initialise(config.width, config.height);
    int tiles = 0;
    DisplayBuffer provisional;
    provisional.Initialise(config.width, config.height);
    std::atomic<unsigned> preview_tiles{0};
    const auto rendered = RenderVulkanToDisplay(
        config, display,
        [&](int completed, int total) {
            EXPECT_LE(completed, total);
            ++tiles;
        },
        {},
        [&](int x, int y, int width, int height, std::span<const float> rgba) {
            EXPECT_EQ(display.GetUpdateCounter(), 0U)
                << "completed-tile previews must not commit the caller display";
            EXPECT_TRUE(std::all_of(rgba.begin(), rgba.end(),
                                    [](float value) { return std::isfinite(value); }));
            EXPECT_EQ(rgba.size(), static_cast<std::size_t>(width) * height * 4);
            provisional.UpdateTile(x, y, width, height, rgba.data());
            ++preview_tiles;
        });
    ASSERT_TRUE(rendered.has_value()) << rendered.error().Description();
    EXPECT_EQ(tiles, rendered->tiles_rendered);
    ASSERT_GT(rendered->work_tile_edge, 0);
    const int edge = rendered->work_tile_edge;
    EXPECT_EQ(rendered->tiles_rendered,
              ((config.width + edge - 1) / edge) * ((config.height + edge - 1) / edge));
    EXPECT_EQ(display.GetUpdateCounter(), 1u);
    EXPECT_GT(rendered->band_dispatches, config.samples_per_pixel * 2);
    if (rendered->retained_intervals) {
        for (std::size_t stage = 1; stage < 6; ++stage)
            EXPECT_GT(rendered->retained_stage_dispatches[stage], 0);
        std::int64_t submissions = 0;
        for (const auto count : rendered->retained_stage_dispatches) submissions += count;
        EXPECT_EQ(rendered->band_dispatches, submissions);
        for (std::size_t i = 0; i < rendered->retained_stages.size(); ++i) {
            const auto& stage = rendered->retained_stages[i];
            std::uint64_t commands = 0, rows = 0;
            EXPECT_EQ(stage.command_row_counts.size(),
                      rendered->retained_timing.projection_capacity + 1);
            for (std::size_t prefix = 0; prefix < stage.command_row_counts.size(); ++prefix) {
                commands += stage.command_row_counts[prefix];
                rows += prefix * stage.command_row_counts[prefix];
            }
            EXPECT_EQ(commands, static_cast<std::uint64_t>(rendered->retained_stage_dispatches[i]));
            EXPECT_EQ(rows, stage.completion_flag_counts[0] + stage.completion_flag_counts[1] +
                                stage.completion_flag_counts[2]);
        }
    } else {
        EXPECT_GT(rendered->continuation_dispatches[0], 0);
        EXPECT_GT(rendered->continuation_dispatches[1], 0);
        EXPECT_GT(rendered->continuation_dispatches[2], 0);
        EXPECT_EQ(rendered->band_dispatches, rendered->continuation_dispatches[0] +
                                                 rendered->continuation_dispatches[1] +
                                                 rendered->continuation_dispatches[2]);
    }
    EXPECT_GT(rendered->explicit_buffer_allocation_bytes, 0u);
    EXPECT_LE(rendered->explicit_buffer_allocation_bytes, rendered->tile_plan.usable_bytes);
    EXPECT_GT(rendered->continuation_capacity, 0u);
    EXPECT_LE(rendered->maximum_dispatch_rays,
              static_cast<std::int64_t>(rendered->continuation_capacity));
    EXPECT_GT(rendered->maximum_dispatch_ms, 0.0);
    EXPECT_LE(rendered->maximum_dispatch_ms, 1000.0);
    const auto complete = display.SnapshotFloatData();
    EXPECT_GT(preview_tiles.load(), 0U);
    EXPECT_EQ(provisional.SnapshotFloatData(), complete);
    EXPECT_TRUE(std::all_of(complete.begin(), complete.end(),
                            [](float value) { return std::isfinite(value); }));
    float maximum_rgb = 0.0f;
    for (std::size_t i = 0; i < complete.size(); ++i) {
        if (i % 4 != 3) maximum_rgb = std::max(maximum_rgb, complete[i]);
    }
    EXPECT_GT(maximum_rgb, 0.0f) << "a never-executed black frame is not completion";
    RecordProperty("physical_submissions", std::to_string(rendered->band_dispatches));
    RecordProperty("advance_submissions", std::to_string(rendered->continuation_dispatches[1]));
    RecordProperty("maximum_submit_ms", std::to_string(rendered->maximum_dispatch_ms));
    RecordProperty("explicit_allocation_bytes",
                   std::to_string(rendered->explicit_buffer_allocation_bytes));
    const auto selected_index = ResolveVulkanDeviceIndex(*devices);
    ASSERT_TRUE(selected_index) << selected_index.error().Description();
    const auto& selected = (*devices)[*selected_index];
    const auto nonzero = [](const auto& uuid) {
        return std::any_of(uuid.begin(), uuid.end(), [](auto byte) { return byte != 0; });
    };
    const bool reusable_identity =
        nonzero(selected.device_uuid) && nonzero(selected.driver_uuid) &&
        std::count_if(devices->begin(), devices->end(), [&](const auto& other) {
            return other.device_uuid == selected.device_uuid &&
                   other.driver_uuid == selected.driver_uuid;
        }) == 1;
    RecordProperty("reusable_preview_identity", reusable_identity ? "1" : "0");
    const CompletedTileCallback verify_preview = [](int, int, int width, int height,
                                                    std::span<const float> rgba) {
        EXPECT_EQ(rgba.size(), static_cast<std::size_t>(width) * height * 4);
        EXPECT_TRUE(std::all_of(rgba.begin(), rgba.end(),
                                [](float value) { return std::isfinite(value); }));
    };
    const auto expect_fresh_frame_stats = [&](const VulkanRenderStats& stats) {
        EXPECT_EQ(stats.explicit_buffer_allocation_bytes,
                  rendered->explicit_buffer_allocation_bytes);
        EXPECT_LE(stats.explicit_buffer_allocation_bytes, stats.tile_plan.usable_bytes);
        EXPECT_EQ(stats.continuation_capacity, rendered->continuation_capacity);
        EXPECT_LE(stats.maximum_dispatch_ms, 1000.0);
        if (!stats.retained_intervals) return;
        // The fresh executor counts camera batches independently of the reused
        // compute owner. An accumulated physical count fails this equality.
        EXPECT_EQ(stats.retained_stage_dispatches[5], stats.camera_batches);
        for (std::size_t stage = 0; stage < stats.retained_stages.size(); ++stage)
            EXPECT_EQ(std::accumulate(stats.retained_stages[stage].command_row_counts.begin(),
                                      stats.retained_stages[stage].command_row_counts.end(),
                                      std::uint64_t{}),
                      static_cast<std::uint64_t>(stats.retained_stage_dispatches[stage]));
        if (selected.kind != sirius::backend::DeviceKind::kSoftware) return;
        EXPECT_EQ(stats.initialization_dispatches,
                  static_cast<int>(kSoftwarePreparationStages.size()));
        EXPECT_EQ(stats.retained_preparation.stages[0].attempts, 0U);
        EXPECT_EQ(stats.retained_preparation.stages[0].completed_dispatches, 0U);
        for (const auto stage : kSoftwarePreparationStages) {
            EXPECT_EQ(stats.retained_preparation.stages[stage].completed_dispatches, 1U);
            EXPECT_TRUE(stats.retained_preparation.stages[stage].header_restored);
        }
    };
    const auto created_pipeline = [](const VulkanRenderStats& stats) {
        return stats.retained_timing.pipeline_creations != 0 ||
               std::any_of(stats.retained_preparation.stages.begin(),
                           stats.retained_preparation.stages.end(),
                           [](const auto& stage) { return stage.timing.pipeline_created; });
    };
    const auto expect_reused_pipelines = [&](const VulkanRenderStats& stats) {
        if (!stats.retained_intervals || !reusable_identity) return;
        EXPECT_GT(stats.band_dispatches, 0);
        EXPECT_FALSE(created_pipeline(stats));
    };
    expect_fresh_frame_stats(*rendered);
    // The identical scene must publish identical finite radiance without
    // accumulating buffers, statistics or pipeline creation on an idle owner.
    DisplayBuffer repeated;
    repeated.Initialise(config.width, config.height);
    const auto repeat = RenderVulkanToDisplay(config, repeated, {}, {}, verify_preview);
    ASSERT_TRUE(repeat) << repeat.error().Description();
    EXPECT_EQ(repeated.GetUpdateCounter(), 1U);
    EXPECT_EQ(repeated.SnapshotFloatData(), complete);
    expect_fresh_frame_stats(*repeat);
    expect_reused_pipelines(*repeat);
    RecordProperty("repeated_initialization_seconds",
                   std::to_string(repeat->initialization_seconds));
    // Compatible residency must still upload the new camera inputs.
    auto changed_config = config;
    changed_config.camera_beta_right = -0.12;
    DisplayBuffer changed;
    changed.Initialise(config.width, config.height);
    const auto changed_frame =
        RenderVulkanToDisplay(changed_config, changed, {}, {}, verify_preview);
    ASSERT_TRUE(changed_frame) << changed_frame.error().Description();
    EXPECT_EQ(changed.GetUpdateCounter(), 1U);
    const auto changed_pixels = changed.SnapshotFloatData();
    EXPECT_NE(changed_pixels, complete);
    EXPECT_TRUE(std::all_of(changed_pixels.begin(), changed_pixels.end(),
                            [](float value) { return std::isfinite(value); }));
    expect_fresh_frame_stats(*changed_frame);
    expect_reused_pipelines(*changed_frame);
    // Cancel after actual completed-tile work. The previously committed image
    // stays intact, while joined healthy device resources can serve a new frame.
    std::atomic<unsigned> cancelled_tiles{0};
    const auto cancelled = RenderVulkanToDisplay(
        config, display, {}, [&] { return cancelled_tiles.load() != 0; },
        [&](int x, int y, int width, int height, std::span<const float> rgba) {
            verify_preview(x, y, width, height, rgba);
            ++cancelled_tiles;
        });
    EXPECT_FALSE(cancelled.has_value());
    EXPECT_GT(cancelled_tiles.load(), 0U);
    EXPECT_EQ(display.GetUpdateCounter(), 1u);
    EXPECT_EQ(display.SnapshotFloatData(), complete);
    DisplayBuffer after_cancel;
    after_cancel.Initialise(config.width, config.height);
    const auto resumed =
        RenderVulkanToDisplay(changed_config, after_cancel, {}, {}, verify_preview);
    ASSERT_TRUE(resumed) << resumed.error().Description();
    EXPECT_EQ(after_cancel.GetUpdateCounter(), 1U);
    EXPECT_EQ(after_cancel.SnapshotFloatData(), changed_pixels);
    expect_fresh_frame_stats(*resumed);
    expect_reused_pipelines(*resumed);
    RecordProperty("cancelled_completed_tiles", std::to_string(cancelled_tiles.load()));
    RecordProperty("resumed_pipeline_created", created_pipeline(*resumed) ? "1" : "0");
    {
        ScopedEnvironmentVariable insufficient("SIRIUS_MEMORY_BUDGET_MB", "0.001");
        const auto refused = RenderVulkanToDisplay(config, display);
        EXPECT_FALSE(refused.has_value());
        EXPECT_EQ(display.GetUpdateCounter(), 1u);
        EXPECT_EQ(display.SnapshotFloatData(), complete);
    }
    // An insufficient budget still retires the leased pair. A subsequent
    // normal render must recover within the original budget and
    // publish the original scene, rather than inheriting failed-frame state.
    DisplayBuffer recovered;
    recovered.Initialise(config.width, config.height);
    const auto recovery = RenderVulkanToDisplay(config, recovered, {}, {}, verify_preview);
    ASSERT_TRUE(recovery) << recovery.error().Description();
    EXPECT_EQ(recovered.GetUpdateCounter(), 1U);
    EXPECT_EQ(recovered.SnapshotFloatData(), complete);
    expect_fresh_frame_stats(*recovery);
    if (recovery->retained_intervals && reusable_identity) {
        EXPECT_TRUE(created_pipeline(*recovery));
        if (selected.kind == sirius::backend::DeviceKind::kSoftware) {
            for (const auto stage : kSoftwarePreparationStages)
                EXPECT_TRUE(recovery->retained_preparation.stages[stage].timing.pipeline_created);
        }
    }
    if (recovery->retained_intervals && selected.kind != sirius::backend::DeviceKind::kSoftware) {
        // A native render without a preview outlet keeps its fresh-owner policy,
        // even when a compatible interactive owner is idle in this process.
        DisplayBuffer headless;
        headless.Initialise(config.width, config.height);
        const auto fresh = RenderVulkanToDisplay(config, headless);
        ASSERT_TRUE(fresh) << fresh.error().Description();
        EXPECT_EQ(headless.GetUpdateCounter(), 1U);
        EXPECT_EQ(headless.SnapshotFloatData(), complete);
        expect_fresh_frame_stats(*fresh);
        EXPECT_TRUE(created_pipeline(*fresh));
    }
}

#endif  // SIRIUS_HAS_VULKAN_BACKEND

}  // namespace
