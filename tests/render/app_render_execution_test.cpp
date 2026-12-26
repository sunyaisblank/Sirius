// Render-capable CLI and progressive-viewer execution tests. These cases live
// in the rendering-only executable by construction: the application suite may
// validate parsing, projection, and fail-closed declines, but it cannot dispatch
// CPU/Vulkan work or publish a rendered frame.

#include "sirius/app/cli/render_command.h"
#include "sirius/app/config/session_config_adapter.h"
#include "sirius/app/viewer/interactive_viewer.h"

#include <gtest/gtest.h>

#include "support/scoped_environment.h"
#include "support/scoped_temporary_directory.h"
#include <nlohmann/json.hpp>
#include <tinyexr.h>

#include <fstream>

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"
#include "sirius/render/vulkan_renderer.h"
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <future>
#include <memory>
#include <thread>
#include <vector>

namespace sirius::app::test {

constexpr const char* kStopSentinel = "--stop-before-render";

// The path of a render stopped by the submission limit, from the retained
// executor to the command's exit code, on a real device. Repeated because a
// fault after device teardown can depend on timing.
TEST(RenderCommandParse, DeviceStopEndsEveryCommandWithAnError) {
#if defined(SIRIUS_HAS_VULKAN_BACKEND) && defined(SIRIUS_HAS_RETAINED_COMPUTE)
    const auto devices = backend::EnumerateVulkanDevices();
    ASSERT_TRUE(devices) << devices.error().Description();
    if (devices->empty()) GTEST_SKIP() << "no Vulkan device present";
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    const sirius::test::ScopedTemporaryDirectory directory("sirius-device-stop");
    const auto output = directory.path() / "stopped.ppm";
    const render::detail::ScopedDispatchStop stop(1e-6);
    for (int run = 0; run < 8; ++run) {
        SCOPED_TRACE(run);
        RenderCommand command;
        GlobalOptions globals;
        SiriusConfig config = SiriusConfig::Defaults();
        const int code = command.Execute(
            {"--gpu", "-m", "Kerr", "-w", "16", "-h", "16", "-s", "1", "-o", output.string()},
            globals, config);
        EXPECT_EQ(code, 1);
        EXPECT_FALSE(std::filesystem::exists(output));
    }
#else
    GTEST_SKIP() << "retained Vulkan is not built";
#endif
}

TEST(RenderCommandParse, ExplicitGpuRequestRunsVulkanWhenDevicePresent) {
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    // --gpu is wired to Vulkan: the selected device must admit retained Kerr
    // arithmetic before it can render. Enumeration alone cannot turn a factory
    // refusal into success, and an explicit request never falls back to CPU.
    bool admitted = false;
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    if (auto devices = backend::EnumerateVulkanDevices();
        devices.has_value() && !devices->empty()) {
        const auto selected = backend::ResolveVulkanDeviceIndex(*devices);
        ASSERT_TRUE(selected) << selected.error().Description();
#ifdef SIRIUS_HAS_RETAINED_COMPUTE
        admitted = true;  // Native controls or the embedded integer arithmetic.
#endif
    }
#endif
#ifdef SIRIUS_TEST_REQUIRE_VULKAN_RUNTIME
    ASSERT_TRUE(admitted) << "the required runtime profile cannot admit retained Kerr rendering";
#endif
    const auto output = std::filesystem::temp_directory_path() / "sirius_gpu_parse.ppm";
    std::filesystem::remove(output);
    const int rc = cmd.Execute(
        {"--gpu", "-m", "Kerr", "-w", "128", "-h", "128", "-s", "1", "-o", output.string()},
        globals, config);
    EXPECT_EQ(rc, admitted ? 0 : 1);
    EXPECT_EQ(config.backend.preferred, "vulkan");
    if (admitted) {
        ASSERT_TRUE(std::filesystem::exists(output));
        EXPECT_GT(std::filesystem::file_size(output), 1024u);
    } else {
        EXPECT_FALSE(std::filesystem::exists(output));
    }
    std::filesystem::remove(output);
}

TEST(RenderSessionProbe, BackendAutoPublishesCpuWithNoIcd) {
    sirius::test::ScopedEnvironmentVariable packaged_provider("SIRIUS_PACKAGED_SOFTWARE_VULKAN",
                                                              nullptr);
    sirius::test::ScopedEnvironmentVariable icd("VK_ICD_FILENAMES", "/sirius/missing-icd.json");
    sirius::test::ScopedEnvironmentVariable drivers("VK_DRIVER_FILES", "/sirius/missing-icd.json");
    sirius::test::ScopedEnvironmentVariable additional("VK_ADD_DRIVER_FILES", "");
    sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", nullptr);
    sirius::test::ScopedEnvironmentVariable precision("SIRIUS_PRECISION", "fp32");
    auto request = SiriusConfig::Defaults();
    request.metric.name = "Minkowski";
    request.metric.mass = 0;
    request.disk_enabled = false;
    request.render.samples_per_pixel = 1;
    const auto automatic = MakeSessionConfig(request);
    ASSERT_TRUE(automatic) << automatic.error().Description();
    ASSERT_EQ(automatic->backend, render::RenderBackend::Cpu);
    // Operator dimensions retain their schema bounds. This typed in-memory
    // session narrows only the publication witness to four straight flat rays.
    auto config = *automatic;
    config.width = config.height = 2;
    config.write_output = false;
    // A session without file output must not carry a path; the schema default differs.
    config.output_path = render::SessionConfig{}.output_path;
    config.enable_bloom = false;
    render::RenderSession session;
    const auto configured = session.Configure(config);
    ASSERT_TRUE(configured) << configured.error().Description();
    unsigned publications = 0;
    session.SetProgressCallback([&](float, int complete, int, double) {
        if (complete > 0) ++publications;
    });
    ASSERT_EQ(session.Execute(), render::SessionState::Complete) << session.GetErrorMessage();
    EXPECT_GT(publications, 0U);
    const auto pixels = session.GetDisplayBuffer().SnapshotFloatData();
    ASSERT_EQ(pixels.size(), 16U);
    float total_radiance = 0;
    for (unsigned pixel = 0; pixel < 4; ++pixel) {
        for (unsigned channel = 0; channel < 3; ++channel) {
            EXPECT_TRUE(std::isfinite(pixels[4 * pixel + channel]));
            EXPECT_GE(pixels[4 * pixel + channel], 0);
            total_radiance += pixels[4 * pixel + channel];
        }
        EXPECT_EQ(pixels[4 * pixel + 3], 1);
    }
    EXPECT_GT(total_radiance, 0);
}

TEST(RenderCommandParse, BackendVulkanDeclinesMetricOffTheRenderPath) {
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();

    // --backend vulkan enters the render session, which carries the registry
    // gpu_supported set. A charge metric (Reissner-Nordstrom,
    // gpu_supported=false) declines before device submission whether or not a
    // device is present, and it never falls back to CPU silently. Entering the
    // render path makes this a rendering-suite concern even without an image.
    const int rc = cmd.Execute(
        {"--backend", "vulkan", "-m", "Reissner-Nordstrom", "--no-disk", "-w", "128", "-h", "128"},
        globals, config);
    EXPECT_EQ(rc, 1);
    EXPECT_EQ(config.backend.preferred, "vulkan");
}

TEST(RenderCommandParse, ReusedCommandDoesNotRetainAnEarlierGpuRequest) {
    sirius::test::ScopedEnvironmentVariable packaged_provider("SIRIUS_PACKAGED_SOFTWARE_VULKAN",
                                                              nullptr);
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig first = SiriusConfig::Defaults();
    SiriusConfig second = SiriusConfig::Defaults();

    EXPECT_EQ(cmd.Execute({"--gpu", kStopSentinel}, globals, first), 1);
    sirius::test::ScopedEnvironmentVariable icd("VK_ICD_FILENAMES",
                                                "/sirius/intentional/missing-vulkan-icd.json");
    sirius::test::ScopedEnvironmentVariable drivers(
        "VK_DRIVER_FILES", "/sirius/intentional/missing-vulkan-driver.json");
    sirius::test::ScopedEnvironmentVariable additional_drivers("VK_ADD_DRIVER_FILES", "");
    sirius::test::ScopedEnvironmentVariable selector("SIRIUS_VULKAN_DEVICE", nullptr);
    const auto output = std::filesystem::temp_directory_path() / "sirius_reused_render_command.ppm";
    std::filesystem::remove(output);
    EXPECT_EQ(cmd.Execute({"--metric", "Minkowski", "--no-disk", "--no-bloom", "--width", "128",
                           "--height", "128", "--samples", "1", "--output", output.string()},
                          globals, second),
              0);
    EXPECT_TRUE(std::filesystem::exists(output));
    std::filesystem::remove(output);
}

TEST(RenderCommandParse, CliCpuOverridesLowerLayerVulkanBackend) {
    sirius::test::ScopedEnvironmentVariable packaged_provider("SIRIUS_PACKAGED_SOFTWARE_VULKAN",
                                                              nullptr);
    RenderCommand cmd;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    config.backend.preferred = "vulkan";

    sirius::test::ScopedEnvironmentVariable icd("VK_ICD_FILENAMES",
                                                "/sirius/intentional/missing-vulkan-icd.json");
    sirius::test::ScopedEnvironmentVariable drivers(
        "VK_DRIVER_FILES", "/sirius/intentional/missing-vulkan-driver.json");
    sirius::test::ScopedEnvironmentVariable additional_drivers("VK_ADD_DRIVER_FILES", "");

    const auto output = std::filesystem::temp_directory_path() / "sirius_cli_cpu_precedence.ppm";
    std::filesystem::remove(output);
    EXPECT_EQ(cmd.Execute({"--cpu", "--metric", "Minkowski", "--no-disk", "--no-bloom", "--width",
                           "128", "--height", "128", "--samples", "1", "--output", output.string()},
                          globals, config),
              0);
    EXPECT_EQ(config.backend.preferred, "cpu");
    EXPECT_TRUE(std::filesystem::exists(output));
    std::filesystem::remove(output);
}

TEST(ViewCommandOperational, HeadlessRefinementProducesASynchronisedFrame) {
    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 64;
    config.final_height = 64;
    config.refinement_levels = 1;
    config.samples_per_level = 1;
    config.backend = render::RenderBackend::Cpu;
    config.metric_id = core::MetricId::Schwarzschild;
    config.black_hole_spin = 0.0;
    // Keep enough independent tiles to use the CPU workers at this resolution.
    config.session_template.tile_size = 8;
    config.session_template.thread_count = 2;
    config.session_template.enable_film_finish = true;
    // Bloom and the configured film finish must match the final display pipeline.
    config.session_template.enable_bloom = true;

    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(config));
    std::atomic<unsigned> previews{0}, completed_frames{0};
    std::atomic<bool> partial_preview{false};
    std::vector<float> last_preview;
    viewer.SetPreviewCallback(
        [&](const float* data, int width, int height, std::uint64_t generation) {
            EXPECT_EQ(generation, viewer.GetPreviewGeneration());
            EXPECT_EQ(width, 64);
            EXPECT_EQ(height, 64);
            EXPECT_EQ(completed_frames.load(), 0U);
            EXPECT_FALSE(viewer.GetRefinementState().complete);
            EXPECT_TRUE(viewer.GetFrameBufferSnapshot().empty())
                << "provisional radiance must not commit the final frame owner";
            last_preview.assign(data, data + static_cast<std::size_t>(width) * height * 4);
            EXPECT_TRUE(std::all_of(last_preview.begin(), last_preview.end(),
                                    [](float value) { return std::isfinite(value); }));
            bool completed_alpha = false, unfinished_alpha = false;
            for (std::size_t alpha = 3; alpha < last_preview.size(); alpha += 4) {
                EXPECT_TRUE(last_preview[alpha] == 0 || last_preview[alpha] == 1);
                completed_alpha |= last_preview[alpha] == 1;
                unfinished_alpha |= last_preview[alpha] == 0;
            }
            if (completed_alpha && unfinished_alpha) partial_preview = true;
            ++previews;
        });
    viewer.SetFrameCallback([&](const float*, int, int) { ++completed_frames; });
    ASSERT_TRUE(viewer.Start());

    // Joint retained transport does substantially more work than the former
    // scalar preview. This bound permits a complete physical frame, including
    // sanitizer overhead; dedicated cancellation tests bound interruption.
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::minutes(30);
    while (!viewer.GetRefinementState().complete && viewer.GetLastError().empty() &&
           std::chrono::steady_clock::now() < deadline) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    const auto refinement = viewer.GetRefinementState();
    viewer.Stop();

    EXPECT_TRUE(viewer.GetLastError().empty()) << viewer.GetLastError();
    EXPECT_TRUE(refinement.complete);
    EXPECT_EQ(refinement.current_width, 64);
    EXPECT_EQ(refinement.current_height, 64);
    EXPECT_EQ(refinement.current_samples_per_pixel, 1);
    EXPECT_EQ(viewer.GetFrameBufferSnapshot().size(), 64u * 64u * 4u);
    EXPECT_GT(previews.load(), 0U);
    EXPECT_TRUE(partial_preview.load())
        << "preview must expose completed tiles while other physical tiles remain unfinished";
    EXPECT_EQ(completed_frames.load(), 1U);
    // The last complete radiance preview runs the exact configured tone/bloom/
    // grade pipeline, while its private owner never feeds back into the final.
    EXPECT_EQ(last_preview, viewer.GetFrameBufferSnapshot());
    RecordProperty("preview_scope",
                   "in-flight preview has both completed/unfinished alpha ledger; separate "
                   "owner uses configured bloom/film pipeline before final frame callback; "
                   "this is not a frame-speed gate");

    ASSERT_TRUE(viewer.Initialise(config));
    completed_frames = 0;
    std::vector<std::uint64_t> generations;
    std::promise<void> stopped;
    auto stopped_future = stopped.get_future();
    viewer.SetPreviewCallback([&](const float*, int, int, std::uint64_t generation) {
        EXPECT_EQ(generation, viewer.GetPreviewGeneration());
        EXPECT_TRUE(viewer.GetFrameBufferSnapshot().empty());
        generations.push_back(generation);
        if (generations.size() == 1) {
            viewer.Restart();
            EXPECT_NE(generation, viewer.GetPreviewGeneration());
        } else {
            EXPECT_GT(generation, generations.front());
            viewer.SetPreviewCallback({});
            viewer.Stop();  // Reentrant owner callback requests stop without self-join.
            EXPECT_NE(generation, viewer.GetPreviewGeneration());
            stopped.set_value();
        }
    });
    ASSERT_TRUE(viewer.Start());
    const bool callback_stopped =
        stopped_future.wait_for(std::chrono::minutes(30)) == std::future_status::ready;
    viewer.Stop();  // External owner joins; captures remain alive until this returns.
    EXPECT_TRUE(callback_stopped);
    ASSERT_EQ(generations.size(), 2U);
    EXPECT_EQ(completed_frames.load(), 0U);
    EXPECT_TRUE(viewer.GetFrameBufferSnapshot().empty());
    EXPECT_TRUE(viewer.GetLastError().empty()) << viewer.GetLastError();
}

TEST(ViewCommandOperational, SoleRefinementPublishesExactRequestedDimensions) {
    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 67;
    config.final_height = 65;
    config.refinement_levels = 1;
    config.samples_per_level = 1;
    config.backend = render::RenderBackend::Cpu;
    config.metric_id = core::MetricId::Schwarzschild;
    config.black_hole_spin = 0.0;
    config.observer_distance = 5.0;
    config.observer_fov = 1.0f;
    config.enable_disk = false;
    config.session_template.tile_size = 8;
    config.session_template.thread_count = 2;
    config.session_template.enable_bloom = false;

    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(config));
    std::promise<void> published;
    auto publication = published.get_future();
    int callback_width = 0;
    int callback_height = 0;
    std::vector<float> callback_pixels;
    viewer.SetFrameCallback([&](const float* data, int width, int height) {
        callback_width = width;
        callback_height = height;
        callback_pixels.assign(data, data + static_cast<std::size_t>(width) * height * 4);
        published.set_value();
    });
    ASSERT_TRUE(viewer.Start());
    const bool completed =
        publication.wait_for(std::chrono::minutes(2)) == std::future_status::ready;
    viewer.Stop();

    ASSERT_TRUE(completed) << viewer.GetLastError();
    EXPECT_TRUE(viewer.GetLastError().empty()) << viewer.GetLastError();
    const auto refinement = viewer.GetRefinementState();
    EXPECT_TRUE(refinement.complete);
    EXPECT_EQ(refinement.current_width, 67);
    EXPECT_EQ(refinement.current_height, 65);
    EXPECT_EQ(refinement.current_samples_per_pixel, 1);
    EXPECT_EQ(callback_width, 67);
    EXPECT_EQ(callback_height, 65);
    EXPECT_EQ(viewer.GetFrameWidth(), 67);
    EXPECT_EQ(viewer.GetFrameHeight(), 65);
    const auto snapshot = viewer.GetFrameBufferSnapshot();
    ASSERT_EQ(snapshot.size(), 67u * 65u * 4u);
    EXPECT_EQ(snapshot, callback_pixels);
    EXPECT_TRUE(std::all_of(snapshot.begin(), snapshot.end(),
                            [](float value) { return std::isfinite(value); }));
    for (std::size_t alpha = 3; alpha < snapshot.size(); alpha += 4)
        EXPECT_FLOAT_EQ(snapshot[alpha], 1.0f);
}

TEST(ViewCommandOperational, CommittedFrameRemainsCoherentDuringRefinementAndReinitialisation) {
    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 67;
    config.final_height = 65;
    config.refinement_levels = 2;
    config.samples_per_level = 1;
    config.backend = render::RenderBackend::Cpu;
    config.metric_id = core::MetricId::Schwarzschild;
    config.black_hole_spin = 0.0;
    config.observer_distance = 5.0;
    config.observer_fov = 1.0f;
    config.enable_disk = false;
    config.session_template.tile_size = 8;
    config.session_template.thread_count = 2;
    config.session_template.enable_bloom = false;

    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(config));
    EXPECT_TRUE(viewer.GetFrameBufferSnapshot().empty());
    EXPECT_EQ(viewer.GetFrameWidth(), 0);
    EXPECT_EQ(viewer.GetFrameHeight(), 0);
    EXPECT_FALSE(viewer.GetCompletedFrame());
    const auto initial_frame = viewer.GetFrameSnapshot();
    EXPECT_TRUE(initial_frame.pixels.empty());
    EXPECT_EQ(initial_frame.width, 0);
    EXPECT_EQ(initial_frame.height, 0);
    std::vector<float> first_frame;
    std::shared_ptr<const InteractiveViewer::FrameSnapshot> first_owner;
    unsigned completed_frames = 0;
    bool next_pass_seen = false;
    std::promise<void> interrupted;
    auto interruption = interrupted.get_future();
    viewer.SetFrameCallback([&](const float* pixels, int width, int height) {
        ++completed_frames;
        first_owner = viewer.GetCompletedFrame();
        ASSERT_TRUE(first_owner);
        EXPECT_EQ(first_owner->pixels.data(), pixels);
        EXPECT_EQ(width, 64);
        EXPECT_EQ(height, 64);
        first_frame.assign(pixels, pixels + static_cast<std::size_t>(width) * height * 4);
        EXPECT_EQ(viewer.GetFrameBufferSnapshot(), first_frame);
        EXPECT_EQ(viewer.GetFrameWidth(), 64);
        EXPECT_EQ(viewer.GetFrameHeight(), 64);
        const auto frame = viewer.GetFrameSnapshot();
        EXPECT_EQ(frame.pixels, first_frame);
        EXPECT_EQ(frame.width, width);
        EXPECT_EQ(frame.height, height);
    });
    viewer.SetPreviewCallback([&](const float*, int width, int height, std::uint64_t generation) {
        if (width != 67 || height != 65 || next_pass_seen) return;
        next_pass_seen = true;
        EXPECT_EQ(generation, viewer.GetPreviewGeneration());
        EXPECT_EQ(completed_frames, 1U);
        const auto active_pass = viewer.GetRefinementState();
        EXPECT_EQ(active_pass.current_width, 67);
        EXPECT_EQ(active_pass.current_height, 65);
        EXPECT_EQ(viewer.GetFrameBufferSnapshot(), first_frame);
        EXPECT_EQ(viewer.GetFrameWidth(), 64);
        EXPECT_EQ(viewer.GetFrameHeight(), 64);
        const auto frame = viewer.GetFrameSnapshot();
        EXPECT_EQ(frame.pixels, first_frame);
        EXPECT_EQ(frame.width, 64);
        EXPECT_EQ(frame.height, 64);
        // A provisional next-pass image must not relabel the completed owner.
        viewer.Stop();
        EXPECT_NE(generation, viewer.GetPreviewGeneration());
        interrupted.set_value();
    });
    ASSERT_TRUE(viewer.Start());
    const bool stopped =
        interruption.wait_for(std::chrono::minutes(2)) == std::future_status::ready;
    viewer.Stop();  // Join before accessing captures or starting a new epoch.

    ASSERT_TRUE(stopped) << viewer.GetLastError();
    EXPECT_TRUE(viewer.GetLastError().empty()) << viewer.GetLastError();
    EXPECT_TRUE(next_pass_seen);
    EXPECT_EQ(completed_frames, 1U);
    ASSERT_EQ(first_frame.size(), 64U * 64U * 4U);
    EXPECT_TRUE(std::all_of(first_frame.begin(), first_frame.end(),
                            [](float value) { return std::isfinite(value); }));
    for (std::size_t alpha = 3; alpha < first_frame.size(); alpha += 4)
        EXPECT_FLOAT_EQ(first_frame[alpha], 1.0f);
    ASSERT_TRUE(first_owner);
    EXPECT_EQ(viewer.GetCompletedFrame(), first_owner);
    const auto saved_frame = viewer.GetFrameSnapshot();
    EXPECT_EQ(saved_frame.pixels, first_frame);
    EXPECT_EQ(saved_frame.width, 64);
    EXPECT_EQ(saved_frame.height, 64);
    EXPECT_EQ(viewer.GetFrameWidth(), 64);
    EXPECT_EQ(viewer.GetFrameHeight(), 64);

    ASSERT_TRUE(viewer.Initialise(config));
    EXPECT_TRUE(viewer.GetFrameBufferSnapshot().empty());
    EXPECT_EQ(viewer.GetFrameWidth(), 0);
    EXPECT_EQ(viewer.GetFrameHeight(), 0);
    const auto reset_frame = viewer.GetFrameSnapshot();
    EXPECT_TRUE(reset_frame.pixels.empty());
    EXPECT_EQ(reset_frame.width, 0);
    EXPECT_EQ(reset_frame.height, 0);
    EXPECT_FALSE(viewer.GetCompletedFrame());
    EXPECT_EQ(first_owner->pixels, first_frame);
    EXPECT_EQ(saved_frame.pixels, first_frame);
    EXPECT_EQ(saved_frame.width, 64);
    EXPECT_EQ(saved_frame.height, 64);
}

TEST(ViewCommandOperational, VulkanRefinementPublishesProgressiveFrames) {
#ifndef SIRIUS_HAS_VULKAN_BACKEND
    GTEST_SKIP() << "Vulkan backend was not compiled";
#else
    const auto devices = backend::EnumerateVulkanDevices();
    if (!devices || devices->empty()) {
        GTEST_SKIP() << "no Vulkan device present";
    }

    ViewerConfig config;
    config.preview_width = 64;
    config.preview_height = 64;
    config.final_width = 96;
    config.final_height = 64;
    config.refinement_levels = 2;
    config.samples_per_level = 1;
    config.backend = render::RenderBackend::Vulkan;
    config.metric_id = core::MetricId::Schwarzschild;
    config.black_hole_spin = 0.0;
    config.enable_disk = false;

    std::atomic<int> frame_count = 0;
    std::atomic<int> final_width = 0;
    std::atomic<int> final_height = 0;
    InteractiveViewer viewer;
    ASSERT_TRUE(viewer.Initialise(config));
    viewer.SetFrameCallback([&](const float* data, int width, int height) {
        if (data != nullptr) {
            final_width = width;
            final_height = height;
            ++frame_count;
        }
    });
    ASSERT_TRUE(viewer.Start());

    // Both frames use joint retained transport. On Dozen the interval work
    // dominates the old scalar preview's shader-translation cost. This bound
    // permits complete physical frames; cancellation has separate interval-
    // and session-level checks, and throughput needs native qualification.
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::hours(6);
    while (!viewer.GetRefinementState().complete && viewer.GetLastError().empty() &&
           std::chrono::steady_clock::now() < deadline) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    const auto refinement = viewer.GetRefinementState();
    viewer.Stop();

    EXPECT_TRUE(viewer.GetLastError().empty()) << viewer.GetLastError();
    EXPECT_TRUE(refinement.complete);
    EXPECT_EQ(refinement.current_width, 96);
    EXPECT_EQ(refinement.current_height, 64);
    EXPECT_GE(frame_count.load(), 2);
    EXPECT_EQ(final_width.load(), 96);
    EXPECT_EQ(final_height.load(), 64);
    EXPECT_EQ(viewer.GetFrameBufferSnapshot().size(), 96u * 64u * 4u);
#endif
}

}  // namespace sirius::app::test

namespace sirius::app::test {

TEST(RenderCommandParse, SequencePlanPricesOrbitWithoutPublishingFrames) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-plan");
    const auto program = dir.path() / "program.json";
    std::ofstream(program) << R"({"fps":24,"shots":[
        {"name":"orbit","frames":3,"shutter":{"angle":180,"samples":4},
         "tracks":{"azimuth":[[0,0],[2,60]]}},
        {"name":"cut","frames":2,"tracks":{"fov":[[0,33]]}}]})";
    RenderCommand command;
    GlobalOptions globals;
    globals.json_output = true;
    auto plan = [&](std::vector<std::string> args) {
        auto config = SiriusConfig::Defaults();
        args.insert(args.begin(), {"--cpu", "-m", "Kerr", "-w", "1920", "-h", "1080", "-s", "4",
                                   "--sequence", program.string(), "--plan-sequence", "-o",
                                   (dir.path() / "test-{frame}.png").string()});
        testing::internal::CaptureStdout();
        const int rc = command.Execute(args, globals, config);
        const auto output = testing::internal::GetCapturedStdout();
        const auto report = nlohmann::json::parse(output);
        EXPECT_EQ(rc == 0, report.at("success").get<bool>());
        return report;
    };
    const auto full = plan({});
    EXPECT_EQ(full.at("state"), "Planned");
    EXPECT_EQ(full.at("camera_poses"), 12);
    EXPECT_EQ(full.at("shutter_frames"), 3);
    EXPECT_EQ(full.at("batched_shutter_frames"), 0);
    EXPECT_EQ(full.at("shutter_accumulator_bytes"), 49766400);
    const auto& cache = full.at("orbit_cache");
    EXPECT_EQ(cache.at("minimum_mib"), 317);
    EXPECT_EQ(cache.at("map_bytes"), 331776000);
    EXPECT_EQ(cache.at("builds_if_enabled"), 2);
    EXPECT_EQ(cache.at("hits_if_enabled"), 10);
    EXPECT_EQ(cache.at("enabled"), false);
    EXPECT_EQ(plan({"--orbit-cache-mib", "316"}).at("success"), false);
    const auto one = plan({"--orbit-cache-mib", "317", "--frames", "1", "2"});
    EXPECT_EQ(one.at("camera_poses"), 4);
    EXPECT_EQ(one.at("batched_shutter_frames"), 1);
    EXPECT_EQ(one.at("shutter_accumulator_bytes"), 0);
    EXPECT_EQ(one.at("orbit_cache").at("hits_if_enabled"), 3);
    EXPECT_EQ(one.at("orbit_cache").at("enabled"), true);
    const auto file = (dir.path() / "test.map").string();
    EXPECT_FALSE(plan({"--orbit-map-out", file}).at("success").get<bool>());
    EXPECT_FALSE(
        plan({"--orbit-cache-mib", "317", "--orbit-map-out", file}).at("success").get<bool>());
    const auto exporting =
        plan({"--orbit-cache-mib", "317", "--orbit-map-out", file, "--shot", "orbit"});
    EXPECT_EQ(exporting.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_FALSE(std::filesystem::exists(file));
    EXPECT_FALSE(plan({"--orbit-cache-mib", "317", "--orbit-map-in", file, "--shot", "orbit"})
                     .at("success")
                     .get<bool>());
    EXPECT_FALSE(plan({"--orbit-cache-mib", "317", "--orbit-map-out",
                       (dir.path() / "test-00000001.png").string(), "--shot", "orbit"})
                     .at("success")
                     .get<bool>());
    EXPECT_FALSE(
        plan({"--orbit-cache-mib", "317", "--orbit-map-out", program.string(), "--shot", "orbit"})
            .at("success")
            .get<bool>());
    EXPECT_FALSE(plan({"--backend", "auto", "--orbit-cache-mib", "317", "--orbit-map-out", file,
                       "--shot", "orbit"})
                     .at("success")
                     .get<bool>());
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto device = render::OrbitCache::ResolveVulkanDevice();
    const auto gpu =
        plan({"--gpu", "--orbit-cache-mib", "317", "--orbit-map-out", file, "--shot", "orbit"});
    EXPECT_EQ(gpu.at("success"), device.has_value());
    if (device) {
        EXPECT_EQ(gpu.at("orbit_cache").at("builds_if_enabled"), 1);
    }
    EXPECT_FALSE(std::filesystem::exists(file));
#endif
    const auto cut = plan({"--shot", "cut"});
    EXPECT_EQ(cut.at("camera_poses"), 2);
    EXPECT_EQ(cut.at("orbit_cache").at("builds_if_enabled"), 1);

    std::ofstream(program) << R"({"fps":24,"shots":[
        {"name":"start","frames":1,"tracks":{"azimuth":[[0,0]]}},
        {"name":"spin","frames":1,"spin":0.9,"tracks":{"azimuth":[[0,0]]}},
        {"name":"mass","frames":1,"mass":2,"tracks":{"azimuth":[[0,0]]}},
        {"name":"outer","frames":1,"diskOuterM":48,"tracks":{"azimuth":[[0,0]]}},
        {"name":"return","frames":1,"tracks":{"azimuth":[[0,0]]}}]})";
    const auto cuts = plan({"-a", "0", "--map-runs", "--adaptive-orbit-mib", "1266"});
    ASSERT_TRUE(cuts.at("success").get<bool>()) << cuts.dump();
    EXPECT_EQ(cuts.at("orbit_cache").at("builds_if_enabled"), 4);
    EXPECT_EQ(cuts.at("orbit_cache").at("hits_if_enabled"), 1);
    const auto& identities = cuts.at("map_runs");
    ASSERT_EQ(identities.size(), 5u);
    EXPECT_EQ(identities[0], identities[4]);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < i; ++j) EXPECT_NE(identities[i][1], identities[j][1]);
    }
    const auto mixed = plan({"-a", "0", "--no-disk", "--frames", "0", "3"});
    EXPECT_EQ(mixed.at("orbit_cache").at("symmetry"), "mixed");
    EXPECT_FALSE(
        plan({"--orbit-cache-mib", "1266", "--orbit-map-out", file}).at("success").get<bool>());
    std::ofstream(program) << R"({"fps":24,"diskSpot":{"radiusM":4,"radialSigmaM":1,
        "angularSigmaDegrees":20,"initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":1},
        "shots":[{"name":"fast","spin":0.9,"frames":1,"tracks":{"azimuth":[[0,0]]}},
                 {"name":"slow","spin":0,"frames":1,"tracks":{"azimuth":[[0,0]]}}]})";
    EXPECT_TRUE(plan({"--shot", "fast"}).at("success").get<bool>());
    EXPECT_FALSE(plan({}).at("success").get<bool>());

    std::ofstream(program) << R"({"fps":24,"shots":[
        {"name":"steady","frames":1,"tracks":{"azimuth":[[0,0]]}},
        {"name":"flare","frames":1,"tracks":{"azimuth":[[0,0]]},
         "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":20,
                     "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":1}},
        {"name":"after","frames":1,"tracks":{"azimuth":[[0,0]]}}]})";
    const auto relit = plan({"--orbit-cache-mib", "317", "--map-runs"});
    EXPECT_EQ(relit.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_EQ(relit.at("orbit_cache").at("hits_if_enabled"), 2);
    ASSERT_EQ(relit.at("map_runs").size(), 1u);
    for (const auto* name : {"steady", "flare", "after"}) {
        const auto only = plan({"--orbit-cache-mib", "317", "--map-runs", "--shot", name});
        EXPECT_EQ(only.at("map_runs")[0][1], relit.at("map_runs")[0][1]);
    }

    // An uncached readout shades only its own rows. Each distinct field of
    // view would instead need an entire map if caching were enabled.
    std::ofstream(program) << R"({"fps":24,"frames":3,
        "shutter":{"angle":90,"samples":2,"bands":3,"readoutFrames":-0.75},
        "tracks":{"fov":[[0,40],[2,65]]}})";
    const auto scan = plan({"--frames", "1", "2", "--pose-runs"});
    EXPECT_EQ(scan.at("rolling_shutter_frames"), 1);
    EXPECT_EQ(scan.at("camera_poses"), 6);
    EXPECT_EQ(scan.at("shutter_accumulator_bytes"), 1920 * 360 * 24);
    EXPECT_EQ(scan.at("pose_runs"), nlohmann::json::parse("[[1,6]]"));
    EXPECT_EQ(scan.at("row_pose_runs"), nlohmann::json::parse("[[1,2]]"));
    EXPECT_EQ(scan.at("total_samples_per_pixel"), 8);
    EXPECT_EQ(scan.at("orbit_cache").at("traced_samples_per_pixel_if_enabled"), 24);
    std::ofstream(program) << R"({"fps":24,"frames":3,
        "shutter":{"angle":0,"samples":1,"bands":1081,"readoutFrames":1},
        "tracks":{"fov":[[0,40],[2,65]]}})";
    EXPECT_FALSE(plan({}).at("success").get<bool>());

    std::ofstream(program) << R"({"fps":24,"frames":5,"shutter":{"angle":90,"samples":8},
        "tracks":{"azimuth":[[0,0],[4,40]],"shutterAngle":[[0,0],[2,360],[4,0]],
                  "shutterSamples":[[0,2],[2,4]]}})";
    const auto ramp = plan({"--orbit-cache-mib", "317"});
    EXPECT_EQ(ramp.at("camera_poses"), 12);
    EXPECT_EQ(ramp.at("shutter_frames"), 3);
    EXPECT_EQ(ramp.at("batched_shutter_frames"), 3);
    EXPECT_EQ(ramp.at("orbit_cache").at("hits_if_enabled"), 11);
    EXPECT_FALSE(ramp.contains("pose_runs"));
    const auto runs = plan({"--pose-runs"});
    EXPECT_EQ(runs.at("pose_runs"), nlohmann::json::parse("[[1,1],[1,2],[2,4],[1,1]]"));
    EXPECT_EQ(plan({"--pose-runs", "--frames", "2", "4"}).at("pose_runs"),
              nlohmann::json::parse("[[2,4]]"));
    EXPECT_FALSE(plan({"--pose-runs", "--pose-runs"}).at("success").get<bool>());
    const auto sharp = plan({"--frames", "4", "5"});
    EXPECT_EQ(sharp.at("camera_poses"), 1);
    EXPECT_EQ(sharp.at("shutter_frames"), 0);
    EXPECT_FALSE(sharp.contains("pose_runs"));
    std::ofstream(program) << R"({"fps":24,"frames":4,"shutter":{"angle":180,"samples":16},
        "tracks":{"azimuth":[[0,0,"hold"],[2,45]]}})";
    const auto held = plan({"--pose-runs"});
    EXPECT_EQ(held.at("pose_runs"), nlohmann::json::parse("[[2,1],[1,2],[1,1]]"));
    EXPECT_EQ(held.at("camera_poses"), 5);

    std::ofstream(program) << R"({"fps":24,"frames":6,"shutter":{"angle":180,"samples":4},
        "tracks":{"sceneFrame":[[0,0],[1,8],[4,8],[5,0]],"azimuth":[[0,0],[8,80]]}})";
    const auto scene_clock = plan({"--pose-runs", "--orbit-cache-mib", "317"});
    EXPECT_EQ(scene_clock.at("pose_runs"), nlohmann::json::parse("[[2,3],[2,1],[2,3]]"));
    EXPECT_EQ(scene_clock.at("camera_poses"), 14);
    EXPECT_EQ(scene_clock.at("orbit_cache").at("hits_if_enabled"), 13);
    EXPECT_EQ(plan({"--pose-runs", "--frames", "2", "5"}).at("pose_runs"),
              nlohmann::json::parse("[[2,1],[1,3]]"));

    // Independent camera movement during a scene hold still needs distinct poses.
    std::ofstream(program) << R"({"fps":24,"frames":6,"shutter":{"angle":180,"samples":4},
        "tracks":{"sceneFrame":[[0,8]],"cameraFrame":[[0,0],[1,8],[4,8],[5,0]],
        "gradeFrame":[[0,0],[5,10]],"exposure":[[0,1],[10,2]],"azimuth":[[0,0],[8,80]]}})";
    const auto camera_clock = plan({"--pose-runs", "--orbit-cache-mib", "317"});
    EXPECT_EQ(camera_clock.at("pose_runs"), scene_clock.at("pose_runs"));
    EXPECT_EQ(camera_clock.at("orbit_cache"), scene_clock.at("orbit_cache"));

    std::ofstream(program) << R"({"fps":24,"frames":4,"shutter":{"angle":180,"samples":2},
        "tracks":{"azimuth":[[0,0],[3,30]],"samplesPerPixel":[[0,1],[1,4],[3,1]]}})";
    const auto varying = plan({"--pose-runs", "--orbit-cache-mib", "317"});
    EXPECT_EQ(varying.at("spatial_runs"), nlohmann::json::parse("[[1,1],[2,4],[1,1]]"));
    EXPECT_EQ(varying.at("pose_runs"), nlohmann::json::parse("[[4,2]]"));
    EXPECT_EQ(varying.at("total_samples_per_pixel"), 20);
    EXPECT_EQ(varying.at("orbit_cache").at("builds_if_enabled"), 3);
    EXPECT_EQ(varying.at("orbit_cache").at("traced_samples_per_pixel_if_enabled"), 6);
    EXPECT_EQ(varying.at("orbit_cache").at("hits_if_enabled"), 5);
    EXPECT_EQ(varying.at("orbit_cache").at("peak_map_bytes_if_enabled"), 331776000);
    const auto files = plan({"--map-runs", "--orbit-cache-mib", "317"}).at("map_runs");
    ASSERT_EQ(files.size(), 3u);
    EXPECT_EQ(files[0], files[2]);
    EXPECT_EQ(files[0][0], 1);
    EXPECT_EQ(files[1][0], 2);
    EXPECT_EQ(files[0][1].get<std::string>().size(), 64u);
    EXPECT_NE(files[0][1], files[1][1]);
    EXPECT_GT(files[1][2].get<std::uint64_t>(), 331776000u);
    EXPECT_FALSE(plan({"--map-runs"}).at("success").get<bool>());
    EXPECT_FALSE(
        plan({"--map-runs", "--orbit-cache-mib", "317", "--map-runs"}).at("success").get<bool>());
    const auto adaptive = plan({"--pose-runs", "--map-runs", "--adaptive-orbit-mib", "80"});
    const auto& limited = adaptive.at("orbit_cache");
    EXPECT_EQ(limited.at("direct_frames"), 2);
    EXPECT_EQ(limited.at("direct_poses"), 4);
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    const auto device_stream = plan({"--gpu", "--pose-runs", "--adaptive-orbit-mib", "80"});
    ASSERT_TRUE(device_stream.at("success").get<bool>()) << device_stream.dump();
    EXPECT_EQ(device_stream.at("orbit_cache"), limited);
    EXPECT_EQ(device_stream.at("trace_pose_runs"), adaptive.at("trace_pose_runs"));
    EXPECT_EQ(device_stream.at("shutter_accumulator_bytes"), 0);
#endif
    EXPECT_EQ(limited.at("streamed_frames"), 2);
    EXPECT_EQ(limited.at("streamed_event_bytes_per_worker"), 160);
    EXPECT_EQ(adaptive.at("trace_pose_runs"), nlohmann::json::parse("[[1,2],[2,1],[1,2]]"));
    EXPECT_EQ(limited.at("direct_samples_per_pixel"), 8);
    EXPECT_EQ(limited.at("traced_samples_per_pixel_if_enabled"), 9);
    EXPECT_EQ(limited.at("peak_map_bytes_if_enabled"), 82944000);
    EXPECT_EQ(limited.at("builds_if_enabled"), 1);
    EXPECT_EQ(limited.at("hits_if_enabled"), 3);
    EXPECT_EQ(adaptive.at("batched_shutter_frames"), 4);
    EXPECT_EQ(adaptive.at("shutter_accumulator_bytes"), 0);
    const auto& routes = adaptive.at("map_runs");
    ASSERT_EQ(routes.size(), 3u);
    EXPECT_EQ(routes[0], files[0]);
    EXPECT_EQ(routes[1], nlohmann::json::parse(R"([2,"",0])"));
    EXPECT_EQ(routes[2], files[2]);
    // A selected range may begin with an oversized exposure.
    const auto direct = plan({"--adaptive-orbit-mib", "80", "--frames", "1", "3", "--map-runs"});
    EXPECT_EQ(direct.at("orbit_cache").at("builds_if_enabled"), 0);
    EXPECT_EQ(direct.at("orbit_cache").at("peak_map_bytes_if_enabled"), 0);
    EXPECT_EQ(direct.at("orbit_cache").at("hits_if_enabled"), 0);
    EXPECT_EQ(direct.at("map_runs"), nlohmann::json::parse(R"([[2,"",0]])"));
    EXPECT_FALSE(
        plan({"--adaptive-orbit-mib", "80", "--orbit-map-out", file}).at("success").get<bool>());
    EXPECT_FALSE(
        plan({"--adaptive-orbit-mib", "80", "--orbit-cache-mib", "317"}).at("success").get<bool>());
    const auto roomy = plan({"--orbit-cache-mib", "396"});
    EXPECT_EQ(roomy.at("orbit_cache").at("minimum_mib"), 317);
    EXPECT_EQ(roomy.at("orbit_cache").at("peak_map_bytes_if_enabled"), 414720000);
    EXPECT_EQ(roomy.at("orbit_cache").at("builds_if_enabled"), 2);
    EXPECT_EQ(roomy.at("orbit_cache").at("hits_if_enabled"), 6);
    EXPECT_EQ(roomy.at("orbit_cache").at("traced_samples_per_pixel_if_enabled"), 5);
    EXPECT_EQ(plan({"--orbit-cache-mib", "395"}).at("orbit_cache").at("builds_if_enabled"), 3);
    EXPECT_FALSE(
        plan({"--orbit-cache-mib", "396", "--orbit-map-out", file}).at("success").get<bool>());
    EXPECT_EQ(varying.at("orbit_cache").at("minimum_mib"), 317);
    EXPECT_FALSE(plan({"--orbit-cache-mib", "80"}).at("success").get<bool>());
    EXPECT_FALSE(
        plan({"--orbit-cache-mib", "317", "--orbit-map-out", file}).at("success").get<bool>());
    const auto slice =
        plan({"--frames", "3", "4", "--orbit-cache-mib", "80", "--orbit-map-out", file});
    EXPECT_EQ(slice.at("orbit_cache").at("minimum_mib"), 80);
    EXPECT_EQ(slice.at("total_samples_per_pixel"), 2);
    EXPECT_FALSE(slice.contains("spatial_runs"));

    std::ofstream(program) << R"({"fps":24,"frames":3,"shutter":{"angle":360,"samples":2},
        "tracks":{"diskTemperature":[[0,2500],[2,9000]]}})";
    const auto thermal = plan({"--map-runs", "--orbit-cache-mib", "317"});
    EXPECT_EQ(thermal.at("camera_poses"), 6);
    EXPECT_EQ(thermal.at("batched_shutter_frames"), 3);
    EXPECT_EQ(thermal.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_EQ(thermal.at("map_runs").size(), 1u);
    EXPECT_FALSE(plan({"--no-disk"}).at("success").get<bool>());
    const auto heated = plan({"--volumetric", "--map-runs", "--orbit-cache-mib", "443"});
    EXPECT_EQ(heated.at("orbit_cache").at("builds_if_enabled"), 6);
    EXPECT_EQ(heated.at("batched_shutter_frames"), 0);
    EXPECT_EQ(heated.at("map_runs"), nlohmann::json::parse(R"([[3,"",0]])"));
    std::ofstream(program) << R"({"fps":24,"frames":3,
        "tracks":{"tauMidplane":[[0,1],[1,3],[2,1]]}})";
    EXPECT_FALSE(plan({}).at("success").get<bool>());
    const auto layers = plan({"--volumetric", "--map-runs", "--orbit-cache-mib", "886"});
    EXPECT_EQ(layers.at("orbit_cache").at("builds_if_enabled"), 2);
    EXPECT_EQ(layers.at("orbit_cache").at("hits_if_enabled"), 1);
    const auto& layer_runs = layers.at("map_runs");
    ASSERT_EQ(layer_runs.size(), 3u);
    EXPECT_NE(layer_runs[0][1], layer_runs[1][1]);
    EXPECT_EQ(layer_runs[0][1], layer_runs[2][1]);
    EXPECT_FALSE(plan({"--volumetric", "--orbit-cache-mib", "886", "--orbit-map-out", file})
                     .at("success")
                     .get<bool>());
    std::ofstream(program) << R"({"fps":24,"frames":2,"shutter":{"angle":360,"samples":2},
        "tracks":{"hOverR":[[0,0.1,["bezier",1,1]],[1,0.1]]}})";
    EXPECT_FALSE(plan({"--volumetric"}).at("success").get<bool>());

    std::ofstream(program) << R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":4},
        "tracks":{"fov":[[0,40],[2,65]]}})";
    const auto zoom = plan({"--orbit-cache-mib", "317"});
    EXPECT_EQ(plan({"--map-runs", "--orbit-cache-mib", "317"}).at("map_runs"),
              nlohmann::json::parse(R"([[3,"",0]])"));
    const auto moving = plan({"--adaptive-orbit-mib", "317", "--map-runs"});
    EXPECT_EQ(moving.at("orbit_cache").at("direct_frames"), 3);
    EXPECT_EQ(moving.at("orbit_cache").at("builds_if_enabled"), 0);
    EXPECT_EQ(moving.at("orbit_cache").at("traced_samples_per_pixel_if_enabled"),
              moving.at("total_samples_per_pixel"));
    EXPECT_EQ(zoom.at("batched_shutter_frames"), 0);
    EXPECT_EQ(zoom.at("shutter_accumulator_bytes"), 49766400);

    std::ofstream(program) << R"({"fps":24,"frames":3,
        "shutter":{"angle":300,"samples":8,"bands":3,"readoutFrames":-0.2},
        "tracks":{"fov":[[0,45,"hold"],[1,48],[2,48]],"azimuth":[[0,15],[2,70]]}})";
    const auto grouped =
        plan({"--adaptive-orbit-mib", "317", "--frames", "1", "2", "--map-runs", "--pose-runs"});
    EXPECT_EQ(grouped.at("orbit_cache").at("grouped_frames"), 1);
    EXPECT_EQ(grouped.at("orbit_cache").at("streamed_frames"), 1);
    EXPECT_EQ(grouped.at("orbit_cache").at("traced_samples_per_pixel_if_enabled"), 8);
    EXPECT_EQ(grouped.at("total_samples_per_pixel"), 32);
    EXPECT_EQ(grouped.at("trace_pose_runs"), nlohmann::json::parse("[[1,2]]"));
    EXPECT_EQ(grouped.at("map_runs"), nlohmann::json::parse(R"([[1,"",0]])"));
    EXPECT_EQ(grouped.at("shutter_accumulator_bytes"), 1920 * 360 * 24);
    EXPECT_EQ(grouped.at("batched_shutter_frames"), 0);

    std::ofstream(program) << R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":4},
        "tracks":{"inclination":[[0,35],[2,145]],"azimuth":[[0,0],[2,60]]}})";
    const auto sphere =
        plan({"-a", "0", "--no-disk", "--orbit-cache-mib", "317", "--orbit-map-out", file});
    EXPECT_EQ(sphere.at("orbit_cache").at("symmetry"), "spherical");
    EXPECT_EQ(sphere.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_EQ(sphere.at("orbit_cache").at("hits_if_enabled"), 9);
    EXPECT_EQ(sphere.at("batched_shutter_frames"), 3);
    EXPECT_EQ(sphere.at("shutter_accumulator_bytes"), 0);
    for (const auto& sky :
         {plan({"-m", "Morris-Thorne", "--throat-radius", "5", "--wormhole-topology", "TwoSheet",
                "--no-disk", "--orbit-cache-mib", "317"}),
          plan({"-m", "Reissner-Nordstrom", "--charge", ".8", "--no-disk"}),
          plan({"-m", "Kerr-Newman", "--charge", ".6", "--no-disk"}),
          plan({"-m", "de-Sitter", "--lambda", ".0001", "--no-disk"}),
          plan({"-m", "Schwarzschild-de-Sitter", "--lambda", ".0001", "--no-disk"})}) {
        ASSERT_TRUE(sky.at("success").get<bool>()) << sky.dump();
        EXPECT_EQ(sky.at("orbit_cache").at("symmetry"), "spherical");
        EXPECT_EQ(sky.at("orbit_cache").at("builds_if_enabled"), 1);
    }
    EXPECT_FALSE(plan({"--charge", ".1", "--no-disk"}).at("success").get<bool>());
    EXPECT_FALSE(
        plan({"-m", "de-Sitter", "--lambda", "-.1", "--no-disk"}).at("success").get<bool>());
    EXPECT_FALSE(plan({"-m", "Kerr-Newman", "--charge", ".9", "-a", ".9", "--no-disk"})
                     .at("success")
                     .get<bool>());
    for (const auto& axial :
         {plan({"-a", "0"}), plan({"-a", ".9", "--no-disk"}),
          plan({"-m", "Kerr-Newman", "--charge", ".6", "-a", ".4", "--no-disk"})}) {
        EXPECT_EQ(axial.at("orbit_cache").at("symmetry"), "axial");
        EXPECT_EQ(axial.at("orbit_cache").at("builds_if_enabled"), 10);
    }

    std::ofstream(program) << R"({"fps":24,"frames":8,
        "diskSpot":{"radiusM":6,"radialSigmaM":1,"angularSigmaDegrees":15,
                    "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":1},
        "shutter":{"samples":4,"angle":180},"tracks":{"azimuth":[[0,0]]}})";
    const auto spot = plan({"-a", "0.9", "--frames", "4", "6"});
    EXPECT_EQ(spot.at("camera_poses"), 8);
    EXPECT_EQ(spot.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_EQ(spot.at("orbit_cache").at("hits_if_enabled"), 7);
    EXPECT_EQ(plan({"-a", "0.9", "--no-disk"}).at("success"), false);
    EXPECT_EQ(plan({"-a", "0"}).at("success"), false);
    EXPECT_EQ(plan({"-a", "0.9", "--volumetric"}).at("success"), false);
    // Frozen disk time coalesces identical poses. Reverse playback keeps
    // the distinct arrival times on the same transfer map.
    std::ofstream(program) << R"({"fps":24,"frames":8,
        "diskSpot":{"radiusM":6,"radialSigmaM":1,"angularSigmaDegrees":15,
                    "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":1},
        "shutter":{"samples":4,"angle":180},"tracks":{"diskFrame":[[0,8],[3,2],[7,2]]}})";
    const auto retimed = plan({"-a", "0.9", "--orbit-cache-mib", "317", "--frames", "2", "5"});
    EXPECT_EQ(retimed.at("camera_poses"), 4 + 3 + 1);
    EXPECT_EQ(retimed.at("orbit_cache").at("builds_if_enabled"), 1);
    EXPECT_EQ(retimed.at("batched_shutter_frames"), 3);
    EXPECT_EQ(std::distance(std::filesystem::directory_iterator(dir.path()),
                            std::filesystem::directory_iterator{}),
              1);
}

TEST(RenderCommandParse, SequenceNamedShotMatchesCrossCutRangeWithoutBleed) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-cuts");
    const auto program = dir.path() / "cuts.json";
    RenderCommand command;
    GlobalOptions globals;
    auto run = [&](const std::string& prefix, std::vector<std::string> args) {
        auto config = SiriusConfig::Defaults();
        args.insert(args.begin(), {"--cpu", "-m", "Minkowski", "--no-disk", "-w", "128", "-h",
                                   "128", "-s", "1", "--sequence", program.string(), "-o",
                                   (dir.path() / (prefix + "-{frame}.png")).string()});
        return command.Execute(args, globals, config);
    };
    auto read = [&](const char* file) {
        std::ifstream input(dir.path() / file, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(input), {});
    };
    std::ofstream(program) << R"({"fps":24,"shots":[
        {"name":"one","frames":2,"tracks":{"fov":[[0,35]]}},
        {"name":"two","frames":2,"tracks":{"fov":[[0,180]]}}]})";
    EXPECT_NE(run("invalid", {}), 0);
    EXPECT_FALSE(std::filesystem::exists(dir.path() / "invalid-00000000.png"));
    std::ofstream(program) << R"({"fps":24,"shutter":{"angle":360,"samples":4},"shots":[
        {"name":"one","frames":2,"tracks":{"azimuth":[[0,-70],[1,-60]]}},
        {"name":"two","frames":2,"lensModel":"ThinLens","tracks":{
            "azimuth":[[0,20],[1,25]],"focusDistance":[[0,30]]}}]})";
    EXPECT_NE(run("bad", {"--shot", "missing"}), 0);
    EXPECT_NE(run("bad", {"--shot", "two", "--frames", "2", "3"}), 0);
    EXPECT_NE(run("bad", {"--shot", "one", "--shot", "two"}), 0);
    EXPECT_NE(run("bad", {"--orbit-cache-mib", "0"}), 0);
    EXPECT_NE(run("bad", {"--orbit-cache-mib", "1", "--orbit-cache-mib", "2"}), 0);
    // A valid budget still cannot authorise an unsupported metric.
    EXPECT_NE(run("bad", {"--orbit-cache-mib", "1"}), 0);
    EXPECT_FALSE(std::filesystem::exists(dir.path() / "bad-00000000.png"));
    ASSERT_EQ(run("selected", {"--shot", "two"}), 0);
    EXPECT_FALSE(std::filesystem::exists(dir.path() / "selected-00000001.png"));
    ASSERT_EQ(run("range", {"--frames", "1", "3"}), 0);
    ASSERT_FALSE(read("range-00000001.png").empty());
    EXPECT_NE(read("range-00000001.png"), read("range-00000002.png"));
    EXPECT_EQ(read("selected-00000002.png"), read("range-00000002.png"));
    std::ofstream(program) << R"({"fps":24,"frames":2,"shutter":{"angle":360,"samples":4},
        "tracks":{"azimuth":[[0,20],[1,25]],"focusDistance":[[0,30]]}})";
    ASSERT_EQ(run("alone", {"--lens", "ThinLens"}), 0);
    ASSERT_FALSE(read("alone-00000000.png").empty());
    EXPECT_EQ(read("selected-00000002.png"), read("alone-00000000.png"));
    EXPECT_EQ(read("selected-00000003.png"), read("alone-00000001.png"));
}

TEST(RenderCommandParse, DevelopRestoresPanoramaBoundaryFromLinearSource) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-panorama");
    auto path = [&](const char* name) { return (dir.path() / name).string(); };
    auto bytes = [&](const char* name) {
        std::ifstream file(path(name), std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    RenderCommand command;
    GlobalOptions globals;
    auto run = [&](std::vector<std::string> args) {
        auto config = SiriusConfig::Defaults();
        args.insert(args.end(), {"--bloom", "1", "--bloom-threshold", "0.001", "--film"});
        return command.Execute(args, globals, config);
    };
    for (const char* name : {"still.exr", "still.png"}) {
        ASSERT_EQ(run({"--cpu", "-m", "Minkowski", "--no-disk", "-w", "256", "-h", "128", "-s", "1",
                       "--lens", "Equirectangular", "--fov", "180", "-o", path(name)}),
                  0);
    }
    ASSERT_EQ(run({"--develop", path("still.exr"), "-o", path("copy.png")}), 0);
    ASSERT_FALSE(bytes("copy.png").empty());
    EXPECT_EQ(bytes("copy.png"), bytes("still.png"));
    EXPECT_NE(run({"--cpu", "--lens", "Equirectangular", "--fov", "181", "-o", path("bad.png")}),
              0);
    EXPECT_FALSE(std::filesystem::exists(path("bad.png")));
}

TEST(RenderCommandParse, DevelopGrainUsesAbsoluteFrameEvenWhenExtracted) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-grain");
    auto path = [&](const char* name) { return (dir.path() / name).string(); };
    auto bytes = [&](const char* name) {
        std::ifstream file(path(name), std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    RenderCommand command;
    GlobalOptions globals;
    auto run = [&](std::vector<std::string> args) {
        auto config = SiriusConfig::Defaults();
        return command.Execute(args, globals, config);
    };
    std::ofstream(path("still.json")) << R"({"fps":24,"frames":2,"tracks":{"azimuth":[[0,0]]}})";
    ASSERT_EQ(run({"--cpu", "-m", "Minkowski", "--no-disk", "-w", "128", "-h", "128", "-s", "1",
                   "--sequence", path("still.json"), "-o", path("raw-{frame}.exr")}),
              0);
    ASSERT_EQ(run({"--develop", path("raw-{frame}.exr"), "--frames", "0", "2", "--grain", "0.1",
                   "-o", path("grain-{frame}.png")}),
              0);
    EXPECT_NE(bytes("grain-00000000.png"), bytes("grain-00000001.png"));
    ASSERT_EQ(run({"--develop", path("raw-00000001.exr"), "--grain", "0.1", "-o", path("one.png")}),
              0);
    EXPECT_EQ(bytes("grain-00000001.png"), bytes("one.png"));
}

TEST(RenderCommandParse, DevelopMatchesShutterAndStillAndPreflightsTheRange) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-develop");
    auto path = [&](const char* name) { return (dir.path() / name).string(); };
    auto bytes = [&](const char* name) {
        std::ifstream file(path(name), std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    RenderCommand command;
    GlobalOptions globals;
    auto run = [&](std::vector<std::string> args) {
        auto config = SiriusConfig::Defaults();
        if (args.front() != "--develop")
            args.insert(args.begin(), {"--cpu", "-m", "Minkowski", "--no-disk", "-w", "128", "-h",
                                       "128", "-s", "1"});
        return command.Execute(args, globals, config);
    };
    const auto program = path("grade.json");
    std::ofstream(program) << R"({"fps":24,"frames":2,"shutter":{"angle":180,"samples":2},
        "tracks":{"azimuth":[[0,0],[1,10]],"exposure":[[0,0.5],[1,1.5]],
        "grain":[[0,0.04],[1,0.06]],"halation":[[0,0.1],[1,0.15]],"vignette":[[0,0.3]],
        "bloom":[[0,0.1],[1,0.2]],"bloomThreshold":[[0,0.2],[1,0.6]],
        "contrast":[[0,0.8],[1,1.2]],"saturation":[[0,0.4],[1,1.3]]}})";
    const auto raw = path("raw-{frame}.exr");
    ASSERT_EQ(run({"--sequence", program, "-o", raw}), 0);
    ASSERT_EQ(run({"--sequence", program, "--film", "-o", path("direct-{frame}.png")}), 0);
    const std::vector<std::string> develop{"--develop", raw,  "--sequence",           program,
                                           "--film",    "-o", path("out-{frame}.png")};
    auto plan = develop;
    plan.push_back("--plan-sequence");
    ASSERT_EQ(run(plan), 0);
    EXPECT_FALSE(std::filesystem::exists(path("out-00000000.png")));
    EXPECT_FALSE(std::filesystem::exists(path("out-00000001.png")));
    const auto second = path("raw-00000001.exr");
    std::filesystem::rename(second, path("saved.exr"));
    std::filesystem::copy_file(path("raw-00000000.exr"), second);
    EXPECT_NE(run(plan), 0);
    EXPECT_NE(run(develop), 0);
    EXPECT_FALSE(std::filesystem::exists(path("out-00000000.png")));
    std::filesystem::remove(second);
    std::filesystem::rename(path("saved.exr"), second);
    ASSERT_EQ(run(develop), 0);
    EXPECT_NE(run(develop), 0);
    ASSERT_FALSE(bytes("out-00000000.png").empty());
    EXPECT_EQ(bytes("out-00000000.png"), bytes("direct-00000000.png"));
    EXPECT_EQ(bytes("out-00000001.png"), bytes("direct-00000001.png"));
    EXPECT_NE(bytes("out-00000000.png"), bytes("out-00000001.png"));
    std::ofstream(program) << R"({"fps":25,"frames":2,"tracks":{"exposure":[[0,1]]}})";
    EXPECT_NE(run({"--develop", raw, "--sequence", program, "-o", path("wrong-{frame}.png")}), 0);
    EXPECT_FALSE(std::filesystem::exists(path("wrong-00000000.png")));

    ASSERT_EQ(run({"-o", path("still.exr")}), 0);
    ASSERT_EQ(run({"--exposure", "0.7", "--no-bloom", "-o", path("still.png")}), 0);
    EXPECT_NE(run({"--develop", path("still.exr"), "--fov", "50", "-o", path("copy.png")}), 0);
    ASSERT_EQ(run({"--develop", path("still.exr"), "--exposure", "0.7", "--no-bloom", "-o",
                   path("copy.png")}),
              0);
    EXPECT_EQ(bytes("copy.png"), bytes("still.png"));
    std::filesystem::resize_file(path("still.exr"), 16);
    EXPECT_NE(run({"--develop", path("still.exr"), "-o", path("bad.png")}), 0);
    EXPECT_FALSE(std::filesystem::exists(path("bad.png")));
}

TEST(RenderCommandParse, SequencePreflightsAndReproducesAbsoluteStillFrames) {
    const sirius::test::ScopedTemporaryDirectory dir("sirius-sequence");
    const auto program = dir.path() / "camera.json";
    const auto pattern = (dir.path() / "orbit-{frame}.png").string();
    const auto middle = dir.path() / "orbit-00000001.png";
    const auto last = dir.path() / "orbit-00000002.png";
    const auto still = dir.path() / "still.png";
    RenderCommand command;
    GlobalOptions globals;
    auto run = [&](std::vector<std::string> args) {
        SiriusConfig config = SiriusConfig::Defaults();
        args.insert(args.begin(), {"--cpu", "--metric", "Minkowski", "--no-disk", "--width", "128",
                                   "--height", "128", "--samples", "1"});
        return command.Execute(args, globals, config);
    };
    const std::vector<std::string> range{"--sequence", program.string(), "--frames", "1",
                                         "3",          "--output",       pattern};
    std::ofstream(program) << R"({"fps":24,"frames":3,"tracks":{"fov":[[0,40],[2,180]]}})";
    EXPECT_NE(run(range), 0);
    EXPECT_FALSE(std::filesystem::exists(middle));
    std::ofstream(program) << R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":2},
        "tracks":{"cameraBetaForward":[[0,0.9,"hold"],[2,0]],
                  "cameraBetaRight":[[1,0],[2,0.8]]}})";
    EXPECT_NE(run(range), 0);
    EXPECT_FALSE(std::filesystem::exists(middle));
    std::ofstream(program) << R"({"fps":24,"frames":3,"tracks":{
        "fov":[[0,40],[2,80]],"azimuth":[[0,-10],[2,40]],"samplesPerPixel":[[0,1],[2,3]]}})";
    ASSERT_EQ(run(range), 0);
    EXPECT_FALSE(std::filesystem::exists(dir.path() / "orbit-00000000.png"));
    ASSERT_TRUE(std::filesystem::exists(middle));
    ASSERT_TRUE(std::filesystem::exists(last));
    EXPECT_NE(run(range), 0);
    ASSERT_EQ(run({"--azimuth", "15", "--fov", "60", "--output", still.string()}), 0);
    auto bytes = [](const std::filesystem::path& path) {
        std::ifstream file(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    ASSERT_FALSE(bytes(middle).empty());
    EXPECT_EQ(bytes(middle), bytes(still));
    EXPECT_NE(bytes(last), bytes(middle));
    const auto sampled = dir.path() / "sampled.png";
    ASSERT_EQ(
        run({"--azimuth", "40", "--fov", "80", "--samples", "3", "--output", sampled.string()}), 0);
    EXPECT_EQ(bytes(last), bytes(sampled));

    std::ofstream(program) << R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":2},
        "tracks":{"fov":[[0,40],[2,80]],"azimuth":[[0,-10],[2,40]],"samplesPerPixel":[[0,1],[1,3]]}})";
    const auto exr = (dir.path() / "hdr-00000001.exr").string();
    ASSERT_EQ(run({"--sequence", program.string(), "--frames", "1", "2", "--output",
                   (dir.path() / "hdr-{frame}.exr").string()}),
              0);
    EXRVersion version{};
    ASSERT_EQ(ParseEXRVersionFromFile(&version, exr.c_str()), TINYEXR_SUCCESS);
    EXRHeader header{};
    InitEXRHeader(&header);
    ASSERT_EQ(ParseEXRHeaderFromFile(&header, &version, exr.c_str(), nullptr), TINYEXR_SUCCESS);
    std::string metadata;
    for (int i = 0; i < header.num_custom_attributes; ++i) {
        const auto& field = header.custom_attributes[i];
        if (std::string(field.name) == "siriusSequenceFrame")
            metadata.assign(reinterpret_cast<const char*>(field.value),
                            static_cast<std::size_t>(field.size));
    }
    FreeEXRHeader(&header);
    const auto frame = nlohmann::json::parse(metadata);
    EXPECT_EQ(frame.at("frame"), 1);
    EXPECT_EQ(frame.at("fps"), 24);
    const auto& shutter = frame.at("shutter");
    EXPECT_EQ(shutter.at("angle"), 180);
    EXPECT_EQ(shutter.at("samples"), 2);
    EXPECT_EQ(shutter.at("poses").at(0).at("fov"), 57.5);
    EXPECT_EQ(shutter.at("poses").at(1).at("fov"), 62.5);
    EXPECT_NEAR(frame.at("azimuth_radians").get<double>(), 0.2617993877991494, 1e-14);
    EXPECT_EQ(frame.at("scene").at("field_of_view"), 60);
    EXPECT_EQ(frame.at("scene").at("samples_per_pixel"), 3);
}

}  // namespace sirius::app::test
