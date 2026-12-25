#pragma once

// Real-time black hole viewer with progressive refinement and orbital camera
// controls. Nothing here needs a window: the OpenGL presentation lives in the
// view command.

#include "sirius/app/config/config_schema.h"
#include "sirius/base/error.h"
#include "sirius/base/windows_workload.h"
#include "sirius/render/session/render_session.h"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace sirius::app {

// Viewer configuration: resolution ladder, refinement schedule, camera speeds,
// and the spacetime defaults copied into each SessionConfig.
struct ViewerConfig {
    render::SessionConfig session_template;

    int preview_width = 320;
    int preview_height = 180;
    int final_width = 1920;
    int final_height = 1080;

    int refinement_levels = 4;
    // Samples of the second pass at full size. Every other pass takes one.
    int samples_per_level = 4;

    float move_speed = 2.0f;           // Movement speed [geometric coordinate units/s].
    float mouse_sensitivity = 0.002f;  // Mouse look sensitivity.

    double black_hole_mass = 1.0;
    double black_hole_spin = 0.9;
    core::MetricId metric_id = core::MetricId::Kerr;
    double observer_distance = 50.0;
    double observer_inclination = 1.308;  // 75 degrees.
    double observer_azimuth = 0.0;
    float observer_fov = 60.0f;

    bool enable_disk = true;
    bool enable_volumetric = false;
    render::RenderBackend backend = render::RenderBackend::Cpu;
};

// Orbital camera state in spherical coordinates plus per-axis input velocities.
struct CameraState {
    double r = 50.0;       // Coordinate radius; divide by metric M for r/M.
    double theta = 1.308;  // Inclination [radians].
    double phi = 0.0;      // Azimuthal angle [radians].
    float fov = 60.0f;     // Field of view [degrees].

    bool move_forward = false;
    bool move_backward = false;
    bool move_left = false;
    bool move_right = false;
    bool move_up = false;
    bool move_down = false;
};

// Progressive-refinement bookkeeping.
struct RefinementState {
    int current_level = 0;
    int current_sample = 0;  // 1 for the multi-sample pass at full size.
    int current_samples_per_pixel = 0;
    bool complete = false;
    bool needs_restart = false;
    bool moving = false;  // The pass in hand follows camera input.

    int current_width = 0;
    int current_height = 0;

    std::chrono::steady_clock::time_point start_time;
    double elapsed_ms = 0.0;
};

struct RefinementStep {
    int level = 0;
    int pass = 0;  // 0: one sample. 1: samples_per_level, at full size only.
    bool complete = false;
};

// The zero-based resolution ladder, from the preview size to the final size.
[[nodiscard]] std::pair<int, int> LevelResolution(const ViewerConfig& config, int level);

// What is left after a one-sample frame of the current camera at this size
// (zero for none). No size is traced twice.
[[nodiscard]] RefinementStep RefinementAfter(const ViewerConfig& config, int traced_width,
                                             int traced_height);

// The size whose one-sample pass should take about a tenth of a second at the
// measured rate, between min_long_edge and the final size.
[[nodiscard]] std::pair<int, int> MotionResolution(double samples_per_second, int final_width,
                                                   int final_height, int min_long_edge);

// Render workers that leave some hardware threads to the desktop.
[[nodiscard]] int ViewerThreads(unsigned hardware_threads);

// Whether `auto` should preview on the CPU: the scene takes its fast image
// path, which is far quicker than certified Vulkan transport.
[[nodiscard]] bool PreviewsOnCpu(const SiriusConfig& config);

#if defined(_WIN32)
// What the viewer will hold at full size, for memory admission.
[[nodiscard]] base::RenderDemand ViewerRenderDemand(const render::SessionConfig& session,
                                                    std::uint64_t sky_texels);
#endif

// Show the previous frame, resampled, wherever a partial frame has no tile yet
// (alpha zero). Alpha is left as it was.
void FillUnfinished(std::vector<float>& pixels, int width, int height,
                    const std::vector<float>& previous, int previous_width, int previous_height);

struct SavedView {
    std::filesystem::path config_path;
    std::filesystem::path image_path;
    SiriusConfig config;  // As written.
};

// Write the scene with the live camera as a complete configuration file in
// `directory`, under the first free number. Nothing is overwritten.
[[nodiscard]] base::Expected<SavedView> SaveView(SiriusConfig config, const CameraState& camera,
                                                 render::RenderBackend backend,
                                                 const std::filesystem::path& directory);

// The command that renders a saved view.
[[nodiscard]] std::string RenderCommandLine(const SavedView& view);

// Owns a render thread that refines the image progressively and pushes each
// completed frame to a callback. While the camera moves it completes small
// passes one after another; once input stops it refines.
class InteractiveViewer {
  public:
    struct FrameSnapshot {
        std::vector<float> pixels;
        int width = 0;
        int height = 0;
    };

    // Completed pixels are immutable and borrowed for the duration of the call.
    using FrameCallback = std::function<void(const float* data, int width, int height)>;
    // A provisional, configured display-linear snapshot. Borrowed pixels last
    // for the call; a presentation owner checks the generation again at upload.
    using PreviewCallback =
        std::function<void(const float* data, int width, int height, std::uint64_t generation)>;
    // Stands in for the render session so the pass schedule can run without
    // tracing. Returns an empty string on success, else why the pass failed.
    using PassRenderer = std::function<std::string(const render::SessionConfig& config,
                                                   const std::function<bool()>& still_wanted,
                                                   std::vector<float>& pixels)>;

    InteractiveViewer();
    ~InteractiveViewer();

    InteractiveViewer(const InteractiveViewer&) = delete;
    InteractiveViewer& operator=(const InteractiveViewer&) = delete;
    InteractiveViewer(InteractiveViewer&&) = delete;
    InteractiveViewer& operator=(InteractiveViewer&&) = delete;

    bool Initialise(const ViewerConfig& config);
    void SetFrameCallback(FrameCallback callback);
    // Install before Start. Final FrameCallback retains its complete-frame meaning.
    void SetPreviewCallback(PreviewCallback callback);
    // Install before Start.
    void SetPassRenderer(PassRenderer renderer) { pass_renderer_ = std::move(renderer); }
    [[nodiscard]] std::uint64_t GetPreviewGeneration() const noexcept {
        return preview_generation_.load();
    }

    bool Start();
    void Stop();
    [[nodiscard]] bool IsRunning() const noexcept { return running_; }
    void Restart();

    void UpdateCamera(float dt);
    void ProcessKey(int key, int action);
    void ProcessMouseMove(double xpos, double ypos, bool dragging);
    void ProcessScroll(double yoffset);

    [[nodiscard]] CameraState GetCameraState() const;
    void SetCameraPosition(double r, double theta, double phi);

    [[nodiscard]] RefinementState GetRefinementState() const;

    // Copy pixels and geometry from one completed publication. The legacy
    // accessors each read committed state, but separate calls can span frames.
    // The immutable pixels remain valid while the consumer holds this owner.
    [[nodiscard]] std::shared_ptr<const FrameSnapshot> GetCompletedFrame() const;
    [[nodiscard]] FrameSnapshot GetFrameSnapshot() const;
    [[nodiscard]] std::vector<float> GetFrameBufferSnapshot() const;
    [[nodiscard]] int GetFrameWidth() const;
    [[nodiscard]] int GetFrameHeight() const;
    [[nodiscard]] std::string GetLastError() const;

    // Deterministic projection from viewer state to the live render boundary.
    // Public so the non-windowed test estate can prove that operator controls
    // are not discarded before a preview begins.
    [[nodiscard]] render::SessionConfig CreateSessionConfig(int width, int height, int spp) const;
    // The same zero-based resolution ladder consumed by the live render thread.
    void GetResolutionForLevel(int level, int& width, int& height) const;

  private:
    struct Pass {
        render::SessionConfig config;
        std::uint64_t generation = 0;
        std::uint64_t revision = 0;
        bool motion = false;
    };

    // Call with state_mutex_ and session_mutex_ held.
    void CameraChanged(bool from_input);
    void RenderThread();
    void RenderStep(const Pass& pass);
    [[nodiscard]] std::string RenderWithSession(const Pass& pass, std::vector<float>& pixels);
    void NotifyFrame(const FrameSnapshot& frame);

    ViewerConfig config_;
    CameraState camera_;
    RefinementState refinement_;

    // Shared by every pass, so the background and its catalogue load only once.
    const std::shared_ptr<render::StarfieldTexture> starfield_ =
        std::make_shared<render::StarfieldTexture>();
    std::unique_ptr<render::RenderSession> session_;
    std::thread render_thread_;
    std::atomic<bool> running_{false};
    std::atomic<bool> stop_requested_{false};

    mutable std::mutex state_mutex_;
    std::condition_variable render_changed_;
    // All guarded by state_mutex_.
    std::uint64_t revision_ = 0;         // Counts camera changes.
    std::uint64_t seen_revision_ = 0;    // Refinement belongs to this one.
    std::uint64_t motion_revision_ = 0;  // Last one given a motion pass.
    std::uint64_t traced_revision_ = 0;  // Camera of the last one-sample frame,
    int traced_width_ = 0;               // and its size.
    int traced_height_ = 0;
    std::chrono::steady_clock::time_point moving_until_{};
    double samples_per_second_ = 0.0;
    bool pass_is_motion_ = false;
    bool failed_ = false;  // Wait for input before trying again.
    mutable std::mutex thread_mutex_;
    mutable std::mutex session_mutex_;
    mutable std::mutex frame_mutex_;
    std::shared_ptr<const FrameSnapshot> frame_;
    std::string last_error_;

    FrameCallback frame_callback_;
    PreviewCallback preview_callback_;
    PassRenderer pass_renderer_;
    std::atomic<std::uint64_t> preview_generation_{0};

    double last_mouse_x_ = 0.0;
    double last_mouse_y_ = 0.0;
    bool first_mouse_ = true;
};

}  // namespace sirius::app
