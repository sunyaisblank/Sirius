#include "sirius/app/viewer/interactive_viewer.h"

#include "sirius/app/config/config_loader.h"
#include "sirius/core/constants.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <format>
#include <fstream>
#include <system_error>
#include <thread>
#include <tuple>
#include <utility>

namespace sirius::app {

namespace {
// How long after the last camera change the viewer still counts as moving.
// Longer than a key repeat or the gap between drag events.
constexpr auto kCameraInputSettleTime = std::chrono::milliseconds(200);
constexpr double kMotionPassSeconds = 0.1;
constexpr int kMotionMinimumLongEdge = 64;
// Small frames still need enough tiles to use the workers.
constexpr int kMotionTileSize = 16;

// A preview callback may Stop its viewer. It requests cancellation here and
// leaves the render-thread join to an external owner, never joining itself.
thread_local InteractiveViewer* rendering_viewer = nullptr;

double NormaliseAzimuth(double phi) {
    return std::remainder(phi, 2.0 * core::constants::math::kPi);
}

render::SessionConfig ProjectSessionConfig(const ViewerConfig& viewer, const CameraState& camera,
                                           int width, int height, int samples_per_pixel) {
    render::SessionConfig config = viewer.session_template;
    config.width = width;
    config.height = height;
    config.samples_per_pixel = samples_per_pixel;
    config.write_output = false;
    config.output_path = render::SessionConfig{}.output_path;

    config.metric_id = viewer.metric_id;
    config.black_hole_mass = viewer.black_hole_mass;
    config.black_hole_spin = viewer.black_hole_spin;
    config.observer_distance = camera.r;
    config.observer_inclination = camera.theta;
    config.observer_azimuth = camera.phi;
    config.camera_fov = camera.fov;
    config.enable_disk = viewer.enable_disk;
    config.enable_volumetric_disk = viewer.enable_volumetric;
    config.backend = viewer.backend;
    if (config.backend == render::RenderBackend::Vulkan) {
        const render::SessionConfig defaults;
        config.tile_size = defaults.tile_size;
        config.thread_count = defaults.thread_count;
        config.enable_parallel_rendering = defaults.enable_parallel_rendering;
    } else if (!config.enable_parallel_rendering) {
        config.thread_count = 0;
    }

    return config;
}

}  // namespace

std::pair<int, int> LevelResolution(const ViewerConfig& config, int level) {
    const int last_level = config.refinement_levels - 1;
    level = std::clamp(level, 0, last_level);
    // A sole pass is already the final pass. Partial-edge tiles preserve the
    // requested image dimensions, so the ladder needs no image-axis alignment.
    if (level == last_level) return {config.final_width, config.final_height};
    const float t = static_cast<float>(level) / last_level;
    return {
        static_cast<int>(config.preview_width + t * (config.final_width - config.preview_width)),
        static_cast<int>(config.preview_height +
                         t * (config.final_height - config.preview_height))};
}

RefinementStep RefinementAfter(const ViewerConfig& config, int traced_width, int traced_height) {
    const auto traced = static_cast<long long>(traced_width) * traced_height;
    for (int level = 0; level < config.refinement_levels; ++level) {
        const auto [width, height] = LevelResolution(config, level);
        if (static_cast<long long>(width) * height > traced) return {.level = level};
    }
    // Full size is done at one sample. The centre sample and the sub-pixel grid
    // of the next pass are different rays.
    const int last_level = config.refinement_levels - 1;
    if (config.samples_per_level > 1) return {.level = last_level, .pass = 1};
    return {.level = last_level, .complete = true};
}

std::pair<int, int> MotionResolution(double samples_per_second, int final_width, int final_height,
                                     int min_long_edge) {
    const int long_edge = std::max({final_width, final_height, 1});
    const double smallest =
        static_cast<double>(std::clamp(min_long_edge, 1, long_edge)) / long_edge;
    double scale = smallest;
    if (std::isfinite(samples_per_second) && samples_per_second > 0.0) {
        const double pixels = static_cast<double>(final_width) * final_height;
        scale =
            std::clamp(std::sqrt(samples_per_second * kMotionPassSeconds / pixels), smallest, 1.0);
    }
    return {std::max(1, static_cast<int>(std::lround(final_width * scale))),
            std::max(1, static_cast<int>(std::lround(final_height * scale)))};
}

int ViewerThreads(unsigned hardware_threads) {
    const int threads = static_cast<int>(hardware_threads);
    return std::max(1, threads - std::max(2, threads / 8));
}

bool PreviewsOnCpu(const SiriusConfig& config) {
    const auto metric = core::ParseMetricName(config.metric.name);
    return config.backend.preferred == "auto" &&
           (metric == core::MetricId::Schwarzschild || metric == core::MetricId::Kerr) &&
           !config.point_starfield && !config.ray_bundles &&
           (config.color_mode == "TrueColor" || config.color_mode == "Bolometric");
}

#if defined(_WIN32)
base::RenderDemand ViewerRenderDemand(const render::SessionConfig& session,
                                      std::uint64_t sky_texels) {
    base::RenderDemand demand;
    demand.width = session.width;
    demand.height = session.height;
    demand.samples = ViewerConfig{}.samples_per_level;
    demand.threads = session.thread_count;
    demand.outputs = 3;  // Committed frame, frame in progress and upload copy.
    demand.sky_texels = sky_texels;
    if (session.point_starfield) demand.catalogue_stars = session.point_starfield_config.star_count;
    demand.vulkan = session.backend == render::RenderBackend::Vulkan;
    return demand;
}
#endif

void FillUnfinished(std::vector<float>& pixels, int width, int height,
                    const std::vector<float>& previous, int previous_width, int previous_height) {
    const auto size = [](int w, int h) { return static_cast<std::size_t>(w) * h * 4; };
    if (width <= 0 || height <= 0 || previous_width <= 0 || previous_height <= 0 ||
        pixels.size() != size(width, height) ||
        previous.size() != size(previous_width, previous_height))
        return;
    for (int y = 0; y < height; ++y) {
        const auto source_y = static_cast<std::size_t>(y) * previous_height / height;
        for (int x = 0; x < width; ++x) {
            const auto target = (static_cast<std::size_t>(y) * width + x) * 4;
            if (pixels[target + 3] != 0.0f) continue;
            const auto source_x = static_cast<std::size_t>(x) * previous_width / width;
            const auto source = (source_y * previous_width + source_x) * 4;
            std::copy_n(previous.begin() + source, 3, pixels.begin() + target);
        }
    }
}

base::Expected<SavedView> SaveView(SiriusConfig config, const CameraState& camera,
                                   render::RenderBackend backend,
                                   const std::filesystem::path& directory) {
    constexpr double kDegrees = 180.0 / core::constants::math::kPi;
    config.observer.distance = camera.r;
    config.observer.inclination = camera.theta * kDegrees;
    config.observer.azimuth = camera.phi * kDegrees;
    config.observer.fov = camera.fov;
    // Pin what the preview used, so `auto` cannot pick the other one later.
    config.backend.preferred = backend == render::RenderBackend::Vulkan ? "vulkan" : "cpu";

    std::error_code error;
    const auto folder = std::filesystem::absolute(directory, error);
    if (!error) std::filesystem::create_directories(folder, error);
    if (error) {
        return base::Fail(base::ErrorDomain::kIo, "save view",
                          directory.string() + ": " + error.message());
    }
    for (int number = 1; number <= 9999; ++number) {
        const std::string name = std::format("view-{:03}", number);
        SavedView view{folder / (name + ".json"), folder / (name + ".png"), config};
        if (std::filesystem::exists(view.config_path, error) ||
            std::filesystem::exists(view.image_path, error))
            continue;
        view.config.render.output_path = view.image_path.string();
        if (const auto issues = ConfigLoader::Validate(view.config); !issues.empty())
            return base::Fail(base::ErrorDomain::kConfiguration, "save view", issues.front());
        // noreplace: a file that appeared since the check is kept.
        std::ofstream file(view.config_path, std::ios::binary | std::ios::noreplace);
        if (!file) {
            if (std::filesystem::exists(view.config_path, error)) continue;
            return base::Fail(base::ErrorDomain::kIo, "save view",
                              "cannot create " + view.config_path.string());
        }
        file << nlohmann::json(view.config).dump(2) << '\n';
        file.close();
        if (!file) {
            return base::Fail(base::ErrorDomain::kIo, "save view",
                              "cannot write " + view.config_path.string());
        }
        return view;
    }
    return base::Fail(base::ErrorDomain::kIo, "save view",
                      "no free view number in " + folder.string());
}

std::string RenderCommandLine(const SavedView& view) {
    return "sirius --config \"" + view.config_path.string() + "\" render -o \"" +
           view.image_path.string() + "\"";
}

InteractiveViewer::InteractiveViewer() = default;

InteractiveViewer::~InteractiveViewer() { Stop(); }

bool InteractiveViewer::Initialise(const ViewerConfig& config) {
    const bool metric_supported = config.metric_id == core::MetricId::Schwarzschild ||
                                  config.metric_id == core::MetricId::Kerr;
    // Negative spin is a retrograde disk, which only Kerr represents.
    const bool spin_valid =
        std::isfinite(config.black_hole_spin) && std::abs(config.black_hole_spin) <= 0.998 &&
        (config.metric_id != core::MetricId::Schwarzschild || config.black_hole_spin == 0.0);
    const bool mass_valid = std::isfinite(config.black_hole_mass) &&
                            config.black_hole_mass >= 0.1 && config.black_hole_mass <= 100.0;
    const double minimum_distance = 5.0 * config.black_hole_mass;
    const double maximum_distance = 1000.0 * config.black_hole_mass;
    const int minimum_preview = config.backend == render::RenderBackend::Vulkan ? 1 : 64;
    if (running_ || !metric_supported || !mass_valid || !spin_valid ||
        config.preview_width < minimum_preview || config.preview_height < minimum_preview ||
        config.final_width < std::max(64, config.preview_width) ||
        config.final_height < std::max(64, config.preview_height) || config.final_width > 8192 ||
        config.final_height > 8192 || config.refinement_levels < 1 ||
        config.refinement_levels > 32 || config.samples_per_level < 1 ||
        config.samples_per_level > 4096 || !std::isfinite(config.move_speed) ||
        config.move_speed <= 0.0f || !std::isfinite(config.mouse_sensitivity) ||
        config.mouse_sensitivity <= 0.0f || !std::isfinite(config.observer_distance) ||
        config.observer_distance < minimum_distance ||
        config.observer_distance > maximum_distance ||
        !std::isfinite(config.observer_inclination) || config.observer_inclination < 0.1 ||
        config.observer_inclination > core::constants::math::kPi - 0.1 ||
        !std::isfinite(config.observer_azimuth) || !std::isfinite(config.observer_fov) ||
        config.observer_fov < 1.0f ||
        config.observer_fov > core::MaximumRenderFov(config.session_template.lens_type)) {
        return false;
    }
    const CameraState initial_camera{
        .r = config.observer_distance,
        .theta = config.observer_inclination,
        .phi = config.observer_azimuth,
        .fov = config.observer_fov,
    };
    if (render::SessionConfigIssue(ProjectSessionConfig(config, initial_camera,
                                                        config.preview_width, config.preview_height,
                                                        1))
            .has_value()) {
        return false;
    }

    {
        std::lock_guard<std::mutex> lock(state_mutex_);
        config_ = config;
        camera_ = initial_camera;

        refinement_.current_level = 0;
        refinement_.current_sample = 0;
        refinement_.current_samples_per_pixel = 0;
        refinement_.complete = false;
        refinement_.needs_restart = false;
        refinement_.moving = false;
        revision_ = seen_revision_ = motion_revision_ = traced_revision_ = 0;
        traced_width_ = traced_height_ = 0;
        moving_until_ = {};
        samples_per_second_ = 0.0;
        pass_is_motion_ = failed_ = false;
        first_mouse_ = true;
        last_mouse_x_ = 0.0;
        last_mouse_y_ = 0.0;
    }
    {
        // GetLastError, frame snapshots, and the render thread all use the
        // frame mutex for this state. Reinitialisation starts a fresh epoch.
        std::lock_guard<std::mutex> lock(frame_mutex_);
        last_error_.clear();
        frame_ = {};
        ++preview_generation_;
    }

    return true;
}

void InteractiveViewer::SetFrameCallback(FrameCallback callback) {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    frame_callback_ = std::move(callback);
}

void InteractiveViewer::SetPreviewCallback(PreviewCallback callback) {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    preview_callback_ = std::move(callback);
}

bool InteractiveViewer::Start() {
    std::lock_guard<std::mutex> lock(thread_mutex_);
    if (running_) return false;
    if (render_thread_.joinable()) {
        render_thread_.join();
    }
    running_ = true;
    stop_requested_ = false;
    {
        std::lock_guard<std::mutex> state_lock(state_mutex_);
        refinement_.needs_restart = false;
    }

    try {
        render_thread_ = std::thread(&InteractiveViewer::RenderThread, this);
    } catch (...) {
        running_ = false;
        return false;
    }
    return true;
}

void InteractiveViewer::Stop() {
    {
        std::lock_guard lock(state_mutex_);
        stop_requested_ = true;
        ++preview_generation_;
    }
    render_changed_.notify_one();
    {
        std::lock_guard<std::mutex> lock(session_mutex_);
        if (session_) {
            (void)session_->Cancel();
        }
    }
    if (rendering_viewer == this) return;
    std::lock_guard<std::mutex> lock(thread_mutex_);
    if (render_thread_.joinable()) {
        render_thread_.join();
    }
    running_ = false;
}

void InteractiveViewer::Restart() {
    {
        std::scoped_lock lock(state_mutex_, session_mutex_);
        CameraChanged(false);
    }
    render_changed_.notify_one();
}

void InteractiveViewer::CameraChanged(bool from_input) {
    ++revision_;
    refinement_.needs_restart = true;
    if (from_input) {
        moving_until_ = std::chrono::steady_clock::now() + kCameraInputSettleTime;
        // A motion pass is small: let it finish, or a held key would cancel
        // every pass and nothing new would reach the screen.
        if (pass_is_motion_) return;
    } else {
        moving_until_ = {};
    }
    ++preview_generation_;
    if (session_) (void)session_->Cancel();
}

void InteractiveViewer::SetCameraPosition(double r, double theta, double phi) {
    if (!std::isfinite(r) || !std::isfinite(theta) || !std::isfinite(phi)) return;
    {
        std::scoped_lock lock(state_mutex_, session_mutex_);
        camera_.r = std::clamp(r, 5.0 * config_.black_hole_mass, 1000.0 * config_.black_hole_mass);
        camera_.theta = std::clamp(theta, 0.1, core::constants::math::kPi - 0.1);
        camera_.phi = NormaliseAzimuth(phi);
        CameraChanged(false);
    }
    render_changed_.notify_one();
}

void InteractiveViewer::UpdateCamera(float dt) {
    if (!std::isfinite(dt) || dt <= 0.0f) return;
    {
        std::scoped_lock lock(state_mutex_, session_mutex_);
        const CameraState before = camera_;
        const double movement = static_cast<double>(config_.move_speed) * static_cast<double>(dt);
        const double angular_radius = camera_.r;
        if (camera_.move_forward) {
            camera_.r -= movement;
        }
        if (camera_.move_backward) {
            camera_.r += movement;
        }
        if (camera_.move_left) {
            camera_.phi -= movement / angular_radius;
        }
        if (camera_.move_right) {
            camera_.phi += movement / angular_radius;
        }
        if (camera_.move_up) {
            camera_.theta = std::max(0.1, camera_.theta - movement * 0.02);
        }
        if (camera_.move_down) {
            camera_.theta =
                std::min(core::constants::math::kPi - 0.1, camera_.theta + movement * 0.02);
        }
        camera_.r =
            std::clamp(camera_.r, 5.0 * config_.black_hole_mass, 1000.0 * config_.black_hole_mass);
        camera_.phi = NormaliseAzimuth(camera_.phi);
        // A key held against a limit changes nothing, so refinement proceeds.
        if (camera_.r == before.r && camera_.theta == before.theta && camera_.phi == before.phi)
            return;
        CameraChanged(true);
    }
    render_changed_.notify_one();
}

void InteractiveViewer::ProcessKey(int key, int action) {
    // GLFW_RELEASE=0, GLFW_PRESS=1, GLFW_REPEAT=2. A repeat event preserves a
    // held key; treating it as release makes movement stutter under real input.
    if (action < 0 || action > 2) return;
    const bool pressed = action != 0;

    std::lock_guard<std::mutex> lock(state_mutex_);
    // GLFW key codes: W=87, A=65, S=83, D=68, Q=81, E=69.
    switch (key) {
        case 87:
            camera_.move_forward = pressed;
            break;
        case 83:
            camera_.move_backward = pressed;
            break;
        case 65:
            camera_.move_left = pressed;
            break;
        case 68:
            camera_.move_right = pressed;
            break;
        case 81:
            camera_.move_up = pressed;
            break;
        case 69:
            camera_.move_down = pressed;
            break;
        default:
            break;
    }
}

void InteractiveViewer::ProcessMouseMove(double xpos, double ypos, bool dragging) {
    if (!std::isfinite(xpos) || !std::isfinite(ypos)) return;
    {
        std::scoped_lock lock(state_mutex_, session_mutex_);
        const CameraState before = camera_;
        if (first_mouse_) {
            last_mouse_x_ = xpos;
            last_mouse_y_ = ypos;
            first_mouse_ = false;
            return;
        }

        if (dragging) {
            const double dx = xpos - last_mouse_x_;
            const double dy = ypos - last_mouse_y_;
            const double next_phi = camera_.phi + dx * config_.mouse_sensitivity;
            const double next_theta = camera_.theta + dy * config_.mouse_sensitivity;
            if (std::isfinite(next_phi) && std::isfinite(next_theta)) {
                camera_.phi = NormaliseAzimuth(next_phi);
                camera_.theta = std::clamp(next_theta, 0.1, core::constants::math::kPi - 0.1);
            }
        }

        last_mouse_x_ = xpos;
        last_mouse_y_ = ypos;
        if (camera_.theta == before.theta && camera_.phi == before.phi) return;
        CameraChanged(true);
    }
    render_changed_.notify_one();
}

void InteractiveViewer::ProcessScroll(double yoffset) {
    if (!std::isfinite(yoffset)) return;
    {
        std::scoped_lock lock(state_mutex_, session_mutex_);
        const float before = camera_.fov;
        const auto lens = config_.session_template.lens_type;
        const float upper =
            lens == core::LensType::Fisheye || lens == core::LensType::Equirectangular
                ? core::MaximumRenderFov(lens)
                : 120.0f;
        camera_.fov = std::clamp(camera_.fov - static_cast<float>(yoffset) * 2.0f, 10.0f, upper);
        if (camera_.fov == before) return;
        CameraChanged(true);
    }
    render_changed_.notify_one();
}

CameraState InteractiveViewer::GetCameraState() const {
    std::lock_guard<std::mutex> lock(state_mutex_);
    return camera_;
}

RefinementState InteractiveViewer::GetRefinementState() const {
    std::lock_guard<std::mutex> lock(state_mutex_);
    return refinement_;
}

auto InteractiveViewer::GetCompletedFrame() const -> std::shared_ptr<const FrameSnapshot> {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    return frame_;
}

InteractiveViewer::FrameSnapshot InteractiveViewer::GetFrameSnapshot() const {
    const auto completed = GetCompletedFrame();
    return completed ? *completed : FrameSnapshot{};
}

std::vector<float> InteractiveViewer::GetFrameBufferSnapshot() const {
    return GetFrameSnapshot().pixels;
}

int InteractiveViewer::GetFrameWidth() const {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    return frame_ ? frame_->width : 0;
}

int InteractiveViewer::GetFrameHeight() const {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    return frame_ ? frame_->height : 0;
}

std::string InteractiveViewer::GetLastError() const {
    std::lock_guard<std::mutex> lock(frame_mutex_);
    return last_error_;
}

void InteractiveViewer::GetResolutionForLevel(int level, int& width, int& height) const {
    std::lock_guard<std::mutex> lock(state_mutex_);
    std::tie(width, height) = LevelResolution(config_, level);
}

render::SessionConfig InteractiveViewer::CreateSessionConfig(int width, int height, int spp) const {
    ViewerConfig viewer;
    CameraState camera;
    {
        std::lock_guard<std::mutex> lock(state_mutex_);
        viewer = config_;
        camera = camera_;
    }
    return ProjectSessionConfig(viewer, camera, width, height, spp);
}

void InteractiveViewer::RenderThread() {
    rendering_viewer = this;
    {
        std::lock_guard<std::mutex> lock(state_mutex_);
        refinement_.start_time = std::chrono::steady_clock::now();
    }

    for (;;) {
        Pass pass;
        {
            std::unique_lock lock(state_mutex_);
            if (stop_requested_) break;
            if (revision_ != seen_revision_) {
                seen_revision_ = revision_;
                failed_ = false;
                refinement_.needs_restart = false;
                refinement_.complete = false;
                refinement_.current_level = 0;
                refinement_.current_sample = 0;
                refinement_.current_samples_per_pixel = 0;
                refinement_.start_time = std::chrono::steady_clock::now();
                // A motion frame of this camera is not traced again.
                if (traced_revision_ == revision_) {
                    const auto step = RefinementAfter(config_, traced_width_, traced_height_);
                    refinement_.current_level = step.level;
                    refinement_.current_sample = step.pass;
                    refinement_.complete = step.complete;
                }
            }
            const bool moving = std::chrono::steady_clock::now() < moving_until_;
            if (moving && motion_revision_ == revision_) {
                render_changed_.wait_until(lock, moving_until_);
                continue;
            }
            if (!moving && (refinement_.complete || failed_)) {
                render_changed_.wait(
                    lock, [this] { return stop_requested_ || revision_ != seen_revision_; });
                continue;
            }

            int width = 0;
            int height = 0;
            int samples = 1;
            if (moving) {
                motion_revision_ = revision_;
                std::tie(width, height) = MotionResolution(
                    samples_per_second_, config_.final_width, config_.final_height,
                    std::min(kMotionMinimumLongEdge,
                             std::max(config_.preview_width, config_.preview_height)));
            } else {
                std::tie(width, height) = LevelResolution(config_, refinement_.current_level);
                if (refinement_.current_sample != 0) samples = config_.samples_per_level;
            }
            pass.config = ProjectSessionConfig(config_, camera_, width, height, samples);
            if (moving && pass.config.backend == render::RenderBackend::Cpu)
                pass.config.tile_size = std::min(pass.config.tile_size, kMotionTileSize);
            pass.generation = preview_generation_.load();
            pass.revision = revision_;
            pass.motion = moving;
            pass_is_motion_ = moving;
            refinement_.moving = moving;
            refinement_.current_width = width;
            refinement_.current_height = height;
            refinement_.current_samples_per_pixel = samples;
        }
        RenderStep(pass);
    }
    ++preview_generation_;  // Retire any provisional pixels after a stop.
    running_ = false;
    rendering_viewer = nullptr;
}

void InteractiveViewer::RenderStep(const Pass& pass) {
    const int width = pass.config.width;
    const int height = pass.config.height;
    const auto current = [this, &pass] {
        return pass.generation == preview_generation_.load() && !stop_requested_;
    };
    const auto started = std::chrono::steady_clock::now();
    std::vector<float> pixels;
    std::string error;
    try {
        error = pass_renderer_ ? pass_renderer_(pass.config, current, pixels)
                               : RenderWithSession(pass, pixels);
    } catch (const std::exception& failure) {
        error = failure.what();
    }
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    if (!current()) return;  // Cancelled or superseded, so not a failure.
    if (error.empty() && pixels.size() != static_cast<std::size_t>(width) * height * 4)
        error = "viewer render completed without a correctly sized display buffer";

    if (!error.empty()) {
        std::scoped_lock lock(state_mutex_, frame_mutex_);
        if (!current()) return;
        last_error_ = std::move(error);  // The last good frame stays.
        failed_ = pass.revision == revision_;
        ++preview_generation_;  // Withdraw this pass's partial tiles.
        return;
    }

    const auto completed =
        std::make_shared<const FrameSnapshot>(FrameSnapshot{std::move(pixels), width, height});
    {
        // A restart and a completed-frame commit share the generation lock.
        std::scoped_lock lock(state_mutex_, frame_mutex_);
        if (!current()) return;
        frame_ = completed;
        last_error_.clear();
    }

    NotifyFrame(*completed);

    std::lock_guard<std::mutex> lock(state_mutex_);
    if (seconds > 0.0) {
        const double rate =
            static_cast<double>(width) * height * pass.config.samples_per_pixel / seconds;
        samples_per_second_ = samples_per_second_ > 0.0 ? 0.5 * (samples_per_second_ + rate) : rate;
    }
    const bool one_sample = pass.config.samples_per_pixel == 1;
    if (one_sample) {
        traced_revision_ = pass.revision;
        traced_width_ = width;
        traced_height_ = height;
    }
    if (pass.revision != revision_) return;
    const auto step = RefinementAfter(config_, width, height);
    refinement_.complete = !one_sample || step.complete;
    if (!refinement_.complete) {
        refinement_.current_level = step.level;
        refinement_.current_sample = step.pass;
    }
    refinement_.elapsed_ms = std::chrono::duration<double, std::milli>(
                                 std::chrono::steady_clock::now() - refinement_.start_time)
                                 .count();
}

std::string InteractiveViewer::RenderWithSession(const Pass& pass, std::vector<float>& out) {
    const render::SessionConfig& config = pass.config;
    const int width = config.width;
    const int height = config.height;
    const auto generation = pass.generation;
    const auto current_generation = [&] {
        return generation == preview_generation_.load() && !stop_requested_;
    };

    // One provisional radiance owner per pass. Tile workers only copy; the
    // viewer render owner processes snapshots and delivers user callbacks.
    render::DisplayBuffer preview;
    bool preview_enabled = false;
    std::shared_ptr<const FrameSnapshot> previous;
    {
        std::lock_guard<std::mutex> lock(frame_mutex_);
        // Motion passes publish whole frames only.
        preview_enabled = !pass.motion && static_cast<bool>(preview_callback_);
        previous = frame_;
    }
    if (preview_enabled) {
        try {
            preview.Initialise(width, height);
        } catch (...) {
            preview_enabled = false;  // Provisional storage is optional.
        }
    }
    std::uint64_t preview_updates = 0;
    const auto publish_preview = [&] {
        if (!preview_enabled || !current_generation()) return;
        const auto updates = preview.GetUpdateCounter();
        if (updates == preview_updates) return;
        std::vector<float> pixels;
        try {
            pixels = preview.SnapshotFloatData();
            preview_updates = updates;
            render::ApplySessionDisplayPipeline(pixels, width, height, config);
            if (previous)
                FillUnfinished(pixels, width, height, previous->pixels, previous->width,
                               previous->height);
        } catch (...) {
            // Provisional display work cannot turn a complete physical render
            // into a failed owner thread. Its final output path is unchanged.
            preview_enabled = false;
            return;
        }
        if (!std::all_of(pixels.begin(), pixels.end(),
                         [](float value) { return std::isfinite(value); }))
            return;
        try {
            PreviewCallback callback;
            {
                std::lock_guard<std::mutex> lock(frame_mutex_);
                if (!current_generation()) return;
                callback = preview_callback_;
            }
            if (callback && current_generation())
                callback(pixels.data(), width, height, generation);
        } catch (...) {
            // Preview delivery/copy is advisory; a failed consumer cannot
            // change the complete physical frame or strand the render owner.
        }
    };

    render::RenderSession* session = nullptr;
    {
        std::lock_guard<std::mutex> lock(session_mutex_);
        session_ = std::make_unique<render::RenderSession>(starfield_);
        session = session_.get();
    }
    std::string session_error;
    session->SetCompletionCallback([&](render::SessionState state, const std::string& message) {
        if (state != render::SessionState::Complete) session_error = message;
    });
    if (auto configured = session->Configure(config); !configured)
        return configured.error().Description();
    if (preview_enabled) {
        try {
            session->SetCompletedTileCallback(
                [&](int x, int y, int tile_width, int tile_height, std::span<const float> rgba) {
                    if (current_generation())
                        preview.UpdateTile(x, y, tile_width, tile_height, rgba.data());
                });
        } catch (...) {
            preview_enabled = false;
        }
    }
    if (!session->Start()) return "viewer render session could not start";
    // Stop or a camera change may have reached session_ while it was still Idle, when
    // Cancel cannot latch a request. Start resets its token; cancel the obsolete
    // generation now, while subsequent requests see a live session directly.
    if (!current_generation()) (void)session->Cancel();
    if (preview_enabled) {
        while (!session->IsComplete()) {
            publish_preview();
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
    }
    session->WaitForCompletion();
    publish_preview();
    if (session->GetState() != render::SessionState::Complete)
        return session_error.empty() ? "viewer render session failed" : session_error;
    out = session->GetDisplayBuffer().SnapshotFloatData();
    return {};
}

void InteractiveViewer::NotifyFrame(const FrameSnapshot& frame) {
    FrameCallback callback;
    {
        std::lock_guard<std::mutex> lock(frame_mutex_);
        callback = frame_callback_;
    }
    if (callback) {
        callback(frame.pixels.data(), frame.width, frame.height);
    }
}

}  // namespace sirius::app
