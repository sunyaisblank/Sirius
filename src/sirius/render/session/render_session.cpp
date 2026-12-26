// Render-session lifecycle, scene setup, tile workers and output publication.
// Pixel radiance evaluation is shared by the CPU and retained-device workers
// through pixel_shading.cpp.

#include "sirius/render/session/render_session.h"

#include "sirius/base/resource_locator.h"
#include "sirius/base/sha256.h"
#include "sirius/render/exr_writer.h"
#include "sirius/render/film_pipeline.h"
#include "sirius/render/image_buffer.h"
#include "sirius/render/png_writer.h"
#include "sirius/render/session/kerr_point_detector.h"
#include "sirius/render/trace_domain.h"

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"  // Device enumeration for backend auto-resolution.
#include "sirius/render/vulkan_renderer.h"
#endif

#include "sirius/core/camera_launch.h"
#include "sirius/core/constants.h"
#include "sirius/core/metrics/cpu_metric_factory.h"

// stb_image decoder for the starfield texture; the implementation lives once in
// stb_impl.cpp within this same library.
#include "stb_image.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace sirius::render {

using backend::GeodesicTracer;
using backend::TracerConfig;
using core::AccretionDiskD;
using core::CameraConfig;
using core::MetricId;

namespace math = core::constants::math;

namespace {
constexpr int kBloomRadius = 12;  // Pixels at 1080 lines.

// Keep exposure diagnostics distinct from the complete-frame records
// consumed by the attestation verifier.
std::ostream& EvidenceLog(int first_row, int row_count) {
    if (row_count)
        std::clog << "[Exposure rows " << first_row << ".." << first_row + row_count - 1 << "] ";
    return std::clog;
}

bool SupportsOrbitMap(core::MetricId id) {
    using core::MetricId;
    return id == MetricId::Schwarzschild || id == MetricId::Kerr ||
           id == MetricId::ReissnerNordstrom || id == MetricId::KerrNewman ||
           id == MetricId::DeSitter || id == MetricId::SchwarzschildDeSitter ||
           id == MetricId::MorrisThorne;
}

// Each phase must share the centre's reference camera. Check this before
// opening a device even when the caller renders directly to a display.
bool SharesOrbit(const SessionConfig& config) {
    if (!config.frame_timing || config.frame_timing->camera_samples.empty()) return false;
    const bool spherical = OrbitCache::Spherical(config);
    const auto reference = OrbitCache::ReferenceCamera(config, spherical, config.cache_disk_events);
    return std::ranges::all_of(config.frame_timing->camera_samples, [&](const auto& camera) {
        return OrbitCache::ReferenceCamera(camera, spherical, config.cache_disk_events) ==
               reference;
    });
}

// A forwarding tile callback can be nested (inner retained session -> outer
// session). Neither owner can join the thread currently executing its callback.
struct TileCallbackFrame {
    const RenderSession* session;
    TileCallbackFrame* previous;
};
thread_local TileCallbackFrame* tile_callback_frame = nullptr;

core::MetricConstructionParameters MetricConstructionParametersFor(const SessionConfig& config) {
    core::MetricConstructionParameters parameters;
    parameters.mass = config.black_hole_mass;
    parameters.dimensionless_spin = config.black_hole_spin;
    parameters.dimensionless_charge = config.black_hole_charge;
    parameters.cosmological_constant = config.cosmological_constant;
    parameters.throat_radius = config.throat_radius;
    parameters.wormhole_topology = config.wormhole_topology;
    parameters.warp_velocity = config.warp_velocity;
    parameters.bubble_radius = config.bubble_radius;
    parameters.bubble_sigma = config.bubble_sigma;
    return parameters;
}

// Load failures name the file, so the operator can tell which sky is meant.
base::Expected<std::shared_ptr<const detail::SkyImage>> DecodeSky(const std::string& path) {
    const auto fail = [&](const std::string& reason) {
        return base::Fail(base::ErrorDomain::kIo, "load sky image", path + ": " + reason);
    };
    std::ifstream file(std::filesystem::path(path), std::ios::binary | std::ios::ate);
    if (!file) return fail("missing or unreadable");
    const auto size = static_cast<std::streamoff>(file.tellg());
    if (size <= 0 || size > std::numeric_limits<int>::max()) return fail("unsupported file size");
    std::vector<unsigned char> bytes(static_cast<std::size_t>(size));
    file.seekg(0);
    if (!file.read(reinterpret_cast<char*>(bytes.data()), size)) return fail("cannot be read");

    // Bound the decoded size before allocating it.
    constexpr int kMaximumWidth = 32768;
    const auto shape_issue = [](int width, int height) -> const char* {
        if (width < 2 || width > kMaximumWidth || width != 2 * height)
            return "a sky must be twice as wide as it is high, and at most 32768 wide";
        return nullptr;
    };
    int width = 0, height = 0, channels = 0;
    std::shared_ptr<const float[]> linear;
    constexpr std::array<unsigned char, 4> exr{0x76, 0x2f, 0x31, 0x01};
    if (bytes.size() >= exr.size() && std::equal(exr.begin(), exr.end(), bytes.begin())) {
        auto decoded = ReadLinearSky(bytes);
        if (!decoded) return fail(decoded.error());
        width = decoded->width;
        height = decoded->height;
        if (const char* issue = shape_issue(width, height)) return fail(issue);
        linear = std::move(decoded->rgb);
    } else {
        const int length = static_cast<int>(bytes.size());
        if (!stbi_info_from_memory(bytes.data(), length, &width, &height, &channels))
            return fail("not a PNG, JPEG, HDR or EXR image");
        if (const char* issue = shape_issue(width, height)) return fail(issue);
        if (!stbi_is_hdr_from_memory(bytes.data(), length)) {
            // Keep the decoder allocation instead of copying a second RGBA image.
            auto* data = stbi_load_from_memory(bytes.data(), length, &width, &height, &channels, 4);
            if (!data) return fail(stbi_failure_reason());
            return std::make_shared<const detail::SkyImage>(
                std::shared_ptr<const unsigned char[]>(data, stbi_image_free), width, height);
        }
        auto* data = stbi_loadf_from_memory(bytes.data(), length, &width, &height, &channels, 3);
        if (!data) return fail(stbi_failure_reason());
        linear = std::shared_ptr<const float[]>(data, stbi_image_free);
    }
    const auto values = static_cast<std::size_t>(width) * height * 3;
    for (std::size_t i = 0; i < values; ++i)
        if (!(linear[static_cast<std::ptrdiff_t>(i)] >= 0) ||
            !std::isfinite(linear[static_cast<std::ptrdiff_t>(i)]))
            return fail("contains a negative or non-finite value");
    return std::make_shared<const detail::SkyImage>(std::move(linear), width, height);
}
}  // namespace

std::unique_ptr<core::IMetric> detail::CreateSessionMetric(const SessionConfig& config) {
    return core::CreateCpuMetric(config.metric_id, MetricConstructionParametersFor(config));
}

std::uint64_t SkyAdmissionTexels(const std::string& path) {
    int width = 0, height = 0, channels = 0;
    std::uint64_t cost = 1;
    if (const auto size = ExrImageSize(path)) {
        width = size->first;
        height = size->second;
        cost = 3;
    } else {
        if (!stbi_info(path.c_str(), &width, &height, &channels)) return 0;
        if (stbi_is_hdr(path.c_str())) cost = 3;
    }
    if (width <= 0 || height <= 0) return 0;
    return cost * static_cast<std::uint64_t>(width) * static_cast<std::uint64_t>(height);
}

int DisplayWorkers(const SessionConfig& config) {
    if (!config.enable_parallel_rendering) return 1;
    if (config.thread_count > 0) return config.thread_count;
    return std::max(1, static_cast<int>(std::thread::hardware_concurrency()) - 1);
}

void ApplySessionDisplayPipeline(std::vector<float>& pixels, int width, int height,
                                 const SessionConfig& config) {
    core::PostProcessConfig postprocess_config;
    postprocess_config.wrap_horizontal = config.lens_type == core::LensType::Equirectangular;
    postprocess_config.tonemapper = config.tonemapper;
    postprocess_config.exposure = config.exposure;
    postprocess_config.gamma = 1.0f;  // Viewer shader/writers own transfer encoding.
    postprocess_config.enable_bloom = config.enable_bloom;
    if (config.enable_bloom) {
        postprocess_config.bloom_intensity = config.bloom_intensity;
        postprocess_config.bloom_threshold = config.bloom_threshold;
        postprocess_config.bloom_radius = kBloomRadius;
        postprocess_config.bloom_scale = static_cast<float>(height) / 1080.0f;
    }
    postprocess_config.saturation = config.saturation;
    postprocess_config.contrast = config.contrast;
    postprocess_config.gain = 1.0f;
    const int workers = DisplayWorkers(config);
    core::PostProcessor::Process(pixels, width, height, postprocess_config, workers);
    if (config.enable_film_finish) {
        FilmPipeline film(config.film_config);
        const auto seed =
            config.frame_timing ? static_cast<std::uint32_t>(config.frame_timing->index) : 0u;
        film.Apply(pixels.data(), width, height, seed, workers, postprocess_config.wrap_horizontal);
    }
}

RenderSession::~RenderSession() {
    (void)Cancel();
    WaitForCompletion();
    probe_workers_.reset();
}

base::Expected<void> RenderSession::Configure(const SessionConfig& config) {
    std::lock_guard<std::mutex> lock(lifecycle_mutex_);
    if (fsm_.GetState() != SessionState::Idle || render_thread_.joinable() || join_in_progress_) {
        return base::Fail(base::ErrorDomain::kConfiguration, "configure render session",
                          "session is not idle");
    }
    if (const auto issue = SessionConfigIssue(config); issue.has_value()) {
        return base::Fail(base::ErrorDomain::kConfiguration, "configure render session", *issue);
    }
    if (first_row_ < 0 || row_count_ < 0 || row_count_ > config.height ||
        first_row_ > config.height - row_count_ || (!row_count_ && first_row_) ||
        (row_count_ && (config.orbit_cache || (config.frame_timing && exposure_sum_.empty()))) ||
        (!exposure_sum_.empty() &&
         (!config.stream_orbit || config.frame_timing->bands != 1 ||
          exposure_sum_.size() != 3ull * config.width * (row_count_ ? row_count_ : config.height))))
        return base::Fail(base::ErrorDomain::kConfiguration, "configure render session",
                          "invalid exposure row range");
    // All poses related by scene symmetries share the per-pixel events.
    const bool exposure = config.frame_timing && !config.frame_timing->camera_samples.empty();
    const bool separate =
        exposure && !config.stream_orbit && (!config.orbit_cache || !SharesOrbit(config));
    if (external_step_executor_ &&
        (config.backend != RenderBackend::Vulkan || separate || device_workers_ < 1 ||
         device_workers_ > 256 || device_tile_edge_ < 1 || device_tile_edge_ > 4096))
        return base::Fail(base::ErrorDomain::kConfiguration, "configure device workers",
                          "invalid execution backend or worker bounds");
    config_ = config;
    separate_exposure_ = separate;
    return {};
}

bool RenderSession::Start() {
    std::lock_guard<std::mutex> lock(lifecycle_mutex_);
    if (fsm_.GetState() != SessionState::Idle || render_thread_.joinable() || join_in_progress_) {
        return false;
    }
    progress_.GetCancellationToken().Reset();
    stop_workers_ = false;
    try {
        render_thread_ = std::thread([this] { RunSession(); });
    } catch (...) {
        return false;
    }
    return true;
}

void RenderSession::RunSession() {
    started_ = std::chrono::steady_clock::now();
    try {
        if (!fsm_.Process(SessionEvent::Start)) {
            error_message_ = "render session could not enter Initialising";
            fsm_.ForceState(SessionState::Failed);
            OnSessionEnd(SessionState::Failed);
        }
    } catch (const std::exception& error) {
        error_message_ = std::string("unhandled render exception: ") + error.what();
        if (!IsTerminal(fsm_.GetState())) {
            fsm_.ForceState(SessionState::Failed);
            OnSessionEnd(SessionState::Failed);
        }
    } catch (...) {
        error_message_ = "unhandled non-standard render exception";
        if (!IsTerminal(fsm_.GetState())) {
            fsm_.ForceState(SessionState::Failed);
            OnSessionEnd(SessionState::Failed);
        }
    }
}

bool RenderSession::Cancel() {
    const SessionState state = fsm_.GetState();
    if (IsTerminal(state) || state == SessionState::Completing) {
        return false;
    }
    if (state == SessionState::Idle) {
        std::lock_guard<std::mutex> lock(lifecycle_mutex_);
        if (!render_thread_.joinable() && !join_in_progress_) {
            return false;
        }
    }
    RequestStop();
    return true;
}

void RenderSession::RequestStop() {
    progress_.GetCancellationToken().Cancel();
    stop_workers_ = true;
    // A published sample may still be Idle. Its token must stay cancelled
    // even when it has not yet entered the first state transition.
    if (auto sample = active_sample_.load()) sample->RequestStop();
}

void RenderSession::WaitForCompletion() {
    for (auto* frame = tile_callback_frame; frame; frame = frame->previous)
        if (frame->session == this) return;
    std::unique_lock<std::mutex> lock(lifecycle_mutex_);
    const std::thread::id caller = std::this_thread::get_id();
    if (join_in_progress_) {
        if (caller == render_thread_id_) {
            return;
        }
        lifecycle_cv_.wait(lock, [this] { return !join_in_progress_; });
        return;
    }
    if (!render_thread_.joinable() || render_thread_.get_id() == caller) {
        return;
    }

    render_thread_id_ = render_thread_.get_id();
    std::thread completed_thread = std::move(render_thread_);
    join_in_progress_ = true;
    lock.unlock();
    completed_thread.join();
    lock.lock();
    join_in_progress_ = false;
    render_thread_id_ = {};
    lock.unlock();
    lifecycle_cv_.notify_all();
}

std::optional<std::string> SessionConfigIssue(const SessionConfig& config) {
    const SessionConfig defaults;
    const auto finite = [](double value) { return std::isfinite(value); };
    const auto in_range = [&finite](double value, double minimum, double maximum) {
        return finite(value) && value >= minimum && value <= maximum;
    };

    if (config.width < 1 || config.width > 8192 || config.height < 1 || config.height > 8192) {
        return "width and height must each be between 1 and 8192";
    }
    if (config.tile_size < 1 || config.tile_size > 256 ||
        (config.tile_size & (config.tile_size - 1)) != 0) {
        return "tile size must be a power of two between 1 and 256";
    }
    if (config.samples_per_pixel < 1 || config.samples_per_pixel > 4096) {
        return "samples per pixel must be between 1 and 4096";
    }
    if (auto issue = core::SkySettingsIssue(
            config.sky, config.opposite_sky, config.metric_id,
            config.wormhole_topology == WormholeTopology::TwoSheet,
            !config.point_starfield && core::color_modes::IsLinearLight(config.color_mode)))
        return std::string(*issue);
    if (!config.sky_path.empty() &&
        (config.point_starfield || !core::color_modes::IsLinearLight(config.color_mode)))
        return "a sky image requires a TrueColor texture sky";
    if (!finite(config.camera_roll_degrees)) return "camera roll must be finite";
    if (!core::ValidDiskOuterM(config.disk_outer_m))
        return "disk outer radius must be greater than 11 M and below 200 M";
    if (!config.enable_disk && config.disk_outer_m != core::kDefaultDiskOuterM)
        return "disk outer radius requires disk emission";
    if (!finite(config.observer_time_m)) return "invalid disk observer time";
    if (config.cache_disk_events &&
        (!config.enable_disk || config.enable_volumetric_disk ||
         (config.metric_id != MetricId::Kerr && config.metric_id != MetricId::Schwarzschild)))
        return "thermal event maps require a Kerr or Schwarzschild thin disk";
    if (config.HasDiskClock()) {
        if ((config.metric_id != MetricId::Kerr && config.metric_id != MetricId::Schwarzschild) ||
            !config.enable_disk || config.enable_volumetric_disk || config.enable_turbulence ||
            !core::color_modes::IsLinearLight(config.color_mode) || config.point_starfield ||
            config.ray_bundles)
            return "timed disk emission requires a Kerr or Schwarzschild TrueColor thin disk with "
                   "texture sky";
        if (!config.disk_atmosphere.colour.Valid()) return "invalid disk colour correction";
        const auto inner = core::relativity::TryKerrIscoRadius(1, config.black_hole_spin);
        if (!inner ||
            !core::DiskSurfaceStructure::Create(config.disk_structure, config.black_hole_spin,
                                                *inner, config.disk_outer_m))
            return "invalid disk temperature structure";
        if (config.disk_emission && !config.disk_emission->Valid(config.disk_outer_m))
            return "invalid diskEmission clock or ring profiles";
        if (config.disk_emission && !config.disk_spots.empty() &&
            config.disk_emission->time_per_frame_m != config.disk_spots.front().time_per_frame_m)
            return "diskEmission and spots must share timePerFrameM";
        for (const auto& spot : config.disk_spots) {
            if (!spot.Frequency(config.black_hole_spin, config.disk_outer_m))
                return "diskSpot requires a valid profile centred between the ISCO and the disk "
                       "outer edge";
            if (spot.time_per_frame_m != config.disk_spots.front().time_per_frame_m)
                return "all disk spots must share timePerFrameM";
        }
    }
    if (config.stream_orbit && (config.orbit_cache || !SharesOrbit(config)))
        return "streamed shutter requires one shared camera geometry without a resident map";
    if (config.stream_groups &&
        (config.orbit_cache || config.stream_orbit || !config.frame_timing ||
         config.frame_timing->camera_samples.empty()))
        return "grouped shutter requires an independent exposure without a resident map";
    if (config.orbit_cache || config.stream_orbit || config.stream_groups) {
        if (config.metric_id == MetricId::MorrisThorne && config.backend != RenderBackend::Cpu)
            return "Morris-Thorne orbit maps require the CPU tracer";
        if (!SupportsOrbitMap(config.metric_id) || config.point_starfield || config.ray_bundles ||
            (config.enable_volumetric_disk && config.backend != RenderBackend::Cpu) ||
            config.enable_turbulence || !core::color_modes::IsLinearLight(config.color_mode))
            return "orbit cache requires a non-flat Kerr-Schild or Ellis TrueColor texture scene "
                   "without bundles, Vulkan volume transfer or turbulence";
        const auto bytes = OrbitCache::RequiredBytes(
            config.width, config.height, config.samples_per_pixel, config.enable_volumetric_disk);
        if (config.orbit_cache && bytes > config.orbit_cache->Budget())
            return "orbit cache requires " + std::to_string(bytes) + " bytes";
    }
    if (config.ray_bundles && config.metric_id != MetricId::Minkowski &&
        config.metric_id != MetricId::Schwarzschild && config.metric_id != MetricId::Kerr) {
        return "ray-bundle curvature transport is represented only for Minkowski, Schwarzschild, "
               "and Kerr";
    }
    if (config.thread_count < 0 || config.thread_count > 1024) {
        return "thread count must be between 0 and 1024";
    }
    if (!config.enable_parallel_rendering && config.thread_count != 0) {
        return "thread count requires parallel CPU rendering";
    }
    if (config.point_starfield) {
        if (!core::IsRepresentedPointStarfieldConfig(config.point_starfield_config)) {
            return "point-starfield parameters are outside the represented domain";
        }
    } else if (config.point_starfield_config != defaults.point_starfield_config) {
        return "point-starfield parameters require point-starfield mode";
    }
    if (config.frame_timing &&
        (config.frame_timing->index < 0 || !std::isfinite(config.frame_timing->fps) ||
         config.frame_timing->fps <= 0.0))
        return "sequence timing requires a nonnegative frame and finite positive fps";
    if (config.frame_timing) {
        const auto& timing = *config.frame_timing;
        if (timing.shot) {
            const auto& shot = *timing.shot;
            if (shot.name.empty() || shot.first < 0 || timing.index < shot.first ||
                timing.index - shot.first >= shot.frames)
                return "sequence frame must belong to its named shot";
        }
        const auto count = timing.camera_samples.size();
        if (timing.bands < 1 || timing.bands > config.height || count % timing.bands != 0 ||
            !std::isfinite(timing.readout_frames) || std::abs(timing.readout_frames) > 1 ||
            (timing.bands == 1) != (timing.readout_frames == 0) || (timing.bands > 1 && count == 0))
            return "invalid rolling shutter bands or readout duration";
        const auto valid_clock = [count](const auto& centre, const auto& samples) {
            if (!centre) return samples.empty();
            return core::ValidSceneFrame(*centre) && samples.size() == count &&
                   std::all_of(samples.begin(), samples.end(), core::ValidSceneFrame);
        };
        if (!valid_clock(timing.scene_frame, timing.scene_samples))
            return "invalid scene frame or mismatched source samples";
        if (!valid_clock(timing.camera_frame, timing.camera_source_samples))
            return "invalid camera frame or mismatched source samples";
        if (timing.grade_frame && !core::ValidSceneFrame(*timing.grade_frame))
            return "invalid grade frame";
        if (!timing.shutter_profile.empty() &&
            (timing.shutter_profile.size() != timing.SamplesPerBand() ||
             !core::ValidShutterProfile(timing.shutter_profile)))
            return "invalid shutter profile or mismatched camera samples";
        if (count == 0) {
            if (timing.shutter_angle != 0) return "shutter angle requires camera samples";
        } else {
            if (!core::color_modes::IsLinearLight(config.color_mode))
                return "camera shutter requires TrueColor radiance";
            const bool instantaneous = timing.bands > 1 && timing.SamplesPerBand() == 1;
            if (count < 2 || count > 4096 ||
                (instantaneous ? timing.shutter_angle != 0
                               : !(timing.shutter_angle > 0 && timing.shutter_angle <= 360)))
                return "invalid camera shutter angle or sample count";
            auto sample = config;
            sample.frame_timing.reset();
            sample.stream_orbit = false;
            sample.stream_groups = false;
            for (const auto& camera : timing.camera_samples) {
                if (camera.lens_type != config.lens_type) return "shutter cannot switch lens type";
                static_cast<SessionCamera&>(sample) = camera;
                if (auto issue = SessionConfigIssue(sample)) return "shutter sample: " + *issue;
            }
        }
    }
    if (config.write_output) {
        if (config.output_path.empty() || config.output_path.find('\0') != std::string::npos) {
            return "output path must not be empty or contain a null byte";
        }
        std::string extension;
        if (const auto dot = config.output_path.rfind('.'); dot != std::string::npos) {
            extension = config.output_path.substr(dot);
            std::transform(extension.begin(), extension.end(), extension.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        }
        if (extension != ".ppm" && extension != ".png" && extension != ".exr") {
            return "output path extension must be .ppm, .png, or .exr";
        }
    } else if (config.output_path != defaults.output_path) {
        return "output path requires file output";
    }

    switch (config.backend) {
        case RenderBackend::Cpu:
        case RenderBackend::Vulkan:
            break;
        default:
            return "invalid render backend";
    }
    if (config.backend == RenderBackend::Vulkan &&
        (config.tile_size != defaults.tile_size || config.thread_count != defaults.thread_count ||
         config.enable_parallel_rendering != defaults.enable_parallel_rendering)) {
        return "CPU tile and thread controls are not represented by the device-governed Vulkan "
               "backend";
    }
    switch (config.wormhole_topology) {
        case WormholeTopology::OneSheetCapture:
        case WormholeTopology::TwoSheet:
            break;
        default:
            return "invalid wormhole topology";
    }
    const core::MetricConstructionParameters metric_parameters =
        MetricConstructionParametersFor(config);
    if (const auto issue =
            core::MetricConstructionParameterIssue(config.metric_id, metric_parameters);
        issue.has_value()) {
        return std::string(*issue);
    }

    const core::MetricObserverRadiusIssue observer_radius_issue =
        core::MetricObserverRadiusIssueFor(config.metric_id, config.black_hole_mass,
                                           config.cosmological_constant, config.observer_distance,
                                           config.throat_radius, config.bubble_radius,
                                           config.bubble_sigma);
    if (observer_radius_issue == core::MetricObserverRadiusIssue::CosmologicalHorizon) {
        return "positive-lambda observer must remain inside the cosmological trace boundary";
    }
    if (observer_radius_issue != core::MetricObserverRadiusIssue::None ||
        !finite(config.observer_inclination) ||
        config.observer_inclination <= 0.1 * math::kPi / 180.0 ||
        config.observer_inclination >= 179.9 * math::kPi / 180.0 ||
        !finite(config.observer_azimuth) || std::abs(config.observer_azimuth) > 2.0 * math::kPi ||
        !finite(config.camera_fov) || config.camera_fov < 1.0f ||
        config.camera_fov > core::MaximumRenderFov(config.lens_type)) {
        return "observer distance, angles, or field of view is outside the represented domain";
    }
    const double bundle_angular_size = PixelAngularSize(config);
    if (config.ray_bundles && bundle_angular_size > 0.1) {
        return "ray-bundle angular extent exceeds the represented linear-deviation domain";
    }
    const double beta_squared = config.camera_beta_forward * config.camera_beta_forward +
                                config.camera_beta_up * config.camera_beta_up +
                                config.camera_beta_right * config.camera_beta_right;
    if (!finite(beta_squared) || beta_squared >= 1.0) {
        return "camera beta magnitude must be finite and below one";
    }
    switch (config.lens_type) {
        case core::LensType::Pinhole:
        case core::LensType::ThinLens:
        case core::LensType::Equirectangular:
        case core::LensType::Fisheye:
            break;
        default:
            return "invalid lens model";
    }
    if (!in_range(config.camera_focal_length, std::numeric_limits<float>::min(), 10000.0) ||
        !in_range(config.camera_aperture, std::numeric_limits<float>::min(), 128.0) ||
        !in_range(config.camera_focus_distance, std::numeric_limits<float>::min(), 1.0e6)) {
        return "camera focal length, aperture, or focus distance is outside the represented domain";
    }
    if (const auto issue =
            core::LensSpecificParameterIssue(config.lens_type, config.camera_focal_length,
                                             config.camera_aperture, config.camera_focus_distance);
        issue.has_value()) {
        return std::string(*issue);
    }
    if (const auto issue = core::ThinLensGeometryIssue(
            config.lens_type, config.observer_distance, config.camera_focal_length,
            config.camera_aperture, config.camera_focus_distance);
        issue.has_value()) {
        return std::string(*issue);
    }

    switch (config.temperature_model) {
        case DiskTemperatureModel::NovikovThorne:
        case DiskTemperatureModel::ShakuraSunyaev:
            break;
        default:
            return "invalid disk temperature model";
    }
    if (!finite(config.disk_temperature_scale) || config.disk_temperature_scale < 100.0f ||
        config.disk_temperature_scale > 1.0e8f) {
        return "disk temperature scale must be between 100 and 100000000 Kelvin";
    }
    if (config.enable_disk &&
        core::DiskSupportFor(config.metric_id) != core::DiskSupport::PageThorne) {
        return "the selected metric has no represented accretion-disk emission model";
    }
    if (!config.enable_disk &&
        (config.temperature_model != DiskTemperatureModel::NovikovThorne ||
         config.disk_temperature_scale != core::kDefaultDiskTemperatureKelvin)) {
        return "disk temperature model and scale require disk emission";
    }
    if (!config.enable_disk && !config.doppler_beaming) {
        return "Doppler-beaming control requires disk emission";
    }
    if (config.enable_corona) {
        return "corona emission requires frequency-dependent covariant Compton transfer, which "
               "is not represented";
    }
    if (!config.enable_disk && (config.enable_volumetric_disk || config.enable_turbulence)) {
        return "volumetric disk and turbulence require the disk";
    }
    if (!config.enable_volumetric_disk && config.enable_turbulence) {
        return "turbulence requires volumetric transfer";
    }
    if (config.volumetric_samples < 1 || config.volumetric_samples > 4096 ||
        !finite(config.volumetric_h_over_r) || config.volumetric_h_over_r < 0.01f ||
        config.volumetric_h_over_r > 0.5f || !finite(config.volumetric_h_power) ||
        config.volumetric_h_power < -2.0f || config.volumetric_h_power > 4.0f ||
        !finite(config.volumetric_tau_midplane) || config.volumetric_tau_midplane < 0.0f ||
        config.volumetric_tau_midplane > 1.0e6f) {
        return "volumetric transfer parameters are outside the represented domain";
    }
    if (!config.enable_volumetric_disk &&
        (config.volumetric_h_over_r != defaults.volumetric_h_over_r ||
         config.volumetric_h_power != defaults.volumetric_h_power ||
         config.volumetric_tau_midplane != defaults.volumetric_tau_midplane ||
         config.volumetric_samples != defaults.volumetric_samples)) {
        return "volumetric parameters require volumetric transfer";
    }

    switch (config.color_mode) {
        case core::color_modes::Mode::TrueColor:
        case core::color_modes::Mode::TemperatureMap:
        case core::color_modes::Mode::RedshiftMap:
        case core::color_modes::Mode::Polarisation:
        case core::color_modes::Mode::Bolometric:
            break;
        default:
            return "invalid colour mode";
    }
    const bool polarisation_mode = config.color_mode == core::color_modes::Mode::Polarisation;
    if (!config.enable_disk && config.color_mode != core::color_modes::Mode::TrueColor) {
        return "diagnostic colour modes require disk emission";
    }
    if (config.enable_polarisation != polarisation_mode) {
        return "polarisation transport and colour mode must be enabled together";
    }
    if (polarisation_mode) {
        if (!config.enable_disk) {
            return "polarisation requires the thin accretion disk";
        }
        if (config.enable_volumetric_disk) {
            return "polarisation is not represented for volumetric transfer";
        }
        if (config.metric_id != MetricId::Schwarzschild && config.metric_id != MetricId::Kerr) {
            return "polarisation is represented only for Schwarzschild and Kerr";
        }
        if (config.enable_motion_blur) {
            return "polarisation is not represented with temporal disk motion blur";
        }
    }
    switch (config.tonemapper) {
        case core::TonemapType::None:
        case core::TonemapType::Reinhard:
        case core::TonemapType::AcesFit:
        case core::TonemapType::Filmic:
        case core::TonemapType::Exposure:
            break;
        default:
            return "invalid tonemapper";
    }
    if (!in_range(config.exposure, std::numeric_limits<float>::min(), 100.0) ||
        !in_range(config.bloom_intensity, 0.0, 5.0) ||
        !in_range(config.bloom_threshold, 0.0, 100.0) || !in_range(config.contrast, 0.0, 4.0) ||
        !in_range(config.saturation, 0.0, 4.0)) {
        return "display-pipeline parameters are outside the represented domain";
    }
    if (!config.enable_bloom && (config.bloom_intensity != defaults.bloom_intensity ||
                                 config.bloom_threshold != defaults.bloom_threshold)) {
        return "bloom intensity and threshold require bloom";
    }
    if (!config.enable_motion_blur &&
        (config.shutter_time != defaults.shutter_time ||
         config.motion_blur_samples != defaults.motion_blur_samples)) {
        return "motion-blur parameters require temporal integration";
    }
    if (config.enable_motion_blur) {
        if (!in_range(config.shutter_time, 0.0, 1000.0) || config.motion_blur_samples < 1 ||
            config.motion_blur_samples > 4096) {
            return "motion-blur parameters are outside the represented domain";
        }
        return "motion blur is not available for a still: the stationary disk needs a "
               "time-dependent emissivity model to change over a shutter. For camera or disk-clock "
               "motion blur use 'sirius render --sequence <file>' with a \"shutter\" entry "
               "(angle and samples)";
    }
    if (config.enable_film_finish) {
        if (!IsRepresentedFilmConfig(config.film_config)) {
            return "film-finish parameters are outside the represented domain";
        }
    } else if (config.film_config != defaults.film_config) {
        return "film-finish parameters require the film finish";
    }
    if (config.enable_jets) {
        return "relativistic jets require covariant geodesic radiative transfer, which is not "
               "represented";
    }
    return std::nullopt;
}

// =============================================================================
// FSM wiring.
// =============================================================================
void RenderSession::SetupActions() {
    fsm_.SetEntryAction([this](SessionState state) { OnEnterState(state); });

    fsm_.SetTransitionAction([this](SessionState from, SessionEvent event, SessionState to) {
        if (config_.verbose_diagnostics) {
            const auto component = external_step_executor_ ? "[Vulkan worker] " : "[Session] ";
            std::clog << component << StateName(from) << " --" << EventName(event) << "--> "
                      << StateName(to) << std::endl;
        }
    });
}

void RenderSession::OnEnterState(SessionState state) {
    switch (state) {
        case SessionState::Initialising: {
            auto initialised = Initialise();
            if (!initialised) {
                RecordFailure(initialised.error());
                fsm_.Process(progress_.GetCancellationToken().IsCancelled() ? SessionEvent::Cancel
                                                                            : SessionEvent::Error);
            }
            break;
        }
        case SessionState::Scheduling:
            ScheduleNextTile();
            break;
        case SessionState::Rendering:
            // Tile is being processed.
            break;
        case SessionState::Completing: {
            auto written = WriteOutput();
            if (!written) {
                RecordFailure(written.error());
                fsm_.Process(SessionEvent::Error);
            }
            break;
        }
        case SessionState::Complete:
        case SessionState::Failed:
        case SessionState::Cancelled:
            OnSessionEnd(state);
            break;
        case SessionState::Idle:
            break;
        default:
            SIRIUS_ASSERT(false);
            break;
    }
}

// =============================================================================
// Initialisation.
// =============================================================================
namespace {
struct OrbitLease {
    std::atomic_flag& busy;
    ~OrbitLease() { busy.clear(); }
};

struct MapStagingFile {
    const std::string& path;
    std::ofstream& stream;
    ~MapStagingFile() {
        if (stream.is_open()) stream.close();
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    }
};
}  // namespace

// Increment the version for changes to sampling, transport, terminal shading
// or the wire format. Compare against the requested scene, never size buffers
// or select physics from a file.
std::string OrbitCache::MapHeader(const Key& key) {
    const auto& c = key.camera;
    std::ostringstream out;
    out.imbue(std::locale::classic());
    if (key.device) {
        // Bind all DeviceInfo fields, including enabled logical-device arithmetic.
        // Keep hardware identifiers out of the clear-text header.
        const auto& device = *key.device;
        const auto& d = device.info;
        std::ostringstream identity;
        identity.imbue(std::locale::classic());
        identity << std::quoted(d.name) << ' ' << std::quoted(d.driver_name) << ' '
                 << std::quoted(d.driver_info) << ' ' << static_cast<int>(d.kind) << ' '
                 << d.vendor_id << ' ' << d.device_id << ' ' << d.api_version << ' ' << d.driver_id
                 << ' ' << d.device_local_bytes << ' ' << d.render_memory_bytes << ' '
                 << d.supports_fp64 << d.supports_int64 << d.preserves_fp32_denormals
                 << d.rounds_fp32_to_nearest << d.rounds_fp64_to_nearest
                 << d.preserves_fp32_signed_zero_inf_nan << d.fma_fp32_enabled;
        for (const auto byte : d.device_uuid) identity << ' ' << static_cast<unsigned>(byte);
        for (const auto byte : d.driver_uuid) identity << ' ' << static_cast<unsigned>(byte);
        out << "Sirius-Vulkan-orbit-v1 " << base::Sha256Hex(identity.str()).value() << ' '
            << device.index << ' ' << device.precision << ' ' << device.certified_escape << ' ';
    } else {
        out << "Sirius-CPU-orbit-v1 ";
    }
    if (key.volume) {
        const auto& v = *key.volume;
        out << "kerr-volume-v1 " << std::hexfloat << v.height << ' ' << v.power << ' ' << v.tau
            << ' ' << v.samples << ' ';
    } else if (key.metric == core::MetricId::MorrisThorne)
        out << "ellis-v2 " << std::hexfloat << key.throat_radius << ' '
            << (key.topology == WormholeTopology::TwoSheet ? "two " : "one ");
    else if (!key.device && key.metric == core::MetricId::Kerr)
        out << (!key.disk      ? "kerr-image-v2 "
                : key.evolving ? "kerr-retarded-v3 "
                               : "kerr-stationary-v2 ");
    else if (!key.device && key.metric == core::MetricId::Schwarzschild && key.disk)
        out << "schwarzschild-disk-v1 ";
    else if (key.spherical)
        out << (!key.device && key.metric == core::MetricId::Schwarzschild ? "spherical-v2 "
                                                                           : "spherical-v1 ");
    // Sky records hold a direction, frequency ratio and footprint. Earlier maps
    // held frames to project on replay, and must not be read as these.
    out << "sky-footprint-v1 ";
    // Stationary disk and volume records hold finished radiance. Untagged maps
    // hold the bolometric look, which is still available by name.
    if (key.colour == core::color_modes::Mode::TrueColor && key.disk && !key.evolving)
        out << "visible-band-v1 ";
    // Event records gained the emission cosine; shorter ones must not replay.
    if (key.disk && key.evolving) out << "emission-cosine-v1 ";
    // Charge and cosmological terms only apply to their respective sectors.
    if (key.metric == core::MetricId::ReissnerNordstrom || key.metric == core::MetricId::KerrNewman)
        out << "charge " << std::hexfloat << key.charge << ' ';
    if (key.metric == core::MetricId::DeSitter ||
        key.metric == core::MetricId::SchwarzschildDeSitter)
        out << "lambda " << std::hexfloat << key.lambda << ' ';
    if (key.disk_outer_m != core::kDefaultDiskOuterM)
        out << "outer-m " << std::hexfloat << key.disk_outer_m << ' ';
    if (c.camera_roll_degrees != 0)
        out << "roll-deg " << std::hexfloat << c.camera_roll_degrees << ' ';
    out << std::hexfloat << key.width << ' ' << key.height << ' ' << key.spp << ' '
        << static_cast<int>(key.metric) << ' ' << key.mass << ' ' << key.spin << ' ' << key.disk
        << ' ' << key.beaming << ' ' << key.evolving << ' ' << static_cast<int>(key.model) << ' '
        << c.disk_temperature_scale << ' ' << c.observer_distance << ' ' << c.observer_inclination
        << ' ' << c.camera_fov << ' ' << c.camera_beta_forward << ' ' << c.camera_beta_up << ' '
        << c.camera_beta_right << ' ' << static_cast<int>(c.lens_type) << ' '
        << c.camera_focal_length << ' ' << c.camera_aperture << ' ' << c.camera_focus_distance
        << '\n';
    return out.str();
}

std::pair<std::string, std::uint64_t> OrbitCache::FileIdentity(
    const SessionConfig& config, const std::optional<Device>& device) {
    const auto key = MakeKey(config, device);
    const auto header = MapHeader(key);
    const auto count = key.WireCount();
    return {base::Sha256Hex(header).value(), header.size() + count * sizeof(Record) + 32};
}

// Transfer only active fields, with deterministic zero padding. In particular,
// never write the inactive tail of the sample union or a compiler's struct layout.
bool OrbitCache::TransferRecord(Storage& storage, Record& record, bool reading, const Key& key,
                                std::size_t index) {
    static_assert(sizeof(double) == 8 && sizeof(float) == 4 &&
                  std::numeric_limits<double>::is_iec559 && std::numeric_limits<float>::is_iec559);
    std::size_t offset = 0;
    auto field = [&](auto& value) {
        using T = std::remove_reference_t<decltype(value)>;
        using Bits = std::array<std::uint8_t, sizeof(T)>;
        Bits bits{};
        if (!reading) bits = std::bit_cast<Bits>(value);
        for (std::size_t i = 0; i < bits.size(); ++i) {
            const auto j = std::endian::native == std::endian::little ? i : bits.size() - 1 - i;
            if (reading)
                bits[j] = record[offset++];
            else
                record[offset++] = bits[j];
        }
        if (reading) value = std::bit_cast<T>(bits);
        if constexpr (std::is_integral_v<T>)
            return true;
        else
            return std::isfinite(value);
    };
    // Verification uses scratch records without allocating a resident map.
    const bool layer = key.volume && index >= key.PlaneSize();
    Sample scratch;
    auto& sample = !layer && storage.samples ? storage.samples[index] : scratch;
    if (layer && !reading) {
        const auto& fg = storage.foreground[index - key.PlaneSize()];
        sample.scale = fg.depth;
        sample.rgb = fg.rgb;
    }
    if (!field(sample.scale)) return false;
    if (layer) {
        // The second plane stores optical depth and premultiplied
        // foreground emission. Never interpret it as sky geometry.
        if (sample.scale < 0 || sample.scale > TracerConfig{}.volumetric_tau_max) return false;
        if (reading) std::construct_at(&sample.rgb);
        for (auto& channel : sample.rgb)
            if (!field(channel)) return false;
        const float depth = static_cast<float>(sample.scale);
        if (depth != sample.scale) return false;
        if (reading && storage.foreground)
            storage.foreground[index - key.PlaneSize()] = {depth, sample.rgb};
    } else if (sample.scale == Sample::kDisk && key.evolving) {
        if (reading) std::construct_at(&sample.disk);
        auto& d = sample.disk;
        if (!field(d.time) || !field(d.azimuth) || !field(d.radius) || !field(d.temperature) ||
            !field(d.redshift) || !field(d.emission_cosine) || d.radius <= 0 || d.temperature < 0 ||
            d.emission_cosine < 0 || d.emission_cosine > 1)
            return false;
    } else if (sample.scale == 0) {
        if (reading) std::construct_at(&sample.rgb);
        for (auto& channel : sample.rgb)
            if (!field(channel)) return false;
    } else if (sample.scale > 0) {
        if (reading) std::construct_at(&sample.sky);
        for (auto& component : sample.sky.direction)
            if (!field(component)) return false;
        if (!field(sample.sky.footprint)) return false;
        const auto& v = sample.sky.direction;
        if (std::abs(std::hypot(v[0], v[1], v[2]) - 1) > 1e-12) return false;
        if (detail::PackedSkyFootprint::Opposite(sample.sky.footprint) &&
            (key.metric != core::MetricId::MorrisThorne ||
             key.topology != WormholeTopology::TwoSheet))
            return false;
    } else if (sample.scale != Sample::kFailed)
        return false;
    while (offset < record.size())
        if (record[offset++] != 0) return false;
    return true;
}

std::optional<std::string> OrbitCache::Load(const SessionConfig& config, const std::string& path,
                                            bool verify_only) {
    if (config.orbit_cache.get() != this) return "orbit map requires the session's own cache";
    if (auto issue = SessionConfigIssue(config)) return issue;
    if (busy_.test_and_set()) return "orbit cache already in use";
    OrbitLease lease{busy_};
    std::optional<Device> device;
    if (config.backend == RenderBackend::Vulkan) {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
        if (auto valid = ValidateVulkanRenderConfig(config); !valid)
            return valid.error().Description();
        auto selected = ResolveVulkanDevice();
        if (!selected) return selected.error().Description();
        device = std::move(*selected);
#else
        return "Vulkan orbit maps require the Vulkan backend";
#endif
    }
    const auto key = MakeKey(config, std::move(device));
    const auto header = MapHeader(key);
    const auto count = key.WireCount();
    std::error_code ec;
    const auto size = std::filesystem::file_size(path, ec);
    if (ec || size != header.size() + count * sizeof(Record) + 32)
        return "missing or incompatible orbit map size";
    std::ifstream in(path, std::ios::binary);
    std::string actual(header.size(), ' ');
    if (!in.read(actual.data(), actual.size()) || actual != header)
        return "incompatible orbit map header";
    base::detail::Sha256Accumulator hash;
    hash.Update({reinterpret_cast<const std::uint8_t*>(header.data()), header.size()});
    Storage loaded;
    if (!verify_only) {
        maps_.Clear();
        exportable_ = false;
        imported_ = false;
        try {
            loaded = Storage::Allocate(key);
        } catch (const std::bad_alloc&) {
            return "insufficient host memory for orbit map";
        }
    }
    // Transfer bounded blocks of wire records. Validate every record even
    // during plan-only verification and never retain pointers into the block.
    RecordBatch batch;
    for (std::size_t i = 0; i < count;) {
        const auto n = std::min(batch.size(), count - i);
        const auto bytes = n * sizeof(Record);
        if (!in.read(reinterpret_cast<char*>(&batch), static_cast<std::streamsize>(bytes)))
            return "invalid orbit map sample";
        for (std::size_t j = 0; j < n; ++j) {
            if (!TransferRecord(loaded, batch[j], true, key, i + j))
                return "invalid orbit map sample";
        }
        hash.Update({reinterpret_cast<const std::uint8_t*>(&batch), bytes});
        i += n;
    }
    std::array<std::uint8_t, 32> digest;
    if (!in.read(reinterpret_cast<char*>(digest.data()), digest.size()) ||
        digest != hash.Finalize() || in.peek() != std::char_traits<char>::eof() || in.bad())
        return "invalid orbit map checksum or trailing data";
    if (!verify_only) {
        maps_.Select(key, key.ResidentBytes());
        maps_.Current() = std::move(loaded);
        imported_ = true;
        exportable_ = true;
    }
    return {};
}

std::optional<std::string> OrbitCache::Save(const std::string& path) {
    if (busy_.test_and_set()) return "orbit cache already in use";
    OrbitLease lease{busy_};
    if (!exportable_ || maps_.Empty()) return "saving requires a complete orbit map";
    const auto& key = maps_.CurrentKey();
    auto& storage = maps_.Current();
    const auto count = key.WireCount();
    if (key.device && !key.device->unique_identity)
        return "saving requires an unambiguous Vulkan device and driver";
    const auto temporary = path + ".partial";
    std::ofstream out(temporary, std::ios::binary | std::ios::noreplace);
    if (!out) return "cannot create orbit map staging file";
    MapStagingFile cleanup{temporary, out};
    const auto header = MapHeader(key);
    base::detail::Sha256Accumulator hash;
    out.write(header.data(), header.size());
    hash.Update({reinterpret_cast<const std::uint8_t*>(header.data()), header.size()});
    RecordBatch batch;
    for (std::size_t i = 0; i < count;) {
        const auto n = std::min(batch.size(), count - i);
        const auto bytes = n * sizeof(Record);
        for (std::size_t j = 0; j < n; ++j) {
            batch[j] = {};  // Clear unused wire fields on each reuse.
            if (!TransferRecord(storage, batch[j], false, key, i + j))
                return "invalid orbit map sample";
        }
        hash.Update({reinterpret_cast<const std::uint8_t*>(&batch), bytes});
        if (!out.write(reinterpret_cast<const char*>(&batch), static_cast<std::streamsize>(bytes)))
            return "cannot write orbit map";
        i += n;
    }
    const auto digest = hash.Finalize();
    out.write(reinterpret_cast<const char*>(digest.data()), digest.size());
    out.close();
    if (!out) return "cannot finish orbit map";
    std::error_code ec;
    std::filesystem::create_hard_link(temporary, path, ec);
    if (ec) return "cannot publish orbit map: " + ec.message();
    return {};
}

bool OrbitCache::Spherical(const SessionConfig& config) {
    // A disk fixes an equatorial plane even for a nonrotating metric.
    return SupportsOrbitMap(config.metric_id) && !config.enable_disk && config.black_hole_spin == 0;
}

OrbitCache::Key OrbitCache::MakeKey(const SessionConfig& config, std::optional<Device> device) {
    // Always trace at the same reference meridian, including standalone
    // ranges. Rotate escape events before projecting onto the fixed sky.
    // Thermal event maps are coloured on replay, so both looks share them.
    const bool evolving = config.cache_disk_events || config.HasDiskClock();
    return Key{
        ReferenceCamera(config, Spherical(config), config.cache_disk_events),
        config.width,
        config.height,
        config.samples_per_pixel,
        config.metric_id,
        config.black_hole_mass,
        config.black_hole_spin,
        config.black_hole_charge,
        config.cosmological_constant,
        config.throat_radius,
        config.wormhole_topology,
        config.disk_outer_m,
        config.enable_disk,
        config.doppler_beaming,
        evolving,
        Spherical(config),
        config.temperature_model,
        config.enable_disk && !evolving ? config.color_mode : core::color_modes::Mode::TrueColor,
        config.enable_volumetric_disk
            ? std::optional{Volume{config.volumetric_h_over_r, config.volumetric_h_power,
                                   config.volumetric_tau_midplane, config.volumetric_samples}}
            : std::nullopt,
        std::move(device)};
}

bool OrbitCache::CanReplay(const SessionConfig& config, const Device& device) {
    if (busy_.test_and_set()) return false;
    OrbitLease lease{busy_};
    return maps_.Contains(MakeKey(config, device));
}

base::Expected<void> RenderSession::PrepareOrbit() {
    if (external_step_executor_ && !orbit_device_)
        return base::Fail(base::ErrorDomain::kConfiguration, "prepare orbit cache",
                          "device identity is required for retained transport reuse");
    orbit_key_ = OrbitCache::MakeKey(config_, orbit_device_);
    const auto append_pose = [&](const SessionCamera& camera, double weight) {
        const auto phi = camera.observer_azimuth;
        const auto tilt = camera.observer_inclination - orbit_key_->camera.observer_inclination;
        const OrbitPose pose{
            phi,
            camera.observer_time_m,
            std::cos(phi),
            std::sin(phi),
            weight,
            std::cos(tilt),
            std::sin(tilt),
            core::FilmRoll(camera.camera_roll_degrees - orbit_key_->camera.camera_roll_degrees),
            core::SkyOrientation(camera.sky),
            core::SkyOrientation(camera.opposite_sky),
            camera.disk_temperature_scale};
        if (!orbit_poses_.empty()) {
            const auto& first = orbit_poses_.front();
            const bool moved = phi != first.azimuth || pose.tilt_cosine != first.tilt_cosine ||
                               pose.tilt_sine != first.tilt_sine || pose.roll != first.roll;
            if (moved || pose.sky != first.sky) stationary_sky_ = false;
            if (moved || pose.opposite_sky != first.opposite_sky) stationary_opposite_sky_ = false;
        }
        orbit_poses_.push_back(pose);
        ++orbit_bands_.back().count;
        orbit_bands_.back().weight += weight;
    };
    if (config_.frame_timing && !config_.frame_timing->camera_samples.empty()) {
        const auto& poses = config_.frame_timing->camera_samples;
        const auto stride = config_.frame_timing->SamplesPerBand();
        for (std::size_t start = 0; start < poses.size();) {
            if (start % stride == 0) orbit_bands_.push_back({orbit_poses_.size(), 0, 0});
            auto end = start + 1;
            while (end % stride != 0 && poses[start] == poses[end]) ++end;
            append_pose(poses[start], config_.frame_timing->PoseWeight(start, end));
            start = end;
        }
    } else {
        orbit_bands_.push_back({0, 0, 0});
        append_pose(config_, 1);
    }
    if (config_.stream_orbit) return {};
    auto& cache = *config_.orbit_cache;
    if (cache.busy_.test_and_set())
        return base::Fail(base::ErrorDomain::kConfiguration, "prepare orbit cache",
                          "cache already in use by another render");
    orbit_ = &cache;
    // An unsuccessful request must not make Save export a different,
    // older map that happened to survive eviction.
    cache.exportable_ = false;
    // A replay-only owner skipped kernel preparation. An explicit import
    // must never silently trace a different key or fall back to another map.
    if ((replay_only_ || cache.imported_) && !cache.maps_.Contains(*orbit_key_))
        return base::Fail(base::ErrorDomain::kConfiguration, "prepare orbit cache",
                          "orbit map no longer matches the requested scene or backend");
    reuse_orbit_ = cache.maps_.Select(*orbit_key_, orbit_key_->ResidentBytes());
    cache.pending_ = !reuse_orbit_;
    auto& storage = cache.maps_.Current();
    if (!reuse_orbit_) storage = OrbitCache::Storage::Allocate(*orbit_key_);
    orbit_samples_ = {storage.samples.get(), orbit_key_->PlaneSize()};
    if (storage.foreground) orbit_foreground_ = {storage.foreground.get(), orbit_samples_.size()};
    std::clog << "[Session] Orbit cache " << (reuse_orbit_ ? "hit" : "build") << " at azimuth "
              << config_.observer_azimuth << " rad" << std::endl;
    return {};
}

base::Expected<void> RenderSession::Initialise() {
    if (progress_.GetCancellationToken().IsCancelled()) {
        fsm_.Process(SessionEvent::Cancel);
        return {};
    }
    const bool verbose = config_.verbose_diagnostics;
    if (!external_step_executor_) {
        std::clog << "[Session] Starting "
                  << (config_.backend == RenderBackend::Vulkan ? "Vulkan" : "CPU") << " render ("
                  << config_.width << "x" << config_.height << ", " << config_.samples_per_pixel
                  << " spp)" << std::endl;
    }
    if (verbose && config_.backend == RenderBackend::Cpu) {
        std::clog << "  Tile size:  " << config_.tile_size << std::endl;
    }

    // Resolve the immutable background once for the whole CPU exposure.
    // Device dispatch owns its resource lookup in the source worker.
    const bool source = config_.backend == RenderBackend::Cpu || external_step_executor_;
    if ((source || separate_exposure_) && !starfield_)
        starfield_ = std::make_shared<StarfieldTexture>();
    if (source && !config_.point_starfield && !sky_image_) {
        auto image = starfield_->Sky(config_, verbose);
        if (!image) return std::unexpected(image.error());
        sky_image_ = std::move(*image);
    }

    if (separate_exposure_) {
        progress_.Start();
        progress_.SetTotals(static_cast<int>(config_.frame_timing->camera_samples.size()), 1);
        fsm_.Process(SessionEvent::Ready);
        return {};
    }
    display_.Initialise(config_.width, RenderHeight());
    // CPU totals are set after the physical sampling path is known. Vulkan
    // supplies its device-governed total through its progress callback.
    progress_.Start();
    progress_.SetTotals(1, 1);

    // The Vulkan renderer owns route selection, source resources and dispatch.
    // Its retained route constructs its one shared host source owner internally.
    // Do not first construct an unused CPU metric,
    // camera, tracer pool, texture, or duplicate point catalogue first.
    if (config_.backend == RenderBackend::Vulkan && !external_step_executor_) {
        const std::size_t point_star_count =
            config_.point_starfield ? config_.point_starfield_config.star_count : 0;
        EvidenceLog(first_row_, row_count_)
            << kSceneEvidencePrefix << SessionSceneEvidenceJson(config_, point_star_count)
            << std::endl;
        if (progress_.GetCancellationToken().IsCancelled()) {
            fsm_.Process(SessionEvent::Cancel);
            return {};
        }
        fsm_.Process(SessionEvent::Ready);
        return {};
    }

    for (const auto& spot : config_.disk_spots)
        spot_frequencies_.push_back(*spot.Frequency(config_.black_hole_spin, config_.disk_outer_m));
    disk_structure_.reset();
    if (config_.disk_structure.temperature_sigma_dex > 0) {
        disk_inner_m_ = core::AccretionDiskD::ComputeIsco(config_.black_hole_spin);
        disk_structure_ = core::DiskSurfaceStructure::Create(
            config_.disk_structure, config_.black_hole_spin, disk_inner_m_, config_.disk_outer_m);
    }
    if (!config_.point_starfield)
        sky_stencil_.emplace(config_.samples_per_pixel,
                             config_.lens_type != core::LensType::ThinLens);
    sky_ = core::SkyOrientation(config_.sky);
    opposite_sky_ = core::SkyOrientation(config_.opposite_sky);
    if (config_.orbit_cache || config_.stream_orbit) {
        if (auto prepared = PrepareOrbit(); !prepared) return prepared;
    }

    // Construct through the same authority probed by the non-render backend
    // estate. Charge and spin remain dimensionless at this boundary; the
    // factory performs their one owned conversion to geometric lengths.
    metric_ = detail::CreateSessionMetric(config_);
    if (verbose) {
        if (metric_) {
            std::clog << "  Metric:     " << metric_->GetName() << std::endl;
        } else {
            std::clog << "  Metric:     " << core::MetricInfoFor(config_.metric_id).canonical_name
                      << " (GPU backend only)" << std::endl;
        }
    }

    // Camera.
    CameraConfig camera_config;
    camera_config.r = config_.observer_distance;
    camera_config.theta =
        orbit_key_ ? orbit_key_->camera.observer_inclination : config_.observer_inclination;
    camera_config.phi = orbit_key_ ? 0.0 : config_.observer_azimuth;
    film_roll_ = core::FilmRoll(orbit_key_ ? orbit_key_->camera.camera_roll_degrees
                                           : config_.camera_roll_degrees);
    camera_config.fov = config_.camera_fov;
    camera_config.width = config_.width;
    camera_config.height = config_.height;
    // Camera worldline aberration (P5): beta components in the local
    // ray-component frame. Zero keeps every ray unaberrated (byte-pin).
    camera_config.beta_x = config_.camera_beta_forward;
    camera_config.beta_y = config_.camera_beta_up;
    camera_config.beta_z = config_.camera_beta_right;
    camera_config.focal_length = config_.camera_focal_length;
    camera_config.aperture = config_.camera_aperture;
    camera_config.focus_distance = config_.camera_focus_distance;
    camera_ = core::CreateCamera(config_.lens_type, camera_config);
    if (verbose) {
        std::clog << "  Observer:   r=" << camera_config.r << " coordinate units";
        if (core::MetricUsesMass(config_.metric_id)) {
            std::clog << " (r/M=" << camera_config.r / config_.black_hole_mass << ')';
        } else if (config_.metric_id == MetricId::MorrisThorne) {
            std::clog << " (rho/b0=" << camera_config.r / config_.throat_radius << ')';
        } else if (config_.metric_id == MetricId::Alcubierre) {
            const double scale = core::MetricSceneLengthScale(
                config_.metric_id, config_.black_hole_mass, config_.throat_radius,
                config_.bubble_radius, config_.bubble_sigma);
            std::clog << " (r/L=" << camera_config.r / scale << ", L=max(R,1/sigma))";
        }
        std::clog << ", theta=" << (camera_config.theta * 180.0 / math::kPi) << " deg" << std::endl;
    }

    separated_sky_ =
        ((config_.metric_id == MetricId::MorrisThorne && !config_.enable_disk) ||
         ((config_.metric_id == MetricId::Schwarzschild || config_.metric_id == MetricId::Kerr) &&
          !config_.point_starfield)) &&
        config_.backend == RenderBackend::Cpu && !config_.enable_polarisation &&
        !config_.ray_bundles && core::color_modes::IsLinearLight(config_.color_mode);
    if (UsesFlatTextureEscape(config_) ||
        (separated_sky_ && config_.lens_type != core::LensType::ThinLens)) {
        // In flat space even displaced pupil events share one tetrad.
        // In curved space only projections with a fixed launch event can share it.
        const auto centre =
            camera_->ProjectFilmForObserver(0.5 * config_.width, 0.5 * config_.height);
        if (!metric_ || !centre || !centre->ray.active)
            return base::Fail(base::ErrorDomain::kPhysics, "prepare shared camera frame",
                              "invalid central camera projection");
        const auto launch =
            external_step_executor_
                ? external_step_executor_->Launch(
                      *metric_, config_.black_hole_spin * config_.black_hole_mass, centre->ray)
                : core::LaunchCameraRay(*metric_, config_.black_hole_spin * config_.black_hole_mass,
                                        centre->ray);
        if (!launch || !(launch->tangent(0) < 0))
            return base::Fail(base::ErrorDomain::kPhysics, "prepare shared camera frame",
                              UsesFlatTextureEscape(config_) ? "invalid flat-space camera launch"
                                                             : "invalid central camera launch");
        fixed_launch_frame_ = launch->observer;
        fixed_launch_position_ = launch->position;
    }

    // Geodesic tracer.
    TracerConfig tracer_config;
    const TraceDomainParameters trace_domain = BuildTraceDomainParameters({
        .metric_id = config_.metric_id,
        .metric_mass = config_.black_hole_mass,
        .cosmological_constant = config_.cosmological_constant,
        .observer_radius = config_.observer_distance,
        .throat_radius = config_.throat_radius,
        .bubble_radius = config_.bubble_radius,
        .bubble_sigma = config_.bubble_sigma,
    });
    tracer_config.escape_radius = trace_domain.escape_radius;
    tracer_config.finite_causal_boundary = trace_domain.finite_causal_boundary;
    // Kerr-Schild coordinates are horizon-penetrating, so the exact capture
    // surface is numerically safe. Enlarging it inflates the near-extremal
    // shadow.
    tracer_config.horizon_factor = 1.0f;
    tracer_config.max_steps = kRenderTraceMaximumAttempts;
    tracer_config.wormhole_topology = config_.wormhole_topology;

    // Large steps far from the hole, small near the horizon.
    tracer_config.integrator.initial_step = trace_domain.cpu_initial_step;
    tracer_config.integrator.max_step = trace_domain.max_step;
    tracer_config.integrator.min_step = trace_domain.cpu_min_step;
    // Near the Ellis critical curve, small variations in the adaptive
    // Cartesian steps under camera rotation can move a ray across a bright
    // texel. Resolve both the reference meridian and independent poses
    // with the same tighter local error control.
    const float tolerance = config_.metric_id == MetricId::MorrisThorne ? 1e-11f : 5e-6f;
    tracer_config.integrator.abs_tolerance = tolerance;
    tracer_config.integrator.rel_tolerance = tolerance;

    // Disk inner edge from the ISCO. The thin disk is a black-hole construct;
    // horizonless spacetimes render lensing and background only.
    const auto disk_support = core::DiskSupportFor(config_.metric_id);
    const bool disk_capable = disk_support == core::DiskSupport::PageThorne;
    SIRIUS_ASSERT(!config_.enable_disk || disk_support == core::DiskSupport::PageThorne);
    SIRIUS_ASSERT(config_.enable_disk ||
                  (!config_.enable_volumetric_disk && !config_.enable_turbulence));
    auto isco_radius = AccretionDiskD::ComputeIsco(config_.black_hole_spin);
    tracer_config.enable_disk = config_.enable_disk && disk_capable;
    if (tracer_config.enable_disk) {
        tracer_config.disk_inner = isco_radius * config_.black_hole_mass;
        tracer_config.disk_outer = config_.disk_outer_m * config_.black_hole_mass;
        tracer_config.enable_polarisation = config_.enable_polarisation;
    }

    // Doppler beaming toggle (P4); true keeps the full physics and the
    // pinned render byte-for-byte.
    tracer_config.doppler_beaming = config_.doppler_beaming;
    switch (config_.temperature_model) {
        case DiskTemperatureModel::NovikovThorne:
            tracer_config.disk_temperature_model = backend::DiskTemperatureModel::NovikovThorne;
            break;
        case DiskTemperatureModel::ShakuraSunyaev:
            tracer_config.disk_temperature_model = backend::DiskTemperatureModel::ShakuraSunyaev;
            break;
        default:
            return base::Fail(base::ErrorDomain::kConfiguration, "initialise render session",
                              "invalid disk temperature model reached initialisation");
    }

    // Ray bundles (P2/P3). Enabled for the beam footprint the filtered star
    // field consumes; the pupil (point-source) mode gives the celestial-sphere
    // footprint. Default off leaves the point-sampled path and the pinned
    // render untouched.
    pixel_angular_size_ = PixelAngularSize(config_);
    tracer_config.enable_ray_bundles = config_.ray_bundles;
    if (tracer_config.enable_ray_bundles) {
        tracer_config.bundle_point_source = true;
        tracer_config.bundle_angular_size = static_cast<float>(pixel_angular_size_);
    }

    // Volumetric disk configuration.
    tracer_config.enable_volumetric = config_.enable_volumetric_disk;
    if (tracer_config.enable_volumetric) {
        tracer_config.volumetric_scale_height_ratio = config_.volumetric_h_over_r;
        tracer_config.volumetric_flare_power = config_.volumetric_h_power;
        tracer_config.volumetric_tau_midplane = config_.volumetric_tau_midplane;
        tracer_config.volumetric_samples = config_.volumetric_samples;
        tracer_config.enable_turbulence = config_.enable_turbulence;
        tracer_config.disk_temperature_scale_kelvin = config_.disk_temperature_scale;
        tracer_config.color_mode = config_.color_mode;
    }
    if (metric_) {
        tracer_ = std::make_unique<GeodesicTracer>(metric_.get(), tracer_config);
        tracer_->SetStepExecutor(external_step_executor_);
        tracer_->SetCancellationCallback([this] { return IsStopping(); });
        if (verbose && tracer_config.enable_disk) {
            std::clog << "  Disk:       r_in=" << tracer_config.disk_inner
                      << "M, r_out=" << tracer_config.disk_outer << "M" << std::endl;
        } else if (verbose && disk_capable) {
            std::clog << "  Disk:       disabled" << std::endl;
        }
    }

    if (verbose) {
        const char* mode_name = "TrueColor";
        switch (config_.color_mode) {
            case core::color_modes::Mode::TrueColor:
                mode_name = "TrueColor (Visible band)";
                break;
            case core::color_modes::Mode::Bolometric:
                mode_name = "Bolometric (g^4 T^4)";
                break;
            case core::color_modes::Mode::TemperatureMap:
                mode_name = "TemperatureMap (False Color)";
                break;
            case core::color_modes::Mode::RedshiftMap:
                mode_name = "RedshiftMap (g-factor)";
                break;
            case core::color_modes::Mode::Polarisation:
                mode_name = "Polarisation";
                break;
        }
        std::clog << "[Session] Color mode: " << mode_name << std::endl;
    }

    // Filtered point-source star field (P3): build the deterministic catalogue
    // once. The beam footprint (ray bundles on) or a pinhole sigma (bundles
    // off) filters it per escaping ray.
    kerr_detector_catalogue_.reset();
    star_index_.reset();
    if (config_.point_starfield) {
        const core::StarfieldConfig scfg =
            core::ExpandPointStarfieldConfig(config_.point_starfield_config);
        star_generator_ = std::make_unique<core::StarfieldGenerator>(scfg);
        star_index_ = starfield_->Catalogue(config_.point_starfield_config);
        if (external_step_executor_ && UsesPhysicalPointDetector() && !config_.enable_disk &&
            config_.black_hole_spin > 0.0 && FixedPointDetectorLens(*camera_))
            kerr_detector_catalogue_ = PrepareKerrDetectorCatalogue(*star_index_);
        if (verbose) {
            std::clog << "[Session] Point-source star field: " << star_index_->Size() << " stars, "
                      << (star_index_->MemoryBytes() / 1024) << " KiB index, beams "
                      << (config_.ray_bundles ? "on" : "off") << std::endl;
        }
    }
    EvidenceLog(first_row_, row_count_)
        << (external_step_executor_ ? kSourceSceneEvidencePrefix : kSceneEvidencePrefix)
        << SessionSceneEvidenceJson(config_, star_index_ ? star_index_->Size() : 0) << std::endl;

    const bool point_detector = UsesPhysicalPointDetector();
    // Tile coordinators and probe workers have different jobs. A detector
    // coordinator can enqueue a whole cell's probe packet while it waits.
    // Seat enough coordinators to fill the device without spreading the first
    // packets across one partly discovered tile per resident ray.
    const int probes_per_cell = static_cast<int>(kPointDetectorProbeBatchSize);
    const int detector_coordinators = (device_workers_ + probes_per_cell - 1) / probes_per_cell;
    const bool grouped_device_tiles =
        external_step_executor_ && point_detector && !config_.enable_disk;

    // Multi-threaded rendering setup.
    if (config_.enable_parallel_rendering || external_step_executor_) {
        num_threads_ = external_step_executor_
                           ? (grouped_device_tiles ? detector_coordinators : device_workers_)
                           : config_.thread_count;
        if (num_threads_ <= 0) {
            // Auto-detect: hardware concurrency, leaving one core for the system.
            num_threads_ = static_cast<int>(std::thread::hardware_concurrency());
            if (num_threads_ > 1) num_threads_--;
            if (num_threads_ < 1) num_threads_ = 1;
        }

        // Per-thread tracers share the metric but keep independent state.
        thread_tracers_.clear();
        thread_tracers_.reserve(num_threads_);
        thread_pixel_blocks_.resize(static_cast<std::size_t>(num_threads_));
        if (metric_) {
            for (int i = 0; i < num_threads_; ++i) {
                thread_tracers_.push_back(
                    std::make_unique<GeodesicTracer>(metric_.get(), tracer_config));
                thread_tracers_.back()->SetStepExecutor(external_step_executor_);
                thread_tracers_.back()->SetCancellationCallback([this] { return IsStopping(); });
            }
        }
    } else {
        num_threads_ = 1;
    }

    // Keep requested tile bounds and publication units. Neighboring small
    // point-scene tiles share one worker's completed canonical detector region;
    // larger tiles already contain whole regions without overlap.
    tiles_.Initialise(config_.width, RenderHeight(),
                      external_step_executor_ ? device_tile_edge_ : config_.tile_size,
                      point_detector ? kPointDetectorBlockEdge : 0);
    progress_.SetTotals(tiles_.GetTileCount(), config_.samples_per_pixel);
    if (verbose) {
        std::clog << "[Session] " << num_threads_ << " render worker(s), " << tiles_.GetTileCount()
                  << " tile(s) in spiral work groups" << std::endl;
    }

    // Detector coordinators retain sequential root refinement. Independent
    // cell probes use separate tracers so one region can occupy several CPU
    // cores or provide a batch to the retained device executor.
    const int probe_threads = external_step_executor_ ? device_workers_ : num_threads_;
    if (probe_threads > 1 && point_detector &&
        (config_.backend == RenderBackend::Cpu || external_step_executor_)) {
        probe_tracers_.reserve(probe_threads);
        for (int i = 0; i < probe_threads; ++i) {
            auto tracer = std::make_unique<GeodesicTracer>(metric_.get(), tracer_config);
            tracer->SetStepExecutor(external_step_executor_);
            tracer->SetCancellationCallback([this] { return IsStopping(); });
            probe_tracers_.push_back(std::move(tracer));
        }
        probe_workers_ = std::make_unique<RayWorkQueue>(
            static_cast<std::size_t>(probe_threads),
            [this](std::size_t worker, const core::CameraRay& ray,
                   const backend::DetectorLaunchFrame* pupil) {
                return probe_tracers_[worker]->TraceDetectorRay(ray, pupil);
            },
            std::in_place);
    }

    if (progress_.GetCancellationToken().IsCancelled()) {
        fsm_.Process(SessionEvent::Cancel);
        return {};
    }

    // Transition to Scheduling.
    fsm_.Process(SessionEvent::Ready);
    return {};
}

// =============================================================================
// Tile scheduling.
// =============================================================================
// Only the tile workers survive a change of pose. Each generation owns
// fresh tracers, camera, scheduler and publication state. The last worker
// hands the entire sample back before the parent reads or releases it.
struct RenderSession::ExposureWorkers {
    std::mutex mutex;
    std::condition_variable ready, done;
    std::vector<std::jthread> threads;
    RenderSession* sample = nullptr;
    TileRows* rows = nullptr;
    unsigned generation = 0;
    int remaining = 0;
    bool closing = false;
    std::exception_ptr failure;

    ~ExposureWorkers() {
        {
            std::lock_guard lock(mutex);
            closing = true;
        }
        ready.notify_all();
        threads.clear();
    }

    void Run(RenderSession& session, TileRows* work) {
        std::unique_lock lock(mutex);
        if (threads.empty()) {
            threads.reserve(session.num_threads_);
            for (int i = 0; i < session.num_threads_; ++i)
                threads.emplace_back([this, i] { Serve(i); });
        }
        SIRIUS_ASSERT(threads.size() == static_cast<std::size_t>(session.num_threads_));
        sample = &session;
        rows = work;
        remaining = session.num_threads_;
        ++generation;
        ready.notify_all();
        done.wait(lock, [&] { return remaining == 0; });
        sample = nullptr;
        rows = nullptr;
        if (auto error = std::exchange(failure, {})) std::rethrow_exception(error);
    }

    void Serve(int id) {
        unsigned seen = 0;
        std::unique_lock lock(mutex);
        for (;;) {
            ready.wait(lock, [&] { return closing || seen != generation; });
            if (closing) return;
            seen = generation;
            lock.unlock();
            std::exception_ptr error;
            try {
                sample->WorkerThread(id, rows);
            } catch (...) {
                sample->stop_workers_ = true;
                error = std::current_exception();
            }
            lock.lock();
            if (error && !failure) failure = error;
            if (--remaining == 0) done.notify_one();
        }
    }
};

// Resolve only complete linear samples. The outer session owns the sole display
// transform and output, and retains no per-sample images between iterations.
void RenderSession::RenderExposure() {
    const auto& cameras = config_.frame_timing->camera_samples;
    auto shot = config_;
    shot.frame_timing.reset();
    shot.stream_groups = false;
    const auto reference = [&](const SessionCamera& camera) {
        return OrbitCache::ReferenceCamera(camera, OrbitCache::Spherical(config_),
                                           config_.cache_disk_events);
    };
    shot.write_output = false;
    shot.output_path = SessionConfig{}.output_path;
    const auto pixels = static_cast<std::size_t>(shot.width) * shot.height;
    std::vector<double> sum;
    std::vector<float> assembled;
    const auto& timing = *config_.frame_timing;
    const auto stride = timing.SamplesPerBand();
    auto workers = std::make_unique<ExposureWorkers>();
    double total_weight = 0;
    for (std::size_t start = 0; start < cameras.size();) {
        if (IsStopping()) break;
        const auto& camera = cameras[start];
        // The spatial sample pattern is fixed. A hold or clamped
        // endpoint can occupy many identical consecutive shutter intervals.
        auto end = start + 1;
        const int band = static_cast<int>(start / stride);
        const int first_row = timing.FirstRow(band, shot.height);
        const int end_row = timing.FirstRow(band + 1, shot.height);
        while (end % stride != 0 && cameras[end] == camera) ++end;
        const auto first_end = end;
        if (config_.stream_groups && end % stride != 0) {
            const auto view = reference(camera);
            while (end % stride != 0 && reference(cameras[end]) == view) ++end;
        }
        const bool grouped = end != first_end;
        const auto weight = timing.PoseWeight(start, first_end);
        const auto begin = static_cast<std::size_t>(first_row) * shot.width;
        const auto count = static_cast<std::size_t>(end_row - first_row) * shot.width;
        if (start % stride == 0) {
            sum.assign(3 * count, 0.);
            total_weight = 0;
        }
        total_weight += weight;
        static_cast<SessionCamera&>(shot) = camera;
        auto sample = std::make_shared<RenderSession>(starfield_);
        shot.stream_orbit = grouped;
        shot.frame_timing.reset();
        if (grouped) {
            auto& group = shot.frame_timing.emplace();
            group.index = timing.index;
            group.fps = timing.fps;
            group.shutter_angle = timing.shutter_angle;
            group.camera_samples.assign(cameras.begin() + start, cameras.begin() + end);
            if (!timing.shutter_profile.empty()) {
                const auto phase = timing.shutter_profile.begin() + start % stride;
                group.shutter_profile.assign(phase, phase + (end - start));
            }
            // Add weights in the same order as independent pose rendering.
            for (auto i = first_end; i < end;) {
                auto next = i + 1;
                while (next < end && cameras[next] == cameras[i]) ++next;
                total_weight += timing.PoseWeight(i, next);
                i = next;
            }
            sample->exposure_sum_ = sum;
        }
        sample->linear_only_ = true;
        if (timing.bands > 1 && !shot.orbit_cache) {
            sample->first_row_ = first_row;
            sample->row_count_ = end_row - first_row;
        }
        if (auto result = sample->Configure(shot); !result) {
            RecordFailure(result.error());
            fsm_.Process(SessionEvent::Error);
            return;
        }
        if (shot.backend == RenderBackend::Cpu) sample->exposure_workers_ = workers.get();
        sample->sky_image_ = sky_image_;
        // The exposure already runs asynchronously. Drive its private
        // child here so there is no extra coordinator thread per pose.
        active_sample_.store(sample);
        if (IsStopping()) sample->RequestStop();
        sample->RunSession();
        active_sample_.store(nullptr);
        if (IsStopping()) break;
        if (sample->GetState() != SessionState::Complete) {
            if (sample->GetFailure())
                RecordFailure(*sample->GetFailure());
            else
                error_message_ = sample->GetErrorMessage();
            fsm_.Process(SessionEvent::Error);
            return;
        }
        failed_samples_ += sample->GetFailedSamples();
        lost_pixels_ += sample->GetLostPixels();
        if (!grouped && !sample->GetDisplayBuffer().ReadFloatData([&](std::span<const float> data) {
                if (data.size() != 4ull * shot.width * sample->RenderHeight()) return false;
                const auto offset =
                    begin - static_cast<std::size_t>(sample->first_row_) * shot.width;
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t c = 0; c < 3; ++c)
                        sum[3 * i + c] += weight * data[4 * (offset + i) + c];
                return true;
            })) {
            error_message_ = "incomplete camera shutter sample";
            fsm_.Process(SessionEvent::Error);
            return;
        }
        sample.reset();
        if (end % stride == 0) {
            if (assembled.empty()) assembled.resize(4 * pixels);
            for (std::size_t i = 0; i < count; ++i) {
                for (std::size_t c = 0; c < 3; ++c)
                    assembled[4 * (begin + i) + c] =
                        static_cast<float>(sum[3 * i + c] / total_weight);
                assembled[4 * (begin + i) + 3] = 1.0f;
            }
        }
        for (; start < end && !IsStopping(); ++start) progress_.CompleteTile();
    }
    workers.reset();
    // The completion transition can immediately enter the display pipeline.
    std::vector<double>().swap(sum);
    if (!IsStopping() &&
        !display_.AdoptFiniteFrame(shot.width, shot.height, std::move(assembled))) {
        error_message_ = "invalid linear camera exposure";
        fsm_.Process(SessionEvent::Error);
        return;
    }
    fsm_.Process(IsStopping() ? SessionEvent::Cancel : SessionEvent::AllTilesComplete);
}

void RenderSession::ScheduleNextTile() {
    if (progress_.GetCancellationToken().IsCancelled()) {
        fsm_.Process(SessionEvent::Cancel);
        return;
    }

    if (separate_exposure_) {
        RenderExposure();
        return;
    }

    // Vulkan render path: dispatches the Slang trace kernel through the device
    // seam (replacing the retired OptiX single-launch that once lived here). It
    // fills the display buffer directly and fires AllTilesComplete so WriteOutput
    // applies the host display pipeline, exactly as the CPU path does.
    if (config_.backend == RenderBackend::Vulkan && !external_step_executor_) {
        RenderVulkanPath();
        return;
    }

    // The CPU path needs a CPU-representable metric; refuse rather than render a
    // different spacetime.
    if (!metric_) {
        error_message_ = "Metric '" +
                         std::string(core::MetricInfoFor(config_.metric_id).canonical_name) +
                         "' is not supported on the CPU backend (GPU/Vulkan required)";
        fsm_.Process(SessionEvent::Error);
        return;
    }

    // Parallel rendering when enabled and multiple threads are available.
    if ((config_.enable_parallel_rendering || external_step_executor_) && num_threads_ > 1) {
        RenderTilesParallel();
        return;
    }

    // Single-threaded: sequential tile processing.
    Tile* tile = tiles_.GetNextTile();

    if (tile == nullptr) {
        fsm_.Process(SessionEvent::AllTilesComplete);
        return;
    }

    fsm_.Process(SessionEvent::TileAvailable);

    RenderTile(tile);
}

// =============================================================================
// Tile rendering.
// =============================================================================
void RenderSession::PublishCompletedTile(int x, int y, int width, int height,
                                         std::span<const float> rgba) {
    if (IsStopping() || rgba.size() != static_cast<std::size_t>(width) * height * 4 ||
        !std::all_of(rgba.begin(), rgba.end(), [](float value) { return std::isfinite(value); }))
        return;
    CompletedTileCallback callback;
    {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        callback = completed_tile_callback_;
    }
    if (!callback || IsStopping()) return;
    TileCallbackFrame frame{this, tile_callback_frame};
    tile_callback_frame = &frame;
    try {
        callback(x, y, width, height, rgba);
    } catch (...) {
        if (!preview_callback_failure_reported_.test_and_set(std::memory_order_relaxed))
            ReportTilePreviewFailure(TilePreviewFailure::Callback);
    }
    tile_callback_frame = frame.previous;
}

void RenderSession::PublishCompletedTile(const Tile& tile) {
    {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        if (!completed_tile_callback_) return;
    }
    try {
        const auto rgba = display_.SnapshotTileData(tile.x, tile.y, tile.width, tile.height);
        PublishCompletedTile(tile.x, tile.y, tile.width, tile.height, rgba);
    } catch (...) {
        if (!preview_snapshot_failure_reported_.test_and_set(std::memory_order_relaxed))
            ReportTilePreviewFailure(TilePreviewFailure::Snapshot);
    }
}

void RenderSession::RenderTile(Tile* tile) {
    if (!tile) return;

    const auto pixels = ShadeTile(*tile, tracer_.get(), pixel_block_);
    if (!pixels) {
        if (progress_.GetCancellationToken().IsCancelled()) {
            fsm_.Process(SessionEvent::Cancel);
        } else {
            RecordFailure(pixels.error());
            fsm_.Process(SessionEvent::Error);
        }
        return;
    }

    if (progress_.GetCancellationToken().IsCancelled()) {
        fsm_.Process(SessionEvent::Cancel);
        return;
    }
    display_.UpdateTile(tile->x, tile->y, tile->width, tile->height, pixels->data());

    tiles_.CompleteTile(tile->id);
    // The ProgressTracker callback is the single progress surface (the CLI
    // renders it); a second raw carriage-return writer here would fight it.
    progress_.CompleteTile(tile->PixelCount());
    PublishCompletedTile(*tile);

    fsm_.Process(SessionEvent::TileComplete);
}

// =============================================================================
// Vulkan render path.
// =============================================================================
void RenderSession::RenderVulkanPath() {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    CompletedTileCallback tile_outlet;
    {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        if (completed_tile_callback_)
            tile_outlet = [this](int x, int y, int width, int height, std::span<const float> rgba) {
                PublishCompletedTile(x, y, width, height, rgba);
            };
    }
    auto stats = detail::RenderVulkanRows(
        config_, display_, first_row_, RenderHeight(),
        [this](int /*done*/, int total) {
            // The scheduler's tile count is the CPU spiral grid; the Vulkan path
            // governs its own tile count, so retotal the tracker to it on the
            // first report and then count governed tiles through CompleteTile.
            if (progress_.GetTilesTotal() != total) {
                progress_.SetTotals(total, 1);
            }
            progress_.CompleteTile(1);
        },
        [this] { return progress_.GetCancellationToken().IsCancelled(); }, tile_outlet, starfield_,
        exposure_sum_);

    if (!stats) {
        if (progress_.GetCancellationToken().IsCancelled()) {
            fsm_.Process(SessionEvent::Cancel);
            return;
        }
        RecordFailure(stats.error());
        fsm_.Process(SessionEvent::Error);
        return;
    }

    std::clog << "[Session] Vulkan render complete: " << stats->metric_name << " on "
              << stats->device_name << ", " << stats->tiles_rendered << " tile(s) of "
              << stats->work_tile_edge << "px in " << stats->band_dispatches
              << " governed dispatch(es), " << stats->seconds << "s; governed ray submit/wait "
              << stats->dispatch_seconds << "s total, " << stats->maximum_dispatch_ms
              << "ms maximum, " << stats->maximum_dispatch_rays << " active rays maximum, "
              << stats->dispatch_target_overshoots << " target overshoot(s), "
              << stats->dispatch_subdivisions << " batch subdivision(s), "
              << stats->dispatch_fallbacks << " safety fallback(s); initialization "
              << stats->initialization_dispatches << " dispatch(es), "
              << stats->initialization_seconds << "s wall, " << stats->initialization_submit_wait_ms
              << "ms submit/wait" << std::endl;
    failed_samples_ += stats->failed_samples;
    lost_pixels_ += stats->lost_pixels;
    EvidenceLog(first_row_, row_count_)
        << kVulkanEvidencePrefix << VulkanRenderEvidenceJson(config_, *stats) << std::endl;
    fsm_.Process(SessionEvent::AllTilesComplete);
#else
    error_message_ = "Vulkan backend not compiled in (build without Vulkan development files)";
    fsm_.Process(SessionEvent::Error);
#endif
}

// =============================================================================
// Starfield texture loading.
// =============================================================================
std::shared_ptr<const core::StarfieldSpatialIndex> StarfieldTexture::Catalogue(
    const core::PointStarfieldConfig& config) {
    if (!core::IsRepresentedPointStarfieldConfig(config)) return {};
    std::lock_guard lock(mutex_);
    if (!catalogue_ || catalogue_config_ != config) {
        const core::StarfieldGenerator generator(core::ExpandPointStarfieldConfig(config));
        catalogue_ =
            std::make_shared<const core::StarfieldSpatialIndex>(generator.GenerateCatalogue());
        catalogue_config_ = config;
    }
    return catalogue_;
}

base::Expected<std::shared_ptr<const detail::SkyImage>> StarfieldTexture::Sky(
    const SessionConfig& config, bool verbose) {
    std::string path = config.sky_path;
    if (path.empty()) {
        const auto bundled = base::ResolveResource("assets/Starfield.png");
        if (bundled) path = bundled->string();
    }
    std::lock_guard lock(mutex_);
    if (image_ && path_ == path) return image_;
    auto decoded =
        path.empty() ? base::Expected<std::shared_ptr<const detail::SkyImage>>{} : DecodeSky(path);
    if (config.sky_path.empty() && (!decoded || !*decoded))
        return base::Fail(
            base::ErrorDomain::kIo, "load render resource",
#if SIRIUS_RELEASE_RESOURCE_LOCKED
            "assets/Starfield.png is missing or unreadable in the packaged Sirius volume");
#else
            "assets/Starfield.png is missing or unreadable (set SIRIUS_RESOURCE_DIR to an "
            "installed share/sirius directory)");
#endif
    if (!decoded) return std::unexpected(decoded.error());
    image_ = std::move(*decoded);
    path_ = path;
    if (verbose)
        std::clog << "[Session] Loaded sky image: " << image_->Width() << "x" << image_->Height()
                  << std::endl;
    return image_;
}

// =============================================================================
// Output writing.
// =============================================================================
base::Expected<void> RenderSession::WriteOutput() {
    const int width = config_.width;
    const int height = config_.height;

    if (const auto bad = display_.FirstNonFiniteIndex(); bad.has_value()) {
        return base::Fail(
            base::ErrorDomain::kPhysics, "write render output",
            "linear radiance contains a non-finite sample at channel " + std::to_string(*bad));
    }
    // The owner of a child session reports the sum of its frames.
    if (external_step_executor_ || linear_only_) {
        fsm_.Process(SessionEvent::OutputWritten);
        return {};
    }

    // Format follows the output extension: .exr | .png | .ppm (default).
    std::string ext;
    {
        std::size_t dot = config_.output_path.rfind('.');
        if (dot != std::string::npos) ext = config_.output_path.substr(dot + 1);
        std::transform(ext.begin(), ext.end(), ext.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    }

    std::string reason;
    const auto write_failed = [&](const char* operation) {
        return base::Fail(
            base::ErrorDomain::kIo, operation,
            reason.empty() ? config_.output_path : config_.output_path + ": " + reason);
    };
    if (config_.write_output && ext == "exr") {
        // EXR is the HDR interchange path: the linear radiance buffer is
        // written untouched. Tonemapping, grading, and transfer encoding are
        // display concerns and deliberately do not apply here.
        EXRMetadata meta;
        meta.camera_model = core::LensName(config_.lens_type);
        meta.metric_type = core::MetricInfoFor(config_.metric_id).canonical_name;
        meta.black_hole_mass = config_.black_hole_mass;
        meta.black_hole_spin = config_.black_hole_spin;
        meta.observer_distance = config_.observer_distance;
        meta.observer_inclination = config_.observer_inclination * 180.0 / math::kPi;
        meta.samples_per_pixel = config_.samples_per_pixel;
        if (config_.enable_disk) meta.disk_outer_m = config_.disk_outer_m;
        if (config_.frame_timing)
            meta.sequence_frame = SequenceFrameJson(config_);
        else
            // Stills only: a resumed sequence must reproduce each frame's bytes.
            meta.render_time_seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - started_).count();

        if (!display_.ReadFloatData([&](std::span<const float> pixels) {
                return EXRWriter::WriteExrRgba(config_.output_path, width, height, pixels, meta,
                                               &reason);
            })) {
            return write_failed("write EXR");
        }
    } else {
        // Display pipeline: tonemap and grade to display-linear values. The
        // transfer encode belongs to the writer, so it happens exactly once
        // per format (EXRWriter's PPM boundary and PNGWriter each apply sRGB).
        display_.MutateFloatData([&](std::vector<float>& pixels) {
            ApplySessionDisplayPipeline(pixels, width, height, config_);
        });

        if (const auto bad = display_.FirstNonFiniteIndex(); bad.has_value()) {
            return base::Fail(base::ErrorDomain::kInternal, "apply display pipeline",
                              "produced a non-finite sample at channel " + std::to_string(*bad));
        }

        if (config_.write_output) {
            if (ext == "png") {
                if (!display_.ReadFloatData([&](std::span<const float> pixels) {
                        return PNGWriter::WriteRgba(config_.output_path, width, height,
                                                    pixels.data(), DisplayWorkers(config_),
                                                    &reason);
                    })) {
                    return write_failed("write PNG");
                }
            } else {
                if (ext != "ppm") {
                    std::clog << "[Session] Unrecognised output extension '" << ext
                              << "'; writing PPM data" << std::endl;
                }
                if (!display_.ReadFloatData([&](std::span<const float> pixels) {
                        return EXRWriter::WritePpmRgba(config_.output_path, width, height,
                                                       pixels.data(), &reason);
                    })) {
                    return write_failed("write PPM");
                }
            }
        }
    }

    if (config_.write_output) {
        std::clog << "[Session] Wrote: " << config_.output_path << std::endl;
    }

    fsm_.Process(SessionEvent::OutputWritten);
    return {};
}

// =============================================================================
// Session end.
// =============================================================================
void RenderSession::RecordFailure(const base::Error& error) {
    error_message_ = error.Description();
    failure_ = error;
}

void RenderSession::OnSessionEnd(SessionState state) {
    if (orbit_) {
        if (state == SessionState::Complete) {
            orbit_->exportable_ = true;
            orbit_->hits_ += orbit_poses_.size() - (reuse_orbit_ ? 0 : 1);
            if (!reuse_orbit_) ++orbit_->builds_;
        } else if (orbit_->pending_) {
            orbit_->maps_.DiscardCurrent();
        }
        orbit_samples_ = {};
        orbit_foreground_ = {};
        orbit_->pending_ = false;
        orbit_->busy_.clear();
        orbit_ = nullptr;
    }
    if (state == SessionState::Complete && failed_samples_ > 0 && !external_step_executor_ &&
        !linear_only_)
        ReportFailedSamples(failed_samples_, lost_pixels_);
    if (!external_step_executor_) {
        std::clog << "\n[Session] Finished with state: " << StateName(state) << std::endl;
    } else if (config_.verbose_diagnostics) {
        std::clog << "[Vulkan worker] Finished with state: " << StateName(state) << std::endl;
    }

    std::string message;
    switch (state) {
        case SessionState::Complete:
            message = "Render completed successfully";
            break;
        case SessionState::Failed:
            message = error_message_;
            break;
        case SessionState::Cancelled:
            message = "Render cancelled by user";
            break;
        default:
            SIRIUS_ASSERT(false);
            message = "Unknown end state";
    }

    CompletionCallback callback;
    {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        callback = completion_callback_;
    }
    if (callback) {
        try {
            callback(state, message);
        } catch (...) {
            std::cerr << "[Session] completion callback threw; terminal state retained"
                      << std::endl;
        }
    }
    if (state == SessionState::Failed && !external_step_executor_) {
        std::cerr << "[Session] " << message << std::endl;
    }

    stop_workers_ = true;
    for (auto& thread : worker_threads_) {
        if (thread.joinable()) {
            thread.join();
        }
    }
    worker_threads_.clear();
    probe_workers_.reset();
}

// =============================================================================
// Multi-threaded tile rendering.
// =============================================================================
// Small frames have too few tiles to balance CPU workers. Distribute private
// scanlines in spiral tile order while preserving the operator's publication
// rectangles. Detector blocks and device dispatch keep their own grouping.
struct RenderSession::TileRows {
    struct Pending {
        Tile* tile = nullptr;
        std::vector<float> pixels;
        std::atomic<int> remaining{0};
    };

    explicit TileRows(TileScheduler& scheduler) : pending(scheduler.GetTileCount()) {
        while (auto* tile = scheduler.GetNextTile()) {
            auto& target = pending[tile->id];
            target.tile = tile;
            target.pixels.resize(static_cast<std::size_t>(tile->PixelCount()) * 4);
            target.remaining = tile->height;
            for (int y = tile->y; y < tile->y + tile->height; ++y)
                rows.push_back({tile->id, tile->x, y, tile->width, 1});
        }
    }

    std::span<Tile> Next() {
        const auto index = next.fetch_add(1, std::memory_order_relaxed);
        if (index >= rows.size()) return {};
        return {&rows[index], 1};
    }

    std::vector<Pending> pending;
    std::vector<Tile> rows;
    std::atomic<std::size_t> next{0};
};

void RenderSession::RenderTilesParallel() {
    stop_workers_ = false;
    active_workers_ = 0;
    worker_errors_.assign(static_cast<std::size_t>(num_threads_), std::nullopt);

    // With under four tiles per worker the costliest tile sets the wall time.
    // Staging is then bounded by four tiles per worker.
    std::shared_ptr<TileRows> rows;
    if (!external_step_executor_ && !UsesPhysicalPointDetector() && RenderHeight() > 1 &&
        config_.tile_size > 1 && tiles_.GetTileCount() < 4 * num_threads_)
        rows = std::make_shared<TileRows>(tiles_);

    if (exposure_workers_) {
        exposure_workers_->Run(*this, rows.get());
    } else {
        worker_threads_.clear();
        worker_threads_.reserve(num_threads_);
        for (int i = 0; i < num_threads_; ++i)
            worker_threads_.emplace_back([this, i, rows] { WorkerThread(i, rows.get()); });
        for (auto& thread : worker_threads_) thread.join();
        worker_threads_.clear();
    }

    if (progress_.GetCancellationToken().IsCancelled()) {
        fsm_.Process(SessionEvent::Cancel);
    } else {
        const auto failed = std::find_if(worker_errors_.begin(), worker_errors_.end(),
                                         [](const auto& error) { return error.has_value(); });
        if (failed != worker_errors_.end()) {
            RecordFailure(**failed);
            fsm_.Process(SessionEvent::Error);
        } else {
            fsm_.Process(SessionEvent::AllTilesComplete);
        }
    }
}

void RenderSession::WorkerThread(int thread_id, TileRows* rows) {
    active_workers_++;

    while (!IsStopping()) {
        const auto group = rows ? rows->Next() : tiles_.GetNextTileGroup();
        if (group.empty()) break;
        for (auto& work : group) {
            if (IsStopping()) break;
            const auto rendered = RenderTileThreaded(work, thread_id, rows);
            if (!rendered) {
                // Preserve the original failure while the remaining workers stop.
                if (!stop_workers_.exchange(true))
                    worker_errors_[static_cast<std::size_t>(thread_id)] = rendered.error();
                break;
            }
            if (!*rendered) continue;
            const auto& tile = **rendered;

            {
                std::lock_guard<std::mutex> lock(tile_mutex_);
                tiles_.CompleteTile(tile.id);
                // Single progress surface: the ProgressTracker callback.
                progress_.CompleteTile(tile.PixelCount());
            }
            PublishCompletedTile(tile);
        }
    }

    active_workers_--;
}

base::Expected<Tile*> RenderSession::RenderTileThreaded(Tile& work, int thread_id, TileRows* rows) {
    SIRIUS_ASSERT(thread_id >= 0 && thread_id < static_cast<int>(thread_tracers_.size()));
    const auto pixels =
        ShadeTile(work, thread_tracers_[thread_id].get(), thread_pixel_blocks_[thread_id]);
    if (!pixels) {
        if (IsStopping()) return nullptr;
        return std::unexpected(pixels.error());
    }

    Tile* tile = &work;
    const float* data = pixels->data();
    if (rows) {
        auto& target = rows->pending[work.id];
        tile = target.tile;
        const auto offset = static_cast<std::size_t>(work.y - tile->y) * tile->width * 4;
        std::copy(pixels->begin(), pixels->end(), target.pixels.data() + offset);
        // Disjoint writes become visible to the last successful worker.
        // A failed or cancelled row never releases its publication slot.
        if (target.remaining.fetch_sub(1, std::memory_order_acq_rel) != 1) return nullptr;
        data = target.pixels.data();
    }

    std::lock_guard<std::mutex> lock(display_mutex_);
    if (IsStopping()) return nullptr;
    display_.UpdateTile(tile->x, tile->y, tile->width, tile->height, data);
    return tile;
}

}  // namespace sirius::render
