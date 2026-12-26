#pragma once

#include "sirius/base/contracts.h"
#include "sirius/base/error.h"

// FSM-based CPU render session: owns tile scheduling, progress tracking, the
// display buffer, and the physics components (metric, tracer, camera).
// Ported from SNRS001A.h.
//
// OptiX is retired. Vulkan enters through sirius::backend::device behind the
// same asynchronous, cancellable session lifecycle as the CPU reference path.

#include "sirius/render/film_config.h"
#include "sirius/render/render_evidence.h"
#include "sirius/render/session/display_buffer.h"
#include "sirius/render/session/point_source_detector.h"
#include "sirius/render/session/progress_tracker.h"
#include "sirius/render/session/ray_work_queue.h"
#include "sirius/render/session/session_events.h"
#include "sirius/render/session/session_states.h"
#include "sirius/render/session/sky_texel.h"
#include "sirius/render/session/state_machine.h"
#include "sirius/render/session/tile_scheduler.h"

// Physics integration.
#include "sirius/backend/cpu/geodesic_tracer.h"
#include "sirius/backend/device.h"
#include "sirius/core/camera.h"
#include "sirius/core/camera_sampling.h"
#include "sirius/core/disk/disk_defaults.h"
#include "sirius/core/disk/disk_thermodynamics.h"
#include "sirius/core/disk/novikov_thorne_disk.h"  // ISCO computation.
#include "sirius/core/disk/orbiting_spot.h"
#include "sirius/core/disk/surface_structure.h"
#include "sirius/core/feature_defaults.h"
#include "sirius/core/metrics/kerr_schild_family.h"  // Kerr-Schild metric family.
#include "sirius/core/metrics/registry.h"            // Metric identity registry.
#include "sirius/core/metrics/warp_drive_family.h"   // Alcubierre warp drive family.
#include "sirius/core/observer_frame.h"
#include "sirius/core/postprocess.h"  // Tonemapping types.
#include "sirius/core/sky_orientation.h"
#include "sirius/core/spectral/colour_modes.h"  // Colour modes.
#include "sirius/core/spherical_sky_frame.h"
#include "sirius/core/starfield.h"  // Starfield configuration.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <functional>
#include <list>
#include <memory>
#include <mutex>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace sirius::render {

class KerrDetectorCatalogue;

// Compile-time transition table for the session DFA.
inline constexpr std::array<Transition<SessionState, SessionEvent>, 14> kSessionTransitions = {{
    // From Idle.
    {SessionState::Idle, SessionEvent::Start, SessionState::Initialising},

    // From Initialising.
    {SessionState::Initialising, SessionEvent::Ready, SessionState::Scheduling},
    {SessionState::Initialising, SessionEvent::Error, SessionState::Failed},
    {SessionState::Initialising, SessionEvent::Cancel, SessionState::Cancelled},

    // From Scheduling.
    {SessionState::Scheduling, SessionEvent::TileAvailable, SessionState::Rendering},
    {SessionState::Scheduling, SessionEvent::AllTilesComplete, SessionState::Completing},
    // A scheduling-time decline (a metric neither backend can render, or the
    // Vulkan render path declining before dispatch) fails cleanly with its
    // message rather than stranding the session mid-schedule.
    {SessionState::Scheduling, SessionEvent::Error, SessionState::Failed},

    // From Rendering.
    {SessionState::Rendering, SessionEvent::TileComplete, SessionState::Scheduling},
    {SessionState::Rendering, SessionEvent::Cancel, SessionState::Cancelled},
    {SessionState::Rendering, SessionEvent::Error, SessionState::Failed},

    // From Completing.
    {SessionState::Completing, SessionEvent::OutputWritten, SessionState::Complete},
    {SessionState::Completing, SessionEvent::Error, SessionState::Failed},
    {SessionState::Completing, SessionEvent::Cancel, SessionState::Cancelled},

    // Cancel available from Scheduling.
    {SessionState::Scheduling, SessionEvent::Cancel, SessionState::Cancelled},
}};

inline constexpr StateMachineConfig<SessionState, SessionEvent, 14> kSessionConfig = {
    SessionState::Idle, kSessionTransitions};

// Which backend the session drives. A two-value enum, not a bool, so the
// selection reads at the call site (docs/STYLE.md section 1). The Vulkan path
// dispatches the Slang trace kernel through sirius::backend::ComputeDevice; the
// CPU path is the reference tracer and is unchanged.
enum class RenderBackend {
    Cpu,     // the reference geodesic tracer (docs/ARCHITECTURE.md section 4)
    Vulkan,  // the Slang compute kernel on a ComputeDevice
};

using WormholeTopology = core::WormholeTopology;

enum class DiskTemperatureModel : std::uint8_t {
    NovikovThorne,
    ShakuraSunyaev,
};

struct SessionCamera {
    bool operator==(const SessionCamera&) const = default;

    // The exposure samples a complete instantaneous radiance state.
    // Effective temperature at 1.5 times the disk inner edge [K].
    float disk_temperature_scale = core::kDefaultDiskTemperatureKelvin;
    float volumetric_h_over_r = core::kDefaultVolumetricHOverR;
    float volumetric_h_power = core::kDefaultVolumetricHPower;
    float volumetric_tau_midplane = core::kDefaultVolumetricTauMidplane;

    core::SkySettings sky, opposite_sky;
    double observer_time_m = 0;            // Central arrival time in units of M.
    double observer_distance = 50.0;       // Coordinate radius r, not the ratio r/M.
    double observer_inclination = 1.5708;  // 90 degrees.
    double observer_azimuth = 0.0;
    float camera_fov = 60.0f;
    double camera_roll_degrees = 0;

    // Camera four-velocity (P5): spatial beta in the local ray-component frame
    // (forward, up, right) = direction indices (1, 2, 3). Zero is a static
    // camera; the pinned render never sets these.
    double camera_beta_forward = 0.0;
    double camera_beta_up = 0.0;
    double camera_beta_right = 0.0;
    core::LensType lens_type = core::LensType::Pinhole;
    float camera_focal_length = core::kDefaultCameraFocalLength;
    float camera_aperture = core::kDefaultCameraAperture;
    float camera_focus_distance =
        core::kDefaultCameraFocusDistance;  // Geometric coordinate length from the camera.
};

struct SessionConfig;

// The CLI prices the same variable-size LRU as the rendering worker, with
// empty payloads. Bound metadata and lookup work even for tiny maps in long
// programs. A zero planning budget estimates the single-map baseline.
template <class Identity, class Storage>
class OrbitMapSet {
  public:
    explicit OrbitMapSet(std::uint64_t budget) : budget_(budget) {}
    bool Contains(const Identity& key) const {
        return std::any_of(entries_.begin(), entries_.end(),
                           [&](const Entry& e) { return e.key == key; });
    }
    // The caller checks that one map fits before selecting it. Evict before
    // allocating the new payload, including on a transition to a larger map.
    bool Select(const Identity& key, std::uint64_t bytes) {
        SIRIUS_PRE(bytes > 0 && (!budget_ || bytes <= budget_));
        for (auto it = entries_.begin(); it != entries_.end(); ++it) {
            if (it->key == key) {
                entries_.splice(entries_.begin(), entries_, it);
                return true;
            }
        }
        while (!entries_.empty() &&
               (entries_.size() >= 32 || !budget_ || bytes > budget_ - used_)) {
            used_ -= entries_.back().bytes;
            entries_.pop_back();
        }
        entries_.emplace_front(key, bytes, Storage{});
        used_ += bytes;
        peak_ = std::max(peak_, used_);
        return false;
    }
    void DiscardCurrent() {
        used_ -= entries_.front().bytes;
        entries_.pop_front();
    }
    void Clear() {
        entries_.clear();
        used_ = peak_ = 0;
    }
    bool Empty() const { return entries_.empty(); }
    const Identity& CurrentKey() const { return entries_.front().key; }
    Storage& Current() { return entries_.front().storage; }
    std::uint64_t PeakBytes() const { return peak_; }

  private:
    struct Entry {
        Identity key;
        std::uint64_t bytes;
        Storage storage;
    };
    const std::uint64_t budget_;
    std::uint64_t used_ = 0, peak_ = 0;
    std::list<Entry> entries_;
};

// The exclusive session lease covers selection, disjoint sample writes
// and rollback of an unfinished map before another reader can observe it.
class OrbitCache {
  public:
    static bool Spherical(const SessionConfig& config);
    static SessionCamera ReferenceCamera(SessionCamera camera, bool spherical,
                                         bool thermal = false) {
        // Thin-disk event maps retain the dimensionless temperature and
        // frequency ratio. Volume maps already contain integrated radiance.
        if (thermal) camera.disk_temperature_scale = core::kDefaultDiskTemperatureKelvin;
        if (spherical) {
            camera.observer_inclination = std::numbers::pi / 2;
            // A transverse boost fixes a screen direction. A displaced
            // pupil also rebuilds the metric frame at a different event.
            if (camera.camera_beta_up == 0 && camera.camera_beta_right == 0 &&
                camera.lens_type != core::LensType::ThinLens)
                camera.camera_roll_degrees = 0;
        }
        camera.observer_azimuth = 0;
        camera.observer_time_m = 0;
        camera.sky = {};
        camera.opposite_sky = {};
        return camera;
    }
    // A plan streams and verifies the file without allocating sample storage.
    std::optional<std::string> Load(const SessionConfig& config, const std::string& path,
                                    bool verify_only = false);
    std::optional<std::string> Save(const std::string& path);
    explicit OrbitCache(std::size_t bytes) : budget_(bytes) {}
    struct Device {
        backend::DeviceInfo info;
        std::size_t index;
        std::string precision;
        bool certified_escape;
        bool unique_identity;
        bool operator==(const Device&) const = default;
    };
    // Stable identity and exact file length for planning shared map storage.
    static std::pair<std::string, std::uint64_t> FileIdentity(const SessionConfig& config,
                                                              const std::optional<Device>& device);
    // Resolve the logical device, including enabled arithmetic features.
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    static base::Expected<Device> ResolveVulkanDevice();
#endif
    bool CanReplay(const SessionConfig& config, const Device& device);
    static std::uint64_t RequiredBytes(int width, int height, int spp, bool volume = false) {
        return static_cast<std::uint64_t>(width) * height * spp *
               (sizeof(Sample) + (volume ? sizeof(Foreground) : 0));
    }
    std::size_t Budget() const { return budget_; }
    std::uint64_t Hits() const { return hits_.load(); }
    std::uint64_t Builds() const { return builds_.load(); }

  private:
    friend class RenderSession;
    struct DiskEvent {
        double time, azimuth;
        float radius, temperature, redshift;
        float emission_cosine;  // From the disk normal, in the gas frame.
    };
    struct Sky {
        std::array<double, 3> direction;  // Unit vector on the fixed sky axes.
        std::uint64_t footprint;          // detail::PackedSkyFootprint, with the sheet.
    };
    // Positive scale is the camera-to-source frequency ratio of a sky event.
    // The other values mark a disk event, a failed ray and, at zero, fixed
    // radiance. All fit 40 B.
    struct Sample {
        static constexpr double kDisk = -1, kFailed = -2;
        double scale = 0;
        union {
            std::array<float, 3> rgb{};
            Sky sky;
            DiskEvent disk;
        };
    };
    // Depth and emission are binary32 in TraceResult. Keep the original
    // values, including depth, for lossless import and export of v1 maps.
    struct Foreground {
        float depth{};
        std::array<float, 3> rgb{};
    };
    static_assert(sizeof(Foreground) == 16);
    struct Volume {
        float height, power, tau;
        int samples;
        bool operator==(const Volume&) const = default;
    };
    struct Key {
        SessionCamera camera;
        int width, height, spp;
        core::MetricId metric;
        double mass, spin, charge, lambda, throat_radius;
        WormholeTopology topology;
        float disk_outer_m;
        bool disk, beaming, evolving, spherical;
        DiskTemperatureModel model;
        core::color_modes::Mode colour;
        std::optional<Volume> volume;
        std::size_t PlaneSize() const { return static_cast<std::size_t>(width) * height * spp; }
        std::uint64_t ResidentBytes() const {
            return RequiredBytes(width, height, spp, volume.has_value());
        }
        std::size_t WireCount() const { return PlaneSize() * (volume ? 2 : 1); }
        std::optional<Device> device;
        bool operator==(const Key&) const = default;
    };
    struct Storage {
        std::unique_ptr<Sample[]> samples;
        std::unique_ptr<Foreground[]> foreground;
        static Storage Allocate(const Key& key) {
            return {std::make_unique<Sample[]>(key.PlaneSize()),
                    key.volume ? std::make_unique<Foreground[]>(key.PlaneSize()) : nullptr};
        }
    };
    using Record = std::array<std::uint8_t, 40>;
    using RecordBatch = std::array<Record, 1024>;
    static_assert(sizeof(RecordBatch) == 40 * 1024);
    static bool TransferRecord(Storage&, Record&, bool reading, const Key& key, std::size_t index);
    static Key MakeKey(const SessionConfig& config, std::optional<Device> device = {});
    static std::string MapHeader(const Key& key);
    const std::size_t budget_;
    std::atomic_flag busy_{};
    std::atomic<std::uint64_t> hits_{0}, builds_{0};
    OrbitMapSet<Key, Storage> maps_{budget_};
    bool imported_ = false;
    bool pending_ = false;
    bool exportable_ = false;
};

// Configuration consumed by the render session.
struct SessionConfig : SessionCamera {
    // Equirectangular image for the texture sky, twice as wide as high. PNG and
    // JPEG are read as sRGB, HDR and EXR as linear light. Empty selects the
    // bundled Milky Way.
    std::string sky_path;
    int width = 1920;
    int height = 1080;
    int tile_size = 64;
    int samples_per_pixel = 64;
    int thread_count = 0;                   // 0 = auto-detect, 1 = single-threaded.
    bool enable_parallel_rendering = true;  // Multi-threaded tile rendering.
    bool write_output = true;               // False for in-memory progressive previews.
    bool verbose_diagnostics = false;

    // Backend selection. Since the go-live flip (owner decision, 2026-07-18)
    // `auto` in the external config resolves to Vulkan when a device is present
    // and the complete scene is represented, falling back to Cpu with the
    // reason logged; `vulkan` selects Vulkan unconditionally and `cpu` pins CPU.
    RenderBackend backend = RenderBackend::Cpu;
    std::string output_path = "render.ppm";
    struct FrameTiming {
        int index;
        double fps;
        double shutter_angle = 0;
        std::vector<SessionCamera> camera_samples{};
        struct Shot {
            std::string name;
            int first;
            int frames;
        };
        std::optional<Shot> shot{};
        std::vector<core::ShutterSample> shutter_profile{};
        std::optional<double> scene_frame{};
        std::vector<double> scene_samples{};
        // Samples are band-major, ordered top to bottom even when time runs upward.
        int bands = 1;
        double readout_frames = 0;
        std::optional<double> camera_frame{}, grade_frame{};
        std::vector<double> camera_source_samples{};
        std::size_t SamplesPerBand() const { return camera_samples.size() / bands; }
        int FirstRow(int band, int height) const { return (band * height + bands - 1) / bands; }
        double PoseWeight(std::size_t first, std::size_t end) const {
            if (shutter_profile.empty()) return static_cast<double>(end - first);
            double weight = 0;
            for (; first < end; ++first)
                weight += shutter_profile[first % shutter_profile.size()].weight;
            return weight;
        }
    };
    std::optional<FrameTiming> frame_timing;
    std::shared_ptr<OrbitCache> orbit_cache;
    // CPU and retained Vulkan shutter replay use one pixel of events per worker.
    bool stream_orbit = false;
    // The exposure owner streams consecutive compatible poses within each band.
    bool stream_groups = false;
    std::vector<core::OrbitingSpot> disk_spots;
    std::optional<core::DiskEmission> disk_emission;
    // Statistical temperature structure and emergent spectrum. Both default to off.
    core::DiskStructureConfig disk_structure;
    core::ThinDiskAtmosphere disk_atmosphere;
    // Scenes whose thin disk is shaded from its emission event.
    bool HasDiskClock() const {
        return disk_emission.has_value() || !disk_spots.empty() ||
               disk_structure.temperature_sigma_dex != 0 || disk_atmosphere.Active();
    }
    bool cache_disk_events = false;

    // Spacetime identity and parameters; the id comes from the core registry.
    core::MetricId metric_id = core::MetricId::Schwarzschild;
    double black_hole_mass = 1.0;  // Geometric coordinate length; zero if M is not a parameter.
    double black_hole_spin = 0.0;
    double black_hole_charge = 0.0;      // Q/M (Reissner-Nordstrom, Kerr-Newman).
    double cosmological_constant = 0.0;  // Lambda (de Sitter family, spin = 0 only).

    // Disk temperature model.
    DiskTemperatureModel temperature_model = DiskTemperatureModel::NovikovThorne;
    float disk_outer_m = core::kDefaultDiskOuterM;
    bool enable_disk = true;

    // Doppler beaming toggle (P4). True (default) keeps the full disk physics and
    // the pinned render; false suppresses the approaching/receding asymmetry.
    bool doppler_beaming = true;

    // Exotic metric parameters.
    double throat_radius = core::kDefaultMorrisThorneThroatRadius;  // Morris-Thorne b0.
    WormholeTopology wormhole_topology = WormholeTopology::OneSheetCapture;
    double warp_velocity = core::kDefaultAlcubierreWarpVelocity;  // Alcubierre vs.
    double bubble_radius = core::kDefaultAlcubierreBubbleRadius;  // Alcubierre R.
    double bubble_sigma = core::kDefaultAlcubierreBubbleSigma;    // Inverse wall length sigma.

    // Post-processing (cinematic defaults).
    core::TonemapType tonemapper = core::TonemapType::AcesFit;  // Display fit (PPM/PNG).
    bool enable_bloom = true;
    float bloom_intensity = core::kDefaultBloomIntensity;
    float bloom_threshold = core::kDefaultBloomThreshold;
    float exposure = 3.0f;
    float contrast = 1.1f;
    float saturation = 1.15f;

    // Motion blur (disk rotation).
    bool enable_motion_blur = false;
    float shutter_time = core::kDefaultMotionBlurShutterTime;
    int motion_blur_samples = core::kDefaultMotionBlurSamples;

    // Volumetric disk.
    bool enable_volumetric_disk = false;
    int volumetric_samples = core::kDefaultVolumetricSamples;

    // Reserved typed request. The session rejects it until a covariant
    // geodesic radiative-transfer model is represented.
    bool enable_jets = false;

    // Astronomical colouring mode.
    using ColorMode = core::color_modes::Mode;
    ColorMode color_mode = core::color_modes::Mode::TrueColor;

    // Polarisation transport is a strict companion to ColorMode::Polarisation.
    // Typed callers must set both coherently; the external schema derives this
    // bool from its single colorMode field.
    bool enable_polarisation = false;

    // Optional deterministic procedural density modulation.
    bool enable_turbulence = false;
    // Reserved request: rejected until frequency-dependent covariant Compton
    // transfer is represented.
    bool enable_corona = false;

    // Filtered point-source star field (P3): render catalogue stars through the
    // beam footprint instead of the equirectangular texture. Default false keeps
    // the texture path and the pinned render.
    bool point_starfield = false;
    core::PointStarfieldConfig point_starfield_config;

    // Ray bundles (P2): propagate geodesic deviation on the live path and derive
    // per-pixel beam footprints. Default false keeps the point-sampled path.
    bool ray_bundles = false;

    // Optional bounded grain/halation/grade/vignette/bloom display finish.
    bool enable_film_finish = false;
    FilmConfig film_config = FilmConfig::Interstellar();
};

// Scalar beam limits and point-source filtering need the larger angular
// pitch at the equator even when a panorama crops the latitude interval.
[[nodiscard]] inline double PixelAngularSize(const SessionConfig& config) {
    const double vertical =
        (config.camera_fov * std::numbers::pi / 180.0) / std::max(1, config.height);
    if (config.lens_type == core::LensType::Equirectangular)
        return std::max(vertical, 2 * std::numbers::pi / std::max(1, config.width));
    return vertical;
}

// The texture lookup needs only the constant Cartesian tangent. Detector
// footprints and transported variations still require their full paths.
[[nodiscard]] inline bool UsesFlatTextureEscape(const SessionConfig& config) {
    return config.metric_id == core::MetricId::Minkowski && !config.enable_disk &&
           !config.ray_bundles && !config.point_starfield;
}

// Typed boundary shared by CPU initialisation and Vulkan capability selection.
// Small positive dimensions remain legal for probes, while production limits
// and every enum/feature dependency are enforced before allocation or dispatch.
[[nodiscard]] std::optional<std::string> SessionConfigIssue(const SessionConfig& config);

int DisplayWorkers(const SessionConfig& config);

// Texels of a sky image for memory admission, read from its header. Float
// formats count three times because they decode to more bytes. Zero if unreadable.
[[nodiscard]] std::uint64_t SkyAdmissionTexels(const std::string& path);

// Same configured display-linear transformation for final output and a separate
// provisional viewer snapshot. It never mutates the renderer's radiance owner.
void ApplySessionDisplayPipeline(std::vector<float>& pixels, int width, int height,
                                 const SessionConfig& config);

namespace detail {

// Camera frequency over source frequency for a past-directed ray launched with
// unit frequency in the camera frame. `position` and `tangent` are any event on
// the ray. In a stationary spacetime with Lambda = 0 the source is at rest at
// infinity and the ratio is exact. With a cosmological constant, or a warp
// bubble, no such observer exists: the source is then the Eulerian observer at
// the escape surface, by convention, and the event must be the escape event.
[[nodiscard]] std::optional<double> SkyFrequencyRatio(core::IMetric& metric,
                                                      const SessionConfig& config,
                                                      const core::Vec4& position,
                                                      const core::Vec4& tangent);

// Where a launched ray meets the sky, from the separated or flat solution and
// ignoring any disk. The outer value is empty if there is no closed form or it
// declined. The inner value is empty if the ray never reaches a sky.
[[nodiscard]] std::optional<std::optional<SkyArrival>> ClosedFormSky(core::IMetric& metric,
                                                                     const SessionConfig& config,
                                                                     double escape_radius,
                                                                     const core::Vec4& position,
                                                                     const core::Vec4& tangent);

[[nodiscard]] std::optional<SkyVector> UnitSkyDirection(const core::Vec4& direction);

// The CPU metric for a validated configuration, from the one factory.
[[nodiscard]] std::unique_ptr<core::IMetric> CreateSessionMetric(const SessionConfig& config);

}  // namespace detail

struct DirectRenderOwner;

// A sequence owns one decoded background. Images are immutable. Each session
// keeps a reference to its own, so loading another sky cannot disturb a render.
class StarfieldTexture {
  public:
    // Keep one immutable catalogue per sequence. Existing readers retain
    // their snapshot when a new configuration replaces the cached entry.
    [[nodiscard]] std::shared_ptr<const core::StarfieldSpatialIndex> Catalogue(
        const core::PointStarfieldConfig& config);

  private:
    // The sky image selected by the configuration, decoded once.
    [[nodiscard]] base::Expected<std::shared_ptr<const detail::SkyImage>> Sky(
        const SessionConfig& config, bool verbose);
    core::PointStarfieldConfig catalogue_config_;
    std::shared_ptr<const core::StarfieldSpatialIndex> catalogue_;
    friend class RenderSession;
    friend struct DirectRenderOwner;
    std::shared_ptr<DirectRenderOwner> idle_direct_;
    std::mutex mutex_;
    std::string path_;
    std::shared_ptr<const detail::SkyImage> image_;
};

// Orchestrates shared camera, trace, detector and output work.
class RenderSession {
  public:
    using FSM = StateMachine<SessionState, SessionEvent, 14>;
    using CompletionCallback =
        std::function<void(SessionState final_state, const std::string& message)>;

    RenderSession() : fsm_(kSessionConfig) { SetupActions(); }
    explicit RenderSession(std::shared_ptr<StarfieldTexture> texture) : RenderSession() {
        starfield_ = std::move(texture);
    }
    // Internal device-worker session. It retains Vulkan scene identity and
    // returns linear radiance to the owning renderer's publication boundary.
    RenderSession(backend::TraceStepExecutor& executor, int workers, int tile_edge,
                  std::shared_ptr<StarfieldTexture> texture = {},
                  std::optional<OrbitCache::Device> device = {}, bool replay_only = false,
                  int first_row = 0, int row_count = 0, std::span<double> exposure_sum = {})
        : fsm_(kSessionConfig),
          external_step_executor_(&executor),
          device_workers_(workers),
          device_tile_edge_(tile_edge) {
        starfield_ = std::move(texture);
        orbit_device_ = std::move(device);
        replay_only_ = replay_only;
        first_row_ = first_row;
        row_count_ = row_count;
        exposure_sum_ = exposure_sum;
        SetupActions();
    }
    ~RenderSession();

    RenderSession(const RenderSession&) = delete;
    RenderSession& operator=(const RenderSession&) = delete;
    RenderSession(RenderSession&&) = delete;
    RenderSession& operator=(RenderSession&&) = delete;

    // Configure and validate the session (must be in the Idle state).
    [[nodiscard]] base::Expected<void> Configure(const SessionConfig& config);

    // Launch asynchronously. Execute() is the synchronous convenience wrapper.
    bool Start();
    bool Cancel();

    // Block until the render thread (if any) finishes.
    void WaitForCompletion();

    // Run synchronously and return the final state.
    SessionState Execute() {
        if (!Start()) {
            return SessionState::Failed;
        }
        WaitForCompletion();
        return fsm_.GetState();
    }

    SessionState GetState() const { return fsm_.GetState(); }
    bool IsComplete() const { return IsTerminal(fsm_.GetState()); }
    bool IsRunning() const { return IsActive(fsm_.GetState()); }

    float GetProgress() const { return progress_.GetProgress(); }
    double GetEta() const { return progress_.GetEta(); }
    const TileScheduler& GetTileScheduler() const { return tiles_; }
    unsigned GetActivePointDetectorBatches() const {
        return active_point_detector_batches_.load(std::memory_order_relaxed);
    }
    DisplayBuffer& GetDisplayBuffer() { return display_; }
    const std::string& GetErrorMessage() const { return error_message_; }
    // Rays left out of the frame because their trace failed, and pixels with no
    // valid ray at all, which are drawn magenta. At most one ray in
    // kSamplesPerToleratedFailure may fail before the render itself fails.
    static constexpr std::uint64_t kSamplesPerToleratedFailure = 10000;
    std::uint64_t GetFailedSamples() const { return failed_samples_.load(); }
    std::uint64_t GetLostPixels() const { return lost_pixels_.load(); }
    // Read after Execute or WaitForCompletion, once the owning thread has joined.
    const std::optional<base::Error>& GetFailure() const { return failure_; }
    bool IsStopping() const {
        return stop_workers_.load() || progress_.GetCancellationToken().IsCancelled();
    }

    void SetCompletionCallback(CompletionCallback cb) {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        completion_callback_ = std::move(cb);
    }
    void SetProgressCallback(ProgressCallback cb) { progress_.SetCallback(cb); }
    // Advisory tiles do not commit a Vulkan caller display or output file.
    // Install before Start; delivery may clear/replace an installed callback.
    // Callbacks run without session/display/scheduler locks. Cancel is safe;
    // WaitForCompletion from a tile callback defers joining to the owning caller.
    // The session and callback captures must outlive that owner's final wait.
    void SetCompletedTileCallback(CompletedTileCallback cb) {
        std::lock_guard<std::mutex> lock(callback_mutex_);
        completed_tile_callback_ = std::move(cb);
    }

  private:
    void SetupActions();
    void OnEnterState(SessionState state);

    [[nodiscard]] base::Expected<void> Initialise();
    void ScheduleNextTile();
    void RunSession();
    void RequestStop();
    void RenderExposure();
    struct ExposureWorkers;
    // Borrowed by a synchronous CPU sample until its last tile finishes.
    ExposureWorkers* exposure_workers_ = nullptr;
    bool linear_only_ = false;
    // An uncached exposure child stores only its band. Camera coordinates
    // and detector block anchors always refer to the full image.
    int first_row_ = 0, row_count_ = 0;
    // Borrowed only until the owning exposure joins this child. Each
    // worker updates disjoint pixel triples in shutter order.
    std::span<double> exposure_sum_;
    int RenderHeight() const { return row_count_ ? row_count_ : config_.height; }
    std::atomic<std::shared_ptr<RenderSession>> active_sample_;
    void RenderTile(Tile* tile);
    void PublishCompletedTile(int x, int y, int width, int height, std::span<const float> rgba);
    void PublishCompletedTile(const Tile& tile);
    // Vulkan render path: dispatches the trace kernel per governed tile and
    // fills the display buffer, then fires AllTilesComplete so WriteOutput
    // applies the host display pipeline. Declines loudly (Error) when the
    // backend is absent, the metric is not on the Vulkan render path, or the
    // device cannot be opened.
    void RenderVulkanPath();
    [[nodiscard]] base::Expected<void> WriteOutput();
    void OnSessionEnd(SessionState state);
    void RecordFailure(const base::Error& error);

    // Shaded result of a single ray sample.
    struct PixelResult {
        float r = 0.0f, g = 0.0f, b = 0.0f;
    };

    struct DiskScratch {
        core::OrbitingSpot::LocalFrequency frequency;
        float radius = -1;
        core::DiskEmission::RadialPair rings{};
        float temperature = -1, redshift = 0, scale = 0, cosine = 0;
        PixelResult rgb;
    };

    // One traced sample, held until its whole pixel is traced.
    struct PendingSample {
        PixelResult rgb;
        detail::SkyArrival arrival;
        OrbitCache::Foreground layer;  // In front of the sky.
        core::CameraSample film;
        bool sky = false, failed = false;
    };
    // A pixel with no valid sample is magenta, which no sky or disk produces.
    static PixelResult MeanOfValidSamples(const PixelResult& sum, int valid) {
        if (valid == 0) return {1, 0, 1};
        const float inverse = 1.0f / static_cast<float>(valid);
        return {sum.r * inverse, sum.g * inverse, sum.b * inverse};
    }

    // Each worker owns one fixed-size detector block. Shutter scratch
    // is allocated lazily and bounded by one pixel of spatial samples.
    struct PixelBlock {
        int x = -1, y = -1, width = 0, height = 0;
        std::array<PixelResult, kPointDetectorBatchCapacity> pixels{};
        OrbitCache::Storage events;
        std::vector<DiskScratch> colours;
        std::vector<PendingSample> pending;
    };
    [[nodiscard]] bool UsesPhysicalPointDetector() const;
    [[nodiscard]] base::Expected<void> ShadeBlock(int x, int y, int width, int height,
                                                  backend::GeodesicTracer* tracer,
                                                  PixelBlock& result,
                                                  OrbitCache::Storage* scratch = nullptr) const;
    [[nodiscard]] base::Expected<std::vector<float>> ShadeTile(const Tile& tile,
                                                               backend::GeodesicTracer* tracer,
                                                               PixelBlock& cache) const;
    PixelResult ShadeDiskHit(const backend::TraceResult& result) const;
    [[nodiscard]] bool TolerateFailedSample(int x, int y, int sample,
                                            const std::string& reason) const;
    // Sky direction of an extra ray that only measures a footprint. Empty if it
    // does not reach the given sky.
    [[nodiscard]] std::optional<detail::SkyVector> ProbeSky(double film_x, double film_y,
                                                            const core::CameraSample& pupil,
                                                            bool opposite,
                                                            backend::GeodesicTracer* tracer) const;

    FSM fsm_;
    backend::TraceStepExecutor* external_step_executor_ = nullptr;
    int device_workers_ = 0;
    int device_tile_edge_ = 0;
    SessionConfig config_;
    TileScheduler tiles_;
    ProgressTracker progress_;
    DisplayBuffer display_;
    std::thread render_thread_;
    std::chrono::steady_clock::time_point started_;
    std::string error_message_;
    std::optional<base::Error> failure_;
    CompletionCallback completion_callback_;
    CompletedTileCallback completed_tile_callback_;
    mutable std::mutex callback_mutex_;
    std::atomic_flag preview_callback_failure_reported_{};
    std::atomic_flag preview_snapshot_failure_reported_{};

    // Physics components. metric_ is null when the CPU path cannot represent the
    // requested spacetime; the scheduler then refuses rather than substituting.
    std::unique_ptr<core::IMetric> metric_;
    std::unique_ptr<backend::GeodesicTracer> tracer_;
    std::unique_ptr<core::ICamera> camera_;
    std::optional<core::relativity::ObserverFrame> fixed_launch_frame_;
    core::Vec4 fixed_launch_position_{};
    bool separated_sky_ = false;
    std::optional<OrbitCache::Device> orbit_device_;
    std::optional<OrbitCache::Key> orbit_key_;
    OrbitCache* orbit_ = nullptr;
    std::span<OrbitCache::Sample> orbit_samples_;
    std::span<OrbitCache::Foreground> orbit_foreground_;
    bool reuse_orbit_ = false;
    bool replay_only_ = false;
    std::vector<double> spot_frequencies_;
    std::optional<core::DiskSurfaceStructure> disk_structure_;
    double disk_inner_m_ = 0;
    core::FilmRoll film_roll_;
    struct OrbitPose {
        double azimuth, time, cosine, sine, weight;
        double tilt_cosine = 1, tilt_sine = 0;
        core::FilmRoll roll{};
        core::SkyOrientation sky{}, opposite_sky{};
        float temperature_scale = core::kDefaultDiskTemperatureKelvin;
    };
    std::vector<OrbitPose> orbit_poses_;
    struct OrbitBand {
        std::size_t start, count;
        double weight;
    };
    std::vector<OrbitBand> orbit_bands_;
    const OrbitBand& OrbitBandAt(int y) const {
        return orbit_bands_[orbit_bands_.size() == 1 ? 0
                                                     : y * orbit_bands_.size() / config_.height];
    }
    const OrbitPose& FirstOrbitPose(int y) const { return orbit_poses_[OrbitBandAt(y).start]; }
    bool separate_exposure_ = false;
    core::SkyOrientation sky_, opposite_sky_;
    bool stationary_sky_ = true, stationary_opposite_sky_ = true;
    [[nodiscard]] base::Expected<void> PrepareOrbit();
    std::optional<PixelResult> ShadeDiskEvent(const OrbitCache::DiskEvent& event,
                                              const OrbitPose& pose,
                                              DiskScratch* previous = nullptr) const;
    [[nodiscard]] PixelResult ShadeSkyEvent(const OrbitCache::Sample& sample, const OrbitPose& pose,
                                            const OrbitCache::Foreground* layer) const;
    [[nodiscard]] bool ResolveOrbitSample(const OrbitCache::Sample& sample, const OrbitPose& pose,
                                          PixelResult& pixel, const OrbitCache::Foreground* layer,
                                          DiskScratch* previous = nullptr) const;
    PixelBlock pixel_block_;

    // Background sources shared by a sequence, and this session's sky image.
    std::shared_ptr<StarfieldTexture> starfield_;
    std::shared_ptr<const detail::SkyImage> sky_image_;
    std::optional<detail::SkyStencil> sky_stencil_;
    mutable std::atomic<std::uint64_t> failed_samples_{0}, lost_pixels_{0};

    // Filtered point-source star field (P3): accumulate catalogue stars through
    // the per-ray beam footprint (ray bundles on) or a pinhole sigma (bundles
    // off, the flicker baseline).
    std::unique_ptr<core::StarfieldGenerator> star_generator_;
    std::shared_ptr<const core::StarfieldSpatialIndex> star_index_;
    std::shared_ptr<const KerrDetectorCatalogue> kerr_detector_catalogue_;
    mutable std::atomic<unsigned> active_point_detector_batches_{0};
    double pixel_angular_size_ = 0.0;  // Nominal angular pitch in radians.
    void SampleStarfieldPoints(const backend::TraceResult& result, float& r, float& g,
                               float& b) const;

    // Multi-threaded tile rendering: each worker has its own tracer sharing the
    // metric, so no synchronisation is needed on the physics path.
    void RenderTilesParallel();
    struct TileRows;
    void WorkerThread(int thread_id, TileRows* rows);
    [[nodiscard]] base::Expected<Tile*> RenderTileThreaded(Tile& work, int thread_id,
                                                           TileRows* rows);

    std::vector<std::thread> worker_threads_;
    // Each worker owns one slot; the render thread reads them only after join.
    // Session failure and FSM transitions remain owned by the render thread.
    std::vector<std::optional<base::Error>> worker_errors_;
    std::vector<std::unique_ptr<backend::GeodesicTracer>> thread_tracers_;  // Per-thread tracers.
    std::vector<PixelBlock> thread_pixel_blocks_;
    std::vector<std::unique_ptr<backend::GeodesicTracer>> probe_tracers_;
    std::unique_ptr<RayWorkQueue> probe_workers_;
    std::mutex tile_mutex_;                  // Serializes tile completion and progress callbacks.
    std::mutex display_mutex_;               // Protects display buffer updates.
    std::atomic<bool> stop_workers_{false};  // Signal workers to stop.
    std::atomic<int> active_workers_{0};     // Workers currently rendering.
    int num_threads_ = 1;                    // Actual thread count.
    mutable std::mutex lifecycle_mutex_;
    std::condition_variable lifecycle_cv_;
    bool join_in_progress_ = false;
    std::thread::id render_thread_id_;
};

}  // namespace sirius::render
