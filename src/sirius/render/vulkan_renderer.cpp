// Vulkan render path implementation. See vulkan_renderer.h for the contract.
//
// Parameter mapping (Task A.3): the camera frame is built in world Cartesian to
// reproduce the CPU pinhole geometry exactly, so both backends trace the same
// scene. The CPU tracer places the observer at BlToCartesian(r, inclination,
// phi=0) and maps image +x -> +phi, image +y (top) -> -theta; the kernel's NDC
// runs v top-to-bottom, so camUp is +theta_hat. Retained Kerr-family stages
// share the Hamiltonian RK45 method and host event/source owner with the CPU.
// Other device metric shaders retain Cartesian RK4. Precision and arithmetic
// routes differ, so parity is numerical (docs/ARCHITECTURE.md section 3).

#include "sirius/render/vulkan_renderer.h"

#include "sirius/backend/cpu/geodesic_tracer.h"
#include "sirius/backend/device.h"

#ifdef SIRIUS_HAS_PACKAGED_SOFTWARE_VULKAN
#include "sirius/backend/vulkan/packaged_software.h"
#endif

#ifdef SIRIUS_HAS_RETAINED_COMPUTE
#include "sirius/backend/retained_trace_executor.h"
#endif
#include "sirius/base/resource_locator.h"
#include "sirius/core/camera.h"
#include "sirius/core/camera_launch.h"
#include "sirius/core/constants.h"
#include "sirius/core/coordinates.h"
#include "sirius/core/disk/novikov_thorne_disk.h"
#include "sirius/core/metrics/morris_thorne_family.h"
#include "sirius/core/metrics/registry.h"
#include "sirius/core/starfield.h"
#include "sirius/render/dispatch_governor.h"
#include "sirius/render/pixel_sampling.h"
#include "sirius/render/render_evidence.h"
#include "sirius/render/session/display_buffer.h"
#include "sirius/render/session/render_session.h"
#include "sirius/render/session/sky_texel.h"
#include "sirius/render/trace_continuation.h"
#include "sirius/render/trace_domain.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <format>
#include <fstream>
#include <iostream>
#include <limits>
#include <mutex>
#include <semaphore>
#include <span>
#include <string>
#include <thread>
#include <vector>

namespace sirius::render {

// One exclusive direct-dispatch device per sequence when idle. Shared
// ownership permits the session header to keep the backend type incomplete.
// Move the slot out before any work, so concurrent calls use separate devices.
struct DirectRenderOwner {
    std::unique_ptr<backend::ComputeDevice> device;
    backend::DeviceInfo inventory;
    std::size_t index;
    PrecisionRung precision;
    std::vector<std::uint32_t> spirv;
    backend::KernelHandle kernel;
    std::array<std::uint64_t, 7> sizes;
    std::array<backend::BufferHandle, 7> bindings;

    // Empty until point stars are uploaded. A catalogue can change content
    // without changing any buffer size.
    std::optional<core::PointStarfieldConfig> uploaded_catalogue;

    static base::Expected<std::shared_ptr<const detail::SkyImage>> Sky(
        StarfieldTexture& texture, const SessionConfig& config) {
        return texture.Sky(config, false);
    }

    static std::shared_ptr<DirectRenderOwner> Take(StarfieldTexture& texture) {
        std::lock_guard lock(texture.mutex_);
        return std::move(texture.idle_direct_);
    }

    static void Return(StarfieldTexture& texture, std::shared_ptr<DirectRenderOwner> owner) {
        std::lock_guard lock(texture.mutex_);
        if (!texture.idle_direct_) texture.idle_direct_ = std::move(owner);
    }
};

namespace {

using base::ErrorDomain;
using base::Expected;
using base::Fail;
namespace math = core::constants::math;

// --- Trace-kernel integration constants --------------------------------------
// Termination and step control for the Vulkan render dispatch. escape_radius and
// capture_factor mirrors the CPU session's exact Kerr-Schild capture surface.
// so the shadow and background geometry coincide; the step schedule is the
// kernel's own (the integrator differs from the CPU RK45 by design).
constexpr float kTraceStepScale = 0.08f;

// Original scene packet plus continuation action and bit-preserving epoch.
constexpr std::uint32_t kParamCount = kTraceParameterCount;
constexpr int kMaxVulkanVolumeSamples = 128;

// Kernel dispatch ids (must match trace.slang / gr_types.slang).
constexpr float kDispatchKerrSchild = 0.0f;
constexpr float kDispatchWarpDrive = 2.0f;
constexpr float kDispatchMorrisThorne = 3.0f;

// What the trace kernel needs to render one metric, or a decline.
struct KernelScene {
    float metric_id = kDispatchKerrSchild;
    float M = 0.0f;
    float a = 0.0f;  // absolute spin a = (a/M) * M
    float Q = 0.0f;
    float Lambda = 0.0f;
    float warp_vs = 0.0f;
    float warp_sigma = 0.0f;
    float warp_R = 0.0f;
    float throat_b0 = 0.0f;   // Morris-Thorne throat radius
    float worm_shape = 0.0f;  // 0 Ellis, 1 zero-tidal, 2 absurdly benign
    bool disk_enabled = false;
    std::string metric_name;
};

// Maps a session metric onto the trace kernel, or declines. The gpu-renderable
// set is exactly the registry's gpu_supported metrics the Cartesian render path
// carries: Minkowski/Schwarzschild/Kerr (Kerr-Schild family), Alcubierre, and
// Morris-Thorne through its exact isotropic Ellis chart (explicit dark
// one-sheet or traversing two-sheet topology, mirroring the CPU authority).
// Charge/lambda metrics (registry gpu_supported=false) decline loudly.
[[nodiscard]] Expected<KernelScene> MapMetric(const SessionConfig& config) {
    KernelScene scene;
    const auto info = core::MetricInfoFor(config.metric_id);
    scene.metric_name = info.canonical_name;

    switch (config.metric_id) {
        case core::MetricId::Minkowski:
            scene.metric_id = kDispatchKerrSchild;
            scene.M = 0.0f;
            scene.disk_enabled = false;
            return scene;
        case core::MetricId::Schwarzschild:
            scene.metric_id = kDispatchKerrSchild;
            scene.M = static_cast<float>(config.black_hole_mass);
            scene.disk_enabled = true;
            return scene;
        case core::MetricId::Kerr:
            scene.metric_id = kDispatchKerrSchild;
            scene.M = static_cast<float>(config.black_hole_mass);
            scene.a = static_cast<float>(config.black_hole_spin * config.black_hole_mass);
            scene.disk_enabled = true;
            return scene;
        case core::MetricId::Alcubierre:
            scene.metric_id = kDispatchWarpDrive;
            scene.warp_vs = static_cast<float>(config.warp_velocity);
            scene.warp_sigma = static_cast<float>(config.bubble_sigma);
            scene.warp_R = static_cast<float>(config.bubble_radius);
            scene.disk_enabled = false;
            return scene;
        case core::MetricId::MorrisThorne:
            scene.metric_id = kDispatchMorrisThorne;
            scene.throat_b0 = static_cast<float>(config.throat_radius);
            scene.worm_shape = 0.0f;  // Ellis; the session constructs Ellis(b0).
            scene.disk_enabled = false;
            return scene;
        case core::MetricId::ReissnerNordstrom:
        case core::MetricId::KerrNewman:
        case core::MetricId::DeSitter:
        case core::MetricId::SchwarzschildDeSitter:
            return Fail(ErrorDomain::kDevice, "select Vulkan render metric",
                        std::format("'{}' carries charge or a cosmological constant that is not "
                                    "plumbed to the Vulkan render dispatch (registry "
                                    "gpu_supported=false); use --cpu",
                                    info.canonical_name));
    }
    return Fail(ErrorDomain::kDevice, "select Vulkan render metric", "unknown metric id");
}

// Selects the precision-ladder rung (docs/ARCHITECTURE.md section 6).
// For legacy metrics, SIRIUS_PRECISION=fp64 selects the double-precision trace kernel
// (trace_fp64.spv); it requires the device to report shaderFloat64 and
// declines loudly otherwise, never silently running fp32 (docs/STYLE.md
// section 4). fp32-comp selects compensated legacy accumulation; retained
// metric transport shares the expanded binary32 route with fp32. Retained
// FP64 transport uses exact two-word products; all retained modes require the
// factory's arithmetic controls. Unset keeps the fp32 default. Unknown requests
// are configuration errors.
[[nodiscard]] Expected<PrecisionRung> SelectPrecisionRung(bool device_supports_fp64) {
    auto requested = ResolveVulkanPrecisionRequest();
    if (!requested) return std::unexpected(requested.error());
    if (*requested == PrecisionRung::Fp64 && !device_supports_fp64)
        return Fail(ErrorDomain::kDevice, "select precision rung",
                    "SIRIUS_PRECISION=fp64 requested but the device lacks shaderFloat64");
    return *requested;
}

[[nodiscard]] const char* RungName(PrecisionRung rung) {
    switch (rung) {
        case PrecisionRung::Fp32:
            return "fp32";
        case PrecisionRung::Fp32Comp:
            return "fp32-comp";
        case PrecisionRung::Fp64:
            return "fp64";
    }
    return "fp32";
}

[[nodiscard]] const char* RungKernelName(PrecisionRung rung) {
    switch (rung) {
        case PrecisionRung::Fp32:
            return "trace.spv";
        case PrecisionRung::Fp32Comp:
            return "trace_fp32comp.spv";
        case PrecisionRung::Fp64:
            return "trace_fp64.spv";
    }
    return "trace.spv";
}

[[nodiscard]] std::vector<std::uint32_t> LoadSpirv(PrecisionRung rung) {
    const std::string kernel_name = RungKernelName(rung);
    const auto path = base::ResolveResource("kernels/" + kernel_name);
    if (!path) {
        return {};
    }
    std::ifstream file(*path, std::ios::binary | std::ios::ate);
    if (!file) return {};
    const auto size = static_cast<std::size_t>(file.tellg());
    if (size == 0 || size % sizeof(std::uint32_t) != 0) return {};
    std::vector<std::uint32_t> words(size / sizeof(std::uint32_t));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(words.data()), static_cast<std::streamsize>(size));
    return words;
}

bool HostProjectedLens(core::LensType lens) {
    return lens == core::LensType::Fisheye || lens == core::LensType::Equirectangular;
}

// Fills the scene-invariant slots of the params buffer (everything except the
// per-tile origin/size in [32..35], written per dispatch).
void FillSceneParams(std::vector<float>& params, const SessionConfig& config,
                     const KernelScene& scene) {
    const double theta = config.observer_inclination;
    const double st = std::sin(theta);
    const double ct = std::cos(theta);
    const double phi = config.observer_azimuth;
    const double sp = std::sin(phi);
    const double cp = std::cos(phi);
    const double r = config.observer_distance;

    params[0] = static_cast<float>(config.width);
    params[1] = static_cast<float>(config.height);
    params[2] = scene.metric_id;
    params[3] = scene.M;
    params[4] = scene.a;
    params[5] = scene.Q;
    params[6] = scene.Lambda;

    // Match GeodesicTracer::InitializeLightray exactly. The observer position
    // is the oblate Boyer-Lindquist -> Kerr-Schild Cartesian map, not a
    // spherical substitution. Camera directions are local orthonormal
    // components rotated about the actual Cartesian azimuth of that position.
    const double x = (r * cp - scene.a * sp) * st;
    const double y = (r * sp + scene.a * cp) * st;
    const double cartesian_phi = std::atan2(y, x);
    const double cart_sp = std::sin(cartesian_phi);
    const double cart_cp = std::cos(cartesian_phi);
    params[7] = static_cast<float>(x);
    params[8] = static_cast<float>(y);
    params[9] = static_cast<float>(r * ct);
    params[10] = static_cast<float>(-st * cart_cp);
    params[11] = static_cast<float>(-st * cart_sp);
    params[12] = static_cast<float>(-ct);
    params[13] = static_cast<float>(-cart_sp);
    params[14] = static_cast<float>(cart_cp);
    params[15] = 0.0f;
    params[16] = static_cast<float>(ct * cart_cp);
    params[17] = static_cast<float>(ct * cart_sp);
    params[18] = static_cast<float>(-st);

    params[19] = static_cast<float>(config.camera_fov * math::kPi / 180.0);  // full-angle radians
    params[20] = static_cast<float>(config.width) / static_cast<float>(config.height);

    const TraceDomainParameters trace_domain = BuildTraceDomainParameters({
        .metric_id = config.metric_id,
        .metric_mass = config.black_hole_mass,
        .cosmological_constant = config.cosmological_constant,
        .observer_radius = config.observer_distance,
        .throat_radius = config.throat_radius,
        .bubble_radius = config.bubble_radius,
        .bubble_sigma = config.bubble_sigma,
    });
    params[21] = static_cast<float>(kRenderTraceMaximumAttempts);
    params[22] = kTraceStepScale;
    params[23] = trace_domain.vulkan_min_step;
    params[24] = trace_domain.max_step;
    params[25] = trace_domain.escape_radius;
    params[26] = kRenderTraceCaptureFactor;

    const double spin = (config.black_hole_mass > 0.0) ? config.black_hole_spin : 0.0;
    const double isco = core::AccretionDiskD::ComputeIsco(spin);
    params[27] = scene.disk_enabled ? 1.0f : 0.0f;
    params[28] = static_cast<float>(isco * config.black_hole_mass);
    params[29] = static_cast<float>(config.disk_outer_m * config.black_hole_mass);
    params[30] = config.disk_temperature_scale;

    // [31..34] tile origin/size: written per tile. [35..37] are unused.
    params[38] = scene.warp_vs;
    params[39] = scene.warp_sigma;
    params[40] = scene.warp_R;

    // Ray bundles (P2): propagate two deviation vectors in the trace kernel and
    // carry the geometric-mean expansion in radiance alpha. Off by default so the
    // parity and pinned renders are unchanged.
    params[41] = config.ray_bundles ? 1.0f : 0.0f;

    // Morris-Thorne (dispatch id 3): throat radius and shape selector.
    params[42] = scene.throat_b0;
    params[43] = scene.worm_shape;
    params[44] = 0.5f;  // Per-dispatch sub-pixel sample u.
    params[45] = 0.5f;  // Per-dispatch sub-pixel sample v.
    params[46] = 0.0f;  // Running-average sample index.
    params[47] = static_cast<float>(config.camera_beta_forward);
    params[48] = static_cast<float>(config.camera_beta_up);
    params[49] = static_cast<float>(config.camera_beta_right);
    params[50] = config.temperature_model == DiskTemperatureModel::ShakuraSunyaev ? 1.0f : 0.0f;
    params[51] = config.doppler_beaming ? 1.0f : 0.0f;
    params[52] = HostProjectedLens(config.lens_type)            ? 2.0f
                 : config.lens_type == core::LensType::ThinLens ? 1.0f
                                                                : 0.0f;
    params[53] = config.camera_focal_length;
    params[54] = config.camera_aperture;
    params[55] = config.camera_focus_distance;
    params[56] = config.point_starfield ? 1.0f : 0.0f;
    params[57] = static_cast<float>(PixelAngularSize(config));
    params[58] = config.point_starfield_config.brightness_scale;
    params[59] = config.enable_volumetric_disk ? 1.0f : 0.0f;
    params[60] = config.volumetric_h_over_r;
    params[61] = config.volumetric_h_power;
    params[62] = config.volumetric_tau_midplane;
    params[63] = static_cast<float>(config.volumetric_samples);
    params[64] = config.enable_turbulence ? 1.0f : 0.0f;
    params[65] = config.wormhole_topology == WormholeTopology::TwoSheet ? 1.0f : 0.0f;
    params[66] = 0.5f;  // Per-dispatch finite-pupil sample u.
    params[67] = 0.5f;  // Per-dispatch finite-pupil sample v.

    // 68 and 69 belong to continuation control. A zero mask leaves legacy
    // launch and escape arithmetic untouched, including signed zeros.
    unsigned flags = 0;
    const core::FilmRoll roll(config.camera_roll_degrees);
    if (!HostProjectedLens(config.lens_type) && roll != core::FilmRoll{}) {
        flags |= 1u;
        double right = 1, up = 0;
        roll.Apply(right, up);
        params[71] = static_cast<float>(right);
        params[72] = static_cast<float>(up);
    }
    if (config.color_mode == core::color_modes::Mode::Bolometric) flags |= 8u;
    params[70] = static_cast<float>(flags);
}

// Texture sky of a directly dispatched scene. The kernel returns each ray's
// terminal event, and the host filters the sky with the code the CPU session
// uses, so both backends share one image, footprint and frequency shift.
class DirectSky {
  public:
    // Rays held for one region, 72 bytes each.
    static constexpr std::int64_t kMaximumRays = std::int64_t{1} << 20;

    DirectSky(const SessionConfig& config, std::shared_ptr<const detail::SkyImage> image)
        : config_(config),
          image_(std::move(image)),
          stencil_(config.samples_per_pixel, config.lens_type != core::LensType::ThinLens),
          sky_(config.sky),
          opposite_sky_(config.opposite_sky),
          roll_(config.camera_roll_degrees),
          metric_(detail::CreateSessionMetric(config)) {
        escape_radius_ =
            BuildTraceDomainParameters({
                                           .metric_id = config.metric_id,
                                           .metric_mass = config.black_hole_mass,
                                           .cosmological_constant = config.cosmological_constant,
                                           .observer_radius = config.observer_distance,
                                           .throat_radius = config.throat_radius,
                                           .bubble_radius = config.bubble_radius,
                                           .bubble_sigma = config.bubble_sigma,
                                       })
                .escape_radius;
        core::CameraConfig camera;
        camera.r = config.observer_distance;
        camera.theta = config.observer_inclination;
        camera.phi = config.observer_azimuth;
        camera.fov = config.camera_fov;
        camera.width = config.width;
        camera.height = config.height;
        camera.beta_x = config.camera_beta_forward;
        camera.beta_y = config.camera_beta_up;
        camera.beta_z = config.camera_beta_right;
        camera.focal_length = config.camera_focal_length;
        camera.aperture = config.camera_aperture;
        camera.focus_distance = config.camera_focus_distance;
        camera_ = core::CreateCamera(config.lens_type, camera);
        ForEachCameraSample(config.samples_per_pixel,
                            [&](const CameraSample& sample) { film_.push_back(sample); });
        // Ellis probes have a closed form. A warp bubble needs traced ones. They
        // go first, so the kernel's running mean starts at the real samples.
        if (stencil_.NeedsProbes() && config.metric_id != core::MetricId::MorrisThorne)
            for (const auto& sample : film_)
                for (const auto& [du, dv] : stencil_.ProbeOffsets()) {
                    auto probe = sample;
                    probe.image_u += static_cast<float>(du);
                    probe.image_v += static_cast<float>(dv);
                    rays_.push_back(probe);
                }
        probes_ = rays_.size();
        rays_.insert(rays_.end(), film_.begin(), film_.end());
    }

    std::span<const CameraSample> Rays() const { return rays_; }
    std::size_t Probes() const { return probes_; }

    template <class Real>
    void Store(std::int64_t pixel, std::size_t ray, const TraceContinuationRecord<Real>& record) {
        const auto index = static_cast<std::size_t>(pixel) * rays_.size() + ray;
        if (ends_.size() <= index) ends_.resize(index + 1);
        auto& end = ends_[index];
        for (int i = 0; i < 4; ++i) {
            end.position(i) = record.physical[0][static_cast<std::size_t>(i)];
            end.tangent(i) = record.physical[1][static_cast<std::size_t>(i)];
        }
        end.termination = static_cast<TraceTermination>(record.control[1]);
    }

    // Replace RGB and keep the beam expansion in alpha.
    Expected<void> Shade(const DispatchRegion& region, std::span<float> rgba) {
        const auto rays = region.Pixels() * static_cast<std::int64_t>(rays_.size());
        const int workers = static_cast<int>(std::clamp<std::int64_t>(
            std::min<std::int64_t>(DisplayWorkers(config_), rays / 1024), 1, region.height));
        std::atomic<int> next{0};
        std::atomic<bool> valid{true};
        const auto run = [&] {
            for (int row = next++; row < region.height && valid; row = next++)
                for (int column = 0; column < region.width; ++column) {
                    const auto pixel =
                        static_cast<std::size_t>(row) * static_cast<std::size_t>(region.width) +
                        static_cast<std::size_t>(column);
                    const auto rgb =
                        ShadePixel(region.x + column, region.y + row, &ends_[pixel * rays_.size()]);
                    if (!rgb) {
                        valid = false;
                        return;
                    }
                    std::copy(rgb->begin(), rgb->end(),
                              rgba.begin() + static_cast<std::ptrdiff_t>(4 * pixel));
                }
        };
        {
            std::vector<std::jthread> threads;
            for (int i = 1; i < workers; ++i) threads.emplace_back(run);
            run();
        }
        if (!valid)
            return Fail(ErrorDomain::kPhysics, "shade Vulkan sky",
                        "an escaped ray has no represented sky event");
        return {};
    }

  private:
    struct End {
        core::Vec4 position{}, tangent{};
        TraceTermination termination = TraceTermination::Running;
        bool Escaped() const {
            return termination == TraceTermination::ObserverEscape ||
                   termination == TraceTermination::OppositeEscape;
        }
    };

    std::optional<detail::SkyArrival> Arrive(const End& end) const {
        auto direction =
            backend::GeodesicTracer::ProjectTerminalSky(*metric_, end.position, end.tangent);
        const bool opposite = end.termination == TraceTermination::OppositeEscape;
        if (direction && opposite)
            direction = core::MapEllisSecondSheetSkyDirection(end.position, *direction);
        const auto ratio = detail::SkyFrequencyRatio(*metric_, config_, end.position, end.tangent);
        if (!direction || !ratio) return std::nullopt;
        const auto unit = detail::UnitSkyDirection(*direction);
        if (!unit) return std::nullopt;
        return detail::SkyArrival{*unit, *ratio, opposite};
    }

    std::optional<detail::SkyVector> ProbeClosedForm(double x, double y, const CameraSample& film,
                                                     bool opposite) const {
        const auto projection =
            camera_->ProjectFilmForObserver(x, y, film.pupil_u, film.pupil_v, roll_);
        if (!projection || !projection->ray.active) return std::nullopt;
        const auto launch = core::LaunchCameraRay(*metric_, 0, projection->ray);
        if (!launch) return std::nullopt;
        const auto sky = detail::ClosedFormSky(*metric_, config_, escape_radius_, launch->position,
                                               launch->tangent);
        if (!sky || !*sky || (*sky)->opposite != opposite) return std::nullopt;
        return (*sky)->direction;
    }

    std::optional<std::array<float, 3>> ShadePixel(int x, int y, const End* ends) const {
        const auto count = film_.size();
        std::vector<std::optional<detail::SkyArrival>> arrivals(count);
        for (std::size_t j = 0; j < count; ++j) {
            const auto& end = ends[probes_ + j];
            if (!end.Escaped()) continue;
            arrivals[j] = Arrive(end);
            if (!arrivals[j]) return std::nullopt;
        }
        std::array<float, 3> sum{};
        for (std::size_t j = 0; j < count; ++j) {
            if (!arrivals[j]) continue;
            const auto& arrival = *arrivals[j];
            const auto find = [&](std::size_t k) -> const detail::SkyVector* {
                const auto& other = arrivals[k];
                return other && other->opposite == arrival.opposite ? &other->direction : nullptr;
            };
            const auto probe = [&](double du, double dv) -> std::optional<detail::SkyVector> {
                if (probes_ == 0)
                    return ProbeClosedForm(x + double(film_[j].image_u) + du,
                                           y + double(film_[j].image_v) + dv, film_[j],
                                           arrival.opposite);
                const auto offsets = stencil_.ProbeOffsets();
                const auto at = static_cast<std::size_t>(
                    std::ranges::find(offsets, std::array{du, dv}) - offsets.begin());
                const auto& end = ends[j * offsets.size() + at];
                if (!end.Escaped()) return std::nullopt;
                const auto side = Arrive(end);
                if (!side || side->opposite != arrival.opposite) return std::nullopt;
                return side->direction;
            };
            const auto footprint = stencil_.Footprint(j, arrival.direction, find, probe);
            // Round as saved records do, so both backends filter alike.
            const auto packed =
                detail::PackedSkyFootprint::Pack(arrival.direction, footprint, arrival.opposite);
            const auto rgb =
                detail::ShadeSky(*image_, arrival.opposite ? opposite_sky_ : sky_,
                                 arrival.direction, arrival.frequency_ratio,
                                 detail::PackedSkyFootprint::Unpack(arrival.direction, packed));
            for (std::size_t c = 0; c < 3; ++c) sum[c] += rgb[c];
        }
        for (auto& channel : sum) channel *= 1.0f / static_cast<float>(count);
        return sum;
    }

    const SessionConfig& config_;
    std::shared_ptr<const detail::SkyImage> image_;
    detail::SkyStencil stencil_;
    core::SkyOrientation sky_, opposite_sky_;
    core::FilmRoll roll_;
    std::unique_ptr<core::IMetric> metric_;
    std::unique_ptr<core::ICamera> camera_;
    double escape_radius_ = 0;
    std::vector<CameraSample> film_, rays_;
    std::size_t probes_ = 0;
    std::vector<End> ends_;
};

bool UniqueDevice(std::span<const backend::DeviceInfo> inventory, std::size_t index) {
    const auto& selected = inventory[index];
    const auto nonzero = [](const auto& uuid) {
        return std::any_of(uuid.begin(), uuid.end(), [](auto byte) { return byte != 0; });
    };
    return nonzero(selected.device_uuid) && nonzero(selected.driver_uuid) &&
           std::count_if(inventory.begin(), inventory.end(), [&](const auto& other) {
               return other.device_uuid == selected.device_uuid &&
                      other.driver_uuid == selected.driver_uuid;
           }) == 1;
}

Expected<std::unique_ptr<backend::ComputeDevice>> OpenSelectedDevice(
    const backend::DeviceInfo& selected, std::size_t index) {
    auto opened = backend::CreateVulkanDevice(index);
    if (!opened) return std::unexpected(opened.error());
    auto actual = (*opened)->Info();
    // Inventory cannot enable the logical-device FMA feature.
    actual.fma_fp32_enabled = selected.fma_fp32_enabled;
    if (actual != selected)
        return Fail(ErrorDomain::kDevice, "open render device",
                    "selected device inventory changed while opening it");
    // Without a usable counter the submission limit keeps judging host time.
    (void)(*opened)->EnableDeviceTiming();
    return opened;
}

void LogHostStalls(const VulkanRenderStats& stats) {
    if (stats.host_stalls)
        std::clog << std::format(
                         "[Vulkan] Host stalls: {} wait(s) over {} ms, longest {:.1f} ms, with "
                         "device time within the limit\n",
                         stats.host_stalls, kDispatchStopMs, stats.maximum_host_stall_ms)
                  << std::flush;
}

#ifdef SIRIUS_HAS_RETAINED_COMPUTE
struct RetainedRenderPlan {
    std::uint64_t budget = 0, allocation = 0;
    double target = 0;
    std::size_t capacity = 0, ray_capacity = 0;
    int work_edge = 1;
    TilePlan tiles;
};

Expected<RetainedRenderPlan> PlanRetainedRender(const SessionConfig& config,
                                                backend::ComputeDevice& device) {
    const auto budget = ResolveBudgetBytes(device.Info().render_memory_bytes);
    if (!budget) return std::unexpected(budget.error());
    const auto usable = static_cast<std::uint64_t>(double(*budget) * kResidencyFraction);
    const auto target = ResolveDispatchTargetMs(kDefaultDispatchTargetMs);
    if (!target) return std::unexpected(target.error());
    // This device belongs solely to one retained owner. Replanning must not
    // charge its existing twelve buffers a second time.
    const bool flat_texture = UsesFlatTextureEscape(config);
    const bool detector = config.point_starfield && config.black_hole_charge == 0 &&
                          config.cosmological_constant == 0;
    // The single flat-space observer projection precedes all host shading.
    // Publish blocks instead of contending on the display for every pixel.
    constexpr int texture_edge = 32;
    const int work_edge = detector ? kPointDetectorBlockEdge : (flat_texture ? texture_edge : 1);
    const auto work_count = static_cast<std::size_t>((config.width + work_edge - 1) / work_edge) *
                            ((config.height + work_edge - 1) / work_edge);
    const auto rays_per_work = detector ? kPointDetectorProbeBatchSize : 1;
    const auto physical = device.Info().kind == backend::DeviceKind::kIntegratedGpu ||
                          device.Info().kind == backend::DeviceKind::kDiscreteGpu;
    const std::size_t row_limit =
        physical || device.Info().kind == backend::DeviceKind::kSoftware ? 128 : 64;
    const auto desired_rays =
        flat_texture ? 1 : std::min<std::size_t>(64, work_count * rays_per_work);
    std::size_t capacity = flat_texture ? 1 : std::min(row_limit, 2 * desired_rays);
    constexpr auto minimum_tile_bytes = kMinTileEdge * kMinTileEdge * kTileWorkingSetBytesPerPixel;
    std::uint64_t allocation = 0;
    while (capacity > 0) {
        auto required = backend::RetainedCompute::RequiredAllocationBytes(device, capacity);
        if (!required) return std::unexpected(required.error());
        if (*required <= usable && minimum_tile_bytes <= usable - *required) {
            allocation = *required;
            break;
        }
        --capacity;
    }
    if (capacity == 0)
        return Fail(ErrorDomain::kDevice, "allocate retained renderer",
                    "budget cannot seat one bounded ray batch");
    const auto tiles =
        DeriveTilePlan(*budget, std::max(config.width, kMinTileEdge),
                       std::max(config.height, kMinTileEdge), allocation, kMinTileEdge);
    if (!tiles) return std::unexpected(tiles.error());
    return RetainedRenderPlan{
        *budget,   allocation, *target, capacity, std::min(desired_rays, capacity),
        work_edge, *tiles};
}

struct RetainedRenderOwner {
    // Handles cannot be released separately. Retire the entire pair, with
    // compute destroyed before its device.
    std::unique_ptr<backend::ComputeDevice> device;
    std::unique_ptr<backend::RetainedCompute> compute;
    backend::DeviceInfo inventory;
    std::size_t device_index = 0;
    PrecisionRung rung = PrecisionRung::Fp32;
    RetainedRenderPlan plan;
    bool cacheable = false;
    bool unique_identity = false;
};

struct RetainedOwnerStore;
constinit std::atomic<RetainedOwnerStore*> existing_retained_store{nullptr};
struct RetainedOwnerStore {
    std::mutex mutex;
    std::unique_ptr<RetainedRenderOwner> idle;
    RetainedOwnerStore() { existing_retained_store.store(this, std::memory_order_release); }
    ~RetainedOwnerStore() { existing_retained_store.store(nullptr, std::memory_order_release); }
};

void RetainIdleOwner(std::unique_ptr<RetainedRenderOwner> owner) {
    if (!owner->cacheable) return;
    // Initialize only after device creation initialized the backend process
    // pipeline cache. The idle device is consequently destroyed first.
    static RetainedOwnerStore store;
    std::lock_guard lock(store.mutex);
    if (!store.idle) store.idle = std::move(owner);
    // An unused concurrent owner is destroyed after the lock is released.
}

bool CertifiedEscape(const backend::DeviceInfo& info, PrecisionRung rung) {
    const bool physical = info.kind == backend::DeviceKind::kIntegratedGpu ||
                          info.kind == backend::DeviceKind::kDiscreteGpu;
    // Both retained arithmetic routes commit the expansion consumed by the
    // same host continuation certificate.
    bool certified_device = physical;
#ifdef SIRIUS_HAS_PACKAGED_SOFTWARE_VULKAN
    certified_device = certified_device || backend::detail::UsesSealedRetainedModules(info);
#endif
    bool certified_escape = rung != PrecisionRung::Fp64 && certified_device;
#if !SIRIUS_RELEASE_RESOURCE_LOCKED
    if (const char* cert = std::getenv("SIRIUS_CERTIFIED_SPHERICAL_ESCAPE");
        cert && std::strcmp(cert, "1") == 0)
        certified_escape = true;
#endif
    return certified_escape;
}

Expected<std::unique_ptr<RetainedRenderOwner>> AcquireRetainedOwner(
    const SessionConfig& config, std::span<const backend::DeviceInfo> inventory, std::size_t index,
    PrecisionRung rung, bool has_tile_outlet) {
    const auto& selected = inventory[index];
    const bool unique = UniqueDevice(inventory, index);
    const bool cacheable =
        (selected.kind == backend::DeviceKind::kSoftware || has_tile_outlet) && unique;
    std::unique_ptr<RetainedRenderOwner> owner;
    if (auto* store = existing_retained_store.load(std::memory_order_acquire)) {
        std::lock_guard lock(store->mutex);
        owner = std::move(store->idle);
    }
    // Never hold the slot lock during device work or callbacks. An overlapping
    // or recursive render obtains a fresh device as before.
    if (owner && cacheable && owner->inventory == selected && owner->device_index == index &&
        owner->rung == rung) {
        const auto plan = PlanRetainedRender(config, *owner->device);
        if (!plan) return std::unexpected(plan.error());
        if (owner->plan.budget == plan->budget && owner->plan.target == plan->target &&
            owner->compute->Capacity() == plan->capacity &&
            owner->device->BufferAllocationBytes() == plan->allocation) {
            auto limit = owner->device->SetBufferAllocationLimit(plan->tiles.usable_bytes);
            if (!limit) return std::unexpected(limit.error());
            owner->plan = *plan;
            owner->compute->ResetStatistics();
            return owner;
        }
    }
    // Replacing only compute would leave its old buffers in the device tables.
    // Incompatible capacity, precision, budget, target or identity retires both.
    owner.reset();
    auto opened = OpenSelectedDevice(selected, index);
    if (!opened) return std::unexpected(opened.error());
    const auto plan = PlanRetainedRender(config, **opened);
    if (!plan) return std::unexpected(plan.error());
    auto limit = (*opened)->SetBufferAllocationLimit(plan->tiles.usable_bytes);
    if (!limit) return std::unexpected(limit.error());
    auto compute = backend::RetainedCompute::Create(**opened, plan->capacity,
                                                    rung == PrecisionRung::Fp64, plan->target);
    if (!compute) return std::unexpected(compute.error());
    if ((*opened)->BufferAllocationBytes() != plan->allocation)
        return Fail(
            ErrorDomain::kInternal, "allocate retained renderer",
            std::format("buffer plan differs from actual allocation: planned_bytes={}, "
                        "actual_bytes={}, capacity={}",
                        plan->allocation, (*opened)->BufferAllocationBytes(), plan->capacity));
    owner = std::make_unique<RetainedRenderOwner>();
    owner->device = std::move(*opened);
    owner->compute = std::move(*compute);
    owner->inventory = selected;
    owner->device_index = index;
    owner->rung = rung;
    owner->plan = *plan;
    owner->cacheable = cacheable;
    owner->unique_identity = unique;
    return owner;
}

Expected<VulkanRenderStats> RenderRetained(const SessionConfig& config, DisplayBuffer& display,
                                           RetainedRenderOwner& owner, int first_row, int row_count,
                                           const std::function<void(int, int)>& on_tile,
                                           const std::function<bool()>& should_cancel,
                                           const CompletedTileCallback& on_completed_tile,
                                           bool& clean_cancellation,
                                           std::shared_ptr<StarfieldTexture> texture,
                                           std::span<double> exposure_sum) {
    clean_cancellation = false;
    auto& device = *owner.device;
    auto& compute = owner.compute;
    const auto rung = owner.rung;
    const auto& plan = owner.plan.tiles;
    const auto capacity = owner.plan.capacity, ray_capacity = owner.plan.ray_capacity;
    const auto& info = device.Info();
    const bool certified_escape = CertifiedEscape(info, rung);
    std::optional<OrbitCache::Device> orbit_device;
    if (config.orbit_cache || config.stream_orbit)
        orbit_device = OrbitCache::Device{info, owner.device_index, RungName(rung),
                                          certified_escape, owner.unique_identity};
    // A streamed shutter traces on the device and replays only within
    // the active pixel. It must always prepare the transport kernels.
    const bool replay = config.orbit_cache && config.orbit_cache->CanReplay(config, *orbit_device);
    // Reprojection only reads host samples. Keep device admission and budget
    // checks but skip kernel warm-up and schedule blocks instead of single rays.
    const auto work_edge = replay ? 32 : owner.plan.work_edge;
    const auto work_count = static_cast<std::size_t>((config.width + work_edge - 1) / work_edge) *
                            ((row_count + work_edge - 1) / work_edge);
    std::clog << "[Vulkan] Retained renderer: " << device.Info().name << ", " << RungName(rung)
              << "; budget " << (owner.plan.budget / (1024 * 1024)) << " MiB, " << ray_capacity
              << " ray rows, " << capacity << " projection slots, " << work_count
              << " host work tiles of " << work_edge << "px" << std::endl;
    backend::RetainedCompute::PreparationStats preparation;
    if (replay) {
        std::clog << "[Vulkan] Replaying retained orbit map" << std::endl;
    } else if (device.Info().kind == backend::DeviceKind::kSoftware) {
        std::clog << "[Vulkan] initialising software retained kernels with zero active rays"
                  << std::endl;
        using Stages = backend::RetainedCompute::RendererStages;
        const auto prepared = compute->PrepareSoftwareRendererStages(
            preparation, should_cancel,
            UsesFlatTextureEscape(config) ? Stages::RayCameraOnly : Stages::Full);
        for (std::size_t i = 0; i < preparation.stages.size(); ++i) {
            const auto& stage = preparation.stages[i];
            if (stage.attempts == 0) continue;
            std::clog << "[Vulkan] software retained initialization: "
                      << backend::RetainedCompute::StageName(
                             static_cast<backend::RetainedCompute::KernelStage>(i))
                      << ", attempts=" << stage.attempts
                      << ", dispatch_attempts=" << stage.dispatch_attempts
                      << ", completed_dispatches=" << stage.completed_dispatches
                      << ", completed=" << stage.completed
                      << ", pipeline_setup_ms=" << stage.timing.pipeline_setup_ms
                      << ", command_setup_ms=" << stage.timing.command_setup_ms
                      << ", submit_wait_ms=" << stage.timing.submit_wait_ms
                      << ", cleanup_ms=" << stage.timing.cleanup_ms
                      << ", dispatch_total_ms=" << stage.timing.total_ms
                      << ", pipeline_created=" << stage.timing.pipeline_created
                      << ", write_buffer_calls=" << stage.write_buffer_calls
                      << ", write_buffer_ms=" << stage.write_buffer_ms
                      << ", write_buffer_bytes=" << stage.write_buffer_bytes
                      << ", header_restored=" << stage.header_restored << ", 0 active rays"
                      << std::endl;
        }
        std::clog << "[Vulkan] software retained initialization wall: "
                  << preparation.wall_ms / 1000 << "s" << std::endl;
        if (!prepared) return std::unexpected(prepared.error());
    } else if (!UsesFlatTextureEscape(config) && !on_completed_tile &&
               rung == PrecisionRung::Fp32) {
        const auto started = std::chrono::steady_clock::now();
        bool interrupted = false;
        const auto stop = [&] {
            interrupted = interrupted || (should_cancel && should_cancel());
            return interrupted;
        };
        const auto prepared = compute->PrepareDozenRendererPipelines(stop);
        if (prepared && *prepared != 0) {
            std::clog << "[Vulkan] Dozen retained pipeline preparation: " << *prepared
                      << " pipelines, "
                      << std::chrono::duration<double, std::milli>(
                             std::chrono::steady_clock::now() - started)
                             .count()
                      << " ms" << std::endl;
        }
        if (prepared && stop()) {
            clean_cancellation = true;
            return Fail(ErrorDomain::kPhysics, "prepare retained render", "render cancelled");
        }
    }
    // Poll the owner on this thread; device workers consume only the atomic
    // result, so an ordinary stateful cancellation callback is never raced.
    std::atomic<bool> cancelled{false};
    // The tracer admits only certified vacuum segments from a matching
    // committed phase and retains its normal stepping path when they fail.
    backend::RetainedTraceExecutor executor(
        *compute, [&] { return cancelled.load(); }, detail::dispatch_stop_ms.load(), ray_capacity,
        certified_escape ? backend::RetainedTraceExecutor::SphericalEscape::Certified
                         : backend::RetainedTraceExecutor::SphericalEscape::Disabled);
    // Host work items are screen blocks or pixels, independent of device residency.
    // Independent detector probes also feed this capacity. Each trace worker
    // has at most one pending interval; device residency stays bounded here.
    auto workers = ray_capacity;
    if (replay || UsesFlatTextureEscape(config)) {
        const auto threads = std::thread::hardware_concurrency();
        workers = std::min<std::size_t>({work_count, 64, threads > 1 ? threads - 1 : 1});
    }
    std::binary_semaphore completed_frame{0};
    RenderSession session(executor, static_cast<int>(workers), work_edge, std::move(texture),
                          std::move(orbit_device), replay, first_row,
                          row_count == config.height ? 0 : row_count, exposure_sum);
    auto worker_config = config;
    worker_config.write_output = false;
    worker_config.output_path = SessionConfig{}.output_path;
    const auto configured = session.Configure(worker_config);
    if (!configured) return std::unexpected(configured.error());
    if (on_tile)
        session.SetProgressCallback(
            [&](float, int done, int total, double) { on_tile(done, total); });
    if (on_completed_tile) session.SetCompletedTileCallback(on_completed_tile);
    session.SetCompletionCallback(
        [&](SessionState, const std::string&) { completed_frame.release(); });
    if (!session.Start())
        return Fail(ErrorDomain::kInternal, "start retained renderer",
                    "worker session did not start");
    constexpr auto progress_period = std::chrono::seconds(30);
    auto next_progress = std::chrono::steady_clock::now() + progress_period;
    std::optional<std::array<std::uint64_t, 6>> last_progress;
    bool reported_unchanged = false;
    while (!session.IsComplete()) {
        if (session.IsStopping()) cancelled = true;
        if (should_cancel && should_cancel()) {
            cancelled = true;
            (void)session.Cancel();
        }
        if (std::chrono::steady_clock::now() >= next_progress) {
            const auto progress = executor.Statistics();
            const auto& tiles = session.GetTileScheduler();
            const auto completed = tiles.GetCompletedCount();
            const auto detector_batches = session.GetActivePointDetectorBatches();
            const std::array counters{static_cast<std::uint64_t>(completed),
                                      progress.camera_batches,
                                      progress.sample_batches,
                                      progress.accepted_intervals,
                                      progress.rejected_intervals,
                                      static_cast<std::uint64_t>(detector_batches)};
            if (last_progress != counters || config.verbose_diagnostics) {
                std::clog << std::format(
                                 "[Vulkan] Retained progress: {}/{} work tiles, {} camera batches, "
                                 "{} accepted intervals, {} rejected intervals, {} sample batches, "
                                 "{} active point-detector batches\n",
                                 completed, tiles.GetTileCount(), progress.camera_batches,
                                 progress.accepted_intervals, progress.rejected_intervals,
                                 progress.sample_batches, detector_batches)
                          << std::flush;
                last_progress = counters;
                reported_unchanged = false;
            } else if (!reported_unchanged) {
                std::clog << std::format(
                                 "[Vulkan] Retained progress counters unchanged for {} seconds "
                                 "at {}/{} work tiles, {} active point-detector batches\n",
                                 progress_period.count(), completed, tiles.GetTileCount(),
                                 detector_batches)
                          << std::flush;
                reported_unchanged = true;
            }
            if (config.verbose_diagnostics) {
                std::clog << std::format(
                    "[Vulkan] Retained dispatcher first-request wait: completed_waits={}, "
                    "completed_wait_ms={:.6f}, maximum_completed_wait_ms={:.6f}, "
                    "awaiting_first_request={}, current_wait_ms={:.6f}\n",
                    progress.first_request_waits, progress.first_request_wait_ms,
                    progress.maximum_first_request_wait_ms, progress.awaiting_first_request,
                    progress.current_first_request_wait_ms);
                const auto measured = progress.interval_measurements;
                std::clog << std::format(
                    "[Vulkan] Retained attempt attribution: measured_rows={}, "
                    "h_min={:.9g}, h_mean={:.9g}, h_max={:.9g}, "
                    "h_frequency_over_length_min={:.9g}, h_frequency_over_length_mean={:.9g}, "
                    "h_frequency_over_length_max={:.9g}, dense_growth_limits={}, "
                    "tracer_rollbacks={}\n",
                    measured, progress.interval_min,
                    measured ? progress.interval_sum / static_cast<double>(measured) : 0,
                    progress.interval_max, progress.scaled_interval_min,
                    measured ? progress.scaled_interval_sum / static_cast<double>(measured) : 0,
                    progress.scaled_interval_max, progress.dense_growth_limits,
                    progress.tracer_rollbacks);
                constexpr std::array check_names{"embedded_phase", "projected_physical",
                                                 "dense_midpoint_physical", "refined_physical"};
                for (std::size_t i = 0; i < check_names.size(); ++i) {
                    const auto& check = progress.error_checks[i];
                    const auto finite = check.rows - check.refused - check.invalid;
                    std::clog << std::format(
                        "[Vulkan] Retained error attribution: {}, observed_rows={}, refused={}, "
                        "invalid={}, finite_ratio_mean={:.9g}, finite_ratio_max={:.9g}, "
                        "over_one={}, "
                        "dominant_admitted={}, dominant_rejected={}\n",
                        check_names[i], check.rows, check.refused, check.invalid,
                        finite ? check.finite_ratio_sum / static_cast<double>(finite) : 0,
                        check.finite_ratio_max, check.over_one,
                        progress.dominant_admitted_checks[i], progress.dominant_rejected_checks[i]);
                }
                std::clog << "[Vulkan] Retained scaled interval bins "
                             "(<=1e-6,1e-5,1e-4,1e-3,1e-2,1e-1,1,10,above10):";
                for (const auto count : progress.scaled_interval_bins) std::clog << ' ' << count;
                std::clog << "\n[Vulkan] Retained dominant error fields "
                             "(physical variation components8..39, central_RMS40, unavailable41):";
                for (std::size_t i = 0; i < progress.limiting_error_fields.size(); ++i)
                    if (progress.limiting_error_fields[i])
                        std::clog << ' ' << i << ':' << progress.limiting_error_fields[i];
                std::clog << '\n';
                // These cumulative host counters come from the dispatcher's locked
                // completed-batch snapshot. Shared submit timing is reported once
                // below; individual command counts still include both shared commands.
                for (std::size_t i = 0; i < progress.stage_timing.size(); ++i) {
                    const auto& stage = progress.stage_timing[i];
                    std::clog << std::format(
                        "[Vulkan] Retained cumulative stage: {}, "
                        "kernel_commands_including_shared={}, individual_submit_wait_ms={:.6f}, "
                        "individual_pipeline_setup_ms={:.6f}, individual_command_setup_ms={:.6f}, "
                        "individual_cleanup_ms={:.6f}, "
                        "individual_dispatch_total_ms_inclusive={:.6f}, "
                        "write_buffer_ms={:.6f}, read_buffer_ms={:.6f}\n",
                        backend::RetainedCompute::StageName(
                            static_cast<backend::RetainedCompute::KernelStage>(i)),
                        stage.submissions, stage.submit_wait_ms, stage.pipeline_setup_ms,
                        stage.command_setup_ms, stage.cleanup_ms, stage.dispatch_total_ms,
                        stage.write_buffer_ms, stage.read_buffer_ms);
                    std::clog
                        << "[Vulkan] Retained stage prefixes: "
                        << backend::RetainedCompute::StageName(
                               static_cast<backend::RetainedCompute::KernelStage>(i))
                        << " (successful kernel commands, including shared and inactive rows):";
                    for (std::size_t rows = 1; rows < stage.command_row_counts.size(); ++rows)
                        if (stage.command_row_counts[rows])
                            std::clog << ' ' << rows << ':' << stage.command_row_counts[rows];
                    std::clog << std::format(
                        "; raw completion flags zero/one/other={}/{}/{} "
                        "(successful readbacks, not host admission)\n",
                        stage.completion_flag_counts[0], stage.completion_flag_counts[1],
                        stage.completion_flag_counts[2]);
                }
                const auto log_pair = [](const char* stages, const auto& shared) {
                    std::clog << std::format(
                        "[Vulkan] Retained cumulative shared {} host timing: "
                        "queue_submissions={}, submit_wait_ms={:.6f}, pipeline_setup_ms={:.6f}, "
                        "command_setup_ms={:.6f}, cleanup_ms={:.6f}, "
                        "dispatch_total_ms_inclusive={:.6f}\n",
                        stages, shared.submissions, shared.submit_wait_ms, shared.pipeline_setup_ms,
                        shared.command_setup_ms, shared.cleanup_ms, shared.dispatch_total_ms);
                };
                log_pair("Endpoint/Dense", progress.endpoint_dense_timing);
                log_pair("DopriPhase/Endpoint", progress.dopri_endpoint_timing);
            }
            next_progress = std::chrono::steady_clock::now() + progress_period;
        }
        // Retain the cancellation polling bound but wake as soon as the
        // worker finishes, particularly for short cached shutter samples.
        if (completed_frame.try_acquire_for(std::chrono::milliseconds(10))) break;
    }
    session.WaitForCompletion();
    if (const auto error = executor.Error()) return std::unexpected(*error);
    // Every worker request waits for dispatcher completion, including errors.
    // Joining the workers makes this error check stable; the local dispatcher
    // is also destroyed and joined before the caller can retain the owner.
    const auto state = session.GetState();
    if (state != SessionState::Complete) {
        clean_cancellation = state == SessionState::Cancelled;
        return Fail(ErrorDomain::kPhysics, "render retained frame",
                    clean_cancellation ? "render cancelled" : session.GetErrorMessage());
    }
    if (should_cancel && should_cancel()) {
        clean_cancellation = true;
        return Fail(ErrorDomain::kPhysics, "publish retained frame", "render cancelled");
    }
    if (!display.PublishFiniteFrameFrom(session.GetDisplayBuffer()))
        return Fail(ErrorDomain::kPhysics, "publish retained frame", "non-finite linear radiance");
    const auto execution = executor.Statistics();
    VulkanRenderStats stats;
    stats.device_name = device.Info().name;
    stats.metric_name = core::MetricInfoFor(config.metric_id).canonical_name;
    stats.precision = rung;
    stats.tile_plan = plan;
    stats.explicit_buffer_allocation_bytes = device.BufferAllocationBytes();
    stats.continuation_capacity = ray_capacity;
    stats.retained_intervals = true;
    stats.failed_samples = session.GetFailedSamples();
    stats.lost_pixels = session.GetLostPixels();
    stats.camera_batches = execution.camera_batches;
    stats.accepted_intervals = execution.accepted_intervals;
    stats.certified_spherical_escapes = execution.certified_spherical_escapes;
    stats.certified_spherical_turns = execution.certified_spherical_turns;
    stats.certified_dark_spherical_captures = execution.certified_dark_spherical_captures;
    stats.certified_spherical_panels = execution.certified_spherical_panels;
    if (execution.certified_spherical_escapes > 0) {
        std::clog << "[Vulkan] Certified spherical escapes: "
                  << execution.certified_spherical_escapes
                  << ", exterior turns: " << execution.certified_spherical_turns
                  << ", quadrature panels: " << execution.certified_spherical_panels << std::endl;
    }
    if (execution.certified_dark_spherical_captures > 0) {
        std::clog << "[Vulkan] Certified dark spherical captures: "
                  << execution.certified_dark_spherical_captures << std::endl;
    }
    stats.retained_preparation = preparation;
    stats.initialization_seconds = preparation.wall_ms / 1000;
    for (const auto& stage : preparation.stages) {
        stats.initialization_dispatches += static_cast<int>(stage.completed_dispatches);
        stats.initialization_submit_wait_ms += stage.timing.submit_wait_ms;
    }
    auto& timing = stats.retained_timing;
    timing.projection_capacity = capacity;
    timing.batches = execution.batches;
    timing.full_batches = execution.full_batches;
    timing.interval_rows = execution.interval_rows;
    timing.camera_rows = execution.camera_rows;
    timing.sample_batches = execution.sample_batches;
    timing.sample_rows = execution.sample_rows;
    timing.batch_row_counts = execution.batch_row_counts;
    timing.first_request_waits = execution.first_request_waits;
    timing.first_request_wait_ms = execution.first_request_wait_ms;
    timing.maximum_first_request_wait_ms = execution.maximum_first_request_wait_ms;
    timing.awaiting_first_request = execution.awaiting_first_request;
    timing.current_first_request_wait_ms = execution.current_first_request_wait_ms;
    timing.coalescing_timeouts = execution.coalescing_timeouts;
    timing.coalescing_underfilled = execution.coalescing_underfilled;
    timing.coalescing_stopped = execution.coalescing_stopped;
    timing.coalescing_traces_ready = execution.coalescing_traces_ready;
    timing.coalescing_wait_ms = execution.coalescing_wait_ms;
    timing.maximum_coalescing_wait_ms = execution.maximum_coalescing_wait_ms;
    timing.execute_ms = execution.execute_ms;
    timing.acceleration_calls = execution.acceleration_calls;
    timing.acceleration_ms = execution.acceleration_ms;
    stats.dispatch_fallbacks = static_cast<int>(execution.safety_fallbacks);
    stats.host_stalls = execution.host_stalls;
    stats.maximum_host_stall_ms = execution.maximum_host_stall_ms;
    LogHostStalls(stats);
    stats.dispatch_subdivisions = static_cast<std::int64_t>(execution.batch_subdivisions);
    stats.tiles_rendered = session.GetTileScheduler().GetCompletedCount();
    stats.work_tile_edge = work_edge;
    stats.maximum_dispatch_rays = static_cast<std::int64_t>(execution.maximum_batch_rows);
    const auto stages = compute->Statistics();
    stats.retained_stages = stages;
    for (std::size_t i = 0; i < stages.size(); ++i) {
        stats.retained_stage_dispatches[i] = static_cast<std::int64_t>(stages[i].submissions);
        stats.band_dispatches += stats.retained_stage_dispatches[i];
        stats.dispatch_seconds += stages[i].submit_wait_ms / 1000;
        stats.maximum_dispatch_ms =
            std::max(stats.maximum_dispatch_ms, stages[i].maximum_submit_wait_ms);
        stats.initialization_seconds += stages[i].pipeline_setup_ms / 1000;
        stats.dispatch_target_overshoots += static_cast<std::int64_t>(stages[i].target_overshoots);
        timing.pipeline_setup_ms += stages[i].pipeline_setup_ms;
        timing.command_setup_ms += stages[i].command_setup_ms;
        timing.submit_wait_ms += stages[i].submit_wait_ms;
        timing.cleanup_ms += stages[i].cleanup_ms;
        timing.dispatch_total_ms += stages[i].dispatch_total_ms;
        timing.write_buffer_ms += stages[i].write_buffer_ms;
        timing.read_buffer_ms += stages[i].read_buffer_ms;
        timing.write_buffer_bytes += stages[i].write_buffer_bytes;
        timing.read_buffer_bytes += stages[i].read_buffer_bytes;
        timing.pipeline_creations += stages[i].pipeline_creations;
    }
    stats.endpoint_dense_timing = compute->EndpointDenseStatistics();
    stats.dopri_endpoint_timing = compute->DopriEndpointStatistics();
    stats.queue_submissions = static_cast<std::uint64_t>(stats.band_dispatches);
    for (const auto* pair : {&stats.endpoint_dense_timing, &stats.dopri_endpoint_timing}) {
        stats.queue_submissions -= pair->submissions;
        stats.dispatch_seconds += pair->submit_wait_ms / 1000;
        stats.maximum_dispatch_ms =
            std::max(stats.maximum_dispatch_ms, pair->maximum_submit_wait_ms);
        stats.initialization_seconds += pair->pipeline_setup_ms / 1000;
        stats.dispatch_target_overshoots += static_cast<std::int64_t>(pair->target_overshoots);
        timing.pipeline_setup_ms += pair->pipeline_setup_ms;
        timing.command_setup_ms += pair->command_setup_ms;
        timing.submit_wait_ms += pair->submit_wait_ms;
        timing.cleanup_ms += pair->cleanup_ms;
        timing.dispatch_total_ms += pair->dispatch_total_ms;
        timing.pipeline_creations += pair->pipeline_creations;
    }
    return stats;
}
#endif

}  // namespace

Expected<OrbitCache::Device> OrbitCache::ResolveVulkanDevice() {
#ifdef SIRIUS_HAS_RETAINED_COMPUTE
    const auto inventory = backend::EnumerateVulkanDevices();
    if (!inventory) return std::unexpected(inventory.error());
    const auto index = backend::ResolveVulkanDeviceIndex(*inventory);
    if (!index) return std::unexpected(index.error());
    if (!UniqueDevice(*inventory, *index))
        return Fail(ErrorDomain::kDevice, "identify Vulkan orbit map",
                    "device and driver UUIDs must be present and unambiguous");
    const auto& selected = (*inventory)[*index];
    const auto rung = SelectPrecisionRung(selected.supports_fp64);
    if (!rung) return std::unexpected(rung.error());
    const auto opened = OpenSelectedDevice(selected, *index);
    if (!opened) return std::unexpected(opened.error());
    const auto& info = (*opened)->Info();
    if (auto issue = backend::RetainedArithmeticIssue(info, *rung == PrecisionRung::Fp64))
        return Fail(ErrorDomain::kDevice, "identify Vulkan orbit map", std::string(*issue));
    return Device{info, *index, RungName(*rung), CertifiedEscape(info, *rung), true};
#else
    return Fail(ErrorDomain::kDevice, "identify Vulkan orbit map",
                "retained transport is unavailable");
#endif
}

Expected<PrecisionRung> ResolveVulkanPrecisionRequest() {
    const char* precision = std::getenv("SIRIUS_PRECISION");
    if (precision == nullptr || *precision == '\0') return PrecisionRung::Fp32;
    const std::string requested(precision);
    if (requested == "fp32") return PrecisionRung::Fp32;
    if (requested == "fp32-comp") return PrecisionRung::Fp32Comp;
    if (requested == "fp64") return PrecisionRung::Fp64;
    return Fail(ErrorDomain::kConfiguration, "select precision rung",
                "unknown SIRIUS_PRECISION '" + requested + "' (accepted: fp32, fp32-comp, fp64)");
}

VulkanDispatchLimits ResolveVulkanDispatchLimits(PrecisionRung precision, bool ray_bundles,
                                                 bool point_starfield) {
    if (precision == PrecisionRung::Fp64 ||
        (precision == PrecisionRung::Fp32Comp && (ray_bundles || point_starfield))) {
        return VulkanDispatchLimits{
            .tile_edge_cap = kWatchdogSafeMaxTileEdge,
            .max_band_width = kWatchdogSafeMaxBandWidth,
            .max_band_rows = kConservativeMaxBandRows,
            .max_pixels = kConservativeMaxPixels,
        };
    }
    if (ray_bundles || point_starfield) {
        return VulkanDispatchLimits{
            .tile_edge_cap = kWatchdogSafeMaxTileEdge,
            .max_band_width = kWatchdogSafeMaxBandWidth,
            .max_band_rows = kWatchdogSafeMaxBandRows,
            .max_pixels = kWatchdogSafeMaxPixels,
            .default_target_ms = kHeavyFp32DispatchTargetMs,
        };
    }
    return {};
}

Expected<void> ValidateVulkanRenderConfig(const SessionConfig& config) {
    if (const auto issue = SessionConfigIssue(config); issue.has_value()) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration", *issue);
    }
    // Direct dispatch returns shaded pixels and cannot populate a host sky map.
    if ((config.orbit_cache || config.stream_orbit) &&
        config.metric_id == core::MetricId::MorrisThorne)
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "Morris-Thorne orbit maps require the CPU tracer");
    const SessionConfig defaults;
    if (config.tile_size != defaults.tile_size || config.thread_count != defaults.thread_count ||
        config.enable_parallel_rendering != defaults.enable_parallel_rendering) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "CPU tile and thread controls are not represented by the device-governed "
                    "Vulkan backend");
    }
    if (!config.enable_disk && (config.enable_volumetric_disk || config.enable_turbulence)) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "volumetric disk and turbulence require the disk");
    }
    if (config.enable_polarisation) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "rendered polarisation is not represented by the live Vulkan kernel");
    }
    if (!core::color_modes::IsLinearLight(config.color_mode)) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "the requested diagnostic colour mode is not represented by the Vulkan "
                    "render kernel");
    }
    if (config.enable_disk &&
        core::DiskSupportFor(config.metric_id) != core::DiskSupport::PageThorne) {
        return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                    "the selected metric has no represented accretion-disk emission model");
    }
    switch (config.temperature_model) {
        case DiskTemperatureModel::NovikovThorne:
        case DiskTemperatureModel::ShakuraSunyaev:
            break;
        default:
            return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                        "invalid disk temperature model");
    }
    switch (config.lens_type) {
        case core::LensType::Pinhole:
        case core::LensType::ThinLens:
        case core::LensType::Equirectangular:
        case core::LensType::Fisheye:
            break;
        default:
            return Fail(ErrorDomain::kConfiguration, "validate Vulkan render configuration",
                        "invalid lens model");
    }
    if ((config.enable_volumetric_disk || config.enable_turbulence) &&
        config.volumetric_samples > kMaxVulkanVolumeSamples) {
        return Fail(ErrorDomain::kDevice, "validate Vulkan render configuration",
                    "Vulkan volumetric transfer supports at most " +
                        std::to_string(kMaxVulkanVolumeSamples) +
                        " midpoint samples per geodesic segment; reduce volumetric.samples or "
                        "use --cpu");
    }
    return {};
}

Expected<VulkanRenderStats> RenderVulkanToDisplay(
    const SessionConfig& config, DisplayBuffer& display,
    const std::function<void(int, int)>& on_tile, const std::function<bool()>& should_cancel,
    const CompletedTileCallback& on_completed_tile,
    [[maybe_unused]] std::shared_ptr<StarfieldTexture> texture) {
    return detail::RenderVulkanRows(config, display, 0, config.height, on_tile, should_cancel,
                                    on_completed_tile, std::move(texture));
}

Expected<VulkanRenderStats> detail::RenderVulkanRows(
    const SessionConfig& config, DisplayBuffer& display, int first_row, int row_count,
    const std::function<void(int, int)>& on_tile, const std::function<bool()>& should_cancel,
    const CompletedTileCallback& on_completed_tile,
    [[maybe_unused]] std::shared_ptr<StarfieldTexture> texture, std::span<double> exposure_sum) {
    if (first_row < 0 || row_count < 1 || row_count > config.height ||
        first_row > config.height - row_count || display.GetHeight() < row_count ||
        display.GetWidth() < config.width ||
        (row_count != config.height &&
         (config.orbit_cache || (config.frame_timing && exposure_sum.empty()) ||
          on_completed_tile)) ||
        (!exposure_sum.empty() && (!config.stream_orbit || on_completed_tile ||
                                   exposure_sum.size() != 3ull * config.width * row_count)))
        return Fail(ErrorDomain::kConfiguration, "render Vulkan frame",
                    "invalid exposure row range");
    const auto start = std::chrono::steady_clock::now();

    if (auto compatible = ValidateVulkanRenderConfig(config); !compatible) {
        return std::unexpected(compatible.error());
    }

    auto scene = MapMetric(config);
    if (!scene) {
        return std::unexpected(scene.error());
    }
    scene->disk_enabled = scene->disk_enabled && config.enable_disk;

    // Resolve the same explicit device identity used by readiness, direct
    // backend tests, and physical attestations.
    auto devices = backend::EnumerateVulkanDevices();
    if (!devices) {
        return std::unexpected(devices.error());
    }
    if (devices->empty()) {
        return Fail(ErrorDomain::kDevice, "open Vulkan render device",
                    "no Vulkan device present (no ICD/loader)");
    }
    auto device_index = backend::ResolveVulkanDeviceIndex(*devices);
    if (!device_index) {
        return std::unexpected(device_index.error());
    }
    if (scene->metric_id == kDispatchKerrSchild) {
#ifdef SIRIUS_HAS_RETAINED_COMPUTE
        auto rung = SelectPrecisionRung((*devices)[*device_index].supports_fp64);
        if (!rung) return std::unexpected(rung.error());
        auto owner =
            AcquireRetainedOwner(config, *devices, *device_index, *rung, bool(on_completed_tile));
        if (!owner) return std::unexpected(owner.error());
        bool clean_cancellation = false;
        auto result =
            RenderRetained(config, display, **owner, first_row, row_count, on_tile, should_cancel,
                           on_completed_tile, clean_cancellation, std::move(texture), exposure_sum);
        // RenderRetained has destroyed and joined its fresh session/executor.
        // Failed or unconfirmed work still retires the complete owner.
        if (result) result->device_index = *device_index;
        if (result || (clean_cancellation && on_completed_tile)) RetainIdleOwner(std::move(*owner));
        if (result) {
            result->seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }
        return result;
#else
        return Fail(ErrorDomain::kKernel, "load retained renderer",
                    "bounded retained kernels were not compiled");
#endif
    }
    const auto& info = (*devices)[*device_index];
    auto owner = texture ? DirectRenderOwner::Take(*texture) : nullptr;
    const bool cacheable = texture && UniqueDevice(*devices, *device_index);
    auto rung = SelectPrecisionRung(info.supports_fp64);
    if (!rung) return std::unexpected(rung.error());

    auto spirv = LoadSpirv(*rung);
    if (spirv.empty()) {
        return Fail(
            ErrorDomain::kKernel, "load trace kernel",
#if SIRIUS_RELEASE_RESOURCE_LOCKED
            std::string(RungKernelName(*rung)) + " not found in the packaged Sirius volume");
#else
            std::string(RungKernelName(*rung)) +
                " not found below the Sirius runtime resource root "
                "(set SIRIUS_RESOURCE_DIR to an installed share/sirius directory)");
#endif
    }
    // Exactly one escaped-ray scene source is active. A texture sky stays on the
    // host. Point mode owns its generated catalogue and must not load a texture.
    if (!texture) texture = std::make_shared<StarfieldTexture>();
    std::optional<DirectSky> direct_sky;
    std::vector<CameraSample> film_samples;
    if (!config.point_starfield) {
        auto image = DirectRenderOwner::Sky(*texture, config);
        if (!image) return std::unexpected(image.error());
        direct_sky.emplace(config, std::move(*image));
    } else {
        ForEachCameraSample(config.samples_per_pixel,
                            [&](const CameraSample& sample) { film_samples.push_back(sample); });
    }
    const std::span<const CameraSample> dispatched_samples =
        direct_sky ? direct_sky->Rays() : std::span<const CameraSample>(film_samples);
    const std::uint64_t params_overhead = kParamCount * sizeof(float);
    std::optional<core::PointStarfieldConfig> catalogue_key;
    std::shared_ptr<const core::StarfieldSpatialIndex> point_index;
    if (config.point_starfield) {
        catalogue_key = config.point_starfield_config;
        point_index = texture->Catalogue(*catalogue_key);
        if (!point_index)
            return Fail(ErrorDomain::kPhysics, "load Vulkan catalogue",
                        "unrepresented point-starfield parameters");
    }
    const std::uint64_t point_bytes =
        (point_index ? point_index->Size() : 0) * sizeof(core::StarEntry) +
        (point_index ? point_index->MemoryBytes() : 0);
    const auto resolved_budget = ResolveBudgetBytes(info.render_memory_bytes);
    if (!resolved_budget) {
        return std::unexpected(resolved_budget.error());
    }
    const std::uint64_t budget = *resolved_budget;
    if (budget == 0) {
        return Fail(ErrorDomain::kDevice, "resolve memory budget",
                    "device reports no host-visible coherent render memory and no "
                    "SIRIUS_MEMORY_BUDGET_MB override");
    }

    auto dispatch_limits =
        ResolveVulkanDispatchLimits(*rung, config.ray_bundles, config.point_starfield);
    if (direct_sky)
        dispatch_limits.max_pixels = std::min(
            dispatch_limits.max_pixels,
            std::max<std::int64_t>(
                1, DirectSky::kMaximumRays / static_cast<std::int64_t>(dispatched_samples.size())));
    const std::uint64_t record_stride = *rung == PrecisionRung::Fp64
                                            ? sizeof(DoubleTraceContinuation)
                                            : sizeof(FloatTraceContinuation);
    // Include every allocated dummy binding as well as the selected source.
    const std::uint64_t fixed_bytes =
        params_overhead + sizeof(std::uint32_t) +
        (point_index ? point_bytes : sizeof(float) * 8 + sizeof(std::uint32_t) * 3);
    const auto usable_bytes =
        static_cast<std::uint64_t>(static_cast<double>(budget) * kResidencyFraction);
    constexpr std::uint64_t minimum_radiance =
        kMinTileEdge * kMinTileEdge * kTileWorkingSetBytesPerPixel;
    if (usable_bytes <= fixed_bytes ||
        usable_bytes - fixed_bytes < minimum_radiance + record_stride) {
        return Fail(ErrorDomain::kDevice, "allocate trace continuation",
                    "budget cannot seat source buffers, minimum radiance tile and one ray state");
    }
    const auto state_capacity = std::min(
        {static_cast<std::uint64_t>(dispatch_limits.max_pixels),
         static_cast<std::uint64_t>(config.width) * config.height,
         static_cast<std::uint64_t>(dispatch_limits.tile_edge_cap) * dispatch_limits.tile_edge_cap,
         (usable_bytes - fixed_bytes - minimum_radiance) / record_stride});
    dispatch_limits.max_pixels = static_cast<std::int64_t>(state_capacity);
    dispatch_limits.max_band_width =
        std::min(dispatch_limits.max_band_width, static_cast<int>(state_capacity));
    dispatch_limits.max_band_rows =
        std::min(dispatch_limits.max_band_rows, static_cast<int>(state_capacity));
    const std::uint64_t continuation_bytes = state_capacity * record_stride;
    auto plan = DeriveTilePlan(budget, config.width, config.height,
                               fixed_bytes + continuation_bytes, dispatch_limits.tile_edge_cap);
    if (!plan) {
        return std::unexpected(plan.error());
    }

    std::clog << "[Vulkan] device[" << *device_index << "]: " << info.name << " ("
              << backend::ToString(info.kind) << ")\n";
    std::clog << "[Vulkan] budget: " << (budget / (1024 * 1024))
              << " MiB, tile: " << plan->tile_edge << "x" << plan->tile_edge << " (working set "
              << (plan->tile_working_set_bytes / 1024) << " KiB)\n";
    std::clog << "[Vulkan] precision: " << RungName(*rung) << " rung\n";
    if (config.point_starfield) {
        std::clog << "[Vulkan] point-source star field: " << point_index->Size() << " stars, "
                  << (point_index->MemoryBytes() / 1024) << " KiB index\n";
    }

    // Adapt submission area within hard workload caps. Completed submit/wait
    // observations guide later work; individual trajectories cannot be preempted.
    auto target_ms = ResolveDispatchTargetMs(dispatch_limits.default_target_ms);
    if (!target_ms) {
        return std::unexpected(target_ms.error());
    }
    if (*target_ms > 0.0) {
        std::clog << "[Vulkan] dispatch governor: " << *target_ms << " ms/band target\n";
        if (dispatch_limits.tile_edge_cap == kWatchdogSafeMaxTileEdge) {
            std::clog << "[Vulkan] watchdog-safe dispatch footprint: at most "
                      << dispatch_limits.max_band_width << " pixels x "
                      << dispatch_limits.max_band_rows << " rows, " << dispatch_limits.max_pixels
                      << " active pixels maximum\n";
        }
    } else {
        std::clog << "[Vulkan] dispatch adaptation disabled: hard workload caps remain active\n";
    }

    const int edge = plan->tile_edge;
    const std::uint64_t radiance_capacity =
        static_cast<std::uint64_t>(edge) * edge * 4 * sizeof(float);

    // The kernel declares a texture binding that no route samples.
    const std::array<unsigned char, 4> dummy_star{};
    const std::array<float, 8> dummy_point_star{};
    const std::array<std::uint32_t, 2> dummy_offsets{};
    const std::array<std::uint32_t, 1> dummy_indices{};
    const std::span<const core::StarEntry> point_star_span =
        point_index ? point_index->Stars() : std::span<const core::StarEntry>();
    const std::span<const std::uint32_t> point_offset_span =
        point_index ? point_index->Offsets() : std::span<const std::uint32_t>(dummy_offsets);
    const std::span<const std::uint32_t> point_index_span =
        point_index ? point_index->Indices() : std::span<const std::uint32_t>(dummy_indices);
    const std::array<std::uint64_t, 7> sizes{
        radiance_capacity,
        kParamCount * sizeof(float),
        sizeof(dummy_star),
        point_star_span.empty() ? sizeof(dummy_point_star) : point_star_span.size_bytes(),
        point_offset_span.size_bytes(),
        point_index_span.size_bytes(),
        continuation_bytes};
    if (owner && (!cacheable || owner->inventory != info || owner->index != *device_index ||
                  owner->precision != *rung || owner->spirv != spirv || owner->sizes != sizes))
        owner.reset();
    const bool reused = bool(owner);
    if (!owner) {
        auto opened = OpenSelectedDevice(info, *device_index);
        if (!opened) return std::unexpected(opened.error());
        owner = std::make_shared<DirectRenderOwner>();
        owner->device = std::move(*opened);
        owner->inventory = info;
        owner->index = *device_index;
        owner->precision = *rung;
        owner->sizes = sizes;
        auto loaded = owner->device->LoadKernel(spirv);
        if (!loaded) return std::unexpected(loaded.error());
        owner->kernel = *loaded;
        owner->spirv = std::move(spirv);
    }
    auto& device = *owner->device;
    if (auto limit = device.SetBufferAllocationLimit(plan->usable_bytes); !limit)
        return std::unexpected(limit.error());
    auto& bindings = owner->bindings;
    if (!reused) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            auto buffer = device.CreateBuffer(sizes[i], backend::BufferUsage::kStorage);
            if (!buffer) return std::unexpected(buffer.error());
            bindings[i] = *buffer;
        }
    }
    // Init overwrites the active continuation
    // records and the first spatial sample replaces prior radiance.
    const auto& [radiance_buf, params_buf, star_buf, point_star_buf, point_offset_buf,
                 point_index_buf, continuation_buf] = bindings;
    const bool upload_source = !reused || owner->uploaded_catalogue != catalogue_key;
    if (upload_source) {
        if (auto w = device.WriteBuffer(star_buf, std::as_bytes(std::span(dummy_star))); !w) {
            return std::unexpected(w.error());
        }
        const auto raw_point_stars = point_star_span.empty()
                                         ? std::as_bytes(std::span<const float>(dummy_point_star))
                                         : std::as_bytes(point_star_span);
        if (auto w = device.WriteBuffer(point_star_buf, raw_point_stars); !w) {
            return std::unexpected(w.error());
        }
        if (auto w = device.WriteBuffer(point_offset_buf, std::as_bytes(point_offset_span)); !w) {
            return std::unexpected(w.error());
        }
        if (auto w = device.WriteBuffer(point_index_buf, std::as_bytes(point_index_span)); !w) {
            return std::unexpected(w.error());
        }

        owner->uploaded_catalogue = catalogue_key;
    }

    std::clog << "[Vulkan] explicit buffer allocations: " << device.BufferAllocationBytes()
              << " bytes, limit " << plan->usable_bytes << " bytes, continuation capacity "
              << state_capacity << " rays\n";
    std::vector<std::byte> previous_states(static_cast<std::size_t>(continuation_bytes));
    std::vector<std::byte> current_states(static_cast<std::size_t>(continuation_bytes));
    // Direct dispatch uses the same continuous film and mask as retained
    // and CPU launches. Reuse the initial continuation source field so no
    // extra binding or full-frame direction buffer is needed.
    std::unique_ptr<core::ICamera> host_camera;
    if (HostProjectedLens(config.lens_type)) {
        core::CameraConfig camera;
        camera.width = config.width;
        camera.height = config.height;
        camera.fov = config.camera_fov;
        host_camera = core::CreateCamera(config.lens_type, camera);
    }
    const core::FilmRoll film_roll(config.camera_roll_degrees);
    const auto film_offset = *rung == PrecisionRung::Fp64
                                 ? offsetof(DoubleTraceContinuation, source)
                                 : offsetof(FloatTraceContinuation, source);
    const auto prepare_film = [&](const DispatchRegion& region, const CameraSample& sample,
                                  bool probe) -> Expected<void> {
        for (int y = 0; y < region.height; ++y) {
            for (int x = 0; x < region.width; ++x) {
                const auto projection = host_camera->ProjectFilmForObserver(
                    static_cast<double>(region.x + x) + sample.image_u,
                    static_cast<double>(region.y + y) + sample.image_v, sample.pupil_u,
                    sample.pupil_v, film_roll);
                if (!projection && !probe)
                    return Fail(ErrorDomain::kPhysics, "project Vulkan film",
                                "invalid film sample");
                // CPU spherical components are outward, south, east. A probe
                // beyond the film is masked like any other dark sample.
                std::array<float, 4> packet{};
                if (projection && projection->ray.active) {
                    const auto& n = projection->ray.direction;
                    packet = {static_cast<float>(-n(1)), static_cast<float>(-n(2)),
                              static_cast<float>(n(3)), 1.0f};
                }
                const auto offset = static_cast<std::size_t>(y * region.width + x) * record_stride;
                std::memcpy(previous_states.data() + offset + film_offset, packet.data(),
                            sizeof(packet));
            }
        }
        return device.WriteBuffer(
            continuation_buf,
            std::span<const std::byte>(previous_states.data(),
                                       static_cast<std::size_t>(region.Pixels()) * record_stride));
    };
    std::uint32_t epoch = 0;
    TraceAction next_action = TraceAction::Initialise;
    std::vector<float> params(kParamCount, 0.0f);
    FillSceneParams(params, config, *scene);

    const int tiles_x = (config.width + edge - 1) / edge;
    const int tiles_y = (row_count + edge - 1) / edge;
    const int tiles_total = tiles_x * tiles_y;
    std::vector<float> tile_pixels(static_cast<std::size_t>(edge) * edge * 4, 0.0f);
    // Transactional host staging: cancellation or a late device error must not
    // leave a partial frame in the caller's display buffer.
    std::vector<float> frame_pixels(static_cast<std::size_t>(config.width) * row_count * 4, 0.0f);

    int tiles_done = 0;
    bool preview_failure_reported = false;
    std::int64_t band_dispatches = 0;
    std::array<std::int64_t, 3> continuation_dispatches{};
    std::array<double, 3> maximum_continuation_ms{};
    double dispatch_seconds = 0.0;
    double maximum_dispatch_ms = 0.0;
    std::int64_t maximum_dispatch_rays = 0;
    std::int64_t dispatch_target_overshoots = 0;
    std::uint64_t host_stalls = 0;
    double maximum_host_stall_ms = 0.0;
    int dispatch_fallbacks = 0;
    int initialization_dispatches = 0;
    double initialization_seconds = 0.0;
    double initialization_submit_wait_ms = 0.0;
    if (!reused && info.kind == backend::DeviceKind::kSoftware) {
        if (should_cancel && should_cancel()) {
            return Fail(ErrorDomain::kInternal, "render Vulkan frame", "cancelled");
        }
        // Software drivers can defer compilation until the first submission.
        // One real workgroup with zero active dimensions takes trace's bounds
        // return before camera, trajectory or radiance work. Use the actual
        // kernel and bindings; a zero group count need not initialise a driver.
        // This is not a ray band and must not train or bypass its governor.
        params[33] = 0.0f;
        params[34] = 0.0f;
        if (auto w = device.WriteBuffer(params_buf, std::as_bytes(std::span<const float>(params)));
            !w) {
            return std::unexpected(w.error());
        }
        std::clog << "[Vulkan] initialising software trace kernel with zero active rays"
                  << std::endl;
        const auto initialization_start = std::chrono::steady_clock::now();
        backend::DispatchTiming timing;
        if (auto d = device.Dispatch(owner->kernel, bindings, 1, 1, 1, &timing); !d) {
            return std::unexpected(d.error());
        }
        if (!std::isfinite(timing.submit_wait_ms) || timing.submit_wait_ms < 0.0) {
            return Fail(ErrorDomain::kDevice, "initialise software trace kernel",
                        "invalid submit/wait timing");
        }
        initialization_dispatches = 1;
        initialization_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - initialization_start)
                .count();
        initialization_submit_wait_ms = timing.submit_wait_ms;
        std::clog << "[Vulkan] software trace initialization: " << initialization_seconds
                  << "s wall, " << initialization_submit_wait_ms
                  << "ms submit/wait, 1 dispatch, 0 active rays" << std::endl;
    }
    for (int tj = 0; tj < tiles_y; ++tj) {
        for (int ti = 0; ti < tiles_x; ++ti) {
            if (should_cancel && should_cancel()) {
                return Fail(ErrorDomain::kInternal, "render Vulkan frame", "cancelled");
            }
            const int ox = ti * edge;
            const int oy = tj * edge;
            const int tw = std::min(edge, config.width - ox);
            const int th = std::min(edge, row_count - oy);
            // Keep the residency tile independent from submission shape. Strict
            // profiles limit active rays independently of adaptive feedback.
            for (int bx = 0; bx < tw; bx += dispatch_limits.max_band_width) {
                const int bw = std::min(dispatch_limits.max_band_width, tw - bx);
                BandController bands(
                    bw, *target_ms, std::min(th, dispatch_limits.max_band_rows),
                    std::min(static_cast<std::int64_t>(edge) * edge, dispatch_limits.max_pixels));

                // The kernel addresses pixels absolutely (tile origin + thread id),
                // so submitting the tile as row bands changes submission
                // granularity and no pixel value.
                for (int by = 0; by < th;) {
                    if (should_cancel && should_cancel()) {
                        return Fail(ErrorDomain::kInternal, "render Vulkan frame", "cancelled");
                    }
                    const int bh = bands.NextRows(th - by, bw);
                    const bool was_fallback = bands.SafetyFallback();
                    auto dispatched = ExecuteDispatchRegions(
                        {ox + bx, first_row + oy + by, bw, bh}, dispatched_samples, bands,
                        kRenderTraceMaximumAttempts + 2,
                        [&](const DispatchRegion& region, const CameraSample& sample, int ray_index,
                            std::uint32_t ordinal) -> Expected<DispatchContinuationResult> {
                            // Footprint probes precede the samples that form the mean.
                            const int probes =
                                direct_sky ? static_cast<int>(direct_sky->Probes()) : 0;
                            const int sample_index = std::max(0, ray_index - probes);
                            if (ordinal == 0) {
                                if (epoch == std::numeric_limits<std::uint32_t>::max()) {
                                    return Fail(ErrorDomain::kKernel, "initialize trace batch",
                                                "continuation epoch exhausted");
                                }
                                ++epoch;
                                if (host_camera) {
                                    if (auto prepared =
                                            prepare_film(region, sample, ray_index < probes);
                                        !prepared)
                                        return std::unexpected(prepared.error());
                                }
                                next_action = TraceAction::Initialise;
                            }
                            const TraceAction action = next_action;
                            params[kTraceActionParameter] = static_cast<float>(action);
                            params[kTraceEpochParameter] = std::bit_cast<float>(epoch);
                            params[31] = static_cast<float>(region.x);
                            params[32] = static_cast<float>(region.y);
                            params[33] = static_cast<float>(region.width);
                            params[34] = static_cast<float>(region.height);
                            params[44] = sample.image_u;
                            params[45] = sample.image_v;
                            params[46] = static_cast<float>(sample_index);
                            params[66] = sample.pupil_u;
                            params[67] = sample.pupil_v;
                            if (auto w = device.WriteBuffer(
                                    params_buf, std::as_bytes(std::span<const float>(params)));
                                !w) {
                                return std::unexpected(w.error());
                            }
                            const auto gx = static_cast<std::uint32_t>((region.width + 7) / 8);
                            const auto gy = static_cast<std::uint32_t>((region.height + 7) / 8);
                            backend::DispatchTiming timing;
                            if (auto d =
                                    device.Dispatch(owner->kernel, bindings, gx, gy, 1, &timing);
                                !d) {
                                return std::unexpected(d.error());
                            }
                            dispatch_seconds += timing.submit_wait_ms / 1000.0;
                            maximum_dispatch_ms =
                                std::max(maximum_dispatch_ms, timing.submit_wait_ms);
                            maximum_dispatch_rays =
                                std::max(maximum_dispatch_rays, region.Pixels());
                            if (*target_ms > 0.0 && timing.submit_wait_ms > *target_ms) {
                                ++dispatch_target_overshoots;
                            }
                            // Band sizes follow host time, as measured, except
                            // for a wait the device spent idle.
                            double governed_ms = timing.submit_wait_ms;
                            if (governed_ms > kDispatchStopMs) {
                                governed_ms = backend::GovernedSubmissionMs(timing);
                                if (governed_ms <= kDispatchStopMs) {
                                    ++host_stalls;
                                    maximum_host_stall_ms =
                                        std::max(maximum_host_stall_ms, timing.submit_wait_ms);
                                }
                            }
                            ++band_dispatches;
                            const auto action_index = static_cast<std::size_t>(action);
                            ++continuation_dispatches[action_index];
                            maximum_continuation_ms[action_index] = std::max(
                                maximum_continuation_ms[action_index], timing.submit_wait_ms);
                            const auto state_bytes =
                                static_cast<std::size_t>(region.Pixels()) * record_stride;
                            if (auto read = device.ReadBuffer(
                                    continuation_buf,
                                    std::span<std::byte>(current_states.data(), state_bytes));
                                !read) {
                                // The outer governor sees only successful callback results.
                                // Account for this completed submission before its readback
                                // error aborts the transaction; no later work is submitted.
                                bands.Record(region.Pixels(), governed_ms);
                                return std::unexpected(read.error());
                            }
                            bool all_terminal = true;
                            for (int row = 0; row < region.height; ++row) {
                                for (int column = 0; column < region.width; ++column) {
                                    const auto offset =
                                        static_cast<std::size_t>(row * region.width + column) *
                                        record_stride;
                                    const std::array<std::uint32_t, 4> identity{
                                        static_cast<std::uint32_t>(region.x + column),
                                        static_cast<std::uint32_t>(region.y + row),
                                        static_cast<std::uint32_t>(sample_index), epoch};
                                    const auto validate = [&]<typename Real>() -> Expected<bool> {
                                        TraceContinuationRecord<Real> current{}, previous{};
                                        std::memcpy(&current, current_states.data() + offset,
                                                    sizeof(current));
                                        if (action != TraceAction::Initialise) {
                                            std::memcpy(&previous, previous_states.data() + offset,
                                                        sizeof(previous));
                                        }
                                        float active = 1.0f;
                                        if (host_camera && action == TraceAction::Initialise)
                                            std::memcpy(&active,
                                                        previous_states.data() + offset +
                                                            film_offset + 3 * sizeof(float),
                                                        sizeof(float));
                                        auto accepted = ValidateTraceContinuation(
                                            current,
                                            action == TraceAction::Initialise ? nullptr : &previous,
                                            action, identity, kRenderTraceMaximumAttempts,
                                            active == 0.0f);
                                        if (accepted && direct_sky &&
                                            action == TraceAction::Finalize)
                                            direct_sky->Store(
                                                static_cast<std::int64_t>(row) * region.width +
                                                    column,
                                                static_cast<std::size_t>(ray_index), current);
                                        return accepted;
                                    };
                                    const auto valid = *rung == PrecisionRung::Fp64
                                                           ? validate.template operator()<double>()
                                                           : validate.template operator()<float>();
                                    if (!valid) {
                                        bands.Record(region.Pixels(), governed_ms);
                                        return std::unexpected(valid.error());
                                    }
                                    all_terminal = all_terminal && *valid;
                                }
                            }
                            previous_states.swap(current_states);
                            const bool complete = action == TraceAction::Finalize;
                            next_action =
                                all_terminal ? TraceAction::Finalize : TraceAction::Advance;
                            return DispatchContinuationResult{governed_ms, complete};
                        },
                        [&](const DispatchRegion& region) -> Expected<void> {
                            const std::size_t region_floats =
                                static_cast<std::size_t>(region.Pixels()) * 4;
                            if (auto rd = device.ReadBuffer(
                                    radiance_buf, std::as_writable_bytes(std::span<float>(
                                                      tile_pixels.data(), region_floats)));
                                !rd) {
                                return std::unexpected(rd.error());
                            }
                            if (direct_sky)
                                if (auto shaded = direct_sky->Shade(
                                        region, std::span(tile_pixels).first(region_floats));
                                    !shaded)
                                    return shaded;
                            for (int row = 0; row < region.height; ++row) {
                                const auto source =
                                    tile_pixels.begin() +
                                    static_cast<std::ptrdiff_t>(row * region.width * 4);
                                const auto destination =
                                    frame_pixels.begin() +
                                    static_cast<std::ptrdiff_t>(
                                        ((region.y - first_row + row) * config.width + region.x) *
                                        4);
                                std::copy_n(source, static_cast<std::size_t>(region.width) * 4,
                                            destination);
                            }
                            return {};
                        },
                        should_cancel);
                    if (!dispatched) return std::unexpected(dispatched.error());
                    if (!was_fallback && bands.SafetyFallback()) ++dispatch_fallbacks;
                    by += bh;
                }
            }

            if (on_completed_tile && (!should_cancel || !should_cancel())) {
                try {
                    std::vector<float> completed(static_cast<std::size_t>(tw) * th * 4);
                    for (int row = 0; row < th; ++row) {
                        const auto source =
                            frame_pixels.begin() +
                            (static_cast<std::size_t>(oy + row) * config.width + ox) * 4;
                        std::copy_n(source, static_cast<std::size_t>(tw) * 4,
                                    completed.begin() + static_cast<std::size_t>(row) * tw * 4);
                    }
                    if (std::all_of(completed.begin(), completed.end(),
                                    [](float value) { return std::isfinite(value); }))
                        on_completed_tile(ox, oy, tw, th, completed);
                } catch (...) {
                    if (!preview_failure_reported) {
                        preview_failure_reported = true;
                        ReportTilePreviewFailure(TilePreviewFailure::VulkanTile);
                    }
                }
            }
            ++tiles_done;
            if (on_tile) {
                on_tile(tiles_done, tiles_total);
            }
        }
    }

    if (should_cancel && should_cancel()) {
        return Fail(ErrorDomain::kInternal, "render Vulkan frame", "cancelled");
    }
    if (const auto bad = std::find_if_not(frame_pixels.begin(), frame_pixels.end(),
                                          [](float value) { return std::isfinite(value); });
        bad != frame_pixels.end()) {
        return Fail(ErrorDomain::kKernel, "validate Vulkan radiance",
                    std::format("non-finite sample at channel {}",
                                std::distance(frame_pixels.begin(), bad)));
    }
    display.UpdateTile(0, 0, config.width, row_count, frame_pixels.data());

    VulkanRenderStats stats;
    stats.device_name = info.name;
    stats.device_index = *device_index;
    stats.metric_name = scene->metric_name;
    stats.tile_plan = *plan;
    stats.explicit_buffer_allocation_bytes = device.BufferAllocationBytes();
    stats.continuation_capacity = state_capacity;
    stats.precision = *rung;
    stats.point_catalogue_uploaded = upload_source && config.point_starfield;
    stats.tiles_rendered = tiles_total;
    stats.work_tile_edge = plan->tile_edge;
    stats.band_dispatches = band_dispatches;
    stats.continuation_dispatches = continuation_dispatches;
    stats.maximum_continuation_ms = maximum_continuation_ms;
    stats.dispatch_seconds = dispatch_seconds;
    stats.maximum_dispatch_ms = maximum_dispatch_ms;
    stats.maximum_dispatch_rays = maximum_dispatch_rays;
    stats.dispatch_target_overshoots = dispatch_target_overshoots;
    stats.dispatch_fallbacks = dispatch_fallbacks;
    stats.host_stalls = host_stalls;
    stats.maximum_host_stall_ms = maximum_host_stall_ms;
    LogHostStalls(stats);
    stats.initialization_dispatches = initialization_dispatches;
    stats.initialization_seconds = initialization_seconds;
    stats.initialization_submit_wait_ms = initialization_submit_wait_ms;
    stats.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (cacheable) DirectRenderOwner::Return(*texture, std::move(owner));
    return stats;
}

}  // namespace sirius::render
