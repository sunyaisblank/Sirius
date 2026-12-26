#pragma once

// Vulkan render path: dispatches retained stages or the legacy trace shader
// through backend::ComputeDevice within independent work/residency bounds and writes linear
// radiance into the session's display buffer. Tonemapping and grading stay
// host-side (the display pipeline owns them); this path returns linear radiance
// per pixel exactly as the CPU tracer does, so the two backends feed the same
// output writers.
//
// The renderer opens the selected device and applies the memory governor and
// precision ladder. Retained transport shares the host source owner; legacy
// shaders upload their source resources. It declines (a base::Error) for any
// metric or scene semantics outside the Vulkan render path and when a requested
// precision rung is unsupported, never substituting a different render.

#include "sirius/backend/retained_compute.h"
#include "sirius/base/error.h"
#include "sirius/render/dispatch_governor.h"
#include "sirius/render/memory_governor.h"
#include "sirius/render/session/display_buffer.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace sirius::render {

struct SessionConfig;
class DisplayBuffer;
class StarfieldTexture;

// The precision-ladder rung the render ran on (recorded in metadata/logs).
enum class PrecisionRung {
    Fp32,      // Retained binary32 Kerr-family transport; scalar legacy metrics.
    Fp32Comp,  // Same retained Kerr-family path; compensated legacy metrics.
    Fp64,      // Retained Kerr-family transport with exact two-word products;
               // binary64 legacy metrics. Requires shaderFloat64.
};

// Parse SIRIUS_PRECISION without substituting a different requested mode.
// Automatic admission and the render boundary share this configuration authority.
[[nodiscard]] base::Expected<PrecisionRung> ResolveVulkanPrecisionRequest();

// Independent residency and submission caps. Expensive workloads admit at most
// 256 active fp32 beam/catalogue trajectories in 64x4 bands; fp64 and heavy
// compensated fp32 retain 64x1 pending wider physical evidence. Ordinary fp32
// and compensated fp32 use 512x16 independently of their residency tile.
// These are hard work bounds,
// not duration guarantees; feedback cannot preempt an individual trajectory.
struct VulkanDispatchLimits {
    int tile_edge_cap = kMaxTileEdge;
    int max_band_width = kOrdinaryMaxBandWidth;
    int max_band_rows = kOrdinaryMaxBandRows;
    std::int64_t max_pixels = kOrdinaryMaxPixels;
    double default_target_ms = kDefaultDispatchTargetMs;
};

[[nodiscard]] VulkanDispatchLimits ResolveVulkanDispatchLimits(PrecisionRung precision,
                                                               bool ray_bundles,
                                                               bool point_starfield);

// What the Vulkan render produced, for logging and the parity/governor tests.
struct VulkanRenderStats {
    std::string device_name;
    std::size_t device_index = 0;
    std::string metric_name;
    TilePlan tile_plan;
    std::uint64_t explicit_buffer_allocation_bytes = 0;
    std::uint64_t continuation_capacity = 0;
    // Actual Init/Advance/Finalize submissions; separate from zero-ray driver initialization.
    std::array<std::int64_t, 3> continuation_dispatches{};
    std::array<double, 3> maximum_continuation_ms{};
    bool retained_intervals = false;
    std::uint64_t camera_batches = 0;
    std::uint64_t accepted_intervals = 0;
    std::uint64_t certified_spherical_escapes = 0;
    std::uint64_t certified_spherical_turns = 0;
    std::uint64_t certified_dark_spherical_captures = 0;
    std::uint64_t certified_spherical_panels = 0;
    // Film camera, joint RK, projection, dense sampling, initialization, smooth ray camera.
    // Counts kernel commands, including both commands in a shared submission.
    // Original six stages followed by the separate DP phase sampler.
    std::array<std::int64_t, backend::RetainedCompute::kStageCount> retained_stage_dispatches{};
    std::array<backend::RetainedCompute::StageStats, backend::RetainedCompute::kStageCount>
        retained_stages{};
    backend::RetainedCompute::StageStats endpoint_dense_timing;
    backend::RetainedCompute::StageStats dopri_endpoint_timing;
    std::uint64_t queue_submissions = 0;
    struct RetainedTiming {
        // Allocated stage rows; the adaptive submission budget can be lower.
        // Ray concurrency is separately recorded in continuation_capacity.
        std::uint64_t projection_capacity = 0;
        std::uint64_t batches = 0;
        std::uint64_t full_batches = 0;
        std::uint64_t interval_rows = 0;
        std::uint64_t camera_rows = 0;
        std::uint64_t sample_batches = 0;
        std::uint64_t sample_rows = 0;
        std::vector<std::uint64_t> batch_row_counts;
        // Request-released waits and a separate live snapshot; include startup
        // and session-tail idle, not an exclusive CPU/GPU wall-time partition.
        std::uint64_t first_request_waits = 0;
        double first_request_wait_ms = 0;
        double maximum_first_request_wait_ms = 0;
        bool awaiting_first_request = false;
        double current_first_request_wait_ms = 0;
        std::uint64_t coalescing_timeouts = 0;
        std::uint64_t coalescing_underfilled = 0;
        std::uint64_t coalescing_stopped = 0;
        std::uint64_t coalescing_traces_ready = 0;
        double coalescing_wait_ms = 0;
        double maximum_coalescing_wait_ms = 0;
        double execute_ms = 0;
        // Worker totals overlap the serialized dispatcher and other workers.
        std::uint64_t acceleration_calls = 0;
        double acceleration_ms = 0;
        // Sums of individual stages and shared-pair observations, once each. Dispatch total
        // includes pipeline/command/submit/cleanup phases; Execute includes all of these and buffer
        // transfers. These are nested, not additive wall components.
        double pipeline_setup_ms = 0;
        double command_setup_ms = 0;
        double submit_wait_ms = 0;
        double cleanup_ms = 0;
        double dispatch_total_ms = 0;
        double write_buffer_ms = 0;
        double read_buffer_ms = 0;
        std::uint64_t write_buffer_bytes = 0;
        std::uint64_t read_buffer_bytes = 0;
        std::uint64_t pipeline_creations = 0;
    } retained_timing;
    // Explicit software preparation before workers. These zero-active
    // submissions never contribute to governed stages or feedback.
    backend::RetainedCompute::PreparationStats retained_preparation;
    PrecisionRung precision = PrecisionRung::Fp32;
    // Rays left out of their pixel means, and magenta pixels without any.
    std::uint64_t failed_samples = 0, lost_pixels = 0;
    bool point_catalogue_uploaded = false;
    int tiles_rendered = 0;
    int work_tile_edge = 0;            // Host publication work, independent of device residency.
    std::int64_t band_dispatches = 0;  // governed kernel commands, excluding initialization
    double dispatch_seconds = 0.0;
    double maximum_dispatch_ms = 0.0;
    std::int64_t maximum_dispatch_rays = 0;
    std::int64_t dispatch_target_overshoots = 0;
    // Waits past kDispatchStopMs that device time showed to be host or queue
    // stalls, not work. They still count in the host maxima and overshoots.
    std::uint64_t host_stalls = 0;
    double maximum_host_stall_ms = 0;
    std::int64_t dispatch_subdivisions = 0;
    int dispatch_fallbacks = 0;
    int initialization_dispatches = 0;  // software only, zero active rays
    double initialization_seconds = 0.0;
    double initialization_submit_wait_ms = 0.0;
    double seconds = 0.0;  // complete render wall time, including initialization
};

// Checks the scene features represented by the selected Vulkan route.
// Auto-selection and the dispatch boundary both use this contract.
[[nodiscard]] base::Expected<void> ValidateVulkanRenderConfig(const SessionConfig& config);

// Renders `config`'s scene on the selected Vulkan device into `display` (which the
// caller has already sized to config.width x config.height). `on_tile` reports
// progress as (tiles_done, tiles_total). Preconditions: the display buffer is
// initialised to the config resolution. Postcondition on success: every pixel of
// `display` holds finite linear radiance; on failure nothing is partially
// committed to the caller beyond the error return. The optional completed-tile
// outlet carries provisional finite linear radiance separately; its borrowed
// span is valid during the callback and never commits `display`.
// A tile outlet permits compatible native device/compute residency to survive
// completion or fully joined cancellation. Frames and executors remain fresh;
// native renders without an outlet retain their fresh-owner policy.
[[nodiscard]] base::Expected<VulkanRenderStats> RenderVulkanToDisplay(
    const SessionConfig& config, DisplayBuffer& display,
    const std::function<void(int tiles_done, int tiles_total)>& on_tile = {},
    const std::function<bool()>& should_cancel = {},
    const CompletedTileCallback& on_completed_tile = {},
    std::shared_ptr<StarfieldTexture> texture = {});

namespace detail {
// The submission time that stops a retained render. Only a test lowers it, to
// reach the real failure path without a slow device.
inline std::atomic<double> dispatch_stop_ms{kDispatchStopMs};
class ScopedDispatchStop {
  public:
    // Clamped: never above the production limit, never zero, which disables it.
    explicit ScopedDispatchStop(double ms)
        : previous_(dispatch_stop_ms.exchange(
              std::clamp(ms, std::numeric_limits<double>::min(), kDispatchStopMs))) {}
    ~ScopedDispatchStop() { dispatch_stop_ms = previous_; }
    ScopedDispatchStop(const ScopedDispatchStop&) = delete;
    ScopedDispatchStop& operator=(const ScopedDispatchStop&) = delete;

  private:
    double previous_;
};

// Exposure workers use band-local storage with a full-frame projection.
// Cached maps always require a complete frame.
[[nodiscard]] base::Expected<VulkanRenderStats> RenderVulkanRows(
    const SessionConfig& config, DisplayBuffer& display, int first_row, int row_count,
    const std::function<void(int, int)>& on_tile, const std::function<bool()>& should_cancel,
    const CompletedTileCallback& on_completed_tile, std::shared_ptr<StarfieldTexture> texture,
    std::span<double> exposure_sum = {});
}  // namespace detail

}  // namespace sirius::render
