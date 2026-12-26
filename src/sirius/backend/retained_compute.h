#pragma once

#include "sirius/backend/device.h"

#include <array>
#include <functional>
#include <memory>
#include <optional>

namespace sirius::backend {

// Three-term binary32 expansion with a separately retained arithmetic radius.
// Camera outputs use two terms and set tail to zero.
// This describes the finite arithmetic operation, not the ODE truncation error
// or a global trajectory enclosure. Both low parts and radii cross readback.
struct RetainedValue {
    float high = 0;
    float low = 0;
    float tail = 0;
    float radius = 0;
    std::uint32_t valid = 0;

    [[nodiscard]] static RetainedValue FromDouble(double value);
    [[nodiscard]] bool IsRepresented() const;
    // Rounded diagnostic value; consumers needing the complete expansion must
    // use all three stored components directly.
    [[nodiscard]] double Center() const { return (double(high) + double(low)) + double(tail); }
};
static_assert(sizeof(RetainedValue) == 20);

struct RetainedCameraInput {
    // Includes continuous film pixels and physical Cartesian pupil offsets;
    // these must not be rounded to one float before the device launch.
    std::array<RetainedValue, 32> values{};
};
struct RetainedCameraOutput {
    // x, k, frame, X, coordinate K, covariant V, observer du, repeated frame.
    std::array<RetainedValue, 104> values{};
    bool valid = false;
};

struct RetainedRayCameraInput {
    // Metric, event, three frame seeds and boost; Cartesian pupil offsets;
    // rest direction and its four derivatives; four pupil-right/up derivatives.
    std::array<RetainedValue, 45> values{};
};

struct RetainedStepInput {
    // M, a, Q, Lambda; x[4], p[4]; four (X[4], delta-p[4]) columns;
    // chart reflection (+1 ingoing, -1 outgoing); positive affine interval.
    std::array<RetainedValue, 46> values{};
};
struct RetainedStepOutput {
    // All phase records use x[4], p[4], four (X[4], delta-p[4]) columns.
    std::array<RetainedValue, 40> fifth{}, fourth{}, increment{}, error{};
    // The seven unprojected Hamiltonian RHS records already returned by curved
    // Transport. The exact flat fast path has no stored RHS and sets false.
    std::array<std::array<RetainedValue, 40>, 7> rhs{};
    bool rhs_valid = false;
    // Attempted RHS evaluations, including an evaluation that declined.
    std::uint32_t stages = 0;
    bool valid = false;
};

struct RetainedEndpointInput {
    // Metric parameters, complete phase record, and exact chart reflection.
    std::array<RetainedValue, 45> values{};
};
struct RetainedEndpointOutput {
    // Projected phase (x,p,X,P) stays retained for subsequent device stages.
    // Physical (x,k,X,V) is the coupled acceptance/dense-event representation.
    std::array<RetainedValue, 40> phase{}, physical{};
    std::uint32_t component = 4;
    bool valid = false;
};

struct RetainedDenseInput {
    // M,a,Q,L; two physical (x,k,X,V) endpoints; retained x and four X
    // increments; affine interval, fraction, normal[4], moving flag, chart.
    std::array<RetainedValue, 112> values{};
};
struct RetainedDenseOutput {
    std::array<RetainedValue, 40> physical{};
    bool valid = false;
};

struct RetainedDopriPhaseInput {
    // Original phase[40], retained increment[40], seven RHS[40], h, fraction.
    // This is a distinct quartic phase interpolation problem, not Hermite.
    std::array<RetainedValue, 362> values{};
};
struct RetainedDopriPhaseOutput {
    // All forty Hamiltonian phase fields and their polynomial affine rates.
    // A,B,C define Y=y0+s{increment+(1-s)[A+s(B+(1-s)C)]}.
    // Polynomial rates are not the projected physical geodesic tangent.
    std::array<RetainedValue, 40> phase{}, derivative{}, a{}, b{}, c{};
    bool valid = false;
};

struct RetainedEndpointDenseOutput {
    std::vector<RetainedEndpointOutput> endpoints;
    // Decode errors remain private row results until Endpoint admission has
    // determined which Dense rows the original interval actually needs.
    std::vector<base::Expected<RetainedDenseOutput>> dense;
};

struct RetainedDopriEndpointOutput {
    std::vector<RetainedDopriPhaseOutput> phase;
    std::vector<RetainedEndpointOutput> endpoints;
};

struct RetainedInitializeInput {
    // M,a,Q,L; physical x,k and four X,V columns; exact chart reflection.
    std::array<RetainedValue, 45> values{};
};
struct RetainedInitializeOutput {
    std::array<RetainedValue, 40> phase{};
    bool valid = false;
};

// A candidate from one successfully decoded Step, consumed by its immediate
// upper Endpoint attempt. This carries no physical packet or device lifetime.
class StageSevenToken {
  private:
    friend class RetainedCompute;
    std::weak_ptr<const std::uint8_t> issuer_;
    std::uint64_t generation_ = 0;
    std::size_t row_ = 0;
};

// Fixed-capacity device stages. The caller owns admission, continuation and
// source publication; a private RK candidate is never an accepted trajectory.
// No device allocation occurs during Camera or Step. Device must outlive this
// object, and callers must serialize its synchronous submissions.
class RetainedCompute {
  public:
    RetainedCompute(const RetainedCompute&) = delete;
    RetainedCompute& operator=(const RetainedCompute&) = delete;
    RetainedCompute(RetainedCompute&&) = delete;
    RetainedCompute& operator=(RetainedCompute&&) = delete;
    enum class KernelStage {
        kCamera,
        kTransport,
        kEndpoint,
        kDense,
        kInitialize,
        kRayCamera,
        kDopriPhase
    };
    static constexpr std::size_t kStageCount = 7;
    // Evidence writers also compile when the optional device backend is absent.
    [[nodiscard]] static constexpr const char* StageName(KernelStage stage) {
        switch (stage) {
            case KernelStage::kCamera:
                return "camera";
            case KernelStage::kTransport:
                return "transport";
            case KernelStage::kEndpoint:
                return "endpoint";
            case KernelStage::kDense:
                return "dense";
            case KernelStage::kInitialize:
                return "initialize";
            case KernelStage::kRayCamera:
                return "ray_camera";
            case KernelStage::kDopriPhase:
                return "dopri_phase";
        }
        return "unknown";
    }
    struct StageStats {
        // Host wall-clock intervals, not GPU timestamps. Individual-stage counts
        // count successful kernel commands; EndpointDenseStatistics counts pairs.
        // Shared phases/creation counts live only in EndpointDenseStatistics;
        // individual phases cover Dispatch calls with valid
        // submission timing. Buffer timing totals include returned failing calls;
        // a later read failure does not undo a successful dispatch observation.
        std::uint64_t submissions = 0;
        // Successful kernel commands indexed by their actual active prefix.
        // Includes shared commands and invalid/inactive placeholders, excludes
        // preparation. Sum equals submissions; index zero is unused. Empty for
        // the shared pair timing owner, whose commands belong to their stages.
        std::vector<std::uint64_t> command_row_counts;
        // Raw completion flags from successful readbacks: zero, one, other.
        // Zero includes placeholders; one is not decoded validity/admission.
        // Read/decode failures never erase earlier command/flag observations.
        std::array<std::uint64_t, 3> completion_flag_counts{};
        double submit_wait_ms = 0;
        double maximum_submit_wait_ms = 0;
        double pipeline_setup_ms = 0;
        double command_setup_ms = 0;
        double cleanup_ms = 0;
        double dispatch_total_ms = 0;  // Inclusive of the four dispatch phases above.
        double write_buffer_ms = 0;
        double read_buffer_ms = 0;
        // Bytes in successfully completed host transfers; failing calls remain
        // in the wall-clock totals above but do not claim transferred bytes.
        std::uint64_t write_buffer_bytes = 0;
        std::uint64_t read_buffer_bytes = 0;
        std::uint64_t pipeline_creations = 0;  // Not a driver pipeline-cache hit counter.
        std::uint64_t target_overshoots = 0;
    };
    struct PreparationStageStats {
        std::uint64_t attempts = 0;
        std::uint64_t dispatch_attempts = 0;
        std::uint64_t completed_dispatches = 0;  // Successful call with valid timing.
        std::uint64_t completed = 0;  // Dispatch and capacity-header restoration succeeded.
        bool header_restored = false;
        DispatchTiming timing;  // Includes partial observations returned by a failing call.
        std::uint64_t write_buffer_calls = 0;
        double write_buffer_ms = 0;            // Includes returned failing calls.
        std::uint64_t write_buffer_bytes = 0;  // Successfully transferred bytes only.
    };
    struct PreparationStats {
        // Existing KernelStage order; the renderer does not use film Camera.
        std::array<PreparationStageStats, kStageCount> stages{};
        double wall_ms = 0;  // Entire preparation, including failure/cancellation and restoration.
    };
    // Logical shader spans; actual device residency may include adapter padding.
    [[nodiscard]] static std::uint64_t RequiredBufferBytes(std::size_t capacity);
    [[nodiscard]] static base::Expected<std::uint64_t> RequiredAllocationBytes(
        ComputeDevice& device, std::size_t capacity);
    [[nodiscard]] static base::Expected<std::uint64_t> RequiredStageSevenOwnerAllocationBytes(
        ComputeDevice& device, std::size_t capacity);
    // Experimental ownership is opt in; the renderer uses stock stages.
    // Issue #44 requires the whole-call benefit gate before adoption.
    [[nodiscard]] static base::Expected<std::unique_ptr<RetainedCompute>> Create(
        ComputeDevice& device, std::size_t capacity, bool fp64_products = false,
        double dispatch_target_ms = 250, bool stage_seven_owner = false);
    enum class RendererStages { Full, RayCameraOnly };
    // Explicit software-render initialization, never implicit in Create. The
    // caller must own all submissions and run this before starting workers.
    // One real workgroup per used stage has zero active rows. Outputs, host
    // inputs, program-upload state, physical statistics and feedback stay intact.
    // The caller retains partial observations on failure and includes this work
    // in complete render wall time. Cancellation is polled on the caller thread;
    // it cannot interrupt a synchronous Dispatch already in progress.
    [[nodiscard]] base::Expected<void> PrepareSoftwareRendererStages(
        PreparationStats& observation, const std::function<bool()>& should_cancel = {},
        RendererStages stages = RendererStages::Full);
    // Prepare the physical headless renderer's most common native pipelines.
    // Like software setup, this runs on the caller before workers start.
    [[nodiscard]] std::optional<std::size_t> PrepareDozenRendererPipelines(
        const std::function<bool()>& should_cancel);
    [[nodiscard]] base::Expected<std::vector<RetainedCameraOutput>> Camera(
        std::span<const RetainedCameraInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] base::Expected<std::vector<RetainedCameraOutput>> RayCamera(
        std::span<const RetainedRayCameraInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] base::Expected<std::vector<RetainedStepOutput>> Step(
        std::span<const RetainedStepInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] StageSevenToken LastStepOwner(std::size_t row) const;
    [[nodiscard]] bool StageSevenOwnershipEnabled() const { return stage_seven_.has_value(); }
    // Provisioning is outside stage call timings and must be charged separately
    // by a complete-call comparison. Includes upload and verification readback.
    [[nodiscard]] double StageSevenProvisioningMs() const { return stage_seven_provisioning_ms_; }
    [[nodiscard]] base::Expected<std::vector<RetainedEndpointOutput>> Endpoint(
        std::span<const RetainedEndpointInput> inputs, DispatchTiming* timing = nullptr,
        std::span<const StageSevenToken> owners = {});
    [[nodiscard]] base::Expected<std::vector<RetainedDenseOutput>> Dense(
        std::span<const RetainedDenseInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] base::Expected<std::vector<RetainedDopriPhaseOutput>> DopriPhase(
        std::span<const RetainedDopriPhaseInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] bool SupportsIndependentPair() const noexcept {
        return device_.SupportsIndependentPair();
    }
    [[nodiscard]] base::Expected<RetainedEndpointDenseOutput> EndpointAndDense(
        std::span<const RetainedEndpointInput> endpoints, std::span<const RetainedDenseInput> dense,
        std::span<const StageSevenToken> owners = {});
    [[nodiscard]] base::Expected<RetainedDopriEndpointOutput> DopriPhaseAndEndpoint(
        std::span<const RetainedDopriPhaseInput> phase,
        std::span<const RetainedEndpointInput> endpoints);
    [[nodiscard]] base::Expected<std::vector<RetainedInitializeOutput>> Initialize(
        std::span<const RetainedInitializeInput> inputs, DispatchTiming* timing = nullptr);
    [[nodiscard]] std::size_t Capacity() const { return capacity_; }
    [[nodiscard]] double DispatchTargetMs() const { return dispatch_target_ms_; }
    // One serialized observation window, excluding pipeline preparation.
    // Only successful Dispatch calls with valid timing contribute. A later
    // read failure retains its completed submission observation.
    struct SubmissionFeedback {
        double peak_ms = 0;
        std::size_t peak_rows = 0;
        std::size_t maximum_rows = 0;
        double maximum_one_row_ms = 0;
        // Identity belongs to this window's one-row maximum, not the lifetime
        // stage statistics or a larger paired submission.
        std::optional<KernelStage> maximum_one_row_stage;
        // The same maxima of GovernedSubmissionMs, for the safety limit.
        double safety_peak_ms = 0;
        std::size_t safety_peak_rows = 0;
        double safety_one_row_ms = 0;
        double safety_one_row_host_ms = 0;  // Host time of that submission.
        std::optional<KernelStage> safety_one_row_stage;
        void Merge(const SubmissionFeedback& later);
    };
    [[nodiscard]] SubmissionFeedback TakeSubmissionFeedback();
    // Compatibility view; consumes the same complete observation window.
    [[nodiscard]] double TakeSubmissionPeakMs();
    // Read only after the owning submissions have finished.
    [[nodiscard]] std::array<StageStats, kStageCount> Statistics() const;
    // Only the exclusive owner may start a new render observation, after every
    // previous worker/submission has completed. Device buffers and uploaded
    // programs remain intact; no physical operation is suppressed.
    void ResetStatistics();
    // Kernel command counts above include both commands in a shared submit.
    // All timing for that submit belongs here, never to either individual stage.
    [[nodiscard]] StageStats EndpointDenseStatistics() const { return endpoint_dense_stats_; }
    [[nodiscard]] StageStats DopriEndpointStatistics() const { return dopri_endpoint_stats_; }

  private:
    explicit RetainedCompute(ComputeDevice& device, std::size_t capacity)
        : device_(device), capacity_(capacity) {}
    struct Stage {
        KernelStage kind = KernelStage::kCamera;
        KernelHandle kernel;
        std::array<BufferHandle, 2> buffers;
        std::vector<std::uint32_t> input, output;
        std::size_t input_words_per_row = 0;
        bool program_uploaded = false;
        StageStats stats;
    };
    struct StageSevenOwner {
        KernelHandle transport, endpoint;
        BufferHandle buffer;
        std::vector<std::uint32_t> control;
        std::vector<bool> issued;
        std::shared_ptr<const std::uint8_t> identity = std::make_shared<const std::uint8_t>(0);
        std::uint64_t generation = 0;
    };
    [[nodiscard]] base::Expected<void> Dispatch(Stage& stage, std::size_t active_rows,
                                                DispatchTiming* timing, bool owned = false);
    [[nodiscard]] base::Expected<void> Upload(Stage& stage, std::size_t active_rows);
    [[nodiscard]] base::Expected<void> DispatchPair(Stage& first, std::size_t first_rows,
                                                    Stage& second, std::size_t second_rows,
                                                    StageStats& stats, bool first_owned = false);
    [[nodiscard]] base::Expected<void> ReadOutput(Stage& stage, std::size_t active_rows);
    [[nodiscard]] base::Expected<std::vector<RetainedEndpointOutput>> DecodeEndpoints(
        std::size_t rows) const;
    [[nodiscard]] base::Expected<std::vector<RetainedDopriPhaseOutput>> DecodeDopriPhases(
        std::size_t rows) const;
    void InvalidateStageSevenOwner();
    [[nodiscard]] base::Expected<void> WriteStageSevenControl(Stage& stage);
    [[nodiscard]] base::Expected<bool> AuthorizeStageSevenEndpoint(
        std::span<const RetainedEndpointInput> inputs, std::span<const StageSevenToken> owners);
    void ObserveReadback(Stage& stage, std::size_t active_rows);
    void ObserveSafety(const DispatchTiming& timing, std::size_t rows,
                       std::optional<KernelStage> stage = {});
    ComputeDevice& device_;
    std::size_t capacity_;
    double dispatch_target_ms_ = 250;
    SubmissionFeedback submission_feedback_;
    StageStats endpoint_dense_stats_;
    StageStats dopri_endpoint_stats_;
    std::optional<StageSevenOwner> stage_seven_;
    double stage_seven_provisioning_ms_ = 0;
    Stage camera_, transport_, endpoint_, dense_, initialize_, ray_camera_, dopri_phase_;
};

}  // namespace sirius::backend
