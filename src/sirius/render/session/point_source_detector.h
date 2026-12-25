#pragma once

#include "sirius/core/point_source_response.h"
#include "sirius/core/starfield.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace sirius::render {

inline constexpr int kPointDetectorBlockEdge = 32;
inline constexpr std::size_t kPointDetectorBatchCapacity =
    kPointDetectorBlockEdge * kPointDetectorBlockEdge;
inline constexpr std::size_t kPointDetectorProbeBatchSize = 13;

// A scalar sampler uses one original sample's z, q = q0 + L z, |z| <= 4.
// A batch sampler uses a common film q at the same pupil. Subdivision never
// changes the original L or parent Gaussian.
using DetectorCoordinate = std::array<double, 2>;

struct PointDetectorProbe {
    bool visible = false;
    std::array<double, 3> direction{};
    core::AngularMatrix2 source_derivative{};  // Source radians per sampler coordinate.
    double camera_over_source_frequency = 1;
    double transmission = 1;
    std::size_t inner_attempts = 0;
    std::size_t tail_attempts = 0;
};

enum class PointDetectorFailure {
    InvalidInput,
    ProjectionUnavailable,
    TraceFailed,
    Cancelled,
    WorkLimit,
    Unresolved,
    Arithmetic
};

enum class PointDetectorWorkLimit {
    Probes,
    Cells,
    CandidateVisits,
    ImageRoots,
    RetryAllowance,
    Allocation
};

struct PointDetectorPolicy {
    double absolute_rgb_error = 1e-7;
    double relative_rgb_error = 1e-3;
    double geometry_error = 0.0025;
    double maximum_linearization_residual = 0.25;
    double root_error = 2e-6;
    unsigned minimum_depth = 1;
    unsigned maximum_depth = 16;
    std::size_t maximum_probes = 16384;
    std::size_t maximum_cells = 4096;
    std::size_t maximum_candidate_visits = 131072;
    unsigned maximum_newton_steps = 16;
};

struct PointDetectorStatistics {
    std::size_t probes = 0;
    std::size_t probe_requests = 0;
    std::size_t probe_cache_comparisons = 0;
    std::size_t probe_batches = 0;
    std::size_t maximum_probe_batch = 0;
    std::size_t cells = 0;
    std::size_t candidate_visits = 0;
    std::size_t newton_steps = 0;
    std::size_t roots = 0;
    std::size_t reserved_cache_bytes = 0;
    std::size_t reused_film_certificates = 0;
    std::size_t outside_original_support = 0;
    std::size_t inner_attempts = 0;
    std::size_t tail_attempts = 0;
    double maximum_root_coordinate_error = 0;
};

struct PointDetectorResult {
    std::array<double, 3> rgb{};
    std::array<double, 3> estimated_error{};
    PointDetectorStatistics statistics;
};

// Group totals alone cannot identify a depleted scalar allowance. Region
// spending includes charges for work lent to a later shared film tile.
struct PointDetectorRetry {
    std::size_t footprint;
    std::size_t sector;
    std::size_t sector_count;
    std::size_t completed_sectors;
    std::size_t probes;
    std::size_t cells;
    std::size_t candidate_visits;
};

struct PointDetectorFailureCause {
    PointDetectorFailure reason;
    std::optional<PointDetectorWorkLimit> work_limit = {};
    std::optional<PointDetectorRetry> retry = {};
    std::string_view stage = {};
};

struct PointDetectorError {
    PointDetectorFailure reason;
    PointDetectorStatistics statistics;
    std::optional<PointDetectorWorkLimit> work_limit = {};
    // The closest failed shared attempt on the path to the failed retry.
    std::optional<PointDetectorFailureCause> shared_failure = {};
    std::string_view stage = {};
};

using PointDetectorSampler = std::function<std::expected<PointDetectorProbe, PointDetectorFailure>(
    const DetectorCoordinate&)>;
// A positive certificate proves the whole closed chart rectangle dark.
// Unknown rectangles go through the detector's original refinement.
using PointDetectorDarkCell =
    std::function<bool(const DetectorCoordinate&, const DetectorCoordinate&, unsigned)>;

using PointDetectorProbeBatch =
    std::vector<std::expected<PointDetectorProbe, PointDetectorFailure>>;
// Optional execution of independent probes. Return exactly one result per
// coordinate in request order, with the same physical meaning as the scalar
// sampler. Completion order must not determine image ownership or RGB sums.
using PointDetectorProbeBatchSampler =
    std::function<PointDetectorProbeBatch(std::span<const DetectorCoordinate>)>;

// Several original camera samples at the SAME pupil, expressed in one smooth
// film chart. Each keeps q = centre + chart_from_standard*z, |z| <= 4.
// Their kernels are neither merged nor replaced by the discovery envelope.
struct PointDetectorFootprint {
    DetectorCoordinate centre{};
    core::AngularMatrix2 chart_from_standard{{{1, 0}, {0, 1}}};
};

struct PointDetectorCell {
    DetectorCoordinate lower, upper;
};

// One original Gaussian and the outward inverse of the common film cell.
struct PointDetectorBoundBeam {
    std::reference_wrapper<const PointDetectorFootprint> footprint;
    PointDetectorCell standard;
    std::size_t index;
};

// Return an RGB omission bound in input beam order. An inconclusive shared
// proof leaves the same visit ledger available to the independent bounds.
using PointDetectorSharedCellBound =
    std::function<std::optional<std::vector<std::array<double, 3>>>(
        const PointDetectorCell&, std::span<const PointDetectorBoundBeam>, std::size_t&)>;

inline constexpr std::size_t kPointDetectorRegularImageCapacity = 3;

struct PointDetectorCandidates {
    std::array<std::uint32_t, kPointDetectorProbeBatchSize> indices{};
    std::size_t count = 0;
    // Optional complete root support in the queried chart. The detector
    // wrappers test it against outward transforms of their actual children.
    std::optional<PointDetectorCell> source_hull;
    unsigned occupied_children = 0b1111;
    // Present when every listed source has one enclosed regular image and
    // the listed images account for the complete rectangle.
    std::optional<std::array<PointDetectorCell, kPointDetectorRegularImageCapacity>> regular_roots;
    // A refinement request carries no source or exclusion certificate.
    bool subdivide = false;
};

// Return every possible source in the continuous film rectangle, including
// a complete empty set. TightDiscovery prefers the tight catalogue map with
// fallback to a distinct discovery map. RefiningDiscovery may request film
// subdivision. TerminalDiscovery may request that a terminal cover start
// with the children of an already screened rectangle. Each examined entry
// is debited immediately.
// A nonempty input list is a complete superset from a containing film region.
enum class PointDetectorQueryMode {
    Discovery,
    Terminal,
    RefiningDiscovery,
    TightDiscovery,
    TerminalDiscovery,
};
using PointDetectorCandidateQuery = std::function<std::optional<PointDetectorCandidates>(
    const PointDetectorCell&, std::size_t&, PointDetectorQueryMode,
    std::span<const std::uint32_t>)>;

// A terminal cell of an original footprint may be enclosed by an absolute
// RGB bound. The callback debits every catalogue visit from the remaining
// budget, including when it cannot certify the cell.
using PointDetectorCellBound = std::function<std::optional<std::array<double, 3>>(
    const PointDetectorFootprint&, const DetectorCoordinate&, const DetectorCoordinate&,
    std::size_t& remaining_candidate_visits)>;

// The cells are interior-disjoint within a single original Gaussian. The
// bound is charged once for the union, using the same candidate ledger.
using PointDetectorGroupedCellBound = std::function<std::optional<std::array<double, 3>>(
    const PointDetectorFootprint&, std::span<const PointDetectorCell>, std::size_t&)>;

struct PointDetectorBatchResult {
    struct Sample {
        std::array<double, 3> rgb{};
        std::array<double, 3> estimated_error{};
    };
    std::vector<Sample> samples;
    PointDetectorStatistics statistics;
};

// Finite adaptive estimator, not an enclosure of every possible source map.
// The callback must trace the actual continuous camera family, including at
// candidate images. Failure has no RGB payload and cannot publish a partial sum.
[[nodiscard]] std::expected<PointDetectorResult, PointDetectorError> EvaluatePointDetector(
    const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
    const PointDetectorSampler& sample, const std::function<bool()>& cancelled,
    const PointDetectorPolicy& policy = {}, const PointDetectorProbeBatchSampler& sample_batch = {},
    const PointDetectorDarkCell& dark_cell = {});

// Shared finite image discovery for up to kPointDetectorBatchCapacity samples. The
// callback traces actual chart coordinates and returns derivatives per chart
// unit. Root error is tightened for the narrowest original Gaussian; entirely
// invisible regions retain its spatial sampling depth. Every returned sample
// must independently satisfy the original radiance allowance. Failure carries
// no partial batch; except for cancellation, callers may retry the smaller
// original packets when their common discovery envelope cannot be resolved.
[[nodiscard]] std::expected<PointDetectorBatchResult, PointDetectorError>
EvaluatePointDetectorBatch(const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
                           std::span<const PointDetectorFootprint> footprints,
                           const PointDetectorSampler& sample,
                           const std::function<bool()>& cancelled,
                           const PointDetectorPolicy& policy = {},
                           const PointDetectorProbeBatchSampler& sample_batch = {},
                           const PointDetectorDarkCell& dark_cell = {},
                           const PointDetectorCandidateQuery& candidate_query = {});

// Try common discovery, bisect declined regions along their widest film axis,
// and finish unresolved leaves with the original scalar detector. The shared
// attempts consume at most max(1024, 128*sample_count) extra probes in total;
// exhaustion of that scheduling budget never relaxes an original leaf's policy.
// Four adjacent beams at a shared pupil can spend their original detector
// budgets on disjoint common film regions. A retry only has the remaining work.
// Cancellation or any failed original footprint withholds the entire result.
[[nodiscard]] std::expected<PointDetectorBatchResult, PointDetectorError>
EvaluatePointDetectorGroup(const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
                           std::span<const PointDetectorFootprint> footprints,
                           const PointDetectorSampler& sample,
                           const std::function<bool()>& cancelled,
                           const PointDetectorPolicy& policy = {},
                           const PointDetectorProbeBatchSampler& sample_batch = {},
                           const PointDetectorDarkCell& dark_cell = {},
                           const PointDetectorCellBound& cell_bound = {},
                           const PointDetectorGroupedCellBound& grouped_cell_bound = {},
                           const PointDetectorCandidateQuery& candidate_query = {},
                           const PointDetectorSharedCellBound& shared_cell_bound = {});

}  // namespace sirius::render
