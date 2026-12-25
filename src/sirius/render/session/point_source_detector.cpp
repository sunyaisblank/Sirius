#include "sirius/render/session/point_source_detector.h"

#include "sirius/core/observer_frame.h"
#include "sirius/core/spectral/point_source_transfer.h"
#include "sirius/core/spherical_continuation/radial_quadrature.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <numbers>
#include <numeric>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

namespace sirius::render {
namespace {
using Coordinate = DetectorCoordinate;
using Matrix = core::AngularMatrix2;
using Rgb = std::array<double, 3>;
using Direction = std::array<double, 3>;
namespace finite_tail = core::relativity::finite_tail_detail;

inline constexpr std::size_t kFourByFourFilmRegions = 16;
inline constexpr std::size_t kMaximumProbeCache = 65536;

bool Positive(double value) { return std::isfinite(value) && value > 0; }

bool ValidPolicy(const PointDetectorPolicy& policy) {
    return Positive(policy.absolute_rgb_error) && Positive(policy.relative_rgb_error) &&
           Positive(policy.geometry_error) && Positive(policy.root_error) &&
           Positive(policy.maximum_linearization_residual) &&
           policy.maximum_linearization_residual < 1 && policy.maximum_probes > 0 &&
           policy.maximum_probes <= kMaximumProbeCache && policy.maximum_cells > 0 &&
           policy.maximum_candidate_visits > 0 && policy.maximum_candidate_visits <= 1048576 &&
           policy.maximum_newton_steps > 0 && policy.maximum_depth <= 20 &&
           policy.minimum_depth <= policy.maximum_depth;
}

struct Cell {
    Coordinate lower, upper;
    unsigned depth;
    Coordinate Centre() const { return {(lower[0] + upper[0]) * .5, (lower[1] + upper[1]) * .5}; }
    double Width() const { return upper[0] - lower[0]; }
    bool IntersectsSupport() const {
        return std::hypot(std::clamp(0.0, lower[0], upper[0]),
                          std::clamp(0.0, lower[1], upper[1])) <= 4;
    }
    bool Contains(Coordinate z, double margin = 0) const {
        return z[0] >= lower[0] - margin && z[0] <= upper[0] + margin &&
               z[1] >= lower[1] - margin && z[1] <= upper[1] + margin;
    }
    std::array<Cell, 4> Children() const {
        const auto c = Centre();
        return {{{lower, c, depth + 1},
                 {{c[0], lower[1]}, {upper[0], c[1]}, depth + 1},
                 {{lower[0], c[1]}, {c[0], upper[1]}, depth + 1},
                 {c, upper, depth + 1}}};
    }
};

std::optional<Coordinate> Solve(const Matrix& a, Coordinate b) {
    const double scale =
        std::max({std::abs(a[0][0]), std::abs(a[0][1]), std::abs(a[1][0]), std::abs(a[1][1])});
    if (!(scale > 0) || !std::isfinite(scale)) return std::nullopt;
    const double aa = a[0][0] / scale, ab = a[0][1] / scale;
    const double ba = a[1][0] / scale, bb = a[1][1] / scale;
    const double determinant = std::fma(aa, bb, -ab * ba);
    if (std::abs(determinant) <=
        32 * std::numeric_limits<double>::epsilon() * (std::abs(aa * bb) + std::abs(ab * ba)))
        return std::nullopt;
    b[0] /= scale;
    b[1] /= scale;
    Coordinate result{std::fma(bb, b[0], -ab * b[1]) / determinant,
                      std::fma(aa, b[1], -ba * b[0]) / determinant};
    if (!std::isfinite(result[0]) || !std::isfinite(result[1])) return std::nullopt;
    return result;
}

std::optional<Coordinate> SkyOffset(const Direction& from, const Direction& to) {
    const auto basis = core::relativity::MakeCelestialTangentBasis(from);
    if (!basis) return std::nullopt;
    const auto separation = core::relativity::MeasureCelestialSeparation(from, to);
    if (!std::isfinite(separation.angle)) return std::nullopt;
    if (separation.sine == 0) {
        if (separation.angle == 0) return Coordinate{};
        return std::nullopt;
    }
    const auto& n = separation.normal;
    const Direction tangent{(n[1] * from[2] - n[2] * from[1]) / separation.sine,
                            (n[2] * from[0] - n[0] * from[2]) / separation.sine,
                            (n[0] * from[1] - n[1] * from[0]) / separation.sine};
    Coordinate result{};
    for (int axis = 0; axis < 3; ++axis) {
        result[0] += separation.angle * tangent[axis] * basis->first[axis];
        result[1] += separation.angle * tangent[axis] * basis->second[axis];
    }
    return result;
}

// Bound the existing spherical-log and inverse-affine rejection tests over
// a catalogue bin. An ambiguous bound leaves the bin in the exact traversal.
class CandidateCellFilter {
  public:
    CandidateCellFilter(const Direction& direction, const Matrix& derivative, Coordinate anchor,
                        Coordinate margin, const Cell& cell, double radius, bool mixed,
                        Coordinate source_reach)
        : direction_(direction),
          basis_(core::relativity::MakeCelestialTangentBasis(direction)),
          anchor_(anchor),
          cell_(cell),
          margin_(margin),
          radius_(radius),
          mixed_(mixed),
          source_reach_(source_reach) {
        scale_ = std::max({std::abs(derivative[0][0]), std::abs(derivative[0][1]),
                           std::abs(derivative[1][0]), std::abs(derivative[1][1])});
        if (!(scale_ > 0.0)) return;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) matrix_[i][j] = derivative[i][j] / scale_;
        determinant_ = std::fma(matrix_[0][0], matrix_[1][1], -matrix_[0][1] * matrix_[1][0]);
        enabled_ = basis_.has_value() && finite_tail::RoundingEnvironment() &&
                   Solve(derivative, {1, 0}).has_value();
    }

    bool operator()(const core::StarfieldSpatialIndex::DirectionBounds& bounds) const {
        using finite_tail::Range;
        if (!enabled_) return true;
        std::array<Range, 3> direction, delta;
        Range cosine;
        for (int i = 0; i < 3; ++i) {
            direction[i] = Range(direction_[i]);
            const Range star(bounds.lower[i], bounds.upper[i]);
            delta[i] = star - direction[i];
            cosine = cosine + direction[i] * star;
        }
        const auto cross = [](const std::array<Range, 3>& a, const std::array<Range, 3>& b) {
            return std::array{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                              a[0] * b[1] - a[1] * b[0]};
        };
        const auto normal = cross(direction, delta);
        const Range sine = sqrt(finite_tail::Square(normal[0]) + finite_tail::Square(normal[1]) +
                                finite_tail::Square(normal[2]));
        // The scalar path intentionally leaves the predictor unresolved at
        // a parallel/antipodal degeneracy. Keep any bin that could contain it.
        if (!sine.Finite() || !cosine.Finite()) return true;

        // atan2 is monotone in each coordinate with the other one fixed,
        // with the vertical sense switching when the cosine changes sign.
        // Widen the endpoints to cover binary64 libm and its input interval.
        const double low = std::atan2(cosine.hi >= 0.0 ? sine.lo : sine.hi, cosine.hi);
        const double high = std::atan2(cosine.lo >= 0.0 ? sine.hi : sine.lo, cosine.lo);
        const double slack = 8 * std::numeric_limits<double>::epsilon();
        const Range angle = finite_tail::Widen(std::max(0.0, low - slack), high + slack);
        if (!angle.Finite()) return true;
        if (angle.lo > radius_) return false;

        const auto numerators = cross(normal, direction);
        std::array<Range, 2> offset{};
        for (int axis = 0; axis < 3; ++axis) {
            const Range tangent = numerators[axis] / sine;
            offset[0] = offset[0] + angle * tangent * Range(basis_->first[axis]);
            offset[1] = offset[1] + angle * tangent * Range(basis_->second[axis]);
        }
        if (!offset[0].Finite() || !offset[1].Finite()) return true;
        if (!mixed_)
            for (int i = 0; i < 2; ++i)
                if (offset[i].lo > source_reach_[i] || offset[i].hi < -source_reach_[i])
                    return false;

        const auto b0 = offset[0] / Range(scale_), b1 = offset[1] / Range(scale_);
        const Range determinant(std::abs(determinant_));
        const Range orientation(std::copysign(1.0, determinant_));
        const std::array displacement{
            (Range(matrix_[1][1]) * b0 - Range(matrix_[0][1]) * b1) / determinant * orientation,
            (Range(matrix_[0][0]) * b1 - Range(matrix_[1][0]) * b0) / determinant * orientation};
        const auto x = Range(anchor_[0]) + displacement[0];
        const auto y = Range(anchor_[1]) + displacement[1];
        if (!x.Finite() || !y.Finite()) return true;
        return !(x.hi < cell_.lower[0] - margin_[0] || x.lo > cell_.upper[0] + margin_[0] ||
                 y.hi < cell_.lower[1] - margin_[1] || y.lo > cell_.upper[1] + margin_[1]);
    }

  private:
    Direction direction_;
    std::optional<core::relativity::CelestialTangentBasis<double>> basis_;
    Coordinate anchor_;
    Cell cell_;
    Coordinate margin_;
    double radius_;
    bool mixed_;
    Coordinate source_reach_;
    Matrix matrix_{};
    double scale_ = 0, determinant_ = 0;
    bool enabled_ = false;
};

struct CachedProbe {
    Coordinate z;
    PointDetectorProbe value;
};

// Exact original-camera coordinates only. A rounded key would merge nearby
// image rays, while scanning all preceding probes makes refinement quadratic.
// The table remains at most half full and stores indices into the stable probe
// vector; its iteration order never participates in sampling or RGB reduction.
constexpr std::size_t kEmptyProbe = std::numeric_limits<std::size_t>::max();

std::uint64_t CoordinateHash(Coordinate z) {
    const auto mix = [](std::uint64_t value) {
        value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
        return value ^ (value >> 31);
    };
    // Numeric equality treats both signs of zero as the same coordinate.
    const auto x = std::bit_cast<std::uint64_t>(z[0] == 0 ? 0.0 : z[0]);
    const auto y = std::bit_cast<std::uint64_t>(z[1] == 0 ? 0.0 : z[1]);
    return mix(mix(x) ^ std::rotl(mix(y), 32));
}
struct ImageRoot {
    std::uint32_t star;
    Coordinate z;
    std::size_t probe;
    double uncertainty;
    std::size_t previous_probe;
};
struct TracedImage {
    std::uint32_t star;
    const Coordinate& z;
    const PointDetectorProbe& point;
    const Coordinate& previous_z;
    const PointDetectorProbe& previous;
    double uncertainty;
};
using ScalarCellBound =
    std::function<std::optional<Rgb>(const Coordinate&, const Coordinate&, std::size_t&)>;

using GroupedCellBound =
    std::function<std::optional<Rgb>(std::span<const PointDetectorCell>, std::size_t&)>;

// Separate detector invocations own their work. Their caches live
// sequentially, so the budget needs the peak plus any common storage.
void AccountDiscovery(PointDetectorStatistics& statistics, const PointDetectorStatistics& work,
                      std::size_t shared_bytes = 0) {
    statistics.probes += work.probes;
    statistics.probe_requests += work.probe_requests;
    statistics.probe_cache_comparisons += work.probe_cache_comparisons;
    statistics.probe_batches += work.probe_batches;
    statistics.maximum_probe_batch =
        std::max(statistics.maximum_probe_batch, work.maximum_probe_batch);
    statistics.cells += work.cells;
    statistics.candidate_visits += work.candidate_visits;
    statistics.newton_steps += work.newton_steps;
    statistics.roots += work.roots;
    statistics.outside_original_support += work.outside_original_support;
    statistics.inner_attempts += work.inner_attempts;
    statistics.tail_attempts += work.tail_attempts;
    statistics.reserved_cache_bytes =
        std::max(statistics.reserved_cache_bytes, work.reserved_cache_bytes + shared_bytes);
    statistics.maximum_root_coordinate_error =
        std::max(statistics.maximum_root_coordinate_error, work.maximum_root_coordinate_error);
}

struct CertifiedImage {
    std::uint32_t source;
    PointDetectorCell root;
};

struct CertifiedImages {
    std::array<CertifiedImage, kPointDetectorRegularImageCapacity> images{};
    std::size_t count = 0;
    auto Values() const { return std::span(images).first(count); }
};

struct ContainingCandidates {
    // Complete candidate set for this rectangle in the detector's chart.
    PointDetectorCell cell{};
    std::array<std::uint32_t, kPointDetectorProbeBatchSize> indices{};
    std::size_t count = 0;
};

using DetectorCandidateQuery = std::function<std::optional<PointDetectorCandidates>(
    const PointDetectorCell&, std::size_t&, PointDetectorQueryMode, const ContainingCandidates&)>;
enum class TerminalProofMode { CatalogueThenBounds, BeamBoundsOnly };
struct TerminalCertificate {
    CertifiedImages images;
    std::vector<Rgb> beam_omission;
};

struct SharedDiscovery {
    std::vector<std::size_t> images;
    std::vector<Rgb> beam_omission;
};

void AccumulateBeamOmissions(std::vector<Rgb>& total, std::span<const Rgb> omitted) {
    if (omitted.empty()) return;
    if (total.empty()) total.resize(omitted.size());
    using finite_tail::Range;
    for (std::size_t beam = 0; beam < omitted.size(); ++beam)
        for (unsigned channel = 0; channel < 3; ++channel) {
            const double bound = omitted[beam][channel];
            auto& error = total[beam][channel];
            if (bound > 0.0) error = (Range(error) + Range(bound)).hi;
        }
}

using TerminalProof = std::function<std::optional<TerminalCertificate>(
    const Coordinate&, const Coordinate&, std::size_t&, const ContainingCandidates&, bool,
    TerminalProofMode)>;

bool FilmContains(const PointDetectorCell& outer, const PointDetectorCell& inner) {
    return outer.lower[0] <= inner.lower[0] && inner.upper[0] <= outer.upper[0] &&
           outer.lower[1] <= inner.lower[1] && inner.upper[1] <= outer.upper[1];
}

bool FilmDisjoint(const PointDetectorCell& a, const PointDetectorCell& b) {
    return a.upper[0] < b.lower[0] || b.upper[0] < a.lower[0] || a.upper[1] < b.lower[1] ||
           b.upper[1] < a.lower[1];
}

// Completed certificates live in the common physical film chart. Different
// footprint charts may consult them only within the proved closed rectangle.
class FilmCertificateCache {
  public:
    explicit FilmCertificateCache(const PointDetectorPolicy& policy)
        : slots_(
              std::bit_ceil(std::min(policy.maximum_cells, PointDetectorPolicy{}.maximum_cells))) {}

    std::size_t ReservedBytes() const {
        return slots_.capacity() * sizeof(Slot) + scales_.capacity() * sizeof(int);
    }

    std::optional<PointDetectorCandidates> Find(
        const PointDetectorCell& cell, std::span<const std::uint32_t>& containing_sources) const {
        const auto scale = GridScale(cell);
        if (!scale) return {};
        const Coordinate centre{std::midpoint(cell.lower[0], cell.upper[0]),
                                std::midpoint(cell.lower[1], cell.upper[1])};
        for (const int level : scales_) {
            if (level < *scale) continue;
            const auto position = GridPosition(centre, level);
            if (!position) continue;
            const auto& slot = slots_[SlotIndex(*position, level)];
            if (!slot.proof || slot.position != *position || slot.level != level ||
                !FilmContains(slot.proof->domain, cell))
                continue;
            const auto& evidence = slot.proof->evidence;
            if (const auto* hint = std::get_if<SourceHint>(&evidence)) {
                if (containing_sources.empty() || hint->count < containing_sources.size())
                    containing_sources = std::span(hint->indices).first(hint->count);
                continue;
            }
            const auto* image = std::get_if<CertifiedImage>(&evidence);
            if (!image || FilmDisjoint(cell, image->root)) return PointDetectorCandidates{};
            if (!FilmContains(cell, image->root)) continue;
            PointDetectorCandidates result;
            result.indices[0] = image->source;
            result.count = 1;
            result.source_hull = image->root;
            result.regular_roots.emplace()[0] = image->root;
            return result;
        }
        return {};
    }

    void Remember(const PointDetectorCell& domain, const PointDetectorCandidates& candidates) {
        if (candidates.subdivide) return;
        Evidence evidence;
        if (candidates.count == 1 && candidates.regular_roots) {
            const auto& root = candidates.regular_roots->front();
            if (!FilmContains(domain, root) || !GridScale(root)) return;
            evidence = CertifiedImage{candidates.indices[0], root};
        } else if (candidates.count != 0) {
            SourceHint hint{};
            if (candidates.count > hint.indices.size()) return;
            hint.count = candidates.count;
            std::copy_n(candidates.indices.begin(), hint.count, hint.indices.begin());
            evidence = hint;
        }
        const bool hint = std::holds_alternative<SourceHint>(evidence);
        const auto level = GridScale(domain);
        if (!level) return;
        const auto first = GridPosition(domain.lower, *level);
        const auto last = GridPosition(domain.upper, *level);
        if (!first || !last || (*last)[0] - (*first)[0] > 1 || (*last)[1] - (*first)[1] > 1) return;
        if (std::ranges::find(scales_, *level) == scales_.end()) scales_.push_back(*level);
        for (double y = (*first)[1]; y <= (*last)[1]; y += 1.0)
            for (double x = (*first)[0]; x <= (*last)[0]; x += 1.0) {
                const Coordinate position{x, y};
                auto& slot = slots_[SlotIndex(position, *level)];
                // Prefer the containing certificate. A collision can
                // only cause a miss, since lookup also checks containment.
                if (slot.proof) {
                    const bool existing_hint =
                        std::holds_alternative<SourceHint>(slot.proof->evidence);
                    if (hint && !existing_hint) continue;
                    if (hint == existing_hint && slot.position == position &&
                        slot.level == *level && FilmContains(slot.proof->domain, domain))
                        continue;
                }
                slot = {position, *level, Proof{domain, evidence}};
            }
    }

  private:
    struct SourceHint {
        std::array<std::uint32_t, 8> indices;
        std::size_t count;
    };
    using Evidence = std::variant<std::monostate, CertifiedImage, SourceHint>;
    static_assert(sizeof(Evidence) <= sizeof(std::optional<CertifiedImage>));

    struct Proof {
        PointDetectorCell domain;
        Evidence evidence;
    };
    struct Slot {
        Coordinate position{};
        int level = 0;
        std::optional<Proof> proof;
    };

    static std::optional<int> GridScale(const PointDetectorCell& cell) {
        using finite_tail::Range;
        const Range x(cell.lower[0], cell.upper[0]), y(cell.lower[1], cell.upper[1]);
        if (!x.Finite() || !y.Finite()) return {};
        const double width = std::max(x.hi - x.lo, y.hi - y.lo);
        if (!Positive(width)) return {};
        int level = 0;
        const auto fraction = std::frexp(width, &level);
        return fraction == .5 ? level - 1 : level;
    }

    static std::optional<Coordinate> GridPosition(Coordinate point, int level) {
        for (double& coordinate : point) {
            coordinate = std::floor(std::scalbn(coordinate, -level));
            if (!(std::abs(coordinate) < 0x1p52)) return {};
        }
        return point;
    }

    std::size_t SlotIndex(Coordinate position, int level) const {
        const auto key =
            CoordinateHash(position) ^
            std::rotl(std::uint64_t(std::uint32_t(level)) * UINT64_C(0x9e3779b97f4a7c15), 19);
        return key & (slots_.size() - 1);
    }

    std::vector<Slot> slots_;
    std::vector<int> scales_;
};

struct Estimate {
    Rgb rgb{};
    Rgb error{};
    std::vector<std::size_t> images;
    std::vector<Rgb> beam_omission;
    bool regular = true;
    bool has_hidden_probe = false;
    bool certified_dark = false;
    bool bounded_omission = false;
    bool terminal_proof_attempted = false;
    bool whole_sky_query = false;
    unsigned occupied_children = 0b1111;
    std::optional<CertifiedImages> certificates;
    ContainingCandidates containing_sources;
};

std::optional<PointDetectorCell> EncloseFilmCell(const PointDetectorFootprint& footprint,
                                                 const PointDetectorCell& cell) {
    using finite_tail::Range;
    const Range x(cell.lower[0], cell.upper[0]), y(cell.lower[1], cell.upper[1]);
    PointDetectorCell result;
    for (unsigned axis = 0; axis < result.lower.size(); ++axis) {
        const auto& row = footprint.chart_from_standard[axis];
        const Range region =
            Range(footprint.centre[axis]) + (Range(row[0]) * x + Range(row[1]) * y);
        if (!region.Finite()) return {};
        result.lower[axis] = region.lo;
        result.upper[axis] = region.hi;
    }
    return result;
}

std::span<const std::uint32_t> ContainedSources(const PointDetectorFootprint& footprint,
                                                const PointDetectorCell& film,
                                                const ContainingCandidates& containing) {
    if (containing.count == 0) return {};
    // Use the same outward transform as the original catalogue query.
    const auto domain = EncloseFilmCell(footprint, containing.cell);
    if (!domain || !FilmContains(*domain, film)) return {};
    return std::span(containing.indices).first(containing.count);
}

std::optional<PointDetectorCell> EncloseDetectorRoot(const PointDetectorFootprint& footprint,
                                                     const PointDetectorCell& root) {
    using finite_tail::Range;
    const auto& matrix = footprint.chart_from_standard;
    const auto a = Range(matrix[0][0]), b = Range(matrix[0][1]);
    const auto c = Range(matrix[1][0]), d = Range(matrix[1][1]);
    const auto det = a * d - b * c;
    if (!det.Finite() || !(finite_tail::Abs(det).lo > 0.0)) return {};
    const auto x = Range(root.lower[0], root.upper[0]) - Range(footprint.centre[0]);
    const auto y = Range(root.lower[1], root.upper[1]) - Range(footprint.centre[1]);
    const double sign = det.lo > 0.0 ? 1.0 : -1.0;
    const auto divisor = finite_tail::Abs(det);
    const auto u = Range(sign) * (d * x - b * y) / divisor;
    const auto v = Range(sign) * (a * y - c * x) / divisor;
    if (!u.Finite() || !v.Finite()) return {};
    return PointDetectorCell{{u.lo, v.lo}, {u.hi, v.hi}};
}

struct OriginalBeamSupport {
    using Range = finite_tail::Range;
    PointDetectorCell bounds;
    std::array<Range, 2> offset{};
    std::array<std::array<Range, 2>, 2> inverse{};
    Range radius_squared{};
    bool has_inverse = false;

    bool Excludes(const PointDetectorCell& cell) const {
        if (FilmDisjoint(bounds, cell)) return true;
        if (!has_inverse) return false;
        const Range x(cell.lower[0], cell.upper[0]), y(cell.lower[1], cell.upper[1]);
        const Range u = offset[0] + (inverse[0][0] * x + inverse[0][1] * y);
        const Range v = offset[1] + (inverse[1][0] * x + inverse[1][1] * y);
        const Range distance_squared = finite_tail::Square(u) + finite_tail::Square(v);
        return distance_squared.Finite() && distance_squared.lo > radius_squared.hi;
    }
};

std::vector<OriginalBeamSupport> EncloseOriginalSupport(
    std::span<const PointDetectorFootprint> footprints, Coordinate centre, double scale,
    double root_error) {
    using finite_tail::Range;
    std::vector<OriginalBeamSupport> support;
    if (!finite_tail::RoundingEnvironment()) return support;
    support.reserve(footprints.size());
    const Range radius = Range(4.0) + Range(root_error);
    for (const auto& footprint : footprints) {
        OriginalBeamSupport beam;
        for (unsigned axis = 0; axis < 2; ++axis) {
            const auto& row = footprint.chart_from_standard[axis];
            // The largest coordinate of Mz on the original disk is the
            // support radius times the Euclidean norm of this row of M.
            const Range extent = radius * finite_tail::sqrt(finite_tail::Square(Range(row[0])) +
                                                            finite_tail::Square(Range(row[1])));
            const Range position = (Range(footprint.centre[axis]) - Range(centre[axis]) +
                                    Range(-extent.hi, extent.hi)) /
                                   Range(scale);
            if (!position.Finite()) return {};
            beam.bounds.lower[axis] = position.lo;
            beam.bounds.upper[axis] = position.hi;
        }
        // Precompute the outward map from the shared chart back to the
        // original Gaussian. Its disk excludes the corners of the AABB.
        const auto& matrix = footprint.chart_from_standard;
        const Range a(matrix[0][0]), b(matrix[0][1]), c(matrix[1][0]), d(matrix[1][1]);
        const Range determinant = a * d - b * c;
        const Range divisor = finite_tail::Abs(determinant);
        if (divisor.Finite() && divisor.lo > 0) {
            const Range factor = Range(determinant.lo > 0 ? 1.0 : -1.0) / divisor;
            const Range dx = Range(centre[0]) - Range(footprint.centre[0]);
            const Range dy = Range(centre[1]) - Range(footprint.centre[1]);
            const Range gain = factor * Range(scale);
            beam.offset = {factor * (d * dx - b * dy), factor * (a * dy - c * dx)};
            beam.inverse = {{{d * gain, (Range{} - b) * gain}, {(Range{} - c) * gain, a * gain}}};
            beam.radius_squared = finite_tail::Square(radius);
            beam.has_inverse = true;
        }
        support.push_back(beam);
    }
    return support;
}

std::optional<PointDetectorCandidates> QueryTransformedSources(
    const PointDetectorFootprint& footprint, const PointDetectorCell& cell,
    const PointDetectorCandidateQuery& query, std::size_t& remaining, PointDetectorQueryMode mode,
    const ContainingCandidates& containing) {
    const auto region = EncloseFilmCell(footprint, cell);
    if (!region) return {};
    auto sources =
        query(*region, remaining, mode, ContainedSources(footprint, *region, containing));
    if (!sources) return sources;
    if (sources->regular_roots) {
        if (sources->count > sources->regular_roots->size()) return {};
        for (auto& root : std::span(*sources->regular_roots).first(sources->count)) {
            const auto transformed = EncloseDetectorRoot(footprint, root);
            if (!transformed) {
                sources->regular_roots.reset();
                break;
            }
            root = *transformed;
        }
    }
    if (!sources->source_hull) return sources;
    const auto& hull = *sources->source_hull;
    const auto children = Cell{cell.lower, cell.upper, 0}.Children();
    // The shared chart is scaled, and an original Gaussian can be tilted.
    // Compare film rectangles after the transform to keep both cases closed.
    for (unsigned i = 0; i < children.size(); ++i) {
        const auto child = EncloseFilmCell(footprint, {children[i].lower, children[i].upper});
        if (!child) continue;
        for (unsigned axis = 0; axis < 2; ++axis)
            if (hull.upper[axis] < child->lower[axis] || child->upper[axis] < hull.lower[axis])
                sources->occupied_children &= ~(1U << i);
    }
    sources->source_hull = EncloseDetectorRoot(footprint, hull);
    return sources;
}

class Detector {
  public:
    Detector(const core::StarfieldSpatialIndex& catalogue, double brightness,
             const PointDetectorSampler& sampler, const std::function<bool()>& cancelled,
             const PointDetectorPolicy& policy, const PointDetectorProbeBatchSampler& sample_batch,
             const PointDetectorDarkCell& dark_cell, unsigned minimum_invisible_depth = 0,
             const ScalarCellBound* cell_bound = nullptr,
             const GroupedCellBound* grouped_cell_bound = nullptr,
             const DetectorCandidateQuery* candidate_query = nullptr,
             std::span<const OriginalBeamSupport> original_support = {},
             const TerminalProof* terminal_proof = nullptr)
        : catalogue_(catalogue),
          brightness_(brightness),
          sampler_(sampler),
          cancelled_(cancelled),
          policy_(policy),
          sample_batch_(sample_batch),
          dark_cell_(dark_cell),
          minimum_invisible_depth_(minimum_invisible_depth),
          cell_bound_(cell_bound),
          grouped_cell_bound_(grouped_cell_bound),
          candidate_query_(candidate_query),
          original_support_(original_support),
          terminal_proof_(terminal_proof) {}

    std::expected<PointDetectorResult, PointDetectorError> Run(
        SharedDiscovery* shared = nullptr, const Cell& support = Cell{{-4, -4}, {4, 4}, 0},
        std::size_t initial_probes = 0) {
        try {
            if (!sampler_ || !std::isfinite(brightness_) || brightness_ < 0 ||
                !ValidPolicy(policy_))
                Fail(PointDetectorFailure::InvalidInput);
            roots_.reserve(policy_.maximum_candidate_visits);
            ReserveProbeCache(initial_probes ? initial_probes : policy_.maximum_probes);
            CheckCancellation();
            auto result = Refine(support, Measure(support));
            if (result.bounded_omission) {
                using finite_tail::Range;
                for (unsigned channel = 0; channel < 3; ++channel) {
                    const Range allowance =
                        Range(policy_.absolute_rgb_error) +
                        Range(policy_.relative_rgb_error) * Range(result.rgb[channel]);
                    if (!allowance.Finite() || !(result.error[channel] <= allowance.lo)) {
                        stage_ = "omission_bound";
                        Fail(PointDetectorFailure::Unresolved);
                    }
                }
            }
            if (shared) {
                shared->images = std::move(result.images);
                shared->beam_omission = std::move(result.beam_omission);
                statistics_.reserved_cache_bytes +=
                    shared->images.capacity() * sizeof(std::size_t) +
                    shared->beam_omission.capacity() * sizeof(Rgb);
            }
            statistics_.roots = roots_.size();
            return PointDetectorResult{result.rgb, result.error, statistics_};
        } catch (PointDetectorFailure reason) {
            statistics_.roots = roots_.size();
            return std::unexpected(PointDetectorError{reason, statistics_, {}, {}, stage_});
        } catch (PointDetectorWorkLimit limit) {
            statistics_.roots = roots_.size();
            return std::unexpected(
                PointDetectorError{PointDetectorFailure::WorkLimit, statistics_, limit});
        } catch (const std::bad_alloc&) {
            statistics_.roots = roots_.size();
            return std::unexpected(PointDetectorError{PointDetectorFailure::WorkLimit, statistics_,
                                                      PointDetectorWorkLimit::Allocation});
        }
    }

    TracedImage Image(std::size_t index) const {
        const auto& root = roots_[index];
        const auto& previous = probes_[root.previous_probe];
        return {root.star,  root.z,         probes_[root.probe].value,
                previous.z, previous.value, root.uncertainty};
    }

  private:
    [[noreturn]] static void Fail(PointDetectorFailure reason) { throw reason; }
    void CheckCancellation() const {
        if (cancelled_ && cancelled_()) Fail(PointDetectorFailure::Cancelled);
    }
    std::size_t ReservedCacheBytes() const {
        return original_support_.size_bytes() + sizeof(searches_) +
               probes_.capacity() * sizeof(CachedProbe) + roots_.capacity() * sizeof(ImageRoot) +
               probe_slots_.capacity() * sizeof(std::size_t);
    }
    void ReserveProbeCache(std::size_t capacity) {
        const auto previous_probes = probes_.capacity();
        probes_.reserve(capacity);
        statistics_.reserved_cache_bytes =
            std::max(statistics_.reserved_cache_bytes,
                     ReservedCacheBytes() + previous_probes * sizeof(CachedProbe));
        const auto slots_needed =
            std::bit_ceil(2 * std::min(probes_.capacity(), policy_.maximum_probes));
        if (slots_needed <= probe_slots_.size()) return;
        std::vector<std::size_t> slots(slots_needed, kEmptyProbe);
        probe_slots_.swap(slots);
        statistics_.reserved_cache_bytes =
            std::max(statistics_.reserved_cache_bytes,
                     ReservedCacheBytes() + slots.capacity() * sizeof(std::size_t));
        // Rehash by index to keep roots and in-flight searches valid.
        for (std::size_t i = 0; i < probes_.size(); ++i) probe_slots_[ProbeSlot(probes_[i].z)] = i;
    }
    void PrepareProbes(std::size_t count) {
        if (count > policy_.maximum_probes - statistics_.probes)
            throw PointDetectorWorkLimit::Probes;
        const auto required = probes_.size() + count;
        if (required > probes_.capacity())
            ReserveProbeCache(
                std::min(policy_.maximum_probes, std::max(required, 2 * probes_.capacity())));
    }
    std::size_t ProbeSlot(const Coordinate& z) {
        const std::size_t mask = probe_slots_.size() - 1;
        std::size_t slot = CoordinateHash(z) & mask;
        while (probe_slots_[slot] != kEmptyProbe) {
            ++statistics_.probe_cache_comparisons;
            const auto index = probe_slots_[slot];
            if (probes_[index].z == z) return slot;
            slot = (slot + 1) & mask;
        }
        return slot;
    }
    std::size_t StoreProbe(Coordinate z, PointDetectorProbe value, std::size_t slot) {
        if (value.visible) {
            const double norm =
                std::hypot(value.direction[0], value.direction[1], value.direction[2]);
            if (!Positive(norm) || !Positive(value.camera_over_source_frequency) ||
                !std::isfinite(value.transmission) || value.transmission < 0 ||
                value.transmission > 1)
                Fail(PointDetectorFailure::Arithmetic);
            for (auto& component : value.direction) component /= norm;
            for (const auto& row : value.source_derivative)
                for (double component : row)
                    if (!std::isfinite(component)) Fail(PointDetectorFailure::Arithmetic);
        }
        probes_.push_back({z, value});
        probe_slots_[slot] = probes_.size() - 1;
        return probes_.size() - 1;
    }
    std::size_t Probe(Coordinate z) {
        CheckCancellation();
        ++statistics_.probe_requests;
        auto slot = ProbeSlot(z);
        if (probe_slots_[slot] != kEmptyProbe) return probe_slots_[slot];
        const auto slots_before = probe_slots_.size();
        PrepareProbes(1);
        if (slots_before != probe_slots_.size()) slot = ProbeSlot(z);
        auto value = sampler_(z);
        ++statistics_.probes;
        ++statistics_.probe_batches;
        statistics_.maximum_probe_batch = std::max<std::size_t>(1, statistics_.maximum_probe_batch);
        CheckCancellation();
        if (!value) Fail(value.error());
        statistics_.inner_attempts += value->inner_attempts;
        statistics_.tail_attempts += value->tail_attempts;
        return StoreProbe(z, *value, slot);
    }
    std::array<std::size_t, kPointDetectorProbeBatchSize> ProbeCell(
        const std::array<Coordinate, kPointDetectorProbeBatchSize>& coordinates) {
        std::array<std::size_t, kPointDetectorProbeBatchSize> indices{};
        if (!sample_batch_) {
            for (std::size_t i = 0; i < coordinates.size(); ++i) indices[i] = Probe(coordinates[i]);
            return indices;
        }
        CheckCancellation();
        std::array<Coordinate, kPointDetectorProbeBatchSize> missing{};
        std::array<std::size_t, kPointDetectorProbeBatchSize> pending{};
        pending.fill(kEmptyProbe);
        std::size_t count = 0;
        for (std::size_t i = 0; i < coordinates.size(); ++i) {
            ++statistics_.probe_requests;
            const auto slot = ProbeSlot(coordinates[i]);
            if (probe_slots_[slot] != kEmptyProbe) {
                indices[i] = probe_slots_[slot];
                continue;
            }
            const auto end = missing.begin() + count;
            const auto found = std::find(missing.begin(), end, coordinates[i]);
            pending[i] = static_cast<std::size_t>(found - missing.begin());
            if (found == end) missing[count++] = coordinates[i];
        }
        if (count == 0) return indices;
        PrepareProbes(count);
        auto values = sample_batch_(std::span(missing).first(count));
        statistics_.probes += count;
        ++statistics_.probe_batches;
        statistics_.maximum_probe_batch = std::max(statistics_.maximum_probe_batch, count);
        CheckCancellation();
        if (values.size() != count) Fail(PointDetectorFailure::InvalidInput);
        // All speculative independent work counts, even if one result failed.
        for (const auto& value : values)
            if (value) {
                statistics_.inner_attempts += value->inner_attempts;
                statistics_.tail_attempts += value->tail_attempts;
            }
        std::array<std::size_t, kPointDetectorProbeBatchSize> stored{};
        for (std::size_t i = 0; i < count; ++i) {
            if (!values[i]) Fail(values[i].error());
            stored[i] = StoreProbe(missing[i], *values[i], ProbeSlot(missing[i]));
        }
        for (std::size_t i = 0; i < coordinates.size(); ++i)
            if (pending[i] != kEmptyProbe) indices[i] = stored[pending[i]];
        return indices;
    }

    std::optional<std::size_t> ReusableImage(std::uint32_t star, const Cell& cell) const {
        for (std::size_t i = 0; i < roots_.size(); ++i)
            if (roots_[i].star == star && cell.Contains(roots_[i].z, roots_[i].uncertainty))
                return i;
        return std::nullopt;
    }
    struct ImageSearch {
        enum class Stage { Iteration, Trial, TrialAnswer, ValidationAnswer, Complete };
        std::uint32_t star = 0;
        Direction target{};
        Coordinate z{}, residual{}, delta{}, next{};
        std::size_t index = 0, answer = 0, newton_steps = 0;
        unsigned iteration = 0, backtrack = 0;
        double weight = 1, uncertainty = 0;
        Stage stage = Stage::Iteration;
        bool regular = true, unresolved = false, validated = false, awaiting = false;
        std::optional<std::size_t> reused;
        std::optional<PointDetectorFailure> failure;
    };
    ImageSearch StartImageSearch(std::uint32_t star, const Cell& cell, std::size_t seed,
                                 bool regular) const {
        const auto& entry = catalogue_.Stars()[star];
        ImageSearch state;
        state.star = star;
        state.target = {entry.direction_x, entry.direction_y, entry.direction_z};
        state.index = seed;
        state.z = probes_[seed].z;
        state.regular = regular;
        // Only the same catalogue ID can own a reusable image. Distinct
        // searches can determine their next ray independently.
        if (regular) state.reused = ReusableImage(star, cell);
        if (state.reused) state.stage = ImageSearch::Stage::Complete;
        return state;
    }
    std::optional<Coordinate> AdvanceImageSearch(ImageSearch& state, const Cell& cell,
                                                 double margin) {
        using Stage = ImageSearch::Stage;
        for (;;) {
            if (state.stage == Stage::Complete) return std::nullopt;
            if (state.stage == Stage::Iteration) {
                if (state.iteration == policy_.maximum_newton_steps) {
                    state.unresolved = true;
                    state.stage = Stage::Complete;
                    continue;
                }
                ++state.newton_steps;
                const auto& current = probes_[state.index].value;
                if (!current.visible) {
                    state.stage = Stage::Complete;
                    continue;
                }
                const auto residual = SkyOffset(current.direction, state.target);
                const auto delta =
                    residual ? Solve(current.source_derivative, *residual) : std::nullopt;
                if (!delta) {
                    state.unresolved = true;
                    state.stage = Stage::Complete;
                    continue;
                }
                state.residual = *residual;
                state.delta = *delta;
                const double error = std::hypot((*delta)[0], (*delta)[1]);
                if (error <= policy_.root_error) {
                    // Validation always traces the independently corrected
                    // image, including when it is an exact cache hit.
                    state.next = {state.z[0] + (*delta)[0], state.z[1] + (*delta)[1]};
                    if (!cell.Contains(state.next, margin)) {
                        state.stage = Stage::Complete;
                        continue;
                    }
                    state.stage = Stage::ValidationAnswer;
                    return state.next;
                }
                const Coordinate next{state.z[0] + (*delta)[0], state.z[1] + (*delta)[1]};
                if (state.regular && !cell.Contains(next, margin)) {
                    state.stage = Stage::Complete;
                    continue;
                }
                state.weight = 1;
                state.backtrack = 0;
                state.stage = Stage::Trial;
            }
            if (state.stage == Stage::Trial) {
                if (state.backtrack == 12) {
                    state.unresolved = true;
                    state.stage = Stage::Complete;
                    continue;
                }
                state.next = {state.z[0] + state.weight * state.delta[0],
                              state.z[1] + state.weight * state.delta[1]};
                if (cell.Contains(state.next, margin) && state.next != state.z) {
                    state.stage = Stage::TrialAnswer;
                    return state.next;
                }
                state.weight *= .5;
                ++state.backtrack;
                continue;
            }
            if (state.stage == Stage::TrialAnswer) {
                if (probes_[state.answer].value.visible) {
                    const auto candidate_residual =
                        SkyOffset(probes_[state.answer].value.direction, state.target);
                    if (candidate_residual &&
                        std::hypot((*candidate_residual)[0], (*candidate_residual)[1]) <
                            std::hypot(state.residual[0], state.residual[1])) {
                        state.z = state.next;
                        state.index = state.answer;
                        ++state.iteration;
                        state.stage = Stage::Iteration;
                        continue;
                    }
                }
                state.weight *= .5;
                ++state.backtrack;
                state.stage = Stage::Trial;
                continue;
            }
            if (state.stage == Stage::ValidationAnswer) {
                const auto& actual = probes_[state.answer].value;
                state.stage = Stage::Complete;
                if (!actual.visible) continue;
                const auto remainder = SkyOffset(actual.direction, state.target);
                const auto remaining =
                    remainder ? Solve(actual.source_derivative, *remainder) : std::nullopt;
                if (!remaining ||
                    std::hypot((*remaining)[0], (*remaining)[1]) > policy_.root_error) {
                    state.unresolved = true;
                    continue;
                }
                state.uncertainty = std::hypot((*remaining)[0], (*remaining)[1]) +
                                    32 * std::numeric_limits<double>::epsilon() *
                                        (1 + std::hypot(state.next[0], state.next[1]));
                state.validated = true;
            }
        }
    }
    std::optional<std::size_t> FinishImageSearch(ImageSearch& state, bool& unresolved) {
        unresolved = unresolved || state.unresolved;
        if (state.reused) return state.reused;
        if (!state.validated) return std::nullopt;
        // Registration is separate from ray evaluation so cohort completion
        // order cannot change root indices or subsequent RGB reduction order.
        for (std::size_t i = 0; i < roots_.size(); ++i) {
            if (roots_[i].star != state.star) continue;
            if (roots_[i].z == state.next) return i;
            if (std::hypot(roots_[i].z[0] - state.next[0], roots_[i].z[1] - state.next[1]) <=
                roots_[i].uncertainty + state.uncertainty) {
                if (state.regular) return i;
                unresolved = true;
                return std::nullopt;
            }
        }
        if (roots_.size() == policy_.maximum_candidate_visits)
            throw PointDetectorWorkLimit::ImageRoots;
        statistics_.maximum_root_coordinate_error =
            std::max(statistics_.maximum_root_coordinate_error, state.uncertainty);
        roots_.push_back({state.star, state.next, state.answer, state.uncertainty, state.index});
        return roots_.size() - 1;
    }
    struct SearchWork {
        PointDetectorStatistics& statistics;
        std::span<ImageSearch> searches;
        ~SearchWork() {
            // All actually executed Newton operations count, including
            // independent work discarded after another search fails.
            for (const auto& state : searches) statistics.newton_steps += state.newton_steps;
        }
    };
    std::optional<std::size_t> FindImage(std::uint32_t star, const Cell& cell, std::size_t seed,
                                         bool regular, double margin, bool& unresolved) {
        auto state = StartImageSearch(star, cell, seed, regular);
        const SearchWork work{statistics_, std::span(&state, 1)};
        while (const auto coordinate = AdvanceImageSearch(state, cell, margin))
            state.answer = Probe(*coordinate);
        return FinishImageSearch(state, unresolved);
    }

    template <class Accumulate>
    void FindImages(std::span<const std::uint32_t> stars, const Cell& cell, std::size_t seed,
                    double margin, bool& unresolved, const Accumulate& accumulate) {
        // Reserve the entire worst-case Newton/backtracking chain before any
        // independent root work. A tight or arbitrary unsigned step limit
        // retains the same scalar transition driver.
        const auto room = (policy_.maximum_probes - statistics_.probes) / stars.size();
        bool eligible = sample_batch_ && stars.size() > 1 && room > 0 &&
                        policy_.maximum_newton_steps <= (room - 1) / 12 &&
                        stars.size() <= policy_.maximum_candidate_visits - roots_.size();
        for (std::size_t i = 0; eligible && i < stars.size(); ++i)
            eligible = std::find(stars.begin(), stars.begin() + i, stars[i]) == stars.begin() + i;
        if (!eligible) {
            for (const auto star : stars)
                (void)accumulate(star, FindImage(star, cell, seed, true, margin, unresolved));
            return;
        }
        auto states = std::span(searches_).first(stars.size());
        for (std::size_t i = 0; i < stars.size(); ++i)
            states[i] = StartImageSearch(stars[i], cell, seed, true);
        const SearchWork work{statistics_, states};
        struct FailedProbe {
            Coordinate z;
            PointDetectorFailure reason;
        };
        // At most one newly failed coordinate per failed search. Keep its
        // answer available if an earlier search later requests that ray.
        std::array<FailedProbe, kPointDetectorProbeBatchSize> failed{};
        std::size_t failed_count = 0, completed = 0;
        while (completed < states.size()) {
            CheckCancellation();
            // A later row failure remains deferred while preceding searches
            // finish. No work beyond the first known failure is newly issued.
            std::size_t limit = states.size();
            for (std::size_t i = completed; i < limit; ++i) {
                auto& state = states[i];
                if (state.failure) {
                    limit = i;
                    break;
                }
                if (!state.awaiting)
                    if (const auto coordinate = AdvanceImageSearch(state, cell, margin))
                        state.awaiting = true;
            }
            // Root indices, error precedence through photometry, and RGB sums
            // follow catalogue order, regardless of which ray finished first.
            while (completed < states.size()) {
                auto& state = states[completed];
                if (state.failure) Fail(*state.failure);
                if (state.stage != ImageSearch::Stage::Complete) break;
                (void)accumulate(state.star, FinishImageSearch(state, unresolved));
                ++completed;
            }
            if (completed == states.size()) break;
            std::array<Coordinate, kPointDetectorProbeBatchSize> missing{};
            std::array<std::size_t, kPointDetectorProbeBatchSize> pending{};
            pending.fill(kEmptyProbe);
            std::size_t count = 0;
            for (std::size_t i = completed; i < limit; ++i) {
                auto& state = states[i];
                if (!state.awaiting) continue;
                ++statistics_.probe_requests;
                const auto slot = ProbeSlot(state.next);
                if (probe_slots_[slot] != kEmptyProbe) {
                    state.answer = probe_slots_[slot];
                    state.awaiting = false;
                    continue;
                }
                const auto error =
                    std::find_if(failed.begin(), failed.begin() + failed_count,
                                 [&](const auto& value) { return value.z == state.next; });
                if (error != failed.begin() + failed_count) {
                    state.failure = error->reason;
                    state.awaiting = false;
                    break;
                }
                const auto end = missing.begin() + count;
                const auto found = std::find(missing.begin(), end, state.next);
                pending[i] = static_cast<std::size_t>(found - missing.begin());
                if (found == end) missing[count++] = state.next;
            }
            if (count == 0) continue;
            PrepareProbes(count);
            auto values = sample_batch_(std::span(missing).first(count));
            statistics_.probes += count;
            ++statistics_.probe_batches;
            statistics_.maximum_probe_batch = std::max(statistics_.maximum_probe_batch, count);
            for (const auto& value : values)
                if (value) {
                    statistics_.inner_attempts += value->inner_attempts;
                    statistics_.tail_attempts += value->tail_attempts;
                }
            CheckCancellation();
            const bool shape_valid = values.size() == count;
            std::array<std::expected<std::size_t, PointDetectorFailure>,
                       kPointDetectorProbeBatchSize>
                answers{};
            for (std::size_t i = 0; i < count; ++i) {
                if (!shape_valid)
                    answers[i] = std::unexpected(PointDetectorFailure::InvalidInput);
                else if (!values[i])
                    answers[i] = std::unexpected(values[i].error());
                else {
                    try {
                        // Exact-coordinate deduplication normalizes each
                        // successful physical answer once, through StoreProbe.
                        answers[i] = StoreProbe(missing[i], *values[i], ProbeSlot(missing[i]));
                    } catch (PointDetectorFailure reason) {
                        answers[i] = std::unexpected(reason);
                    }
                }
                if (!answers[i]) failed[failed_count++] = {missing[i], answers[i].error()};
            }
            for (std::size_t i = completed; i < limit; ++i) {
                if (pending[i] == kEmptyProbe) continue;
                auto& state = states[i];
                const auto& answer = answers[pending[i]];
                state.awaiting = false;
                if (answer)
                    state.answer = *answer;
                else
                    state.failure = answer.error();
            }
        }
    }

    void AccumulateImage(const Cell& cell, std::uint32_t star, std::size_t image, Estimate& result,
                         bool& unresolved, bool certified = false) {
        const auto& root = roots_[image];
        const auto& point = probes_[root.probe].value;
        if (certified) {
            const double radius = std::hypot(root.z[0], root.z[1]);
            const double rounding = 8 * std::numeric_limits<double>::epsilon() * radius;
            if (std::abs(radius - 4.0) <= root.uncertainty + rounding) {
                unresolved = true;
                return;
            }
            if (radius > 4.0) return;
        }
        const auto measure =
            [&](const Matrix& derivative) -> std::optional<std::pair<double, double>> {
            if (certified) {
                // Certified ownership supplies the catalogue lookup and
                // cell restriction. Evaluate the original point response
                // without approximating the whole cell by a sky ellipse.
                constexpr Matrix identity{{{1.0, 0.0}, {0.0, 1.0}}};
                const auto response =
                    core::MakePointImageResponse(derivative, identity, policy_.geometry_error);
                if (!response) return {};
                const auto density = response->DensityAtOriginalRoot(root.z);
                if (!density) Fail(PointDetectorFailure::Arithmetic);
                return std::pair{*density, response->arithmetic_area_bound};
            }
            const auto response = core::MakeRestrictedAffinePointResponse(
                derivative, cell.lower, cell.upper, policy_.geometry_error);
            if (!response) return {};
            const auto density = response->DensityAtOriginalRoot(root.z);
            if (!density) Fail(PointDetectorFailure::Arithmetic);
            return std::pair{*density, response->query.arithmetic_area_bound};
        };
        const auto response = measure(point.source_derivative);
        if (!response) {
            unresolved = true;
            return;
        }
        const auto [density, arithmetic_area_bound] = *response;
        if (density == 0) return;
        const auto& entry = catalogue_.Stars()[star];
        const auto rgb = core::spectral::TransferPointSourceBand(
            entry.temperature_K, point.camera_over_source_frequency,
            static_cast<double>(entry.Intensity()) * brightness_, density);
        if (!rgb) Fail(PointDetectorFailure::Arithmetic);
        const auto& previous = probes_[root.previous_probe];
        const double correction = std::hypot(previous.z[0] - root.z[0], previous.z[1] - root.z[1]);
        Rgb prior_rgb{};
        if (correction > 0) {
            const auto prior_response = measure(previous.value.source_derivative);
            if (!prior_response) {
                unresolved = true;
                return;
            }
            const auto transferred = core::spectral::TransferPointSourceBand(
                entry.temperature_K, previous.value.camera_over_source_frequency,
                static_cast<double>(entry.Intensity()) * brightness_, prior_response->first);
            if (!transferred) Fail(PointDetectorFailure::Arithmetic);
            for (int channel = 0; channel < 3; ++channel)
                prior_rgb[channel] = (*transferred)[channel] * previous.value.transmission;
        }
        result.images.push_back(image);
        for (int channel = 0; channel < 3; ++channel) {
            const double contribution = (*rgb)[channel] * point.transmission;
            result.rgb[channel] += contribution;
            // Estimate root-location, local transfer and represented
            // response errors separately from level differences.
            const double smooth_error = correction > 0
                                            ? 2 * std::abs(contribution - prior_rgb[channel]) *
                                                  root.uncertainty / correction
                                            : 0;
            const double weight_error =
                std::expm1(4 * root.uncertainty + .5 * root.uncertainty * root.uncertainty);
            result.error[channel] +=
                smooth_error + contribution * (weight_error + arithmetic_area_bound +
                                               128 * std::numeric_limits<double>::epsilon());
            if (!std::isfinite(result.rgb[channel]) || !std::isfinite(result.error[channel]))
                Fail(PointDetectorFailure::Arithmetic);
        }
        return;
    }

    bool AccumulateCertified(const Cell& cell, const CertifiedImage& certificate,
                             Estimate& result) {
        using finite_tail::Range;
        bool interior = true;
        for (unsigned axis = 0; axis < 2; ++axis) {
            const Range root(certificate.root.lower[axis], certificate.root.upper[axis]);
            if (!root.Finite()) return false;
            interior &= cell.lower[axis] < root.lo && root.hi < cell.upper[axis];
        }
        // A root shared by child edges retains the ordinary ownership checks.
        if (!interior || certificate.source >= catalogue_.Stars().size()) return false;
        const auto enclosed_error = [&](const Coordinate& coordinate) {
            const Range x =
                Range(certificate.root.lower[0], certificate.root.upper[0]) - Range(coordinate[0]);
            const Range y =
                Range(certificate.root.lower[1], certificate.root.upper[1]) - Range(coordinate[1]);
            const Range total = finite_tail::Square(x) + finite_tail::Square(y);
            if (!total.Finite()) return std::numeric_limits<double>::infinity();
            return finite_tail::Widen(0.0, std::sqrt(total.hi)).hi;
        };
        const auto reconcile = [&](std::size_t image) {
            auto& cached = roots_[image];
            const double error = std::max(cached.uncertainty, enclosed_error(cached.z));
            if (!(error <= policy_.root_error)) return false;
            // A cached position and its full error ball must belong to this
            // same cell before its bound can be enlarged. A sibling could
            // otherwise have measured it with the old bound.
            for (unsigned axis = 0; axis < 2; ++axis) {
                const Range location = Range(cached.z[axis]) + Range(-error, error);
                if (!(cell.lower[axis] < location.lo && location.hi < cell.upper[axis]))
                    return false;
            }
            cached.uncertainty = error;
            statistics_.maximum_root_coordinate_error =
                std::max(statistics_.maximum_root_coordinate_error, error);
            return true;
        };
        auto image = ReusableImage(certificate.source, cell);
        if (image && !reconcile(*image)) return false;
        if (!image) {
            const Coordinate seed{
                std::midpoint(certificate.root.lower[0], certificate.root.upper[0]),
                std::midpoint(certificate.root.lower[1], certificate.root.upper[1])};
            if (policy_.maximum_probes - statistics_.probes < 2 ||
                enclosed_error(seed) >= policy_.root_error)
                return false;
            auto state = StartImageSearch(certificate.source, cell, Probe(seed), true);
            const SearchWork work{statistics_, std::span(&state, 1)};
            const auto corrected = AdvanceImageSearch(state, cell, 0.0);
            if (!corrected || state.stage != ImageSearch::Stage::ValidationAnswer) return false;
            state.answer = Probe(*corrected);
            (void)AdvanceImageSearch(state, cell, 0.0);
            if (!state.validated) return false;
            state.uncertainty = std::max(state.uncertainty, enclosed_error(*corrected));
            if (state.uncertainty > policy_.root_error) return false;
            bool unresolved = false;
            image = FinishImageSearch(state, unresolved);
            if (!image || unresolved || !reconcile(*image)) return false;
        }
        bool unresolved = false;
        AccumulateImage(cell, certificate.source, *image, result, unresolved, true);
        return !unresolved;
    }

    bool MeasureCertified(const Cell& cell, const CertifiedImages& certificates, Estimate& result) {
        Estimate estimate;
        estimate.certificates.emplace();
        auto& contained = *estimate.certificates;
        for (const auto& certificate : certificates.Values()) {
            for (unsigned axis = 0; axis < 2; ++axis)
                if (!finite_tail::Range(certificate.root.lower[axis], certificate.root.upper[axis])
                         .Finite())
                    return false;
            if (FilmDisjoint({cell.lower, cell.upper}, certificate.root)) continue;
            auto owner = cell;
            for (const auto& other : certificates.Values()) {
                if (&other == &certificate || other.source != certificate.source) continue;
                // The root cache is keyed by source and region. Separate
                // different images of the same source before reusing a root.
                bool separated = false;
                for (unsigned axis = 0; axis < 2 && !separated; ++axis) {
                    if (certificate.root.upper[axis] < other.root.lower[axis]) {
                        owner.upper[axis] = std::min(
                            owner.upper[axis],
                            std::midpoint(certificate.root.upper[axis], other.root.lower[axis]));
                        separated = true;
                    } else if (other.root.upper[axis] < certificate.root.lower[axis]) {
                        owner.lower[axis] = std::max(
                            owner.lower[axis],
                            std::midpoint(other.root.upper[axis], certificate.root.lower[axis]));
                        separated = true;
                    }
                }
                if (!separated) return false;
            }
            if (!AccumulateCertified(owner, certificate, estimate)) return false;
            contained.images[contained.count++] = certificate;
        }
        estimate.certified_dark = contained.count == 0;
        std::sort(estimate.images.begin(), estimate.images.end());
        result = std::move(estimate);
        return true;
    }

    std::optional<Estimate> TryTerminalProof(const Cell& cell,
                                             const ContainingCandidates& containing,
                                             bool root_already_screened = false) {
        const auto prove = [&](TerminalProofMode mode) {
            return QueryCatalogueBound([&](std::size_t& remaining) {
                return (*terminal_proof_)(cell.lower, cell.upper, remaining, containing,
                                          root_already_screened, mode);
            });
        };
        const auto accept_bound = [](std::vector<Rgb> beam_omission) {
            Estimate estimate;
            estimate.certified_dark = beam_omission.empty();
            // A positive bound closes this leaf, but cannot establish
            // agreement between two discovery-Gaussian image estimates.
            estimate.regular = estimate.certified_dark;
            estimate.beam_omission = std::move(beam_omission);
            return estimate;
        };
        auto proof = prove(TerminalProofMode::CatalogueThenBounds);
        if (!proof) return {};
        if (!proof->beam_omission.empty()) return accept_bound(std::move(proof->beam_omission));
        Estimate result;
        if (MeasureCertified(cell, proof->images, result) && WithinCellAllowance(cell, result))
            return result;
        // A failed physical response does not rule out a separate proof
        // that bounds the contribution to every original footprint.
        if (proof->images.count != 0) {
            auto bound = prove(TerminalProofMode::BeamBoundsOnly);
            if (bound) return accept_bound(std::move(bound->beam_omission));
        }
        return {};
    }

    bool OutsideOriginalSupport(const PointDetectorCell& cell) const {
        return !original_support_.empty() &&
               std::ranges::all_of(original_support_, [&](const OriginalBeamSupport& support) {
                   return support.Excludes(cell);
               });
    }

    Estimate Measure(const Cell& cell, const std::optional<CertifiedImages>& inherited = {},
                     const ContainingCandidates& containing = {}) {
        Estimate result;
        if (!cell.IntersectsSupport()) {
            result.certified_dark = true;
            return result;
        }
        if (OutsideOriginalSupport({cell.lower, cell.upper})) {
            CheckCancellation();
            ++statistics_.outside_original_support;
            result.certified_dark = true;
            return result;
        }
        if (++statistics_.cells > policy_.maximum_cells) throw PointDetectorWorkLimit::Cells;
        CheckCancellation();
        if (inherited && MeasureCertified(cell, *inherited, result)) return result;
        if (dark_cell_) {
            const bool certified = dark_cell_(cell.lower, cell.upper, 0);
            CheckCancellation();
            if (certified) {
                result.certified_dark = true;
                return result;
            }
        }
        // The parent estimate cannot enter convergence below the required
        // depth. Save the probes for the children that can own radiance.
        if (cell_bound_ && cell.depth < policy_.minimum_depth) {
            result.regular = false;
            return result;
        }
        result.containing_sources = containing;
        // Near the last split, a tight catalogue proof can settle the
        // rectangle before the shared detector traces its full stencil.
        const bool tighten = terminal_proof_ && cell.depth + 2 == policy_.maximum_depth;
        const bool may_subdivide = terminal_proof_ && cell.depth + 3 == policy_.maximum_depth;
        const bool terminal_discovery = terminal_proof_ && cell.depth + 1 == policy_.maximum_depth;
        auto mode = PointDetectorQueryMode::Discovery;
        if (tighten) mode = PointDetectorQueryMode::TightDiscovery;
        if (may_subdivide) mode = PointDetectorQueryMode::RefiningDiscovery;
        if (terminal_discovery) mode = PointDetectorQueryMode::TerminalDiscovery;
        auto certified_sources =
            candidate_query_ ? QueryCatalogueBound([&](std::size_t& remaining) {
                return (*candidate_query_)({cell.lower, cell.upper}, remaining, mode, containing);
            })
                             : std::nullopt;
        if (certified_sources && certified_sources->count > certified_sources->indices.size())
            Fail(PointDetectorFailure::InvalidInput);
        bool root_already_screened = false;
        if (certified_sources && certified_sources->subdivide) {
            if (may_subdivide) {
                result.regular = false;
                return result;
            }
            if (!terminal_discovery) Fail(PointDetectorFailure::InvalidInput);
            root_already_screened = true;
            certified_sources.reset();
        }
        if (certified_sources && certified_sources->count == 0) {
            result.certified_dark = true;
            return result;
        }
        if (certified_sources) {
            // The cell can overlap a beam while every possible image
            // lies beyond the original Gaussian disks.
            if (certified_sources->source_hull &&
                OutsideOriginalSupport(*certified_sources->source_hull)) {
                ++statistics_.outside_original_support;
                result.certified_dark = true;
                return result;
            }
            if (certified_sources->regular_roots &&
                certified_sources->count <= kPointDetectorRegularImageCapacity) {
                CertifiedImages certificates;
                certificates.count = certified_sources->count;
                for (std::size_t i = 0; i < certificates.count; ++i)
                    certificates.images[i] = {certified_sources->indices[i],
                                              (*certified_sources->regular_roots)[i]};
                if (MeasureCertified(cell, certificates, result)) return result;
            }
            result.containing_sources = {
                {cell.lower, cell.upper}, certified_sources->indices, certified_sources->count};
            result.occupied_children = certified_sources->occupied_children;
            if (result.occupied_children == 0) {
                result.certified_dark = true;
                return result;
            }
            if (cell.depth + 3 <= policy_.maximum_depth &&
                std::popcount(result.occupied_children) <= 2) {
                result.regular = false;
                return result;
            }
        }
        // At the final two levels a conclusive proof can avoid both the
        // physical stencil and further subdivision.
        if (terminal_proof_ && cell.depth + 1 >= policy_.maximum_depth) {
            if (auto proof =
                    TryTerminalProof(cell, result.containing_sources, root_already_screened))
                return std::move(*proof);
            result.terminal_proof_attempted = true;
        }
        const auto centre = cell.Centre();
        const double half = cell.Width() * .5;
        std::array<Coordinate, kPointDetectorProbeBatchSize> coordinates{};
        std::size_t count = 0;
        coordinates[count++] = centre;
        for (int y = -1; y <= 1; ++y)
            for (int x = -1; x <= 1; ++x)
                if (x != 0 || y != 0)
                    coordinates[count++] = {centre[0] + x * half, centre[1] + y * half};
        // Staggered positions are not the quadtree's next-level corners.
        for (const Coordinate shift : {Coordinate{-.37, -.61}, Coordinate{.61, -.37},
                                       Coordinate{.37, .61}, Coordinate{-.61, .37}})
            coordinates[count++] = {centre[0] + shift[0] * half, centre[1] + shift[1] * half};
        const auto nodes = ProbeCell(coordinates);
        const auto seed = std::find_if(nodes.begin(), nodes.end(), [&](std::size_t i) {
            return probes_[i].value.visible &&
                   Solve(probes_[i].value.source_derivative, {1, 0}).has_value();
        });
        result.has_hidden_probe = std::any_of(
            nodes.begin(), nodes.end(), [&](std::size_t i) { return !probes_[i].value.visible; });
        if (seed == nodes.end()) {
            result.regular = !certified_sources &&
                             std::none_of(nodes.begin(), nodes.end(),
                                          [&](std::size_t i) { return probes_[i].value.visible; });
            return result;
        }
        // Catalogue traversal can grow the probe cache while searching roots.
        const auto anchor = probes_[*seed];
        double residual_bound = 0;
        Coordinate residual_by_axis{};
        Coordinate source_residual{};
        Coordinate source_reach{};
        bool mixed = false;
        const auto& matrix = anchor.value.source_derivative;
        const double parity = std::fma(matrix[0][0], matrix[1][1], -matrix[0][1] * matrix[1][0]);
        for (auto i : nodes) {
            const auto& other = probes_[i];
            if (!other.value.visible) {
                mixed = true;
                continue;
            }
            const auto offset = SkyOffset(anchor.value.direction, other.value.direction);
            if (offset) {
                for (int axis = 0; axis < 2; ++axis) {
                    const double predicted = matrix[axis][0] * (other.z[0] - anchor.z[0]) +
                                             matrix[axis][1] * (other.z[1] - anchor.z[1]);
                    source_residual[axis] =
                        std::max(source_residual[axis], std::abs((*offset)[axis] - predicted));
                }
            }
            const auto inferred = offset ? Solve(matrix, *offset) : std::nullopt;
            if (!inferred) {
                result.regular = false;
                continue;
            }
            const double error = std::hypot((*inferred)[0] - (other.z[0] - anchor.z[0]),
                                            (*inferred)[1] - (other.z[1] - anchor.z[1]));
            for (int axis = 0; axis < 2; ++axis)
                residual_by_axis[axis] =
                    std::max(residual_by_axis[axis],
                             std::abs((*inferred)[axis] - (other.z[axis] - anchor.z[axis])));
            residual_bound = std::max(residual_bound, error);
            const auto& b = other.value.source_derivative;
            const double other_parity = std::fma(b[0][0], b[1][1], -b[0][1] * b[1][0]);
            // Curvature controls branch discovery and its query padding. Flux
            // uses the retraced image and its local derivative, so it does not
            // inherit this affine approximation's residual as a radiance error.
            if (!(parity * other_parity > 0) ||
                error > policy_.maximum_linearization_residual * cell.Width())
                result.regular = false;
        }
        // Visibility discontinuities require extra spatial sampling. Actual
        // image rays decide transmission; the centre cannot mask the support.
        if (mixed && cell.depth < policy_.minimum_depth + 2) {
            // This cell cannot be admitted regardless of its catalogue sum.
            // Refine visibility before spending visits on its broad query;
            // only represented descendant estimates can own radiance.
            result.regular = false;
            return result;
        }
        // Refinement can decide an irregular coarse chart on smaller cells.
        // Avoid speculative catalogue roots while that subdivision remains.
        if (cell_bound_ && !result.regular && cell.depth + 2 <= policy_.maximum_depth)
            return result;
        double reach = 0;
        for (auto i : nodes) {
            if (!probes_[i].value.visible) continue;
            const auto& b = probes_[i].value.source_derivative;
            reach = std::max(reach, std::hypot(b[0][0], b[0][1]) + std::hypot(b[1][0], b[1][1]));
        }
        // Keep the two source directions separate near a fold. Inverting an
        // almost singular map can make a distant catalogue point appear to
        // need arbitrarily deep film refinement. The forward map still has a
        // small, measured range in its critical direction. Express every node
        // in the anchor's sky chart so tangent-basis switches cannot mix axes.
        for (auto i : nodes) {
            if (!probes_[i].value.visible) continue;
            const auto offset = SkyOffset(anchor.value.direction, probes_[i].value.direction);
            if (!offset) continue;
            for (int axis = 0; axis < 2; ++axis)
                source_reach[axis] = std::max(source_reach[axis], std::abs((*offset)[axis]));
        }
        for (int axis = 0; axis < 2; ++axis)
            source_reach[axis] += 2 * source_residual[axis] +
                                  policy_.root_error * std::hypot(matrix[axis][0], matrix[axis][1]);
        double query_radius = reach * (2 * cell.Width() + residual_bound);
        if (cell_bound_ && mixed && query_radius >= std::numbers::pi) {
            // Across the Kerr shadow a large derivative can turn the
            // tangent-plane estimate into a whole-sky search. Route it
            // to refinement without searching that envelope.
            result.regular = false;
            result.whole_sky_query = true;
            return result;
        }
        if (!mixed) {
            // The exact same rectangular forward-range predicate below
            // already rejects everything outside this circumscribed disk.
            // Apply that bound to the index query as well, without dropping
            // a candidate which could pass the existing predicate.
            query_radius =
                std::min(query_radius, std::nextafter(std::hypot(source_reach[0], source_reach[1]),
                                                      std::numeric_limits<double>::infinity()));
        }
        const float query_sigma = std::nextafter(
            static_cast<float>(query_radius * .25 + 8 * std::numeric_limits<float>::epsilon()),
            std::numeric_limits<float>::infinity());
        bool unresolved = false;
        bool has_candidate = false;
        const auto& n = anchor.value.direction;
        const double image_margin = 2 * residual_bound + policy_.root_error;
        const auto accumulate = [&](std::uint32_t star, std::optional<std::size_t> image) {
            if (image) AccumulateImage(cell, star, *image, result, unresolved);
            return true;
        };
        std::array<std::uint32_t, kPointDetectorProbeBatchSize> pending{};
        std::size_t pending_count = 0;
        const bool refine_dense_cell =
            minimum_invisible_depth_ != 0 && dark_cell_ && cell.depth + 2 <= policy_.maximum_depth;
        const auto flush = [&] {
            std::size_t completed = 0;
            while (completed < pending_count) {
                const auto remaining = policy_.maximum_probes - statistics_.probes;
                // The shared-discovery budget can be smaller than a full
                // cohort's reservation. Keep its original bound and use the
                // largest affordable prefix, checking before multiplication.
                const std::size_t affordable =
                    remaining != 0 && policy_.maximum_newton_steps <= (remaining - 1) / 12
                        ? remaining / (std::size_t{12} * policy_.maximum_newton_steps + 1)
                        : 1;
                const auto count =
                    std::min(pending_count - completed, std::max(std::size_t{1}, affordable));
                FindImages(std::span(pending).subspan(completed, count), cell, *seed, image_margin,
                           unresolved, accumulate);
                completed += count;
            }
            pending_count = 0;
        };
        const auto offer = [&](std::uint32_t star) {
            has_candidate = true;
            // An irregular cell only needs an existence witness before
            // subdivision; further catalogue visits cannot change its estimate.
            if (!result.regular) return false;
            if (!sample_batch_)
                return accumulate(star,
                                  FindImage(star, cell, *seed, true, image_margin, unresolved));
            if (refine_dense_cell && pending_count == pending.size()) {
                // Subdivide before spending root probes on a broad cell.
                pending_count = 0;
                result.regular = false;
                return false;
            }
            pending[pending_count++] = star;
            if (!refine_dense_cell && pending_count == pending.size()) flush();
            return true;
        };
        if (certified_sources) {
            // The continuous sky enclosure already performed and accounted
            // for the whole query. Keep its candidates through the existing
            // stencil, root correction and physical response checks.
            for (const auto star :
                 std::span(certified_sources->indices).first(certified_sources->count)) {
                if (star >= catalogue_.Size()) Fail(PointDetectorFailure::InvalidInput);
                if (!offer(star)) break;
            }
        } else
            catalogue_.ForEachCandidateWhile(
                static_cast<float>(n[0]), static_cast<float>(n[1]), static_cast<float>(n[2]),
                query_sigma,
                CandidateCellFilter(n, matrix, anchor.z,
                                    {2 * residual_by_axis[0] + policy_.root_error,
                                     2 * residual_by_axis[1] + policy_.root_error},
                                    cell, query_radius, mixed, source_reach),
                [&](std::uint32_t star) {
                    if (statistics_.candidate_visits == policy_.maximum_candidate_visits) {
                        flush();
                        throw PointDetectorWorkLimit::CandidateVisits;
                    }
                    ++statistics_.candidate_visits;
                    CheckCancellation();
                    const auto& candidate = catalogue_.Stars()[star];
                    const auto separation = core::relativity::MeasureCelestialSeparation(
                        n, Direction{candidate.direction_x, candidate.direction_y,
                                     candidate.direction_z});
                    if (separation.angle > query_radius) return true;
                    const auto offset =
                        SkyOffset(n, Direction{candidate.direction_x, candidate.direction_y,
                                               candidate.direction_z});
                    const auto predicted = offset ? Solve(matrix, *offset) : std::nullopt;
                    if (!mixed && offset &&
                        (std::abs((*offset)[0]) > source_reach[0] ||
                         std::abs((*offset)[1]) > source_reach[1]))
                        return true;
                    if (predicted) {
                        for (int axis = 0; axis < 2; ++axis) {
                            const double value = anchor.z[axis] + (*predicted)[axis];
                            const double margin = 2 * residual_by_axis[axis] + policy_.root_error;
                            if (value < cell.lower[axis] - margin ||
                                value > cell.upper[axis] + margin)
                                return true;
                        }
                    }
                    return offer(star);
                });
        flush();
        result.regular = !unresolved && (result.regular || !has_candidate);
        std::sort(result.images.begin(), result.images.end());
        return result;
    }

    static Estimate Sum(const std::array<Estimate, 4>& children) {
        using finite_tail::Range;
        Estimate result;
        result.certified_dark = true;
        for (const auto& child : children) {
            result.certified_dark = result.certified_dark && child.certified_dark;
            result.regular = result.regular && child.regular;
            result.has_hidden_probe = result.has_hidden_probe || child.has_hidden_probe;
            result.images.insert(result.images.end(), child.images.begin(), child.images.end());
            result.bounded_omission = result.bounded_omission || child.bounded_omission;
            AccumulateBeamOmissions(result.beam_omission, child.beam_omission);
            for (int channel = 0; channel < 3; ++channel) {
                result.rgb[channel] += child.rgb[channel];
                result.error[channel] =
                    result.bounded_omission && child.error[channel] > 0.0
                        ? (Range(result.error[channel]) + Range(child.error[channel])).hi
                        : result.error[channel] + child.error[channel];
            }
        }
        std::sort(result.images.begin(), result.images.end());
        return result;
    }
    bool WithinCellAllowance(const Cell& cell, const Estimate& estimate) const {
        // A LOWER Gaussian-mass bound allocates no more than the original
        // packet allowance across disjoint leaves. Boundary cells retain the
        // relative allowance; they do not gain a fresh absolute allowance.
        const double far_radius =
            std::hypot(std::max(std::abs(cell.lower[0]), std::abs(cell.upper[0])),
                       std::max(std::abs(cell.lower[1]), std::abs(cell.upper[1])));
        const double mass_bound = far_radius <= 4 ? cell.Width() * cell.Width() *
                                                        std::exp(-.5 * far_radius * far_radius) /
                                                        (2 * std::numbers::pi * -std::expm1(-8.0))
                                                  : 0;
        for (int channel = 0; channel < 3; ++channel)
            if (estimate.error[channel] > policy_.absolute_rgb_error * mass_bound +
                                              policy_.relative_rgb_error * estimate.rgb[channel])
                return false;
        return true;
    }
    bool Agrees(const Cell& cell, const Estimate& coarse, Estimate& fine) const {
        if (!coarse.regular || !fine.regular || coarse.images != fine.images) return false;
        for (int channel = 0; channel < 3; ++channel)
            fine.error[channel] =
                std::max(fine.error[channel], std::abs(fine.rgb[channel] - coarse.rgb[channel]));
        return WithinCellAllowance(cell, fine);
    }
    bool AcceptCertifiedCell(const Cell& cell, const Estimate& estimate) const {
        // A complete image list with verified physical response and error
        // can close its region at the required sampling depth.
        return estimate.certificates && cell.depth >= policy_.minimum_depth &&
               WithinCellAllowance(cell, estimate);
    }
    template <class Bound>
    auto QueryCatalogueBound(const Bound& bound_cell)
        -> decltype(bound_cell(std::declval<std::size_t&>())) {
        const auto available = policy_.maximum_candidate_visits - statistics_.candidate_visits;
        auto remaining = available;
        const auto bound = bound_cell(remaining);
        if (remaining > available) Fail(PointDetectorFailure::Arithmetic);
        statistics_.candidate_visits += available - remaining;
        CheckCancellation();
        return bound;
    }

    template <class Bound>
    std::optional<Estimate> BoundOmission(const Bound& bound_cell) {
        const auto bound = QueryCatalogueBound(bound_cell);
        if (!bound || !std::ranges::all_of(*bound, [&](double error) {
                return std::isfinite(error) && error >= 0.0 && error <= policy_.absolute_rgb_error;
            }))
            return {};
        Estimate result;
        result.error = *bound;
        result.bounded_omission = true;
        return result;
    }

    unsigned BoundSiblingCells(const std::array<Cell, 4>& children,
                               std::array<Estimate, 4>& estimates) {
        if (!grouped_cell_bound_ || children.front().depth + 1 < policy_.maximum_depth) return 0;
        const bool terminal = children.front().depth == policy_.maximum_depth;
        std::array<PointDetectorCell, 4> group;
        unsigned mask = 0;
        std::size_t count = 0;
        for (unsigned i = 0; i < children.size(); ++i) {
            if (estimates[i].certified_dark || !children[i].IntersectsSupport() ||
                (!terminal && !estimates[i].whole_sky_query))
                continue;
            group[count++] = {children[i].lower, children[i].upper};
            mask |= 1U << i;
        }
        if (count < 2) return 0;

        auto bound = BoundOmission([&](std::size_t& remaining) {
            return (*grouped_cell_bound_)(std::span(group).first(count), remaining);
        });
        if (!bound) return 0;
        for (unsigned i = 0; i < children.size(); ++i)
            if (mask & (1U << i)) estimates[i] = {};
        estimates[std::countr_zero(mask)] = std::move(*bound);
        return mask;
    }

    std::array<Estimate, 4> MeasureChildren(const std::array<Cell, 4>& children,
                                            const Estimate& parent) {
        std::array<Estimate, 4> estimates;
        for (unsigned i = 0; i < children.size(); ++i) {
            CheckCancellation();
            const auto& child = children[i];
            // The parent proof already accounts for these disjoint areas.
            // Only surviving regions enter the cell evaluator and its ledger.
            if ((parent.occupied_children & (1U << i)) == 0 ||
                (parent.certificates &&
                 std::ranges::all_of(parent.certificates->Values(), [&](const auto& image) {
                     return FilmDisjoint({child.lower, child.upper}, image.root);
                 }))) {
                estimates[i].certified_dark = true;
                continue;
            }
            estimates[i] = Measure(child, parent.certificates, parent.containing_sources);
        }
        return estimates;
    }

    using ChildEstimates = std::array<Estimate, 4>;

    Estimate Refine(const Cell& cell, const Estimate& coarse,
                    std::unique_ptr<ChildEstimates> measured_children = {}) {
        CheckCancellation();
        if (coarse.certified_dark || !coarse.beam_omission.empty() || !cell.IntersectsSupport())
            return coarse;
        if (AcceptCertifiedCell(cell, coarse)) return coarse;
        const bool terminal = cell.depth >= policy_.maximum_depth;
        if (terminal && dark_cell_ && coarse.has_hidden_probe) {
            // Refine the enclosure, without requesting a deeper detector
            // sample or extending any of the detector's work limits.
            const bool certified = dark_cell_(cell.lower, cell.upper, 4);
            CheckCancellation();
            if (certified) {
                Estimate result;
                result.certified_dark = true;
                return result;
            }
        }
        if (terminal && terminal_proof_) {
            if (!coarse.terminal_proof_attempted)
                if (auto result = TryTerminalProof(cell, coarse.containing_sources))
                    return std::move(*result);
        }
        // At the last split a whole-sky cell can use a single continuous
        // proof for its four children. Its full error is still charged to
        // this original Gaussian, and an inconclusive proof spends visits.
        const bool last_whole_sky_split =
            coarse.whole_sky_query && cell.depth + 1 == policy_.maximum_depth;
        // Visible probes can agree on visibility while the terminal cell's
        // flux is still unresolved. The continuous bound can cover either case.
        if (cell_bound_ && (terminal || last_whole_sky_split)) {
            if (auto bound = BoundOmission([&](std::size_t& remaining) {
                    return (*cell_bound_)(cell.lower, cell.upper, remaining);
                }))
                return std::move(*bound);
        }
        if (terminal) {
            stage_ = "terminal_cell";
            Fail(PointDetectorFailure::Unresolved);
        }
        // A complete proof of the parent also covers its final four children.
        // An inconclusive proof leaves subdivision and its remaining budget in charge.
        if (terminal_proof_ && cell.depth + 1 == policy_.maximum_depth &&
            !coarse.terminal_proof_attempted) {
            if (auto proof = TryTerminalProof(cell, coarse.containing_sources))
                return std::move(*proof);
        }
        const auto children = cell.Children();
        auto estimates =
            measured_children ? std::move(*measured_children) : MeasureChildren(children, coarse);
        measured_children.reset();
        auto fine = Sum(estimates);
        if (fine.certified_dark) return fine;
        std::array<std::unique_ptr<ChildEstimates>, 4> measured_grandchildren;
        if (cell.depth >= policy_.minimum_depth &&
            ((!coarse.has_hidden_probe && !fine.has_hidden_probe) ||
             cell.depth >= minimum_invisible_depth_) &&
            cell.depth + 2 <= policy_.maximum_depth && Agrees(cell, coarse, fine)) {
            std::array<Estimate, 4> validation;
            for (unsigned i = 0; i < children.size(); ++i) {
                if (estimates[i].certified_dark || AcceptCertifiedCell(children[i], estimates[i])) {
                    validation[i] = estimates[i];
                    continue;
                }
                measured_grandchildren[i] = std::make_unique<ChildEstimates>(
                    MeasureChildren(children[i].Children(), estimates[i]));
                validation[i] = Sum(*measured_grandchildren[i]);
            }
            auto checked = Sum(validation);
            if ((!checked.has_hidden_probe || cell.depth >= minimum_invisible_depth_) &&
                Agrees(cell, fine, checked))
                return checked;
        }
        const auto grouped = BoundSiblingCells(children, estimates);
        // Failed convergence changes the subdivision decision, not the
        // rectangles or inputs already measured for its validation.
        for (unsigned i = 0; i < children.size(); ++i)
            if (!(grouped & (1U << i)))
                estimates[i] =
                    Refine(children[i], estimates[i], std::move(measured_grandchildren[i]));
        return Sum(estimates);
    }

    const core::StarfieldSpatialIndex& catalogue_;
    double brightness_;
    const PointDetectorSampler& sampler_;
    const std::function<bool()>& cancelled_;
    const PointDetectorPolicy& policy_;
    const PointDetectorProbeBatchSampler& sample_batch_;
    const PointDetectorDarkCell& dark_cell_;
    unsigned minimum_invisible_depth_;
    const ScalarCellBound* cell_bound_;
    const GroupedCellBound* grouped_cell_bound_;
    const DetectorCandidateQuery* candidate_query_;
    std::span<const OriginalBeamSupport> original_support_;
    const TerminalProof* terminal_proof_;
    PointDetectorStatistics statistics_;
    std::string_view stage_{};
    std::vector<CachedProbe> probes_;
    std::vector<std::size_t> probe_slots_;
    std::vector<ImageRoot> roots_;
    std::array<ImageSearch, kPointDetectorProbeBatchSize> searches_{};
};
}  // namespace

std::expected<PointDetectorResult, PointDetectorError> EvaluatePointDetector(
    const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
    const PointDetectorSampler& sample, const std::function<bool()>& cancelled,
    const PointDetectorPolicy& policy, const PointDetectorProbeBatchSampler& sample_batch,
    const PointDetectorDarkCell& dark_cell) {
    return Detector(catalogue, brightness_scale, sample, cancelled, policy, sample_batch, dark_cell)
        .Run();
}

namespace {
std::expected<PointDetectorBatchResult, PointDetectorError> EvaluateDetectorRegions(
    const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
    std::span<const PointDetectorFootprint> footprints, const PointDetectorSampler& sample,
    const std::function<bool()>& cancelled, const PointDetectorPolicy& policy,
    const PointDetectorProbeBatchSampler& sample_batch, const PointDetectorDarkCell& dark_cell,
    const PointDetectorCandidateQuery& candidate_query,
    std::span<PointDetectorStatistics> sector_work, std::size_t* completed_sectors = nullptr,
    const PointDetectorGroupedCellBound& grouped_cell_bound = {},
    const PointDetectorSharedCellBound& shared_cell_bound = {}) {
    PointDetectorStatistics statistics;
    const auto failure = [&](PointDetectorFailure reason, std::string_view stage = {}) {
        return std::unexpected(PointDetectorError{reason, statistics, {}, {}, stage});
    };
    if (footprints.empty() || footprints.size() > kPointDetectorBatchCapacity || !sample ||
        !ValidPolicy(policy) || !std::isfinite(brightness_scale) || brightness_scale < 0)
        return failure(PointDetectorFailure::InvalidInput);
    try {
        // The norm is scale-safe and encloses every orientation of the original
        // circular support; a rotated/sheared Gaussian must not be clipped by
        // an axis-only extent or a new normalized discovery filter.
        const auto norm = [](const Matrix& matrix) {
            const double scale = std::max({std::abs(matrix[0][0]), std::abs(matrix[0][1]),
                                           std::abs(matrix[1][0]), std::abs(matrix[1][1])});
            if (!(scale > 0) || !std::isfinite(scale)) return scale;
            const double a = matrix[0][0] / scale, b = matrix[0][1] / scale;
            const double c = matrix[1][0] / scale, d = matrix[1][1] / scale;
            const double aa = a * a + b * b, bb = c * c + d * d, ab = a * c + b * d;
            return scale * std::sqrt(.5 * (aa + bb + std::hypot(aa - bb, 2 * ab)));
        };
        Coordinate lower = footprints.front().centre, upper = lower;
        std::vector<Matrix> inverses;
        for (const auto& footprint : footprints) {
            for (int axis = 0; axis < 2; ++axis) {
                if (!std::isfinite(footprint.centre[axis]))
                    return failure(PointDetectorFailure::InvalidInput);
                lower[axis] = std::min(lower[axis], footprint.centre[axis]);
                upper[axis] = std::max(upper[axis], footprint.centre[axis]);
            }
            for (const auto& row : footprint.chart_from_standard)
                for (const double value : row)
                    if (!std::isfinite(value)) return failure(PointDetectorFailure::InvalidInput);
            const auto x = Solve(footprint.chart_from_standard, {1, 0});
            const auto y = Solve(footprint.chart_from_standard, {0, 1});
            if (!x || !y) return failure(PointDetectorFailure::InvalidInput);
            inverses.push_back({{{(*x)[0], (*y)[0]}, {(*x)[1], (*y)[1]}}});
        }
        const Coordinate centre{lower[0] + (upper[0] - lower[0]) * .5,
                                lower[1] + (upper[1] - lower[1]) * .5};
        double scale = 0;
        for (const auto& footprint : footprints)
            scale = std::max(scale, .25 * std::hypot(footprint.centre[0] - centre[0],
                                                     footprint.centre[1] - centre[1]) +
                                        norm(footprint.chart_from_standard));
        scale = std::nextafter(
            scale * (1 + policy.root_error + 128 * std::numeric_limits<double>::epsilon()),
            std::numeric_limits<double>::infinity());
        if (!std::isfinite(scale) || !(scale > 0))
            return failure(PointDetectorFailure::InvalidInput);
        double inverse_scale = 1;
        for (const auto& inverse : inverses)
            inverse_scale = std::max(inverse_scale, scale * norm(inverse));
        if (!std::isfinite(inverse_scale)) return failure(PointDetectorFailure::InvalidInput);
        auto discovery_policy = policy;
        discovery_policy.root_error /= inverse_scale;
        // Entirely hidden regions cannot disappear merely because this batch
        // spans more than one original sample. Keep at least the narrowest
        // original visibility resolution there, including disconnected islands.
        const auto extra_depth =
            static_cast<unsigned>(std::min(21.0, std::ceil(std::log2(inverse_scale))));
        const PointDetectorSampler normalized =
            [&](const Coordinate& z) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            auto point = sample({centre[0] + scale * z[0], centre[1] + scale * z[1]});
            if (point)
                for (auto& row : point->source_derivative)
                    for (auto& value : row) value *= scale;
            return point;
        };
        PointDetectorProbeBatchSampler normalized_batch;
        if (sample_batch)
            normalized_batch = [&](std::span<const Coordinate> coordinates) {
                std::vector<Coordinate> chart;
                chart.reserve(coordinates.size());
                for (const auto& z : coordinates)
                    chart.push_back({centre[0] + scale * z[0], centre[1] + scale * z[1]});
                auto values = sample_batch(chart);
                for (auto& point : values)
                    if (point)
                        for (auto& row : point->source_derivative)
                            for (auto& value : row) value *= scale;
                return values;
            };
        const PointDetectorFootprint discovery_chart{centre, {{{scale, 0.0}, {0.0, scale}}}};
        PointDetectorDarkCell normalized_dark;
        if (dark_cell)
            normalized_dark = [&](const Coordinate& box_lower, const Coordinate& box_upper,
                                  unsigned splits) {
                const auto region = EncloseFilmCell(discovery_chart, {box_lower, box_upper});
                return region && dark_cell(region->lower, region->upper, splits);
            };
        DetectorCandidateQuery normalized_candidates;
        if (candidate_query)
            normalized_candidates = [&](const PointDetectorCell& cell, std::size_t& remaining,
                                        PointDetectorQueryMode mode,
                                        const ContainingCandidates& containing) {
                return QueryTransformedSources(discovery_chart, cell, candidate_query, remaining,
                                               mode, containing);
            };
        TerminalProof terminal_proof;
        if (!sector_work.empty() && grouped_cell_bound && finite_tail::RoundingEnvironment())
            terminal_proof = [&](const Coordinate& box_lower, const Coordinate& box_upper,
                                 std::size_t& remaining, const ContainingCandidates& containing,
                                 bool root_already_screened,
                                 TerminalProofMode mode) -> std::optional<TerminalCertificate> {
                const auto film = EncloseFilmCell(discovery_chart, {box_lower, box_upper});
                if (!film) return {};
                // An omission uses each original footprint's Gaussian and
                // contributes only to that beam's own final RGB error.
                const auto prove_beams = [&]() -> std::optional<TerminalCertificate> {
                    TerminalCertificate proof;
                    const auto admissible = [&](const Rgb& bound) {
                        return std::ranges::all_of(bound, [&](double value) {
                            return std::isfinite(value) && value >= 0.0 &&
                                   value <= policy.absolute_rgb_error;
                        });
                    };
                    const auto record = [&](std::size_t beam, const Rgb& bound) {
                        if (bound == Rgb{}) return;
                        if (proof.beam_omission.empty())
                            proof.beam_omission.resize(footprints.size());
                        proof.beam_omission[beam] = bound;
                    };
                    std::vector<PointDetectorBoundBeam> active;
                    active.reserve(footprints.size());
                    for (std::size_t beam = 0; beam < footprints.size(); ++beam) {
                        if (cancelled && cancelled()) return {};
                        const auto original = EncloseDetectorRoot(footprints[beam], *film);
                        if (!original) return {};
                        using finite_tail::Range;
                        const auto radius_squared =
                            finite_tail::Square(Range(original->lower[0], original->upper[0])) +
                            finite_tail::Square(Range(original->lower[1], original->upper[1]));
                        if (shared_cell_bound && radius_squared.Finite() &&
                            radius_squared.lo > 16.0)
                            continue;
                        active.push_back({footprints[beam], *original, beam});
                    }
                    if (shared_cell_bound && active.size() >= 2) {
                        const auto bounds = shared_cell_bound(*film, active, remaining);
                        if (bounds && bounds->size() == active.size() &&
                            std::ranges::all_of(*bounds, admissible)) {
                            for (std::size_t i = 0; i < active.size(); ++i)
                                record(active[i].index, (*bounds)[i]);
                            return proof;
                        }
                    }
                    for (const auto& beam : active) {
                        if (cancelled && cancelled()) return {};
                        const auto bound = grouped_cell_bound(
                            beam.footprint.get(), std::span(&beam.standard, 1), remaining);
                        if (!bound || !admissible(*bound)) return {};
                        record(beam.index, *bound);
                    }
                    return proof;
                };
                if (mode == TerminalProofMode::BeamBoundsOnly || !candidate_query)
                    return prove_beams();
                // A bounded binary cover refines only the inconclusive boxes.
                // Complete image lists here need no deeper physical stencil.
                std::size_t queries_remaining = 64;
                CertifiedImages complete;
                const auto collect =
                    [&](auto&& self, const Cell& child,
                        std::span<const std::uint32_t> containing_sources) -> bool {
                    if (queries_remaining == 0) return false;
                    --queries_remaining;
                    const auto sources =
                        root_already_screened && child.depth == 0
                            ? std::nullopt
                            : candidate_query({child.lower, child.upper}, remaining,
                                              PointDetectorQueryMode::Terminal, containing_sources);
                    if (sources && sources->subdivide) return false;
                    if (sources && sources->count == 0) return true;
                    if (!sources || !sources->regular_roots) {
                        constexpr unsigned maximum_proof_depth = 8;
                        if (child.depth >= maximum_proof_depth || remaining == 0) return false;
                        const unsigned axis = child.upper[1] - child.lower[1] > child.Width();
                        const double cut = std::midpoint(child.lower[axis], child.upper[axis]);
                        if (!(child.lower[axis] < cut && cut < child.upper[axis])) return false;
                        Cell first = child, second = child;
                        ++first.depth;
                        ++second.depth;
                        first.upper[axis] = cut;
                        second.lower[axis] = cut;
                        if (sources && sources->count <= sources->indices.size() &&
                            (containing_sources.empty() ||
                             sources->count < containing_sources.size()))
                            containing_sources = std::span(sources->indices).first(sources->count);
                        return self(self, first, containing_sources) &&
                               self(self, second, containing_sources);
                    }
                    if (sources->count > complete.images.size() - complete.count) return false;
                    for (std::size_t i = 0; i < sources->count; ++i) {
                        const auto source = sources->indices[i];
                        const auto root =
                            EncloseDetectorRoot(discovery_chart, (*sources->regular_roots)[i]);
                        if (!root) return false;
                        if (std::ranges::any_of(complete.Values(), [&](const auto& image) {
                                return image.source == source && !FilmDisjoint(image.root, *root);
                            }))
                            return false;
                        complete.images[complete.count++] = {source, *root};
                    }
                    return true;
                };
                // A film certificate covers every footprint at once. Spend
                // per-beam RGB work only when the catalogue cover declines.
                if (collect(collect, {film->lower, film->upper, 0},
                            ContainedSources(discovery_chart, *film, containing)))
                    return TerminalCertificate{complete, {}};
                return prove_beams();
            };
        const auto support =
            candidate_query ? EncloseOriginalSupport(footprints, centre, scale, policy.root_error)
                            : std::vector<OriginalBeamSupport>{};
        const Cell whole{{-4, -4}, {4, 4}, 0};
        const auto quadrants = whole.Children();
        std::array<Cell, kFourByFourFilmRegions> tiles{};
        std::span<const Cell> regions(&whole, 1);
        if (!sector_work.empty()) regions = quadrants;
        if (sector_work.size() == tiles.size()) {
            // Discover each film tile once for all original beams. In a
            // group of adjacent quadrants their Gaussian supports overlap.
            for (std::size_t i = 0; i < quadrants.size(); ++i) {
                const auto children = quadrants[i].Children();
                std::ranges::copy(children, tiles.begin() + i * children.size());
            }
            regions = tiles;
        }
        PointDetectorBatchResult result;
        result.samples.resize(footprints.size());
        std::vector<Rgb> omitted;
        for (std::size_t region = 0; region < regions.size(); ++region) {
            // Only completed regions can lend their unused allocation. A
            // probe loan retains this tile's stencil and in-flight roots.
            const auto completed = sector_work.first(sector_work.empty() ? 0 : region);
            const auto spendable = [&](std::size_t base, std::size_t limit,
                                       std::size_t PointDetectorStatistics::*used) {
                auto total = base;
                for (const auto& prior : completed)
                    total += std::min(base - prior.*used, limit - total);
                return total;
            };
            auto region_policy = discovery_policy;
            region_policy.maximum_cells =
                spendable(policy.maximum_cells, std::numeric_limits<std::size_t>::max(),
                          &PointDetectorStatistics::cells);
            if (sector_work.size() == tiles.size())
                region_policy.maximum_probes = spendable(policy.maximum_probes, kMaximumProbeCache,
                                                         &PointDetectorStatistics::probes);
            SharedDiscovery shared;
            Detector engine(catalogue, brightness_scale, normalized, cancelled, region_policy,
                            normalized_batch, normalized_dark, policy.minimum_depth + extra_depth,
                            nullptr, nullptr,
                            normalized_candidates ? &normalized_candidates : nullptr, support,
                            terminal_proof ? &terminal_proof : nullptr);
            const auto discovery = engine.Run(&shared, regions[region], policy.maximum_probes);
            const auto& work = discovery ? discovery->statistics : discovery.error().statistics;
            AccountDiscovery(statistics, work,
                             sector_work.size() == tiles.size() ? sizeof(tiles) : 0);
            if (!sector_work.empty()) {
                sector_work[region] = work;
                // Attribute only evaluated cells to the donor quadrants. A
                // refused cell still counts against the current scalar retry.
                const auto charge = [&](std::size_t base, std::size_t limit,
                                        std::size_t PointDetectorStatistics::*used) {
                    auto& current = sector_work[region].*used;
                    auto borrowed = std::min(current, limit) - std::min(current, base);
                    for (auto& prior : completed) {
                        auto& spent = prior.*used;
                        const auto charged = std::min(borrowed, base - spent);
                        spent += charged;
                        current -= charged;
                        borrowed -= charged;
                    }
                };
                charge(policy.maximum_cells, region_policy.maximum_cells,
                       &PointDetectorStatistics::cells);
                charge(policy.maximum_probes, region_policy.maximum_probes,
                       &PointDetectorStatistics::probes);
            }
            if (!discovery) {
                auto error = discovery.error();
                error.statistics = statistics;
                return std::unexpected(error);
            }
            if (completed_sectors) *completed_sectors = region + 1;
            AccumulateBeamOmissions(omitted, shared.beam_omission);
            if (!sector_work.empty()) {
                for (const auto index : shared.images) {
                    const auto image = engine.Image(index);
                    // A root whose uncertainty reaches an internal face
                    // cannot select a unique region owner.
                    for (unsigned axis = 0; axis < 2; ++axis) {
                        using finite_tail::Range;
                        const Range root =
                            Range(image.z[axis]) + Range(-image.uncertainty, image.uncertainty);
                        if ((regions[region].lower[axis] != whole.lower[axis] &&
                             !(root.lo > regions[region].lower[axis])) ||
                            (regions[region].upper[axis] != whole.upper[axis] &&
                             !(root.hi < regions[region].upper[axis])))
                            return failure(PointDetectorFailure::Unresolved, "region_face");
                    }
                }
            }
            for (std::size_t packet = 0; packet < footprints.size(); ++packet) {
                const auto& footprint = footprints[packet];
                const auto& inverse = inverses[packet];
                const double inverse_norm = norm(inverse);
                const double conditioning = norm(footprint.chart_from_standard) * inverse_norm;
                if (!std::isfinite(conditioning)) return failure(PointDetectorFailure::Unresolved, "conditioning");
                auto map = footprint.chart_from_standard;
                for (auto& row : map)
                    for (auto& value : row) value /= scale;
                auto& output = result.samples[packet];
                for (const auto index : shared.images) {
                    const auto image = engine.Image(index);
                    if (cancelled && cancelled()) return failure(PointDetectorFailure::Cancelled);
                    const Coordinate delta{(centre[0] - footprint.centre[0]) + scale * image.z[0],
                                           (centre[1] - footprint.centre[1]) + scale * image.z[1]};
                    const Coordinate original{inverse[0][0] * delta[0] + inverse[0][1] * delta[1],
                                              inverse[1][0] * delta[0] + inverse[1][1] * delta[1]};
                    const double radius = std::hypot(original[0], original[1]);
                    const double uncertainty =
                        scale * inverse_norm * image.uncertainty +
                        64 * std::numeric_limits<double>::epsilon() * conditioning * (1 + radius);
                    // The original hard support cannot be decided from a root
                    // interval that straddles it. Keep the entire batch private so
                    // its caller can resolve that original packet independently.
                    if (std::abs(radius - 4) <= uncertainty)
                        return failure(PointDetectorFailure::Unresolved, "support_edge");
                    // A resolved image outside this original support contributes
                    // exactly zero; do not compose or transfer an unused density.
                    if (radius > 4 && std::isfinite(radius)) continue;
                    const auto response = core::MakePointImageResponse(
                        image.point.source_derivative, map, policy.geometry_error);
                    if (!response) return failure(PointDetectorFailure::Unresolved, "response");
                    const auto density = response->DensityAtOriginalRoot(original);
                    if (!density) return failure(PointDetectorFailure::Arithmetic);
                    if (*density == 0) continue;
                    const auto& star = catalogue.Stars()[image.star];
                    const auto rgb = core::spectral::TransferPointSourceBand(
                        star.temperature_K, image.point.camera_over_source_frequency,
                        static_cast<double>(star.Intensity()) * brightness_scale, *density);
                    if (!rgb) return failure(PointDetectorFailure::Arithmetic);
                    const double correction = std::hypot(image.z[0] - image.previous_z[0],
                                                         image.z[1] - image.previous_z[1]);
                    Rgb prior_rgb{};
                    if (correction > 0) {
                        const auto prior = core::MakePointImageResponse(
                            image.previous.source_derivative, map, policy.geometry_error);
                        if (!prior) return failure(PointDetectorFailure::Unresolved, "prior_response");
                        const auto prior_density = prior->DensityAtOriginalRoot(original);
                        if (!prior_density) return failure(PointDetectorFailure::Arithmetic);
                        const auto transferred = core::spectral::TransferPointSourceBand(
                            star.temperature_K, image.previous.camera_over_source_frequency,
                            static_cast<double>(star.Intensity()) * brightness_scale,
                            *prior_density);
                        if (!transferred) return failure(PointDetectorFailure::Arithmetic);
                        for (int channel = 0; channel < 3; ++channel)
                            prior_rgb[channel] =
                                (*transferred)[channel] * image.previous.transmission;
                    }
                    const double weight_error =
                        std::expm1(4 * uncertainty + .5 * uncertainty * uncertainty);
                    for (int channel = 0; channel < 3; ++channel) {
                        const double contribution = (*rgb)[channel] * image.point.transmission;
                        const double smooth_error =
                            correction > 0 ? 2 * std::abs(contribution - prior_rgb[channel]) *
                                                 image.uncertainty / correction
                                           : 0;
                        output.rgb[channel] += contribution;
                        output.estimated_error[channel] +=
                            smooth_error +
                            contribution * (weight_error + response->arithmetic_area_bound +
                                            128 * std::numeric_limits<double>::epsilon());
                        if (!std::isfinite(output.rgb[channel]) ||
                            !std::isfinite(output.estimated_error[channel]))
                            return failure(PointDetectorFailure::Arithmetic);
                    }
                }
            }
        }
        for (std::size_t beam = 0; beam < result.samples.size(); ++beam) {
            using finite_tail::Range;
            auto& output = result.samples[beam];
            for (unsigned channel = 0; channel < 3; ++channel) {
                const double omission = omitted.empty() ? 0.0 : omitted[beam][channel];
                if (omission > 0.0) {
                    const Range error = Range(output.estimated_error[channel]) + Range(omission);
                    const Range allowance =
                        Range(policy.absolute_rgb_error) +
                        Range(policy.relative_rgb_error) * Range(output.rgb[channel]);
                    if (!error.Finite() || !allowance.Finite() || error.hi > allowance.lo)
                        return failure(PointDetectorFailure::Unresolved, "shared_omission");
                    output.estimated_error[channel] = error.hi;
                } else if (output.estimated_error[channel] >
                           policy.absolute_rgb_error +
                               policy.relative_rgb_error * output.rgb[channel]) {
                    return failure(PointDetectorFailure::Unresolved, "shared_rgb");
                }
            }
        }
        result.statistics = statistics;
        return result;
    } catch (const std::bad_alloc&) {
        return std::unexpected(PointDetectorError{PointDetectorFailure::WorkLimit, statistics,
                                                  PointDetectorWorkLimit::Allocation});
    }
}

bool AdjacentFootprintGrid(std::span<const PointDetectorFootprint> footprints,
                           std::span<const std::size_t> indices, unsigned edge) {
    if (indices.size() != edge * edge) return false;
    Coordinate lower = footprints[indices.front()].centre, upper = lower;
    for (const auto index : indices)
        for (unsigned axis = 0; axis < 2; ++axis) {
            lower[axis] = std::min(lower[axis], footprints[index].centre[axis]);
            upper[axis] = std::max(upper[axis], footprints[index].centre[axis]);
        }
    if (upper[0] - lower[0] != edge - 1 || upper[1] - lower[1] != edge - 1) return false;
    unsigned occupied = 0;
    for (const auto index : indices) {
        const auto& centre = footprints[index].centre;
        const double x = centre[0] - lower[0], y = centre[1] - lower[1];
        if (x != std::floor(x) || y != std::floor(y)) return false;
        occupied |= 1U << (static_cast<unsigned>(x) + edge * static_cast<unsigned>(y));
    }
    return std::popcount(occupied) == static_cast<int>(indices.size());
}
}  // namespace

std::expected<PointDetectorBatchResult, PointDetectorError> EvaluatePointDetectorBatch(
    const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
    std::span<const PointDetectorFootprint> footprints, const PointDetectorSampler& sample,
    const std::function<bool()>& cancelled, const PointDetectorPolicy& policy,
    const PointDetectorProbeBatchSampler& sample_batch, const PointDetectorDarkCell& dark_cell,
    const PointDetectorCandidateQuery& candidate_query) {
    return EvaluateDetectorRegions(catalogue, brightness_scale, footprints, sample, cancelled,
                                   policy, sample_batch, dark_cell, candidate_query, {});
}

std::expected<PointDetectorBatchResult, PointDetectorError> EvaluatePointDetectorGroup(
    const core::StarfieldSpatialIndex& catalogue, double brightness_scale,
    std::span<const PointDetectorFootprint> footprints, const PointDetectorSampler& sample,
    const std::function<bool()>& cancelled, const PointDetectorPolicy& policy,
    const PointDetectorProbeBatchSampler& sample_batch, const PointDetectorDarkCell& dark_cell,
    const PointDetectorCellBound& cell_bound,
    const PointDetectorGroupedCellBound& grouped_cell_bound,
    const PointDetectorCandidateQuery& candidate_query,
    const PointDetectorSharedCellBound& shared_cell_bound) {
    PointDetectorStatistics statistics;
    const auto failure = [&](PointDetectorFailure reason) {
        return std::unexpected(PointDetectorError{reason, statistics});
    };
    if (footprints.empty() || footprints.size() > kPointDetectorBatchCapacity || !sample ||
        !ValidPolicy(policy) || !std::isfinite(brightness_scale) || brightness_scale < 0)
        return failure(PointDetectorFailure::InvalidInput);
    std::optional<FilmCertificateCache> certificates;
    try {
        // Validate geometry before any spatial ordering. In particular, NaN
        // centres must never enter a comparator and singular kernels must not
        // be retried as if they were merely difficult discovery envelopes.
        for (const auto& footprint : footprints) {
            for (const double value : footprint.centre)
                if (!std::isfinite(value)) return failure(PointDetectorFailure::InvalidInput);
            for (const auto& row : footprint.chart_from_standard)
                for (const double value : row)
                    if (!std::isfinite(value)) return failure(PointDetectorFailure::InvalidInput);
            if (!Solve(footprint.chart_from_standard, {1, 0}) ||
                !Solve(footprint.chart_from_standard, {0, 1}))
                return failure(PointDetectorFailure::InvalidInput);
        }
        PointDetectorCandidateQuery query;
        if (candidate_query) {
            certificates.emplace(policy);
            query = [&](const PointDetectorCell& cell, std::size_t& remaining,
                        PointDetectorQueryMode mode,
                        std::span<const std::uint32_t> containing_sources) {
                if (auto proof = certificates->Find(cell, containing_sources)) {
                    ++statistics.reused_film_certificates;
                    return proof;
                }
                auto proof = candidate_query(cell, remaining, mode, containing_sources);
                if (proof) certificates->Remember(cell, *proof);
                return proof;
            };
        }
        PointDetectorBatchResult result;
        result.samples.resize(footprints.size());
        std::vector<std::size_t> indices(footprints.size());
        std::iota(indices.begin(), indices.end(), 0);
        std::size_t remaining_shared_probes = std::max<std::size_t>(1024, 128 * footprints.size());
        struct Failure {
            PointDetectorFailure reason;
            std::optional<PointDetectorWorkLimit> work_limit = {};
            std::optional<PointDetectorFailureCause> shared_failure = {};
            std::string_view stage = {};
        };
        const auto evaluate =
            [&](auto&& self, std::span<std::size_t> subset,
                std::optional<PointDetectorFailureCause> shared_failure) -> std::optional<Failure> {
            if (cancelled && cancelled()) return Failure{PointDetectorFailure::Cancelled};
            const bool partitioned =
                query &&
                (AdjacentFootprintGrid(footprints, subset, 2) ||
                 (policy.maximum_depth >= 2 && AdjacentFootprintGrid(footprints, subset, 4)));
            std::array<PointDetectorStatistics, kFourByFourFilmRegions> sector_work{};
            std::size_t completed_sectors = 0;
            const auto account = [&](const PointDetectorStatistics& work) {
                AccountDiscovery(statistics, work,
                                 certificates ? certificates->ReservedBytes() : 0);
            };
            if (partitioned || (subset.size() > 1 && remaining_shared_probes >= 512)) {
                std::vector<PointDetectorFootprint> packets;
                packets.reserve(subset.size());
                for (const auto index : subset) packets.push_back(footprints[index]);
                auto shared_policy = policy;
                if (!partitioned)
                    shared_policy.maximum_probes =
                        std::min(policy.maximum_probes, remaining_shared_probes);
                const auto batch = EvaluateDetectorRegions(
                    catalogue, brightness_scale, packets, sample, cancelled, shared_policy,
                    sample_batch, dark_cell, query,
                    partitioned
                        ? std::span<PointDetectorStatistics>(sector_work).first(subset.size())
                        : std::span<PointDetectorStatistics>{},
                    &completed_sectors, grouped_cell_bound, shared_cell_bound);
                const auto& work = batch ? batch->statistics : batch.error().statistics;
                account(work);
                if (!partitioned)
                    remaining_shared_probes -= std::min(remaining_shared_probes, work.probes);
                if (batch) {
                    for (std::size_t i = 0; i < subset.size(); ++i)
                        result.samples[subset[i]] = batch->samples[i];
                    return std::nullopt;
                }
                if (batch.error().reason == PointDetectorFailure::Cancelled)
                    return Failure{batch.error().reason, batch.error().work_limit};
                shared_failure =
                    PointDetectorFailureCause{batch.error().reason, batch.error().work_limit, {},
                                              batch.error().stage};
            }
            // The supplemental allowance only controls speculative shared
            // attempts. Spatial sorting can still assemble adjacent beams
            // for their primary four-detector allocation.
            if (partitioned || subset.size() == 1 || (remaining_shared_probes < 512 && !query)) {
                for (std::size_t i = 0; i < subset.size(); ++i) {
                    const auto index = subset[i];
                    auto leaf_policy = policy;
                    if (partitioned) {
                        // Each film region spends one allocated detector
                        // budget. Do not grant it again on scalar retry.
                        const auto remaining = [](std::size_t limit, std::size_t spent) {
                            return limit - std::min(limit, spent);
                        };
                        leaf_policy.maximum_probes =
                            remaining(policy.maximum_probes, sector_work[i].probes);
                        leaf_policy.maximum_cells =
                            remaining(policy.maximum_cells, sector_work[i].cells);
                        leaf_policy.maximum_candidate_visits = remaining(
                            policy.maximum_candidate_visits, sector_work[i].candidate_visits);
                        const auto& charged = sector_work[i];
                        if (shared_failure)
                            shared_failure->retry = PointDetectorRetry{
                                index, i, subset.size(), completed_sectors, charged.probes,
                                charged.cells, charged.candidate_visits};
                        if (!ValidPolicy(leaf_policy)) {
                            return Failure{PointDetectorFailure::WorkLimit,
                                           PointDetectorWorkLimit::RetryAllowance, shared_failure};
                        }
                    }
                    const auto& footprint = footprints[index];
                    const auto& m = footprint.chart_from_standard;
                    const PointDetectorSampler original = [&](const Coordinate& z)
                        -> std::expected<PointDetectorProbe, PointDetectorFailure> {
                        auto point =
                            sample({footprint.centre[0] + (m[0][0] * z[0] + m[0][1] * z[1]),
                                    footprint.centre[1] + (m[1][0] * z[0] + m[1][1] * z[1])});
                        if (!point) return point;
                        const auto derivative = point->source_derivative;
                        for (int row = 0; row < 2; ++row)
                            for (int col = 0; col < 2; ++col)
                                point->source_derivative[row][col] =
                                    derivative[row][0] * m[0][col] + derivative[row][1] * m[1][col];
                        return point;
                    };
                    PointDetectorProbeBatchSampler original_batch;
                    if (sample_batch)
                        original_batch = [&](std::span<const Coordinate> coordinates) {
                            std::vector<Coordinate> chart;
                            chart.reserve(coordinates.size());
                            for (const auto& z : coordinates)
                                chart.push_back(
                                    {footprint.centre[0] + (m[0][0] * z[0] + m[0][1] * z[1]),
                                     footprint.centre[1] + (m[1][0] * z[0] + m[1][1] * z[1])});
                            auto values = sample_batch(chart);
                            for (auto& point : values)
                                if (point) {
                                    const auto derivative = point->source_derivative;
                                    for (int row = 0; row < 2; ++row)
                                        for (int col = 0; col < 2; ++col)
                                            point->source_derivative[row][col] =
                                                derivative[row][0] * m[0][col] +
                                                derivative[row][1] * m[1][col];
                                }
                            return values;
                        };
                    PointDetectorDarkCell original_dark;
                    if (dark_cell)
                        original_dark = [&](const Coordinate& lower, const Coordinate& upper,
                                            unsigned splits) {
                            const auto region = EncloseFilmCell(footprint, {lower, upper});
                            return region && dark_cell(region->lower, region->upper, splits);
                        };
                    DetectorCandidateQuery original_candidates;
                    if (query)
                        original_candidates = [&](const PointDetectorCell& cell,
                                                  std::size_t& remaining,
                                                  PointDetectorQueryMode mode,
                                                  const ContainingCandidates& containing) {
                            return QueryTransformedSources(footprint, cell, query, remaining, mode,
                                                           containing);
                        };
                    ScalarCellBound original_bound;
                    if (cell_bound)
                        original_bound = [&](const Coordinate& lower, const Coordinate& upper,
                                             std::size_t& remaining) {
                            return cell_bound(footprint, lower, upper, remaining);
                        };
                    GroupedCellBound original_grouped_bound;
                    if (grouped_cell_bound)
                        original_grouped_bound = [&](std::span<const PointDetectorCell> cells,
                                                     std::size_t& remaining) {
                            return grouped_cell_bound(footprint, cells, remaining);
                        };
                    const auto leaf =
                        Detector(catalogue, brightness_scale, original, cancelled, leaf_policy,
                                 original_batch, original_dark, 0,
                                 original_bound ? &original_bound : nullptr,
                                 original_grouped_bound ? &original_grouped_bound : nullptr,
                                 original_candidates ? &original_candidates : nullptr)
                            .Run();
                    account(leaf ? leaf->statistics : leaf.error().statistics);
                    if (!leaf)
                        return Failure{leaf.error().reason, leaf.error().work_limit,
                                       leaf.error().reason == PointDetectorFailure::Cancelled
                                           ? std::nullopt
                                           : shared_failure,
                                       leaf.error().stage};
                    result.samples[index] = {leaf->rgb, leaf->estimated_error};
                }
                return std::nullopt;
            }
            Coordinate lower = footprints[subset.front()].centre, upper = lower;
            for (const auto index : subset)
                for (int axis = 0; axis < 2; ++axis) {
                    lower[axis] = std::min(lower[axis], footprints[index].centre[axis]);
                    upper[axis] = std::max(upper[axis], footprints[index].centre[axis]);
                }
            const int axis = upper[1] - lower[1] > upper[0] - lower[0] ? 1 : 0;
            std::sort(subset.begin(), subset.end(), [&](std::size_t a, std::size_t b) {
                const double first = footprints[a].centre[axis],
                             second = footprints[b].centre[axis];
                return first == second ? a < b : first < second;
            });
            const auto middle = subset.size() / 2;
            if (const auto error = self(self, subset.first(middle), shared_failure)) return error;
            return self(self, subset.subspan(middle), shared_failure);
        };
        if (const auto error = evaluate(evaluate, std::span(indices), std::nullopt))
            return std::unexpected(PointDetectorError{error->reason, statistics, error->work_limit,
                                                      error->shared_failure, error->stage});
        result.statistics = statistics;
        return result;
    } catch (const std::bad_alloc&) {
        return std::unexpected(PointDetectorError{PointDetectorFailure::WorkLimit, statistics,
                                                  PointDetectorWorkLimit::Allocation});
    }
}

}  // namespace sirius::render
