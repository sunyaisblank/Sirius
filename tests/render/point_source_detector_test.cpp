#include "sirius/render/session/point_source_detector.h"

#include "sirius/core/observer_frame.h"
#include "sirius/core/spectral/point_source_transfer.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <set>
#include <vector>

namespace sirius::test {
namespace {
using namespace sirius::render;
constexpr double kScale = .001;

PointDetectorProbe Gnomonic(double x, double y, double dx, double dy) {
    const double norm = std::hypot(1.0, x, y);
    PointDetectorProbe result;
    result.visible = true;
    result.direction = {1 / norm, x / norm, y / norm};
    const auto basis = core::relativity::MakeCelestialTangentBasis(result.direction);
    for (int column = 0; column < 2; ++column) {
        const double derivative = column == 0 ? dx : dy;
        const double projection = result.direction[column + 1] * derivative;
        for (int axis = 0; axis < 3; ++axis) {
            const double component =
                ((axis == column + 1 ? derivative : 0) - result.direction[axis] * projection) /
                norm;
            result.source_derivative[0][column] += basis->first[axis] * component;
            result.source_derivative[1][column] += basis->second[axis] * component;
        }
    }
    return result;
}

core::StarEntry Star(double x, double y) {
    const auto p = Gnomonic(x, y, 1, 1);
    return {static_cast<float>(p.direction[0]),
            static_cast<float>(p.direction[1]),
            static_cast<float>(p.direction[2]),
            10,
            4,
            .5f,
            5800,
            0};
}

std::vector<core::StarEntry> RootCohortStars() {
    std::vector<core::StarEntry> entries;
    for (int y = -2; y <= 2; ++y)
        for (int x = -2; x <= 2; ++x)
            entries.push_back(Star((.13 + .25 * x) * kScale, (.17 + .24 * y) * kScale));
    return entries;
}
PointDetectorProbe RootCohortProbe(DetectorCoordinate z) {
    auto point = Gnomonic(kScale * (z[0] + .02 * z[0] * z[0]), kScale * z[1],
                          kScale * (1 + .04 * z[0]), kScale);
    point.camera_over_source_frequency = std::exp(.02 * z[0]);
    point.transmission = .5 + .01 * z[1];
    point.inner_attempts = 7;
    point.tail_attempts = 3;
    return point;
}

std::array<double, 3> Expected(const core::StarEntry& star, DetectorCoordinate z,
                               double determinant, double g = 1, double transmission = 1) {
    const double radius = std::hypot(z[0], z[1]);
    if (radius > 4) return {};
    const double density = std::exp(-.5 * radius * radius) /
                           (2 * std::numbers::pi * -std::expm1(-8.0) * std::abs(determinant));
    auto result =
        *core::spectral::TransferPointSourceBand(star.temperature_K, g, star.Intensity(), density);
    for (auto& value : result) value *= transmission;
    return result;
}

PointDetectorProbeBatchSampler BulkSampler(const PointDetectorSampler& sample) {
    return [sample](std::span<const DetectorCoordinate> coordinates) {
        PointDetectorProbeBatch values;
        values.reserve(coordinates.size());
        for (const auto& coordinate : coordinates) values.push_back(sample(coordinate));
        return values;
    };
}

TEST(PointSourceDetector, VisibleTerminalCellsUseTheOriginalFootprintAllowance) {
    const core::StarfieldSpatialIndex catalogue(std::vector<core::StarEntry>{});
    const std::array footprints{PointDetectorFootprint{{0, 0}, {{{1, 0}, {0, 1}}}}};
    const PointDetectorSampler sample = [](DetectorCoordinate coordinate) {
        return Gnomonic(kScale * coordinate[0], kScale * coordinate[1], kScale, kScale);
    };
    PointDetectorPolicy policy;
    policy.minimum_depth = policy.maximum_depth = 1;
    for (const double upper_bound : {1e-9, 5e-8}) {
        SCOPED_TRACE(upper_bound);
        std::size_t callbacks = 0;
        const PointDetectorCellBound bound =
            [&](const PointDetectorFootprint&, const DetectorCoordinate&, const DetectorCoordinate&,
                std::size_t& remaining) -> std::optional<std::array<double, 3>> {
            ++callbacks;
            --remaining;
            return std::array{upper_bound, upper_bound, upper_bound};
        };
        const auto result =
            EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, policy, {}, {}, bound);
        EXPECT_EQ(callbacks, 4U);
        if (upper_bound == 1e-9) {
            ASSERT_TRUE(result);
            EXPECT_EQ(result->statistics.candidate_visits, callbacks);
            EXPECT_EQ(result->samples.front().rgb, (std::array<double, 3>{}));
            for (const double error : result->samples.front().estimated_error) {
                EXPECT_GE(error, 4e-9);
                EXPECT_LT(error, policy.absolute_rgb_error);
            }
        } else {
            ASSERT_FALSE(result);
            EXPECT_EQ(result.error().reason, PointDetectorFailure::Unresolved);
            EXPECT_EQ(result.error().statistics.candidate_visits, callbacks);
        }
    }
}

TEST(PointSourceDetector, SiblingBoundsChargeOneOriginalGaussianAndKeepRefusedVisits) {
    const core::StarfieldSpatialIndex catalogue(std::vector<core::StarEntry>{});
    const std::array footprints{PointDetectorFootprint{{0, 0}, {{{1, 0}, {0, 1}}}}};
    const PointDetectorSampler sample = [](DetectorCoordinate coordinate) {
        return Gnomonic(kScale * coordinate[0], kScale * coordinate[1], kScale, kScale);
    };
    PointDetectorPolicy policy;
    policy.minimum_depth = policy.maximum_depth = 1;
    policy.maximum_candidate_visits = 5;
    for (unsigned mode : {0U, 1U, 2U}) {
        SCOPED_TRACE(mode);
        std::size_t grouped_calls = 0, scalar_calls = 0;
        bool cancelled = false;
        const PointDetectorGroupedCellBound grouped =
            [&](const PointDetectorFootprint&, std::span<const PointDetectorCell> cells,
                std::size_t& remaining) -> std::optional<std::array<double, 3>> {
            ++grouped_calls;
            EXPECT_EQ(remaining, 5U);
            --remaining;
            EXPECT_EQ(cells.size(), 4U);
            if (cells.size() == 4) {
                EXPECT_EQ(cells[0].lower, (DetectorCoordinate{-4, -4}));
                EXPECT_EQ(cells[0].upper, (DetectorCoordinate{0, 0}));
                EXPECT_EQ(cells[1].lower, (DetectorCoordinate{0, -4}));
                EXPECT_EQ(cells[2].lower, (DetectorCoordinate{-4, 0}));
                EXPECT_EQ(cells[3].lower, (DetectorCoordinate{0, 0}));
                EXPECT_EQ(cells[3].upper, (DetectorCoordinate{4, 4}));
            }
            cancelled = mode == 2;
            if (mode == 1) return std::nullopt;
            return std::array{1e-9, 2e-9, 3e-9};
        };
        const PointDetectorCellBound scalar =
            [&](const PointDetectorFootprint&, const DetectorCoordinate&, const DetectorCoordinate&,
                std::size_t& remaining) -> std::optional<std::array<double, 3>> {
            ++scalar_calls;
            if (remaining == 0) return std::nullopt;
            --remaining;
            return std::array{1e-9, 2e-9, 3e-9};
        };
        const auto result = EvaluatePointDetectorGroup(
            catalogue, 1, footprints, sample, [&] { return cancelled; }, policy, {}, {}, scalar,
            grouped);
        EXPECT_EQ(grouped_calls, 1U);
        EXPECT_EQ(scalar_calls, mode == 1 ? 4U : 0U);
        if (mode == 2) {
            ASSERT_FALSE(result);
            EXPECT_EQ(result.error().reason, PointDetectorFailure::Cancelled);
            EXPECT_EQ(result.error().statistics.candidate_visits, 1U);
            continue;
        }
        ASSERT_TRUE(result);
        EXPECT_EQ(result->statistics.candidate_visits, 1 + scalar_calls);
        EXPECT_EQ(result->samples.front().rgb, (std::array<double, 3>{}));
        for (unsigned channel = 0; channel != 3; ++channel) {
            constexpr std::array rgb_upper{1e-9, 2e-9, 3e-9};
            const auto wanted = rgb_upper[channel] * (mode == 1 ? 4 : 1);
            const auto measured = result->samples.front().estimated_error[channel];
            EXPECT_GE(measured, wanted);
            EXPECT_NEAR(measured, wanted, 1e-22);
        }
    }
}

TEST(PointSourceDetector, BulkProbesPreserveScalarRefinementAndRadiance) {
    for (int mode = 0; mode < 4; ++mode) {
        SCOPED_TRACE(mode);
        std::vector<core::StarEntry> entries{Star(.2 * kScale, .3 * kScale)};
        if (mode == 3) entries = RootCohortStars();
        core::StarfieldSpatialIndex catalogue(entries);
        const PointDetectorSampler sample = [mode](DetectorCoordinate z) {
            auto point = mode == 1 ? Gnomonic(kScale * (z[0] * z[0] - .4), kScale * z[1],
                                              2 * kScale * z[0], kScale)
                                   : Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
            if (mode == 3)
                point = Gnomonic(kScale * (z[0] + .02 * z[0] * z[0]), kScale * z[1],
                                 kScale * (1 + .04 * z[0]), kScale);
            point.visible = mode != 2;
            point.camera_over_source_frequency = std::exp(.02 * z[0]);
            point.transmission = .5 + .01 * z[1];
            point.inner_attempts = 7;
            point.tail_attempts = 3;
            return point;
        };
        const auto scalar = EvaluatePointDetector(catalogue, 1, sample, {});
        const auto classify_roots = [&](std::span<const DetectorCoordinate> coordinates) {
            std::set<std::size_t> found;
            for (const auto& q : coordinates)
                for (std::size_t i = 0; i < entries.size(); ++i) {
                    const double x =
                        entries[i].direction_y / double(entries[i].direction_x) / kScale;
                    const double root_x = 2 * x / (1 + std::sqrt(1 + .08 * x));
                    const double root_y =
                        entries[i].direction_z / double(entries[i].direction_x) / kScale;
                    if (std::abs(q[0] - root_x) < .02 && std::abs(q[1] - root_y) < .02)
                        found.insert(i);
                }
            return found;
        };
        std::size_t batches = 0;
        std::set<std::size_t> second_batch_roots, third_batch_roots;
        const PointDetectorProbeBatchSampler batched =
            [&](std::span<const DetectorCoordinate> coordinates) {
                ++batches;
                if (mode == 3 && batches == 2) second_batch_roots = classify_roots(coordinates);
                if (mode == 3 && batches == 3) third_batch_roots = classify_roots(coordinates);
                return BulkSampler(sample)(coordinates);
            };
        const auto bulk = EvaluatePointDetector(catalogue, 1, sample, {}, {}, batched);
        ASSERT_TRUE(scalar);
        ASSERT_TRUE(bulk) << static_cast<int>(bulk.error().reason);
        EXPECT_EQ(bulk->rgb, scalar->rgb);
        EXPECT_EQ(bulk->estimated_error, scalar->estimated_error);
        EXPECT_EQ(bulk->statistics.probes, scalar->statistics.probes);
        EXPECT_EQ(bulk->statistics.probe_requests, scalar->statistics.probe_requests);
        EXPECT_EQ(bulk->statistics.cells, scalar->statistics.cells);
        EXPECT_EQ(bulk->statistics.roots, scalar->statistics.roots);
        EXPECT_EQ(bulk->statistics.newton_steps, scalar->statistics.newton_steps);
        EXPECT_EQ(bulk->statistics.inner_attempts, scalar->statistics.inner_attempts);
        EXPECT_EQ(bulk->statistics.tail_attempts, scalar->statistics.tail_attempts);
        EXPECT_LT(bulk->statistics.probe_batches, scalar->statistics.probe_batches);
        EXPECT_EQ(bulk->statistics.maximum_probe_batch, kPointDetectorProbeBatchSize);
        if (mode == 3) {
            // The initial cell is regular. Its already-known first image
            // queries must share the next batch before dependent refinement.
            EXPECT_GT(second_batch_roots.size(), 1u);
            const auto continued_roots = static_cast<std::size_t>(
                std::count_if(second_batch_roots.begin(), second_batch_roots.end(),
                              [&](auto star) { return third_batch_roots.contains(star); }));
            // Independent inverse-chart identities must persist into a
            // subsequent physical wave, before the next catalogue prefix.
            EXPECT_GT(continued_roots, 1u);
            RecordProperty("distinct_stars_in_later_root_batch", static_cast<int>(continued_roots));
            RecordProperty("distinct_stars_in_first_root_batch",
                           static_cast<int>(second_batch_roots.size()));
            auto tight = PointDetectorPolicy{};
            tight.maximum_probes = scalar->statistics.probes;
            const auto limited =
                EvaluatePointDetector(catalogue, 1, sample, {}, tight, BulkSampler(sample));
            ASSERT_TRUE(limited);
            EXPECT_EQ(limited->rgb, scalar->rgb);
            EXPECT_EQ(limited->estimated_error, scalar->estimated_error);
            EXPECT_EQ(limited->statistics.probes, scalar->statistics.probes);
            EXPECT_EQ(limited->statistics.probe_requests, scalar->statistics.probe_requests);
            EXPECT_EQ(limited->statistics.newton_steps, scalar->statistics.newton_steps);
            EXPECT_LT(bulk->statistics.probe_batches, limited->statistics.probe_batches);
            RecordProperty("cohort_probe_batches",
                           static_cast<int>(bulk->statistics.probe_batches));
            RecordProperty("tight_budget_probe_batches",
                           static_cast<int>(limited->statistics.probe_batches));
            auto shared_budget = PointDetectorPolicy{};
            shared_budget.maximum_probes = 1024;
            std::size_t shared_batches = 0, first_shared_root_batch = 0;
            std::set<std::size_t> shared_batch_roots, shared_later_roots;
            const auto affordable =
                EvaluatePointDetector(catalogue, 1, sample, {}, shared_budget,
                                      [&](std::span<const DetectorCoordinate> coordinates) {
                                          if (++shared_batches == 2) {
                                              first_shared_root_batch = coordinates.size();
                                              shared_batch_roots = classify_roots(coordinates);
                                          }
                                          if (shared_batches == 3)
                                              shared_later_roots = classify_roots(coordinates);
                                          return BulkSampler(sample)(coordinates);
                                      });
            ASSERT_TRUE(affordable);
            EXPECT_EQ(affordable->rgb, scalar->rgb);
            EXPECT_EQ(affordable->estimated_error, scalar->estimated_error);
            EXPECT_EQ(affordable->statistics.probes, scalar->statistics.probes);
            EXPECT_EQ(affordable->statistics.probe_requests, scalar->statistics.probe_requests);
            EXPECT_EQ(affordable->statistics.newton_steps, scalar->statistics.newton_steps);
            EXPECT_EQ(affordable->statistics.inner_attempts, scalar->statistics.inner_attempts);
            EXPECT_EQ(affordable->statistics.tail_attempts, scalar->statistics.tail_attempts);
            EXPECT_GT(shared_batch_roots.size(), 1u);
            const auto shared_continued = static_cast<std::size_t>(
                std::count_if(shared_batch_roots.begin(), shared_batch_roots.end(),
                              [&](auto star) { return shared_later_roots.contains(star); }));
            EXPECT_GT(shared_continued, 1u);
            RecordProperty("shared_budget_later_root_batch", static_cast<int>(shared_continued));
            EXPECT_LE(first_shared_root_batch, 5u);
            EXPECT_LT(affordable->statistics.probe_batches, limited->statistics.probe_batches);
            RecordProperty("shared_budget_first_root_batch",
                           static_cast<int>(first_shared_root_batch));
            RecordProperty("shared_budget_probe_batches",
                           static_cast<int>(affordable->statistics.probe_batches));
            auto large_step_limit = PointDetectorPolicy{};
            large_step_limit.maximum_newton_steps = std::numeric_limits<unsigned>::max();
            const auto overflow_control = EvaluatePointDetector(
                catalogue, 1, sample, {}, large_step_limit, BulkSampler(sample));
            ASSERT_TRUE(overflow_control);
            EXPECT_EQ(overflow_control->rgb, scalar->rgb);
            EXPECT_EQ(overflow_control->estimated_error, scalar->estimated_error);
            EXPECT_EQ(overflow_control->statistics.probes, scalar->statistics.probes);
            EXPECT_GT(overflow_control->statistics.probe_batches,
                      limited->statistics.probe_batches);
            RecordProperty("scalar_root_probe_batches",
                           static_cast<int>(overflow_control->statistics.probe_batches));
            // Accepted trials at the final permitted iteration must stop
            // before another Newton operation or corrected validation ray.
            for (unsigned steps : {1u, 2u}) {
                SCOPED_TRACE(steps);
                auto exhausted_policy = PointDetectorPolicy{};
                exhausted_policy.minimum_depth = exhausted_policy.maximum_depth = 0;
                exhausted_policy.maximum_newton_steps = steps;
                const auto exhausted_scalar =
                    EvaluatePointDetector(catalogue, 1, sample, {}, exhausted_policy);
                const auto exhausted_bulk = EvaluatePointDetector(
                    catalogue, 1, sample, {}, exhausted_policy, BulkSampler(sample));
                ASSERT_FALSE(exhausted_scalar);
                ASSERT_FALSE(exhausted_bulk);
                EXPECT_EQ(exhausted_scalar.error().reason, PointDetectorFailure::Unresolved);
                EXPECT_EQ(exhausted_bulk.error().reason, exhausted_scalar.error().reason);
                const auto& work = exhausted_bulk.error().statistics;
                const auto& scalar_work = exhausted_scalar.error().statistics;
                EXPECT_EQ(work.newton_steps, steps * entries.size());
                EXPECT_EQ(work.roots, 0u);
                EXPECT_EQ(work.probes, kPointDetectorProbeBatchSize + steps * entries.size());
                EXPECT_EQ(work.probes, scalar_work.probes);
                EXPECT_EQ(work.probe_requests, scalar_work.probe_requests);
                EXPECT_EQ(work.newton_steps, scalar_work.newton_steps);
                EXPECT_EQ(work.inner_attempts, scalar_work.inner_attempts);
                EXPECT_EQ(work.tail_attempts, scalar_work.tail_attempts);
                EXPECT_LT(work.probe_batches, scalar_work.probe_batches);
            }
            // The geometry nodes are visible, but every nonzero trial for
            // these stars lies in the controlled provider's visibility hole.
            // All 12 half-weight trials must keep the same independent roots.
            const PointDetectorSampler backtrack_sample = [](DetectorCoordinate z) {
                auto point = RootCohortProbe(z);
                const double radius = std::hypot(z[0], z[1]);
                point.visible = radius == 0 || radius >= 1;
                return point;
            };
            auto backtrack_policy = PointDetectorPolicy{};
            backtrack_policy.minimum_depth = backtrack_policy.maximum_depth = 0;
            std::vector<DetectorCoordinate> full_steps, half_steps;
            std::size_t backtrack_batches = 0;
            const auto backtrack_scalar =
                EvaluatePointDetector(catalogue, 1, backtrack_sample, {}, backtrack_policy);
            const auto backtrack_bulk = EvaluatePointDetector(
                catalogue, 1, backtrack_sample, {}, backtrack_policy,
                [&](std::span<const DetectorCoordinate> coordinates) {
                    if (++backtrack_batches == 2)
                        full_steps.assign(coordinates.begin(), coordinates.end());
                    if (backtrack_batches == 3)
                        half_steps.assign(coordinates.begin(), coordinates.end());
                    return BulkSampler(backtrack_sample)(coordinates);
                });
            ASSERT_FALSE(backtrack_scalar);
            ASSERT_FALSE(backtrack_bulk);
            EXPECT_EQ(backtrack_scalar.error().reason, PointDetectorFailure::Unresolved);
            EXPECT_EQ(backtrack_bulk.error().reason, backtrack_scalar.error().reason);
            ASSERT_GT(full_steps.size(), 1u);
            ASSERT_EQ(half_steps.size(), full_steps.size());
            for (std::size_t i = 0; i < full_steps.size(); ++i)
                EXPECT_EQ(half_steps[i],
                          (DetectorCoordinate{.5 * full_steps[i][0], .5 * full_steps[i][1]}));
            const auto& work = backtrack_bulk.error().statistics;
            const auto& scalar_work = backtrack_scalar.error().statistics;
            EXPECT_EQ(work.cells, 1u);
            EXPECT_EQ(work.roots, 0u);
            EXPECT_EQ(work.newton_steps, entries.size());
            EXPECT_EQ(work.probe_requests, kPointDetectorProbeBatchSize + 12 * entries.size());
            EXPECT_EQ(work.probes, scalar_work.probes);
            EXPECT_EQ(work.probe_requests, scalar_work.probe_requests);
            EXPECT_EQ(work.newton_steps, scalar_work.newton_steps);
            EXPECT_EQ(work.inner_attempts, scalar_work.inner_attempts);
            EXPECT_EQ(work.tail_attempts, scalar_work.tail_attempts);
            EXPECT_LT(work.probe_batches, scalar_work.probe_batches);
            RecordProperty("distinct_backtracked_searches", static_cast<int>(half_steps.size()));
        }
    }
}

TEST(PointSourceDetector, BulkProbesPreserveSharedAndOriginalCoordinateTransforms) {
    core::StarfieldSpatialIndex catalogue(
        {Star(.2 * kScale, .3 * kScale), Star(-.7 * kScale, -.4 * kScale)});
    const std::array<PointDetectorFootprint, 2> footprints{
        {{{.3, -.2}, {{{.7, .12}, {-.2, 1.1}}}}, {{-.5, .1}, {{{.8, -.3}, {.2, .9}}}}}};
    const PointDetectorSampler sample = [](DetectorCoordinate q) {
        auto point = Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
        point.camera_over_source_frequency = std::exp(.02 * q[0]);
        point.transmission = .5 + .01 * q[1];
        return point;
    };
    // Two footprints exercise the common chart; one exercises the original
    // rotated/sheared Gaussian leaf used after splitting failed discovery.
    for (std::size_t count : {1u, 2u}) {
        const auto scalar = EvaluatePointDetectorGroup(
            catalogue, 1, std::span(footprints).first(count), sample, {});
        const auto bulk = EvaluatePointDetectorGroup(
            catalogue, 1, std::span(footprints).first(count), sample, {}, {}, BulkSampler(sample));
        ASSERT_TRUE(scalar);
        ASSERT_TRUE(bulk);
        EXPECT_EQ(bulk->statistics.probes, scalar->statistics.probes);
        EXPECT_LT(bulk->statistics.probe_batches, scalar->statistics.probe_batches);
        for (std::size_t i = 0; i < count; ++i) {
            EXPECT_EQ(bulk->samples[i].rgb, scalar->samples[i].rgb);
            EXPECT_EQ(bulk->samples[i].estimated_error, scalar->samples[i].estimated_error);
        }
    }
}

TEST(PointSourceDetector, BulkFailureAndCancellationNeverPublishPartialRadiance) {
    core::StarfieldSpatialIndex catalogue({Star(0, 0)});
    const PointDetectorSampler sample = [](DetectorCoordinate) { return PointDetectorProbe{}; };
    for (int mode = 0; mode < 4; ++mode) {
        bool cancelled = false;
        const PointDetectorProbeBatchSampler batch =
            [&](std::span<const DetectorCoordinate> coordinates) {
                PointDetectorProbeBatch values(coordinates.size());
                for (auto& value : values) {
                    value->inner_attempts = 7;
                    value->tail_attempts = 3;
                }
                if (mode == 0) values.pop_back();
                if (mode == 1) values[4] = std::unexpected(PointDetectorFailure::TraceFailed);
                if (mode == 2) cancelled = true;
                if (mode == 3) {
                    values[4]->visible = true;
                    values[4]->direction = {0, 0, 0};
                }
                return values;
            };
        const auto result =
            EvaluatePointDetector(catalogue, 1, sample, [&] { return cancelled; }, {}, batch);
        ASSERT_FALSE(result);
        constexpr std::array reasons{
            PointDetectorFailure::InvalidInput, PointDetectorFailure::TraceFailed,
            PointDetectorFailure::Cancelled, PointDetectorFailure::Arithmetic};
        EXPECT_EQ(result.error().reason, reasons[mode]);
        EXPECT_EQ(result.error().statistics.probes, kPointDetectorProbeBatchSize);
        if (mode == 1) {
            EXPECT_EQ(result.error().statistics.inner_attempts, 7u * 12);
            EXPECT_EQ(result.error().statistics.tail_attempts, 3u * 12);
        }
    }
    std::size_t calls = 0;
    auto policy = PointDetectorPolicy{};
    policy.maximum_probes = kPointDetectorProbeBatchSize - 1;
    const auto limited = EvaluatePointDetector(catalogue, 1, sample, {}, policy,
                                               [&](std::span<const DetectorCoordinate>) {
                                                   ++calls;
                                                   return PointDetectorProbeBatch{};
                                               });
    ASSERT_FALSE(limited);
    EXPECT_EQ(limited.error().reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(limited.error().work_limit, PointDetectorWorkLimit::Probes);
    EXPECT_EQ(calls, 0u);
    EXPECT_EQ(limited.error().statistics.probes, 0u);

    const PointDetectorFootprint footprint{{10, 20}, {{{2, -.5}, {1, 3}}}};
    const std::array footprints{footprint};
    const PointDetectorSampler unexpected_probe = [&](DetectorCoordinate) {
        ++calls;
        return std::unexpected(PointDetectorFailure::TraceFailed);
    };
    bool terminate = false, cancel_when_certified = false;
    const PointDetectorDarkCell certified_dark = [&](const DetectorCoordinate& lower,
                                                     const DetectorCoordinate& upper, unsigned) {
        // The original circular support is enclosed in [-4,4]^2 before
        // the rotated/sheared footprint is passed to the prover.
        EXPECT_LE(lower[0], 0);
        EXPECT_LE(lower[1], 4);
        EXPECT_GE(upper[0], 20);
        EXPECT_GE(upper[1], 36);
        terminate = cancel_when_certified;
        return true;
    };
    const auto dark = EvaluatePointDetectorGroup(catalogue, 1, footprints, unexpected_probe, {},
                                                 policy, {}, certified_dark);
    ASSERT_TRUE(dark);
    EXPECT_EQ(dark->samples[0].rgb, (std::array<double, 3>{}));
    EXPECT_EQ(dark->statistics.probes, 0u);
    EXPECT_EQ(calls, 0u);
    cancel_when_certified = true;
    const auto cancelled_dark = EvaluatePointDetectorGroup(
        catalogue, 1, footprints, unexpected_probe, [&] { return terminate; }, policy, {},
        certified_dark);
    ASSERT_FALSE(cancelled_dark);
    EXPECT_EQ(cancelled_dark.error().reason, PointDetectorFailure::Cancelled);
    EXPECT_EQ(calls, 0u);

    core::StarfieldSpatialIndex cohort_catalogue(RootCohortStars());
    for (int mode = 0; mode < 7; ++mode) {
        SCOPED_TRACE(mode);
        bool cancelled = false, cohort_returned = false;
        std::size_t batches = 0;
        bool inside_batch = false;
        std::size_t scalar_queries = 0;
        std::set<std::size_t> preceding_stars;
        const auto entries = RootCohortStars();
        const auto image_identity = [&](DetectorCoordinate q) -> std::optional<std::size_t> {
            for (std::size_t i = 0; i < entries.size(); ++i) {
                const double x = entries[i].direction_y / double(entries[i].direction_x) / kScale;
                const double root_x = 2 * x / (1 + std::sqrt(1 + .08 * x));
                const double root_y =
                    entries[i].direction_z / double(entries[i].direction_x) / kScale;
                if (std::abs(q[0] - root_x) < .02 && std::abs(q[1] - root_y) < .02) return i;
            }
            return std::nullopt;
        };
        const PointDetectorSampler cohort_sample =
            [&](DetectorCoordinate q) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            if (!inside_batch) ++scalar_queries;
            if (mode == 5 && cohort_returned)
                return std::unexpected(PointDetectorFailure::Arithmetic);
            return RootCohortProbe(q);
        };
        const PointDetectorProbeBatchSampler cohort_batch =
            [&](std::span<const DetectorCoordinate> coordinates) {
                ++batches;
                if (batches > 2) {
                    // The failed fifth row cannot cause new work for later
                    // catalogue stars while the four preceding roots finish.
                    EXPECT_LE(coordinates.size(), 4u);
                    for (const auto q : coordinates) {
                        const auto star = image_identity(q);
                        EXPECT_TRUE(star && preceding_stars.contains(*star));
                    }
                }
                inside_batch = true;
                auto values = BulkSampler(cohort_sample)(coordinates);
                inside_batch = false;
                if (batches == 2) {
                    EXPECT_EQ(coordinates.size(), kPointDetectorProbeBatchSize);
                    if (coordinates.size() != kPointDetectorProbeBatchSize) return values;
                    for (std::size_t i = 0; i < 4; ++i) {
                        const auto star = image_identity(coordinates[i]);
                        EXPECT_TRUE(star);
                        if (star) preceding_stars.insert(*star);
                    }
                    if (mode == 0 || mode == 5 || mode == 6)
                        values[4] = std::unexpected(PointDetectorFailure::TraceFailed);
                    if (mode == 1) values.pop_back();
                    if (mode == 2) cancelled = true;
                    if (mode == 3) values[4]->direction = {0, 0, 0};
                    if (mode == 4)
                        for (auto& value : values)
                            value = std::unexpected(PointDetectorFailure::TraceFailed);
                    cohort_returned = true;
                }
                return values;
            };
        const auto declined = EvaluatePointDetector(
            cohort_catalogue, mode == 6 ? std::numeric_limits<double>::max() : 1, cohort_sample,
            [&] { return cancelled; }, {}, cohort_batch);
        ASSERT_FALSE(declined);
        constexpr std::array reasons{
            PointDetectorFailure::TraceFailed, PointDetectorFailure::InvalidInput,
            PointDetectorFailure::Cancelled,   PointDetectorFailure::Arithmetic,
            PointDetectorFailure::TraceFailed, PointDetectorFailure::Arithmetic,
            PointDetectorFailure::Arithmetic};
        EXPECT_EQ(declined.error().reason, reasons[mode]);
        if (mode == 1 || mode == 2 || mode == 4)
            EXPECT_EQ(batches, 2u);
        else
            EXPECT_GT(batches, 2u);
        EXPECT_EQ(scalar_queries, 0u);
        const auto& work = declined.error().statistics;
        EXPECT_EQ(work.probe_batches, batches);
        EXPECT_GE(work.probes, 2 * kPointDetectorProbeBatchSize);
        const auto known_successful = mode == 0 || mode == 6 ? work.probes - 1
                                      : mode == 1            ? work.probes - 1
                                      : mode == 4            ? kPointDetectorProbeBatchSize
                                      : mode == 5            ? 2 * kPointDetectorProbeBatchSize - 1
                                                             : work.probes;
        EXPECT_EQ(work.inner_attempts, 7 * known_successful);
        EXPECT_EQ(work.tail_attempts, 3 * known_successful);
        if (mode == 6) {
            // The preceding root must reach photometry before the later
            // TraceFailed answer is exposed. Its radiance is unrepresentable.
            EXPECT_EQ(work.roots, 1u);
            const auto scalar_overflow = EvaluatePointDetector(
                cohort_catalogue, std::numeric_limits<double>::max(), RootCohortProbe, {});
            ASSERT_FALSE(scalar_overflow);
            EXPECT_EQ(scalar_overflow.error().reason, PointDetectorFailure::Arithmetic);
        }
    }

    // A controlled provider makes the first star's next request coincide
    // exactly with a failed ray already submitted for the second star.
    // Nearby derivatives accommodate host libm rounding without copying the
    // search transitions into the fixture; an exact alias must be observed.
    // The spatial index visits increasing longitude: 45 degrees precedes 90.
    auto first = Star(1, 0), second = Star(0, 0);
    second.direction_x = 0;
    second.direction_y = 1;
    core::StarfieldSpatialIndex alias_catalogue({first, second});
    auto alias_policy = PointDetectorPolicy{};
    alias_policy.minimum_depth = alias_policy.maximum_depth = 0;
    alias_policy.maximum_linearization_residual = .999;
    bool observed_alias = false;
    double derivative = std::numbers::pi / 2;
    for (int neighbour = 0; neighbour < 8 && !observed_alias; ++neighbour) {
        SCOPED_TRACE(neighbour);
        std::size_t failed_visits = 0, alias_batches = 0;
        const PointDetectorSampler alias_sample =
            [&](DetectorCoordinate q) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            if (q == DetectorCoordinate{.5, 0}) {
                ++failed_visits;
                return std::unexpected(failed_visits == 1 ? PointDetectorFailure::TraceFailed
                                                          : PointDetectorFailure::Arithmetic);
            }
            auto value = RootCohortProbe(q);
            value.source_derivative = {{{std::numbers::pi, 0}, {0, std::numbers::pi}}};
            if (q == DetectorCoordinate{.25, 0}) {
                value.direction = {std::cos(std::numbers::pi / 8), std::sin(std::numbers::pi / 8),
                                   0};
                // At this longitude the stable basis is +Z followed by
                // decreasing longitude; the film derivative changes basis.
                value.source_derivative = {{{0, derivative}, {-derivative, 0}}};
            }
            return value;
        };
        const auto alias =
            EvaluatePointDetector(alias_catalogue, 1, alias_sample, {}, alias_policy,
                                  [&](std::span<const DetectorCoordinate> coordinates) {
                                      ++alias_batches;
                                      return BulkSampler(alias_sample)(coordinates);
                                  });
        ASSERT_FALSE(alias);
        EXPECT_EQ(alias.error().reason, PointDetectorFailure::TraceFailed);
        const auto& work = alias.error().statistics;
        observed_alias = work.probe_requests == kPointDetectorProbeBatchSize + 3;
        if (observed_alias) {
            EXPECT_EQ(failed_visits, 1u);
            EXPECT_EQ(alias_batches, 2u);
            EXPECT_EQ(work.probes, kPointDetectorProbeBatchSize + 2);
            EXPECT_EQ(work.newton_steps, 3u);
            EXPECT_EQ(work.inner_attempts, 7 * (work.probes - 1));
            EXPECT_EQ(work.tail_attempts, 3 * (work.probes - 1));
            RecordProperty("failed_coordinate_alias_neighbour", neighbour);
        }
        derivative = std::nextafter(derivative, 0.0);
    }
    EXPECT_TRUE(observed_alias);
}

TEST(PointSourceDetector, SharedDiscoveryPreservesDistinctGaussianShapesAndTransfer) {
    core::StarfieldSpatialIndex catalogue(
        {Star(.1 * kScale, .2 * kScale), Star(-1.7 * kScale, -.4 * kScale),
         Star(.6 * kScale, 2.2 * kScale), Star(4.6 * kScale, 0), Star(-5 * kScale, 0)});
    std::vector<PointDetectorFootprint> footprints;
    for (int y = 0; y < 4; ++y)
        for (int x = 0; x < 4; ++x)
            footprints.push_back(
                {{x - 1.5, y - 1.5}, {{{.7 + .05 * x, .3}, {-.2, 1.1 - .03 * y}}}});
    const PointDetectorSampler sample = [](DetectorCoordinate q) {
        auto point = Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
        point.camera_over_source_frequency = std::exp(.1 * q[0]);
        point.transmission = .5 + .02 * q[1];
        return point;
    };
    const auto result =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    ASSERT_EQ(result->samples.size(), footprints.size());
    std::size_t separate_probes = 0;
    for (std::size_t i = 0; i < footprints.size(); ++i) {
        const auto& footprint = footprints[i];
        const auto& m = footprint.chart_from_standard;
        const double determinant = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        std::array<double, 3> expected{};
        for (const auto& star : catalogue.Stars()) {
            const double x = double(star.direction_y) / star.direction_x;
            const double y = double(star.direction_z) / star.direction_x;
            const double u = x / kScale - footprint.centre[0];
            const double v = y / kScale - footprint.centre[1];
            const DetectorCoordinate original{(m[1][1] * u - m[0][1] * v) / determinant,
                                              (-m[1][0] * u + m[0][0] * v) / determinant};
            const auto contribution = Expected(
                star, original, determinant * kScale * kScale / std::pow(1 + x * x + y * y, 1.5),
                std::exp(.1 * x / kScale), .5 + .02 * y / kScale);
            for (int channel = 0; channel < 3; ++channel)
                expected[channel] += contribution[channel];
        }
        const auto separate = EvaluatePointDetector(
            catalogue, 1,
            [&](DetectorCoordinate z) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
                auto point = sample({footprint.centre[0] + m[0][0] * z[0] + m[0][1] * z[1],
                                     footprint.centre[1] + m[1][0] * z[0] + m[1][1] * z[1]});
                if (!point) return point;
                const auto original = point->source_derivative;
                for (int row = 0; row < 2; ++row)
                    for (int column = 0; column < 2; ++column)
                        point->source_derivative[row][column] =
                            original[row][0] * m[0][column] + original[row][1] * m[1][column];
                return point;
            },
            [] { return false; });
        ASSERT_TRUE(separate);
        separate_probes += separate->statistics.probes;
        for (int channel = 0; channel < 3; ++channel) {
            EXPECT_NEAR(result->samples[i].rgb[channel], expected[channel],
                        2e-6 * expected[channel]);
            EXPECT_NEAR(result->samples[i].rgb[channel], separate->rgb[channel],
                        2e-6 * expected[channel]);
            EXPECT_LE(result->samples[i].estimated_error[channel],
                      1e-7 + 1e-3 * result->samples[i].rgb[channel]);
        }
    }
    EXPECT_LT(result->statistics.probes * 4, separate_probes);
    RecordProperty("shared_probes", static_cast<int>(result->statistics.probes));
    RecordProperty("separate_probes", static_cast<int>(separate_probes));
}

TEST(PointSourceDetector, ThousandFootprintsShareDiscoveryWithoutChangingTheirKernels) {
    std::vector<core::StarEntry> stars;
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 8; ++x)
            stars.push_back(Star((-14 + 4 * x + .17) * kScale, (-14 + 4 * y - .23) * kScale));
    core::StarfieldSpatialIndex catalogue(std::move(stars));
    std::vector<PointDetectorFootprint> footprints;
    for (int y = 0; y < 32; ++y)
        for (int x = 0; x < 32; ++x)
            footprints.push_back(
                {{x - 15.5, y - 15.5}, {{{.7 + .005 * x, .12}, {-.08, .9 - .003 * y}}}});
    const auto result = EvaluatePointDetectorGroup(
        catalogue, 1, footprints,
        [](DetectorCoordinate q) {
            auto point = Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
            point.camera_over_source_frequency = std::exp(.01 * q[0]);
            point.transmission = .5 + .005 * q[1];
            return point;
        },
        [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    ASSERT_EQ(result->samples.size(), 1024u);
    for (std::size_t i = 0; i < footprints.size(); ++i) {
        const auto& footprint = footprints[i];
        const auto& m = footprint.chart_from_standard;
        const double determinant = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        std::array<double, 3> expected{};
        for (const auto& star : catalogue.Stars()) {
            const double x = double(star.direction_y) / star.direction_x;
            const double y = double(star.direction_z) / star.direction_x;
            const double u = x / kScale - footprint.centre[0];
            const double v = y / kScale - footprint.centre[1];
            const DetectorCoordinate original{(m[1][1] * u - m[0][1] * v) / determinant,
                                              (-m[1][0] * u + m[0][0] * v) / determinant};
            const auto contribution = Expected(
                star, original, determinant * kScale * kScale / std::pow(1 + x * x + y * y, 1.5),
                std::exp(.01 * x / kScale), .5 + .005 * y / kScale);
            for (int channel = 0; channel < 3; ++channel)
                expected[channel] += contribution[channel];
        }
        for (int channel = 0; channel < 3; ++channel) {
            EXPECT_NEAR(result->samples[i].rgb[channel], expected[channel],
                        2e-6 * expected[channel]);
            EXPECT_LE(result->samples[i].estimated_error[channel],
                      1e-7 + 1e-3 * result->samples[i].rgb[channel]);
        }
    }
    // Fewer than two probes per footprint on this smooth map, rather than
    // hundreds per pixel. The separate 16-packet comparison tests actual reuse.
    EXPECT_LT(result->statistics.probes, 2048u);
    RecordProperty("shared_probes", static_cast<int>(result->statistics.probes));
}

TEST(PointSourceDetector, GroupSplitsAnUnrepresentedGapAndKeepsOriginalOutputOrder) {
    std::vector<PointDetectorFootprint> footprints;
    std::vector<core::StarEntry> stars;
    // Interleave both clusters so a split must restore caller order.
    for (int y = 0; y < 4; ++y)
        for (int x = 0; x < 2; ++x)
            for (int side : {-1, 1}) {
                const DetectorCoordinate q{12 * side + .6 * (x - .5), .6 * (y - 1.5)};
                footprints.push_back({q, {{{.2, 0}, {0, .2}}}});
                stars.push_back(Star(kScale * (q[0] + .11), kScale * (q[1] - .09)));
            }
    core::StarfieldSpatialIndex catalogue(std::move(stars));
    std::size_t calls = 0;
    const PointDetectorSampler sample =
        [&](DetectorCoordinate q) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
        ++calls;
        if (std::abs(q[0]) < 5) return std::unexpected(PointDetectorFailure::TraceFailed);
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    const auto common =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_FALSE(common);
    EXPECT_EQ(common.error().reason, PointDetectorFailure::TraceFailed);
    calls = 0;
    const auto result =
        EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason);
    EXPECT_EQ(result->statistics.probes, calls);
    EXPECT_LT(calls, 2000u);
    for (std::size_t i = 0; i < footprints.size(); ++i) {
        std::array<double, 3> expected{};
        for (const auto& star : catalogue.Stars()) {
            const double x = double(star.direction_y) / star.direction_x;
            const double y = double(star.direction_z) / star.direction_x;
            const auto contribution =
                Expected(star,
                         {(x / kScale - footprints[i].centre[0]) / .2,
                          (y / kScale - footprints[i].centre[1]) / .2},
                         .04 * kScale * kScale / std::pow(1 + x * x + y * y, 1.5));
            for (int channel = 0; channel < 3; ++channel)
                expected[channel] += contribution[channel];
        }
        for (int channel = 0; channel < 3; ++channel)
            EXPECT_NEAR(result->samples[i].rgb[channel], expected[channel],
                        2e-6 * expected[channel]);
    }
}

TEST(PointSourceDetector, AdjacentFourByFourBeamsShareOneImageDiscovery) {
    constexpr double sigma = .73;
    std::array<PointDetectorFootprint, 16> footprints;
    for (unsigned i = 0; i < footprints.size(); ++i)
        footprints[i] = {{double(3 - i % 4), double(3 - i / 4)}, {{{sigma, 0}, {0, sigma}}}};
    const PointDetectorSampler sample = [](DetectorCoordinate q) {
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    const std::array sources{Star(.76 * kScale, 1.73 * kScale), Star(.94 * kScale, 1.81 * kScale)};
    for (std::size_t count : {std::size_t{1}, sources.size()}) {
        SCOPED_TRACE(count);
        const core::StarfieldSpatialIndex catalogue(
            std::vector<core::StarEntry>(sources.begin(), sources.begin() + count));
        std::array<DetectorCoordinate, 2> film{};
        std::array<double, 2> determinant{};
        for (std::size_t i = 0; i < catalogue.Stars().size(); ++i) {
            const auto& star = catalogue.Stars()[i];
            const double x = double(star.direction_y) / star.direction_x;
            const double y = double(star.direction_z) / star.direction_x;
            film[i] = {x / kScale, y / kScale};
            determinant[i] = sigma * sigma * kScale * kScale / std::pow(1 + x * x + y * y, 1.5);
        }
        double widest_query = 0;
        bool proved_all = false;
        const PointDetectorCandidateQuery query = [&](const PointDetectorCell& cell, std::size_t&,
                                                      PointDetectorQueryMode,
                                                      std::span<const std::uint32_t> containing) {
            widest_query = std::max(widest_query, cell.upper[0] - cell.lower[0]);
            PointDetectorCandidates result;
            std::array<PointDetectorCell, kPointDetectorRegularImageCapacity> roots{};
            bool contained = true;
            for (std::uint32_t i = 0; i < count; ++i) {
                const PointDetectorCell root{{film[i][0] - 1e-10, film[i][1] - 1e-10},
                                             {film[i][0] + 1e-10, film[i][1] + 1e-10}};
                bool disjoint = false, interior = true;
                for (unsigned axis = 0; axis < 2; ++axis) {
                    disjoint |=
                        cell.upper[axis] < root.lower[axis] || root.upper[axis] < cell.lower[axis];
                    interior &=
                        cell.lower[axis] < root.lower[axis] && root.upper[axis] < cell.upper[axis];
                }
                if (disjoint) continue;
                if (!containing.empty()) {
                    EXPECT_NE(std::ranges::find(containing, i), containing.end());
                }
                contained &= interior;
                roots[result.count] = root;
                result.indices[result.count++] = i;
            }
            if (contained && result.count) {
                result.regular_roots = roots;
                proved_all |= result.count == count;
            }
            return std::optional{result};
        };
        const auto result = EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, {}, {},
                                                       {}, {}, {}, query);
        ASSERT_TRUE(result) << static_cast<int>(result.error().reason);
        EXPECT_TRUE(proved_all);
        EXPECT_LT(widest_query, 3.0);
        EXPECT_EQ(result->statistics.probes, 2 * count);
        PointDetectorPolicy terminal_policy;
        terminal_policy.minimum_depth = terminal_policy.maximum_depth = 2;
        const PointDetectorGroupedCellBound inconclusive =
            [](const PointDetectorFootprint&, std::span<const PointDetectorCell>,
               std::size_t&) -> std::optional<std::array<double, 3>> { return {}; };
        const PointDetectorCandidateQuery finer_query =
            [&](const PointDetectorCell& cell, std::size_t& remaining, PointDetectorQueryMode mode,
                std::span<const std::uint32_t> containing) {
                auto sources = query(cell, remaining, mode, containing);
                if (sources && cell.upper[0] - cell.lower[0] > .7) sources->regular_roots.reset();
                return sources;
            };
        const auto terminal =
            EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, terminal_policy, {},
                                       {}, {}, inconclusive, finer_query);
        ASSERT_TRUE(terminal) << static_cast<int>(terminal.error().reason);
        ASSERT_EQ(terminal->samples.size(), footprints.size());
        // The unpartitioned batch has a complete catalogue certificate
        // and traced roots even though it has no terminal-proof callback.
        PointDetectorPolicy batch_policy;
        batch_policy.maximum_depth = 1;
        batch_policy.maximum_cells = 2;
        const auto batch = EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, {},
                                                      batch_policy, {}, {}, query);
        ASSERT_TRUE(batch) << static_cast<int>(batch.error().reason);
        ASSERT_EQ(batch->samples.size(), footprints.size());
        EXPECT_EQ(batch->statistics.cells, 2U);
        EXPECT_EQ(batch->statistics.probes, 2 * count);
        for (std::size_t i = 0; i < footprints.size(); ++i) {
            const auto& centre = footprints[i].centre;
            std::array<double, 3> expected{};
            for (std::size_t j = 0; j < count; ++j) {
                const auto contribution =
                    Expected(catalogue.Stars()[j],
                             {(film[j][0] - centre[0]) / sigma, (film[j][1] - centre[1]) / sigma},
                             determinant[j]);
                for (unsigned channel = 0; channel < expected.size(); ++channel)
                    expected[channel] += contribution[channel];
            }
            for (unsigned channel = 0; channel < expected.size(); ++channel) {
                EXPECT_NEAR(result->samples[i].rgb[channel], expected[channel],
                            2e-6 * expected[channel]);
                EXPECT_NEAR(terminal->samples[i].rgb[channel], expected[channel],
                            2e-6 * expected[channel]);
                EXPECT_NEAR(batch->samples[i].rgb[channel], expected[channel],
                            2e-6 * expected[channel]);
            }
        }
    }
    // A certified image can lie inside the shared search region and
    // outside every original beam. It must not spend either root probe.
    for (const bool outside : {false, true}) {
        SCOPED_TRACE(outside);
        const core::StarfieldSpatialIndex catalogue(
            {Star((outside ? 5.97 : 5.84) * kScale, 1.2 * kScale)});
        const auto& star = catalogue.Stars().front();
        const double x = double(star.direction_y) / star.direction_x / kScale;
        const double y = double(star.direction_z) / star.direction_x / kScale;
        const PointDetectorCell root{{x - 1e-10, y - 1e-10}, {x + 1e-10, y + 1e-10}};
        bool offered = false;
        bool subdivided = false;
        const PointDetectorCandidateQuery query =
            [&](const PointDetectorCell& cell, std::size_t&, PointDetectorQueryMode mode,
                std::span<const std::uint32_t>) -> std::optional<PointDetectorCandidates> {
            PointDetectorCandidates result;
            for (unsigned axis = 0; axis < 2; ++axis)
                if (cell.upper[axis] < root.lower[axis] || root.upper[axis] < cell.lower[axis])
                    return result;
            if (mode == PointDetectorQueryMode::RefiningDiscovery) {
                subdivided = true;
                return PointDetectorCandidates{.subdivide = true};
            }
            offered = true;
            result.count = 1;
            result.indices[0] = 0;
            result.source_hull = root;
            result.regular_roots.emplace().front() = root;
            return result;
        };
        PointDetectorPolicy policy;
        policy.maximum_depth = 5;
        const PointDetectorGroupedCellBound unproved =
            [](const PointDetectorFootprint&, std::span<const PointDetectorCell>,
               std::size_t&) -> std::optional<std::array<double, 3>> { return {}; };
        const auto result = EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, policy,
                                                       {}, {}, {}, unproved, query);
        ASSERT_TRUE(result) << static_cast<int>(result.error().reason);
        ASSERT_TRUE(subdivided);
        ASSERT_TRUE(offered);
        EXPECT_EQ(result->statistics.probes, outside ? 0U : 2U);
        const auto illuminated = std::ranges::count_if(result->samples, [](const auto& beam) {
            return std::ranges::any_of(beam.rgb, [](double value) { return value > 0.0; });
        });
        EXPECT_EQ(illuminated, outside ? 0 : 1);
    }
}

TEST(PointSourceDetector, FourByFourProbeLoanPreservesCachedRaysAndCancellation) {
    const core::StarfieldSpatialIndex catalogue(std::vector<core::StarEntry>{});
    std::array<PointDetectorFootprint, 16> footprints;
    for (unsigned i = 0; i < footprints.size(); ++i)
        footprints[i] = {{double(i % 4), double(i / 4)}, {{{.73, 0}, {0, .73}}}};
    PointDetectorPolicy policy;
    policy.maximum_probes = 16;
    const PointDetectorCandidateQuery query = [](const PointDetectorCell& cell, std::size_t&,
                                                 PointDetectorQueryMode,
                                                 std::span<const std::uint32_t>) {
        // This tile needs real visibility samples at two levels. All other
        // tiles can prove that they have no catalogue sources.
        if (cell.lower[0] > -1.1 && cell.lower[1] > -1.1 && cell.upper[0] < 1.51 &&
            cell.upper[1] < 1.51 && cell.upper[0] - cell.lower[0] > 1.0)
            return std::optional<PointDetectorCandidates>{};
        return std::optional{PointDetectorCandidates{}};
    };
    std::set<DetectorCoordinate> coordinates;
    std::size_t calls = 0;
    const PointDetectorSampler sample = [&](DetectorCoordinate q) {
        ++calls;
        coordinates.insert(q);
        return PointDetectorProbe{};
    };
    const auto batch = BulkSampler(sample);
    const auto complete = EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, policy,
                                                     batch, {}, {}, {}, query);
    ASSERT_TRUE(complete) << static_cast<int>(complete.error().reason);
    EXPECT_EQ(complete->samples.size(), footprints.size());
    ASSERT_GT(calls, policy.maximum_probes);
    EXPECT_EQ(calls, coordinates.size());
    EXPECT_EQ(complete->statistics.probes, calls);
    EXPECT_LE(calls, footprints.size() * policy.maximum_probes);

    calls = 0;
    coordinates.clear();
    const auto cancelled = EvaluatePointDetectorGroup(
        catalogue, 1, footprints, sample, [&] { return calls > policy.maximum_probes; }, policy,
        batch, {}, {}, {}, query);
    ASSERT_FALSE(cancelled);
    EXPECT_EQ(cancelled.error().reason, PointDetectorFailure::Cancelled);
    EXPECT_GT(calls, policy.maximum_probes);
    EXPECT_EQ(calls, coordinates.size());
    EXPECT_EQ(cancelled.error().statistics.probes, calls);
}

TEST(PointSourceDetector, SharedTerminalCellChargesOmissionToEachOriginalBeam) {
    const core::StarfieldSpatialIndex catalogue(std::vector<core::StarEntry>{});
    std::array<PointDetectorFootprint, 16> footprints;
    for (unsigned i = 0; i < footprints.size(); ++i)
        footprints[i].centre = {double(i % 4), double(i / 4)};
    const PointDetectorSampler sample = [](DetectorCoordinate q) {
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    PointDetectorPolicy policy;
    policy.minimum_depth = policy.maximum_depth = 2;
    policy.maximum_probes = kPointDetectorProbeBatchSize;
    enum class CatalogueResult { Unknown, Empty, InadmissibleImage };
    for (const auto& [catalogue_result, bound] :
         {std::pair{CatalogueResult::Unknown, 0.0}, std::pair{CatalogueResult::Unknown, 1e-12},
          std::pair{CatalogueResult::Empty, 1e-12},
          std::pair{CatalogueResult::InadmissibleImage, 0.0},
          std::pair{CatalogueResult::InadmissibleImage, 1e-12},
          std::pair{CatalogueResult::Unknown, policy.absolute_rgb_error * .75},
          std::pair{CatalogueResult::Unknown, -1e-12}}) {
        const bool catalogue_proves_empty = catalogue_result == CatalogueResult::Empty;
        std::set<DetectorCoordinate> checked;
        std::size_t visits = 0;
        std::size_t terminal_queries = 0;
        std::size_t positive_cells = 0;
        const PointDetectorCandidateQuery unproved = [&](const PointDetectorCell& cell,
                                                         std::size_t& remaining,
                                                         PointDetectorQueryMode mode,
                                                         std::span<const std::uint32_t>) {
            if (mode == PointDetectorQueryMode::Terminal) {
                ++terminal_queries;
                ++visits;
                --remaining;
                if (catalogue_proves_empty) return std::optional{PointDetectorCandidates{}};
                if (catalogue_result == CatalogueResult::InadmissibleImage) {
                    PointDetectorCandidates result;
                    result.count = 1;
                    const DetectorCoordinate centre{std::midpoint(cell.lower[0], cell.upper[0]),
                                                    std::midpoint(cell.lower[1], cell.upper[1])};
                    result.regular_roots.emplace().front() = {centre, centre};
                    return std::optional{result};
                }
            }
            return std::optional<PointDetectorCandidates>{};
        };
        const PointDetectorGroupedCellBound rgb_bound =
            [&](const PointDetectorFootprint& beam, std::span<const PointDetectorCell>,
                std::size_t& remaining) -> std::optional<std::array<double, 3>> {
            checked.insert(beam.centre);
            ++visits;
            --remaining;
            if (beam.centre != DetectorCoordinate{3, 3}) return std::array{0.0, 0.0, 0.0};
            ++positive_cells;
            return std::array{bound, bound * .25, 0.0};
        };
        const auto result =
            EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, {}, policy,
                                       BulkSampler(sample), {}, {}, rgb_bound, unproved);
        EXPECT_GT(terminal_queries, 0U);
        EXPECT_EQ(checked.size(), catalogue_proves_empty ? 0 : footprints.size());
        const double expected = catalogue_proves_empty ? 0.0 : positive_cells * bound;
        if (expected >= 0.0 && expected < policy.absolute_rgb_error) {
            ASSERT_TRUE(result) << static_cast<int>(result.error().reason);
            EXPECT_EQ(result->statistics.candidate_visits, visits);
            EXPECT_EQ(result->samples.size(), footprints.size());
            for (std::size_t i = 0; i + 1 < result->samples.size(); ++i) {
                const auto& beam = result->samples[i];
                EXPECT_EQ(beam.rgb, (std::array<double, 3>{}));
                EXPECT_EQ(beam.estimated_error, (std::array<double, 3>{}));
            }
            const auto& last = result->samples.back();
            EXPECT_EQ(last.rgb, (std::array<double, 3>{}));
            EXPECT_GE(last.estimated_error[0], expected);
            EXPECT_LE(last.estimated_error[0], expected * (1.0 + 1e-12));
            EXPECT_GE(last.estimated_error[1], expected * .25);
            EXPECT_LE(last.estimated_error[1], expected * .25 * (1.0 + 1e-12));
            EXPECT_EQ(last.estimated_error[2], 0.0);
        } else {
            ASSERT_FALSE(result);
            EXPECT_EQ(result.error().reason, PointDetectorFailure::WorkLimit);
            EXPECT_EQ(result.error().statistics.candidate_visits, visits);
            if (bound >= 0.0) {
                EXPECT_GT(positive_cells, 1U);
            }
        }
    }
}

TEST(PointSourceDetector, SharedFilmOmissionPreservesOriginalErrorsAndFallback) {
    using Rgb = std::array<double, 3>;
    const core::StarfieldSpatialIndex catalogue(std::vector<core::StarEntry>{});
    std::array<PointDetectorFootprint, 16> beams;
    for (unsigned i = 0; i < beams.size(); ++i) beams[i].centre = {double(i % 4), double(i / 4)};
    const PointDetectorSampler sample = [](const DetectorCoordinate& q) {
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    PointDetectorPolicy policy;
    policy.minimum_depth = policy.maximum_depth = 2;
    policy.maximum_probes = kPointDetectorProbeBatchSize;
    struct Run {
        std::expected<PointDetectorBatchResult, PointDetectorError> result;
        std::size_t visits, separate, shared;
    };
    enum class Proof { Separate, Shared, Malformed };
    const auto run = [&](Proof proof) -> Run {
        std::size_t visits = 0, separate = 0, shared = 0;
        const auto debit = [&](std::size_t& remaining) {
            EXPECT_GT(remaining, 0U);
            --remaining;
            ++visits;
        };
        const PointDetectorCandidateQuery unproved =
            [&](const PointDetectorCell&, std::size_t& remaining, PointDetectorQueryMode mode,
                std::span<const std::uint32_t>) -> std::optional<PointDetectorCandidates> {
            if (mode == PointDetectorQueryMode::Terminal) debit(remaining);
            return {};
        };
        const auto bound = [](const PointDetectorFootprint& beam, const PointDetectorCell& cell) {
            const double x = std::clamp(0.0, cell.lower[0], cell.upper[0]);
            const double y = std::clamp(0.0, cell.lower[1], cell.upper[1]);
            return beam.centre == DetectorCoordinate{3, 3} && x * x + y * y <= 16
                       ? Rgb{1e-12, .5e-12, 0.0}
                       : Rgb{};
        };
        const PointDetectorGroupedCellBound independent =
            [&](const PointDetectorFootprint& beam, std::span<const PointDetectorCell> cells,
                std::size_t& remaining) {
                debit(remaining);
                ++separate;
                return std::optional{bound(beam, cells.front())};
            };
        PointDetectorSharedCellBound common;
        if (proof != Proof::Separate)
            common = [&](const PointDetectorCell&, std::span<const PointDetectorBoundBeam> active,
                         std::size_t& remaining) -> std::optional<std::vector<Rgb>> {
                debit(remaining);
                ++shared;
                std::vector<Rgb> bounds;
                if (proof == Proof::Shared)
                    for (const auto& beam : active)
                        bounds.push_back(bound(beam.footprint.get(), beam.standard));
                return bounds;
            };
        auto result =
            EvaluatePointDetectorGroup(catalogue, 1, beams, sample, {}, policy, BulkSampler(sample),
                                       {}, {}, independent, unproved, common);
        return {std::move(result), visits, separate, shared};
    };
    const auto separate = run(Proof::Separate), shared = run(Proof::Shared),
               malformed = run(Proof::Malformed);
    for (const auto* candidate : {&separate, &shared, &malformed}) {
        ASSERT_TRUE(candidate->result);
        EXPECT_EQ(candidate->result->statistics.candidate_visits, candidate->visits);
        ASSERT_EQ(candidate->result->samples.size(), beams.size());
        for (std::size_t i = 0; i < beams.size(); ++i) {
            const auto& result = candidate->result->samples[i];
            EXPECT_EQ(result.rgb, Rgb{});
            EXPECT_EQ(result.estimated_error, separate.result->samples[i].estimated_error);
            if (i + 1 == beams.size())
                EXPECT_GT(result.estimated_error[0], 0.0);
            else
                EXPECT_EQ(result.estimated_error, Rgb{});
        }
    }
    EXPECT_GT(shared.shared, 0U);
    EXPECT_GT(malformed.shared, 0U);
    EXPECT_LT(shared.separate, malformed.separate);
    EXPECT_LT(shared.visits, separate.visits);
}

TEST(PointSourceDetector, NewlyDetectedHiddenRegionRetainsOriginalSamplingDepth) {
    core::StarfieldSpatialIndex catalogue({Star(.1, .1)});
    std::array<PointDetectorFootprint, 2> footprints{};
    footprints[0].centre = {-3, 0};
    footprints[1].centre = {3, 0};
    const PointDetectorSampler visible = [](DetectorCoordinate q) {
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    const auto baseline = EvaluatePointDetectorBatch(catalogue, 1, footprints, visible, {});
    ASSERT_TRUE(baseline);
    const auto hidden = EvaluatePointDetectorBatch(
        catalogue, 1, footprints,
        [&](DetectorCoordinate q) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            // First encountered by a staggered validation sample after the
            // coarse/fine cells appeared entirely visible. A zero catalogue
            // sum must not let that late discovery bypass visibility depth.
            if (std::hypot(q[0] - 1.75 * .315, q[1] - 1.75 * .195) < 1e-4)
                return PointDetectorProbe{};
            return visible(q);
        },
        {});
    ASSERT_TRUE(hidden);
    EXPECT_GT(hidden->statistics.probes, baseline->statistics.probes);
    for (const auto& value : hidden->samples) EXPECT_EQ(value.rgb, (std::array<double, 3>{}));
}

TEST(PointSourceDetector, FailedSharingHasABoundedBudgetBeforeOriginalHiddenPackets) {
    core::StarfieldSpatialIndex catalogue({Star(0, 0)});
    const PointDetectorSampler hidden = [](DetectorCoordinate) {
        PointDetectorProbe point;
        point.inner_attempts = 7;
        point.tail_attempts = 3;
        return point;
    };
    const auto original = EvaluatePointDetector(catalogue, 1, hidden, [] { return false; });
    ASSERT_TRUE(original);
    std::vector<PointDetectorFootprint> footprints;
    for (int y = 0; y < 4; ++y)
        for (int x = 0; x < 4; ++x)
            footprints.push_back({{double(x), double(y)}, {{{.25, 0}, {0, .25}}}});
    const auto result =
        EvaluatePointDetectorGroup(catalogue, 1, footprints, hidden, [] { return false; });
    ASSERT_TRUE(result);
    const auto separate_probes = original->statistics.probes * footprints.size();
    EXPECT_GT(result->statistics.probes, separate_probes);
    EXPECT_LE(result->statistics.probes, separate_probes + 2048);
    EXPECT_EQ(result->statistics.inner_attempts, 7 * result->statistics.probes);
    EXPECT_EQ(result->statistics.tail_attempts, 3 * result->statistics.probes);
    for (const auto& value : result->samples) EXPECT_EQ(value.rgb, (std::array<double, 3>{}));
}

TEST(PointSourceDetector, GroupNeverPublishesEarlierLeavesAfterFailureOrCancellation) {
    core::StarfieldSpatialIndex catalogue({Star(-.01, 0)});
    std::array<PointDetectorFootprint, 2> footprints{
        {{{-10, 0}, {{{.1, 0}, {0, .1}}}}, {{10, 0}, {{{.1, 0}, {0, .1}}}}}};
    std::size_t calls = 0;
    const PointDetectorSampler sample =
        [&](DetectorCoordinate q) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
        ++calls;
        if (q[0] >= 0) return std::unexpected(PointDetectorFailure::TraceFailed);
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    const auto failure =
        EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_FALSE(failure);
    EXPECT_EQ(failure.error().reason, PointDetectorFailure::TraceFailed);
    EXPECT_GT(failure.error().statistics.probes, 600u);
    EXPECT_EQ(failure.error().statistics.probes, calls);
    calls = 0;
    const auto cancelled =
        EvaluatePointDetectorGroup(catalogue, 1, footprints, sample, [&] { return calls > 500; });
    ASSERT_FALSE(cancelled);
    EXPECT_EQ(cancelled.error().reason, PointDetectorFailure::Cancelled);
    EXPECT_FALSE(cancelled.error().shared_failure);
    auto invalid_policy = PointDetectorPolicy{};
    invalid_policy.maximum_probes = 65537;
    calls = 0;
    const auto invalid = EvaluatePointDetectorGroup(
        catalogue, 1, footprints, sample, [] { return false; }, invalid_policy);
    ASSERT_FALSE(invalid);
    EXPECT_EQ(invalid.error().reason, PointDetectorFailure::InvalidInput);
    EXPECT_EQ(calls, 0u);
    std::vector<PointDetectorFootprint> too_many(kPointDetectorBatchCapacity + 1);
    EXPECT_FALSE(EvaluatePointDetectorGroup(catalogue, 1, too_many, sample, {}));

    std::array<PointDetectorFootprint, 4> adjacent{};
    for (unsigned i = 0; i < adjacent.size(); ++i)
        adjacent[i].centre = {double(i % 2), double(i / 2)};
    auto visit_policy = PointDetectorPolicy{};
    visit_policy.maximum_candidate_visits = 1;
    const auto visible = [](DetectorCoordinate q) {
        return Gnomonic(kScale * q[0], kScale * q[1], kScale, kScale);
    };
    const PointDetectorCandidateQuery exhaust_visits =
        [](const PointDetectorCell&, std::size_t& remaining, PointDetectorQueryMode,
           std::span<const std::uint32_t>) -> std::optional<PointDetectorCandidates> {
        remaining = 0;
        return {};
    };
    const core::StarfieldSpatialIndex local_stars({Star(0, 0)});
    const auto exhausted = EvaluatePointDetectorGroup(local_stars, 1, adjacent, visible, {},
                                                      visit_policy, {}, {}, {}, {}, exhaust_visits);
    ASSERT_FALSE(exhausted);
    EXPECT_EQ(exhausted.error().reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(exhausted.error().work_limit, PointDetectorWorkLimit::RetryAllowance);
    ASSERT_TRUE(exhausted.error().shared_failure);
    EXPECT_EQ(exhausted.error().shared_failure->reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(exhausted.error().shared_failure->work_limit,
              PointDetectorWorkLimit::CandidateVisits);

    ASSERT_TRUE(exhausted.error().shared_failure->retry);
    const auto& spent = *exhausted.error().shared_failure->retry;
    EXPECT_EQ(spent.footprint, 0u);
    EXPECT_EQ(spent.sector, 0u);
    EXPECT_EQ(spent.sector_count, adjacent.size());
    EXPECT_EQ(spent.completed_sectors, 0u);
    EXPECT_EQ(spent.candidate_visits, visit_policy.maximum_candidate_visits);

    auto terminal_policy = PointDetectorPolicy{};
    terminal_policy.minimum_depth = terminal_policy.maximum_depth = 1;
    terminal_policy.maximum_cells = 1;
    const auto partial_visibility = [&](DetectorCoordinate q) {
        return q[0] < 0 ? visible(q) : PointDetectorProbe{};
    };
    const PointDetectorCandidateQuery decline_query =
        [](const PointDetectorCell&, std::size_t&, PointDetectorQueryMode,
           std::span<const std::uint32_t>) -> std::optional<PointDetectorCandidates> { return {}; };
    const auto unresolved =
        EvaluatePointDetectorGroup(local_stars, 1, adjacent, partial_visibility, {},
                                   terminal_policy, {}, {}, {}, {}, decline_query);
    ASSERT_FALSE(unresolved);
    EXPECT_EQ(unresolved.error().reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(unresolved.error().work_limit, PointDetectorWorkLimit::RetryAllowance);
    ASSERT_TRUE(unresolved.error().shared_failure);
    EXPECT_EQ(unresolved.error().shared_failure->reason, PointDetectorFailure::Unresolved);
    EXPECT_FALSE(unresolved.error().shared_failure->work_limit);
    EXPECT_EQ(unresolved.error().shared_failure->stage, "terminal_cell");
    ASSERT_TRUE(unresolved.error().shared_failure->retry);
    EXPECT_EQ(unresolved.error().shared_failure->retry->cells, terminal_policy.maximum_cells);
}

TEST(PointSourceDetector, SharedDiscoveryDeclinesMalformedExhaustedAndCancelledBatches) {
    core::StarfieldSpatialIndex catalogue({Star(0, 0)});
    std::array<PointDetectorFootprint, 2> footprints{};
    footprints[1].centre = {.5, -.25};
    const PointDetectorSampler sample = [](DetectorCoordinate z) {
        return Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
    };
    auto policy = PointDetectorPolicy{};
    policy.maximum_probes = 1;
    const auto exhausted =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; }, policy);
    ASSERT_FALSE(exhausted);
    EXPECT_EQ(exhausted.error().reason, PointDetectorFailure::WorkLimit);
    const auto cancelled =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return true; });
    ASSERT_FALSE(cancelled);
    EXPECT_EQ(cancelled.error().reason, PointDetectorFailure::Cancelled);
    const auto failed = EvaluatePointDetectorBatch(
        catalogue, 1, footprints,
        [](DetectorCoordinate) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            return std::unexpected(PointDetectorFailure::TraceFailed);
        },
        [] { return false; });
    ASSERT_FALSE(failed);
    EXPECT_EQ(failed.error().reason, PointDetectorFailure::TraceFailed);
    footprints[1].chart_from_standard = {{{1, 1}, {1, 1}}};
    const auto singular =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_FALSE(singular);
    EXPECT_EQ(singular.error().reason, PointDetectorFailure::InvalidInput);
    EXPECT_EQ(singular.error().statistics.probes, 0);
    EXPECT_FALSE(EvaluatePointDetectorBatch(catalogue, 1, {}, sample, [] { return false; }));
}

TEST(PointSourceDetector, SharedDiscoveryDeclinesUncertainOriginalSupportOwnership) {
    auto star = Star(0, 0);
    // This represented catalogue direction has the exact gnomonic ratio
    // (1/128)/1, hence an image at z=(4,0) when the map scale is 1/512.
    star.direction_y = 1.0f / 128;
    core::StarfieldSpatialIndex catalogue({star});
    std::array<PointDetectorFootprint, 2> footprints{};
    footprints[1].centre = {1, 0};
    const auto result = EvaluatePointDetectorBatch(
        catalogue, 1, footprints,
        [](DetectorCoordinate z) { return Gnomonic(z[0] / 512, z[1] / 512, 1.0 / 512, 1.0 / 512); },
        [] { return false; });
    ASSERT_FALSE(result);
    EXPECT_EQ(result.error().reason, PointDetectorFailure::Unresolved);
}

TEST(PointSourceDetector, OriginalGaussianOwnsSharedEdgesAndRejectsOutsideSupport) {
    core::StarfieldSpatialIndex catalogue({Star(0, 0), Star(.3 * kScale, .4 * kScale),
                                           Star(2 * kScale, -kScale), Star(4.2 * kScale, 0)});
    const auto result = EvaluatePointDetector(
        catalogue, 1,
        [](DetectorCoordinate z) { return Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale); },
        [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    std::array<double, 3> expected{};
    for (const auto& star : catalogue.Stars()) {
        const double x = double(star.direction_y) / star.direction_x;
        const double y = double(star.direction_z) / star.direction_x;
        const auto value = Expected(star, {x / kScale, y / kScale},
                                    kScale * kScale / std::pow(1 + x * x + y * y, 1.5));
        for (int channel = 0; channel < 3; ++channel) expected[channel] += value[channel];
    }
    for (int channel = 0; channel < 3; ++channel)
        EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-7 * expected[channel]);
}

TEST(PointSourceDetector, CacheRetainsClosePhysicalCoordinatesWithBoundedLookupWork) {
    const std::vector<core::StarEntry> stars{Star(0, 0), Star(1e-10 * kScale, -1e-10 * kScale)};
    core::StarfieldSpatialIndex catalogue(stars);
    std::set<DetectorCoordinate> sampled;
    const auto result = EvaluatePointDetector(
        catalogue, 1,
        [&](DetectorCoordinate z) {
            EXPECT_TRUE(sampled.insert(z).second) << "a shared ray was traced twice";
            return Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
        },
        [] { return false; });
    ASSERT_TRUE(result);
    EXPECT_EQ(result->statistics.probes, sampled.size());
    EXPECT_GT(result->statistics.probe_requests, result->statistics.probes);
    EXPECT_GE(result->statistics.probe_cache_comparisons,
              result->statistics.probe_requests - result->statistics.probes);
    // Count work instead of timing this machine: a scan of every prior sample
    // grows quadratically even though the physical rays and result are equal.
    EXPECT_LT(result->statistics.probe_cache_comparisons, 8 * result->statistics.probe_requests);
    EXPECT_TRUE(sampled.contains({0, 0}));
    EXPECT_TRUE(std::any_of(sampled.begin(), sampled.end(), [](DetectorCoordinate z) {
        const double separation = std::hypot(z[0], z[1]);
        return separation > 0 && separation < 1e-8;
    })) << "a distinct corrected image ray was merged into the centre";
    std::array<double, 3> expected{};
    for (const auto& star : stars) {
        const double x = double(star.direction_y) / star.direction_x;
        const double y = double(star.direction_z) / star.direction_x;
        const auto image = Expected(star, {x / kScale, y / kScale},
                                    kScale * kScale / std::pow(1 + x * x + y * y, 1.5));
        for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
    }
    for (int channel = 0; channel < 3; ++channel)
        EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-7 * expected[channel]);
}

TEST(PointSourceDetector, ImageFrequencyAndTransmissionAreAppliedOnce) {
    const auto star = Star(.7 * kScale, -.3 * kScale);
    core::StarfieldSpatialIndex catalogue({star});
    const auto result = EvaluatePointDetector(
        catalogue, 1,
        [](DetectorCoordinate z) {
            auto p = Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
            p.camera_over_source_frequency = std::exp(.2 * z[0]);
            p.transmission = std::exp(-2 - .1 * z[1]);
            p.visible = z[0] > .2;  // Original centre is captured.
            return p;
        },
        [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    const double x = double(star.direction_y) / star.direction_x;
    const double y = double(star.direction_z) / star.direction_x;
    const auto expected =
        Expected(star, {x / kScale, y / kScale}, kScale * kScale / std::pow(1 + x * x + y * y, 1.5),
                 std::exp(.2 * x / kScale), std::exp(-2 - .1 * y / kScale));
    for (int channel = 0; channel < 3; ++channel)
        EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-7 * expected[channel]);
}

TEST(PointSourceDetector, FoldKeepsBothImagesOfTheSameCatalogueEntry) {
    const auto star = Star(.2 * kScale, .3 * kScale);
    core::StarfieldSpatialIndex catalogue({star});
    auto policy = PointDetectorPolicy{};
    const auto result = EvaluatePointDetector(
        catalogue, 1,
        [](DetectorCoordinate z) {
            return Gnomonic(kScale * (z[0] * z[0] - .4), kScale * z[1], 2 * kScale * z[0], kScale);
        },
        [] { return false; }, policy);
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    const double x = double(star.direction_y) / star.direction_x;
    const double y = double(star.direction_z) / star.direction_x;
    const double root = std::sqrt(x / kScale + .4);
    const auto image = Expected(star, {root, y / kScale},
                                2 * kScale * kScale * root / std::pow(1 + x * x + y * y, 1.5));
    for (int channel = 0; channel < 3; ++channel)
        EXPECT_NEAR(result->rgb[channel], 2 * image[channel], 2e-6 * image[channel]);

    // Both images lie in the same shared terminal tile. The catalogue cover
    // isolates them only after splitting that tile into disjoint proof boxes.
    constexpr DetectorCoordinate offset{2.7, 2.2};
    constexpr double sigma = .73;
    std::array<PointDetectorFootprint, 16> footprints;
    for (unsigned i = 0; i < footprints.size(); ++i)
        footprints[i] = {{double(i % 4), double(i / 4)}, {{{sigma, 0}, {0, sigma}}}};
    const std::array<DetectorCoordinate, 2> positions{
        DetectorCoordinate{offset[0] - root, offset[1] + y / kScale},
        DetectorCoordinate{offset[0] + root, offset[1] + y / kScale},
    };
    const PointDetectorSampler shared_sample =
        [&](DetectorCoordinate film) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
        if (std::ranges::none_of(positions, [&](const auto& position) {
                return std::hypot(film[0] - position[0], film[1] - position[1]) < 1e-5;
            }))
            return std::unexpected(PointDetectorFailure::TraceFailed);
        const double u = film[0] - offset[0];
        return Gnomonic(kScale * (u * u - .4), kScale * (film[1] - offset[1]), 2 * kScale * u,
                        kScale);
    };
    policy.minimum_depth = policy.maximum_depth = 2;
    policy.maximum_probes = kPointDetectorProbeBatchSize;
    const PointDetectorGroupedCellBound no_omission =
        [](const PointDetectorFootprint&, std::span<const PointDetectorCell>,
           std::size_t&) -> std::optional<std::array<double, 3>> { return {}; };
    bool combined_query = false;
    bool overlapping_certificate = false;
    std::size_t visits = 0;
    const PointDetectorCandidateQuery query =
        [&](const PointDetectorCell& cell, std::size_t& remaining, PointDetectorQueryMode mode,
            std::span<const std::uint32_t>) -> std::optional<PointDetectorCandidates> {
        PointDetectorCandidates candidates;
        std::array<PointDetectorCell, kPointDetectorRegularImageCapacity> roots{};
        unsigned found = 0;
        for (const auto& p : positions) {
            if (cell.lower[0] > p[0] || cell.upper[0] < p[0] || cell.lower[1] > p[1] ||
                cell.upper[1] < p[1])
                continue;
            roots[found++] = {{p[0] - 1e-10, p[1] - 1e-10}, {p[0] + 1e-10, p[1] + 1e-10}};
        }
        if (found) {
            if (remaining == 0) return {};
            --remaining;
            ++visits;
            candidates.count = 1;
        }
        if (mode == PointDetectorQueryMode::Terminal) {
            combined_query |= found == positions.size();
            if (found == 1) candidates.regular_roots = roots;
            if (overlapping_certificate && found == positions.size()) {
                candidates.count = found;
                roots[1] = roots[0];
                candidates.regular_roots = roots;
            }
        }
        return candidates;
    };
    const auto shared = EvaluatePointDetectorGroup(catalogue, 1, footprints, shared_sample, {},
                                                   policy, {}, {}, {}, no_omission, query);
    ASSERT_TRUE(shared) << static_cast<int>(shared.error().reason);
    EXPECT_TRUE(combined_query);
    EXPECT_EQ(shared->statistics.candidate_visits, visits);
    EXPECT_LE(shared->statistics.probes, 2 * positions.size());
    ASSERT_EQ(shared->samples.size(), footprints.size());
    const double determinant =
        sigma * sigma * 2 * kScale * kScale * root / std::pow(1 + x * x + y * y, 1.5);
    for (unsigned i = 0; i < footprints.size(); ++i) {
        const auto& centre = footprints[i].centre;
        std::array<double, 3> expected{};
        for (const auto& position : positions) {
            const DetectorCoordinate z{(position[0] - centre[0]) / sigma,
                                       (position[1] - centre[1]) / sigma};
            const auto contribution = Expected(star, z, determinant);
            for (unsigned channel = 0; channel < expected.size(); ++channel)
                expected[channel] += contribution[channel];
        }
        for (unsigned channel = 0; channel < expected.size(); ++channel)
            EXPECT_NEAR(shared->samples[i].rgb[channel], expected[channel],
                        2e-6 * expected[channel]);
    }
    overlapping_certificate = true;
    visits = 0;
    const auto ambiguous = EvaluatePointDetectorGroup(catalogue, 1, footprints, shared_sample, {},
                                                      policy, {}, {}, {}, no_omission, query);
    ASSERT_FALSE(ambiguous);
    EXPECT_EQ(ambiguous.error().reason, PointDetectorFailure::TraceFailed);
    EXPECT_EQ(ambiguous.error().statistics.candidate_visits, visits);
}

TEST(PointSourceDetector, FoldOwnershipSurvivesRotationTranslationAndTighterRefinement) {
    const auto star = Star(.2 * kScale, .3 * kScale);
    core::StarfieldSpatialIndex catalogue({star});
    for (const double angle : {.23, .71}) {
        SCOPED_TRACE(angle);
        const double c = std::cos(angle), s = std::sin(angle);
        const DetectorCoordinate shift{.137, -.219};
        const PointDetectorSampler sample = [&](DetectorCoordinate z) {
            const double u = c * (z[0] - shift[0]) + s * (z[1] - shift[1]);
            const double v = -s * (z[0] - shift[0]) + c * (z[1] - shift[1]);
            auto point = Gnomonic(kScale * (u * u - .4), kScale * v, 2 * kScale * u, kScale);
            const auto b = point.source_derivative;
            for (int row = 0; row < 2; ++row) {
                point.source_derivative[row][0] = b[row][0] * c - b[row][1] * s;
                point.source_derivative[row][1] = b[row][0] * s + b[row][1] * c;
            }
            return point;
        };
        const double x = double(star.direction_y) / star.direction_x;
        const double y = double(star.direction_z) / star.direction_x;
        const double root = std::sqrt(x / kScale + .4);
        std::array<double, 3> expected{};
        for (double u : {-root, root}) {
            const DetectorCoordinate z{shift[0] + c * u - s * y / kScale,
                                       shift[1] + s * u + c * y / kScale};
            const auto image =
                Expected(star, z, 2 * kScale * kScale * u / std::pow(1 + x * x + y * y, 1.5));
            for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
        }
        for (bool tighter : {false, true}) {
            SCOPED_TRACE(tighter);
            PointDetectorPolicy policy;
            if (tighter) {
                policy.geometry_error *= .5;
                policy.maximum_linearization_residual *= .5;
                policy.relative_rgb_error *= .5;
                policy.root_error *= .5;
                policy.maximum_probes *= 2;
                policy.maximum_cells *= 2;
                policy.maximum_depth += 1;
            }
            const auto result =
                EvaluatePointDetector(catalogue, 1, sample, [] { return false; }, policy);
            ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                                << result.error().statistics.probes;
            for (int channel = 0; channel < 3; ++channel)
                EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-6 * expected[channel]);
        }
    }
}

TEST(PointSourceDetector, ExhaustionCancellationAndFailedTracesHaveNoPartialRadiance) {
    core::StarfieldSpatialIndex catalogue({Star(0, 0)});
    auto policy = PointDetectorPolicy{};
    policy.maximum_probes = 1;
    const PointDetectorSampler sample = [](DetectorCoordinate z) {
        return Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
    };
    const auto exhausted =
        EvaluatePointDetector(catalogue, 1, sample, [] { return false; }, policy);
    ASSERT_FALSE(exhausted);
    EXPECT_EQ(exhausted.error().reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(exhausted.error().work_limit, PointDetectorWorkLimit::Probes);
    policy = PointDetectorPolicy{};
    policy.maximum_cells = 1;
    const auto exhausted_cells = EvaluatePointDetector(catalogue, 1, sample, {}, policy);
    ASSERT_FALSE(exhausted_cells);
    EXPECT_EQ(exhausted_cells.error().reason, PointDetectorFailure::WorkLimit);
    EXPECT_EQ(exhausted_cells.error().work_limit, PointDetectorWorkLimit::Cells);
    const core::StarfieldSpatialIndex crowded(
        {Star(.2 * kScale, .3 * kScale), Star(.7 * kScale, .2 * kScale)});
    policy = PointDetectorPolicy{};
    policy.maximum_candidate_visits = 1;
    for (const auto& batch : {PointDetectorProbeBatchSampler{}, BulkSampler(sample)}) {
        const auto capped = EvaluatePointDetector(crowded, 1, sample, {}, policy, batch);
        ASSERT_FALSE(capped);
        EXPECT_EQ(capped.error().reason, PointDetectorFailure::WorkLimit);
        EXPECT_EQ(capped.error().work_limit, PointDetectorWorkLimit::CandidateVisits);
        EXPECT_EQ(capped.error().statistics.candidate_visits, policy.maximum_candidate_visits);
    }
    const auto cancelled = EvaluatePointDetector(catalogue, 1, sample, [] { return true; });
    ASSERT_FALSE(cancelled);
    EXPECT_EQ(cancelled.error().reason, PointDetectorFailure::Cancelled);
    EXPECT_FALSE(cancelled.error().work_limit);
    const auto failed = EvaluatePointDetector(
        catalogue, 1,
        [](DetectorCoordinate) -> std::expected<PointDetectorProbe, PointDetectorFailure> {
            return std::unexpected(PointDetectorFailure::TraceFailed);
        },
        [] { return false; });
    ASSERT_FALSE(failed);
    EXPECT_EQ(failed.error().reason, PointDetectorFailure::TraceFailed);
}

TEST(PointSourceDetector, PolynomialFoldResolvesCloseImagesBetweenTheCoarseNodes) {
    const auto star = Star(0, .2 * kScale);
    core::StarfieldSpatialIndex catalogue({star});
    // The close positive pair is hidden between the parent's regular nodes.
    // The independent oracle uses the three exact polynomial roots.
    for (double separation : {.3, .08}) {
        SCOPED_TRACE(separation);
        const double a = -.83, b = .413, c = b + separation;
        const double angle = .43, cosine = std::cos(angle), sine = std::sin(angle);
        const PointDetectorSampler sample = [&](DetectorCoordinate z) {
            const double u = cosine * z[0] + sine * z[1];
            const double v = -sine * z[0] + cosine * z[1];
            const double f = (u - a) * (u - b) * (u - c);
            const double df = (u - b) * (u - c) + (u - a) * (u - c) + (u - a) * (u - b);
            auto point = Gnomonic(kScale * f, kScale * v, kScale * df, kScale);
            const auto derivative = point.source_derivative;
            for (int row = 0; row < 2; ++row) {
                point.source_derivative[row][0] =
                    derivative[row][0] * cosine - derivative[row][1] * sine;
                point.source_derivative[row][1] =
                    derivative[row][0] * sine + derivative[row][1] * cosine;
            }
            return point;
        };
        const auto result = EvaluatePointDetector(catalogue, 1, sample, [] { return false; });
        ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                            << result.error().statistics.probes;
        const double y = double(star.direction_z) / star.direction_x;
        std::array<double, 3> expected{};
        for (const double u : {a, b, c}) {
            const double df = (u - b) * (u - c) + (u - a) * (u - c) + (u - a) * (u - b);
            const DetectorCoordinate z{cosine * u - sine * y / kScale,
                                       sine * u + cosine * y / kScale};
            const auto image = Expected(star, z, kScale * kScale * df / std::pow(1 + y * y, 1.5));
            for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
        }
        for (int channel = 0; channel < 3; ++channel) {
            EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-6 * expected[channel]);
            EXPECT_LE(result->estimated_error[channel], 1e-7 + 1e-3 * result->rgb[channel]);
        }
        std::array<PointDetectorFootprint, 3> footprints{};
        footprints[1].centre = {-.3, .2};
        footprints[2].centre = {.7, -.4};
        const auto batch =
            EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; });
        ASSERT_TRUE(batch) << static_cast<int>(batch.error().reason) << ' '
                           << batch.error().statistics.probes;
        for (std::size_t packet = 0; packet < footprints.size(); ++packet) {
            expected = {};
            for (const double u : {a, b, c}) {
                const double df = (u - b) * (u - c) + (u - a) * (u - c) + (u - a) * (u - b);
                const DetectorCoordinate z{
                    cosine * u - sine * y / kScale - footprints[packet].centre[0],
                    sine * u + cosine * y / kScale - footprints[packet].centre[1]};
                const auto image =
                    Expected(star, z, kScale * kScale * df / std::pow(1 + y * y, 1.5));
                for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
            }
            for (int channel = 0; channel < 3; ++channel)
                EXPECT_NEAR(batch->samples[packet].rgb[channel], expected[channel],
                            2e-6 * expected[channel]);
        }
    }
}

TEST(PointSourceDetector, DisconnectedVisibilityIslandAndStripeUseActualImageVisibility) {
    const std::vector<core::StarEntry> stars{
        Star(.273 * kScale, -.331 * kScale), Star(-.73 * kScale, .41 * kScale),
        Star(.273 * kScale, .31 * kScale), Star(.83 * kScale, -.91 * kScale)};
    core::StarfieldSpatialIndex catalogue(stars);
    const auto visible = [](DetectorCoordinate z) {
        return std::hypot(z[0] - .273, z[1] + .331) < .22 ||
               std::abs(.8 * z[0] + .6 * z[1] + .338) < .09;
    };
    const PointDetectorSampler sample = [&](DetectorCoordinate z) {
        auto point = Gnomonic(kScale * z[0], kScale * z[1], kScale, kScale);
        point.visible = visible(z);
        point.inner_attempts = 7;
        point.tail_attempts = 3;
        return point;
    };
    const auto result = EvaluatePointDetector(catalogue, 1, sample, [] { return false; });
    ASSERT_TRUE(result) << static_cast<int>(result.error().reason) << ' '
                        << result.error().statistics.probes;
    std::array<double, 3> expected{};
    for (const auto& star : stars) {
        const double x = double(star.direction_y) / star.direction_x;
        const double y = double(star.direction_z) / star.direction_x;
        const DetectorCoordinate z{x / kScale, y / kScale};
        if (!visible(z)) continue;
        const auto image = Expected(star, z, kScale * kScale / std::pow(1 + x * x + y * y, 1.5));
        for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
    }
    for (int channel = 0; channel < 3; ++channel)
        EXPECT_NEAR(result->rgb[channel], expected[channel], 2e-7 * expected[channel]);
    EXPECT_EQ(result->statistics.inner_attempts, 7 * result->statistics.probes);
    EXPECT_EQ(result->statistics.tail_attempts, 3 * result->statistics.probes);
    std::array<PointDetectorFootprint, 2> footprints{};
    footprints[1].centre = {.2, .1};
    const auto batch =
        EvaluatePointDetectorBatch(catalogue, 1, footprints, sample, [] { return false; });
    ASSERT_TRUE(batch) << static_cast<int>(batch.error().reason) << ' '
                       << batch.error().statistics.probes;
    for (std::size_t packet = 0; packet < footprints.size(); ++packet) {
        expected = {};
        for (const auto& star : stars) {
            const double x = double(star.direction_y) / star.direction_x;
            const double y = double(star.direction_z) / star.direction_x;
            const DetectorCoordinate q{x / kScale, y / kScale};
            if (!visible(q)) continue;
            const auto image = Expected(
                star, {q[0] - footprints[packet].centre[0], q[1] - footprints[packet].centre[1]},
                kScale * kScale / std::pow(1 + x * x + y * y, 1.5));
            for (int channel = 0; channel < 3; ++channel) expected[channel] += image[channel];
        }
        for (int channel = 0; channel < 3; ++channel)
            EXPECT_NEAR(batch->samples[packet].rgb[channel], expected[channel],
                        2e-7 * expected[channel]);
    }
    EXPECT_EQ(batch->statistics.inner_attempts, 7 * batch->statistics.probes);
    EXPECT_EQ(batch->statistics.tail_attempts, 3 * batch->statistics.probes);
}
}  // namespace
}  // namespace sirius::test
