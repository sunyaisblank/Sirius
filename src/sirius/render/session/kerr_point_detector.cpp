#include "sirius/render/session/kerr_point_detector.h"

#include "sirius/backend/trace_step_executor.h"
#include "sirius/core/camera.h"
#include "sirius/core/kerr_detector/finite_derivative.h"
#include "sirius/core/kerr_detector/finite_screen.h"
#include "sirius/core/spectral/blackbody_laws.h"

#include <mutex>
#include <new>
#include <numeric>
#include <typeinfo>

namespace sirius::render {
namespace {
using namespace core::relativity::finite_tail_detail;

std::optional<PhasePair> EncloseFiniteTurnFlight(double mass, double spin,
                                                 const StationaryChart& chart,
                                                 const std::function<bool()>& cancelled) {
    using namespace core::relativity::kerr_infinity_detail;
    const auto coefficients = RadialCoefficients(mass, spin, Range(-1.0), Range(0.0) - chart.lambda,
                                                 chart.eta + Square(chart.lambda - Range(spin)));
    const double start = chart.inverse_start.hi;
    const double inside = std::midpoint(chart.coordinate[0].lo, chart.coordinate[0].hi);
    if (!(start < inside && EvaluateRadial(coefficients, Range(start)).lo > 0.0 &&
          EvaluateRadial(coefficients, Range(inside)).hi < 0.0))
        return {};
    const auto boundary = [&](bool lower) {
        double left = start, right = inside;
        for (unsigned i = 0; i < 33; ++i) {
            const double mid = std::midpoint(left, right);
            const Range value = EvaluateRadial(coefficients, Range(mid));
            if (lower ? value.lo > 0.0 : !(value.hi < 0.0))
                left = mid;
            else
                right = mid;
        }
        return lower ? left : right;
    };
    const Range turn(boundary(true), boundary(false));
    if (!turn.Finite() || !(turn.lo > start)) return {};
    // A positive deflated factor proves a single simple outer turn. The
    // substitution u = turn - q^2 removes its square-root singularity.
    const auto factor = DeflateRadialTurn(coefficients, turn);
    unsigned panels = 24;
    if (!ProvePositiveRadialPotential({factor[0], factor[1], factor[2], factor[3], Range(0.0)},
                                      Range(0.0, turn.hi), panels))
        return {};
    const Range twice_mass = Range(2.0) * Range(mass), a2 = Square(Range(spin));
    const Range drag_linear = Range(0.0) - twice_mass * Range(spin);
    PhasePair flight;
    for (const Range limit : {sqrt(turn - chart.inverse_start), sqrt(turn)}) {
        if (!limit.Finite()) return {};
        const auto integrand = [&](auto fraction) {
            using N = decltype(fraction);
            const N q = N(limit) * fraction, u = N(turn) - q * q, u2 = u * u;
            const N delta = N(1.0) - N(twice_mass) * u + N(a2) * u2;
            const N tau =
                N(2.0) * N(limit) /
                sqrt(EvaluateRadial(
                    std::array{N(factor[0]), N(factor[1]), N(factor[2]), N(factor[3])}, u));
            const N drag = (N(drag_linear) * u + N(chart.lambda) * N(a2) * u2) / delta;
            return std::array{tau, tau * drag};
        };
        constexpr unsigned count = 32;
        for (unsigned i = 0; i < count; ++i) {
            if (cancelled && cancelled()) return {};
            const auto panel =
                PhaseGaussPanel(Range(double(i) / count), Range(double(i + 1) / count), integrand);
            for (unsigned j = 0; j < panel.size(); ++j) {
                if (!panel[j].Finite()) return {};
                flight[j] = flight[j] + panel[j];
            }
        }
    }
    return flight;
}

Range EnclosePolarAngle(const PolarIntegralTable& table, Range time) {
    const auto boundary = [&](bool lower) {
        double left = 0.0, right = PolarIntegralTable::end;
        for (unsigned i = 0; i < 28; ++i) {
            const double mid = std::midpoint(left, right);
            const Range direct = table.Partial(Range(mid))[0];
            if (!direct.Finite()) break;
            if (lower ? direct.hi < time.lo : !(direct.lo > time.hi))
                left = mid;
            else
                right = mid;
        }
        return lower ? left : right;
    };
    return {boundary(true), boundary(false)};
}

// An ordinary exterior turn can be far outside the logarithmic chart. Bound
// the full sky image of its film rectangle. Only an empty catalogue query
// certifies zero radiance, regardless of the magnification inside the cell.
bool CertifyEmptyFiniteTurn(double mass, double spin, const StationaryChart& chart,
                            const AngularCatalogue& catalogue, std::size_t& remaining,
                            const std::function<bool()>& cancelled) {
    if (!(chart.initial_mu.lo > 0.0) || !(chart.mu_rate.hi < 0.0 || chart.mu_rate.lo > 0.0) ||
        !(chart.lambda.hi < 0.0 || chart.lambda.lo > 0.0) || remaining == 0)
        return false;
    const auto flight = EncloseFiniteTurnFlight(mass, spin, chart, cancelled);
    if (!flight) return false;
    const Range a2 = Square(Range(spin)), b = a2 - chart.eta - Square(chart.lambda);
    const Range omega2 = (sqrt(Square(b) + Range(4.0) * a2 * chart.eta) - b) * Range(.5);
    const Range amplitude2 = chart.eta / omega2, amplitude = sqrt(amplitude2);
    if (!amplitude.Finite() || !(amplitude2.hi < 1.0)) return false;
    const auto table =
        MakePolarIntegralTable({omega2, a2 * amplitude2, amplitude2, Abs(chart.lambda)});
    if (!table) return false;
    const auto quarter = table->Partial(Range(kPiBounds.lo * .5, kPiBounds.hi * .5));
    const auto initial = table->Partial(AsinBounds(chart.initial_mu / amplitude));
    const auto start = [&](unsigned axis) {
        return chart.mu_rate.lo > 0.0 ? initial[axis] : Range(2.0) * quarter[axis] - initial[axis];
    };
    const Range time = start(0) + (*flight)[0];
    const Range turns = time / quarter[0];
    if (!turns.Finite() || !(turns.lo >= 0.0 && turns.hi < remaining &&
                             turns.hi < std::numeric_limits<unsigned>::max()))
        return false;
    const Range fixed_phi = FixedPupilAzimuth(mass, spin, chart) + (*flight)[1];
    const auto disjoint = [](Range x, Range y) { return x.hi < y.lo || y.hi < x.lo; };
    bool covered = false;
    for (auto k = static_cast<unsigned>(turns.lo); k <= static_cast<unsigned>(turns.hi); ++k) {
        if (remaining == 0 || (cancelled && cancelled())) return false;
        --remaining;
        const Range begin = Range(double(k)) * quarter[0];
        const Range end = Range(double(k + 1)) * quarter[0];
        if (disjoint(time, Range(begin.lo, end.hi))) continue;
        // At odd quarters the latitude decreases in absolute value. The
        // unfolded phase retains both possible quarters at a turning end.
        const bool outward = k % 2 == 0;
        const Range offset = outward ? time - begin : end - time;
        const Range clipped(std::max(0.0, offset.lo), std::min(quarter[0].hi, offset.hi));
        if (!clipped.Finite()) continue;
        const Range angle = EnclosePolarAngle(*table, clipped);
        const Range latitude = amplitude * SineLobe(angle);
        const Range angular = table->Partial(angle)[1];
        const Range since_equator = outward ? Range(double(k)) * quarter[1] + angular
                                            : Range(double(k + 1)) * quarter[1] - angular;
        const Range polar_phi = since_equator - start(1);
        // The normalized past-directed tangents have E=-1 and L=-lambda.
        const Range azimuth = chart.lambda.hi < 0.0 ? fixed_phi + polar_phi : fixed_phi - polar_phi;
        if (!latitude.Finite() || !azimuth.Finite()) return false;
        covered = true;
        for (const auto& row : catalogue.Rows(k % 4 < 2)) {
            if (row.entries.empty() || disjoint(latitude, row.latitude)) continue;
            if (!row.Query(azimuth, [&](const AngularCatalogue::Entry& entry) {
                    if (remaining == 0 || (cancelled && cancelled())) return false;
                    --remaining;
                    return disjoint(latitude, entry.latitude) ||
                           !AzimuthMayMatch(azimuth, entry.azimuth);
                }))
                return false;
        }
    }
    return covered;
}

struct SourceBand {
    Range weighted_temperature;
    double clearance = kInfinity;
};

struct ReachableCatalogue {
    std::array<SourceBand, 3> bands;
    ReachableCatalogueRows rows;
};

template <typename CoverTurn>
std::optional<ReachableCatalogue> CollectReachableSources(const AngularCatalogue& catalogue,
                                                          Range amplitude, std::size_t& remaining,
                                                          const std::function<bool()>& cancelled,
                                                          const CoverTurn& cover_turn) {
    ReachableCatalogue result{};
    const auto add = [&](unsigned group, Range weight, double clearance) {
        auto& band = result.bands[group];
        band.weighted_temperature = band.weighted_temperature + weight;
        band.clearance = std::min(band.clearance, clearance);
    };
    for (bool north : {false, true}) {
        auto& output = result.rows[north ? 1 : 0];
        for (const auto& row : catalogue.Rows(north)) {
            if (cancelled && cancelled()) return {};
            if (row.entries.empty() || row.latitude.lo > amplitude.hi) continue;
            const Range gap = amplitude - row.latitude;
            if (gap.lo > 0.0 && LatitudeBand(gap.lo) == LatitudeBand(gap.hi)) {
                const unsigned band = LatitudeBand(gap.lo);
                add(band, row.weighted_temperature, gap.lo);
                output.push_back({&row, row.latitude, band, {}, row.weighted_temperature});
                continue;
            }
            // Resolve the boundary rows once and keep their longitude order
            // for every later winding query.
            std::array<std::vector<const AngularCatalogue::Entry*>, 3> by_band;
            std::array<Range, 3> latitude, weight;
            for (const auto& entry : row.entries) {
                if (remaining == 0 || (cancelled && cancelled())) return {};
                --remaining;
                if (entry.latitude.lo > amplitude.hi) continue;
                const Range star_gap = amplitude - entry.latitude;
                if (!(star_gap.lo > 0.0)) {
                    if (!cover_turn(entry, north)) return {};
                    continue;
                }
                const unsigned band = LatitudeBand(star_gap.lo);
                add(band, entry.weighted_temperature, star_gap.lo);
                auto& limits = latitude[band];
                auto& entries = by_band[band];
                limits = entries.empty() ? entry.latitude
                                         : Range(std::min(limits.lo, entry.latitude.lo),
                                                 std::max(limits.hi, entry.latitude.hi));
                weight[band] = weight[band] + entry.weighted_temperature;
                entries.push_back(&entry);
            }
            for (unsigned band = 0; band < by_band.size(); ++band)
                if (!by_band[band].empty())
                    output.push_back(
                        {&row, latitude[band], band, std::move(by_band[band]), weight[band]});
        }
    }
    return result;
}

struct FiniteTurnScreen {
    FiniteRadialPhase radial;
    Range radial_time, fixed_azimuth, log_scale;
    PhasePair half, initial;
};

std::optional<FiniteTurnScreen> PrepareFiniteTurnScreen(double mass, double spin, Range radius,
                                                        Range scale, const StationaryChart& chart,
                                                        const FinitePolarShape& shape,
                                                        Range amplitude,
                                                        std::optional<Range> active_log = {}) {
    const auto radial = EvaluateFiniteRadialPhase(mass, spin, radius, scale, chart.inverse_start);
    if (!radial || !(radial->leading.lo > 0.0)) return {};
    const Range log_scale = active_log.value_or(
        Range(scale.lo > 0.0 ? LogPoint(scale.lo).lo : -kInfinity, LogPoint(scale.hi).hi));
    const auto time_at = [&](double logarithm) {
        return Range(-2.0) * radial->leading * Range(logarithm) + radial->time_residual;
    };
    const Range earliest = time_at(log_scale.hi);
    // A zero lower separation admits unbounded flight time. Any finite
    // winding still supplies its own finite lower separation at the root.
    const Range latest = log_scale.lo == -kInfinity ? Range(kInfinity) : time_at(log_scale.lo);
    const Range time(earliest.lo, latest.hi);
    const Range azimuth = FixedPupilAzimuth(mass, spin, chart);
    const auto half = IntegratePolarPartial(shape, kPiBounds * Range(.5));
    const PhasePair period{Range(2.0) * half[0], Range(2.0) * half[1]};
    const auto initial = FirstEquatorTravel(
        period, IntegratePolarPartial(shape, AsinBounds(chart.initial_mu / amplitude)),
        chart.mu_rate);
    if (!earliest.Finite() || (log_scale.lo != -kInfinity && !latest.Finite()) ||
        !(time.lo > initial[0].hi && time.lo <= time.hi) || !azimuth.Finite() ||
        !std::ranges::all_of(half, &Range::Finite) || !std::ranges::all_of(initial, &Range::Finite))
        return {};
    return FiniteTurnScreen{*radial, time, azimuth, log_scale, half, initial};
}

struct FiniteTurnLegs {
    Range angle;
    std::array<PhasePair, 2> endpoints;
};

std::optional<FiniteTurnLegs> EncloseFiniteTurnLegs(const FiniteTurnScreen& screen,
                                                    const FinitePolarShape& shape, Range amplitude,
                                                    Range latitude) {
    const Range turns(kPiBounds.lo * .5, kPiBounds.hi * .5);
    const Range ratio = latitude / amplitude;
    if (!ratio.Finite() || ratio.lo > 1.0 || ratio.hi < 0.0) return {};
    const Range lower_bound = ratio.lo == 1.0 ? turns : AsinBounds(Range(std::max(0.0, ratio.lo)));
    const Range upper_bound = ratio.hi >= 1.0 ? turns : AsinBounds(Range(ratio.hi));
    const Range angle(lower_bound.lo, std::min(upper_bound.hi, turns.hi));
    if (!lower_bound.Finite() || !upper_bound.Finite() || !angle.Finite()) return {};
    const auto low = IntegratePolarPartial(shape, Range(angle.lo));
    const auto high =
        angle.hi == turns.hi ? screen.half : IntegratePolarPartial(shape, Range(angle.hi));
    const PhasePair first{
        Range(low[0].lo, high[0].hi),
        shape.angular.hi < 0.0 ? Range(high[1].lo, low[1].hi) : Range(low[1].lo, high[1].hi),
    };
    const PhasePair second{Range(2.0) * screen.half[0] - first[0],
                           Range(2.0) * screen.half[1] - first[1]};
    if (!std::ranges::all_of(first, &Range::Finite) || !std::ranges::all_of(second, &Range::Finite))
        return {};
    return FiniteTurnLegs{angle, {first, second}};
}

std::optional<Range> BoundFiniteTurnLeg(double mass, double spin, Range radius,
                                        const StationaryChart& chart,
                                        const FiniteTurnScreen& screen, const FiniteTurnLegs& polar,
                                        const AngularCatalogue::Entry& source, unsigned winding,
                                        bool approach, std::size_t& remaining,
                                        const std::function<bool()>& cancelled,
                                        AzimuthDerivativeCache* derivative_cache = nullptr) {
    const auto& endpoint = polar.endpoints[approach ? 1 : 0];
    const Range time = Range(2.0 * winding) * screen.half[0] + screen.initial[0] + endpoint[0];
    if (!time.Finite()) return {};
    const Range arrival(std::max(time.lo, screen.radial_time.lo),
                        std::min(time.hi, screen.radial_time.hi));
    if (arrival.lo > arrival.hi) return Range{};
    const Range angle = Range(2.0 * winding) * screen.half[1] + screen.initial[1] + endpoint[1];
    const Range longitude = screen.fixed_azimuth - (angle + screen.radial.drag_at_turn * arrival +
                                                    screen.radial.spin_residual);
    const Range wraps = (longitude - source.azimuth) / (Range(2.0) * kPiBounds);
    if (!wraps.Finite()) return {};
    const double first = std::ceil(wraps.lo), last = std::floor(wraps.hi);
    if (first > last) return Range{};

    const Range from_time =
        (screen.radial.time_residual - arrival) / (Range(2.0) * screen.radial.leading);
    if (!from_time.Finite()) return {};
    const Range log_scale(std::max(screen.log_scale.lo, from_time.lo),
                          std::min(screen.log_scale.hi, from_time.hi));
    if (log_scale.lo > log_scale.hi) return Range{};
    if (remaining == 0 || (cancelled && cancelled())) return {};
    --remaining;
    const Range separation = ExpBounds(log_scale);
    if (!separation.Finite()) return {};
    const auto determinant =
        EnclosePolarTurnDeterminant(mass, spin, radius, separation, log_scale, chart, winding,
                                    approach, polar.angle, derivative_cache);
    if (determinant) {
        // Convert the inverse sky response from log(s) back to H=-s^2.
        const Range roots = Range(last) - Range(first) + Range(1.0);
        const Range bound = roots * Range(2.0) * Square(separation) / *determinant;
        return bound.Finite() ? std::optional(bound) : std::nullopt;
    }

    // Contract the latitude range as well as the longitude enclosure on
    // each radius half. Only both certified pieces may close this leg.
    const double cut = std::midpoint(radius.lo, radius.hi);
    if (!(radius.lo < cut && cut < radius.hi)) return {};
    Range total;
    for (const Range half : {Range(radius.lo, cut), Range(cut, radius.hi)}) {
        if (remaining == 0 || (cancelled && cancelled())) return {};
        --remaining;
        const auto shape = MakeFinitePolarShape(mass, spin, half, separation);
        if (!shape) return {};
        const Range amplitude = sqrt(shape->amplitude2);
        if (!amplitude.Finite()) return {};
        if (source.latitude.lo > amplitude.hi) continue;
        const auto refined = PrepareFiniteTurnScreen(mass, spin, half, separation, chart, *shape,
                                                     amplitude, log_scale);
        if (!refined) return {};
        const auto legs = EncloseFiniteTurnLegs(*refined, *shape, amplitude, source.latitude);
        if (!legs) return {};
        const auto bound =
            BoundFiniteTurnLeg(mass, spin, half, chart, *refined, *legs, source, winding, approach,
                               remaining, cancelled, derivative_cache);
        if (!bound) return {};
        total = total + *bound;
    }
    return total.Finite() ? std::optional(total) : std::nullopt;
}

std::optional<Range> BoundFinitePolarTurn(
    double mass, double spin, Range radius, const StationaryChart& chart,
    const FiniteTurnScreen& screen, const FinitePolarShape& shape, Range amplitude,
    const AngularCatalogue::Entry& source, bool north, unsigned cutoff, std::size_t& remaining,
    const std::function<bool()>& cancelled, AzimuthDerivativeCache& derivative_cache) {
    if (!amplitude.Finite()) return {};
    if (source.latitude.lo > amplitude.hi) return Range{};
    const auto polar = EncloseFiniteTurnLegs(screen, shape, amplitude, source.latitude);
    if (!polar) return {};
    Range total;
    for (unsigned m = north ? 1U : 0U; m < cutoff; m += 2) {
        if (remaining == 0 || (cancelled && cancelled())) return {};
        --remaining;
        for (const bool approach : {false, true}) {
            const auto bound =
                BoundFiniteTurnLeg(mass, spin, radius, chart, screen, *polar, source, m, approach,
                                   remaining, cancelled, &derivative_cache);
            if (!bound) return {};
            // The two closed legs can contain the same turn without
            // understating its contribution.
            total = total + *bound;
        }
    }
    return total.Finite() ? std::optional(total) : std::nullopt;
}

template <typename Scalar>
auto EvaluateFilmLaunch(core::LensType lens, const core::CameraConfig& camera,
                        const core::KerrSchildParams& metric,
                        const backend::DetectorLaunchFrame& launch,
                        const DetectorCoordinate& origin, const PointDetectorFootprint& footprint,
                        const Scalar& z0, const Scalar& z1) {
    const auto film = [&](unsigned axis) {
        const auto& row = footprint.chart_from_standard[axis];
        return Scalar(origin[axis]) + Scalar(footprint.centre[axis]) +
               (Scalar(row[0]) * z0 + Scalar(row[1]) * z1);
    };
    const auto q =
        core::camera_detail::FixedPupilFilmVector(film(0), film(1), camera, lens, launch.pupil);
    const Scalar norm = sqrt(Square(q[0]) + Square(q[1]) + Square(q[2]));
    const std::array direction{q[0] / norm, q[1] / norm, q[2] / norm};
    std::array<Scalar, 4> event, tangent;
    for (unsigned i = 0; i < 4; ++i) {
        event[i] = Scalar(launch.position[i]);
        tangent[i] = Scalar(0.0) - Scalar(launch.tetrad[0][i]);
        for (unsigned axis = 0; axis < 3; ++axis)
            tangent[i] = tangent[i] + Scalar(launch.tetrad[axis + 1][i]) * direction[axis];
    }
    return core::relativity::kerr_infinity_detail::EncloseDetectorRadialState<true>(metric, event,
                                                                                    tangent);
}

std::optional<StationaryChart> EvaluateFilmChart(
    core::LensType lens, const core::CameraConfig& camera, const core::KerrSchildParams& metric,
    const backend::DetectorLaunchFrame& launch, const DetectorCoordinate& origin,
    const PointDetectorFootprint& footprint, const FilmVector& box) {
    const FilmJet z0(box[0], {Range(1.0), Range(0.0)});
    const FilmJet z1(box[1], {Range(0.0), Range(1.0)});
    const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, footprint, z0, z1);
    return state ? MakeStationaryChart(*state, metric.a) : std::nullopt;
}

template <typename Evaluate>
FilmVector CoverEscapingChart(const FilmVector& cell, const StationaryChart& whole,
                              const Evaluate& evaluate) {
    auto target = whole.coordinate;
    const FilmVector middle{Range(std::midpoint(cell[0].lo, cell[0].hi)),
                            Range(std::midpoint(cell[1].lo, cell[1].hi))};
    if (const auto anchor = evaluate(middle)) {
        // Use a common film point so the radius and minimum enclosures
        // retain the correlations lost in direct interval evaluation.
        for (unsigned i = 0; i < 2; ++i) {
            const Range anchored = anchor->coordinate[i] +
                                   whole.jacobian[i][0] * (cell[0] - middle[0]) +
                                   whole.jacobian[i][1] * (cell[1] - middle[1]);
            if (anchored.Finite())
                target[i] =
                    Range(std::max(target[i].lo, anchored.lo), std::min(target[i].hi, anchored.hi));
        }
    }
    const auto& [radial, potential] = whole.jacobian;
    std::array<double, 2> shallow, deep;
    std::array<bool, 2> increasing;
    for (unsigned axis = 0; axis < 2; ++axis) {
        if (!(Abs(potential[axis]).lo > 0.0)) return target;
        const bool reversed = potential[axis].lo > 0.0;
        shallow[axis] = reversed ? cell[axis].hi : cell[axis].lo;
        deep[axis] = reversed ? cell[axis].lo : cell[axis].hi;
        increasing[axis] = (radial[axis].lo > 0.0) != reversed;
    }
    const FilmVector deepest{Range(deep[0]), Range(deep[1])};
    const auto lowest = evaluate(deepest);
    if (lowest) target[1].lo = std::max(target[1].lo, lowest->coordinate[1].lo);
    if (target[1].lo >= 0.0 || target[1].hi < 0.0) return target;
    const FilmVector shallowest{Range(shallow[0]), Range(shallow[1])};
    if (const auto highest = evaluate(shallowest))
        target[1].hi = std::min(target[1].hi, highest->coordinate[1].hi);
    if (!lowest || !(lowest->coordinate[1].hi < 0.0) || target[1].hi < 0.0 ||
        !(Abs(radial[0]).lo > 0.0 && Abs(radial[1]).lo > 0.0) || increasing[0] == increasing[1])
        return target;

    // Along either axis the chosen deep direction decreases the potential.
    // Extrema on the escaping side occur on an edge with the other axis
    // moved fully toward the extremum, then at the edge's shadow crossing.
    const auto crossing = [&](unsigned axis) -> std::optional<Range> {
        auto edge = deepest;
        const auto potential_at = [&](double value) {
            edge[axis] = Range(value);
            const auto point = evaluate(edge);
            return point ? point->coordinate[1] : InvalidRange();
        };
        if (!(potential_at(shallow[axis]).lo > 0.0)) return {};
        Range root = cell[axis];
        const bool sign_is_positive = potential[axis].lo > 0.0;
        const Range slope = Abs(potential[axis]);
        // The bracket contains a crossing and the whole-edge derivative
        // excludes zero. Intersect it with the mean-value enclosure of the
        // root, retaining both signs of the pointwise rounding uncertainty.
        for (unsigned i = 0; i < 8; ++i) {
            const double mid = std::midpoint(root.lo, root.hi);
            const Range value = potential_at(mid);
            const Range oriented = sign_is_positive ? value : Range(0.0) - value;
            const Range image = Range(mid) - oriented / slope;
            if (!image.Finite()) break;
            const Range narrowed(std::max(root.lo, image.lo), std::min(root.hi, image.hi));
            if (!narrowed.Finite()) return {};
            if (narrowed.lo == root.lo && narrowed.hi == root.hi) break;
            root = narrowed;
        }
        edge[axis] = root;
        const auto enclosure = evaluate(edge);
        return enclosure ? std::optional(enclosure->coordinate[0]) : std::nullopt;
    };
    const unsigned increasing_axis = increasing[0] ? 0 : 1;
    if (const auto edge = crossing(increasing_axis))
        target[0].lo = std::max(target[0].lo, edge->lo);
    if (const auto edge = crossing(1 - increasing_axis))
        target[0].hi = std::min(target[0].hi, edge->hi);
    return target;
}

template <typename Evaluate>
FilmVector CoverPotentialSlab(const FilmVector& cell, const StationaryChart& whole,
                              const Evaluate& evaluate, FilmVector target, Range slab) {
    const auto intersect = [](Range a, Range b) {
        return Range(std::max(a.lo, b.lo), std::min(a.hi, b.hi));
    };
    target[1] = intersect(target[1], slab);
    if (target[1].lo > target[1].hi) return target;

    const FilmVector middle{Range(std::midpoint(cell[0].lo, cell[0].hi)),
                            Range(std::midpoint(cell[1].lo, cell[1].hi))};
    const auto anchor = evaluate(middle);
    if (!anchor) return target;
    const auto& [radial, potential] = whole.jacobian;
    // Bound u - slope*H from the same film anchor, then add slope*H
    // using only the requested potential slab. Any finite slope is valid.
    for (unsigned axis = 0; axis < 2; ++axis) {
        if (!(Abs(potential[axis]).lo > 0.0)) continue;
        const Range slope(std::midpoint(radial[axis].lo, radial[axis].hi) /
                          std::midpoint(potential[axis].lo, potential[axis].hi));
        if (!slope.Finite()) continue;
        const Range enclosure = anchor->coordinate[0] +
                                slope * (target[1] - anchor->coordinate[1]) +
                                (radial[0] - slope * potential[0]) * (cell[0] - middle[0]) +
                                (radial[1] - slope * potential[1]) * (cell[1] - middle[1]);
        if (enclosure.Finite()) target[0] = intersect(target[0], enclosure);
    }
    return target;
}

Range BoundGaussian(const FilmVector& box) {
    const Range radius2 = Square(box[0]) + Square(box[1]);
    const Range weight = ExpPoint((Range(-0.5) * Range(radius2.lo)).hi);
    // The original Gaussian integral is 2*pi*(1 - exp(-8)) > 6.
    return Range(weight.hi) / Range(6.0);
}

// For x = C2/(lambda*T*g), the Planck/Rayleigh-Jeans ratio is
// x/expm1(x). Positive Taylor terms give a lower bound on expm1(x)/x
// at the least exponent admitted by the physical shift and spectral band.
Range PlanckFraction(Range shifted_temperature) {
    if (!shifted_temperature.Finite() || !(shifted_temperature.hi > 0.0)) return Range(1.0);
    const Range exponent = core::spectral::PlanckExponentFromWavelengthTemperature(
        Range(core::constants::spectral::kLambdaMax) * Range(shifted_temperature.hi));
    if (!exponent.Finite() || !(exponent.lo > 0.0)) return Range(1.0);
    const Range x(exponent.lo), x2 = Square(x);
    const Range terms = Range(1.0) + x / Range(2.0) + x2 / Range(6.0) + x2 * x / Range(24.0) +
                        Square(x2) / Range(120.0);
    const Range fraction = Range(1.0) / terms;
    return fraction.Finite() ? Range(std::min(1.0, fraction.hi)) : Range(1.0);
}

std::optional<Range> ColourEnvelope(Range camera_frequency, Range gaussian, double brightness) {
    // Bound the Rayleigh-Jeans spectrum at the same 32 wavelengths as
    // point-source transfer. Absolute XYZ and D65 coefficients bound each
    // linear-light channel even when the transform involves cancellation.
    constexpr double first = core::constants::spectral::kLambdaMin;
    constexpr double last = core::constants::spectral::kLambdaMax;
    constexpr double step = (last - first) / 32.0;
    std::array<Range, 3> xyz{};
    for (unsigned i = 0; i < 32; ++i) {
        const double wavelength = first + (i + .5) * step;
        const auto weight = core::spectral::WavelengthToXyz(wavelength * 1e9);
        const Range response = Range(step) / Square(Square(Range(wavelength)));
        xyz[0] = xyz[0] + response * Abs(Range(weight.X));
        xyz[1] = xyz[1] + response * Abs(Range(weight.Y));
        xyz[2] = xyz[2] + response * Abs(Range(weight.Z));
    }
    constexpr auto x = core::colour::XyzD65ToLinearSrgb(1.0, 0.0, 0.0);
    constexpr auto y = core::colour::XyzD65ToLinearSrgb(0.0, 1.0, 0.0);
    constexpr auto z = core::colour::XyzD65ToLinearSrgb(0.0, 0.0, 1.0);
    const auto channel = [&](double a, double b, double c) {
        return (xyz[0] * Abs(Range(a)) + xyz[1] * Abs(Range(b)) + xyz[2] * Abs(Range(c))).hi;
    };
    const double band =
        std::max({channel(x.r, y.r, z.r), channel(x.g, y.g, z.g), channel(x.b, y.b, z.b)});
    // Retain a factor-four margin over the absolute-coefficient envelope
    // for the represented spectral arithmetic.
    const Range result = core::spectral::ScaleRayleighJeansSpectralBand(
        gaussian * Range(4.0) * Range(band), camera_frequency, Range(brightness));
    return result.Finite() ? std::optional(result) : std::nullopt;
}

// The finite film cell ends before some latitude branches become complete
// over radius. Continue the separated radial chart slightly past that edge
// to certify a single branch. Only physical roots contribute to the flux.
std::optional<AzimuthDerivative> ExtendLatitudeBranch(double mass, double spin, Range centre,
                                                      Range scale, const StationaryChart& chart,
                                                      const FiniteCandidate& candidate) {
    const Range extended(0.0, (Range(scale.hi) * Range(65.0 / 64.0)).hi);
    const auto prior =
        EncloseRegularizedRadialPhase(mass, spin, centre, extended, chart.inverse_start, 128);
    const auto shape = MakeFinitePolarShape(mass, spin, centre, extended);
    if (!prior || !shape) return {};
    const auto latitude = candidate.source->latitude;
    const double clearance = (sqrt(shape->amplitude2) - latitude).lo;
    if (!(clearance > 0.0) || !EncloseLatitudeRootMonotonicity(mass, spin, centre, extended,
                                                               chart.initial_mu, clearance, *prior))
        return {};
    const Range edge_scale(extended.hi);
    const auto edge =
        EvaluateFiniteRadialPhase(mass, spin, centre, edge_scale, chart.inverse_start);
    if (!edge) return {};
    const Range edge_log = LogPoint(extended.hi);
    const Range edge_time = Range(-2.0) * edge->leading * edge_log + edge->time_residual;
    const Range target_at_edge = PolarTargetAt(mass, spin, centre, edge_scale, chart, latitude,
                                               candidate.winding, candidate.approaching_equator)[0];
    if (!edge_time.Finite() || !target_at_edge.Finite() || !(target_at_edge.lo > edge_time.hi))
        return {};
    const Range target = PolarTargetAt(mass, spin, centre, extended, chart, latitude,
                                       candidate.winding, candidate.approaching_equator)[0];
    const Range log_scale =
        (prior->time_remainder.value - target) / (Range(2.0) * prior->leading_factor);
    if (!log_scale.Finite()) return {};
    const Range log_branch(log_scale.lo, std::min(edge_log.hi, log_scale.hi));
    const Range separation = ExpBounds(log_branch);
    if (!separation.Finite() || separation.lo > extended.hi) return {};
    return DifferentiateFiniteAzimuth(
        mass, spin, centre, {separation.lo, std::min(separation.hi, extended.hi)}, log_branch,
        chart, candidate.winding, candidate.approaching_equator, latitude);
}

std::optional<Range> BoundAzimuthImages(double mass, double spin, Range centre, Range scale,
                                        const StationaryChart& chart, const CatalogueScreen& screen,
                                        const PolarIntegralTable& polar, FiniteCandidate candidate,
                                        const std::function<bool()>& cancelled,
                                        std::size_t& remaining,
                                        const NearCriticalPhases* shared_phases = nullptr,
                                        AzimuthDerivativeCache* derivative_cache = nullptr) {
    if (cancelled && cancelled()) return {};
    const auto& star = *candidate.source;
    std::optional<RefinedCandidate> refined;
    if (shared_phases && candidate.log_scale.hi <= shared_phases->maximum_log_scale)
        refined = shared_phases->Refine(candidate);
    const bool used_shared_phases = refined.has_value();
    if (!refined)
        refined = RefineFiniteAzimuth(mass, spin, centre, scale, chart, candidate, star.latitude,
                                      star.azimuth);
    if (!refined) return {};
    if (!refined->possible) return Range{};
    const Range wraps = (refined->azimuth - star.azimuth) / (Range(2.0) * kPiBounds);
    const Range separation = ExpBounds(refined->log_scale);
    if (!wraps.Finite() || !separation.Finite()) return {};
    const double first = std::ceil(wraps.lo), last = std::floor(wraps.hi);
    if (first > last) return Range{};
    // Count the physical azimuth wraps using a branch continuous over
    // radius. Where necessary, certify that branch on a wider chart.
    const bool whole_latitude = EntireLatitudeBranchExists(screen, polar, candidate);
    if (!whole_latitude && (remaining == 0 || (cancelled && cancelled()))) return {};
    if (!whole_latitude) --remaining;
    const auto derivative =
        whole_latitude
            ? DifferentiateFiniteAzimuth(
                  mass, spin, centre, Range(separation.lo, std::min(separation.hi, scale.hi)),
                  refined->log_scale, chart, candidate.winding, candidate.approaching_equator,
                  star.latitude, derivative_cache)
            : ExtendLatitudeBranch(mass, spin, centre, scale, chart, candidate);
    if (!whole_latitude && !derivative) return {};
    if (derivative) {
        const Range slope = Abs(derivative->conditioned_radial_slope);
        if (slope.lo > 0.0) {
            const Range roots = Range(last) - Range(first) + Range(1.0);
            const Range density =
                roots * Range(2.0) * Square(separation) /
                (slope * derivative->latitude_log_slope_magnitude * derivative->mu_speed);
            if (density.Finite()) return density;
        }
    }

    candidate.log_scale = refined->log_scale;
    if (used_shared_phases) {
        if (remaining == 0) return {};
        --remaining;
        return BoundAzimuthImages(mass, spin, centre, scale, chart, screen, polar, candidate,
                                  cancelled, remaining, nullptr, derivative_cache);
    }

    // An inconclusive derivative need not imply a caustic image. Retest
    // longitude on each radius half before requesting a derivative there.
    // Closed halves may count a shared endpoint twice, conservatively.
    const double middle = std::midpoint(centre.lo, centre.hi);
    if (!(centre.lo < middle && middle < centre.hi)) return {};
    Range total;
    for (Range half : {Range(centre.lo, middle), Range(middle, centre.hi)}) {
        if (remaining == 0) return {};
        --remaining;
        const auto bound =
            BoundAzimuthImages(mass, spin, half, scale, chart, screen, polar, candidate, cancelled,
                               remaining, nullptr, derivative_cache);
        if (!bound) return {};
        total = total + *bound;
    }
    return total.Finite() ? std::optional(total) : std::nullopt;
}
}  // namespace

class KerrDetectorCatalogue {
  public:
    explicit KerrDetectorCatalogue(std::span<const core::StarEntry> entries) : stars_(entries) {}

    std::optional<AngularCatalogue::Direction> EncloseSourceDirection(std::uint32_t index) const {
        if (index >= stars_.size()) return {};
        return AngularCatalogue::EncloseDirection(stars_[index]);
    }

    const AngularCatalogue* Get(const std::function<bool()>& cancelled) const {
        std::call_once(prepare_, [&] {
            try {
                angular_ = AngularCatalogue::Build(stars_, cancelled);
            } catch (const std::bad_alloc&) {
                // The optional enclosure cannot crowd out the original detector.
            }
        });
        return angular_ ? &*angular_ : nullptr;
    }

  private:
    std::span<const core::StarEntry> stars_;
    mutable std::once_flag prepare_;
    mutable std::optional<AngularCatalogue> angular_;
};

std::shared_ptr<const KerrDetectorCatalogue> PrepareKerrDetectorCatalogue(
    const core::StarfieldSpatialIndex& stars) {
    return std::make_shared<KerrDetectorCatalogue>(stars.Stars());
}

std::optional<core::LensType> FixedPointDetectorLens(const core::ICamera& camera) {
    const auto& type = typeid(camera);
    if (type != typeid(core::ThinLensCamera) && type != typeid(core::PinholeCamera)) return {};
    const auto lens = camera.GetLensType();
    if (!core::camera_detail::SupportsFixedPupilFilm(lens, camera.GetConfig())) return {};
    return lens;
}

namespace {
struct SourceProjection {
    Range latitude, azimuth;
    Range offset;
    FilmVector coefficient;

    static SourceProjection PerpendicularTo(const AffineFilmMap& map, unsigned axis) {
        const auto& [first, second] = map.coordinates;
        const Range mu = axis == 0 ? first.first : first.second;
        const Range phi = axis == 0 ? second.first : second.second;
        const auto finite_midpoint = [](Range value) {
            return value.Finite() ? std::midpoint(value.lo, value.hi) : 0.0;
        };
        const double normal_mu = finite_midpoint(phi), normal_phi = -finite_midpoint(mu);
        const double scale = std::max(std::abs(normal_mu), std::abs(normal_phi));
        if (!(scale > 0.0)) return {};
        const Range a(normal_mu / scale), b(normal_phi / scale);
        return {a,
                b,
                a * (first.centre + first.remainder) + b * (second.centre + second.remainder),
                {a * first.first + b * second.first, a * first.second + b * second.second}};
    }

    // Solve the projected sky bound for unwrapped longitude across
    // the full film rectangle and the catalogue row's latitude band.
    Range LongitudeReach(Range source_mu) const {
        const Range unit(-1.0, 1.0);
        const Range reachable = offset + coefficient[0] * unit + coefficient[1] * unit;
        const Range delta = reachable - latitude * source_mu;
        if (azimuth.lo > 0.0) return delta / azimuth;
        if (azimuth.hi < 0.0) return (Range{} - delta) / (Range{} - azimuth);
        return InvalidRange();
    }

    bool Constrain(Range source_mu, Range source_phi, unsigned axis, FilmVector& film) const {
        const Range target = latitude * source_mu + azimuth * source_phi;
        const Range fixed = offset + coefficient[1 - axis] * film[1 - axis];
        const Range reachable = fixed + coefficient[axis] * film[axis];
        if (!target.Finite() || !reachable.Finite()) return true;
        if (reachable.hi < target.lo || target.hi < reachable.lo) return false;

        const auto slope = coefficient[axis];
        Range inverse;
        if (slope.lo > 0.0)
            inverse = (target - fixed) / slope;
        else if (slope.hi < 0.0)
            inverse = (fixed - target) / (Range{} - slope);
        else
            return true;
        if (!inverse.Finite()) return true;
        auto& position = film[axis];
        position = Range(std::max(position.lo, inverse.lo), std::min(position.hi, inverse.hi));
        return position.Finite();
    }
};

// A single exterior flight can meet two adjacent polar quarters. Keep the
// radial flight and the launch phase common to all catalogue directions.
class ConditionedPolarScreen {
  public:
    struct Arc {
        unsigned quarter;
        Range angle;
        Range latitude;
    };

    static std::optional<ConditionedPolarScreen> Make(double mass, double spin,
                                                      const AffineLaunch& launch,
                                                      const std::function<bool()>& cancelled) {
        const auto lambda = (PupilAffine{} - launch.angular) / (PupilAffine{} - launch.energy);
        const bool positive = lambda.Bounds().lo > 0.0;
        const bool poleward = launch.mu_rate.Bounds().lo > 0.0;
        if (!(launch.mu.Bounds().lo > 0.0 && launch.nx.Bounds().lo > 0.0 &&
              (positive || lambda.Bounds().hi < 0.0) &&
              (poleward || launch.mu_rate.Bounds().hi < 0.0)))
            return {};
        const auto flight = EncloseAffineFlight(mass, spin, launch, lambda, cancelled, true);
        if (!flight || !flight->turn_drag) return {};

        const PupilAffine a(spin), a2(Square(Range(spin)));
        const auto carter = launch.carter / Square(launch.energy);
        const auto eta = carter - Square(lambda - a);
        const auto b = PupilAffine(2.0) * a2 - carter - PupilAffine(2.0) * a * lambda;
        const auto omega2 = (sqrt(Square(b) + PupilAffine(4.0) * a2 * eta) - b) * PupilAffine(.5);
        const auto complement = Square(lambda) / (omega2 + a2);
        const auto amplitude2 = PupilAffine(1.0) - complement;
        const auto amplitude = sqrt(amplitude2);
        const auto omega = sqrt(omega2);
        const PolarCorrections correction{a2 / omega2, amplitude2, sqrt(complement)};
        const auto initial_angle = AffineAsin(launch.mu / amplitude);
        if (!initial_angle.Bounds().Finite() || !(complement.Bounds().lo > 0.0)) return {};

        const auto primitive = [&](const PupilAffine& theta) {
            const auto part = correction.IntegrateTight(theta);
            return AffinePhase{theta + part[0], correction.LeadingAzimuth(theta) + part[1]};
        };
        const auto quarter = primitive(PupilAffine(kPiBounds * Range(.5)));
        auto start = primitive(initial_angle);
        if (!poleward)
            for (unsigned axis = 0; axis < 2; ++axis)
                start[axis] = PupilAffine(2.0) * quarter[axis] - start[axis];
        const auto total = start[0] + omega * flight->phase[0];
        const auto count = (total / quarter[0]).Bounds();
        if (!count.Finite() || count.lo < 0.0 || count.hi >= std::numeric_limits<unsigned>::max())
            return {};
        const auto first = static_cast<unsigned>(count.lo), last = static_cast<unsigned>(count.hi);
        if (last - first > 1) return {};

        const Range m(mass), sr(spin), d = sqrt(Square(m) - Square(sr));
        const auto fixed = AtanUnit((launch.ny / launch.nx).Bounds()) +
                           sr / (Range(2.0) * d) *
                               LogBounds((Range(1.0) - (m - d) * launch.start) /
                                         (Range(1.0) - (m + d) * launch.start));
        const auto align = *flight->turn_drag / omega;
        const PupilAffine sign(positive ? -1.0 : 1.0);
        const auto part = [&](AffinePhase p) { return sign * p[1] + align * p[0]; };
        ConditionedPolarScreen result{correction,
                                      amplitude.Bounds(),
                                      align.Bounds(),
                                      sign.Bounds(),
                                      fixed + flight->phase[1].Bounds() - part(start).Bounds(),
                                      part(quarter).Bounds(),
                                      {}};
        if (!result.offset_.Finite() || !result.quarter_.Finite()) return {};

        const auto half_pi = kPiBounds * Range(.5);
        const Range density =
            Range(1.0) / sqrt(Range(1.0) + correction.ratio.Bounds() * amplitude2.Bounds());
        if (!density.Finite() || !(density.lo > 0.0)) return {};
        for (unsigned k = first; k <= last; ++k) {
            const bool outward = k % 2 == 0;
            const auto p = (outward ? total - PupilAffine(k) * quarter[0]
                                    : PupilAffine(k + 1) * quarter[0] - total)
                               .Bounds();
            const auto ratio = p / Range(density.lo, 1.0);
            if (!ratio.Finite()) return {};
            const Range theta(std::max(0.0, ratio.lo), std::min(half_pi.hi, ratio.hi));
            if (!theta.Finite()) continue;
            const auto latitude = result.amplitude_ * SineLobe(theta);
            if (!latitude.Finite()) return {};
            result.arcs_[k - first] = Arc{k, theta, latitude};
        }
        return result;
    }

    std::optional<Range> Longitude(Range theta, unsigned quarter) const {
        const auto mid = std::midpoint(theta.lo, theta.hi);
        const PupilAffine centre(mid);
        const auto terms = correction_.IntegrateTight(centre);
        const auto phi = correction_.LeadingAzimuth(centre);
        const auto at_middle =
            sign_ * (phi + terms[1]).Bounds() + align_ * (centre + terms[0]).Bounds();

        // Combine the polar longitude and the drag time before bounding
        // their variation. The common arrival phase is used for both.
        const Range sin2 = Square(SineLobe(theta));
        const auto mu2 = correction_.amplitude2.Bounds() * sin2;
        const auto frequency = sqrt(Range(1.0) + correction_.ratio.Bounds() * mu2);
        const auto polar = correction_.complement_root.Bounds() *
                           sqrt(Range(1.0) + correction_.ratio.Bounds()) / (Range(1.0) - mu2);
        const auto slope = (sign_ * polar + align_) / frequency;
        const auto part = at_middle + slope * (theta - Range(mid));
        const bool outward = quarter % 2 == 0;
        const auto longitude = offset_ + (outward ? Range(quarter) * quarter_ + part
                                                  : Range(quarter + 1) * quarter_ - part);
        if (!longitude.Finite()) return {};
        return longitude;
    }

    Range AngleAtLatitude(const Arc& arc, Range latitude) const {
        const auto ratio = latitude / amplitude_;
        if (!ratio.Finite()) return arc.angle;
        const auto half_pi = kPiBounds * Range(.5);
        if (ratio.lo > 1.0 || ratio.hi < 0.0) return InvalidRange();
        const Range lower = ratio.lo >= 1.0 ? half_pi : AsinPoint(std::max(0.0, ratio.lo));
        const Range upper = ratio.hi >= 1.0 ? half_pi : AsinPoint(ratio.hi);
        if (!lower.Finite() || !upper.Finite()) return arc.angle;
        return Range(std::max(arc.angle.lo, lower.lo), std::min(arc.angle.hi, upper.hi));
    }

    const auto& Arcs() const { return arcs_; }

  private:
    ConditionedPolarScreen(PolarCorrections correction, Range amplitude, Range align, Range sign,
                           Range offset, Range quarter, std::array<std::optional<Arc>, 2> arcs)
        : correction_(correction),
          amplitude_(amplitude),
          align_(align),
          sign_(sign),
          offset_(offset),
          quarter_(quarter),
          arcs_(arcs) {}

    PolarCorrections correction_;
    Range amplitude_, align_, sign_, offset_, quarter_;
    std::array<std::optional<Arc>, 2> arcs_;
};

template <typename Resolve>
bool ScreenConditionedPolarFlight(const ConditionedPolarScreen& screen,
                                  const AngularCatalogue& catalogue, std::size_t& remaining,
                                  const std::function<bool()>& cancelled, const Resolve& resolve) {
    bool covered = false;
    for (const auto& arc : screen.Arcs()) {
        if (!arc) continue;
        covered = true;
        for (const auto& row : catalogue.Rows(arc->quarter % 4 < 2)) {
            if (cancelled && cancelled()) return false;
            if (row.entries.empty() || row.latitude.hi < arc->latitude.lo ||
                row.latitude.lo > arc->latitude.hi)
                continue;
            const auto angles = screen.AngleAtLatitude(*arc, row.latitude);
            if (!angles.Finite()) continue;
            const auto window = screen.Longitude(angles, arc->quarter);
            if (!window) return false;
            if (!row.Query(*window, [&](const AngularCatalogue::Entry& entry) {
                    if (remaining == 0 || (cancelled && cancelled())) return false;
                    --remaining;
                    const auto source_angle = screen.AngleAtLatitude(*arc, entry.latitude);
                    if (!source_angle.Finite()) return true;
                    const auto longitude = screen.Longitude(source_angle, arc->quarter);
                    return (longitude && !AzimuthMayMatch(*longitude, entry.azimuth)) ||
                           resolve(arc->quarter, entry);
                }))
                return false;
        }
    }
    return covered;
}

bool ExcludesConditionedSource(core::LensType lens, const core::CameraConfig& camera,
                               const core::KerrSchildParams& metric,
                               const backend::DetectorLaunchFrame& launch,
                               const DetectorCoordinate& origin, std::array<PupilAffine, 2>& film,
                               const AffineLaunch& initial, unsigned quarter,
                               const AngularCatalogue::Direction& direction,
                               const std::function<bool()>& cancelled) {
    const FilmVector source{direction.signed_latitude, Range{}};
    const auto enclose = [&](const AffineLaunch& state) {
        return EncloseAffineFilmMap(metric.M, metric.a, state, cancelled,
                                    FilmMapMode::TightSourceSupport, &source, quarter);
    };
    auto bound = enclose(initial);
    const Range unit(-1.0, 1.0);
    const auto divide = [](Range numerator, Range denominator) {
        return denominator.hi < 0.0 ? (Range{} - numerator) / (Range{} - denominator)
                                    : numerator / denominator;
    };
    const auto intersect = [](Range a, Range b) {
        return Range(std::max(a.lo, b.lo), std::min(a.hi, b.hi));
    };
    constexpr unsigned refinements = 6;
    for (unsigned i = 0; bound && bound->latitude_conditioned_longitude; ++i) {
        const auto& time = bound->coordinates[0];
        if (const auto span = time.Bounds(); span.lo > 0.0 || span.hi < 0.0) return true;
        const auto longitude = bound->latitude_conditioned_longitude->Bounds();
        if (!AzimuthMayMatch(longitude, direction.azimuth)) return true;
        if (i == refinements || (cancelled && cancelled())) return false;

        FilmVector local{unit, unit};
        {
            const Range period = Range(2.0) * kPiBounds;
            const auto wraps = (longitude - direction.azimuth) / period;
            if (wraps.Finite() && std::ceil(wraps.lo) == std::floor(wraps.hi)) {
                const auto lift = direction.azimuth + Range(std::ceil(wraps.lo)) * period;
                bound->coordinates[1] = *bound->latitude_conditioned_longitude;
                const std::array projection{SourceProjection::PerpendicularTo(*bound, 0),
                                            SourceProjection::PerpendicularTo(*bound, 1)};
                if (!projection[0].Constrain({}, lift, 1, local) ||
                    !projection[1].Constrain({}, lift, 0, local) ||
                    !projection[0].Constrain({}, lift, 1, local))
                    return true;
            }
        }

        const bool swap_axes = Abs(time.first).lo > Abs(time.second).lo;
        const auto a = swap_axes ? time.second : time.first;
        const auto b = swap_axes ? time.first : time.second;
        if (!a.Finite() || !b.Finite() || !(Abs(b).lo > 0.0)) return false;
        const Range slope(-std::midpoint(a.lo, a.hi) / std::midpoint(b.lo, b.hi));
        const auto u_limit = local[swap_axes ? 1 : 0], v_limit = local[swap_axes ? 0 : 1];
        // At a zero of c + a*u + b*v + r, the offset v - slope*u
        // belongs to this interval. It defines a parallelogram that
        // retains every possible image while keeping u and v coupled.
        const auto residual =
            divide(Range{} - time.centre - time.remainder - (a + b * slope) * u_limit, b);
        if (!residual.Finite()) return false;
        const auto offset = intersect(residual, v_limit - slope * u_limit);
        if (offset.lo > offset.hi) return true;
        const auto along =
            slope.IsPoint(0.0) ? u_limit : intersect(u_limit, divide(v_limit - offset, slope));
        if (along.lo > along.hi) return true;
        if (!along.Finite()) return false;
        const auto u = PupilAffine::Coordinate(along, true);
        const auto v = PupilAffine(slope) * u + PupilAffine::Coordinate(offset, false);
        const auto& first = swap_axes ? v : u;
        const auto& second = swap_axes ? u : v;
        for (auto& axis : film)
            axis = PupilAffine(axis.centre + axis.remainder) + PupilAffine(axis.first) * first +
                   PupilAffine(axis.second) * second;
        const auto state =
            EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, film[0], film[1]);
        bound = state ? enclose(*state) : std::nullopt;
    }
    return false;
}

void IncludeFilm(std::optional<FilmVector>& total, const FilmVector& additional) {
    if (!total) {
        total = additional;
        return;
    }
    for (unsigned axis = 0; axis < 2; ++axis)
        (*total)[axis] = Range(std::min((*total)[axis].lo, additional[axis].lo),
                               std::max((*total)[axis].hi, additional[axis].hi));
}

std::optional<FilmVector> SourceFilmSupport(const std::array<SourceProjection, 2>& projection,
                                            Range sky_phi, Range source_mu, Range source_phi) {
    const FilmVector full{Range(-1.0, 1.0), Range(-1.0, 1.0)};
    if (!source_mu.Finite() || !source_phi.Finite()) return full;
    const Range period = Range(2.0) * kPiBounds;
    const Range windings = (sky_phi - source_phi) / period;
    const double first = std::ceil(windings.lo), last = std::floor(windings.hi);
    if (!windings.Finite() || Magnitude(windings) > 1000000.0 || last - first > 1.0) return full;
    std::optional<FilmVector> support;
    for (double lift = first; lift <= last; ++lift) {
        auto local = full;
        const Range longitude = source_phi + Range(lift) * period;
        // Each projection suppresses the other film column. The interval
        // solve still includes coefficient uncertainty and nonlinear error.
        if (projection[0].Constrain(source_mu, longitude, 1, local) &&
            projection[1].Constrain(source_mu, longitude, 0, local) &&
            projection[0].Constrain(source_mu, longitude, 1, local))
            IncludeFilm(support, local);
    }
    return support;
}
PointDetectorCell FilmCell(const FilmVector& box) {
    return {{box[0].lo, box[1].lo}, {box[0].hi, box[1].hi}};
}

struct FilmImageProof {
    std::optional<FilmVector> root{};
    bool empty = false;
};

// Try a local chart around a proposed zero. A certificate is usable only
// after separate exclusion of every part of the candidate support outside it.
FilmImageProof ProveConditionedStrip(const FilmVector& outer,
                                     const std::array<PupilAffine, 2>& film, const auto& launch_at,
                                     const auto& enclose, const auto& differentiate,
                                     const std::function<bool()>& cancelled) {
    const auto middle = [](Range value) { return std::midpoint(value.lo, value.hi); };
    const FilmVector hull{film[0].Bounds(), film[1].Bounds()};
    const auto derivative_at = [&](const std::array<PupilAffine, 2>& xy,
                                   const FilmMatrix& gradients, const AffineLaunch& affine,
                                   const AffineFilmMap& map) {
        auto state =
            launch_at(FilmJet(xy[0].Bounds(), gradients[0]), FilmJet(xy[1].Bounds(), gradients[1]));
        if (!state) return std::optional<ForwardDerivative>{};
        const auto narrow = [](FilmJet& jet, const PupilAffine& value) {
            const auto range = value.Bounds();
            jet.value = Range(std::max(jet.value.lo, range.lo), std::min(jet.value.hi, range.hi));
        };
        for (unsigned i = 0; i < state->coefficients.size(); ++i)
            narrow(state->coefficients[i], affine.coefficients[i]);
        narrow(state->energy, affine.energy);
        narrow(state->angular, affine.angular);
        narrow(state->carter, affine.carter);
        narrow(state->mu, affine.mu);
        narrow(state->mu_rate, affine.mu_rate);
        return differentiate(*state, map);
    };
    const auto point = [&](double x, double y) {
        return launch_at(PupilAffine(x), PupilAffine(y));
    };
    const auto residuals = [](const AffineFilmMap& map) -> FilmVector {
        return {map.coordinates[0].Bounds(), map.latitude_conditioned_longitude->Bounds()};
    };
    double x = middle(hull[0]), y = middle(hull[1]);
    double slope = 0.0;
    std::optional<AffineFilmMap> anchor;
    const FilmMatrix identity{FilmVector{Range(1.0), {}}, FilmVector{Range{}, Range(1.0)}};
    for (unsigned step = 0; step < 4; ++step) {
        if (cancelled && cancelled()) return {};
        const auto affine = point(x, y);
        anchor = affine ? enclose(*affine, RadialTurnCoordinate::FixedFilmAnchor) : std::nullopt;
        if (!anchor || !anchor->latitude_conditioned_longitude) return {};
        const auto j = derivative_at({PupilAffine(x), PupilAffine(y)}, identity, *affine, *anchor);
        const auto chart = j ? ProveForwardImageChart(*j) : std::nullopt;
        if (!chart || !(Abs(j->raw[0][1]).lo > 0.0)) return {};
        slope = -middle(j->raw[0][0]) / middle(j->raw[0][1]);
        if (step == 3) break;
        const auto r = residuals(*anchor);
        const auto& inverse = chart->preconditioner;
        x -= middle(inverse[0][0] * r[0] + inverse[0][1] * r[1]);
        y -= middle(inverse[1][0] * r[0] + inverse[1][1] * r[1]);
    }
    const auto dx = film[0] - PupilAffine(x);
    const auto du = dx.Bounds();
    const auto dv = (film[1] - PupilAffine(y) - PupilAffine(slope) * dx).Bounds();
    if (!(du.Finite() && dv.Finite())) return {};
    const auto film_box = [&](Range u, Range v) {
        const auto first = PupilAffine::Coordinate(u, true);
        return std::array{PupilAffine(x) + first, PupilAffine(y) + PupilAffine(slope) * first +
                                                      PupilAffine::Coordinate(v, false)};
    };
    const auto strip_derivative = [&](const std::array<PupilAffine, 2>& xy, double u, double v) {
        const auto affine = launch_at(xy[0], xy[1]);
        const auto map = affine ? enclose(*affine) : std::nullopt;
        const FilmMatrix axes{FilmVector{Range(u), {}},
                              FilmVector{Range(slope) * Range(u), Range(v)}};
        return map ? derivative_at(xy, axes, *affine, *map) : std::nullopt;
    };
    const auto excludes = [&](Range u, Range v) {
        const auto j = strip_derivative(film_box(u, v), 1.0, 1.0);
        if (!j) return false;
        const double a = middle(u), b = middle(v);
        const auto xy = film_box(Range(a), Range(b));
        const auto affine = launch_at(xy[0], xy[1]);
        const auto centre =
            affine ? enclose(*affine, RadialTurnCoordinate::FixedFilmAnchor) : std::nullopt;
        if (!centre || !centre->latitude_conditioned_longitude) return false;
        const double weight = -middle(j->raw[1][1]) / middle(j->raw[0][1]);
        for (const FilmVector& row :
             {FilmVector{Range(weight), Range(1.0)}, identity[0], identity[1]}) {
            if (!std::ranges::all_of(row, &Range::Finite)) continue;
            const auto bias = (PupilAffine(row[0]) * centre->coordinates[0] +
                               PupilAffine(row[1]) * *centre->latitude_conditioned_longitude)
                                  .Bounds();
            const auto gradient = [&](unsigned axis) {
                return ProjectForwardDerivative(
                    *j, row, axis, row[0] * j->raw[0][axis] + row[1] * j->raw[1][axis]);
            };
            const auto g0 = gradient(0), g1 = gradient(1);
            if (!(bias.Finite() && g0.Finite() && g1.Finite())) continue;
            const Range value = bias + g0 * (u - Range(a)) + g1 * (v - Range(b));
            if (value.Finite() && (value.lo > 0.0 || value.hi < 0.0)) return true;
        }
        return false;
    };

    const Range unit(-1.0, 1.0);
    // The box sizes seed the interval test. Only a strict inclusion can
    // establish a root and all four remaining strips must exclude a zero.
    constexpr double half_v = 0x1p-26;
    for (const double half_u : {0x1p-20, 0x1p-19}) {
        const auto j = strip_derivative(film_box(Range(-half_u, half_u), Range(-half_v, half_v)),
                                        half_u, half_v);
        const auto chart = j ? ProveForwardImageChart(*j) : std::nullopt;
        if (!chart) continue;
        const auto& [q, remainder, contraction] = *chart;
        if (!(Abs(q[0][0] * q[1][1] - q[0][1] * q[1][0]).lo > 0.0)) continue;
        const auto r = residuals(*anchor);
        const auto centred = [&](const FilmVector& box, unsigned axis) {
            return Range{} - q[axis][0] * r[0] - q[axis][1] * r[1] + remainder[axis][0] * box[0] +
                   remainder[axis][1] * box[1];
        };
        FilmVector image{centred({unit, unit}, 0), centred({unit, unit}, 1)};
        if (!std::ranges::all_of(image, [&](Range axis) {
                return axis.Finite() && unit.lo < axis.lo && axis.hi < unit.hi;
            }))
            continue;
        for (unsigned i = 0; i < 4; ++i) {
            const FilmVector next{centred(image, 0), centred(image, 1)};
            for (unsigned axis = 0; axis < 2; ++axis)
                image[axis] = Range(std::max(image[axis].lo, next[axis].lo),
                                    std::min(image[axis].hi, next[axis].hi));
            if (!std::ranges::all_of(image, &Range::Finite)) return {};
        }
        const FilmVector root{
            Range(x) + Range(half_u) * image[0],
            Range(y) + Range(slope) * Range(half_u) * image[0] + Range(half_v) * image[1]};
        if (!std::ranges::all_of(root, &Range::Finite)) return {};
        const bool interior = outer[0].lo < root[0].lo && root[0].hi < outer[0].hi &&
                              outer[1].lo < root[1].lo && root[1].hi < outer[1].hi;
        const bool exterior = root[0].hi < outer[0].lo || outer[0].hi < root[0].lo ||
                              root[1].hi < outer[1].lo || outer[1].hi < root[1].lo;
        if (!interior && !exterior) continue;
        unsigned queries = 0;
        const auto cover = [&](auto&& self, Range u, Range v, unsigned depth) -> bool {
            if (u.lo > u.hi || v.lo > v.hi) return true;
            if (++queries > 64 || (cancelled && cancelled())) return false;
            if (excludes(u, v)) return true;
            if (depth == 10) return false;
            if ((u.hi - u.lo) > 16.0 * (v.hi - v.lo)) {
                const double cut = middle(u);
                return u.lo < cut && cut < u.hi && self(self, Range(u.lo, cut), v, depth + 1) &&
                       self(self, Range(cut, u.hi), v, depth + 1);
            }
            const double cut = middle(v);
            return v.lo < cut && cut < v.hi && self(self, u, Range(v.lo, cut), depth + 1) &&
                   self(self, u, Range(cut, v.hi), depth + 1);
        };
        const auto between = Range(std::max(du.lo, -half_u), std::min(du.hi, half_u));
        if (cover(cover, Range(du.lo, std::min(du.hi, -half_u)), dv, 0) &&
            cover(cover, Range(std::max(du.lo, half_u), du.hi), dv, 0) &&
            cover(cover, between, Range(dv.lo, std::min(dv.hi, -half_v)), 0) &&
            cover(cover, between, Range(std::max(dv.lo, half_v), dv.hi), 0))
            return exterior ? FilmImageProof{.empty = true} : FilmImageProof{.root = root};
    }
    return {};
}

FilmImageProof ProveConditionedImage(core::LensType lens, const core::CameraConfig& camera,
                                     const core::KerrSchildParams& metric,
                                     const backend::DetectorLaunchFrame& launch,
                                     const DetectorCoordinate& origin, const AffineLaunch& initial,
                                     const FilmVector& outer,
                                     const std::array<PupilAffine, 2>& film, unsigned quarter,
                                     const AngularCatalogue::Direction& direction,
                                     const std::function<bool()>& cancelled) {
    const FilmVector hull{film[0].Bounds(), film[1].Bounds()};
    if (!std::ranges::all_of(hull, &Range::Finite) || hull[0].hi - hull[0].lo > 0x1p-12 ||
        hull[1].hi - hull[1].lo > 0x1p-12 || (cancelled && cancelled()))
        return {};
    FilmVector target{direction.signed_latitude, direction.azimuth};
    const auto enclose = [&](const AffineLaunch& state,
                             RadialTurnCoordinate turn_coordinate = RadialTurnCoordinate::Film) {
        return EncloseAffineFilmMap(metric.M, metric.a, state, cancelled,
                                    FilmMapMode::TightSourceSupport, &target, quarter,
                                    turn_coordinate);
    };
    const auto residual = enclose(initial);
    if (!residual || !residual->latitude_conditioned_longitude) return {};
    const Range period = Range(2.0) * kPiBounds;
    const auto winding = residual->latitude_conditioned_longitude->Bounds() / period;
    if (!winding.Finite() || Magnitude(winding) > 1000000.0 ||
        std::ceil(winding.lo) != std::floor(winding.hi))
        return {};
    target[1] = target[1] + Range(std::ceil(winding.lo)) * period;

    const auto launch_at = [&](auto x, auto y) {
        return EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, x, y);
    };
    const auto refined_derivative = [&](const FilmRadialState& state, const AffineFilmMap& map) {
        return EncloseForwardDerivative(metric.M, metric.a, state, map, 128, true, true);
    };
    const auto fallback = [&] {
        return ProveConditionedStrip(outer, film, launch_at, enclose, refined_derivative,
                                     cancelled);
    };
    if (hull[0].hi - hull[0].lo > 0x1p-16 || hull[1].hi - hull[1].lo > 0x1p-16) return fallback();

    const auto& time = residual->coordinates[0];
    if (!(Abs(time.second).lo > 0.0)) return {};
    const double slope = -std::midpoint(time.first.lo, time.first.hi) /
                         std::midpoint(time.second.lo, time.second.hi);
    const double ox = std::midpoint(hull[0].lo, hull[0].hi);
    const double oy = std::midpoint(hull[1].lo, hull[1].hi);
    const auto dx = film[0] - PupilAffine(ox);
    const auto dy = film[1] - PupilAffine(oy) - PupilAffine(slope) * dx;
    const auto u = dx.Bounds(), v = dy.Bounds();
    if (!u.Finite() || !v.Finite()) return {};

    const auto at = [&](PupilAffine x, PupilAffine y,
                        RadialTurnCoordinate turn_coordinate = RadialTurnCoordinate::Film) {
        const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, x, y);
        return state ? enclose(*state, turn_coordinate) : std::nullopt;
    };
    const auto anchor = at(PupilAffine(ox), PupilAffine(oy));
    if (!anchor || !anchor->latitude_conditioned_longitude) return {};
    std::optional<std::optional<AffineFilmMap>> precise;
    const auto precise_anchor = [&]() -> const std::optional<AffineFilmMap>& {
        if (!precise)
            precise.emplace(
                at(PupilAffine(ox), PupilAffine(oy), RadialTurnCoordinate::FixedFilmAnchor));
        return *precise;
    };
    const Range unit(-1.0, 1.0);
    for (const double pad : {1.25, 2.0, 4.0}) {
        const double du = std::max(pad * Magnitude(u), 0x1p-28);
        const double dv = std::max(pad * Magnitude(v), 0x1p-28);
        const double tangent_y = slope * du;
        const auto normalized_u = dx / PupilAffine(du);
        const auto normalized_v =
            (film[1] - PupilAffine(oy) - PupilAffine(tangent_y) * normalized_u) / PupilAffine(dv);
        const FilmVector support{normalized_u.Bounds(), normalized_v.Bounds()};
        if (!std::ranges::all_of(support, [&](Range axis) {
                return axis.Finite() && unit.lo <= axis.lo && axis.hi <= unit.hi;
            }))
            continue;
        const auto s = PupilAffine::Coordinate(unit, true),
                   t = PupilAffine::Coordinate(unit, false);
        const auto x = PupilAffine(ox) + PupilAffine(du) * s;
        const auto y = PupilAffine(oy) + PupilAffine(tangent_y) * s + PupilAffine(dv) * t;
        const auto xb = x.Bounds(), yb = y.Bounds();
        if (!xb.Finite() || !yb.Finite()) continue;
        const auto enclosed = at(x, y);
        if (!enclosed) continue;

        // Differentiate along the film strip before taking intervals. This
        // retains the shared radial sensitivity in both coordinate rows.
        const FilmJet jx(xb, {Range(du), Range{}}), jy(yb, {Range(tangent_y), Range(dv)});
        const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, jx, jy);
        const auto derivative =
            state ? EncloseForwardDerivative(metric.M, metric.a, *state, *enclosed, 128, true)
                  : std::nullopt;
        const auto chart = derivative ? ProveForwardImageChart(*derivative) : std::nullopt;
        if (!chart) continue;
        const auto& [inverse, departure, _] = *chart;
        if (!(Abs(inverse[0][0] * inverse[1][1] - inverse[0][1] * inverse[1][0]).lo > 0.0))
            continue;
        const auto image_centre = [&](const AffineFilmMap& point) -> FilmVector {
            const auto time = point.coordinates[0].Bounds();
            const auto longitude = point.latitude_conditioned_longitude->Bounds();
            return {Range{} - inverse[0][0] * time - inverse[0][1] * longitude,
                    Range{} - inverse[1][0] * time - inverse[1][1] * longitude};
        };
        auto centre = image_centre(*anchor);
        const auto advance = [&](const FilmVector& domain) -> FilmVector {
            return {centre[0] + departure[0][0] * domain[0] + departure[0][1] * domain[1],
                    centre[1] + departure[1][0] * domain[0] + departure[1][1] * domain[1]};
        };
        auto image = advance({unit, unit});
        if (!std::ranges::all_of(image, [](Range axis) {
                return axis.Finite() && axis.lo > -1.0 && axis.hi < 1.0;
            })) {
            const auto& refined = precise_anchor();
            if (!refined || !refined->latitude_conditioned_longitude) continue;
            centre = image_centre(*refined);
            // Any zero in the cell belongs to both the candidate support
            // and its interval Newton image. Exclusion needs no existence
            // proof in the surrounding strip.
            const auto possible = advance(support);
            if (!std::ranges::all_of(possible, &Range::Finite)) continue;
            for (unsigned axis = 0; axis < 2; ++axis)
                if (possible[axis].hi < support[axis].lo || support[axis].hi < possible[axis].lo)
                    return {.empty = true};
            continue;
        }
        // The strip covers every candidate root in the cell. Strict
        // inclusion establishes one image in the strip.
        const auto contract = [&] {
            for (unsigned i = 0; i < 4; ++i) {
                const auto next = advance(image);
                for (unsigned axis = 0; axis < 2; ++axis)
                    image[axis] = Range(std::max(image[axis].lo, next[axis].lo),
                                        std::min(image[axis].hi, next[axis].hi));
                if (!std::ranges::all_of(image, &Range::Finite)) return false;
            }
            return true;
        };
        const auto to_film = [&](const FilmVector& box) -> FilmVector {
            return {Range(ox) + Range(du) * box[0],
                    Range(oy) + Range(tangent_y) * box[0] + Range(dv) * box[1]};
        };
        if (!contract()) return {};
        auto root = to_film(image);
        constexpr double refinement_width = 0x1p-19;
        if (std::ranges::any_of(root,
                                [](Range axis) { return axis.hi - axis.lo > refinement_width; })) {
            // This only tightens an existing enclosure. The original
            // inclusion and film derivative still establish ownership.
            const auto& refined = precise_anchor();
            if (refined && refined->latitude_conditioned_longitude) {
                centre = image_centre(*refined);
                if (!contract()) return {};
                root = to_film(image);
            }
        }
        if (!std::ranges::all_of(root, &Range::Finite)) return {};
        // The strip covers every possible image in the cell. If its
        // unique image is strictly outside, this source cannot reach the cell.
        for (unsigned axis = 0; axis < 2; ++axis)
            if (root[axis].hi < outer[axis].lo || outer[axis].hi < root[axis].lo)
                return {.empty = true};
        if (outer[0].lo < root[0].lo && root[0].hi < outer[0].hi && outer[1].lo < root[1].lo &&
            root[1].hi < outer[1].hi)
            return {.root = root};
    }
    return fallback();
}

FilmVector MapFilmSupport(const FilmVector& bounds, const FilmVector& normalized) {
    const auto x = PupilAffine::Coordinate(bounds[0], true);
    const auto y = PupilAffine::Coordinate(bounds[1], false);
    return {x.centre + x.first * normalized[0], y.centre + y.second * normalized[1]};
}

FilmImageProof ProveRegularImage(core::LensType lens, const core::CameraConfig& camera,
                                 const core::KerrSchildParams& metric,
                                 const backend::DetectorLaunchFrame& launch,
                                 const DetectorCoordinate& origin, const FilmVector& outer,
                                 FilmVector support, const AffineFilmMap& outer_sky, Range latitude,
                                 Range azimuth, const std::function<bool()>& cancelled,
                                 bool use_source_phase = false) {
    const auto extent = [](Range range) { return range.hi - range.lo; };
    const double width = std::max(extent(outer[0]), extent(outer[1]));
    // Try one tight source exclusion on a regular subdivision cell.
    // More expensive ownership work needs a sufficiently narrow support.
    if (!(width <= .125)) return {};

    const Range period = Range(2.0) * kPiBounds;
    const auto wraps = (outer_sky.coordinates[1].Bounds() - azimuth) / period;
    if (!wraps.Finite() || Magnitude(wraps) > 1000000.0 ||
        std::ceil(wraps.lo) != std::floor(wraps.hi))
        return {};
    const FilmVector target{latitude, azimuth + Range(std::ceil(wraps.lo)) * period};

    const auto patch = [&](const FilmVector& box, const FilmVector* source = nullptr,
                           FilmMapMode mode = FilmMapMode::Tight) {
        if (cancelled && cancelled()) return std::optional<AffineFilmMap>{};
        const auto x = PupilAffine::Coordinate(box[0], true);
        const auto y = PupilAffine::Coordinate(box[1], false);
        const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, x, y);
        return state ? EncloseAffineFilmMap(metric.M, metric.a, *state, cancelled, mode, source)
                     : std::nullopt;
    };
    const auto restrict_film = [&](const FilmVector& normalized) {
        const auto candidate = MapFilmSupport(support, normalized);
        if (!std::ranges::all_of(candidate, &Range::Finite)) return false;
        for (unsigned axis = 0; axis < 2; ++axis)
            support[axis] = Range(std::max(support[axis].lo, candidate[axis].lo),
                                  std::min(support[axis].hi, candidate[axis].hi));
        return true;
    };

    // Keep every possible root when restricting the film region. Padding a
    // subsequent test box leaves room for strict Krawczyk inclusion.
    constexpr unsigned refinements = 3;
    for (unsigned i = 0; i < refinements; ++i) {
        const auto sky = patch(support);
        if (!sky || sky->quarter != outer_sky.quarter) return {};
        const std::array projection{SourceProjection::PerpendicularTo(*sky, 0),
                                    SourceProjection::PerpendicularTo(*sky, 1)};
        const auto root =
            SourceFilmSupport(projection, sky->coordinates[1].Bounds(), latitude, azimuth);
        if (!root) return {.empty = true};
        if (!restrict_film(*root)) return {};
        if (!std::ranges::all_of(support, &Range::Finite)) return {.empty = true};
        if (use_source_phase) {
            auto residual = patch(support, &target, FilmMapMode::TightSourceSupport);
            if (!residual) residual = patch(support, &target);
            if (residual && residual->quarter == outer_sky.quarter) {
                if (residual->latitude_conditioned_longitude)
                    residual->coordinates[1] = *residual->latitude_conditioned_longitude;
                auto local = FilmVector{Range(-1.0, 1.0), Range(-1.0, 1.0)};
                const std::array rows{SourceProjection::PerpendicularTo(*residual, 0),
                                      SourceProjection::PerpendicularTo(*residual, 1)};
                const bool separated =
                    std::ranges::any_of(residual->coordinates, [](const auto& x) {
                        const auto bound = x.Bounds();
                        return bound.lo > 0.0 || bound.hi < 0.0;
                    });
                if (separated || !rows[0].Constrain({}, {}, 1, local) ||
                    !rows[1].Constrain({}, {}, 0, local) || !rows[0].Constrain({}, {}, 1, local))
                    return {.empty = true};
                if (!restrict_film(local)) return {};
                if (!std::ranges::all_of(support, &Range::Finite)) return {.empty = true};
            }
        }
        if (i == 0 && extent(support[0]) >= .75 * extent(outer[0]) &&
            extent(support[1]) >= .75 * extent(outer[1]))
            return {};
    }

    FilmVector box;
    std::array<double, 2> centre;
    for (unsigned axis = 0; axis < 2; ++axis) {
        centre[axis] = std::midpoint(support[axis].lo, support[axis].hi);
        const double pad = std::max(.25 * extent(support[axis]), 0x1p-24);
        box[axis] = Range(std::max(outer[axis].lo, support[axis].lo - pad),
                          std::min(outer[axis].hi, support[axis].hi + pad));
        if (!box[axis].Finite() || box[axis].lo >= box[axis].hi) return {};
    }
    const auto* source = use_source_phase ? &target : nullptr;
    const auto anchor = patch({Range(centre[0]), Range(centre[1])}, source);
    if (!anchor || anchor->quarter != outer_sky.quarter) return {};
    FilmVector value{anchor->coordinates[0].Bounds(), anchor->coordinates[1].Bounds()};
    if (!use_source_phase)
        for (unsigned axis = 0; axis < 2; ++axis) value[axis] = value[axis] - target[axis];

    const auto bound_chart = [&](const FilmVector& domain) -> std::optional<ChartProof> {
        const auto enclosed = patch(domain, source);
        if (!enclosed || enclosed->quarter != outer_sky.quarter) return {};
        const FilmJet x(domain[0], {Range(1.0), Range{}}), y(domain[1], {Range{}, Range(1.0)});
        const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, x, y);
        if (!state) return {};
        const auto matrix = EncloseForwardDerivative(metric.M, metric.a, *state, *enclosed);
        if (!matrix) return {};
        if (auto chart = ProveForwardImageChart(*matrix)) return chart;
        // Refine a narrow source's derivative enclosure without adding film samples.
        if (std::max(extent(support[0]), extent(support[1])) > 0x1p-19) return {};
        const auto refined = EncloseForwardDerivative(metric.M, metric.a, *state, *enclosed, 512);
        return refined ? ProveForwardImageChart(*refined) : std::nullopt;
    };

    const auto enlarged_box = [&](const FilmVector& correction,
                                  const FilmMatrix& departure) -> std::optional<FilmVector> {
        const Range a = Range(1.0) - Range(Magnitude(departure[0][0]));
        const Range b(Magnitude(departure[0][1]));
        const Range c(Magnitude(departure[1][0]));
        const Range d = Range(1.0) - Range(Magnitude(departure[1][1]));
        const Range determinant = a * d - b * c;
        if (!(determinant.lo > 0.0)) return {};
        const Range x(Magnitude(correction[0])), y(Magnitude(correction[1]));
        // Solve r >= |C F(centre)| + |I - C J| r for a proposed box.
        // The derivative will be enclosed again over the resulting box.
        const FilmVector radius{Range(1.125) * (d * x + b * y) / determinant,
                                Range(1.125) * (a * y + c * x) / determinant};
        if (!std::ranges::all_of(radius, &Range::Finite)) return {};
        FilmVector result;
        bool expanded = false;
        for (unsigned axis = 0; axis < 2; ++axis) {
            const auto symmetric = Range(centre[axis]) + Range(-radius[axis].hi, radius[axis].hi);
            result[axis] = Range(std::max(outer[axis].lo, std::min(box[axis].lo, symmetric.lo)),
                                 std::min(outer[axis].hi, std::max(box[axis].hi, symmetric.hi)));
            expanded |= result[axis].lo < box[axis].lo || box[axis].hi < result[axis].hi;
        }
        return expanded ? std::optional(result) : std::nullopt;
    };

    constexpr unsigned maximum_expansions = 2;
    for (unsigned i = 0; i <= maximum_expansions; ++i) {
        const auto contraction = bound_chart(box);
        if (!contraction) return {};
        const auto& [inverse, departure, _] = *contraction;
        if (!(Abs(inverse[0][0] * inverse[1][1] - inverse[0][1] * inverse[1][0]).lo > 0.0))
            return {};
        FilmVector correction, fixed;
        for (unsigned axis = 0; axis < 2; ++axis) {
            correction[axis] = inverse[axis][0] * value[0] + inverse[axis][1] * value[1];
            fixed[axis] = Range(centre[axis]) - correction[axis];
        }
        const auto advance = [&](const FilmVector& domain) {
            FilmVector next;
            for (unsigned axis = 0; axis < 2; ++axis)
                next[axis] = fixed[axis] + departure[axis][0] * (domain[0] - Range(centre[0])) +
                             departure[axis][1] * (domain[1] - Range(centre[1]));
            return next;
        };

        auto image = advance(box);
        if (!std::ranges::all_of(image, &Range::Finite)) return {};
        const bool included = box[0].lo < image[0].lo && image[0].hi < box[0].hi &&
                              box[1].lo < image[1].lo && image[1].hi < box[1].hi;
        if (!included) {
            if (!use_source_phase || i == maximum_expansions) return {};
            const auto proposal = enlarged_box(correction, departure);
            if (!proposal) return {};
            box = *proposal;
            continue;
        }

        // Strict inclusion establishes existence and uniqueness. Intersect
        // successive images to cut the uncertainty of the physical root.
        for (unsigned refinement = 0; refinement < 8; ++refinement) {
            const auto next = advance(image);
            for (unsigned axis = 0; axis < 2; ++axis)
                image[axis] = Range(std::max(image[axis].lo, next[axis].lo),
                                    std::min(image[axis].hi, next[axis].hi));
            if (!std::ranges::all_of(image, &Range::Finite)) return {};
        }
        return {.root = image};
    }
    return {};
}

constexpr auto kTightMapVisitThreshold = PointDetectorPolicy{}.maximum_candidate_visits / 4;

std::optional<PointDetectorCandidates> QueryKerrSkyCandidatesOnce(
    const KerrDetectorCatalogue& catalogue, core::LensType lens, const core::CameraConfig& camera,
    const backend::DetectorLaunchFrame& launch, const DetectorCoordinate& origin,
    const PointDetectorCell& cell, const std::function<bool()>& cancelled, std::size_t& remaining,
    PointDetectorQueryMode mode, std::span<const std::uint32_t> containing_sources) {
    const auto& [mass, spin, charge, cosmological_constant] = launch.metric;
    if (!(mass > spin && spin > 0.0) || charge != 0.0 || cosmological_constant != 0.0 ||
        !RoundingEnvironment() || !core::camera_detail::SupportsFixedPupilFilm(lens, camera) ||
        remaining == 0 || (cancelled && cancelled()))
        return {};
    const core::KerrSchildParams metric{mass, spin, charge, cosmological_constant};
    const auto x = PupilAffine::Coordinate(Range(cell.lower[0], cell.upper[0]), true);
    const auto y = PupilAffine::Coordinate(Range(cell.lower[1], cell.upper[1]), false);
    const auto state = EvaluateFilmLaunch(lens, camera, metric, launch, origin, {}, x, y);
    if (!state) return {};
    const bool terminal = mode == PointDetectorQueryMode::Terminal;
    const FilmVector bounds{Range(cell.lower[0], cell.upper[0]),
                            Range(cell.lower[1], cell.upper[1])};
    constexpr double maximum_conditioned_width = 0x1p-12;
    const bool fits_conditioned = cell.upper[0] - cell.lower[0] <= maximum_conditioned_width &&
                                  cell.upper[1] - cell.lower[1] <= maximum_conditioned_width;
    const bool tight_map = terminal || remaining < kTightMapVisitThreshold;
    const auto prove_conditioned = [&]() -> std::optional<PointDetectorCandidates> {
        // Reserve this more expensive enclosure for small unresolved
        // terminal cells. The regular queries and image ownership proof
        // remain the primary path.
        if (!terminal || remaining == 0 || !fits_conditioned || (cancelled && cancelled()))
            return {};
        const auto* angular = catalogue.Get(cancelled);
        const auto screen =
            angular ? ConditionedPolarScreen::Make(mass, spin, *state, cancelled) : std::nullopt;
        if (!screen) return {};
        using Image = std::pair<std::uint32_t, FilmVector>;
        std::array<Image, kPointDetectorRegularImageCapacity> images{};
        std::size_t count = 0;
        const auto resolved = [&](unsigned quarter, const AngularCatalogue::Entry& entry) {
            const AngularCatalogue::Direction direction{
                quarter % 4 < 2 ? entry.latitude : Range{} - entry.latitude, entry.azimuth};
            std::array film{x, y};
            if (ExcludesConditionedSource(lens, camera, metric, launch, origin, film, *state,
                                          quarter, direction, cancelled))
                return true;
            const auto known = std::span(images).first(count);
            if (count == images.size() || std::ranges::any_of(known, [&](const Image& image) {
                    return image.first == entry.source_index;
                }))
                return false;
            const auto proof = ProveConditionedImage(lens, camera, metric, launch, origin, *state,
                                                     bounds, film, quarter, direction, cancelled);
            if (proof.empty) return true;
            const auto& root = proof.root;
            if (!root) return false;
            if (std::ranges::any_of(known, [&](const Image& image) {
                    const auto disjoint = [&](unsigned axis) {
                        const auto& a = (*root)[axis];
                        const auto& b = image.second[axis];
                        return a.hi < b.lo || b.hi < a.lo;
                    };
                    return !disjoint(0) && !disjoint(1);
                }))
                return false;
            images[count++] = {entry.source_index, *root};
            return true;
        };
        if (!ScreenConditionedPolarFlight(*screen, *angular, remaining, cancelled, resolved) ||
            (cancelled && cancelled()))
            return {};
        PointDetectorCandidates result;
        if (count == 0) return result;
        auto& roots = result.regular_roots.emplace();
        const auto ordered = std::span(images).first(count);
        std::ranges::sort(ordered, {}, &Image::first);
        std::optional<FilmVector> support;
        for (const auto& [source, root] : ordered) {
            result.indices[result.count] = source;
            roots[result.count++] = FilmCell(root);
            IncludeFilm(support, root);
        }
        result.source_hull = FilmCell(*support);
        return result;
    };
    // Use tighter discovery enclosures once the visit ledger is low.
    // They can avoid broader nearest-source searches late in a tile.
    const auto sky =
        EncloseAffineFilmMap(mass, spin, *state, cancelled,
                             tight_map ? FilmMapMode::CoverAdjacentQuarter : FilmMapMode::Fast);
    if (!sky) {
        if (!terminal || (cancelled && cancelled())) return {};
        const auto evaluate = [&](const FilmVector& region) {
            return EvaluateFilmChart(lens, camera, metric, launch, origin, {}, region);
        };
        const auto chart = evaluate(bounds);
        if (chart && chart->positive_radial_endpoints) {
            // The inward ray cannot turn if the sole radial minimum is positive.
            const Range minimum = CoverEscapingChart(bounds, *chart, evaluate)[1];
            if (minimum.Finite() && minimum.lo > 0.0 && !(cancelled && cancelled()))
                return PointDetectorCandidates{};
        }
        // A closed film box can cross a polar turn. The regular chart
        // needs one quarter, so prove emptiness over the full flight.
        const auto* angular = catalogue.Get(cancelled);
        if (chart && angular &&
            CertifyEmptyFiniteTurn(mass, spin, *chart, *angular, remaining, cancelled))
            return PointDetectorCandidates{};
        return prove_conditioned();
    }
    const auto* angular = catalogue.Get(cancelled);
    if (!angular) return {};
    const Range signed_latitude = sky->coordinates[0].Bounds();
    const Range latitude = Abs(signed_latitude), azimuth = sky->coordinates[1].Bounds();
    const bool north = sky->quarter % 4 < 2;
    const std::array projection{SourceProjection::PerpendicularTo(*sky, 0),
                                SourceProjection::PerpendicularTo(*sky, 1)};
    std::optional<FilmVector> support;
    const auto disjoint = [](Range a, Range b) { return a.hi < b.lo || b.hi < a.lo; };
    PointDetectorCandidates candidates;
    struct SourceSupport {
        std::uint32_t index;
        AngularCatalogue::Direction direction;
        FilmVector film;
    };
    std::array<SourceSupport, kPointDetectorProbeBatchSize> proofs{};
    const auto debit = [&] {
        if (remaining == 0 || (cancelled && cancelled())) return false;
        --remaining;
        return true;
    };
    bool list_overflow = false;
    const auto offer = [&](std::uint32_t index, const AngularCatalogue::Direction& direction) {
        if (disjoint(latitude, Abs(direction.signed_latitude))) return true;
        const auto source =
            SourceFilmSupport(projection, azimuth, direction.signed_latitude, direction.azimuth);
        if (!source) return true;
        if (candidates.count == candidates.indices.size()) {
            list_overflow = true;
            return false;
        }
        IncludeFilm(support, *source);
        proofs[candidates.count] = {index, direction, *source};
        candidates.indices[candidates.count++] = index;
        return true;
    };
    const auto hemisphere_reachable = [&](bool hemisphere) {
        if (!sky->crosses_quarter) return north == hemisphere;
        return hemisphere ? signed_latitude.hi >= 0.0 : signed_latitude.lo <= 0.0;
    };
    const auto row_window = [&](const AngularCatalogue::Row& row,
                                bool hemisphere) -> std::optional<Range> {
        if (row.entries.empty() || disjoint(latitude, row.latitude)) return {};
        Range window = azimuth;
        const Range band(std::max(latitude.lo, row.latitude.lo),
                         std::min(latitude.hi, row.latitude.hi));
        const Range signed_band = hemisphere ? band : Range{} - band;
        for (const auto& direction : projection) {
            const Range reachable = direction.LongitudeReach(signed_band);
            if (!reachable.Finite()) continue;
            if (disjoint(window, reachable)) return {};
            window = Range(std::max(window.lo, reachable.lo), std::min(window.hi, reachable.hi));
        }
        return window;
    };
    const auto search = [&](bool hemisphere) {
        if (!hemisphere_reachable(hemisphere)) return true;
        for (const auto& row : angular->Rows(hemisphere)) {
            const auto window = row_window(row, hemisphere);
            if (!window) continue;
            if (!row.Query(*window, [&](const AngularCatalogue::Entry& entry) {
                    return debit() && offer(entry.source_index,
                                            {hemisphere ? entry.latitude : Range{} - entry.latitude,
                                             entry.azimuth});
                }))
                return false;
        }
        return true;
    };
    // Count the indexed windows by their endpoints before choosing a search.
    // A complete parent set can be larger than a child's indexed window.
    const auto count_window = [&](std::size_t limit) -> std::optional<std::size_t> {
        std::size_t count = 0;
        for (const bool hemisphere : {north, !north}) {
            if (!hemisphere_reachable(hemisphere)) continue;
            for (const auto& row : angular->Rows(hemisphere)) {
                const auto window = row_window(row, hemisphere);
                if (!window) continue;
                const auto size = row.Count(*window);
                if (!size || *size > limit - count) return {};
                count += *size;
            }
        }
        return count;
    };
    const bool may_subdivide = mode == PointDetectorQueryMode::RefiningDiscovery;
    const auto indexed_count =
        containing_sources.empty() && !may_subdivide
            ? std::nullopt
            : count_window(containing_sources.empty() ? candidates.indices.size()
                                                      : containing_sources.size());
    // The index can cover a wider band than the exact cell. Subdivide
    // when its entries do not fit the bounded discovery list, without
    // drawing a conclusion about the radiance of the parent.
    if (may_subdivide && containing_sources.empty() && !indexed_count)
        return PointDetectorCandidates{.subdivide = true};
    if (indexed_count && *indexed_count == 0) return candidates;
    if (containing_sources.empty() || indexed_count) {
        if (!search(north) || (sky->crosses_quarter && !search(!north))) {
            // The terminal query would use the same window and cannot
            // apply a conditioned proof to this wide a rectangle.
            if (mode == PointDetectorQueryMode::TerminalDiscovery && tight_map &&
                !fits_conditioned && list_overflow)
                return PointDetectorCandidates{.subdivide = true};
            return prove_conditioned();
        }
    } else {
        for (const auto index : containing_sources) {
            if (!debit()) return {};
            const auto direction = catalogue.EncloseSourceDirection(index);
            if (!direction) return {};
            if (hemisphere_reachable(direction->signed_latitude.lo > 0.0) &&
                !offer(index, *direction))
                return {};
        }
    }
    std::ranges::sort(std::span(candidates.indices).first(candidates.count));
    if (support) {
        const auto clip = [&](const FilmVector& normalized) {
            auto film = MapFilmSupport(bounds, normalized);
            for (unsigned axis = 0; axis < 2; ++axis)
                film[axis] = Range(std::max(film[axis].lo, bounds[axis].lo),
                                   std::min(film[axis].hi, bounds[axis].hi));
            return film;
        };
        const auto film = clip(*support);
        if (std::ranges::all_of(film, &Range::Finite)) {
            candidates.source_hull = FilmCell(film);
            // A continuous sky bound excludes sources across the boundary.
            // The derivative and ownership proof below uses one quarter.
            if (sky->crosses_quarter) {
                if (auto proved = prove_conditioned()) return proved;
                return candidates;
            }
            if (!terminal && candidates.count > kPointDetectorRegularImageCapacity)
                return candidates;
            auto sources = std::span(proofs).first(candidates.count);
            std::ranges::sort(sources, {}, &SourceSupport::index);
            PointDetectorCandidates certified;
            auto& roots = certified.regular_roots.emplace();
            std::optional<FilmVector> enclosed_support;
            auto retained = candidates.indices;
            std::size_t retained_count = 0;
            // The single-quarter search already charged these catalogue entries. Allow the
            // source residual to narrow a terminal cell before applying the image proof's
            // width limit. Bound the additional work on dense windows and wide cells.
            const bool refine_conditioned =
                terminal && sources.size() <= roots.size() &&
                bounds[0].hi - bounds[0].lo <= 4.0 * maximum_conditioned_width &&
                bounds[1].hi - bounds[1].lo <= 4.0 * maximum_conditioned_width;
            for (std::size_t i = 0; i < sources.size(); ++i) {
                const auto& source = sources[i];
                if (terminal && cancelled && cancelled()) return {};
                auto image = ProveRegularImage(
                    lens, camera, metric, launch, origin, bounds, clip(source.film), *sky,
                    source.direction.signed_latitude, source.direction.azimuth, cancelled);
                if (!image.empty && !image.root && terminal)
                    image =
                        ProveRegularImage(lens, camera, metric, launch, origin, bounds,
                                          clip(source.film), *sky, source.direction.signed_latitude,
                                          source.direction.azimuth, cancelled, true);
                if (!image.empty && !image.root && refine_conditioned) {
                    std::array source_film{x, y};
                    if (ExcludesConditionedSource(lens, camera, metric, launch, origin, source_film,
                                                  *state, sky->quarter, source.direction,
                                                  cancelled))
                        continue;
                    image = ProveConditionedImage(lens, camera, metric, launch, origin, *state,
                                                  bounds, source_film, sky->quarter,
                                                  source.direction, cancelled);
                }
                if (image.empty) continue;
                retained[retained_count++] = source.index;
                if (!image.root) {
                    if (terminal) continue;
                    // Proven exclusions remain valid when a later source
                    // needs the ordinary sampling path.
                    for (const auto& unresolved : sources.subspan(i + 1))
                        retained[retained_count++] = unresolved.index;
                    candidates.indices = retained;
                    candidates.count = retained_count;
                    return candidates;
                }
                // Screen every terminal candidate even when the complete
                // image list will not fit or its ownership is inconclusive.
                const bool overlap = std::ranges::any_of(
                    std::span(roots).first(certified.count), [&](const auto& prior) {
                        return !disjoint((*image.root)[0], Range(prior.lower[0], prior.upper[0])) &&
                               !disjoint((*image.root)[1], Range(prior.lower[1], prior.upper[1]));
                    });
                if (certified.count == roots.size() || overlap) {
                    if (terminal) continue;
                    return candidates;
                }
                IncludeFilm(enclosed_support, *image.root);
                roots[certified.count] = FilmCell(*image.root);
                certified.indices[certified.count++] = source.index;
            }
            if (terminal && cancelled && cancelled()) return {};
            if (retained_count != certified.count) {
                if (certified.count == 0)
                    if (auto proved = prove_conditioned()) return proved;
                candidates.indices = retained;
                candidates.count = retained_count;
                return candidates;
            }
            if (!enclosed_support) return PointDetectorCandidates{};
            certified.source_hull = candidates.count == 1
                                        ? candidates.source_hull
                                        : std::optional{FilmCell(*enclosed_support)};
            return certified;
        }
    }
    return candidates;
}

}  // namespace

std::optional<PointDetectorCandidates> QueryKerrSkyCandidates(
    const KerrDetectorCatalogue& catalogue, core::LensType lens, const core::CameraConfig& camera,
    const backend::DetectorLaunchFrame& launch, const DetectorCoordinate& origin,
    const PointDetectorCell& cell, const std::function<bool()>& cancelled, std::size_t& remaining,
    PointDetectorQueryMode mode, std::span<const std::uint32_t> containing_sources) {
    const auto query = [&](PointDetectorQueryMode attempt) {
        return QueryKerrSkyCandidatesOnce(catalogue, lens, camera, launch, origin, cell, cancelled,
                                          remaining, attempt, containing_sources);
    };
    if (mode != PointDetectorQueryMode::TightDiscovery) return query(mode);
    auto tight = query(PointDetectorQueryMode::Terminal);
    // With a low ledger, discovery would revisit the same angular window
    // with fewer proof options. Only the distinct fast map merits a retry.
    if (tight || remaining < kTightMapVisitThreshold) return tight;
    return query(PointDetectorQueryMode::Discovery);
}

namespace {

std::optional<std::array<double, 3>> BoundKerrDetectorCellsInPotential(
    const KerrDetectorCatalogue& catalogue, double brightness, core::LensType lens,
    const core::CameraConfig& camera, const backend::DetectorLaunchFrame& launch,
    const DetectorCoordinate& film_origin, const PointDetectorFootprint& footprint,
    std::span<const PointDetectorCell> cells, const std::function<bool()>& cancelled,
    std::size_t& remaining, std::optional<Range> potential_slab,
    std::optional<double> common_weight = std::nullopt, bool* late_polar_contact = nullptr) {
    using core::KerrSchildParams;
    const auto& [mass, spin, charge, lambda] = launch.metric;
    if (!(mass > spin && spin > 0.0) || charge != 0.0 || lambda != 0.0 || !RoundingEnvironment() ||
        !core::camera_detail::SupportsFixedPupilFilm(lens, camera))
        return {};
    const KerrSchildParams metric{mass, spin, charge, lambda};
    const auto evaluate = [&](const FilmVector& region) {
        return EvaluateFilmChart(lens, camera, metric, launch, film_origin, footprint, region);
    };
    const auto hull = [](Range a, Range b) {
        return Range(std::min(a.lo, b.lo), std::max(a.hi, b.hi));
    };
    std::optional<FilmVector> film_hull;
    Range radius;
    double minimum_potential = 0.0;
    double maximum_potential = -kInfinity;
    double minimum_determinant = kInfinity;
    double maximum_gaussian = 0.0;
    for (const auto& cell : cells) {
        if (cancelled && cancelled()) return {};
        FilmVector box{Range(cell.lower[0], cell.upper[0]), Range(cell.lower[1], cell.upper[1])};
        if (!box[0].Finite() || !box[1].Finite()) return {};
        // A shared proof encloses the full film cell. Its supplied weight
        // already accounts for the original Gaussian and its change of basis.
        if (!common_weight) {
            // Retain only the axis-aligned hull of the original Gaussian disk
            // in this cell. The omitted portion cannot reach a catalogue source.
            const std::array nearest{std::clamp(0.0, box[0].lo, box[0].hi),
                                     std::clamp(0.0, box[1].lo, box[1].hi)};
            for (unsigned axis = 0; axis < 2; ++axis) {
                const Range extent2 = Range(16.0) - Square(Range(nearest[1 - axis]));
                if (extent2.hi < 0.0) {
                    box[axis] = InvalidRange();
                    break;
                }
                const double extent = sqrt(Range(extent2.hi)).hi;
                box[axis] = Range(std::max(box[axis].lo, -extent), std::min(box[axis].hi, extent));
            }
            if (!box[0].Finite() || !box[1].Finite()) continue;
        }
        const auto chart = evaluate(box);
        if (!chart) return {};
        auto target = CoverEscapingChart(box, *chart, evaluate);
        if (!target[0].Finite() || !target[1].Finite()) return {};
        if (potential_slab) {
            target = CoverPotentialSlab(box, *chart, evaluate, target, *potential_slab);
            if (target[0].lo > target[0].hi || target[1].lo > target[1].hi) continue;
        }
        // A positive sole radial minimum and positive endpoints exclude
        // any turning point on this inward trajectory.
        if (target[1].lo > 0.0 && chart->positive_radial_endpoints) continue;
        const auto& [radial, potential] = chart->jacobian;
        const Range determinant = Abs(radial[0] * potential[1] - radial[1] * potential[0]);
        const Range gaussian = common_weight ? Range(*common_weight) : BoundGaussian(box);
        if (!(determinant.lo > 0.0 && target[1].lo < 0.0 && gaussian.Finite())) return {};
        radius = film_hull ? hull(radius, target[0]) : target[0];
        minimum_potential = std::min(minimum_potential, target[1].lo);
        maximum_potential = std::max(maximum_potential, target[1].hi);
        minimum_determinant = std::min(minimum_determinant, determinant.lo);
        maximum_gaussian = std::max(maximum_gaussian, gaussian.hi);
        film_hull = film_hull
                        ? FilmVector{hull((*film_hull)[0], box[0]), hull((*film_hull)[1], box[1])}
                        : box;
    }
    if (!film_hull) return std::array<double, 3>{};
    // Prove injectivity across the group so a sky root in the common
    // invariant rectangle can contribute at most once across these leaves.
    // The detailed per-cell charts supply the tighter radius, depth and gain.
    const auto whole = evaluate(*film_hull);
    if (!whole) return {};
    const Range scale(0.0, sqrt(Range(-minimum_potential)).hi);
    if (scale.hi >= 0.25 && maximum_potential < 0.0) {
        const auto* angular = catalogue.Get(cancelled);
        if (angular && CertifyEmptyFiniteTurn(mass, spin, *whole, *angular, remaining, cancelled))
            return std::array<double, 3>{};
        return {};
    }
    if (!(whole->initial_mu.lo > 0.0 && Abs(whole->mu_rate).lo > 0.0) ||
        !ProveInjectiveChart(whole->jacobian))
        return {};
    const Range determinant(minimum_determinant);

    const auto shape = MakeFinitePolarShape(mass, spin, radius, scale);
    if (!shape) return {};
    const Range amplitude = sqrt(shape->amplitude2);
    if (!amplitude.Finite() || (cancelled && cancelled())) return {};
    const auto* angular = catalogue.Get(cancelled);
    if (!angular) return {};
    const auto unbounded_polar_contact = [&] {
        if (!angular->HasPolarContact(amplitude)) return false;
        // A contact still needs a finite flight bound. Charge the indexed
        // refusal before spending radial quadrature or walking catalogue rows.
        if (remaining != 0) --remaining;
        return true;
    };
    if (maximum_potential >= 0.0 && unbounded_polar_contact()) {
        if (potential_slab) {
            if (late_polar_contact) *late_polar_contact = true;
            return {};
        }
        if (remaining == 0) return {};
        // Near capture a correlated film enclosure may separate the
        // contact. The rest has a strictly finite flight time.
        double cut = minimum_potential * .25;
        if (!(minimum_potential < cut && cut < 0.0)) return {};
        const auto bound = [&](Range slab, bool* polar_contact = nullptr) {
            return BoundKerrDetectorCellsInPotential(catalogue, brightness, lens, camera, launch,
                                                     film_origin, footprint, cells, cancelled,
                                                     remaining, slab, common_weight, polar_contact);
        };
        bool polar_contact = false;
        auto late = bound(Range(cut, 0.0), &polar_contact);
        // Retry only when the rejected slab still enclosed a polar contact.
        // Both lookups use the original ledger. The second cut still covers
        // the entire escaping domain in the two closed slabs.
        if (!late && polar_contact && remaining != 0) {
            const double tighter_cut = cut * .25;
            if (cut < tighter_cut && tighter_cut < 0.0) {
                cut = tighter_cut;
                late = bound(Range(cut, 0.0));
            }
        }
        if (!late) return {};
        const auto finite = bound(Range(minimum_potential, cut));
        if (!finite) return {};
        std::array<double, 3> sum;
        for (unsigned channel = 0; channel < sum.size(); ++channel) {
            const Range total = Range((*late)[channel]) + Range((*finite)[channel]);
            if (!total.Finite()) return {};
            sum[channel] = total.hi;
        }
        return sum;
    }
    const auto phase =
        EncloseRegularizedRadialPhase(mass, spin, radius, scale, whole->inverse_start, 128);
    if (!phase) return {};

    constexpr unsigned first_tail_winding = 8;
    Range finite_scale;
    std::optional<unsigned> finite_cutoff;
    if (maximum_potential < 0.0) {
        finite_scale = Range(sqrt(Range(-maximum_potential)).lo, scale.hi);
        finite_cutoff = FiniteWindingCutoff(finite_scale, *phase, *shape);
        if (!finite_cutoff && unbounded_polar_contact()) return {};
    }
    std::optional<FiniteTurnScreen> turn_screen;
    const Range camera_frequency = Range(1.0) / (Range(0.0) - whole->energy);
    Range turn_response;
    AzimuthDerivativeCache derivative_cache(
        mass, spin, *whole, finite_cutoff ? std::optional(finite_scale) : std::nullopt);
    const auto cover_turn = [&](const AngularCatalogue::Entry& source, bool north) {
        if (!finite_cutoff) return false;
        if (!turn_screen)
            turn_screen = PrepareFiniteTurnScreen(mass, spin, radius, finite_scale, *whole, *shape,
                                                  amplitude);
        if (!turn_screen) return false;
        const auto density = BoundFinitePolarTurn(mass, spin, radius, *whole, *turn_screen, *shape,
                                                  amplitude, source, north, *finite_cutoff,
                                                  remaining, cancelled, derivative_cache);
        if (!density) return false;
        if (density->hi > 0.0)
            turn_response = turn_response +
                            (*density * source.weighted_temperature) *
                                PlanckFraction(camera_frequency * Range(source.temperature_kelvin));
        return turn_response.Finite();
    };
    const auto reachable =
        CollectReachableSources(*angular, amplitude, remaining, cancelled, cover_turn);
    if (!reachable) return {};
    double clearance = kInfinity;
    for (const auto& band : reachable->bands) clearance = std::min(clearance, band.clearance);
    if (clearance == kInfinity && turn_response.hi == 0.0) return std::array<double, 3>{};
    const auto colour = ColourEnvelope(camera_frequency, Range(maximum_gaussian), brightness);
    if (!colour) return {};
    Range upper_bound = turn_response * *colour / determinant;
    if (!upper_bound.Finite() || (cancelled && cancelled())) return {};
    if (clearance == kInfinity) return std::array{upper_bound.hi, upper_bound.hi, upper_bound.hi};
    const auto latitude = EncloseLatitudeRootMonotonicity(mass, spin, radius, scale,
                                                          whole->initial_mu, clearance, *phase);
    if (!latitude) return {};
    const Range full_colour =
        *colour * PlanckFraction(camera_frequency * Range(angular->MaximumTemperature()));

    constexpr std::size_t additional_winding_limit =
        kMaximumWindingTailCutoff - kOrdinaryWindingScreenLimit;
    const unsigned winding_limit =
        kOrdinaryWindingScreenLimit + unsigned(std::min(remaining, additional_winding_limit));
    constexpr double absolute_error = PointDetectorPolicy{}.absolute_rgb_error;
    constexpr double grouped_error = absolute_error * .01;
    std::array<unsigned, 3> cutoffs{};
    for (std::size_t i = 0; i < reachable->bands.size(); ++i) {
        const auto& band = reachable->bands[i];
        if (band.clearance == kInfinity) continue;
        if (finite_cutoff) {
            cutoffs[i] = *finite_cutoff;
            continue;
        }
        const auto tail =
            EncloseWindingTail(mass, spin, radius, scale, whole->initial_mu, band.clearance,
                               determinant, *phase, *latitude, first_tail_winding, winding_limit);
        if (!tail) return {};
        const double factor =
            (full_colour * band.weighted_temperature * Range(tail->tail_prefactor)).hi;
        const auto suffix = [factor](int exponent) {
            return std::nextafter(std::scalbn(factor, exponent), kInfinity);
        };
        double bound = suffix(tail->tail_exponent);
        if (!std::isfinite(bound)) return {};
        unsigned cutoff = tail->first_winding;
        if (bound > absolute_error) {
            // The admissible slope remains valid for later windings, and
            // the prefactor's (1/first + wraps) only decreases. Use the
            // same prefactor and screen the added finite prefix below.
            while (bound > grouped_error && cutoff < winding_limit)
                bound = suffix(WindingTailExponent(++cutoff));
        }
        upper_bound = upper_bound + Range(0.0, bound);
        cutoffs[i] = cutoff;
    }

    const auto polar = MakePolarIntegralTable(*shape);
    if (!polar) return {};
    const auto phases = PrepareNearCriticalPhases(mass, spin, radius, scale, *whole);
    const auto screen =
        ScreenFiniteWindings(mass, spin, radius, scale, *whole, *polar, *phase, reachable->rows,
                             cutoffs, remaining, cancelled, phases ? &*phases : nullptr,
                             finite_cutoff ? std::optional(finite_scale) : std::nullopt,
                             full_colour / determinant, grouped_error);
    if (!screen) return {};
    upper_bound = upper_bound + screen->grouped_rgb;
    for (const auto& candidate : screen->candidates) {
        const auto density = BoundAzimuthImages(mass, spin, radius, scale, *whole, *screen, *polar,
                                                candidate, cancelled, remaining,
                                                phases ? &*phases : nullptr, &derivative_cache);
        if (!density) return {};
        if (density->hi == 0.0) continue;
        const Range shifted_temperature =
            camera_frequency * Range(candidate.source->temperature_kelvin);
        const Range contribution = *colour * PlanckFraction(shifted_temperature) *
                                   candidate.source->weighted_temperature * *density / determinant;
        if (!contribution.Finite() || contribution.hi < 0.0) return {};
        upper_bound = upper_bound + Range(0.0, contribution.hi);
    }
    if (!upper_bound.Finite() || (cancelled && cancelled())) return {};
    return std::array{upper_bound.hi, upper_bound.hi, upper_bound.hi};
}

}  // namespace

std::optional<std::array<double, 3>> BoundKerrDetectorCells(
    const KerrDetectorCatalogue& catalogue, double brightness, core::LensType lens,
    const core::CameraConfig& camera, const backend::DetectorLaunchFrame& launch,
    const DetectorCoordinate& film_origin, const PointDetectorFootprint& footprint,
    std::span<const PointDetectorCell> cells, const std::function<bool()>& cancelled,
    std::size_t& remaining) {
    return BoundKerrDetectorCellsInPotential(catalogue, brightness, lens, camera, launch,
                                             film_origin, footprint, cells, cancelled, remaining,
                                             std::nullopt);
}

std::optional<std::vector<std::array<double, 3>>> BoundKerrSharedDetectorCell(
    const KerrDetectorCatalogue& catalogue, double brightness, core::LensType lens,
    const core::CameraConfig& camera, const backend::DetectorLaunchFrame& launch,
    const DetectorCoordinate& film_origin, const PointDetectorCell& film,
    std::span<const PointDetectorBoundBeam> beams, const std::function<bool()>& cancelled,
    std::size_t& remaining) {
    if (beams.empty() || !RoundingEnvironment() || (cancelled && cancelled())) return {};
    std::vector<double> weights;
    weights.reserve(beams.size());
    double largest = 0.0;
    for (const auto& beam : beams) {
        const auto& box = beam.standard;
        const auto& matrix = beam.footprint.get().chart_from_standard;
        const Range determinant = Abs(Range(matrix[0][0]) * Range(matrix[1][1]) -
                                      Range(matrix[0][1]) * Range(matrix[1][0]));
        if (!(determinant.lo > 0.0)) return {};
        const FilmVector standard{Range(box.lower[0], box.upper[0]),
                                  Range(box.lower[1], box.upper[1])};
        const auto weight = BoundGaussian(standard) / Range(determinant.lo);
        if (!weight.Finite() || !(weight.hi > 0.0)) return {};
        weights.push_back(weight.hi);
        largest = std::max(largest, weight.hi);
    }
    // The common film chart contributes its own invariant determinant.
    // A beam's determinant additionally includes its standard-to-film map.
    const auto common = BoundKerrDetectorCellsInPotential(
        catalogue, brightness, lens, camera, launch, film_origin, {}, std::span(&film, 1),
        cancelled, remaining, std::nullopt, largest);
    if (!common || (cancelled && cancelled())) return {};
    std::vector<std::array<double, 3>> output;
    output.reserve(weights.size());
    for (const auto weight : weights) {
        std::array<double, 3> channels;
        for (unsigned channel = 0; channel < channels.size(); ++channel) {
            const auto bound = Range((*common)[channel]) * (Range(weight) / Range(largest));
            if (!bound.Finite() || !(bound.hi >= 0.0)) return {};
            channels[channel] = bound.hi;
        }
        output.push_back(channels);
    }
    return output;
}

}  // namespace sirius::render
