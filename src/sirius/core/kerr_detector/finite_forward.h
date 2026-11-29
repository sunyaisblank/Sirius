#pragma once

#include "sirius/core/kerr_detector/finite_screen.h"

#include <tuple>

namespace sirius::core::relativity::finite_tail_detail {

using AffineLaunch = core::relativity::kerr_infinity_detail::DetectorRadialBounds<PupilAffine>;
using AffinePhase = std::array<PupilAffine, 2>;

struct AffineFilmMap {
    std::array<PupilAffine, 2> coordinates;
    unsigned quarter;
    std::optional<Range> source_latitude;
    bool crosses_quarter = false;
    // Longitude residual evaluated on the zero set of the time residual.
    std::optional<PupilAffine> latitude_conditioned_longitude;
    // Physical flight time to the catalogue latitude in the chosen quarter.
    std::optional<Range> source_elapsed;
};

enum class FilmMapMode { Fast, Tight, CoverAdjacentQuarter, TightSourceSupport };
enum class RadialTurnCoordinate { Film, FixedFilmAnchor };

struct AffineRadialFlight {
    AffinePhase phase;
    std::optional<PupilAffine> turn_drag;
};

inline std::optional<AffineRadialFlight> EncloseAffineFlight(
    double mass, double spin, const AffineLaunch& launch, const PupilAffine& lambda,
    const std::function<bool()>& cancelled, bool subtract_turn_drag,
    RadialTurnCoordinate turn_coordinate = RadialTurnCoordinate::Film) {
    using namespace core::relativity::kerr_infinity_detail;
    if (!launch.inward) return {};
    const auto minimum = EncloseRadialMinimum(launch);
    if (!minimum || !(minimum->value.hi < 0.0)) return {};
    auto coefficients = launch.coefficients;
    const PupilAffine energy_squared = Square(launch.energy);
    for (auto& term : coefficients) term = term / energy_squared;
    coefficients[0] = PupilAffine(1.0);
    const auto radial_at = [&](double radius) {
        return EvaluateRadial(coefficients, PupilAffine(radius));
    };
    const double lower = launch.start.hi;
    const double upper = std::midpoint(minimum->inverse_radius.lo, minimum->inverse_radius.hi);
    if (!(lower < upper && radial_at(lower).Bounds().lo > 0.0 &&
          radial_at(upper).Bounds().hi < 0.0))
        return {};
    constexpr unsigned bracket_steps = 40;
    const auto bracket = [&](auto radial) -> Range {
        const auto finish = [&](double lo, double hi, bool left_edge, unsigned i) {
            for (; i < bracket_steps; ++i) {
                const double middle = std::midpoint(lo, hi);
                const Range value = radial(middle);
                if (left_edge ? value.lo > 0.0 : !(value.hi < 0.0))
                    lo = middle;
                else
                    hi = middle;
            }
            return left_edge ? lo : hi;
        };
        // Both edges use the same bracket until a midpoint can have either sign.
        double lo = lower, hi = upper;
        for (unsigned i = 0; i < bracket_steps; ++i) {
            const double middle = std::midpoint(lo, hi);
            const Range value = radial(middle);
            const bool advance_left = value.lo > 0.0, advance_right = !(value.hi < 0.0);
            if (advance_left != advance_right)
                return {
                    finish(advance_left ? middle : lo, advance_left ? hi : middle, true, i + 1),
                    finish(advance_right ? middle : lo, advance_right ? hi : middle, false, i + 1)};
            if (advance_left)
                lo = middle;
            else
                hi = middle;
        }
        return {lo, hi};
    };
    const auto nominal = [&](double r) { return radial_at(r).centre; };
    const auto all = [&](double r) { return radial_at(r).Bounds(); };
    const Range turn_box = bracket(all);
    const Range nominal_edges = bracket(nominal);
    const double anchor = std::midpoint(nominal_edges.lo, nominal_edges.hi);
    if (!(turn_box.Finite() && turn_box.lo > lower)) return {};

    const std::array slope{PupilAffine{}, coefficients[2] * PupilAffine(2.0),
                           coefficients[3] * PupilAffine(3.0), coefficients[4] * PupilAffine(4.0)};
    const Range decline = Range{} - EvaluateRadial(slope, PupilAffine(anchor)).centre;
    if (!(decline.lo > 0.0)) return {};
    const auto forcing = radial_at(anchor);
    PupilAffine turn{Range(anchor), forcing.first / decline, forcing.second / decline, {}};
    const auto guess = turn.Bounds();
    const Range reach(std::min(guess.lo, turn_box.lo), std::max(guess.hi, turn_box.hi));
    const Range negative_slope = Range{} - EvaluateRadial(slope, PupilAffine(reach)).Bounds();
    if (!(negative_slope.lo > 0.0)) return {};
    // For each represented pupil, H(true_turn) = 0. The residual of its
    // affine guess divided by -H' bounds its root correction.
    turn.remainder = EvaluateRadial(coefficients, turn).Bounds() / negative_slope;
    if (turn_coordinate == RadialTurnCoordinate::FixedFilmAnchor) {
        // At a fixed film point the first affine coordinate is free. Use
        // it for the uncertain turn shared by the flight and drag terms.
        turn = PupilAffine::Coordinate(turn.Bounds(), true);
    }
    const auto factor = DeflateRadialTurn(coefficients, turn);
    unsigned proof_panels = 24;
    if (!turn.Bounds().Finite() || !(turn.Bounds().lo > lower) ||
        !ProvePositiveRadialPotentialFor(
            std::array{factor[0], factor[1], factor[2], factor[3], PupilAffine{}},
            Range(0.0, turn.Bounds().hi), proof_panels))
        return {};

    const Range twice_mass = Range(2.0) * Range(mass), a2 = Square(Range(spin));
    const Range drag_linear = Range{} - twice_mass * Range(spin);
    AffineRadialFlight flight;
    if (subtract_turn_drag)
        flight.turn_drag =
            turn * (PupilAffine(drag_linear) + turn * (lambda * PupilAffine(a2))) /
            (PupilAffine(1.0) - PupilAffine(twice_mass) * turn + PupilAffine(a2) * Square(turn));
    for (const auto& limit : {sqrt(turn - PupilAffine(launch.start)), sqrt(turn)}) {
        if (!limit.Bounds().Finite()) return {};
        const auto integrate = [&](auto fraction) {
            using N = decltype(fraction);
            const auto lift = [](const PupilAffine& value) {
                if constexpr (std::is_same_v<N, PupilAffine>)
                    return value;
                else
                    return N(value.Bounds());
            };
            const N q = lift(limit) * fraction, u = lift(turn) - q * q, u2 = u * u;
            const N h = EvaluateRadial(
                std::array{lift(factor[0]), lift(factor[1]), lift(factor[2]), lift(factor[3])}, u);
            const N time = N(2.0) * lift(limit) / sqrt(h);
            const N d = N(1.0) - N(twice_mass) * u + N(a2) * u2;
            const N quadratic = lift(lambda) * N(a2);
            if (flight.turn_drag) {
                // Factor the difference of the local and turning-point drag.
                // The numerator vanishes at the turn, where u - turn = -q².
                const N sum = u + lift(turn);
                const N phi = (q * q) *
                              (lift(*flight.turn_drag) * (N(a2) * sum - N(twice_mass)) -
                               N(drag_linear) - quadratic * sum) /
                              d;
                return std::array{time, time * phi};
            }
            const N phi = (N(drag_linear) * u + quadratic * u2) / d;
            return std::array{time, time * phi};
        };
        // The fixed film point can need a tighter value to distinguish
        // a nearby image from one lying across a cell face.
        const unsigned panels = turn_coordinate == RadialTurnCoordinate::FixedFilmAnchor ? 32 : 16;
        for (unsigned i = 0; i < panels; ++i) {
            if (cancelled && cancelled()) return {};
            const auto panel = PhaseGaussPanel<PupilAffine>(
                Range(double(i) / panels), Range(double(i + 1) / panels), integrate);
            for (unsigned j = 0; j < panel.size(); ++j)
                flight.phase[j] = flight.phase[j] + panel[j];
        }
    }
    if (!std::ranges::all_of(flight.phase, [](const auto& p) { return p.Bounds().Finite(); }))
        return {};
    return flight;
}

inline PupilAffine ApplyAffineFunction(const PupilAffine& x, Range value, Range derivative,
                                       Range curvature) {
    return {value, derivative * x.first, derivative * x.second,
            derivative * x.remainder + Range(.5) * curvature * Square(x.Variation())};
}

inline Range SignedSineBound(Range x) {
    if (!x.Finite() || x.lo < -kPiBounds.hi || x.hi > kPiBounds.hi) return InvalidRange();
    if (x.lo >= 0.0) return SineLobe(x);
    if (x.hi <= 0.0) return Range{} - SineLobe(Range(-x.hi, -x.lo));
    return Range(-SineLobe(Range(0.0, -x.lo)).hi, SineLobe(Range(0.0, x.hi)).hi);
}

inline Range CosineBound(Range x) {
    const Range positive = Abs(x);
    if (!positive.Finite() || positive.hi > kPiBounds.hi) return InvalidRange();
    return Range(CosPoint(positive.hi).lo, CosPoint(positive.lo).hi);
}

inline PupilAffine AffineSine(const PupilAffine& x) {
    if (!SignedSineBound(x.Bounds()).Finite()) return PupilAffine(InvalidRange());
    return ApplyAffineFunction(x, SignedSineBound(x.centre), CosineBound(x.centre),
                               Range(-1.0, 1.0));
}

inline PupilAffine AffineCosine(const PupilAffine& x) {
    if (!CosineBound(x.Bounds()).Finite()) return PupilAffine(InvalidRange());
    return ApplyAffineFunction(x, CosineBound(x.centre), Range{} - SignedSineBound(x.centre),
                               Range(-1.0, 1.0));
}
inline PupilAffine AffineAsin(const PupilAffine& x) {
    const auto a = x.Bounds();
    if (!a.Finite() || a.lo < 0.0 || a.hi >= 1.0) return PupilAffine(InvalidRange());
    const Range c = Range(1.0) - Square(a);
    return ApplyAffineFunction(x, AsinBounds(x.centre),
                               Range(1.0) / sqrt(Range(1.0) - Square(x.centre)), a / (c * sqrt(c)));
}

inline PupilAffine AffineAtan(const PupilAffine& x) {
    const auto a = x.Bounds();
    if (!a.Finite() || Magnitude(a) > 1.0) return PupilAffine(InvalidRange());
    const Range c = Range(1.0) + Square(a);
    return ApplyAffineFunction(x, AtanUnit(x.centre), Range(1.0) / (Range(1.0) + Square(x.centre)),
                               (Range(-2.0) * a) / Square(c));
}

struct PolarCorrections {
    PupilAffine ratio, amplitude2, complement_root;

    AffinePhase Integrate(const PupilAffine& phase) const {
        AffinePhase answer;
        constexpr unsigned panels = 8;
        for (unsigned i = 0; i < panels; ++i) {
            const auto values = Integrand(phase, PupilAffine((double(i) + .5) / panels));
            for (unsigned axis = 0; axis < answer.size(); ++axis)
                answer[axis] = answer[axis] + values[axis];
        }

        // The composite midpoint error for the unit interval is bounded
        // by max |f''| / (24 n²). The series stores f'' / 2.
        const auto whole = Integrand(phase, TaylorSeries<2>::Variable(0.0, 1.0));
        const Range error_factor = Range(1.0) / Range(12.0 * panels * panels);
        for (unsigned axis = 0; axis < answer.size(); ++axis) {
            const double error = (error_factor * Abs(whole[axis].coefficient[2])).hi;
            answer[axis] = answer[axis] * PupilAffine(1.0 / panels);
            answer[axis].remainder = answer[axis].remainder + Range(-error, error);
            answer[axis] = answer[axis] * phase;
        }
        return answer;
    }

    AffinePhase IntegrateTight(const PupilAffine& phase) const {
        const auto integrand = [&](auto fraction) { return Integrand(phase, fraction); };
        AffinePhase answer;
        constexpr unsigned panels = 4;
        for (unsigned i = 0; i < panels; ++i) {
            const auto panel = PhaseGaussPanel<PupilAffine>(
                Range(double(i) / panels), Range(double(i + 1) / panels), integrand);
            for (unsigned axis = 0; axis < answer.size(); ++axis)
                answer[axis] = answer[axis] + panel[axis];
        }
        for (auto& value : answer) value = value * phase;
        return answer;
    }

    PupilAffine LeadingAzimuth(const PupilAffine& angle) const {
        const auto y = complement_root * AffineSine(angle);
        const auto x = AffineCosine(angle);
        const auto y_bound = y.Bounds(), x_bound = x.Bounds();
        if (y_bound.hi <= x_bound.lo) {
            const auto direct = AffineAtan(y / x);
            if (direct.Bounds().Finite()) return direct;
        }
        if (x_bound.hi <= y_bound.lo) {
            const auto direct = AffineAtan(x / y);
            if (direct.Bounds().Finite()) return PupilAffine(kPiBounds * Range(.5)) - direct;
        }
        if (!(x_bound.lo > 0.0 && y_bound.lo > 0.0)) return PupilAffine(InvalidRange());
        // In the first quadrant, rotate the ratio by pi/4. This retains
        // one smooth enclosure when the film box includes x == y.
        return PupilAffine(kPiBounds * Range(.25)) + AffineAtan((y - x) / (x + y));
    }

  private:
    template <typename N>
    std::array<N, 2> Integrand(const PupilAffine& phase, const N& fraction) const {
        const auto lift = [](const PupilAffine& value) {
            if constexpr (std::is_same_v<N, PupilAffine>)
                return value;
            else
                return N(value.Bounds());
        };
        const N angle = lift(phase) * fraction;
        const N sin2 = [&] {
            if constexpr (std::is_same_v<N, PupilAffine>) {
                return Square(AffineSine(angle));
            } else {
                N sine, cosine;
                const Range point = angle.coefficient[0], rate = angle.coefficient[1];
                sine.coefficient[0] = SignedSineBound(point);
                cosine.coefficient[0] = CosineBound(point);
                // The angle is linear in the integration fraction.
                for (unsigned n = 1; n < sine.coefficient.size(); ++n) {
                    const auto weight = rate / Range(n);
                    sine.coefficient[n] = cosine.coefficient[n - 1] * weight;
                    cosine.coefficient[n] = (Range{} - sine.coefficient[n - 1]) * weight;
                }
                return sine * sine;
            }
        }();
        const N small = lift(ratio) * lift(amplitude2) * sin2;
        const N root = sqrt(N(1.0) + small);
        const N time = (N{} - small) / (root * (N(1.0) + root));
        const N phi =
            lift(complement_root) * lift(ratio) / (root * (sqrt(N(1.0) + lift(ratio)) + root));
        return {time, phi};
    }
};

// Enclose signed latitude and unwrapped azimuth. With a source direction,
// enclose the scaled polar time and longitude residuals of that image instead.
inline std::optional<AffineFilmMap> EncloseAffineFilmMap(
    double mass, double spin, const AffineLaunch& launch, const std::function<bool()>& cancelled,
    FilmMapMode mode = FilmMapMode::Fast, const FilmVector* source = nullptr,
    std::optional<unsigned> source_quarter = {},
    RadialTurnCoordinate turn_coordinate = RadialTurnCoordinate::Film) {
    bool tight_polar = mode != FilmMapMode::Fast;
    const PupilAffine lambda = (PupilAffine{} - launch.angular) / (PupilAffine{} - launch.energy);
    const PupilAffine normalized_carter = launch.carter / Square(launch.energy);
    const bool northbound = launch.mu_rate.Bounds().lo > 0.0;
    const bool positive_lambda = lambda.Bounds().lo > 0.0;
    if (!(launch.mu.Bounds().lo > 0.0) || !(northbound || launch.mu_rate.Bounds().hi < 0.0) ||
        !(positive_lambda || lambda.Bounds().hi < 0.0))
        return {};

    const auto flight =
        EncloseAffineFlight(mass, spin, launch, lambda, cancelled,
                            source && mode == FilmMapMode::TightSourceSupport, turn_coordinate);
    if (!flight) return {};
    const PupilAffine a(spin), a2(Square(Range(spin)));
    const PupilAffine eta = normalized_carter - Square(lambda - a);
    // The Carter combination cancels lambda² from the polar coefficient.
    const PupilAffine b = PupilAffine(2.0) * a2 - normalized_carter - PupilAffine(2.0) * a * lambda;
    const PupilAffine omega2 =
        (sqrt(Square(b) + PupilAffine(4.0) * a2 * eta) - b) * PupilAffine(.5);
    const PupilAffine complement = Square(lambda) / (omega2 + a2);
    const auto amplitude2 = PupilAffine(1.0) - complement;
    const auto amplitude = sqrt(amplitude2);
    if (!amplitude.Bounds().Finite() || !(complement.Bounds().lo > 0.0)) return {};
    const PolarCorrections correction{a2 / omega2, amplitude2, sqrt(complement)};
    const auto integrate = [&](const PupilAffine& angle) {
        return tight_polar ? correction.IntegrateTight(angle) : correction.Integrate(angle);
    };
    const PupilAffine half_pi(kPiBounds * Range(.5));
    const PupilAffine initial_angle = AffineAsin(launch.mu / amplitude);
    const auto root_omega = sqrt(omega2);
    const auto radial_time = root_omega * flight->phase[0];
    const auto polar_start = [&] {
        const auto quarter_correction = integrate(half_pi);
        const auto initial_correction = integrate(initial_angle);
        const auto quarter_time = half_pi + quarter_correction[0];
        const auto initial_time = initial_angle + initial_correction[0];
        const auto start_time =
            northbound ? initial_time : PupilAffine(2.0) * quarter_time - initial_time;
        return std::tuple{quarter_correction, initial_correction, quarter_time,
                          start_time + radial_time};
    };
    auto [quarter_correction, initial_correction, quarter_time, total_time] = polar_start();
    auto count = (total_time / quarter_time).Bounds();
    const auto valid_count = [](Range n) {
        return n.Finite() && n.lo >= 0.0 && n.hi < std::numeric_limits<unsigned>::max();
    };
    if (!valid_count(count)) return {};
    auto quarter = static_cast<unsigned>(count.lo);
    if (!tight_polar && static_cast<unsigned>(count.hi) - quarter == 1) {
        // Refine the polar integration before treating the neighboring
        // quarter as reachable. The radial flight enclosure is shared.
        tight_polar = true;
        std::tie(quarter_correction, initial_correction, quarter_time, total_time) = polar_start();
        count = (total_time / quarter_time).Bounds();
        if (!valid_count(count)) return {};
        quarter = static_cast<unsigned>(count.lo);
    }
    const unsigned last = static_cast<unsigned>(count.hi);
    // A source exclusion can evaluate a specified quarter even if the
    // film domain also reaches other quarters. Its time residual rejects
    // rays that cannot arrive at the source in the specified quarter.
    if (source_quarter) {
        if (!source || mode != FilmMapMode::TightSourceSupport ||
            *source_quarter == std::numeric_limits<unsigned>::max() ||
            (*source_quarter % 4 < 2 ? (*source)[0].lo < 0.0 : (*source)[0].hi > 0.0))
            return {};
        quarter = *source_quarter;
    }
    const bool crosses_quarter = !source_quarter && quarter != last;
    if (crosses_quarter &&
        (mode != FilmMapMode::CoverAdjacentQuarter || source || last - quarter != 1))
        return {};
    // The integrands depend on sin²(angle). At a latitude turn, the
    // primitive remains continuous beyond pi/2 and reflects the latitude.
    // At an equator crossing, use the following quarter with a signed
    // angle so both the latitude and the longitude primitive are continuous.
    const bool crosses_equator = crosses_quarter && quarter % 2 != 0;
    if (crosses_equator) ++quarter;
    const auto half_pi_bounds = half_pi.Bounds();
    const double minimum_angle = crosses_equator ? -half_pi_bounds.lo : 0.0;
    const double maximum_target =
        crosses_quarter && !crosses_equator ? kPiBounds.lo : half_pi_bounds.lo;
    const double maximum_angle = crosses_quarter ? maximum_target : half_pi_bounds.hi;
    const auto angle_in_chart = [&](const PupilAffine& value, double maximum) {
        const auto bounds = value.Bounds();
        return bounds.lo >= minimum_angle && bounds.hi <= maximum;
    };
    const bool increases = quarter % 2 == 0;
    const bool north = quarter % 4 < 2;
    const auto target = increases ? total_time - PupilAffine(quarter) * quarter_time
                                  : PupilAffine(quarter + 1) * quarter_time - total_time;
    if (!source_quarter && !angle_in_chart(target, maximum_target)) return {};
    auto angle = target;
    if (source) {
        // At an image, the catalogue latitude and the local amplitude
        // determine the polar angle without inverting the flight time.
        angle = AffineAsin(PupilAffine(Abs((*source)[0])) / amplitude);
    } else {
        // The scaled polar time is angle plus the correction. Its inverse
        // is within -C(target)/T' on the quarter.
        const Range time_density =
            Range(1.0) /
            sqrt(Range(1.0) + correction.ratio.Bounds() * amplitude2.Bounds() * Range(0.0, 1.0));
        const auto first_correction = integrate(target);
        if (tight_polar) {
            angle = target - first_correction[0];
            if (!angle_in_chart(angle, maximum_angle)) return {};
            const auto residual = angle - target + integrate(angle)[0];
            angle.remainder = angle.remainder + (Range{} - residual.Bounds()) / time_density;
        } else {
            // At the inverse, theta = target - C(target) / T'(xi).
            // Keep the affine correction and bound only its residual.
            angle = target - first_correction[0];
            const Range inverse_bias = Range(1.0) - Range(1.0) / time_density;
            angle.remainder = angle.remainder + first_correction[0].Bounds() * inverse_bias;
        }
    }
    if (!angle_in_chart(angle, maximum_angle)) return {};
    const auto endpoint_correction = integrate(angle);
    const auto quarter_phi = half_pi + quarter_correction[1];
    const auto initial_phi = correction.LeadingAzimuth(initial_angle) + initial_correction[1];
    const auto start_phi = northbound ? initial_phi : PupilAffine(2.0) * quarter_phi - initial_phi;
    const auto end_phi = correction.LeadingAzimuth(angle) + endpoint_correction[1];
    const auto phase_phi = (increases ? PupilAffine(quarter) * quarter_phi + end_phi
                                      : PupilAffine(quarter + 1) * quarter_phi - end_phi) -
                           start_phi;
    const Range m(mass), spin_range(spin), distance = sqrt(Square(m) - Square(spin_range));
    const Range hi = m + distance, lo = m - distance, u = launch.start;
    const Range fixed_phi = AtanUnit((launch.ny / launch.nx).Bounds()) +
                            spin_range / (Range(2.0) * distance) *
                                LogBounds((Range(1.0) - lo * u) / (Range(1.0) - hi * u));
    const auto azimuth = PupilAffine(fixed_phi) + flight->phase[1] +
                         (positive_lambda ? PupilAffine{} - phase_phi : phase_phi);
    if (source) {
        const auto time_residual = target - angle - endpoint_correction[0];
        const auto longitude_offset = azimuth - PupilAffine((*source)[1]);
        AffineFilmMap result{{time_residual, longitude_offset}, quarter, (*source)[0]};
        if (flight->turn_drag) {
            // At a zero of the time residual, the polar phase gives the
            // elapsed radial time directly. Substitute it in the longitude
            // residual to keep the common radial time out of the comparison.
            const auto initial_time = initial_angle + initial_correction[0];
            const auto start_time =
                northbound ? initial_time : PupilAffine(2.0) * quarter_time - initial_time;
            const auto end_time = angle + endpoint_correction[0];
            const auto elapsed = (increases ? PupilAffine(quarter) * quarter_time + end_time
                                            : PupilAffine(quarter + 1) * quarter_time - end_time) -
                                 start_time;
            const auto source_elapsed = elapsed / root_omega;
            result.source_elapsed = source_elapsed.Bounds();
            const auto conditioned = longitude_offset + *flight->turn_drag * source_elapsed;
            if (conditioned.Bounds().Finite()) result.latitude_conditioned_longitude = conditioned;
            result.coordinates[1] = longitude_offset + *flight->turn_drag * flight->phase[0];
        }
        if (!time_residual.Bounds().Finite() ||
            (!result.coordinates[1].Bounds().Finite() && !result.latitude_conditioned_longitude))
            return {};
        return result;
    }
    const auto absolute = amplitude * AffineSine(angle);
    const auto latitude = north ? absolute : PupilAffine{} - absolute;
    if (!latitude.Bounds().Finite() || !azimuth.Bounds().Finite()) return {};
    return AffineFilmMap{{latitude, azimuth}, quarter, std::nullopt, crosses_quarter};
}

}  // namespace sirius::core::relativity::finite_tail_detail
