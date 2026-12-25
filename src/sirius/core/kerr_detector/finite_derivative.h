#pragma once

#include "sirius/core/kerr_detector/finite_forward.h"

namespace sirius::core::relativity::finite_tail_detail {

using FilmRadialState = core::relativity::kerr_infinity_detail::DetectorRadialBounds<FilmJet>;
using FilmPhase = std::array<FilmJet, 2>;

inline std::optional<FilmPhase> EncloseForwardRadialDerivative(
    double mass, double spin, const StationaryChart& chart, const FilmJet& momentum,
    const FilmJet& carter, unsigned panels, bool tight, FilmJet* turn_drag = nullptr,
    bool separate_turn_gradient = false) {
    using namespace core::relativity::kerr_infinity_detail;
    const auto coefficients =
        RadialCoefficients(mass, spin, FilmJet(-1.0), FilmJet(0.0) - momentum, carter);
    std::array<Range, 5> values;
    std::ranges::transform(coefficients, values.begin(), [](const FilmJet& x) { return x.value; });
    const double start = chart.inverse_start.hi;
    const double inside = std::midpoint(chart.coordinate[0].lo, chart.coordinate[0].hi);
    if (!(start < inside && EvaluateRadial(values, Range(start)).lo > 0.0 &&
          EvaluateRadial(values, Range(inside)).hi < 0.0))
        return std::nullopt;
    const auto edge = [&](bool lower) {
        double left = start, right = inside;
        for (unsigned i = 0; i < 40; ++i) {
            const double middle = std::midpoint(left, right);
            const auto sign = EvaluateRadial(values, Range(middle));
            if (lower ? sign.lo > 0.0 : !(sign.hi < 0.0))
                left = middle;
            else
                right = middle;
        }
        return lower ? left : right;
    };
    const Range bracket(edge(true), edge(false));
    if (!(bracket.Finite() && start < bracket.lo)) return std::nullopt;
    const auto deflated = DeflateRadialTurn(values, bracket);
    unsigned positivity_panels = 24;
    if (!ProvePositiveRadialPotential({deflated[0], deflated[1], deflated[2], deflated[3], {}},
                                      Range(0.0, bracket.hi), positivity_panels))
        return std::nullopt;
    const auto slope = EvaluateRadial(deflated, bracket);
    if (!(slope.lo > 0.0)) return std::nullopt;
    const auto numerator = EvaluateRadial(coefficients, FilmJet(bracket));
    // H(u_turn)=0 and H'(u_turn)=-G(u_turn).
    const FilmJet turn{bracket, {numerator.derivative[0] / slope, numerator.derivative[1] / slope}};
    const auto factor = DeflateRadialTurn(coefficients, turn);
    FilmPhase result;
    const FilmJet two_mass(Range(2.0) * Range(mass)), a2(Square(Range(spin)));
    const auto drag_linear = (FilmJet{} - two_mass) * FilmJet(spin);
    if (turn_drag) {
        if (!tight) return {};
        *turn_drag = turn * (drag_linear + turn * momentum * a2) /
                     (FilmJet(1.0) - two_mass * turn + a2 * Square(turn));
        if (!turn_drag->value.Finite()) return {};
    }
    if (tight) {
        // Apply the enclosed Gauss rule to the parameter derivatives of the
        // deflated flight integrands themselves, including both leg lengths.
        constexpr unsigned gauss_panels = 16;
        for (const auto& limit : {sqrt(turn - FilmJet(chart.inverse_start)), sqrt(turn)}) {
            for (unsigned axis = 0; axis < 2; ++axis) {
                const auto differential = [&](auto fraction) {
                    using N = decltype(fraction);
                    using RadialValue = RadialJet<N>;
                    const auto lift = [&](const FilmJet& value) {
                        return RadialValue(N(value.value), N(value.derivative[axis]));
                    };
                    const RadialValue q = lift(limit) * RadialValue(fraction);
                    const RadialValue u = lift(turn) - q * q, u2 = u * u;
                    const auto h = EvaluateRadial(std::array{lift(factor[0]), lift(factor[1]),
                                                             lift(factor[2]), lift(factor[3])},
                                                  u);
                    const RadialValue time = RadialValue(2.0) * lift(limit) / sqrt(h);
                    const RadialValue delta = RadialValue(1.0) - lift(two_mass) * u + lift(a2) * u2;
                    const auto quadratic = lift(momentum) * lift(a2);
                    // Take the same factored drag difference as the forward
                    // residual before interval derivatives lose its cancellation.
                    const auto raw_drag = [&] {
                        return (lift(drag_linear) * u + quadratic * u2) / delta;
                    };
                    const RadialValue drag = [&] {
                        if (!turn_drag) return raw_drag();
                        const auto difference =
                            (q * q) *
                            (lift(*turn_drag) * (lift(a2) * (u + lift(turn)) - lift(two_mass)) -
                             lift(drag_linear) - quadratic * (u + lift(turn))) /
                            delta;
                        // Account for the derivative of the reference drag
                        // after subtracting the two flight times.
                        return separate_turn_gradient
                                   ? RadialValue(difference.real, raw_drag().dual)
                                   : difference;
                    }();
                    return std::array{time.dual, (time * drag).dual};
                };
                for (unsigned i = 0; i < gauss_panels; ++i) {
                    const auto part =
                        PhaseGaussPanel(Range(double(i) / gauss_panels),
                                        Range(double(i + 1) / gauss_panels), differential);
                    for (unsigned j = 0; j < part.size(); ++j) {
                        if (!part[j].Finite()) return {};
                        result[j].derivative[axis] = result[j].derivative[axis] + part[j];
                    }
                }
            }
        }
        return result;
    }
    // Composite interval quadrature of the regularized radial integrands.
    // Differentiate the normalized leg length as well as the potential.
    const FilmJet stride(1.0 / panels);
    for (const auto& limit : {sqrt(turn - FilmJet(chart.inverse_start)), sqrt(turn)}) {
        for (unsigned i = 0; i < panels; ++i) {
            const auto q = limit * FilmJet(Range(double(i) / panels, double(i + 1) / panels));
            const auto u = turn - Square(q), u2 = Square(u);
            const auto h = EvaluateRadial(factor, u);
            const auto time = FilmJet(2.0) * limit / sqrt(h);
            const auto drag =
                (drag_linear * u + momentum * a2 * u2) / (FilmJet(1.0) - two_mass * u + a2 * u2);
            result[0] = result[0] + stride * time;
            result[1] = result[1] + stride * time * drag;
        }
    }
    return result;
}

struct ForwardDerivative {
    FilmMatrix raw;
    FilmMatrix offset;
    FilmVector endpoint_gain;
    FilmVector endpoint_gradient;
};

inline Range ProjectForwardDerivative(const ForwardDerivative& derivative, const FilmVector& row,
                                      unsigned axis, Range ordinary) {
    const auto gain = row[0] * derivative.endpoint_gain[0] + row[1] * derivative.endpoint_gain[1];
    const auto projected = row[0] * derivative.offset[0][axis] +
                           row[1] * derivative.offset[1][axis] +
                           gain * derivative.endpoint_gradient[axis];
    return Range(std::max(ordinary.lo, projected.lo), std::min(ordinary.hi, projected.hi));
}

inline std::optional<ChartProof> ProveForwardImageChart(const ForwardDerivative& derivative) {
    if (auto ordinary = ProveInjectiveChart(derivative.raw)) return ordinary;
    return ProveInjectiveChart(derivative.raw,
                               [&](const FilmVector& row, unsigned axis, Range ordinary) {
                                   // Both sky rows contain the same endpoint-angle derivative.
                                   // Combine their coefficients first to preserve cancellation in
                                   // this projection.
                                   return ProjectForwardDerivative(derivative, row, axis, ordinary);
                               });
}

inline std::optional<ForwardDerivative> EncloseForwardDerivative(
    double mass, double spin, const FilmRadialState& state, const AffineFilmMap& enclosure,
    unsigned panels = 128, bool source_conditioned = false, bool refine_source = false) {
    const auto& source_latitude = enclosure.source_latitude;
    const auto chart = MakeStationaryChart(state, spin);
    if (!chart || !(chart->initial_mu.lo > 0.0) ||
        !(chart->mu_rate.hi < 0.0 || chart->mu_rate.lo > 0.0) ||
        !(chart->lambda.hi < 0.0 || chart->lambda.lo > 0.0))
        return {};
    const bool positive_lambda = chart->lambda.lo > 0.0;
    const auto lambda = (FilmJet{} - state.angular) / (FilmJet{} - state.energy);
    const auto carter = state.carter / Square(state.energy);
    const auto eta = carter - Square(lambda - FilmJet(spin));
    FilmJet turn_drag;
    if (source_conditioned &&
        (!source_latitude || !enclosure.source_elapsed || !enclosure.source_elapsed->Finite()))
        return {};
    const auto radial = EncloseForwardRadialDerivative(
        mass, spin, *chart, lambda, carter, panels, source_latitude.has_value(),
        source_conditioned ? &turn_drag : nullptr, refine_source);
    if (!radial) return {};
    const FilmJet a2(Square(Range(spin)));
    const auto b = FilmJet(2.0) * a2 - carter - FilmJet(2.0) * FilmJet(spin) * lambda;
    const auto omega2 = (sqrt(Square(b) + FilmJet(4.0) * a2 * eta) - b) * FilmJet(.5);
    const auto amplitude2 = FilmJet(1.0) - Square(lambda) / (omega2 + a2);
    const auto amplitude = sqrt(amplitude2);
    const auto modulation = a2 * amplitude2;
    if (!amplitude.value.Finite() || !(amplitude2.value.hi < 1.0)) return {};
    const auto angular = positive_lambda ? lambda : FilmJet{} - lambda;

    const auto density = [&](Range argument) {
        const FilmJet sine2(PolarSineSquared(argument));
        const auto time = FilmJet(1.0) / sqrt(omega2 + modulation * sine2);
        return FilmPhase{time, time * angular / (FilmJet(1.0) - amplitude2 * sine2)};
    };
    const auto integrate = [&](Range angle) {
        // Integrate the parameter derivative with a fixed endpoint. The
        // endpoint derivative is added separately via the local density.
        if (refine_source)
            return IntegratePolarDerivatives(FilmJet(angle), omega2, modulation, amplitude2,
                                             angular, FilmJet{});
        FilmPhase result;
        const FilmJet stride(angle / Range(panels));
        for (unsigned i = 0; i < panels; ++i) {
            const auto position = angle * Range(double(i) / panels, double(i + 1) / panels);
            const auto sample = density(position);
            for (unsigned j = 0; j < result.size(); ++j) result[j] = result[j] + stride * sample[j];
        }
        return result;
    };

    const auto ratio = state.mu / amplitude;
    const Range initial = AsinBounds(ratio.value);
    const Range quarter(kPiBounds.lo * .5, kPiBounds.hi * .5);
    const auto target_ratio =
        source_latitude ? FilmJet(Abs(*source_latitude)) / amplitude : FilmJet{};
    const Range endpoint =
        AsinBounds(source_latitude ? target_ratio.value
                                   : Abs(enclosure.coordinates[0].Bounds()) / amplitude.value);
    if (!initial.Finite() || !endpoint.Finite()) return {};
    const auto initial_partial = integrate(initial), quarter_partial = integrate(quarter);
    const auto final_fixed = integrate(endpoint);
    const auto initial_density = density(initial), endpoint_density = density(endpoint);
    const auto start_angle_divisor = sqrt(Range(1.0) - Square(ratio.value));
    const auto polar_delta = [&](unsigned component, unsigned axis) {
        const auto from_start =
            initial_partial[component].derivative[axis] +
            initial_density[component].value * ratio.derivative[axis] / start_angle_divisor;
        return chart->mu_rate.lo > 0.0
                   ? from_start
                   : Range(2.0) * quarter_partial[component].derivative[axis] - from_start;
    };

    const auto k = enclosure.quarter;
    const bool increasing = k % 2 == 0, north = k % 4 < 2;
    ForwardDerivative result;
    auto& derivative = result.raw;
    const Range latitude_sign(north ? 1.0 : -1.0);
    const Range azimuth_sign(positive_lambda ? -1.0 : 1.0);
    const Range end_sign(increasing ? 1.0 : -1.0);
    const auto cos_endpoint = Range(CosPoint(endpoint.hi).lo, CosPoint(endpoint.lo).hi);
    result.endpoint_gain = {latitude_sign * amplitude.value * cos_endpoint,
                            azimuth_sign * end_sign * endpoint_density[1].value};
    if (source_conditioned)
        result.endpoint_gain[1] =
            result.endpoint_gain[1] + turn_drag.value * end_sign * endpoint_density[0].value;
    const auto root_omega = source_latitude ? sqrt(omega2) : FilmJet{};
    const auto target_divisor =
        source_latitude ? sqrt(Range(1.0) - Square(target_ratio.value)) : Range{};
    if (source_latitude)
        result.endpoint_gain[0] = Range{} - root_omega.value * endpoint_density[0].value;
    for (unsigned axis = 0; axis < 2; ++axis) {
        const auto elapsed = polar_delta(0, axis) + (*radial)[0].derivative[axis];
        const auto endpoint_time =
            increasing ? elapsed - Range(k) * quarter_partial[0].derivative[axis]
                       : Range(k + 1) * quarter_partial[0].derivative[axis] - elapsed;
        if (source_latitude) {
            // The residual is the unscaled time difference times sqrt(omega2).
            // Its endpoint angle comes from the source latitude, so only the
            // local polar amplitude contributes to the angle derivative.
            const auto target_angle = target_ratio.derivative[axis] / target_divisor;
            result.endpoint_gradient[axis] = target_angle;
            result.offset[0][axis] =
                root_omega.value * (endpoint_time - final_fixed[0].derivative[axis]) +
                root_omega.derivative[axis] *
                    (enclosure.coordinates[0].Bounds() / root_omega.value);
            result.offset[1][axis] =
                (*radial)[1].derivative[axis] +
                azimuth_sign *
                    (Range(increasing ? k : k + 1) * quarter_partial[1].derivative[axis] +
                     end_sign * final_fixed[1].derivative[axis] - polar_delta(1, axis));
            if (source_conditioned) {
                // Longitude uses the source's polar time instead of radial
                // time. Include derivatives of the turn drag and that time.
                const auto time_gradient =
                    Range(increasing ? k : k + 1) * quarter_partial[0].derivative[axis] +
                    end_sign * final_fixed[0].derivative[axis] - polar_delta(0, axis);
                const auto flight_time = refine_source ? Range(increasing ? -1.0 : 1.0) *
                                                             enclosure.coordinates[0].Bounds() /
                                                             root_omega.value
                                                       : *enclosure.source_elapsed;
                result.offset[1][axis] = result.offset[1][axis] + turn_drag.value * time_gradient +
                                         turn_drag.derivative[axis] * flight_time;
            }
            for (unsigned row = 0; row < 2; ++row)
                derivative[row][axis] =
                    result.offset[row][axis] + result.endpoint_gain[row] * target_angle;
            if (!derivative[0][axis].Finite() || !derivative[1][axis].Finite()) return {};
            continue;
        }
        const auto endpoint_angle =
            (endpoint_time - final_fixed[0].derivative[axis]) / endpoint_density[0].value;
        const auto end_azimuth =
            final_fixed[1].derivative[axis] + endpoint_angle * endpoint_density[1].value;
        const auto polar_azimuth =
            (increasing ? Range(k) * quarter_partial[1].derivative[axis] + end_azimuth
                        : Range(k + 1) * quarter_partial[1].derivative[axis] - end_azimuth) -
            polar_delta(1, axis);
        result.endpoint_gradient[axis] = endpoint_angle;
        result.offset[0][axis] = latitude_sign * amplitude.derivative[axis] * SineLobe(endpoint);
        result.offset[1][axis] =
            (*radial)[1].derivative[axis] +
            azimuth_sign * (Range(increasing ? k : k + 1) * quarter_partial[1].derivative[axis] +
                            end_sign * final_fixed[1].derivative[axis] - polar_delta(1, axis));
        const auto latitude = amplitude.derivative[axis] * SineLobe(endpoint) +
                              amplitude.value * cos_endpoint * endpoint_angle;
        derivative[0][axis] = north ? latitude : Range{} - latitude;
        derivative[1][axis] = (*radial)[1].derivative[axis] +
                              (positive_lambda ? Range{} - polar_azimuth : polar_azimuth);
        if (!derivative[0][axis].Finite() || !derivative[1][axis].Finite()) return {};
    }
    return result;
}

}  // namespace sirius::core::relativity::finite_tail_detail
