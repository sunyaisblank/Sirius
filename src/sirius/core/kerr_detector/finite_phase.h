#pragma once

#include "sirius/core/kerr_detector/winding_tail.h"

namespace sirius::core::relativity::finite_tail_detail {

using PhasePair = std::array<Range, 2>;

struct PhaseGaussRule {
    Range width, far_weight, near_weight, error_factor;
    std::array<Range, 4> nodes;

    static PhaseGaussRule ForPanel(Range left, Range right) {
        const Range width = right - left;
        const Range middle = (left + right) * Range(.5), half = width * Range(.5);
        const Range split = Range(2.0) * sqrt(Range(6.0) / Range(5.0));
        const Range far = half * sqrt((Range(3.0) + split) / Range(7.0));
        const Range near = half * sqrt((Range(3.0) - split) / Range(7.0));
        return {width,
                (Range(18.0) - sqrt(Range(30.0))) / Range(72.0),
                (Range(18.0) + sqrt(Range(30.0))) / Range(72.0),
                Square(Square(Square(width))) * width / Range(44100.0),
                {middle - far, middle + far, middle - near, middle + near}};
    }

    template <typename Scalar>
    std::array<Scalar, 2> Integrate(const std::array<std::array<Scalar, 2>, 4>& values,
                                    const std::array<TaylorSeries<8>, 2>& expansion) const {
        const auto& [a, b, c, d] = values;
        std::array<Scalar, 2> result;
        for (unsigned i = 0; i < result.size(); ++i) {
            const double error = (error_factor * Abs(expansion[i].coefficient[8])).hi;
            result[i] = Scalar(width) *
                        ((a[i] + b[i]) * Scalar(far_weight) + (c[i] + d[i]) * Scalar(near_weight));
            const Range remainder(-error, error);
            if constexpr (std::is_same_v<Scalar, PupilAffine>)
                result[i].remainder = result[i].remainder + remainder;
            else
                result[i] = result[i] + remainder;
        }
        return result;
    }
};

template <typename Scalar = Range, typename Function>
std::array<Scalar, 2> PhaseGaussPanel(Range left, Range right, const Function& integrand) {
    const auto rule = PhaseGaussRule::ForPanel(left, right);
    const auto& [a, b, c, d] = rule.nodes;
    const std::array values{integrand(Scalar(a)), integrand(Scalar(b)), integrand(Scalar(c)),
                            integrand(Scalar(d))};
    const auto expansion = integrand(TaylorSeries<8>::Variable(left.lo, right.hi));
    return rule.Integrate(values, expansion);
}

struct FiniteRadialPhase {
    Range leading, drag_at_turn, time_residual, spin_residual;
};

inline Range LogBounds(Range value) {
    if (!value.Finite() || !(value.lo > 0.0)) return InvalidRange();
    return Range(LogPoint(value.lo).lo, LogPoint(value.hi).hi);
}

inline std::optional<FiniteRadialPhase> EvaluateFiniteRadialPhase(double mass, double spin,
                                                                  Range centre, Range scale,
                                                                  Range start) {
    using kerr_infinity_detail::EvaluateRadial;
    using kerr_infinity_detail::RadialCoefficients;
    if (!RoundingEnvironment()) return {};
    const auto roots = EncloseScaledTurningPair(mass, spin, centre, scale);
    const auto inv = InvertStationaryChart(mass, spin, {centre, Range(0.0) - Square(scale)});
    if (!roots || !inv) return {};
    const Range outer = centre - scale * roots->turn_offset;
    const Range inner = centre + scale * roots->inner_offset;
    const Range gd = scale * roots->gap_over_s;
    const Range gap(std::max(0.0, gd.lo), gd.hi);
    const auto c = RadialCoefficients(mass, spin, Range(1.0), inv->lambda, inv->normalized_carter);
    const std::array cofactor{Range(1.0) / (inner * outer), c[3] + (inner + outer) * c[4], c[4]};
    const Range gt = sqrt(EvaluateRadial(cofactor, outer));
    const Range a(spin), a2 = Square(a), two_m(2.0 * mass), d1 = a * two_m,
                         d2 = Range(0.0) - a2 * inv->lambda;
    const Range dt = outer * (d1 + outer * d2) / (Range(1.0) + outer * (a2 * outer - two_m));
    const Range leading = Range(1.0) / gt;
    if (!dt.Finite() || !leading.Finite()) return {};
    const auto divided = [&](auto q2) {
        using N = decltype(q2);
        const N u = N(outer) - q2, sum = u + N(outer);
        const N g = sqrt((N(cofactor[2]) * u + N(cofactor[1])) * u + N(cofactor[0]));
        const N d = N(1.0) + u * (N(a2) * u - N(two_m));
        return std::array{
            (N(cofactor[1]) + N(cofactor[2]) * sum) / (g * N(gt) * (g + N(gt))),
            (N(dt) * (N(a2) * sum - N(two_m)) - N(d1) - N(d2) * sum) / (g * d),
        };
    };
    Range time{}, azimuth{};
    for (Range end : {start, Range(0.0)}) {
        const Range span = outer - end, highest = sqrt(span);
        const Range log_edge =
            LogBounds(highest + sqrt(span + gap)) - Range(.5) * LogBounds(roots->gap_over_s);
        time = time + Range(2.0) * leading * log_edge;
        if (!highest.Finite() || !time.Finite()) return {};
        // Bound the weight integral of 2 q²/sqrt(q²+gap) below cut.
        // Replacing the denominator by its extrema gives bounds from the
        // integral of 2 q². The zero-gap integral gives another upper bound.
        constexpr double cut = 0x1p-7;
        const Range cut2(cut * cut);
        const auto cubic = Range(2.0) * Range(cut) * cut2 / Range(3.0);
        const auto lower = cubic / sqrt(cut2 + Range(gap.hi));
        const auto upper = gap.lo > 0.0 ? cubic / sqrt(Range(gap.lo)) : cut2;
        const Range weight(lower.lo, std::min(upper.hi, cut2.hi));
        const auto near_weight = weight.Finite() ? weight : Range(0.0, cut2.hi);
        const auto near = divided(Range(0.0, cut2.hi));
        time = time + near_weight * near[0];
        azimuth = azimuth + near_weight * near[1];
        if (highest.lo < cut) return {};
        double left = cut;
        while (left < highest.lo) {
            const double base = std::scalbn(1.0, std::ilogb(left));
            const double stop = std::min(2.0 * base, highest.lo);
            const auto integrand = [&](auto x) {
                using N = decltype(x);
                const N x2 = x * x;
                const N ds = N(2.0 * base * base) * x2 / sqrt(x2 + N(gap / Range(base * base)));
                const auto f = divided(N(base * base) * x2);
                return std::array{ds * f[0], ds * f[1]};
            };
            constexpr unsigned subdivisions = 8;
            const Range first(left / base), last(stop / base);
            const Range stride = (last - first) / Range(subdivisions);
            for (unsigned i = 0; i < subdivisions; ++i) {
                const auto result = PhaseGaussPanel(first + Range(i) * stride,
                                                    first + Range(i + 1) * stride, integrand);
                time = time + result[0];
                azimuth = azimuth + result[1];
            }
            left = stop;
        }
        const Range far(highest.lo, highest.hi);
        const auto end_density = divided(Square(far));
        const Range missed = Range(0.0, (Range(highest.hi) - Range(highest.lo)).hi > 0.0
                                            ? (Range(highest.hi) - Range(highest.lo)).hi
                                            : 0.0);
        const Range factor = Range(2.0) * far * missed;
        time = time + factor * end_density[0];
        azimuth = azimuth + factor * end_density[1];
    }
    if (!time.Finite() || !azimuth.Finite()) return {};
    return FiniteRadialPhase{leading, dt, time, azimuth};
}

}  // namespace sirius::core::relativity::finite_tail_detail
