#pragma once

#include "sirius/core/metrics/kerr_schild_family.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

namespace sirius::core::relativity {

enum class KerrDiskTime { Retarded, Stationary };

// Image-only vacuum Kerr transport. A sky event carries the spatial endpoint
// and tangent. Disk and Object carry ingoing emission time. StationaryDisk
// uses the reference slice t=0 and cannot supply a timed emission event.
struct KerrImageEvent {
    enum class Kind { Capture, Disk, Sky, StationaryDisk, Object };
    Kind kind = Kind::Capture;
    Vec4 position{}, tangent{};
};

// Why an empty result was returned. A caller whose fallback cannot draw
// everything in the scene must report the reason instead of falling back.
enum class KerrImageDecline {
    None,
    Launch,            // Parameters or launch state outside this transport.
    DiskExtent,        // The disk leaves the exterior or reaches the sky sphere.
    DiskPlane,         // Coplanar ray, or a crossing on an exact disk edge.
    Accuracy,          // A step or the step budget missed its error bound.
    Volume,            // The volume visitor stopped the trace.
    ObjectExtent,      // Objects do not fit this spin or the sky sphere.
    ObjectSearch,      // An object could be neither hit nor excluded.
    ObserverInObject,  // The ray starts inside an opaque object.
};

[[nodiscard]] constexpr const char* KerrImageDeclineName(KerrImageDecline reason) {
    switch (reason) {
        case KerrImageDecline::None:
            return "none";
        case KerrImageDecline::Launch:
            return "unsupported launch or parameters";
        case KerrImageDecline::DiskExtent:
            return "disk extent outside the image domain";
        case KerrImageDecline::DiskPlane:
            return "ray in the disk plane or on a disk edge";
        case KerrImageDecline::Accuracy:
            return "transport accuracy or step budget";
        case KerrImageDecline::Volume:
            return "volume integration declined";
        case KerrImageDecline::ObjectExtent:
            return "object extent outside the image domain";
        case KerrImageDecline::ObjectSearch:
            return "object intersection unresolved";
        case KerrImageDecline::ObserverInObject:
            return "observer inside an object";
    }
    return "unknown";
}

// First opaque contact on one accepted segment, as a fraction of its step.
struct KerrOcclusion {
    enum class Kind { Clear, Opaque, Decline };
    Kind kind = Kind::Clear;
    double fraction = 0;
};

namespace kerr_image_detail {
using Vector = std::array<double, 3>;
inline double Dot(Vector a, Vector b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// M = 1, signed Killing energy E = -1. u = 1/r, w = -du/dchi.
// The angular unit vector n and its derivative v live in a frame
// rotated by twist about Z, removing the radial part of frame dragging.
// This representation is regular across polar and radial turns.
struct State {
    double u, w;
    Vector n, v;
    double twist = 0, time = 0;
};
struct Constants {
    double a, L, K, B, c2, c4;
    double Radial(double u) const { return 1 + u * u * (c2 + u * (2 * K + c4 * u)); }
    double Delta(double u) const { return 1 + u * (a * a * u - 2); }
    double P(double u) const { return -1 - a * (a + L) * u * u; }
    bool Consistent(const State& s) const {
        return std::abs(Dot(s.n, s.n) - 1) < 2e-10 &&
               std::abs(Dot(s.n, s.v)) < 2e-10 * (1 + std::abs(L)) &&
               std::abs(Dot(s.v, s.v) - B - a * a * s.n[2] * s.n[2]) < 2e-10 * (1 + std::abs(B)) &&
               std::abs(s.n[0] * s.v[1] - s.n[1] * s.v[0] - L) < 2e-10 * (1 + std::abs(L)) &&
               std::abs(s.w * s.w - Radial(s.u)) < 2e-10;
    }
    // Once inside the disk cavity an inward ray can only be declared
    // dark if the radial quartic stays positive all the way to r+.
    bool Plunges(double u, double horizon) const {
        if (!(Radial(u) > 1e-8 && Radial(horizon) > 1e-8)) return false;
        // H'(u)/(2u) = c2 + 3 K u + 2 c4 u².
        // For K = 0 the quartic is quadratic in u². A convex interior
        // minimum is the only possible obstruction between the endpoints.
        if (K == 0) {
            if (c4 <= 0) return true;
            const double vertex = -c2 / (2 * c4);
            return vertex <= u * u || vertex >= horizon * horizon ||
                   Radial(std::sqrt(vertex)) > 1e-8;
        }
        const double d = 9 * K * K - 8 * c4 * c2;
        if (d < 0) return true;
        const double q = -.5 * (3 * K + std::sqrt(d));
        if (!(q < 0)) return false;
        const auto ok = [&](double x) { return x < u || x > horizon || Radial(x) > 1e-8; };
        return ok(c2 / q) && (c4 == 0 || ok(q / (2 * c4)));
    }
};

constexpr int order = 18;
using Series = std::array<double, order + 1>;
// The series order is fixed. Give each convolution a constant extent so
// compilers can schedule its products without changing the summation order.
template <class Function, int... I>
inline void ForCoefficients(const Function& coefficient, std::integer_sequence<int, I...>) {
    (coefficient.template operator()<I>(), ...);
}
template <int k>
inline double Product(const Series& a, const Series& b) {
    double sum = 0;
    for (int i = 0; i <= k; ++i) sum += a[i] * b[k - i];
    return sum;
}
inline double Value(const Series& a, double x) {
    double sum = a[order];
    for (int k = order - 1; k >= 0; --k) sum = sum * x + a[k];
    return sum;
}
inline double Derivative(const Series& a, double x) {
    double sum = order * a[order];
    for (int k = order - 1; k >= 1; --k) sum = sum * x + k * a[k];
    return sum;
}

// Enclose a dense coordinate on a non-negative subinterval by interval
// Horner evaluation. Pad for roundoff and the accepted Taylor tail.
inline std::array<double, 2> Bounds(const Series& p, double lo, double hi) {
    double low = p[order], high = low;
    for (int i = order - 1; i >= 0; --i) {
        low = p[i] + low * (low < 0 ? hi : lo);
        high = p[i] + high * (high < 0 ? lo : hi);
    }
    return {low - 1e-12, high + 1e-12};
}

// Dense Taylor coefficients on the proposed step, including its powers
// of h. The radial and angular accelerations are polynomial in u and n.
struct Segment {
    Series u{}, x{}, y{}, z{}, twist{}, time{};
    double h;
    // Sign of the radial velocity at the start of a timed segment.
    // Zero leaves sky, stationary disks and volume integration clock-free.
    int branch = 0;
    double initial_w = 0;
    double PhysicalTime(double integral, double inv_r, double velocity) const {
        if (!branch) return integral;
        // A proposed step can extend beyond the sky through u=0. Only
        // positive-u disk crossings and interior endpoints consume time.
        if (!(inv_r > 0)) return std::numeric_limits<double>::quiet_NaN();
        double change = initial_w / u[0] - velocity / inv_r;
        if (branch < 0) change -= 4 * std::log(inv_r / u[0]);
        return integral + change;
    }
    bool Prepare(const State& s, const Constants& c, double step, bool clock) {
        h = step;
        initial_w = s.w;
        branch = clock ? (s.w < 0 ? -1 : 1) : 0;
        u[0] = s.u;
        u[1] = -s.w * h;
        x[0] = s.n[0];
        y[0] = s.n[1];
        z[0] = s.n[2];
        x[1] = s.v[0] * h;
        y[1] = s.v[1] * h;
        z[1] = s.v[2] * h;
        // Each recurrence reads only its already-computed prefix.
        Series square, cube, latitude, force, delta, ratio, radial, quotient;
        constexpr std::make_integer_sequence<int, order> indices{};
        const double aa = c.a * c.a;
        const auto position = [&]<int i>() {
            square[i] = Product<i>(u, u);
            latitude[i] = Product<i>(z, z);
            force[i] = -2 * aa * latitude[i] - (i == 0 ? c.B : 0.);
            if constexpr (i < order - 1) {
                const double f = h * h / ((i + 1) * (i + 2));
                cube[i] = Product<i>(square, u);
                u[i + 2] = f * (c.c2 * u[i] + 3 * c.K * square[i] + 2 * c.c4 * cube[i]);
                x[i + 2] = f * Product<i>(force, x);
                y[i + 2] = f * Product<i>(force, y);
                z[i + 2] = f * (Product<i>(force, z) + aa * z[i]);
            }
        };
        ForCoefficients(position, indices);
        // F=(P+w)/Delta in ingoing KS coordinates. twist'=a(F+1),
        // t'=-1/u²-a² n_z²+2F/u. Remove the poles at u=0 analytically:
        // (w/u)' = 1/u² - K u - c4 u². For d = branch, define
        // Q = (d w - 1)/u = u(c2 + 2 K u + c4 u²)/(1 + d w).
        // Then (w-1)/u = Q - (1-d)(log u)' and
        // F/u = (w-1)/u + (2-a²u)F - a(a+L)u.
        // Only the smooth remainder needs Taylor coefficients.
        twist[0] = s.twist;
        time[0] = s.time;
        const auto transport = [&]<int i>() {
            delta[i] = (i == 0 ? 1. : 0.) - 2 * u[i] + aa * square[i];
            const double w = -(i + 1) * u[i + 1] / h;
            double p = -(i == 0 ? 1. : 0.) - c.a * (c.a + c.L) * square[i] + w;
            for (int j = 1; j <= i; ++j) p -= delta[j] * ratio[i - j];
            ratio[i] = p / delta[0];
            twist[i + 1] = h * c.a * (ratio[i] + (i == 0 ? 1. : 0.)) / (i + 1);
            time[i + 1] = 0;
            if (clock) {
                if constexpr (i == order - 1) cube[i] = Product<i>(square, u);
                radial[i] = branch * w;
                double q = c.c2 * u[i] + 2 * c.K * square[i] + c.c4 * cube[i];
                for (int j = 1; j <= i; ++j) q -= radial[j] * quotient[i - j];
                quotient[i] = q / (1 + radial[0]);
                const double rate = 2 * quotient[i] + 4 * ratio[i] - 2 * aa * Product<i>(u, ratio) -
                                    (c.K + 2 * c.a * (c.a + c.L)) * u[i] - c.c4 * square[i] -
                                    aa * latitude[i];
                time[i + 1] = h * rate / (i + 1);
            }
        };
        ForCoefficients(transport, indices);
        return Error().Accurate();
    }

    struct Tails {
        double spatial, temporal, clock_limit;
        bool Accurate() const { return spatial < 2e-14 && temporal < clock_limit; }
    };

    Tails Error() const {
        const auto tail = [](const Series& p) {
            return std::abs(p[order]) + std::abs(p[order - 1]);
        };
        return {tail(x) + tail(y) + tail(z) + tail(u) + tail(twist), tail(time),
                1e-12 * (1 + std::abs(time[1]))};
    }

    // For a step reduced by f in (0,1), both tail terms fall by at
    // least f^(order-1). The clock tolerance shrinks by at most one
    // additional power. Round the error ratio up to a power of two
    // and recheck the scaled series before using it.
    bool FitStep(const State& s, const Constants& c, bool clock) {
        const auto error = Error();
        const double ratio = std::max(error.spatial / 2e-14, error.temporal / error.clock_limit);
        if (!std::isfinite(ratio) || !std::isfinite(error.temporal) || !(ratio >= 1))
            return Retry(s, c, clock);
        int exponent;
        std::frexp(ratio, &exponent);
        // A larger overrun may reflect a singular trial. Use the
        // original binary retry path outside the tabulated range.
        constexpr int bins = order - 2;
        if (exponent > bins) return Retry(s, c, clock);
        static const auto factors = [] {
            std::array<Series, bins> table{};
            for (int i = 0; i < bins; ++i) table[i] = Powers(std::exp2(-double(i + 1) / bins));
            return table;
        }();
        return Rescale(factors[exponent - 1]);
    }

    static constexpr Series Powers(double factor) {
        Series values{};
        values[0] = 1;
        for (int i = 1; i <= order; ++i) values[i] = factor * values[i - 1];
        return values;
    }

    bool Retry(const State& s, const Constants& c, bool clock) {
        if (!std::isfinite(std::abs(u[order]) + std::abs(x[order]) + std::abs(y[order]) +
                           std::abs(z[order]) + std::abs(twist[order]) + std::abs(time[order])))
            return Prepare(s, c, h * .5, clock);
        static constexpr auto halves = Powers(.5);
        return Rescale(halves);
    }

    // Every coefficient of degree i is homogeneous in h^i, including
    // twist and the regular part of the clock.
    bool Rescale(const Series& factors) {
        h *= factors[1];
        for (int i = 1; i <= order; ++i) {
            const double scale = factors[i];
            u[i] *= scale;
            x[i] *= scale;
            y[i] *= scale;
            z[i] *= scale;
            twist[i] *= scale;
            time[i] *= scale;
        }
        return Error().Accurate();
    }

    State At(double f) const {
        const double inv_r = Value(u, f), w = -Derivative(u, f) / h;
        return {inv_r,
                w,
                {Value(x, f), Value(y, f), Value(z, f)},
                {Derivative(x, f) / h, Derivative(y, f) / h, Derivative(z, f) / h},
                Value(twist, f),
                PhysicalTime(Value(time, f), inv_r, w)};
    }
    // Every accepted step needs the endpoint. At f = 1 the Horner
    // multiplications are identities. Accumulate all channels together
    // in the same descending order as At, including the derivatives.
    State End() const {
        State end{u[order],
                  order * u[order],
                  {x[order], y[order], z[order]},
                  {order * x[order], order * y[order], order * z[order]},
                  twist[order],
                  time[order]};
        for (int i = order - 1; i >= 1; --i) {
            end.u += u[i];
            end.w += i * u[i];
            end.n[0] += x[i];
            end.n[1] += y[i];
            end.n[2] += z[i];
            end.v[0] += i * x[i];
            end.v[1] += i * y[i];
            end.v[2] += i * z[i];
            end.twist += twist[i];
            end.time += time[i];
        }
        end.u += u[0];
        end.w = -end.w / h;
        end.n[0] += x[0];
        end.n[1] += y[0];
        end.n[2] += z[0];
        for (auto& velocity : end.v) velocity /= h;
        end.twist += twist[0];
        end.time += time[0];
        end.time = PhysicalTime(end.time, end.u, end.w);
        return end;
    }
    // The caller brackets a single crossing. Keep the same dyadic grid
    // as 52 bisections, even when a secant estimate lands on a zero.
    template <class Function>
    static double Root(Function fn, double first, double last) {
        constexpr double scale = 0x1p52;
        double lo = 0, hi = scale;
        const bool sign = first < 0;
        double previous = lo, current = hi;
        for (int i = 0; i < 8 && hi - lo > 1; ++i) {
            if (first == last) break;
            const double estimate = current - last * (current - previous) / (last - first);
            if (!(estimate >= lo && estimate <= hi)) break;
            // On stagnation inspect the adjacent grid point inside the bracket.
            const double probe = std::clamp(std::floor(estimate + .5), lo + 1, hi - 1);
            previous = current;
            current = probe;
            first = last;
            last = fn(probe / scale);
            if ((last < 0) == sign)
                lo = probe;
            else
                hi = probe;
        }
        while (hi - lo > 1) {
            const double mid = std::floor((lo + hi) * .5);
            if ((fn(mid / scale) < 0) == sign)
                lo = mid;
            else
                hi = mid;
        }
        return (lo + hi) / (2 * scale);
    }
};

inline std::optional<KerrImageEvent> Endpoint(const State& s, const Constants& c, double mass,
                                              double frequency, double start_time,
                                              KerrImageEvent::Kind kind) {
    const double u = s.u, a = c.a;
    if (!(u > 0 && c.Delta(u) > 0 && c.Consistent(s))) return {};
    const double F = (c.P(u) + s.w) / c.Delta(u);
    const double twist_rate = a * (F + 1);
    const double cs = std::cos(s.twist), sn = std::sin(s.twist);
    const auto rotate = [&](Vector v) {
        return Vector{cs * v[0] - sn * v[1], sn * v[0] + cs * v[1], v[2]};
    };
    const auto n = rotate(s.n);
    auto v = rotate(s.v);
    v[0] -= twist_rate * n[1];
    v[1] += twist_rate * n[0];
    const double sigma = 1 + a * a * u * u * n[2] * n[2];
    KerrImageEvent event;
    event.kind = kind;
    const bool timed = kind == KerrImageEvent::Kind::Disk || kind == KerrImageEvent::Kind::Object;
    event.position(0) = timed ? start_time + mass * s.time : 0;
    event.tangent(0) = frequency * (-1 + 2 * u * F / sigma);
    for (int i = 0; i < 3; ++i) {
        const double jn = i == 0 ? -n[1] : i == 1 ? n[0] : 0;
        const double jv = i == 0 ? -v[1] : i == 1 ? v[0] : 0;
        event.position(i + 1) = mass * (n[i] / u + a * jn);
        event.tangent(i + 1) = frequency * (s.w * n[i] + u * v[i] + a * u * u * jv) / sigma;
    }
    if (kind == KerrImageEvent::Kind::Disk || kind == KerrImageEvent::Kind::StationaryDisk)
        event.position(3) = 0;
    if (!(event.tangent(0) < 0 && std::isfinite(event.position(0)))) return {};
    return event;
}
}  // namespace kerr_image_detail

// A pointer to opaque objects outside the horizon. Radii are Boyer-Lindquist,
// in units of M, and bound every object at all times. Supports receives the
// signed a/M and the sky radius/M. Visit receives timed segments
// in observer-to-source order and searches [0, end] of each.
template <class T>
concept KerrOccluder = requires(T objects, const kerr_image_detail::Segment& segment, double x) {
    { objects->Supports(x, x) } -> std::same_as<bool>;
    { objects->MinimumRadius() } -> std::convertible_to<double>;
    { objects->MaximumRadius() } -> std::convertible_to<double>;
    { objects->Visit(segment, x, x, x) } -> std::same_as<KerrOcclusion>;
};

// Only uncharged Kerr, a past null launch with positive camera frequency,
// and a finite, distant Cartesian sky. An empty result requests full tracing.
// A volume visitor consumes accepted intervals in observer-to-source
// order. Its accumulated state must be discarded if the trace declines.
// An occluder adds opaque objects. The nearest of object, thin disk and sky
// ends the ray, and a volume is integrated only up to it. Objects need the
// emission clock for either disk timing. Without one the code is compiled out.
template <class Visitor = std::nullptr_t, class Occluder = std::nullptr_t>
    requires(std::is_same_v<Occluder, std::nullptr_t> || KerrOccluder<Occluder>)
[[nodiscard]] inline std::optional<KerrImageEvent> KerrFiniteImage(
    const Vec4& position, const Vec4& tangent, double mass, double spin, double boundary,
    double inner = 0, double outer = 0, Visitor visit = nullptr,
    KerrDiskTime timing = KerrDiskTime::Retarded, Occluder occluder = nullptr,
    KerrImageDecline* decline = nullptr) {
    using namespace kerr_image_detail;
    using Kind = KerrImageEvent::Kind;
    if (decline) *decline = KerrImageDecline::None;
    const auto refuse = [&](KerrImageDecline reason) -> std::optional<KerrImageEvent> {
        if (decline) *decline = reason;
        return {};
    };
    const auto finish = [&](const std::optional<KerrImageEvent>& event) {
        return event ? event : refuse(KerrImageDecline::Accuracy);
    };
    if (!(mass > 0 && std::abs(spin) <= .998 && tangent(0) < 0 && std::isfinite(position(0)) &&
          boundary >= 40 * mass && std::isfinite(boundary)))
        return refuse(KerrImageDecline::Launch);
    constexpr bool volume = !std::is_same_v<Visitor, std::nullptr_t>;
    constexpr bool occludes = !std::is_same_v<Occluder, std::nullptr_t>;
    const bool disk = inner > 0 && !volume;
    if constexpr (volume) {
        if (!(inner > 0)) return refuse(KerrImageDecline::DiskExtent);
    }
    const double a = spin, aa = a * a, far = boundary / mass;
    const double horizon = 1 / (1 + std::sqrt(1 - aa));
    // The sky is the Cartesian sphere |x| = boundary, where the equator has
    // |x|² = r² + a². A disk inside it is met before the ray can leave, since
    // an escaping ray moves outwards.
    if (!((inner == 0 && outer == 0) ||
          (inner > mass / horizon && outer > inner && std::hypot(outer, mass * a) < boundary)))
        return refuse(KerrImageDecline::DiskExtent);
    // Capture and the clock must allow for the objects as well as the disk.
    double innermost = inner, outermost = outer;
    if constexpr (occludes) {
        if (occluder == nullptr || !occluder->Supports(a, far))
            return refuse(KerrImageDecline::ObjectExtent);
        const double nearest = mass * occluder->MinimumRadius();
        innermost = inner > 0 ? std::min(inner, nearest) : nearest;
        outermost = std::max(outer, mass * occluder->MaximumRadius());
    }
    Vector x{}, k{};
    for (int i = 0; i < 3; ++i) {
        x[i] = position(i + 1) / mass;
        k[i] = tangent(i + 1);
    }
    const double d = Dot(x, x) - aa;
    const double r = std::sqrt(.5 * (d + std::hypot(d, 2 * a * x[2])));
    if (!(r > 2.1 && r < .95 * far)) return refuse(KerrImageDecline::Launch);
    const double den = r * r + aa;
    const Vector n{(r * x[0] + a * x[1]) / den, (r * x[1] - a * x[0]) / den, x[2] / r};
    const double sigma = r * r + aa * n[2] * n[2];
    const double ell = tangent(0) + Dot(n, k);
    const double shift = 2 * r * ell / sigma;
    const double frequency = -tangent(0) + shift;
    if (!(frequency > 0 && std::abs(Dot(k, k) - tangent(0) * tangent(0) + shift * ell) <
                               1e-11 * tangent(0) * tangent(0)))
        return refuse(KerrImageDecline::Launch);
    Vector p;
    for (int i = 0; i < 3; ++i) p[i] = (k[i] + shift * n[i]) / frequency;
    Vector v{r * p[0] + a * p[1], r * p[1] - a * p[0], r * p[2]};
    const double radial = Dot(v, n);
    for (int i = 0; i < 3; ++i) v[i] -= radial * n[i];
    const double w = (r * Dot(x, k) + aa * n[2] * k[2]) / (r * r * frequency);
    const double L = n[0] * v[1] - n[1] * v[0];
    const double B = Dot(v, v) - aa * n[2] * n[2];
    const double K = B + 2 * a * L + aa;
    const Constants c{a, L, K, B, aa - B, aa * ((a + L) * (a + L) - K)};
    State s{1 / r, w, n, v};
    if (!(K >= 0 && c.Consistent(s))) return refuse(KerrImageDecline::Launch);
    const double rate = std::max(3., std::sqrt(std::abs(B) + 2 * aa));
    if (disk && std::hypot(n[2], v[2] / rate) < 1e-10) return refuse(KerrImageDecline::DiskPlane);
    if (disk && std::abs(position(3)) < 1e-13 && r * mass >= inner && r * mass <= outer)
        return refuse(KerrImageDecline::DiskPlane);
    Segment segment;
    const auto sky = [&](double u, double z) {
        return u * std::sqrt(far * far - aa * (1 - z * z)) - 1;
    };
    for (int step = 0; step < 256; ++step) {
        if (s.w < 0 && (innermost == 0 || s.u > mass / innermost) && c.P(horizon) < 0 &&
            c.P(s.u) < 0 && c.Plunges(s.u, horizon))
            return KerrImageEvent{};
        // z'' = (a²-B-2a²z²)z bounds successive zeros at least pi/rate
        // apart. Keep each step well below that spacing.
        // Volume quadrature uses the accepted segments as integration
        // cells. Preserve its existing mesh and binary retries.
        double h = (volume ? .45 : .6) / rate;
        const bool clock = (occludes || (disk && timing == KerrDiskTime::Retarded)) &&
                           !(s.w > 0 && s.u < mass / outermost && s.u < .04);
        if (s.w < 0) h = std::min(h, .45 * (horizon - s.u));
        if (!(h > 0)) return refuse(KerrImageDecline::Accuracy);
        State next{};
        bool accurate = segment.Prepare(s, c, h, clock);
        if constexpr (!volume) {
            if (!accurate) accurate = segment.FitStep(s, c, clock);
        }
        for (int attempt = 1;; ++attempt) {
            if (accurate) {
                next = segment.End();
                if (next.u < horizon && c.Consistent(next)) break;
            }
            if (attempt == 10) return refuse(KerrImageDecline::Accuracy);
            accurate = segment.Retry(s, c, clock);
        }
        const auto leave = [&](double sky_end) {
            return Segment::Root(
                [&](double t) { return sky(Value(segment.u, t), Value(segment.z, t)); },
                sky(s.u, s.n[2]), sky_end);
        };
        // Once the clock stops the ray is beyond every object, moving out.
        KerrOcclusion contact;
        if constexpr (occludes) {
            if (clock) {
                const double sky_end = sky(next.u, next.n[2]);
                contact =
                    occluder->Visit(segment, sky_end <= 0 ? leave(sky_end) : 1., frequency, L);
                if (contact.kind == KerrOcclusion::Kind::Decline)
                    return refuse(KerrImageDecline::ObjectSearch);
                if (contact.kind == KerrOcclusion::Kind::Opaque && step == 0 &&
                    contact.fraction == 0)
                    return refuse(KerrImageDecline::ObserverInObject);
            }
        }
        const auto hidden = [&](double f) {
            return occludes && contact.kind == KerrOcclusion::Kind::Opaque && contact.fraction <= f;
        };
        if (disk && s.n[2] != 0 && (next.n[2] == 0 || (s.n[2] < 0) != (next.n[2] < 0))) {
            const double f =
                Segment::Root([&](double t) { return Value(segment.z, t); }, s.n[2], next.n[2]);
            const auto crossing = segment.At(f);
            if (crossing.u > 0 && !hidden(f)) {
                const double radius = mass / crossing.u;
                if (std::min(std::abs(radius - inner), std::abs(radius - outer)) < 1e-8 * mass)
                    return refuse(KerrImageDecline::DiskPlane);
                if (radius >= inner && radius <= outer) {
                    if (timing == KerrDiskTime::Stationary)
                        return finish(
                            Endpoint(crossing, c, mass, frequency, 0, Kind::StationaryDisk));
                    if (!clock || !(crossing.time <= 0)) return refuse(KerrImageDecline::Accuracy);
                    return finish(Endpoint(crossing, c, mass, frequency, position(0), Kind::Disk));
                }
            }
        }
        if constexpr (occludes) {
            if (contact.kind == KerrOcclusion::Kind::Opaque) {
                if constexpr (volume) {
                    if (!visit(segment, contact.fraction, frequency, L))
                        return refuse(KerrImageDecline::Volume);
                }
                return finish(Endpoint(segment.At(contact.fraction), c, mass, frequency,
                                       position(0), Kind::Object));
            }
        }
        const double sky_end = sky(next.u, next.n[2]);
        const bool escaped = sky_end <= 0;
        const double end = escaped ? leave(sky_end) : 1.;
        if constexpr (volume) {
            if (!visit(segment, end, frequency, L)) return refuse(KerrImageDecline::Volume);
        }
        if (escaped) {
            const auto hit = segment.At(end);
            if (!(hit.w > 0)) return refuse(KerrImageDecline::Accuracy);
            return finish(Endpoint(hit, c, mass, frequency, position(0), Kind::Sky));
        }
        s = next;
    }
    return refuse(KerrImageDecline::Accuracy);
}

}  // namespace sirius::core::relativity
