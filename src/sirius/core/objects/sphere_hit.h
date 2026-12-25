#pragma once

// First contact of a Kerr image ray with orbiting spheres, on the dense Taylor
// segments of KerrFiniteImage. The segment's own clock supplies the emission
// time, so light travel time and the motion of the body are both included.

#include "sirius/core/kerr_image.h"
#include "sirius/core/objects/orbiting_sphere.h"
#include "sirius/core/relativistic_transfer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>

namespace sirius::core::objects {

// Everything a shader needs at the visible surface point. A camera of unit
// frequency is assumed, as PastDirectedCameraRay and LaunchCameraRay supply.
struct ObjectHit {
    std::size_t object;  // Index in the list given to the probe.
    double fraction;     // Position within the segment.
    double time;         // Absolute ingoing Kerr-Schild emission time, in M.
    double radius;       // Boyer-Lindquist r of the point, in M.
    double cos_theta;
    Vector normal;  // Rest frame: radially outwards, along the orbit, north.
    SurfaceCoordinates surface;
    double cos_view;  // Emission angle from the normal, in the rest frame.
    // Observed over emitted frequency, with the surface rotation included.
    double g;
};

namespace detail {

using relativity::kerr_image_detail::Segment;
using relativity::kerr_image_detail::Series;

// Interval arithmetic for one derivative test. Its margin is far above
// rounding, so the ends are not rounded outwards.
struct Interval {
    double lo = 0, hi = 0;
};
inline Interval operator+(Interval a, Interval b) { return {a.lo + b.lo, a.hi + b.hi}; }
inline Interval operator-(Interval a, Interval b) { return {a.lo - b.hi, a.hi - b.lo}; }
inline Interval operator*(double s, Interval a) {
    return s < 0 ? Interval{s * a.hi, s * a.lo} : Interval{s * a.lo, s * a.hi};
}
inline Interval operator*(Interval a, Interval b) {
    const auto [lo, hi] = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
    return {lo, hi};
}
inline double Magnitude(Interval a) { return std::max(std::abs(a.lo), std::abs(a.hi)); }
inline double Square(double a) { return a * a; }
inline Interval Square(Interval a) {
    const double most = Magnitude(a);
    const double least = a.lo <= 0 && a.hi >= 0 ? 0 : std::min(std::abs(a.lo), std::abs(a.hi));
    return {least * least, most * most};
}
inline double Reciprocal(double a) { return 1 / a; }
inline Interval Reciprocal(Interval a) { return {1 / a.hi, 1 / a.lo}; }  // For a.lo > 0.

// Series coefficients of a coordinate and its derivatives in the step fraction.
template <int kDerivatives>
struct Derivatives {
    std::array<Series, kDerivatives + 1> order{};

    explicit Derivatives(const Series& p) {
        order[0] = p;
        for (int d = 1; d <= kDerivatives; ++d)
            for (std::size_t k = 1; k < p.size(); ++k)
                order[d][k - 1] = static_cast<double>(k) * order[d - 1][k];
    }
    double At(int derivative, double f) const {
        return relativity::kerr_image_detail::Value(order[derivative], f);
    }
    Interval At(int derivative, Interval f) const {
        const auto [lo, hi] = relativity::kerr_image_detail::Bounds(order[derivative], f.lo, f.hi);
        return {lo, hi};
    }
};

template <class T>
using Triple = std::array<T, 3>;

// A point, velocity and acceleration with respect to the step fraction.
template <class T>
struct Jet {
    Triple<T> x{}, dx{}, ddx{};
};

// One segment seen from the co-rotating chart of one sphere.
class RelativePath {
  public:
    RelativePath(const Segment& segment, const SphereFrame& frame, double azimuth)
        : segment_(segment),
          frame_(frame),
          azimuth_(azimuth),
          u_(segment.u),
          n_{Derivatives<2>(segment.x), Derivatives<2>(segment.y), Derivatives<2>(segment.z)},
          twist_(segment.twist),
          clock_(segment.time) {}

    struct Place {
        Vector offset;  // From the centre of the sphere.
        double time;    // Relative to the launch.
        double angle;   // Rotation from the angular frame to the chart.
    };

    Place At(double f) const {
        const auto s = segment_.At(f);
        const double a = frame_.Spin();
        const double angle = s.twist - frame_.AngularVelocity() * s.time - azimuth_;
        const Vector q{s.n[0] / s.u - a * s.n[1], s.n[1] / s.u + a * s.n[0], s.n[2] / s.u};
        auto offset = Turn(std::cos(angle), std::sin(angle), q);
        offset[0] -= frame_.CentreDistance();
        return {offset, s.time, angle};
    }

    // Rest-frame position, velocity and acceleration at one fraction.
    Jet<double> Rest(double f) const {
        const auto place = At(f);
        const auto motion = Motion(f);
        const double cs = std::cos(place.angle), sn = std::sin(place.angle);
        return Lift(place.offset, Turn(cs, sn, motion.velocity), Turn(cs, sn, motion.acceleration));
    }

    // Prove that |X|^2 is strictly convex in the fraction on an interval, and
    // that the interval lies where the rest-frame map does not fold.
    bool Convex(double lo, double hi) const {
        const Interval f{lo, hi};
        if (!(u_.At(0, f).lo > 0)) return false;
        const auto motion = Motion(f);
        const double middle = .5 * (lo + hi), half = .5 * (hi - lo);
        const auto place = At(middle);
        // Mean-value enclosures about the midpoint.
        const double swing = half * Magnitude(motion.angular_velocity);
        const auto around = [](double value, double spread) {
            return Interval{value - spread, value + spread};
        };
        const Interval cs = around(std::cos(place.angle), swing);
        const Interval sn = around(std::sin(place.angle), swing);
        const auto velocity = Turn(cs, sn, motion.velocity);
        Triple<Interval> offset;
        double extent = 0;
        for (int i = 0; i < 3; ++i) {
            offset[i] = around(place.offset[i], half * Magnitude(velocity[i]));
            extent += Square(Magnitude(offset[i]));
        }
        if (!(extent < Square(frame_.MapRange()))) return false;
        const auto rest = Lift(offset, velocity, Turn(cs, sn, motion.acceleration));
        Interval speed, bend;
        for (int i = 0; i < 3; ++i) {
            speed = speed + Square(rest.dx[i]);
            bend = bend + rest.x[i] * rest.ddx[i];
        }
        return (speed + bend).lo > 1e-3 * speed.hi;
    }

  private:
    template <class T>
    struct Kinematics {
        Triple<T> velocity{}, acceleration{};
        T angular_velocity{};
    };

    template <class T>
    static Triple<T> Turn(T cs, T sn, const Triple<T>& v) {
        return {cs * v[0] - sn * v[1], sn * v[0] + cs * v[1], v[2]};
    }

    // Derivatives of the co-rotating position before the final rotation. With
    // q = n / u + a z x n and theta = twist - Omega t they are
    //   q' + theta' z x q  and  q'' + 2 theta' z x q' + theta'' z x q - theta'^2 q_perp.
    template <class T>
    Kinematics<T> Motion(T f) const {
        const double a = frame_.Spin(), omega = frame_.AngularVelocity();
        const T r = Reciprocal(u_.At(0, f));
        const T p = u_.At(1, f) * r, q = u_.At(2, f) * r, s = u_.At(3, f) * r;
        const T pp = Square(p), curve = q - pp;
        const std::array<T, 3> radius{r, -1. * (p * r), (2. * pp - q) * r};
        std::array<Triple<T>, 3> x{};
        for (int d = 0; d < 3; ++d) {
            const Triple<T> n{n_[0].At(d, f), n_[1].At(d, f), n_[2].At(d, f)};
            for (int i = 0; i < 3; ++i) {
                // Leibniz rule for n / u.
                x[d][i] = n_[i].At(0, f) * radius[d];
                if (d > 0)
                    x[d][i] = x[d][i] + static_cast<double>(d) * (n_[i].At(1, f) * radius[d - 1]);
                if (d > 1) x[d][i] = x[d][i] + n[i] * radius[0];
            }
            x[d][0] = x[d][0] - a * n[1];
            x[d][1] = x[d][1] + a * n[0];
        }
        // Differentiate Segment::PhysicalTime, using w = -u' / h.
        const double step = 1 / segment_.h, inward = segment_.branch < 0 ? -4. : 0.;
        const T rate = clock_.At(1, f) + step * curve + inward * p;
        const T rate_change =
            clock_.At(2, f) + step * (s - 3. * (p * q) + 2. * (p * pp)) + inward * curve;
        const T turn = twist_.At(1, f) - omega * rate;
        const T turn_change = twist_.At(2, f) - omega * rate_change;
        Kinematics<T> motion;
        motion.angular_velocity = turn;
        motion.velocity = {x[1][0] - turn * x[0][1], x[1][1] + turn * x[0][0], x[1][2]};
        const T centripetal = Square(turn);
        motion.acceleration = {
            x[2][0] - 2. * (turn * x[1][1]) - turn_change * x[0][1] - centripetal * x[0][0],
            x[2][1] + 2. * (turn * x[1][0]) + turn_change * x[0][0] - centripetal * x[0][1],
            x[2][2]};
        return motion;
    }

    // Map a co-rotating offset and its derivatives to the rest frame.
    template <class T>
    Jet<T> Lift(const Triple<T>& x, const Triple<T>& dx, const Triple<T>& ddx) const {
        const auto xx = frame_.Connect(x, x), xv = frame_.Connect(x, dx);
        const auto xa = frame_.Connect(x, ddx), vv = frame_.Connect(dx, dx);
        Jet<T> bent;
        for (int i = 0; i < 3; ++i) {
            bent.x[i] = x[i] + .5 * xx[i];
            bent.dx[i] = dx[i] + xv[i];
            bent.ddx[i] = ddx[i] + xa[i] + vv[i];
        }
        return {frame_.ToRest(bent.x), frame_.ToRest(bent.dx), frame_.ToRest(bent.ddx)};
    }

    const Segment& segment_;
    const SphereFrame& frame_;
    double azimuth_;
    Derivatives<3> u_;
    std::array<Derivatives<2>, 3> n_;
    Derivatives<2> twist_, clock_;
};

// Find the first point of [0, end] on or inside the sphere. An interval is
// discarded only by proof. Either light cannot reach the body and come back in
// the elapsed time, or the squared distance is convex, in which case its single
// minimum decides. A grazing ray therefore cannot slip between samples, and the
// decision is as accurate as the dense path itself. Intervals that satisfy
// neither test are halved, nearest first. Running out of halvings is reported,
// never taken as a miss.
[[nodiscard]] inline relativity::KerrOcclusion FirstContact(const RelativePath& path,
                                                            const SphereFrame& frame, double end) {
    using Kind = relativity::KerrOcclusion::Kind;
    using Place = RelativePath::Place;
    constexpr int kMaximumHalvings = 40;
    // Covers the clock and position error of an accepted step.
    const double slack = 2 * frame.Reach() + 1e-9 * frame.CentreDistance();
    const double limit = frame.Body().radius * frame.Body().radius;
    const auto distance = [](const Place& place) {
        return std::sqrt(Dot(place.offset, place.offset));
    };
    const auto excess = [&](double f) {
        const auto rest = path.Rest(f);
        return Dot(rest.x, rest.x) - limit;
    };
    const auto slope = [&](double f) {
        const auto rest = path.Rest(f);
        return Dot(rest.x, rest.dx);
    };
    const auto solve = [](const auto& fn, double lo, double hi, double first, double last) {
        return lo + (hi - lo) * Segment::Root([&](double t) { return fn(lo + (hi - lo) * t); },
                                              first, last);
    };
    const auto search = [&](const auto& self, double lo, double hi, const Place& first,
                            const Place& last, int halvings) -> relativity::KerrOcclusion {
        if (distance(first) + distance(last) >
            frame.ClosingSpeed() * (first.time - last.time) + slack)
            return {};
        if (path.Convex(lo, hi)) {
            const double start = excess(lo);
            if (start <= 0) return {Kind::Opaque, lo};
            const double falling = slope(lo);
            if (falling >= 0) return {};
            double inside = hi, depth = excess(hi);
            if (depth > 0) {
                const double rising = slope(hi);
                if (rising <= 0) return {};
                inside = solve(slope, lo, hi, falling, rising);
                depth = excess(inside);
                if (depth > 0) return {};
            }
            return {Kind::Opaque, solve(excess, lo, inside, start, depth)};
        }
        if (halvings == 0) return {Kind::Decline, lo};
        const double middle = .5 * (lo + hi);
        const auto centre = path.At(middle);
        const auto nearer = self(self, lo, middle, first, centre, halvings - 1);
        if (nearer.kind != Kind::Clear) return nearer;
        return self(self, middle, hi, centre, last, halvings - 1);
    };
    return search(search, 0, end, path.At(0), path.At(end), kMaximumHalvings);
}

}  // namespace detail

// The opaque objects of one scene, as seen by one ray. Construct one per ray,
// pass its address to KerrFiniteImage as the occluder, and read Hit() when the
// event kind is Object. The frames must outlive the probe.
class ObjectProbe {
  public:
    // The launch time is the absolute ingoing Kerr-Schild time of the camera
    // event in M: the shutter time plus position(0) / mass.
    ObjectProbe(std::span<const SphereFrame> frames, double launch_time)
        : frames_(frames), launch_time_(launch_time) {}

    [[nodiscard]] bool Supports(double spin, double sky_radius) const {
        return !frames_.empty() && std::isfinite(launch_time_) &&
               std::ranges::all_of(frames_, [&](const SphereFrame& frame) {
                   return frame.Spin() == spin &&
                          std::hypot(frame.MaximumRadius(), spin) < sky_radius;
               });
    }
    [[nodiscard]] double MinimumRadius() const {
        return std::ranges::min(frames_, {}, &SphereFrame::MinimumRadius).MinimumRadius();
    }
    [[nodiscard]] double MaximumRadius() const {
        return std::ranges::max(frames_, {}, &SphereFrame::MaximumRadius).MaximumRadius();
    }
    [[nodiscard]] const std::optional<ObjectHit>& Hit() const { return hit_; }

    // The nearest object wins, so each search ends at the last contact found.
    [[nodiscard]] relativity::KerrOcclusion Visit(
        const relativity::kerr_image_detail::Segment& segment, double end, double frequency,
        double angular_momentum) {
        using Kind = relativity::KerrOcclusion::Kind;
        const auto span = relativity::kerr_image_detail::Bounds(segment.u, 0, end);
        relativity::KerrOcclusion nearest;
        std::size_t object = 0;
        for (std::size_t i = 0; i < frames_.size(); ++i) {
            const auto& frame = frames_[i];
            if (span[1] * frame.MaximumRadius() < 1 || span[0] * frame.MinimumRadius() > 1)
                continue;
            const detail::RelativePath path(segment, frame, frame.Azimuth(launch_time_));
            const auto contact = detail::FirstContact(path, frame, end);
            if (contact.kind == Kind::Decline) return contact;
            if (contact.kind == Kind::Clear) continue;
            nearest = contact;
            object = i;
            end = contact.fraction;
        }
        if (nearest.kind == Kind::Opaque &&
            !Record(segment, nearest.fraction, object, frequency, angular_momentum))
            nearest.kind = Kind::Decline;
        return nearest;
    }

  private:
    bool Record(const relativity::kerr_image_detail::Segment& segment, double fraction,
                std::size_t object, double frequency, double angular_momentum) {
        const auto& frame = frames_[object];
        const auto& body = frame.Body();
        const auto state = segment.At(fraction);
        const auto rest =
            detail::RelativePath(segment, frame, frame.Azimuth(launch_time_)).Rest(fraction);
        const double length = std::sqrt(Dot(rest.x, rest.x));
        const double speed = std::sqrt(Dot(rest.dx, rest.dx));
        if (!(length > 0 && speed > 0)) return false;
        ObjectHit hit{};
        hit.object = object;
        hit.fraction = fraction;
        hit.time = launch_time_ + state.time;
        hit.radius = 1 / state.u;
        hit.cos_theta = state.n[2];
        // The past ray enters the body, so light leaves along -dx.
        Vector light;
        for (int i = 0; i < 3; ++i) {
            hit.normal[i] = rest.x[i] / length;
            light[i] = -rest.dx[i] / speed;
        }
        hit.surface = frame.SurfaceAt(hit.normal, hit.time);
        // Rounding at a tangent can leave a tiny negative cosine.
        hit.cos_view = std::max(0., Dot(hit.normal, light));
        // Frequency in the co-rotating frame at the point itself. E and L of the
        // physical photon follow from the past ray (M = 1).
        const auto transfer = relativity::TryKerrStationaryFrameFrequencyTransfer(
            1, frequency, -frequency * angular_momentum, 1, frame.Spin(), hit.radius, hit.cos_theta,
            frame.AngularVelocity());
        if (!transfer) return false;
        // Special relativity for the turning surface, velocity rate * z x X.
        const double turning = body.rotation_rate * body.radius;
        const Vector velocity{-turning * hit.normal[1], turning * hit.normal[0], 0};
        const double lorentz = 1 / std::sqrt(1 - Dot(velocity, velocity));
        hit.g = transfer->g / (lorentz * (1 - Dot(velocity, light)));
        if (!std::isfinite(hit.time) || !(hit.g > 0) || !std::isfinite(hit.g)) return false;
        hit_ = hit;
        return true;
    }

    std::span<const SphereFrame> frames_;
    double launch_time_;
    std::optional<ObjectHit> hit_;
};

static_assert(relativity::KerrOccluder<ObjectProbe*>,
              "KerrFiniteImage must accept a pointer to the object probe");

}  // namespace sirius::core::objects
