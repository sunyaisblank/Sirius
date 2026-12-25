// First contact of Kerr image rays with orbiting spheres. The reference ray is
// a separate RK4 integration of the Kerr-Schild Hamiltonian, which shares no
// equation, chart variable or clock with the Taylor transport under test.

#include "sirius/core/objects/orbiting_sphere.h"
#include "sirius/core/objects/sphere_hit.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace {

using namespace sirius::core;
using objects::ObjectProbe;
using objects::OrbitingSphere;
using objects::SphereFrame;
using objects::Vector;
using relativity::KerrDiskTime;
using relativity::KerrFiniteImage;
using relativity::KerrImageDecline;
using relativity::KerrOcclusion;
using Kind = relativity::KerrImageEvent::Kind;

// --- Independent Kerr-Schild reference, M = 1 --------------------------------

struct Chart {
    double r;
    Vector n;
    double h;
};

Chart ChartAt(const Vector& x, double a) {
    const double d = objects::Dot(x, x) - a * a;
    const double r2 = .5 * (d + std::sqrt(d * d + 4 * a * a * x[2] * x[2]));
    const double r = std::sqrt(r2), scale = 1 / (r2 + a * a);
    return {r,
            {(r * x[0] + a * x[1]) * scale, (r * x[1] - a * x[0]) * scale, x[2] / r},
            2 * r * r2 / (r2 * r2 + a * a * x[2] * x[2])};
}

// t, x, y, z and the covariant momentum of the past ray.
using Phase = std::array<double, 8>;

double Coupling(const Vector& x, const Phase& y, double a) {
    const auto chart = ChartAt(x, a);
    const double along = objects::Dot(chart.n, {y[5], y[6], y[7]}) - y[4];
    return chart.h * along * along;
}

// 2 H = eta^{mu nu} p_mu p_nu - h (l^mu p_mu)^2 with l^mu = (-1, n).
Phase Rate(const Phase& y, double a) {
    const Vector x{y[1], y[2], y[3]};
    const auto chart = ChartAt(x, a);
    const double along = objects::Dot(chart.n, {y[5], y[6], y[7]}) - y[4];
    Phase rate{};
    rate[0] = -y[4] + chart.h * along;
    const double e = 1e-3 * chart.r;
    for (int i = 0; i < 3; ++i) {
        rate[i + 1] = y[i + 5] - chart.h * along * chart.n[i];
        const auto at = [&](double shift) {
            auto moved = x;
            moved[i] += shift * e;
            return Coupling(moved, y, a);
        };
        rate[i + 5] = .5 * (8 * (at(1) - at(-1)) - (at(2) - at(-2))) / (12 * e);
    }
    return rate;
}

Phase Advance(const Phase& y, double step, double a) {
    const auto shifted = [&](const Phase& k, double s) {
        Phase z;
        for (int i = 0; i < 8; ++i) z[i] = y[i] + s * k[i];
        return z;
    };
    const auto k1 = Rate(y, a), k2 = Rate(shifted(k1, .5 * step), a);
    const auto k3 = Rate(shifted(k2, .5 * step), a), k4 = Rate(shifted(k3, step), a);
    Phase z;
    for (int i = 0; i < 8; ++i) z[i] = y[i] + step / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return z;
}

struct Launch {
    Vec4 position, tangent;
};

// Past null ray of unit frequency for a static observer.
Launch StaticLaunch(const Vector& x, const Vector& d, double a) {
    const auto chart = ChartAt(x, a);
    const double along = objects::Dot(chart.n, d), h = chart.h;
    const double kt =
        (h * along - std::sqrt((1 - h) * objects::Dot(d, d) + h * along * along)) / (1 - h);
    const double frequency = (-kt + h * (kt + along)) / std::sqrt(1 - h);
    Launch launch;
    launch.tangent(0) = kt / frequency;
    for (int i = 0; i < 3; ++i) {
        launch.position(i + 1) = x[i];
        launch.tangent(i + 1) = d[i] / frequency;
    }
    return launch;
}

Phase Start(const Launch& launch, double a) {
    const Vector x{launch.position(1), launch.position(2), launch.position(3)};
    const Vector k{launch.tangent(1), launch.tangent(2), launch.tangent(3)};
    const auto chart = ChartAt(x, a);
    const double along = launch.tangent(0) + objects::Dot(chart.n, k);
    return {launch.position(0),
            x[0],
            x[1],
            x[2],
            -launch.tangent(0) + chart.h * along,
            k[0] + chart.h * along * chart.n[0],
            k[1] + chart.h * along * chart.n[1],
            k[2] + chart.h * along * chart.n[2]};
}

double RadiusOf(const Phase& y, double a) { return ChartAt({y[1], y[2], y[3]}, a).r; }

// Events where the ray crosses the equator, nearest the camera first. The
// position in this list is the order of the image seen there.
std::vector<Phase> EquatorCrossings(const Launch& launch, double a, double sky = 60) {
    const double horizon = 1 + std::sqrt(1 - a * a);
    std::vector<Phase> crossings;
    auto y = Start(launch, a);
    for (int step = 0; step < 100000; ++step) {
        const double r = RadiusOf(y, a);
        if (!(r > 1.02 * horizon && r < sky)) break;
        const double size = .005 * r * std::min(1., (r - horizon) / horizon + .02);
        const auto next = Advance(y, size, a);
        if (y[3] * next[3] < 0) {
            double part = size * y[3] / (y[3] - next[3]);
            for (int i = 0; i < 6; ++i) {
                const auto trial = Advance(y, part, a);
                part -= trial[3] / Rate(trial, a)[3];
            }
            crossings.push_back(Advance(y, part, a));
        }
        y = next;
    }
    return crossings;
}

double GeodesicTimeComponent(double r, double a) {
    const double v = 1 / std::sqrt(r);
    return (1 + a * v * v * v) / std::sqrt(1 - 3 * v * v + 2 * a * v * v * v);
}

SphereFrame Make(const OrbitingSphere& body, double spin) {
    const auto frame = SphereFrame::Create(body, spin);
    if (!frame) throw std::runtime_error(frame.error().Description());
    return *frame;
}

// A sphere whose centre passes through a crossing at the moment the light left.
SphereFrame SphereAt(const Phase& event, double a, double radius) {
    return Make({.orbit_radius = RadiusOf(event, a),
                 .azimuth = std::atan2(event[2], event[1]),
                 .radius = radius,
                 .epoch = event[0]},
                a);
}

// The camera sits at polar angle 1.16 and distance 30. The offsets move the aim
// point from the hole to the right (along +y) and up on the sky.
Launch Aim(double right, double up, double a) {
    const double s = std::sin(1.16), c = std::cos(1.16);
    return StaticLaunch({30 * s, 0, 30 * c}, {-30 * s - up * c, right, -30 * c + up * s}, a);
}

std::optional<relativity::KerrImageEvent> Image(const Launch& launch, double a, ObjectProbe& probe,
                                                double inner = 0, double outer = 0,
                                                KerrImageDecline* decline = nullptr,
                                                double sky = 60) {
    return KerrFiniteImage(launch.position, launch.tangent, 1, a, sky, inner, outer, nullptr,
                           KerrDiskTime::Retarded, &probe, decline);
}

// --- Tests -------------------------------------------------------------------

TEST(ObjectHit, MatchesIndependentIntegrationInEveryImageOrder) {
    struct Case {
        double spin, right, up;
        std::size_t order;
    };
    // The higher orders wind around the hole before they meet the body.
    for (const auto& [a, right, up, order] :
         std::array{Case{.9, 3, -6, 0}, Case{.9, 3, -6, 1}, Case{.9, -3, -2.5, 1},
                    Case{.9, 5.5, -4, 1}, Case{0, -3, -6, 0}, Case{0, 5.5, -4, 1},
                    Case{0, 5.2, -.95, 2}, Case{-.7, -6.5, -2.5, 1}, Case{-.7, 4.5, -4, 1}}) {
        SCOPED_TRACE(std::format("a={} right={} up={} order={}", a, right, up, order));
        const auto launch = Aim(right, up, a);
        const auto crossings = EquatorCrossings(launch, a);
        ASSERT_GT(crossings.size(), order);
        const auto& centre = crossings[order];
        const double r = RadiusOf(centre, a), radius = 1e-4 * r;
        const std::array frames{SphereAt(centre, a, radius)};
        ObjectProbe probe(frames, 0);
        const auto event = Image(launch, a, probe);
        ASSERT_TRUE(event);
        ASSERT_EQ(event->kind, Kind::Object);
        ASSERT_TRUE(probe.Hit());

        // Follow the reference back towards the camera until its distance from
        // the centre, in the rest space of the orbit, is the radius.
        const double time = GeodesicTimeComponent(r, a), omega = 1 / (r * std::sqrt(r) + a);
        const std::array<double, 4> velocity{time, -time * omega * centre[2],
                                             time * omega * centre[1], 0};
        const auto chart = ChartAt({centre[1], centre[2], centre[3]}, a);
        const auto product = [&](const std::array<double, 4>& p, const std::array<double, 4>& q) {
            const double lp = p[0] + objects::Dot(chart.n, {p[1], p[2], p[3]});
            const double lq = q[0] + objects::Dot(chart.n, {q[1], q[2], q[3]});
            return -p[0] * q[0] + p[1] * q[1] + p[2] * q[2] + p[3] * q[3] + chart.h * lp * lq;
        };
        const auto distance = [&](const Phase& y) {
            std::array<double, 4> offset;
            for (int i = 0; i < 4; ++i) offset[i] = y[i] - centre[i];
            const double projection = product(velocity, offset);
            return std::sqrt(product(offset, offset) + projection * projection);
        };
        double lo = 0, hi = 5 * radius;
        ASSERT_GT(distance(Advance(centre, -hi, a)), radius);
        for (int i = 0; i < 60; ++i) {
            const double mid = .5 * (lo + hi);
            (distance(Advance(centre, -mid, a)) < radius ? lo : hi) = mid;
        }
        const auto expected = Advance(centre, -lo, a);
        // The linear rest distance has a relative error of order radius / r.
        for (int i = 0; i < 4; ++i) EXPECT_NEAR(event->position(i), expected[i], 1e-3 * radius);
        EXPECT_NEAR(probe.Hit()->time, event->position(0), 1e-12 * std::abs(centre[0]));
        EXPECT_NEAR(probe.Hit()->radius, RadiusOf(expected, a), 1e-3 * radius);
        // A ray through the centre meets the surface head on.
        EXPECT_NEAR(probe.Hit()->cos_view, 1, 1e-6);
        // Emitted frequency k.u of the past ray in the same rotating frame.
        const double emitted =
            time * (centre[4] + omega * (centre[1] * centre[6] - centre[2] * centre[5]));
        EXPECT_NEAR(probe.Hit()->g * emitted, 1, 1e-6);
    }
}

TEST(ObjectHit, RadialLightTravelTimeHasTheClosedForm) {
    // An outgoing radial photon takes (R - r) + 4 ln((R - 2) / (r - 2)) in
    // ingoing Kerr-Schild time at a = 0. The body is only there if the clock,
    // the epoch and the launch time all agree, since it crosses its own radius
    // within a few thousandths of M.
    constexpr double kRadius = 1e-3, kLaunch = 1234.5;
    const double delay = 30 + 4 * std::log(38. / 8);
    const std::array frames{
        Make({.orbit_radius = 10, .azimuth = .25, .radius = kRadius, .epoch = kLaunch - delay}, 0)};
    const Vector out{std::cos(.25), std::sin(.25), 0};
    const auto launch = StaticLaunch({40 * out[0], 40 * out[1], 0}, {-out[0], -out[1], 0}, 0);
    ObjectProbe probe(frames, kLaunch);
    const auto event = Image(launch, 0, probe, 0, 0, nullptr, 200);
    ASSERT_TRUE(event);
    ASSERT_EQ(event->kind, Kind::Object);
    // The near surface is less than 1.3 radii of travel in front of the centre.
    EXPECT_GT(event->position(0) + delay, 0);
    EXPECT_LT(event->position(0) + delay, 1.3 * kRadius);
    EXPECT_NEAR(probe.Hit()->time, kLaunch + event->position(0), 1e-11);
    // An orbit phase wrong by the travel time is missed.
    ObjectProbe late(frames, kLaunch + delay);
    const auto miss = Image(launch, 0, late, 0, 0, nullptr, 200);
    ASSERT_TRUE(miss);
    EXPECT_NE(miss->kind, Kind::Object);
}

TEST(ObjectHit, ApproachesAMovingSphereInFlatSpace) {
    // Far from the hole light is straight and the body is an ordinary moving
    // sphere. The leading correction to the light time is the Shapiro term
    // 4 ln(3) M between r0 and 3 r0, so it vanishes relative to the body.
    for (double orbit : {1e4, 1e6}) {
        const double radius = .01 * orbit, omega = 1 / (orbit * std::sqrt(orbit));
        const double azimuth = 2 * orbit * omega;  // At azimuth 0 when seen.
        constexpr double kTurning = .01;           // Equatorial speed.
        const std::array frames{Make({.orbit_radius = orbit,
                                      .azimuth = azimuth,
                                      .radius = radius,
                                      .rotation_rate = kTurning / radius},
                                     0)};
        for (const auto& [right, up] :
             std::array{std::array{0., 0.}, std::array{.5, 0.}, std::array{-.5, .3},
                        std::array{.9, 0.}, std::array{-.9, 0.}, std::array{0., .9}}) {
            SCOPED_TRACE(std::format("orbit={} right={} up={}", orbit, right, up));
            Vector d{-2 * orbit, right * radius, up * radius};
            const double length = std::sqrt(objects::Dot(d, d));
            for (auto& component : d) component /= length;
            const auto offset = [&](double s) {
                const double phase = azimuth - omega * s;
                return Vector{3 * orbit + d[0] * s - orbit * std::cos(phase),
                              d[1] * s - orbit * std::sin(phase), d[2] * s};
            };
            double lo = 0, hi = 2 * orbit;
            for (int i = 0; i < 100; ++i) {
                const double mid = .5 * (lo + hi);
                const auto p = offset(mid);
                (objects::Dot(p, p) > radius * radius ? lo : hi) = mid;
            }
            ObjectProbe probe(frames, 0);
            const auto event =
                Image(StaticLaunch({3 * orbit, 0, 0}, d, 0), 0, probe, 0, 0, nullptr, 10 * orbit);
            ASSERT_TRUE(event);
            ASSERT_EQ(event->kind, Kind::Object);
            EXPECT_NEAR(event->position(0), -lo - 4 * std::log(3.), .15);
            const auto normal = offset(lo);
            const auto& hit = *probe.Hit();
            // The remaining light time shifts the body by its orbital speed only.
            for (int i = 0; i < 3; ++i)
                EXPECT_NEAR(hit.normal[i], normal[i] / radius, 5 / radius + 2 / orbit);
            // The camera is outside the orbit and sees the far side from the
            // hole, with east on the right.
            const double local = hit.surface.longitude + hit.time * kTurning / radius;
            EXPECT_NEAR(std::cos(hit.surface.latitude) * std::cos(local), -normal[0] / radius,
                        1e-2);
            EXPECT_NEAR(std::cos(hit.surface.latitude) * std::sin(local), -normal[1] / radius,
                        1e-2);
            // Eastward rotation carries the right limb away from the camera. The
            // rest is second order in the speeds and first order in M / orbit.
            EXPECT_NEAR(hit.g, 1 - kTurning * normal[1] / radius, 1e-3);
        }
    }
}

TEST(ObjectHit, AxisCameraSeesTheClosedFormFrequencyRatio) {
    // Every photon reaching the spin axis has zero angular momentum, so
    // g = sqrt(1 - H_axis)^-1 / u^t with H_axis = 2 r / (r^2 + a^2).
    for (double a : {.9, 0., -.7})
        for (double target : {10.5, 12.}) {
            SCOPED_TRACE(std::format("a={} target={}", a, target));
            const auto launch = StaticLaunch({0, 0, 30}, {target, 1, -30}, a);
            const auto crossings = EquatorCrossings(launch, a);
            ASSERT_FALSE(crossings.empty());
            const double r = RadiusOf(crossings[0], a);
            const std::array frames{SphereAt(crossings[0], a, 1e-5 * r)};
            ObjectProbe probe(frames, 0);
            const auto event = Image(launch, a, probe);
            ASSERT_TRUE(event);
            ASSERT_EQ(event->kind, Kind::Object);
            const double camera = std::sqrt(1 - 60 / (900 + a * a));
            EXPECT_NEAR(probe.Hit()->g, 1 / (GeodesicTimeComponent(r, a) * camera), 1e-7);
        }
}

// A ray given directly by its constants at r = 8 above the equator, moving in.
struct March {
    relativity::kerr_image_detail::Constants constants;
    relativity::kerr_image_detail::State launch;

    March(double a, double L, double B)
        : constants{a, L,         B + 2 * a * L + a * a,
                    B, a * a - B, a * a * ((a + L) * (a + L) - (B + 2 * a * L + a * a))},
          launch{} {
        const double z = .3, x = std::sqrt(1 - z * z), v = L / x;
        const double polar = -std::sqrt(B + a * a * z * z - v * v);
        launch = {.125, -std::sqrt(constants.Radial(.125)), {x, 0, z}, {-z * polar, v, x * polar}};
    }

    std::vector<relativity::kerr_image_detail::Segment> Segments(double step) const {
        std::vector<relativity::kerr_image_detail::Segment> segments;
        auto state = launch;
        for (int i = 0; i < std::lround(.3 / step); ++i) {
            relativity::kerr_image_detail::Segment segment;
            if (!segment.Prepare(state, constants, step, true))
                throw std::runtime_error("reference step was not accurate");
            state = segment.End();
            segments.push_back(segment);
        }
        return segments;
    }

    struct Event {
        double time, radius, azimuth;  // The azimuth is atan2(y, x).
    };
    Event FirstCrossing() const {
        for (const auto& segment : Segments(.025)) {
            const double last = segment.End().n[2];
            if (segment.z[0] * last > 0) continue;
            const auto s = segment.At(relativity::kerr_image_detail::Segment::Root(
                [&](double f) { return relativity::kerr_image_detail::Value(segment.z, f); },
                segment.z[0], last));
            const double a = constants.a;
            return {s.time, 1 / s.u,
                    s.twist + std::atan2(s.n[1] / s.u + a * s.n[0], s.n[0] / s.u - a * s.n[1])};
        }
        throw std::runtime_error("reference ray does not cross the equator");
    }
};

const std::array kMarches{March(.9, 3, 40), March(0, 4, 45)};

TEST(ObjectHit, ContactIsIndependentOfTheStepSize) {
    for (const auto& march : kMarches) {
        const double a = march.constants.a;
        const auto centre = march.FirstCrossing();
        for (double radius : {1e-6 * centre.radius, .02, .2}) {
            SCOPED_TRACE(std::format("a={} radius={}", a, radius));
            const std::array frames{Make({.orbit_radius = centre.radius,
                                          .azimuth = centre.azimuth,
                                          .radius = radius,
                                          .epoch = centre.time},
                                         a)};
            std::vector<objects::ObjectHit> hits;
            for (double step : {.025, .0125, .00625}) {
                ObjectProbe probe(frames, 0);
                for (const auto& segment : march.Segments(step)) {
                    const auto contact = probe.Visit(segment, 1, 1, march.constants.L);
                    ASSERT_NE(contact.kind, KerrOcclusion::Kind::Decline);
                    if (contact.kind == KerrOcclusion::Kind::Opaque) break;
                }
                ASSERT_TRUE(probe.Hit());
                hits.push_back(*probe.Hit());
            }
            for (std::size_t i = 1; i < hits.size(); ++i) {
                EXPECT_NEAR(hits[i].time, hits[0].time, 1e-12);
                EXPECT_NEAR(hits[i].radius, hits[0].radius, 1e-12);
                EXPECT_NEAR(hits[i].g, hits[0].g, 1e-12);
            }
        }
    }
}

TEST(ObjectHit, GrazingDecisionFollowsTheTrueClosestApproach) {
    // Find the closest approach by dense sampling, then make the body one part
    // in a million larger or smaller than it.
    for (const auto& march : kMarches)
        for (double ahead : {1e-5, 1e-3, .05, .2}) {
            const double a = march.constants.a;
            SCOPED_TRACE(std::format("a={} ahead={}", a, ahead));
            const auto centre = march.FirstCrossing();
            const auto segments = march.Segments(.025);
            OrbitingSphere body{.orbit_radius = centre.radius,
                                .azimuth = centre.azimuth + ahead / centre.radius,
                                .radius = 1e-3,
                                .epoch = centre.time};
            const auto frame = Make(body, a);
            const auto distance = [&](const auto& segment, double f) {
                const auto s = segment.At(f);
                const double turn = s.twist - frame.Azimuth(s.time);
                const double cs = std::cos(turn), sn = std::sin(turn);
                const double x = s.n[0] / s.u - a * s.n[1], y = s.n[1] / s.u + a * s.n[0];
                const auto rest = frame.RestPosition(
                    {cs * x - sn * y - frame.CentreDistance(), sn * x + cs * y, s.n[2] / s.u});
                return std::sqrt(objects::Dot(rest, rest));
            };
            constexpr int kSamples = 2000;
            double least = std::numeric_limits<double>::infinity(), at = 0;
            std::size_t which = 0;
            for (std::size_t i = 0; i < segments.size(); ++i)
                for (int j = 0; j <= kSamples; ++j) {
                    const double f = double(j) / kSamples, d = distance(segments[i], f);
                    if (d < least) {
                        least = d;
                        at = f;
                        which = i;
                    }
                }
            double lo = std::max(0., at - 1. / kSamples), hi = std::min(1., at + 1. / kSamples);
            for (int i = 0; i < 80; ++i) {
                const double p = lo + .382 * (hi - lo), q = lo + .618 * (hi - lo);
                (distance(segments[which], p) < distance(segments[which], q) ? hi : lo) =
                    distance(segments[which], p) < distance(segments[which], q) ? q : p;
            }
            least = distance(segments[which], .5 * (lo + hi));
            for (double excess : {1e-6, -1e-6}) {
                body.radius = least * (1 + excess);
                const std::array frames{Make(body, a)};
                ObjectProbe probe(frames, 0);
                for (const auto& segment : segments) {
                    const auto contact = probe.Visit(segment, 1, 1, march.constants.L);
                    ASSERT_NE(contact.kind, KerrOcclusion::Kind::Decline);
                    if (contact.kind == KerrOcclusion::Kind::Opaque) break;
                }
                EXPECT_EQ(probe.Hit().has_value(), excess > 0);
                // A tangent ray leaves along the surface.
                if (probe.Hit()) {
                    EXPECT_LT(probe.Hit()->cos_view, 2e-3);
                }
            }
        }
}

TEST(ObjectHit, EarlyCaptureKeepsABodyInsideTheDiskHole) {
    // This ray ends in the hole after crossing the equator once at r = 5.73,
    // inside the inner edge of the disk.
    const auto launch = Aim(2.9, -2.6, .9);
    const auto crossings = EquatorCrossings(launch, .9);
    ASSERT_EQ(crossings.size(), 1u);
    ASSERT_NEAR(RadiusOf(crossings[0], .9), 5.73, .01);
    const auto dark = KerrFiniteImage(launch.position, launch.tangent, 1, .9, 60, 9, 20);
    ASSERT_TRUE(dark);
    EXPECT_EQ(dark->kind, Kind::Capture);
    const std::array frames{SphereAt(crossings[0], .9, .05)};
    for (double outer : {0., 20.}) {
        ObjectProbe probe(frames, 0);
        const auto event = Image(launch, .9, probe, outer > 0 ? 9 : 0, outer);
        ASSERT_TRUE(event);
        EXPECT_EQ(event->kind, Kind::Object);
    }
}

TEST(ObjectHit, NearestOfBodiesAndDiskEndsTheRay) {
    // This ray crosses the equator at r = 10.35 and then, bent behind the hole,
    // at r = 7.27.
    const auto launch = Aim(3, -6, .9);
    const auto crossings = EquatorCrossings(launch, .9);
    ASSERT_EQ(crossings.size(), 2u);
    ASSERT_NEAR(RadiusOf(crossings[0], .9), 10.35, .01);
    ASSERT_NEAR(RadiusOf(crossings[1], .9), 7.27, .01);
    const std::array first{SphereAt(crossings[0], .9, .2)};
    const std::array second{SphereAt(crossings[1], .9, .2)};
    const auto seen = [&](std::span<const SphereFrame> frames, double inner, double outer) {
        ObjectProbe probe(frames, 0);
        const auto event = Image(launch, .9, probe, inner, outer);
        if (!event) throw std::runtime_error("the ray was declined");
        return *event;
    };
    // The disk is in front of the body, then behind it, then around it.
    const auto disk = seen(second, 9, 20);
    EXPECT_EQ(disk.kind, Kind::Disk);
    EXPECT_NEAR(disk.position(0), crossings[0][0], 1e-6);
    EXPECT_EQ(seen(first, 6, 9).kind, Kind::Object);
    const auto embedded = seen(first, 9, 20);
    EXPECT_EQ(embedded.kind, Kind::Object);
    EXPECT_GT(embedded.position(0), disk.position(0));
    EXPECT_GT(embedded.position(3), 0);

    // With both bodies present the nearer one wins in either list order.
    for (bool swap : {false, true}) {
        const std::array both{swap ? second[0] : first[0], swap ? first[0] : second[0]};
        ObjectProbe probe(both, 0);
        ASSERT_TRUE(Image(launch, .9, probe));
        ASSERT_TRUE(probe.Hit());
        EXPECT_EQ(probe.Hit()->object, swap ? 1u : 0u);
    }

    // Untimed disks still give objects their emission time.
    ObjectProbe probe(second, 0);
    const auto timed = KerrFiniteImage(launch.position, launch.tangent, 1, .9, 60, 0, 0, nullptr,
                                       KerrDiskTime::Stationary, &probe);
    ASSERT_TRUE(timed);
    ASSERT_EQ(timed->kind, Kind::Object);
    EXPECT_NEAR(timed->position(0), crossings[1][0], .4);
}

TEST(ObjectHit, VolumeIsVisitedOnlyUpToTheBody) {
    const auto launch = Aim(3, -6, .9);
    const auto crossings = EquatorCrossings(launch, .9);
    ASSERT_FALSE(crossings.empty());
    const std::array frames{SphereAt(crossings[0], .9, .2)};
    ObjectProbe probe(frames, 0);
    double reached = -1;
    const auto visit = [&](const relativity::kerr_image_detail::Segment&, double end, double,
                           double) {
        reached = end;
        return true;
    };
    const auto event = KerrFiniteImage(launch.position, launch.tangent, 1, .9, 60, 6, 20, visit,
                                       KerrDiskTime::Retarded, &probe);
    ASSERT_TRUE(event);
    EXPECT_EQ(event->kind, Kind::Object);
    ASSERT_TRUE(probe.Hit());
    EXPECT_EQ(reached, probe.Hit()->fraction);
}

TEST(ObjectHit, DeclinesStateTheirReason) {
    const auto launch = Aim(3, -6, .9);
    const auto reason = [&](const Launch& ray, double a, const SphereFrame& frame, double inner = 0,
                            double outer = 0, double sky = 60) {
        const std::array frames{frame};
        ObjectProbe probe(frames, 0);
        KerrImageDecline decline = KerrImageDecline::None;
        const auto event = Image(ray, a, probe, inner, outer, &decline, sky);
        EXPECT_EQ(event.has_value(), decline == KerrImageDecline::None);
        return decline;
    };
    const auto body = Make({.orbit_radius = 10, .azimuth = 0, .radius = .2}, .9);
    EXPECT_EQ(reason(launch, .9, body), KerrImageDecline::None);
    EXPECT_EQ(reason(launch, .9, Make({.orbit_radius = 10, .azimuth = 0, .radius = .2}, 0)),
              KerrImageDecline::ObjectExtent);
    EXPECT_EQ(reason(launch, .9, Make({.orbit_radius = 70, .azimuth = 0, .radius = .2}, .9)),
              KerrImageDecline::ObjectExtent);
    EXPECT_EQ(reason(launch, .9, body, 0, 0, 20), KerrImageDecline::Launch);
    EXPECT_EQ(reason(launch, .9, body, 6, 199.999, 200), KerrImageDecline::DiskExtent);
    EXPECT_EQ(reason(StaticLaunch({10, .05, 0}, {1, 0, .3}, .9), .9, body),
              KerrImageDecline::ObserverInObject);
    EXPECT_EQ(reason(StaticLaunch({30, 0, 0}, {-1, .1, 0}, .9), .9, body, 6, 20),
              KerrImageDecline::DiskPlane);
}

TEST(KerrFiniteImage, DiskReachingNearlyToTheSkyIsHitWhereItIsCrossed) {
    // Disks of 150 to 200 M inside the usual 200 M sky used to decline every ray.
    const double a = .9, s = std::sin(1.16), c = std::cos(1.16);
    for (double target : {230., 260., 290.}) {
        SCOPED_TRACE(target);
        const auto launch = StaticLaunch({30 * s, 0, 30 * c}, {40 - 30 * s, target, -30 * c}, a);
        const auto crossings = EquatorCrossings(launch, a, 260);
        ASSERT_EQ(crossings.size(), 1u);
        const double r = RadiusOf(crossings[0], a);
        ASSERT_GT(r, 150);
        ASSERT_LT(r, 190);
        const auto event = KerrFiniteImage(launch.position, launch.tangent, 1, a, 200, 6, 190);
        ASSERT_TRUE(event);
        ASSERT_EQ(event->kind, Kind::Disk);
        for (int i = 0; i < 4; ++i) EXPECT_NEAR(event->position(i), crossings[0][i], 1e-6);
        // The same ray leaves for the sky when the disk stops short of it.
        const auto sky = KerrFiniteImage(launch.position, launch.tangent, 1, a, 200, 6, 140);
        ASSERT_TRUE(sky);
        EXPECT_EQ(sky->kind, Kind::Sky);
    }
}

}  // namespace
