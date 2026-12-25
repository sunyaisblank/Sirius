// Body frame, surface coordinates, units and the survival verdict of an
// orbiting sphere. Expectations come from the shared Kerr metric authority, from
// published closed forms or from hand calculation, never from the frame itself.

#include "sirius/core/metrics/kerr_schild_family.h"
#include "sirius/core/objects/orbiting_sphere.h"
#include "sirius/core/objects/tidal_verdict.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {

using namespace sirius::core;
using objects::AssessSphere;
using objects::HoleScale;
using objects::OrbitingSphere;
using objects::SphereFrame;
using objects::TidalVerdict;
using objects::Vector;

struct Orbit {
    double radius, spin;
};
constexpr std::array kOrbits{Orbit{10, 0}, Orbit{10, .9}, Orbit{4, .9}, Orbit{9, -.7}};

SphereFrame Frame(double orbit, double spin, double radius) {
    const auto frame =
        SphereFrame::Create({.orbit_radius = orbit, .azimuth = 0, .radius = radius}, spin);
    if (!frame) throw std::runtime_error(frame.error().Description());
    return *frame;
}

Metric4d MetricAt(const Vector& x, double spin) {
    KerrSchildFamily family(KerrSchildParams::Kerr(1, spin));
    Vec4 event;
    for (int i = 0; i < 3; ++i) event(i + 1) = x[i];
    Metric4d metric;
    Tensor<Dual<double>, 4, 4, 4> derivatives;
    family.Evaluate(event, metric, derivatives);
    return metric;
}

Vec4 Displacement(const Vector& v) {
    Vec4 result;
    for (int i = 0; i < 3; ++i) result(i + 1) = v[i];
    return result;
}

// Length product seen by the observer who turns rigidly with the orbit.
double RestProduct(const Vector& at, const Vector& p, const Vector& q, double spin, double omega) {
    const auto metric = MetricAt(at, spin);
    Vec4 turning = Displacement({-omega * at[1], omega * at[0], 0});
    turning(0) = 1;
    const auto dot = [&](const Vec4& a, const Vec4& b) {
        return TensorOps::InnerProduct(a, b, metric);
    };
    const auto v = Displacement(p), w = Displacement(q);
    return dot(v, w) - dot(turning, v) * dot(turning, w) / dot(turning, turning);
}

// dt/dtau of an equatorial circular geodesic, Bardeen, Press & Teukolsky (1972).
double GeodesicTimeComponent(double r, double a) {
    const double v = 1 / std::sqrt(r);
    return (1 + a * v * v * v) / std::sqrt(1 - 3 * v * v + 2 * a * v * v * v);
}

TEST(ObjectFrame, CentreFollowsTheGeodesicAndAxesMeasureItsRestSpace) {
    for (const auto& [r, a] : kOrbits) {
        SCOPED_TRACE(std::format("r={} a={}", r, a));
        const auto frame = Frame(r, a, 1e-3);
        EXPECT_NEAR(frame.AngularVelocity(), 1 / (r * std::sqrt(r) + a), 1e-15);
        EXPECT_NEAR(frame.TimeComponent(), GeodesicTimeComponent(r, a), 1e-13);
        const Vector centre{std::sqrt(r * r + a * a), 0, 0};
        EXPECT_NEAR(frame.CentreDistance(), centre[0], 1e-14);
        const std::array<Vector, 4> probes{Vector{1, 0, 0}, Vector{0, 1, 0}, Vector{0, 0, 1},
                                           Vector{.3, -.7, .5}};
        for (const auto& p : probes)
            for (const auto& q : probes)
                EXPECT_NEAR(objects::Dot(frame.ToRest(p), frame.ToRest(q)),
                            RestProduct(centre, p, q, a, frame.AngularVelocity()), 1e-13);
        // Moving along the orbit has no radial part, and north is north.
        const auto along = frame.ToRest(Vector{0, 1, 0}), north = frame.ToRest(Vector{0, 0, 1});
        EXPECT_EQ(along[0], 0);
        EXPECT_GT(along[1], 0);
        EXPECT_EQ(north[1], 0);
        EXPECT_GT(north[2], 0);
        EXPECT_GT(frame.ToRest(Vector{1, 0, 0})[0], 0);
    }
}

TEST(ObjectFrame, NormalCoordinatesLeaveOnlyCurvatureInTheRestMetric) {
    // In normal coordinates the metric differs from the identity at second
    // order in the offset. A wrong or missing connection leaves a first-order
    // term, which would only halve when the offset halves.
    for (const auto& [r, a] : kOrbits) {
        const auto frame = Frame(r, a, 1e-3);
        for (const Vector& direction :
             {Vector{1, 0, 0}, Vector{0, 1, 0}, Vector{0, 0, 1}, Vector{.5, -.6, .62}}) {
            SCOPED_TRACE(std::format("r={} a={} d=({},{},{})", r, a, direction[0], direction[1],
                                     direction[2]));
            std::array<double, 2> worst{};
            for (int level = 0; level < 2; ++level) {
                const double size = (level == 0 ? .02 : .01) * r;
                Vector offset;
                for (int i = 0; i < 3; ++i) offset[i] = size * direction[i];
                const Vector at{frame.CentreDistance() + offset[0], offset[1], offset[2]};
                // The map is quadratic, so central differences are exact.
                std::array<Vector, 3> column{}, unit{};
                for (int i = 0; i < 3; ++i) {
                    unit[i][i] = 1;
                    auto ahead = offset, behind = offset;
                    ahead[i] += .1;
                    behind[i] -= .1;
                    const auto p = frame.RestPosition(ahead), q = frame.RestPosition(behind);
                    for (int k = 0; k < 3; ++k) column[i][k] = (p[k] - q[k]) / .2;
                }
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        worst[level] =
                            std::max(worst[level], std::abs(objects::Dot(column[i], column[j]) -
                                                            RestProduct(at, unit[i], unit[j], a,
                                                                        frame.AngularVelocity())));
            }
            EXPECT_LT(worst[0], 1e-3);
            EXPECT_LT(worst[1], .3 * worst[0]);
        }
    }
}

TEST(ObjectFrame, RadialLinesKeepTheirBoyerLindquistProperLength) {
    // The radial line of fixed co-rotating Boyer-Lindquist azimuth is a geodesic
    // of the rest space with length int r/sqrt(Delta) dr. Its Kerr-Schild
    // azimuth turns by int (a - 2 Omega r)/Delta dr.
    for (const auto& [r, a] : kOrbits) {
        SCOPED_TRACE(std::format("r={} a={}", r, a));
        const auto frame = Frame(r, a, 1e-3);
        std::array<double, 2> error{};
        for (int level = 0; level < 2; ++level) {
            const double length = (level == 0 ? .04 : .02) * r;
            constexpr int kCells = 200;
            double proper = 0, azimuth = -std::atan2(a, r);
            for (int i = 0; i <= kCells; ++i) {
                const double x = r + length * i / kCells;
                const double delta = x * x - 2 * x + a * a;
                const double weight = (i == 0 || i == kCells ? 1
                                       : i % 2               ? 4
                                                             : 2) *
                                      length / (3 * kCells);
                proper += weight * x / std::sqrt(delta);
                azimuth += weight * (a - 2 * frame.AngularVelocity() * x) / delta;
            }
            const double end = r + length, cs = std::cos(azimuth), sn = std::sin(azimuth);
            const auto rest = frame.RestPosition(
                {end * cs - a * sn - frame.CentreDistance(), end * sn + a * cs, 0});
            error[level] = std::hypot(rest[0] - proper, rest[1]);
            EXPECT_LT(error[level], 4e-4 * proper);
        }
        // Third order: halving the length divides the error by eight.
        EXPECT_LT(error[1], .15 * error[0]);
    }
}

TEST(ObjectFrame, EnclosesTheSurfaceInItsStatedBounds) {
    for (const auto& [r, a] : kOrbits) {
        const auto frame = Frame(r, a, .02 * r);
        EXPECT_LT(frame.MinimumRadius(), r);
        EXPECT_GT(frame.MaximumRadius(), r);
        // Every direction leaves the sphere before the coordinate bound.
        for (int i = 0; i < 200; ++i) {
            const double z = -1 + (i + .5) / 100, angle = 2.399963 * i;
            const double rho = std::sqrt(1 - z * z), reach = frame.Reach();
            const auto rest = frame.RestPosition(
                {reach * rho * std::cos(angle), reach * rho * std::sin(angle), reach * z});
            EXPECT_GE(objects::Dot(rest, rest), .0004 * r * r);
        }
    }
}

TEST(ObjectFrame, RejectsBodiesItCannotRepresentWithAReason) {
    const OrbitingSphere good{.orbit_radius = 10, .azimuth = 0, .radius = .1};
    ASSERT_TRUE(SphereFrame::Create(good, 0));
    const auto expect_rejected = [](const OrbitingSphere& body, double spin) {
        const auto frame = SphereFrame::Create(body, spin);
        ASSERT_FALSE(frame);
        EXPECT_FALSE(frame.error().detail().empty());
    };
    expect_rejected(good, .999);
    expect_rejected(good, std::numeric_limits<double>::quiet_NaN());
    auto body = good;
    body.orbit_radius = 5.99;  // Inside the Schwarzschild ISCO at 6.
    expect_rejected(body, 0);
    body = good;
    body.radius = 9;
    expect_rejected(body, 0);
    body.radius = 0;
    expect_rejected(body, 0);
    body = good;
    body.rotation_rate = 10;  // Equator at the speed of light.
    expect_rejected(body, 0);
    body = good;
    body.azimuth = std::numeric_limits<double>::infinity();
    expect_rejected(body, 0);
}

TEST(ObjectSurface, LongitudeStartsAtTheHoleAndRunsEast) {
    const auto frame = Frame(10, 0, .1);
    const auto facing = frame.SurfaceAt({-1, 0, 0}, 0);
    EXPECT_NEAR(facing.longitude, 0, 1e-15);
    EXPECT_NEAR(facing.latitude, 0, 1e-15);
    EXPECT_NEAR(facing.U(), .5, 1e-15);
    EXPECT_NEAR(facing.V(), .5, 1e-15);
    // Seen from the hole looking outwards with north up, right is against the
    // orbit direction, and east is on the right of any outside view.
    const auto right = frame.SurfaceAt({0, -1, 0}, 0);
    EXPECT_NEAR(right.longitude, std::numbers::pi / 2, 1e-15);
    EXPECT_NEAR(right.U(), .75, 1e-15);
    EXPECT_NEAR(frame.SurfaceAt({0, 0, 1}, 0).V(), 0, 1e-15);
    EXPECT_NEAR(frame.SurfaceAt({0, 0, -1}, 0).V(), 1, 1e-15);
}

TEST(ObjectSurface, EastwardRotationMovesTheHoleWestInProperTime) {
    const double day = 80, spin = .9, r = 8;
    OrbitingSphere body{.orbit_radius = r,
                        .azimuth = .4,
                        .radius = .1,
                        .epoch = 5,
                        .rotation_rate = 2 * std::numbers::pi / day,
                        .central_longitude = .3};
    const auto frame = SphereFrame::Create(body, spin);
    ASSERT_TRUE(frame);
    // A quarter of a day on the body's own clock after the epoch.
    const double time = 5 + .25 * day * GeodesicTimeComponent(r, spin);
    EXPECT_NEAR(frame->SurfaceAt({-1, 0, 0}, 5).longitude, .3, 1e-14);
    EXPECT_NEAR(frame->SurfaceAt({-1, 0, 0}, time).longitude, .3 - std::numbers::pi / 2, 1e-12);
    // The orbit itself follows coordinate time.
    EXPECT_NEAR(frame->Azimuth(7), .4 + 2 / (r * std::sqrt(r) + spin), 1e-14);
}

TEST(ObjectScale, ConvertsStatedUnits) {
    // GM/c^2 and GM/c^3 of the Sun are 1476.625 m and 4.92549 us. The constants
    // authority uses rounded G and solar mass, hence the relative tolerance.
    const HoleScale sun{1}, giant{1e8};
    EXPECT_NEAR(sun.MetresPerM(), 1476.625, 1476.625 * 5e-4);
    EXPECT_NEAR(sun.SecondsPerM(), 4.92549e-6, 4.92549e-6 * 5e-4);
    EXPECT_NEAR(giant.RadiusFromKilometres(6371), 6.371e6 / 1.476625e11, 4.32e-5 * 5e-4);
    EXPECT_NEAR(giant.RotationFromDay(24), 2 * std::numbers::pi * 492.549 / 86400, .0359 * 5e-4);
}

TEST(ObjectTides, TideFactorMatchesTheConservedQuantitiesOfTheOrbit) {
    for (const auto& [r, a] : kOrbits) {
        // E = -u_t and L = u_phi from the metric and the published four-velocity.
        const double x = std::sqrt(r * r + a * a), omega = 1 / (r * std::sqrt(r) + a);
        const double time = GeodesicTimeComponent(r, a);
        const auto metric = MetricAt({x, 0, 0}, a);
        Vec4 velocity, still, around;
        velocity(0) = time;
        velocity(2) = time * omega * x;
        still(0) = 1;
        around(2) = x;
        const double energy = -TensorOps::InnerProduct(velocity, still, metric);
        const double angular = TensorOps::InnerProduct(velocity, around, metric);
        const double root = (angular - a * energy) / r;
        EXPECT_NEAR(objects::OrbitalTideFactor(r, a), root * root, 1e-12);
    }
    EXPECT_NEAR(objects::OrbitalTideFactor(10, 0), 1. / 7, 1e-15);  // M / (r - 3M).
}

TEST(ObjectTides, FarLimitsAreTheNewtonianOnes) {
    // At r = 1e6 M the relativistic factor is 1 + 1e-6. A body of exactly the
    // limiting density must satisfy Roche's d = 2.44 R (M/m)^(1/3), and for loose
    // material the balance m / R^2 = 3 M R / d^3, both free of units.
    const HoleScale scale{1e6};
    const auto frame = Frame(1e6, 0, 100);
    const double metres = scale.MetresPerM();
    const double hole = 1e6 * constants::physical::kSolarMass;
    const auto ratio = [&](double density) {
        return 4 * std::numbers::pi / 3 * std::pow(100 * metres, 3) * density / hole;
    };
    const auto verdict = AssessSphere(frame, scale);
    EXPECT_NEAR(2.44 * 100 / std::cbrt(ratio(verdict.fluid_density)), 1e6, 2);
    EXPECT_NEAR(ratio(verdict.loose_density) / 1e4, 3 * 100 / 1e18, 3e-16 * 1e-5);
    EXPECT_EQ(verdict.state, TidalVerdict::State::DensityUnknown);
    EXPECT_FALSE(verdict.mass_ratio);
}

TEST(ObjectTides, EarthNumbersSeparateTheThreeOutcomes) {
    // By hand for 1e8 solar masses, a = 0 and r = 10 M: M/r^3 = 1.989e38 kg /
    // (1.4766e12 m)^3 = 61.8 kg/m^3. The fluid limit is 3.468 * 61.8 * 8/7 = 245
    // and the loose limit .7162 * 61.8 * 8/7 = 50.6. Both scale as M^-2.
    constexpr double kEarthDensity = 5514;
    const auto assess = [&](double mass, double radius) {
        return AssessSphere(Frame(10, 0, radius), HoleScale{mass}, kEarthDensity);
    };
    const auto heavy = assess(1e8, HoleScale{1e8}.RadiusFromKilometres(6371));
    EXPECT_NEAR(heavy.radius_km, 6371, 1e-6);
    EXPECT_NEAR(heavy.fluid_density, 245, 1);
    EXPECT_NEAR(heavy.loose_density, 50.6, .3);
    EXPECT_EQ(heavy.state, TidalVerdict::State::Survives);
    EXPECT_TRUE(heavy.warnings.empty());
    // Earth over 1e8 Suns: 5.972e24 / 1.989e38.
    ASSERT_TRUE(heavy.mass_ratio);
    EXPECT_NEAR(*heavy.mass_ratio, 3.003e-14, 3e-17);

    const auto medium = assess(1e7, 1e-4);
    EXPECT_NEAR(medium.fluid_density, 24500, 100);
    EXPECT_EQ(medium.state, TidalVerdict::State::NeedsStrength);
    EXPECT_EQ(medium.warnings.size(), 1u);
    const auto light = assess(5e6, 1e-4);
    EXPECT_EQ(light.state, TidalVerdict::State::Disrupted);
    EXPECT_EQ(light.warnings.size(), 1u);
}

TEST(ObjectTides, ExaggeratedBodiesWarnWithoutChangingTheScene) {
    // Curvature across the body: R^2 (2 + 3/7) / 1000 at r = 10 M and a = 0.
    const auto modest = AssessSphere(Frame(10, 0, .5), HoleScale{1e8});
    EXPECT_NEAR(modest.shape_error, .25 * 17 / 7000, 1e-15);
    EXPECT_TRUE(modest.warnings.empty());
    const auto frame = Frame(10, 0, 1);
    const auto large = AssessSphere(frame, HoleScale{1e8}, 5514.);
    EXPECT_NEAR(large.shape_error, 17. / 7000, 1e-15);
    // One warning for the shape and one for the neglected gravity: the body has
    // 4/3 pi (1.4766e11 m)^3 5514 kg/m^3 / 1.989e38 kg = 0.37 hole masses.
    ASSERT_TRUE(large.mass_ratio);
    EXPECT_NEAR(*large.mass_ratio, .374, .002);
    EXPECT_EQ(large.warnings.size(), 2u);
    EXPECT_EQ(frame.Body().radius, 1);
    EXPECT_EQ(frame.Body().orbit_radius, 10);
}

}  // namespace
