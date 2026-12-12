#include "sirius/core/first_order_number.h"
#include "sirius/core/metrics/outgoing_kerr_schild.h"
#include "sirius/core/twofold.h"
#include "sirius/core/twofold_lanes.h"

#include <gtest/gtest.h>

#include "support/cpu_critical/metric_reference.h"

#include <bit>
#include <cmath>
#include <limits>
#include <random>

namespace sirius::test {
using namespace sirius::core;

TEST(RetainedArithmetic, SmallTermsSurviveLargeSumsProductsAndDivision) {
    const double tiny = 0x1p-54;
    const auto sum = Twofold(1) + tiny;
    EXPECT_EQ(sum.hi, 1);
    EXPECT_EQ(sum.lo, tiny);
    EXPECT_EQ((sum - Twofold(1)).Rounded(), tiny);
    const auto product = Twofold::Product(1 + 0x1p-27, 1 - 0x1p-27);
    EXPECT_EQ(product.hi, 1);
    EXPECT_EQ(product.lo, -tiny);
    EXPECT_EQ((product - Twofold(1)).Rounded(), -tiny);
    const auto third = Twofold(1) / Twofold(3);
    EXPECT_EQ(third.hi, 0x1.5555555555555p-2);
    EXPECT_EQ(third.lo, 0x1.5555555555555p-56);
    const auto residual = third * 3.0 - Twofold(1);
    EXPECT_LT(std::abs(residual.hi) + std::abs(residual.lo), 0x1p-104);
    for (double zero : {0.0, -0.0})
        for (double factor : {0.0, -0.0, 1.0, -1.0, 1e300, -1e300})
            for (const auto exact :
                 {Twofold::Product(zero, factor), Twofold::Product(factor, zero)}) {
                EXPECT_EQ(exact.hi, 0);
                EXPECT_EQ(std::signbit(exact.hi), std::signbit(zero) != std::signbit(factor));
                EXPECT_EQ(exact.lo, 0);
                EXPECT_FALSE(std::signbit(exact.lo));
            }
    // The representation is normalized at construction, including a leading
    // zero. Sparse low limbs remain significant even far below 106 contiguous
    // bits when the other product terms cancel exactly.
    const Twofold normalized(1, 1);
    EXPECT_EQ(normalized.hi, 2);
    EXPECT_EQ(normalized.lo, 0);
    const Twofold leading_zero(0, tiny);
    EXPECT_EQ(leading_zero.hi, tiny);
    EXPECT_EQ(leading_zero.lo, 0);
    const Twofold cancelled(1e200, -1e200);
    EXPECT_EQ(cancelled.hi, 0);
    EXPECT_EQ(cancelled.lo, 0);
    for (const int exponent : {54, 120, 400}) {
        const double tail = std::ldexp(1.0, -exponent);
        const auto sparse_product = Twofold(1, tail) * Twofold(1, -tail);
        EXPECT_EQ(sparse_product.hi, 1);
        EXPECT_EQ(sparse_product.lo, -std::ldexp(1.0, -2 * exponent));
        EXPECT_EQ((sparse_product - Twofold(1)).Rounded(), sparse_product.lo);
        for (const double scale : {-2.0, -1.0, -0.5, 0.5, 1.0, 2.0}) {
            const auto scaled = Twofold(1, tail) * scale;
            EXPECT_EQ(scaled.hi, scale);
            EXPECT_EQ(scaled.lo, tail * scale);
        }
    }
    const auto invalid = Twofold::Product(0, std::numeric_limits<double>::infinity());
    EXPECT_TRUE(std::isnan(invalid.hi));
    EXPECT_TRUE(std::isnan(invalid.lo));
}

TEST(RetainedArithmetic, ProductsCrossGuardedScaleWithoutDroppingLimbs) {
    // Exact dyadic products on either side of both fast-path boundaries.
    // The leading term survives even when the trailing term is subnormal.
    for (const int exponent : {-1022, -901, -900, -899, 899, 900, 901, 1023}) {
        const double scale = std::ldexp(1.0, exponent);
        const double tail = std::ldexp(1.0, exponent - 54);
        for (double sign : {-1.0, 1.0}) {
            const Twofold a(sign * scale);
            const Twofold b(1, 0x1p-54);
            for (const auto product : {a * b, b * a}) {
                EXPECT_EQ(product.hi, sign * scale) << exponent;
                EXPECT_EQ(product.lo, sign * tail) << exponent;
            }
        }
    }
    const double tiny = std::numeric_limits<double>::denorm_min();
    EXPECT_EQ((Twofold(0x1p-1022) * Twofold(0x1p-52)).Rounded(), tiny);
    EXPECT_EQ((Twofold(tiny) * Twofold(0.5)).Rounded(), 0);
    for (double zero : {0.0, -0.0}) {
        const auto product = Twofold(zero) * Twofold(-1.0);
        EXPECT_EQ(product.hi, 0);
        EXPECT_FALSE(std::signbit(product.hi));
        EXPECT_FALSE(std::signbit(product.lo));
        EXPECT_FALSE(std::isfinite(
            (Twofold(zero) * Twofold(std::numeric_limits<double>::infinity())).Rounded()));
    }
    EXPECT_FALSE(
        std::isfinite((Twofold(std::numeric_limits<double>::max()) * Twofold(2.0)).Rounded()));
}

#ifdef SIRIUS_PACK_VARIATIONS
namespace {
using Row = std::array<Twofold, 4>;

// Keep the vector ABI inside the targeted function even in unoptimized tests.
__attribute__((target("avx2,fma"), optimize("fp-contract=off"))) std::array<Row, 5>
PackedArithmetic(Twofold factor, const Row& a, const Row& b) {
    using core::detail::TwofoldLanes;
    const auto left = TwofoldLanes::Load(a);
    const auto right = TwofoldLanes::Load(b);
    return {(factor * right).Store(), (left + right).Store(), (left - right).Store(),
            right.Halved().Store(), right.Scaled(factor.hi).Store()};
}
}  // namespace
#endif

TEST(RetainedArithmetic, FourVariationLanesKeepScalarLimbsAndExceptionalProducts) {
#ifdef SIRIUS_PACK_VARIATIONS
    if (!core::detail::CanPackVariations()) GTEST_SKIP() << "requires AVX2 and FMA";
    const auto compare = [](double actual, double expected) {
        if (std::isnan(expected)) {
            EXPECT_TRUE(std::isnan(actual));
        } else {
            EXPECT_EQ(std::bit_cast<std::uint64_t>(actual), std::bit_cast<std::uint64_t>(expected));
        }
    };
    const auto verify = [&](Twofold scale, const Row& a, const Row& b) {
        const auto rows = PackedArithmetic(scale, a, b);
        for (int k = 0; k < 4; ++k) {
            const Twofold expected[] = {scale * b[k], a[k] + b[k], a[k] - b[k], b[k] * .5,
                                        b[k] * scale.hi};
            for (int i = 0; i < 5; ++i) {
                compare(rows[i][k].hi, expected[i].hi);
                compare(rows[i][k].lo, expected[i].lo);
            }
        }
    };
    const Row ordinary{Twofold(1, 0x1p-400), Twofold(1, -0x1p-400), -Twofold(1),
                       Twofold(3, 0x1p-54)};
    const Row mixed{0., Twofold(1, 0x1p-400), -0., -Twofold(3)};
    const Row limits{0x1p-899, -0x1p901, 0x1p-900, -0x1p902};
    const Row exceptional{0., -0., std::numeric_limits<double>::denorm_min(),
                          std::numeric_limits<double>::max()};
    for (const auto scale :
         {Twofold(0), Twofold(-1), Twofold(-.5), Twofold(2), Twofold(-2), Twofold(1. / 5),
          Twofold(1, 0x1p-400), Twofold(0x1p-900), Twofold(0x1p900)}) {
        verify(scale, ordinary, ordinary);
        verify(scale, ordinary, mixed);
        verify(scale, ordinary, limits);
        verify(scale, ordinary, exceptional);
        verify(scale, exceptional, ordinary);
    }
    std::mt19937_64 generator(471);
    const auto sample = [&] {
        const int exponent = static_cast<int>(generator() % 1101) - 550;
        const auto limb = [&](int e) {
            return std::ldexp(static_cast<double>(static_cast<std::int32_t>(generator())), e - 32);
        };
        return Twofold(limb(exponent), limb(exponent - 54));
    };
    for (int i = 0; i < 1024; ++i) {
        const Row a{sample(), sample(), sample(), sample()};
        const Row b{sample(), sample(), Twofold(sample().hi), -a[3]};
        verify(i % 2 ? sample() : Twofold(sample().hi), a, b);
    }
#else
    GTEST_SKIP() << "no packed variation implementation on this build";
#endif
}

TEST(RetainedArithmetic, CartesianGradientMatchesIndependentRationalValues) {
    using Jet = FirstOrder3<Twofold>;
    const auto x = Jet::Variable(3, 0);
    const auto y = Jet::Variable(4, 1);
    const auto z = Jet::Variable(12, 2);
    const auto value = sqrt(x * x + y * y + z * z) / (x + y);
    const std::array<Twofold, 4> expected{Twofold(13) / 7.0, Twofold(-148) / 637.0,
                                          Twofold(-141) / 637.0, Twofold(12) / 91.0};
    const std::array<Twofold, 4> actual{value.value, value.gradient[0], value.gradient[1],
                                        value.gradient[2]};
    for (int i = 0; i < 4; ++i) {
        const auto error = actual[i] - expected[i];
        EXPECT_LT(std::abs(error.hi) + std::abs(error.lo), 1e-29);
    }
}

TEST(RetainedArithmetic, BothChartsPublishTheSameRoundedAndRetainedGeometry) {
    for (const auto params : {KerrSchildParams::Schwarzschild(1), KerrSchildParams::Kerr(1, -.97),
                              KerrSchildParams::KerrNewman(1, .6, .4),
                              KerrSchildParams::DeSitter(.001), KerrSchildParams{1, 0, 0, .001}}) {
        KerrSchildFamily source(params);
        OutgoingKerrSchild outgoing(source);
        for (double z : {0., .75, -2.}) {
            Vec4 position;
            position(1) = 4.25;
            position(2) = -1.5;
            position(3) = z;
            Vec4 reflected = position;
            reflected(2) = -position(2);
            RetainedMetricSample base, sample;
            ASSERT_TRUE(source.EvaluateRetained(reflected, base));
            ASSERT_TRUE(outgoing.EvaluateRetained(position, sample));
            Metric4d metric, inverse;
            Tensor<Dual<double>, 4, 4, 4> derivative;
            outgoing.Evaluate(position, metric, derivative);
            ASSERT_TRUE(outgoing.InverseMetric(position, inverse));
            const auto check = [](Twofold expected, Twofold actual, Dual<double> published) {
                EXPECT_EQ(expected.hi, actual.hi);
                EXPECT_EQ(expected.lo, actual.lo);
                EXPECT_EQ(expected.Rounded(), published.real);
                EXPECT_EQ(0., published.dual);
            };
            constexpr double sign[] = {-1, 1, -1, 1};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    const double pair = sign[i] * sign[j];
                    check(base.metric(i, j) * pair, sample.metric(i, j), metric(i, j));
                    check(base.inverse(i, j) * pair, sample.inverse(i, j), inverse(i, j));
                    for (int k = 0; k < 4; ++k)
                        check(base.derivative(k, i, j) * (pair * sign[k]),
                              sample.derivative(k, i, j), derivative(k, i, j));
                }
        }
    }
}

TEST(RetainedArithmetic, CompleteCriticalMetricMatchesIndependentPrecisionWitnesses) {
    KerrSchildFamily ingoing(KerrSchildParams::Kerr(1.0, 0.998));
    OutgoingKerrSchild metric(ingoing);
    int low_part_mutants = 0;
    for (const auto& fixture : critical_fixture::metric_cases) {
        Vec4 position;
        for (int axis = 0; axis < 4; ++axis) position(axis) = fixture.position[axis];
        RetainedMetricSample sample;
        ASSERT_TRUE(metric.EvaluateRetained(position, sample));
        std::array<Twofold, 96> actual;
        int field = 0;
        for (int mu = 0; mu < 4; ++mu)
            for (int nu = 0; nu < 4; ++nu) actual[field++] = sample.metric(mu, nu);
        for (int mu = 0; mu < 4; ++mu)
            for (int nu = 0; nu < 4; ++nu) actual[field++] = sample.inverse(mu, nu);
        for (int axis = 0; axis < 4; ++axis)
            for (int mu = 0; mu < 4; ++mu)
                for (int nu = 0; nu < 4; ++nu) actual[field++] = sample.derivative(axis, mu, nu);
        for (int i = 0; i < field; ++i) {
            const auto& reference = fixture.fields[i];
            const Twofold expected(reference.hi, reference.lo);
            const double bound = 1e-27 * (1 + std::abs(reference.hi));
            const auto error = actual[i] - expected;
            EXPECT_LT(std::abs(error.hi) + std::abs(error.lo), bound) << i;
            const auto mutant = Twofold(actual[i].hi) - expected;
            if (std::abs(mutant.hi) + std::abs(mutant.lo) > bound) ++low_part_mutants;
        }
    }
    // Exact zeros do not have low parts. The remaining independent fields
    // must distinguish retained geometry from a scalar-only substitution.
    EXPECT_GT(low_part_mutants, 700);
}

}  // namespace sirius::test
