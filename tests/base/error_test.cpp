// Postconditions verified here: Expected propagates values untouched, Fail
// carries domain, operation, and detail to the caller, and Description
// formats all three for an operator.

#include "sirius/base/error.h"

#include "sirius/base/windows_workload.h"

#include <gtest/gtest.h>

#include <cstdint>
#include <string>

namespace {

using sirius::base::ErrorDomain;
using sirius::base::Expected;
using sirius::base::Fail;

Expected<int> ParsePositive(int value) {
    if (value <= 0) {
        return Fail(ErrorDomain::kConfiguration, "parse positive integer", std::to_string(value));
    }
    return value;
}

TEST(Error, ExpectedPropagatesValue) {
    const auto result = ParsePositive(7);
    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(*result, 7);
}

TEST(Error, FailCarriesDomainOperationAndDetail) {
    const auto result = ParsePositive(-3);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().domain(), ErrorDomain::kConfiguration);
    EXPECT_EQ(result.error().operation(), "parse positive integer");
    EXPECT_EQ(result.error().detail(), "-3");
}

TEST(Error, DescriptionNamesDomainOperationAndDetail) {
    const auto result = ParsePositive(0);
    ASSERT_FALSE(result.has_value());
    EXPECT_EQ(result.error().Description(), "configuration: parse positive integer: 0");
}

}  // namespace

#if defined(_WIN32)
namespace {

using sirius::base::AdmitMemory;
using sirius::base::LowImpactMask;
using sirius::base::RenderDemand;
using sirius::base::RequiredRenderBytes;

constexpr std::uint64_t kGiB = std::uint64_t{1} << 30;

RenderDemand Still(int width, int height) {
    RenderDemand demand;
    demand.width = width;
    demand.height = height;
    demand.samples = 64;
    demand.threads = 16;
    demand.sky_texels = 6000ull * 3000;  // The shipped star field.
    return demand;
}

TEST(WindowsWorkload, SmallRenderNeedsFarLessThanTheOldTwelveGiB) {
    // A 320x180 CPU render was measured to peak near 0.18 GiB.
    const auto need = RequiredRenderBytes(Still(320, 180));
    EXPECT_GT(need, kGiB * 18 / 100);
    EXPECT_LT(need, 2 * kGiB);
}

TEST(WindowsWorkload, EstimateGrowsWithTheWorkAndNeverWraps) {
    const auto hd = RequiredRenderBytes(Still(1920, 1080));
    EXPECT_GT(RequiredRenderBytes(Still(3840, 2160)), hd);
    auto demand = Still(1920, 1080);
    demand.orbit_cache_bytes = 4 * kGiB;
    EXPECT_GE(RequiredRenderBytes(demand), hd + 4 * kGiB);
    demand.orbit_cache_bytes = UINT64_MAX;
    EXPECT_GE(RequiredRenderBytes(demand), 1024 * kGiB);
}

TEST(WindowsWorkload, AdmissionKeepsTwoGiBFreeAndCapsTheJob) {
    const auto exact = AdmitMemory(kGiB, 3 * kGiB, 3 * kGiB);
    EXPECT_TRUE(exact.admitted);
    EXPECT_EQ(exact.cap, kGiB);
    EXPECT_FALSE(AdmitMemory(kGiB, 3 * kGiB - 1, 64 * kGiB).admitted);
    EXPECT_FALSE(AdmitMemory(kGiB, 64 * kGiB, 3 * kGiB - 1).admitted);  // Commit binds too.
    EXPECT_EQ(AdmitMemory(kGiB, 128 * kGiB, 128 * kGiB).cap, 36 * kGiB);
    const auto full = AdmitMemory(0, kGiB, kGiB);
    EXPECT_FALSE(full.admitted);
    EXPECT_EQ(full.cap, 0u);
}

TEST(WindowsWorkload, RetainedVulkanStillNeedsTwelveGiBFree) {
    auto demand = Still(128, 128);
    demand.vulkan = true;
    const auto need = RequiredRenderBytes(demand);
    EXPECT_FALSE(AdmitMemory(need, 12 * kGiB - 1, 64 * kGiB).admitted);
    EXPECT_TRUE(AdmitMemory(need, 12 * kGiB, 64 * kGiB).admitted);
}

TEST(WindowsWorkload, LowImpactKeepsHalfTheProcessorsAndRepeatsSafely) {
    EXPECT_EQ(LowImpactMask(0xFFFF, 0xFFFF), 0xFFu);
    EXPECT_EQ(LowImpactMask(0xFF, 0xFFFF), 0xFFu);  // The worker applies it again.
    EXPECT_EQ(LowImpactMask(0x3, 0xFFFF), 0x3u);    // Never widened.
    EXPECT_EQ(LowImpactMask(0x1, 0x1), 0x1u);
}

}  // namespace
#endif
