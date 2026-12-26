#pragma once

// The device abstraction of docs/ARCHITECTURE.md section 4: enumerate,
// report capabilities, load kernels, move buffers, dispatch. Everything
// above this seam is backend-agnostic; every vendor API is an adapter
// behind it. The first adapter is Vulkan compute (vulkan/), which alone
// reaches AMD, Intel, and NVIDIA silicon plus Lavapipe software fallback.

#include "sirius/base/error.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace sirius::backend {

enum class DeviceKind {
    kSoftware,       // CPU implementation behind a GPU API (Lavapipe, SwiftShader)
    kIntegratedGpu,  // shares system memory; the 2 GB budget class
    kDiscreteGpu,
    kOther,
};

[[nodiscard]] constexpr const char* ToString(DeviceKind kind) noexcept {
    switch (kind) {
        case DeviceKind::kSoftware:
            return "software";
        case DeviceKind::kIntegratedGpu:
            return "integrated";
        case DeviceKind::kDiscreteGpu:
            return "discrete";
        case DeviceKind::kOther:
            return "other";
    }
    return "unknown";
}

struct DeviceInfo {
    std::string name;
    std::string driver_name;
    std::string driver_info;
    DeviceKind kind = DeviceKind::kOther;
    std::uint32_t vendor_id = 0;
    std::uint32_t device_id = 0;
    std::uint32_t api_version = 0;
    std::uint32_t driver_id = 0;
    // Largest device-local heap, reported as inventory rather than used as an
    // allocation promise.
    std::uint64_t device_local_bytes = 0;
    // Largest heap addressable by the host-visible coherent memory types used
    // by this adapter. The memory governor derives its default budget from
    // this value.
    std::uint64_t render_memory_bytes = 0;
    // Whether fp64 kernels are available (precision ladder rung one).
    bool supports_fp64 = false;
    // Report actual shaderInt64 support; the Vulkan factory enables it when
    // opening a supported device, as it does for shaderFloat64.
    bool supports_int64 = false;
    bool preserves_fp32_denormals = false;
    bool rounds_fp32_to_nearest = false;
    bool rounds_fp64_to_nearest = false;
    bool preserves_fp32_signed_zero_inf_nan = false;
    // True only after this logical device enables the advertised FMA32 feature
    // with all required binary32 controls. Inventory alone cannot admit it.
    bool fma_fp32_enabled = false;
    // In-process ownership identity from VkPhysicalDeviceIDProperties. Missing
    // or ambiguous identities cannot admit reuse of an existing logical device.
    std::array<std::uint8_t, 16> device_uuid{};
    std::array<std::uint8_t, 16> driver_uuid{};
    bool operator==(const DeviceInfo&) const = default;
};

// Native expansion operations need both binary32 controls. The embedded
// integer implementation supplies their numerical semantics on other devices;
// inventory continues to report the actual hardware capabilities unchanged.
[[nodiscard]] inline bool RetainedUsesPortableArithmetic(const DeviceInfo& device) {
    return !device.preserves_fp32_denormals || !device.rounds_fp32_to_nearest;
}

// The factory and automatic backend selection share this precision contract.
// Keep the existing FP64 rung's conservative support/refusal boundary even
// though retained exact products no longer assume native binary64 accuracy.
[[nodiscard]] inline std::optional<std::string_view> RetainedArithmeticIssue(
    const DeviceInfo& device, bool fp64_products = false) {
#ifndef SIRIUS_HAS_RETAINED_COMPUTE
    if (RetainedUsesPortableArithmetic(device))
        return "device lacks binary32 subnormal preservation or round-to-nearest control";
#endif
    if (fp64_products && (!device.supports_fp64 || !device.rounds_fp64_to_nearest))
        return "device lacks binary64 products or round-to-nearest control";
    return std::nullopt;
}

// Opaque per-device handles; values are indices into the owning device's
// tables and are meaningless across devices.
struct KernelHandle {
    std::uint32_t value = 0;
};

struct BufferHandle {
    std::uint32_t value = 0;
};

enum class BufferUsage {
    kStorage,  // read-write structured data
    kUniform,  // small read-only parameter blocks
};

// Host wall-clock intervals, not GPU timestamps. submit_wait_ms retains the
// queue-submit/completion interval used by the physical dispatch governor;
// driver work deferred until submission is included. The other intervals
// explain successful Dispatch calls and must not be used as GPU work times.
// Failed calls may contain partial observations; callers must check the result.
struct DispatchTiming {
    double submit_wait_ms = 0.0;
    double pipeline_setup_ms = 0.0;  // Cache lookup and any pipeline/layout creation.
    double command_setup_ms = 0.0;   // Descriptors and command recording.
    double cleanup_ms = 0.0;         // Command/descriptor release after completion.
    double total_ms = 0.0;           // Pipeline lookup through command/descriptor release.
    bool pipeline_created = false;
    // Device time between markers around the commands, when the queue reports
    // one. It leaves out the wait before the device starts and after it ends,
    // but includes any pre-emption between the markers.
    std::optional<double> device_ms;
};

// The time to hold against a watchdog limit. Host time also grows when the
// calling thread is descheduled, which no smaller submission can prevent.
// Without a device time that fits inside the host interval, host time decides.
[[nodiscard]] inline double GovernedSubmissionMs(const DispatchTiming& timing) {
    const bool usable =
        timing.device_ms && *timing.device_ms > 0 && *timing.device_ms <= timing.submit_wait_ms;
    return usable ? *timing.device_ms : timing.submit_wait_ms;
}

struct ComputeDispatch {
    KernelHandle kernel;
    std::span<const BufferHandle> buffers;
    std::uint32_t groups_x = 1, groups_y = 1, groups_z = 1;
};

// Two independent commands share one synchronous queue submission. The complete
// host interval belongs to the pair; it cannot be attributed to either kernel.
struct IndependentPairTiming {
    DispatchTiming combined;
    std::uint32_t pipeline_creations = 0;
};

// One compute device. Synchronous by design at this seam: a Dispatch
// returns when results are readable. Tile-level parallelism lives above
// (the scheduler overlaps tiles, not intra-tile commands), which keeps
// every adapter simple enough to verify against the CPU reference.
class ComputeDevice {
  public:
    virtual ~ComputeDevice() = default;

    [[nodiscard]] virtual const DeviceInfo& Info() const noexcept = 0;

    // SPIR-V module with a single compute entry point named "main"
    // (slangc renames every entry point to "main" on SPIR-V emission).
    [[nodiscard]] virtual base::Expected<KernelHandle> LoadKernel(
        std::span<const std::uint32_t> spirv) = 0;

    [[nodiscard]] virtual base::Expected<BufferHandle> CreateBuffer(std::uint64_t size_bytes,
                                                                    BufferUsage usage) = 0;

    // Query the actual allocation required by the same descriptor as CreateBuffer.
    // No explicit device memory is allocated; resident bytes/owned handles stay unchanged.
    [[nodiscard]] virtual base::Expected<std::uint64_t> RequiredBufferAllocationBytes(
        std::uint64_t size_bytes, BufferUsage usage) = 0;

    [[nodiscard]] virtual base::Expected<void> WriteBuffer(BufferHandle buffer,
                                                           std::span<const std::byte> data) = 0;

    [[nodiscard]] virtual base::Expected<void> ReadBuffer(BufferHandle buffer,
                                                          std::span<std::byte> out) = 0;

    // Copy the prefix of each row to the same offset in a strided host buffer.
    // Bytes after each prefix are unspecified. Return the number of bytes
    // copied, including any padding read by the contiguous fallback.
    [[nodiscard]] virtual base::Expected<std::size_t> ReadBufferRowPrefixes(
        BufferHandle buffer, std::span<std::byte> out, std::size_t, std::size_t) {
        const auto result = ReadBuffer(buffer, out);
        if (!result) return std::unexpected(result.error());
        return out.size();
    }

    // Binds `buffers` to descriptor set 0, bindings 0..N-1 in order, and
    // dispatches the given workgroup counts.
    [[nodiscard]] virtual base::Expected<void> Dispatch(
        KernelHandle kernel, std::span<const BufferHandle> buffers, std::uint32_t groups_x,
        std::uint32_t groups_y, std::uint32_t groups_z, DispatchTiming* timing = nullptr) = 0;

    // Ask for DispatchTiming::device_ms from now on. False if the device has no
    // usable counter; dispatches then carry host time only.
    virtual bool EnableDeviceTiming() { return false; }

    [[nodiscard]] virtual bool SupportsIndependentPair() const noexcept { return false; }
    // All bound buffers must be disjoint. Both results are readable on success;
    // no result may be consumed after a failure. The owner serializes this with
    // all other device work, just as with Dispatch.
    [[nodiscard]] virtual base::Expected<void> DispatchIndependentPair(
        const std::array<ComputeDispatch, 2>&, IndependentPairTiming* timing = nullptr) {
        if (timing) *timing = {};
        return base::Fail(base::ErrorDomain::kDevice, "dispatch independent compute pair",
                          "device does not support a shared submission");
    }

    // Bound actual explicit device allocations, including adapter-required
    // padding. Lowering below already resident bytes must fail without changing
    // the prior limit. Driver-internal allocations remain outside this count.
    [[nodiscard]] virtual base::Expected<void> SetBufferAllocationLimit(std::uint64_t bytes) = 0;
    [[nodiscard]] virtual std::uint64_t BufferAllocationBytes() const noexcept = 0;

    // Optional mutation visibility for a serialized owner. A known epoch is
    // nonzero and advances once for each admitted WriteBuffer attempt and each
    // admitted dispatch attempt binding this buffer (even read-only bindings/failures).
    // Reads do not advance it. Unknown completion or exhaustion returns nullopt.
    // Compare expected advances; this does not lock out concurrent writers.
    [[nodiscard]] virtual std::optional<std::uint64_t> BufferMutationEpoch(
        BufferHandle) const noexcept {
        return std::nullopt;
    }
};

// Enumerates Vulkan-visible devices (empty vector when no loader or ICD is
// present; that is a decline, not an error).
[[nodiscard]] base::Expected<std::vector<DeviceInfo>> EnumerateVulkanDevices();

#ifdef SIRIUS_HAS_PACKAGED_SOFTWARE_VULKAN
struct ProviderFileIdentity {
    std::string path;
    std::uint64_t bytes;
    std::string sha256;
};

struct PackagedVulkanProvider {
    ProviderFileIdentity driver;
    ProviderFileIdentity llvm;
};

// Available after the packaged provider and its LLVM dependency were verified.
[[nodiscard]] std::optional<PackagedVulkanProvider> GetPackagedVulkanProvider();
#endif

// Resolves SIRIUS_VULKAN_DEVICE as a strict zero-based index into `devices`.
// An unset selector chooses index zero; malformed and out-of-range selectors
// decline rather than silently targeting different silicon.
[[nodiscard]] base::Expected<std::size_t> ResolveVulkanDeviceIndex(
    std::span<const DeviceInfo> devices);

enum class VulkanPipelineOptimization { kDefault, kDisabled };

// Opens device `index` as enumerated by EnumerateVulkanDevices.
[[nodiscard]] base::Expected<std::unique_ptr<ComputeDevice>> CreateVulkanDevice(std::size_t index);
[[nodiscard]] base::Expected<std::unique_ptr<ComputeDevice>> CreateVulkanDevice(
    std::size_t index, VulkanPipelineOptimization optimization);

}  // namespace sirius::backend
