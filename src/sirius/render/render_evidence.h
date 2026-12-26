#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>

namespace sirius::render {

struct SessionConfig;
struct VulkanRenderStats;

inline constexpr std::string_view kSceneEvidencePrefix = "[Session] Scene evidence: ";
inline constexpr std::string_view kSourceSceneEvidencePrefix = "[Vulkan] Source scene evidence: ";
inline constexpr std::string_view kVulkanEvidencePrefix = "[Vulkan] Render evidence: ";

// Typed configuration, actual source ownership and measured completion are
// separate records. Native protocol controls bind the writers to the verifier.
[[nodiscard]] std::string SessionSceneEvidenceJson(const SessionConfig& config,
                                                   std::size_t point_star_count);
[[nodiscard]] std::string SequenceFrameJson(const SessionConfig& config);
[[nodiscard]] std::string VulkanRenderEvidenceJson(const SessionConfig& config,
                                                   const VulkanRenderStats& stats);

enum class TilePreviewFailure { Callback, Snapshot, VulkanTile };
void ReportTilePreviewFailure(TilePreviewFailure failure);

// A finished frame that left failed rays out of its pixel means.
void ReportFailedSamples(std::uint64_t samples, std::uint64_t lost_pixels);

}  // namespace sirius::render
