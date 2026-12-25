#pragma once

// The `render` command: parses render flags into the config tree and drives the
// FSM RenderSession to written output. Ported from CRCL002A.h.

#include "sirius/app/cli/command_router.h"
#include "sirius/base/windows_workload.h"

#include <expected>
#include <optional>

namespace sirius::render {
class StarfieldTexture;
class OrbitCache;
struct SessionConfig;
}  // namespace sirius::render

namespace sirius::app {

class CameraSequence;

#if defined(_WIN32)
// What one resolved still holds, for base::AdmitRender.
[[nodiscard]] base::RenderDemand SessionDemand(const render::SessionConfig& session);
#endif

// Renders an image via the CPU geodesic tracer.
class RenderCommand : public Command {
  public:
    std::string Name() const override { return "render"; }
    std::string Description() const override { return "Render an image"; }
    std::string Usage() const override;

    int Execute(const std::vector<std::string>& args, const GlobalOptions& globals,
                SiriusConfig& config) override;

  private:
    // Parse render-specific flags into config. Sets gpu_backend_requested_ when
    // an explicit GPU backend is selected.
    std::expected<void, std::string> ParseArgs(const std::vector<std::string>& args,
                                               SiriusConfig& config, bool develop = false);
    int ExecuteDevelop(const std::string& input, const SiriusConfig& grade,
                       const GlobalOptions& globals);

    // Print a human-readable configuration summary.
    void PrintConfig(const SiriusConfig& config, bool verbose);

    struct Frame {
        int index;
        int first;
        int end;
        const CameraSequence& program;
        std::shared_ptr<render::StarfieldTexture> texture;
        std::shared_ptr<render::OrbitCache> orbit_cache;
        bool thermal;
        bool direct;
        bool streamed;
        bool grouped;
    };
    int ExecuteSequence(const SiriusConfig& config, const GlobalOptions& globals);
    std::optional<std::string> sequence_path_;
    std::optional<std::string> scene_sequence_;  // Frames described by --scene.
    std::size_t orbit_budget_ = 0;
    std::optional<std::string> map_path_;
    bool adaptive_orbit_ = false;
    bool load_map_ = false;
    bool plan_sequence_ = false;
    bool pose_runs_ = false;
    bool map_runs_ = false;
    std::optional<std::string> shot_name_;
    std::optional<std::pair<int, int>> frame_range_;

    // Configure and run the render session; returns the process exit code.
    // `use_vulkan` routes the session onto the Vulkan render path.
    int ExecuteSession(const SiriusConfig& config, const GlobalOptions& globals, bool use_vulkan,
                       std::optional<Frame> frame = std::nullopt);

    // Set when --gpu or --backend vulkan selects the Vulkan backend. The Vulkan
    // render path runs when a device is present and declines cleanly when not.
    bool gpu_backend_requested_ = false;
};

}  // namespace sirius::app
