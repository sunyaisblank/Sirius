#include "sirius/app/cli/camera_sequence.h"
#include "sirius/app/cli/cli_output.h"
#include "sirius/app/cli/render_command.h"
#include "sirius/app/config/config_loader.h"
#include "sirius/app/config/session_config_adapter.h"
#include "sirius/base/atomic_file.h"
#include "sirius/base/windows_workload.h"
#include "sirius/render/exr_writer.h"
#include "sirius/render/png_writer.h"
#include "sirius/render/session/render_session.h"

#include <nlohmann/json.hpp>

#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace sirius::app {
namespace {
namespace fs = std::filesystem;

bool ValidPattern(const std::string& pattern, bool series, const char* extension) {
    if (fs::path(pattern).extension() != extension) return false;
    const auto pos = pattern.find("{frame}");
    if (!series) return pos == std::string::npos;
    return pos != std::string::npos && pattern.find("{frame}", pos + 1) == std::string::npos &&
           pattern.find_first_of("/\\", pos) == std::string::npos;
}

std::string FramePath(std::string path, int index) {
    const auto pos = path.find("{frame}");
    if (pos != std::string::npos) {
        std::ostringstream number;
        number << std::setfill('0') << std::setw(8) << index;
        path.replace(pos, 7, number.str());
    }
    return path;
}

// Publish only a complete PNG and never replace a file created during decoding.
// The staged name is unique, so one left by a killed run cannot block the next.
bool Publish(const std::string& path, const render::ImageBufferRGBA& image, int workers) {
    std::random_device random;
    const fs::path staged = fs::path(path).parent_path() /
                            std::format(".sirius-{:08x}{:08x}.developing.png", random(), random());
    std::error_code ec;
    const bool written = render::PNGWriter::WriteRgba(staged.string(), image.width, image.height,
                                                      image.pixels.data(), workers);
    if (written) fs::create_hard_link(staged, path, ec);
#if defined(_WIN32)
    // exFAT and FAT32 have no hard links. Without the replace flag a move also
    // refuses an existing target.
    if (written && ec &&
        MoveFileExW(base::LongPathSafe(staged).c_str(), base::LongPathSafe(path).c_str(), 0))
        ec.clear();
#endif
    const bool published = written && !ec;
    fs::remove(staged, ec);
    return published;
}
}  // namespace

int RenderCommand::ExecuteDevelop(const std::string& input, const SiriusConfig& grade,
                                  const GlobalOptions& globals) {
    auto fail = [&](const std::string& message) {
        return cli_output::CommandFailure(globals.json_output, "develop", message);
    };
    // Publish stages beside the target, so stop between frames, not inside one.
    const base::InterruptScope interrupt;
    std::optional<CameraSequence> program;
    if (sequence_path_) {
        std::ifstream file(*sequence_path_);
        if (!file) return fail("cannot open sequence " + *sequence_path_);
        // The grade consumes no ray geometry. Accept source programs from
        // every supported disk extent, even when no render flags are present.
        auto parsed = CameraSequence::Read(file, std::nextafter(core::kDiskEscapeFloorM, 0.f));
        if (!parsed) return fail(parsed.error());
        program = std::move(*parsed);
    }
    const bool series = program || frame_range_;
    if (plan_sequence_ && !series) return fail("development planning needs --frames or --sequence");
    const auto& output = grade.render.output_path;
    if (!ValidPattern(input, series, ".exr") || !ValidPattern(output, series, ".png"))
        return fail(series ? "expected one {frame} in both .exr and .png filenames"
                           : "expected input.exr and -o output.png");
    const int limit = program ? program->Frames() : 100000000;
    const auto [first, end] = frame_range_.value_or(std::pair{0, program ? limit : 1});
    if (first < 0 || first >= end || end > limit) return fail("invalid development frame range");

    int width = 0, height = 0;
    double fps = program ? program->Fps() : 0;
    // Check the whole range before writing, then recheck each decoded frame.
    for (bool inspect : {true, false}) {
        if (!inspect && plan_sequence_) break;
        for (int i = first; i < end; ++i) {
            if (base::StopRequested()) return fail("interrupted");
            const auto source = FramePath(input, i);
            const auto target = FramePath(output, i);
            std::error_code ec;
            if (fs::symlink_status(target, ec).type() != fs::file_type::not_found)
                return fail("output exists or is inaccessible: " + target);
            auto exposure = render::ReadLinearExposure(source, inspect);
            if (!exposure) return fail(source + ": " + exposure.error());
            auto& image = exposure->image;
            if (!width) {
                width = image.width;
                height = image.height;
            }
            if (width != image.width || height != image.height)
                return fail(source + ": frame dimensions changed");
            int index = i;
            if (series || !exposure->sequence_frame.empty()) {
                const auto data = nlohmann::json::parse(exposure->sequence_frame, nullptr, false);
                if (!data.contains("frame") || !data["frame"].is_number_integer() ||
                    data["frame"] < 0 || data["frame"] >= 100000000 ||
                    (series && data["frame"] != i) || !data.contains("fps") ||
                    !data["fps"].is_number() || data["fps"] <= 0)
                    return fail(source + ": missing or incorrect frame metadata");
                index = data["frame"].get<int>();
                const double rate = data["fps"].get<double>();
                if (!fps) fps = rate;
                if (fps != rate) return fail(source + ": inconsistent frame rate");
            }
            auto frame = grade;
            // The source projection owns the display boundary even if the
            // new grade program switches cameras or supplies no lens.
            if (exposure->camera_model == core::LensName(core::LensType::Equirectangular))
                frame.observer.lens_model = exposure->camera_model;
            if (program) {
                const auto sampled = program->Sample(grade, i);
                frame.postprocess = sampled.postprocess;
                frame.film = sampled.film;
            }
            frame.render.output_path = target;
            const auto errors = ConfigLoader::Validate(frame);
            if (!errors.empty()) return fail(source + ": " + errors.front());
            auto session = MakeSessionConfig(frame);
            if (!session) return fail(session.error().Description());
            if (fps) {
                auto& timing = session->frame_timing.emplace();
                timing.index = index;
                timing.fps = fps;
            }
            if (auto issue = render::SessionConfigIssue(*session)) return fail(*issue);
            if (inspect) continue;
            render::ApplySessionDisplayPipeline(image.pixels, width, height, *session);
            if (!Publish(target, image, render::DisplayWorkers(*session)))
                return fail("cannot publish " + target);
        }
    }
    if (globals.json_output) {
        nlohmann::json report = {{"state", plan_sequence_ ? "Planned" : "Complete"},
                                 {"success", true},
                                 {"first", first},
                                 {"end", end},
                                 {"frames", end - first},
                                 {"width", width},
                                 {"height", height}};
        if (series) report["fps"] = fps;
        std::cout << report.dump() << '\n';
    } else {
        std::cout << (plan_sequence_ ? "Planned " : "Developed ") << end - first << " frame(s) at "
                  << width << "x" << height << '\n';
    }
    return 0;
}
}  // namespace sirius::app
