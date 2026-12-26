// The render command. Ported from CRCL002A.cpp.

#include "sirius/app/cli/render_command.h"

#include "sirius/app/cli/camera_sequence.h"
#include "sirius/app/cli/cli_output.h"
#include "sirius/app/config/config_loader.h"
#include "sirius/app/config/session_config_adapter.h"
#include "sirius/app/scene/scene_file.h"
#include "sirius/base/windows_workload.h"
#include "sirius/render/session/render_session.h"

#ifdef SIRIUS_HAS_VULKAN_BACKEND
#include "sirius/backend/device.h"
#include "sirius/render/vulkan_renderer.h"
#endif

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace sirius::app {

namespace cli = cli_output;

namespace {

bool IsGpuBackendName(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return name == "gpu" || name == "vulkan";
}

int ParseInteger(const std::string& text) {
    std::size_t consumed = 0;
    int value = 0;
    try {
        value = std::stoi(text, &consumed);
    } catch (const std::exception&) {
        consumed = 0;
    }
    if (text.empty() || consumed != text.size()) {
        throw std::invalid_argument("expected a whole number, got '" + text + "'");
    }
    return value;
}

double ParseDouble(const std::string& text) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::invalid_argument("expected one finite number");
    }
    return value;
}

float ParseFloat(const std::string& text) {
    const double value = ParseDouble(text);
    if (value < -std::numeric_limits<float>::max() || value > std::numeric_limits<float>::max()) {
        throw std::out_of_range("outside the float range");
    }
    return static_cast<float>(value);
}

}  // namespace

#if defined(_WIN32)
base::RenderDemand SessionDemand(const render::SessionConfig& session) {
    base::RenderDemand demand;
    demand.width = session.width;
    demand.height = session.height;
    demand.samples = session.samples_per_pixel;
    demand.threads = session.thread_count;
    // The bundled sky, assets/Starfield.png, is 6000 x 3000. Point stars replace it.
    if (session.point_starfield)
        demand.catalogue_stars = session.point_starfield_config.star_count;
    else if (!session.sky_path.empty())
        demand.sky_texels = render::SkyAdmissionTexels(session.sky_path);
    else
        demand.sky_texels = 6000ULL * 3000ULL;
    demand.vulkan = session.backend == render::RenderBackend::Vulkan;
    return demand;
}
#endif

std::string RenderCommand::Usage() const {
    return R"(Usage: sirius render [options]

Render a black hole visualization using geodesic ray tracing.

Display development:
  --develop <file.exr>      First option. Apply display settings to Sirius EXR without tracing.
                            Use -o <file.png> and optionally --frames or --sequence with
                            {frame} in both filenames. Only display tracks are applied.
                            Add --plan-sequence to check headers and grades without writing.

Sequence Options:
  --sequence <file>         Camera tracks or shots in JSON. Use {frame} in the output filename.
  --scene <file>            A *.sirius.json scene (docs/SCENES.md). Later flags override it
  --export-scene <file>     Write the settings and --sequence as a scene, without rendering
  --plan-sequence           Check the selected range and estimate orbit reuse without rendering
  --map-runs                Include reusable orbit map identities and file sizes in a JSON plan
  --pose-runs               Include pose and spatial sample runs in a JSON sequence plan
  --orbit-map-in <file>     Verify and load a saved backend-specific map for the selected range
  --orbit-map-out <file>    Save the first completed map without overwriting
  --adaptive-orbit-mib <MiB> Reuse maps that fit, stream compatible oversized shutters
  --orbit-cache-mib <MiB>   Reuse Kerr-Schild or CPU Ellis rays across compatible rotations
  --shot <name>             Render one named shot using global frame numbers
  --frames <first> <end>    Zero-based range with exclusive end (default: whole sequence)
  --camera-roll <deg>       Roll the film and pupil about the optical axis
  --azimuth <deg>           Observer azimuth (-360 to 360)
  --sky <file>              Sky image, twice as wide as high (PNG, JPEG, HDR or EXR)
  --sky-gain N              Linear brightness of the observer sky (default 1)
  --opposite-sky-gain N     Linear brightness of the opposite sky (default 1)
  --sky-rotation Y P R      Texture sky yaw, pitch and roll in degrees
  --opposite-sky-rotation Y P R  Far-side texture orientation for a two-sheet wormhole

Basic Options:
  -o, --output <path>       Output .png, .ppm or .exr file (default: sirius.png)
  --quality <name>          draft (default): 1280x720, 16 samples
                            standard: 1920x1080, 64 samples
                            final: 3840x2160, 256 samples
                            An explicit -w, -h or -s always wins
  -w, --width <n>           Image width (default: 1280)
  -h, --height <n>          Image height (default: 720); -h on its own shows help
  -s, --samples <n>         Samples per pixel (default: 16)
  -t, --tile-size <n>       Tile size in pixels (default: 64)
  -m, --metric <name>       Metric (see 'sirius info metrics'): Minkowski, Schwarzschild,
                            Kerr, Reissner-Nordstrom, Kerr-Newman, de-Sitter,
                            Schwarzschild-de-Sitter, Morris-Thorne, Alcubierre
  --mass <length>           Metric mass M in geometric coordinate units (0 when absent;
                            otherwise 0.1-100)
  -d, --distance <r>        Observer coordinate radius (5M-1000M for mass metrics;
                            5L-1000L for governed exotic metrics; default: 50)
  -i, --inclination <deg>   Observer inclination (default: 80)
  --charge <Q/M>            Reissner-Nordstrom or Kerr-Newman charge ratio (0-0.999)
  --lambda <value>          Positive cosmological constant for de-Sitter or Schwarzschild-de-Sitter
                            (default with either metric: 0.0001)
  -a, --spin <a/M>          Dimensionless black-hole spin, -0.998 to 0.998 (default: 0).
                            Selects Kerr when no --metric is given. The disk orbits
                            towards +phi, so negative spin is a retrograde disk (Kerr)
  --retrograde              Make the given Kerr spin counter-rotate against the disk
  --fov <deg>               Camera field of view (default: 60)
  --lens <name>             Lens: Pinhole, ThinLens, Fisheye (360 deg), Equirectangular (180 deg)
  --focal-length <mm-eq>    Thin-lens focal length; selects ThinLens (50 mm-eq = 1 lens unit)
  --aperture <f-number>     Thin-lens aperture; selects ThinLens (default: 2.8)
  --focus-distance <length> Thin-lens focus distance in geometric coordinate units
                            and selects ThinLens (default: 50)
  --temperature-model <m>   Disk temperature model: NovikovThorne (NT) or
                            ShakuraSunyaev (SS) (default: NovikovThorne)
  --disk-outer-m <R>        Disk outer radius in M (11 < R < 200, default 20)
  --disk-temperature <T>    Disk temperature at 1.5 times the inner edge in Kelvin
                            (default: 50000)
  --color-mode <name>       TrueColor (default, visible-band brightness),
                            Bolometric (earlier g^4 T^4 look), TemperatureMap,
                            RedshiftMap, or Polarisation
                            (Narrowband is reserved and declines)
  --throat-radius <b0>      Morris-Thorne Ellis throat radius, 0.1..1000 (default: 1.0)
  --wormhole-topology <t>   OneSheetCapture (dark throat) or TwoSheet (traversing)
  --warp-velocity <vs>      Alcubierre-only warp velocity (default: 0.5)
  --bubble-radius <R>       Alcubierre-only bubble radius (default: 1.0)
  --bubble-sigma <1/length> Alcubierre inverse wall scale (default: 0.5;
                            0.1 <= sigma*R <= 100)

Post-Processing:
  --exposure <e>            Exposure value (default: 1.0)
  --bloom <intensity>       Bloom intensity 0-1 (default: 0.3)
  --bloom-threshold <t>     Bloom brightness threshold; enables bloom (default: 0.3)
  --contrast <c>            Contrast adjustment (default: 1.0)
  --saturation <s>          Saturation adjustment (default: 1.0)
  --tonemapper <name>       Tonemapper: ACESFit, Reinhard, Filmic, Uncharted2,
                            None, Linear (default: ACESFit; not an ACES Output Transform)
  --no-bloom                Disable bloom post-processing

Volumetric Disk (3D accretion disk with thickness):
  --volumetric              Enable volumetric disk rendering
  --h-over-r <ratio>        Inner-edge H/r in [0.01,0.5]; enables volume (default: 0.1)
  --h-power <exp>           Flaring exponent; enables volume (default: 0.25)
  --tau <depth>             Inner-edge vertical optical depth; enables volume (default: 10.0)
  --vol-samples <n>         Ray marching samples; enables volume (default: 64)
  --turbulence              Enable deterministic procedural density perturbations (not GRMHD)
  --corona                  Decline: spectral covariant Compton transfer is not represented
  --no-disk                 Disable accretion-disk emission (already off for metrics
                            without a disk model)

Temporal Disk (declared but fail-closed):
  --motion-blur             Request covariant temporal transfer (not represented; rejected).
                            Stills decline it. For camera or disk-clock motion blur use
                            --sequence with a "shutter" entry
  --shutter-time <t>        Requested exposure interval in geometric units (default: 0.1)
  --motion-samples <n>      Requested temporal samples (default: 3)

Film-Inspired Display Finish:
  --film                    Enable the bounded display finish
  --film-preset <name>      Preset: Interstellar, SpaceOdyssey2001, LiftedShadows
                            (art: raised blacks only; default: Interstellar)
  --grain <intensity>       Override preset grain intensity; enables finish
  --halation <strength>     Override preset halation strength; enables finish
  --vignette <strength>     Override preset vignette strength; enables finish

DNGR Physics (default off; the pinned render is unchanged):
  --beams                   Propagate ray bundles (geodesic deviation) on the live path (P2)
  --starfield <mode>        Star field: 'point' (beam-filtered point sources, P3) or
                            'texture' (default equirectangular lookup)
  --doppler-beaming <on|off> Disk Doppler asymmetry: 'on' (full physics, default) or
                            'off' (suppressed, the Interstellar look, P4)
  --camera-beta <f[,u,r]>   Camera four-velocity beta as forward[,up,right], |beta|<1 (P5)

Presets:
  --cinematic               Enable cinematic defaults (volumetric, bloom, high exposure).
                            Explicit options win in any order

Resources:
  --low-impact              Below-normal priority on half the processors (Windows;
                            or set SIRIUS_LOW_IMPACT=1)

Backend:
  --cpu                     Force CPU rendering (the reference path)
  --no-gpu                  Alias of --cpu
  --gpu                     Render on the Vulkan backend (declines if no device)
  --backend <name>          Select backend: auto (default: the fast CPU path when the
                            scene qualifies, else the fastest correct one), cpu, vulkan

Examples:
  sirius render
  sirius render -a 0.9 --quality standard -o kerr.png
  sirius render --quality final --cinematic -o cinematic.png
  sirius render --volumetric --h-over-r 0.15 -o volumetric.png
)";
}

int RenderCommand::Execute(const std::vector<std::string>& args, const GlobalOptions& globals,
                           SiriusConfig& config) {
    // Command objects are reusable through the router/test seam. Backend intent
    // belongs to this invocation and must never leak from an earlier --gpu run.
    sequence_path_.reset();
    map_path_.reset();
    load_map_ = false;
    orbit_budget_ = 0;
    adaptive_orbit_ = false;
    plan_sequence_ = false;
    pose_runs_ = false;
    map_runs_ = false;
    frame_range_.reset();
    shot_name_.reset();
    gpu_backend_requested_ = IsGpuBackendName(config.backend.preferred);
    if (!args.empty() && args.front() == "--develop") {
        if (args.size() < 3)
            return cli::CommandFailure(globals.json_output, "arguments",
                                       "expected --develop input.exr -o output.png");
        auto grade = SiriusConfig::Defaults();
        grade.postprocess = config.postprocess;
        grade.film = config.film;
        grade.backend.preferred = "cpu";
        grade.render.output_path.clear();
        if (auto parsed = ParseArgs({args.begin() + 2, args.end()}, grade, true); !parsed)
            return cli::CommandFailure(globals.json_output, "arguments", parsed.error());
        return ExecuteDevelop(args[1], grade, globals);
    }
    // A scene replaces the picture settings before flags are read, so flags win.
    scene_sequence_.reset();
    std::vector<std::string> flags = args;
    std::string scene_path, export_path;
    for (const auto& [name, value] :
         {std::pair{"--scene", &scene_path}, std::pair{"--export-scene", &export_path}}) {
        const auto at = std::ranges::find(flags, name);
        if (at == flags.end()) continue;
        if (at + 1 == flags.end() || std::ranges::count(flags, name) > 1)
            return cli::CommandFailure(globals.json_output, "arguments",
                                       std::string(name) + " takes one file, once");
        *value = *(at + 1);
        flags.erase(at, at + 2);
    }
    if (!scene_path.empty()) {
        if (std::ranges::find(flags, "--mass") != flags.end())
            return cli::CommandFailure(globals.json_output, "arguments",
                                       "scene lengths are in M; --mass cannot be used");
        const auto loaded = scene::LoadScene(scene_path, {{std::filesystem::current_path()}});
        if (!loaded) return cli::CommandFailure(globals.json_output, "scene", loaded.error());
        scene::ApplyScene(*loaded, config);
        scene_sequence_ = loaded->sequence;
        gpu_backend_requested_ = IsGpuBackendName(config.backend.preferred);
    }
    if (auto parsed = ParseArgs(flags, config); !parsed)
        return cli::CommandFailure(globals.json_output, "arguments", parsed.error());
    if (scene_sequence_ && sequence_path_)
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "this scene has its own frames; drop --sequence");
    if (!export_path.empty()) {
        auto sequence = scene_sequence_;
        if (sequence_path_) {
            std::ifstream file(*sequence_path_, std::ios::binary);
            if (!file)
                return cli::CommandFailure(globals.json_output, "scene",
                                           "cannot open sequence " + *sequence_path_);
            std::ostringstream text;
            text << file.rdbuf();
            sequence = text.str();
        }
        const auto converted = scene::ConvertToScene(config, sequence);
        if (!converted) return cli::CommandFailure(globals.json_output, "scene", converted.error());
        if (std::filesystem::exists(export_path))
            return cli::CommandFailure(globals.json_output, "scene",
                                       "output exists: " + export_path);
        std::ofstream file(export_path, std::ios::binary);
        file << converted->text;
        if (!file.flush())
            return cli::CommandFailure(globals.json_output, "scene", "cannot write " + export_path);
        for (const auto& note : converted->notes) cli::Warning(note);
        return 0;
    }
    const bool sequenced = sequence_path_ || scene_sequence_;

    if (adaptive_orbit_ && (map_path_ || !sequenced))
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "--adaptive-orbit-mib needs a sequence without map files");
    if (map_runs_ && (!plan_sequence_ || !globals.json_output || !orbit_budget_ || map_path_ ||
                      (config.backend.preferred != "cpu" && !gpu_backend_requested_)))
        return cli::CommandFailure(
            globals.json_output, "arguments",
            "--map-runs requires --json --plan-sequence, an orbit cache budget, "
            "an explicit backend and no map file");
    if (pose_runs_ && (!plan_sequence_ || !globals.json_output))
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "--pose-runs requires --json and --plan-sequence");

    // Backend selection. An explicit request (--gpu / --backend vulkan, or a
    // lower-layer SIRIUS_BACKEND=vulkan) is resolved here, before validation,
    // so a backend decline (not a config-name error) is what the user sees when
    // no device is visible or the backend is not compiled in. 'auto' is resolved
    // by MakeSessionConfig (the single authority): Vulkan when a
    // device and a registry-gpu-dispatchable metric align, CPU otherwise
    // (go-live, owner decision 2026-07-18).
    const bool use_vulkan = gpu_backend_requested_;

    if (use_vulkan) {
#ifdef SIRIUS_HAS_VULKAN_BACKEND
        auto devices = backend::EnumerateVulkanDevices();
        if (!devices.has_value()) {
            return cli::CommandFailure(
                globals.json_output, "backend",
                "Vulkan device enumeration failed: " + devices.error().Description());
        }
        if (devices->empty()) {
            return cli::CommandFailure(
                globals.json_output, "backend",
                "Vulkan backend requested but no Vulkan device is present; use --cpu");
        }
        if (auto selected = backend::ResolveVulkanDeviceIndex(*devices); !selected) {
            return cli::CommandFailure(globals.json_output, "backend",
                                       selected.error().Description());
        }
#else
        return cli::CommandFailure(
            globals.json_output, "backend",
            "Vulkan backend requested but this build has no Vulkan support; use --cpu");
#endif
    }

    if (map_path_ && (!sequenced || !orbit_budget_ ||
                      (config.backend.preferred != "cpu" && !gpu_backend_requested_)))
        return cli::CommandFailure(
            globals.json_output, "arguments",
            "orbit map files require --cpu or --gpu, --sequence and --orbit-cache-mib");
    if (sequenced) return ExecuteSequence(config, globals);
    if (plan_sequence_)
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "--plan-sequence requires --sequence");
    if (orbit_budget_)
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "--orbit-cache-mib requires --sequence");
    if (frame_range_ || shot_name_ ||
        config.render.output_path.find("{frame}") != std::string::npos)
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "--shot, --frames and {frame} require --sequence");

    auto errors = ConfigLoader::Validate(config);
    if (!errors.empty()) return cli::CommandFailure(globals.json_output, "configuration", errors);

    if (!globals.json_output) {
        PrintConfig(config, globals.verbose);
    }

    return ExecuteSession(config, globals, use_vulkan);
}

std::expected<void, std::string> RenderCommand::ParseArgs(const std::vector<std::string>& args,
                                                          SiriusConfig& config, bool develop) {
    bool metric_overridden = false;
    ConfigLoader::MetricInputs supplied;
    bool& disk_supplied = supplied.disk;
    // Presets apply after the loop, so explicit options win in any order.
    std::set<std::string_view> given;
    const QualityPreset* quality = nullptr;
    bool cinematic = false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& arg = args[i];
        given.insert(arg);
        if (develop) {
            static constexpr std::string_view allowed[] = {"--plan-sequence", "-o",
                                                           "--output",        "--frames",
                                                           "--sequence",      "--exposure",
                                                           "--bloom",         "--bloom-threshold",
                                                           "--contrast",      "--saturation",
                                                           "--tonemapper",    "--no-bloom",
                                                           "--film",          "--film-preset",
                                                           "--grain",         "--halation",
                                                           "--vignette"};
            if (std::ranges::find(allowed, arg) == std::end(allowed))
                return std::unexpected("unsupported --develop option: " + arg);
        }

        try {
            if ((arg == "-o" || arg == "--output") && i + 1 < args.size()) {
                config.render.output_path = args[++i];
            } else if (arg == "--quality" && i + 1 < args.size()) {
                const std::string& name = args[++i];
                const auto found = std::ranges::find(kQualityPresets, name, &QualityPreset::name);
                if (found == kQualityPresets.end())
                    return std::unexpected("--quality expects draft, standard or final");
                quality = &*found;
            } else if (arg == "--retrograde") {
                // Applied after the loop, once the spin is known.
            } else if (arg == "--sequence" && i + 1 < args.size()) {
                if (sequence_path_) return std::unexpected("duplicate --sequence");
                sequence_path_ = args[++i];
            } else if (arg == "--map-runs") {
                if (map_runs_) return std::unexpected("duplicate --map-runs");
                map_runs_ = true;
            } else if (arg == "--pose-runs") {
                if (pose_runs_) return std::unexpected("duplicate --pose-runs");
                pose_runs_ = true;
            } else if (arg == "--plan-sequence") {
                if (plan_sequence_) return std::unexpected("duplicate --plan-sequence");
                plan_sequence_ = true;
            } else if ((arg == "--orbit-map-in" || arg == "--orbit-map-out") &&
                       i + 1 < args.size()) {
                if (map_path_) return std::unexpected("choose one orbit map input or output");
                load_map_ = arg == "--orbit-map-in";
                map_path_ = args[++i];
                if (map_path_->empty()) return std::unexpected("empty orbit map path");
            } else if ((arg == "--orbit-cache-mib" || arg == "--adaptive-orbit-mib") &&
                       i + 1 < args.size()) {
                if (orbit_budget_) return std::unexpected("choose one orbit cache budget");
                adaptive_orbit_ = arg == "--adaptive-orbit-mib";
                const int mib = ParseInteger(args[++i]);
                constexpr std::size_t unit = 1024 * 1024;
                if (mib < 1 ||
                    static_cast<std::size_t>(mib) > std::numeric_limits<std::size_t>::max() / unit)
                    return std::unexpected(
                        "expected a positive representable orbit cache size in MiB");
                orbit_budget_ = static_cast<std::size_t>(mib) * unit;
            } else if (arg == "--shot" && i + 1 < args.size()) {
                if (shot_name_) return std::unexpected("duplicate --shot");
                shot_name_ = args[++i];
            } else if (arg == "--frames" && i + 2 < args.size()) {
                if (frame_range_) return std::unexpected("duplicate --frames");
                const int first = ParseInteger(args[++i]);
                frame_range_ = std::pair{first, ParseInteger(args[++i])};
            } else if (arg == "--camera-roll" && i + 1 < args.size()) {
                config.observer.camera_roll = ParseDouble(args[++i]);
            } else if (arg == "--azimuth" && i + 1 < args.size()) {
                config.observer.azimuth = ParseDouble(args[++i]);
            } else if (arg == "--sky") {
                if (i + 1 >= args.size()) return std::unexpected("--sky requires an image file");
                config.sky_file = args[++i];
            } else if (arg == "--sky-gain" || arg == "--opposite-sky-gain") {
                if (i + 1 >= args.size()) return std::unexpected(arg + " requires a gain");
                auto& sky =
                    arg == "--sky-gain" ? config.observer.sky : config.observer.opposite_sky;
                sky.gain = ParseDouble(args[++i]);
            } else if (arg == "--sky-rotation" || arg == "--opposite-sky-rotation") {
                if (i + 3 >= args.size()) return std::unexpected(arg + " requires yaw pitch roll");
                auto& angles =
                    arg == "--sky-rotation" ? config.observer.sky : config.observer.opposite_sky;
                angles.yaw = ParseDouble(args[i + 1]);
                angles.pitch = ParseDouble(args[i + 2]);
                angles.roll = ParseDouble(args[i + 3]);
                i += 3;
            } else if ((arg == "-w" || arg == "--width") && i + 1 < args.size()) {
                config.render.width = ParseInteger(args[++i]);
            } else if ((arg == "-h" || arg == "--height") && i + 1 < args.size()) {
                config.render.height = ParseInteger(args[++i]);
            } else if ((arg == "-s" || arg == "--samples") && i + 1 < args.size()) {
                config.render.samples_per_pixel = ParseInteger(args[++i]);
            } else if ((arg == "-t" || arg == "--tile-size") && i + 1 < args.size()) {
                config.render.tile_size = ParseInteger(args[++i]);
            } else if ((arg == "-m" || arg == "--metric") && i + 1 < args.size()) {
                config.metric.name = args[++i];
                metric_overridden = true;
            } else if (arg == "--mass" && i + 1 < args.size()) {
                config.metric.mass = ParseDouble(args[++i]);
                supplied.mass = true;
            } else if ((arg == "-d" || arg == "--distance") && i + 1 < args.size()) {
                config.observer.distance = ParseDouble(args[++i]);
            } else if ((arg == "-i" || arg == "--inclination") && i + 1 < args.size()) {
                config.observer.inclination = ParseDouble(args[++i]);
            } else if ((arg == "-a" || arg == "--spin") && i + 1 < args.size()) {
                config.metric.spin = ParseDouble(args[++i]);
            } else if (arg == "--charge" && i + 1 < args.size()) {
                config.metric.charge = ParseDouble(args[++i]);
            } else if (arg == "--lambda" && i + 1 < args.size()) {
                config.metric.cosmological_constant = ParseDouble(args[++i]);
                supplied.lambda = true;
            } else if (arg == "--fov" && i + 1 < args.size()) {
                config.observer.fov = ParseDouble(args[++i]);
            } else if (arg == "--lens" && i + 1 < args.size()) {
                config.observer.lens_model = args[++i];
                ApplyCompatibleLensDefaults(config.observer);
            } else if (arg == "--focal-length" && i + 1 < args.size()) {
                config.observer.focal_length = ParseFloat(args[++i]);
                config.observer.lens_model = "ThinLens";
            } else if (arg == "--aperture" && i + 1 < args.size()) {
                config.observer.aperture = ParseFloat(args[++i]);
                config.observer.lens_model = "ThinLens";
            } else if (arg == "--focus-distance" && i + 1 < args.size()) {
                config.observer.focus_distance = ParseFloat(args[++i]);
                config.observer.lens_model = "ThinLens";
            } else if (arg == "--temperature-model" && i + 1 < args.size()) {
                config.metric.temperature_model = args[++i];
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--disk-outer-m" && i + 1 < args.size()) {
                config.metric.disk_outer_m = ParseFloat(args[++i]);
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--disk-temperature" && i + 1 < args.size()) {
                config.metric.disk_temperature = ParseFloat(args[++i]);
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--color-mode" && i + 1 < args.size()) {
                config.color_mode = args[++i];
                if (config.color_mode != "TrueColor") config.disk_enabled = disk_supplied = true;
            } else if (arg == "--throat-radius" && i + 1 < args.size()) {
                config.metric.throat_radius = ParseDouble(args[++i]);
            } else if (arg == "--wormhole-topology" && i + 1 < args.size()) {
                const std::string topology = args[++i];
                if (topology == "one-sheet" || topology == "OneSheetCapture") {
                    config.metric.wormhole_topology = "OneSheetCapture";
                } else if (topology == "two-sheet" || topology == "TwoSheet") {
                    config.metric.wormhole_topology = "TwoSheet";
                } else {
                    return std::unexpected(
                        "--wormhole-topology expects OneSheetCapture/one-sheet or "
                        "TwoSheet/two-sheet");
                }
            } else if (arg == "--warp-velocity" && i + 1 < args.size()) {
                config.metric.warp_velocity = ParseDouble(args[++i]);
            } else if (arg == "--bubble-radius" && i + 1 < args.size()) {
                config.metric.bubble_radius = ParseDouble(args[++i]);
            } else if (arg == "--bubble-sigma" && i + 1 < args.size()) {
                config.metric.bubble_sigma = ParseDouble(args[++i]);
            } else if (arg == "--exposure" && i + 1 < args.size()) {
                config.postprocess.exposure = ParseFloat(args[++i]);
            } else if (arg == "--bloom" && i + 1 < args.size()) {
                config.postprocess.enable_bloom = true;
                config.postprocess.bloom_intensity = ParseFloat(args[++i]);
            } else if (arg == "--bloom-threshold" && i + 1 < args.size()) {
                config.postprocess.bloom_threshold = ParseFloat(args[++i]);
                config.postprocess.enable_bloom = true;
            } else if (arg == "--contrast" && i + 1 < args.size()) {
                config.postprocess.contrast = ParseFloat(args[++i]);
            } else if (arg == "--saturation" && i + 1 < args.size()) {
                config.postprocess.saturation = ParseFloat(args[++i]);
            } else if (arg == "--tonemapper" && i + 1 < args.size()) {
                config.postprocess.tonemapper = args[++i];
            } else if (arg == "--no-bloom") {
                config.postprocess.enable_bloom = false;
            } else if (arg == "--volumetric") {
                config.volumetric.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--h-over-r" && i + 1 < args.size()) {
                config.volumetric.h_over_r = ParseFloat(args[++i]);
                config.volumetric.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--h-power" && i + 1 < args.size()) {
                config.volumetric.h_power = ParseFloat(args[++i]);
                config.volumetric.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--tau" && i + 1 < args.size()) {
                config.volumetric.tau_midplane = ParseFloat(args[++i]);
                config.volumetric.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--vol-samples" && i + 1 < args.size()) {
                config.volumetric.samples = ParseInteger(args[++i]);
                config.volumetric.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--turbulence") {
                config.volumetric.enabled = true;
                config.volumetric.enable_turbulence = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--corona") {
                config.volumetric.enabled = true;
                config.volumetric.enable_corona = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--no-disk") {
                config.disk_enabled = false;
                disk_supplied = true;
            } else if (arg == "--motion-blur") {
                config.motion_blur.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--shutter-time" && i + 1 < args.size()) {
                config.motion_blur.shutter_time = ParseFloat(args[++i]);
                config.motion_blur.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--motion-samples" && i + 1 < args.size()) {
                config.motion_blur.samples = ParseInteger(args[++i]);
                config.motion_blur.enabled = true;
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--film") {
                config.film.enabled = true;
            } else if (arg == "--film-preset" && i + 1 < args.size()) {
                config.film.preset = args[++i];
                config.film.enabled = true;
            } else if (arg == "--grain" && i + 1 < args.size()) {
                config.film.grain_intensity = ParseFloat(args[++i]);
                config.film.enabled = true;
            } else if (arg == "--halation" && i + 1 < args.size()) {
                config.film.halation_strength = ParseFloat(args[++i]);
                config.film.enabled = true;
            } else if (arg == "--vignette" && i + 1 < args.size()) {
                config.film.vignette_strength = ParseFloat(args[++i]);
                config.film.enabled = true;
            } else if (arg == "--cinematic") {
                cinematic = true;
            } else if (arg == "--beams" || arg == "--ray-bundles") {
                config.ray_bundles = true;  // P2: propagate geodesic deviation.
            } else if (arg == "--starfield" && i + 1 < args.size()) {
                std::string mode = args[++i];
                std::transform(mode.begin(), mode.end(), mode.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                if (mode == "point") {
                    config.point_starfield = true;  // P3: filtered point sources.
                } else if (mode == "texture") {
                    config.point_starfield = false;
                } else {
                    return std::unexpected("--starfield expects 'point' or 'texture'");
                }
            } else if (arg == "--doppler-beaming" && i + 1 < args.size()) {
                std::string mode = args[++i];
                std::transform(mode.begin(), mode.end(), mode.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                if (mode == "off" || mode == "false" || mode == "0") {
                    config.doppler_beaming = false;  // P4: suppress the asymmetry.
                } else if (mode == "on" || mode == "true" || mode == "1") {
                    config.doppler_beaming = true;
                } else {
                    return std::unexpected("--doppler-beaming expects 'on' or 'off'");
                }
                config.disk_enabled = disk_supplied = true;
            } else if (arg == "--camera-beta" && i + 1 < args.size()) {
                // P5: camera four-velocity beta as forward[,up,right] in [0, 1).
                const std::string spec = args[++i];
                double comp[3] = {0.0, 0.0, 0.0};
                std::size_t start = 0;
                int components = 0;
                while (start <= spec.size()) {
                    if (components == 3) {
                        return std::unexpected("--camera-beta accepts at most three components");
                    }
                    std::size_t comma = spec.find(',', start);
                    std::string tok = spec.substr(start, comma - start);
                    if (tok.empty()) {
                        return std::unexpected("--camera-beta components must not be empty");
                    }
                    comp[components++] = ParseDouble(tok);
                    if (comma == std::string::npos) break;
                    start = comma + 1;
                }
                double mag = std::sqrt(comp[0] * comp[0] + comp[1] * comp[1] + comp[2] * comp[2]);
                if (mag >= 1.0) {
                    return std::unexpected(
                        "--camera-beta magnitude must be < 1 (sub-luminal worldline)");
                }
                config.observer.camera_beta_forward = comp[0];
                config.observer.camera_beta_up = comp[1];
                config.observer.camera_beta_right = comp[2];
            } else if (arg == "--no-gpu" || arg == "--cpu") {
                config.backend.preferred = "cpu";
                gpu_backend_requested_ = false;
            } else if (arg == "--gpu") {
                // Keep the schema and the explicit execution override aligned.
                // Execute performs the early device probe; the typed session
                // must still see "vulkan" so it cannot emit an auto-fallback
                // diagnostic before ExecuteSession pins the Vulkan path.
                config.backend.preferred = "vulkan";
                gpu_backend_requested_ = true;
            } else if (arg == "--backend" && i + 1 < args.size()) {
                const std::string& name = args[++i];
                if (IsGpuBackendName(name)) {
                    config.backend.preferred = "vulkan";
                    gpu_backend_requested_ = true;
                } else {
                    config.backend.preferred = name;  // cpu or auto; validated later.
                    gpu_backend_requested_ = false;
                }
            } else if (arg.substr(0, 1) == "-") {
                return std::unexpected("Unknown option: " + arg);
            } else {
                return std::unexpected("Unexpected positional argument: " + arg);
            }
        } catch (const std::exception& e) {
            return std::unexpected("Invalid value for " + arg + ": " + e.what());
        }
    }

    const auto given_either = [&given](std::string_view a, std::string_view b) {
        return given.contains(a) || given.contains(b);
    };
    if (quality) {
        if (!given_either("-w", "--width")) config.render.width = quality->width;
        if (!given_either("-h", "--height")) config.render.height = quality->height;
        if (!given_either("-s", "--samples"))
            config.render.samples_per_pixel = quality->samples_per_pixel;
    }
    if (cinematic) {
        config.volumetric.enabled = true;
        if (!given.contains("--no-disk")) config.disk_enabled = disk_supplied = true;
        if (!given.contains("--h-over-r")) config.volumetric.h_over_r = 0.12f;
        if (!given.contains("--vol-samples")) config.volumetric.samples = 64;
        auto& post = config.postprocess;
        if (!given.contains("--no-bloom")) {
            post.enable_bloom = true;
            if (!given.contains("--bloom")) post.bloom_intensity = 0.35f;
            if (!given.contains("--bloom-threshold")) post.bloom_threshold = 0.4f;
        }
        if (!given.contains("--exposure")) post.exposure = 1.2f;
        if (!given.contains("--contrast")) post.contrast = 1.1f;
        if (!given.contains("--saturation")) post.saturation = 1.15f;
    }
    if (given.contains("--retrograde")) {
        if (config.metric.spin == 0)
            return std::unexpected("--retrograde needs a nonzero Kerr spin (-a)");
        config.metric.spin = -std::abs(config.metric.spin);
    }
    // Spin without a chosen metric means Kerr, as in 'sirius view'.
    if (!metric_overridden && config.metric.spin != 0 &&
        (given_either("-a", "--spin") || given.contains("--retrograde")) &&
        core::ParseMetricName(config.metric.name) == core::MetricId::Schwarzschild)
        config.metric.name = "Kerr";

    if (metric_overridden) ConfigLoader::ApplyMetricDefaults(config, supplied);
    return {};
}

void RenderCommand::PrintConfig(const SiriusConfig& config, bool verbose) {
    cli::Rule("Sirius Render");
    std::cout << std::endl;

    std::cout << "Configuration:" << std::endl;
    std::cout << "  Resolution:  " << config.render.width << " x " << config.render.height
              << std::endl;
    std::cout << "  Samples:     " << config.render.samples_per_pixel << " spp" << std::endl;
    std::cout << "  Tile size:   " << config.render.tile_size << " px" << std::endl;
    std::cout << "  Metric:      " << config.metric.name;
    if (config.metric.spin != 0) {
        std::cout << " (a=" << std::fixed << std::setprecision(3) << config.metric.spin
                  << (config.metric.spin < 0 ? ", retrograde disk)" : ")");
    }
    std::cout << std::endl;
    const auto metric_id = core::ParseMetricName(config.metric.name);
    if (config.metric.charge != 0.0) {
        std::cout << "  Charge:      Q/M=" << config.metric.charge << std::endl;
    }
    if (config.metric.cosmological_constant != 0.0) {
        std::cout << "  Lambda:      " << std::defaultfloat << config.metric.cosmological_constant
                  << std::endl;
    }
    if (metric_id.has_value() &&
        core::DiskSupportFor(*metric_id) != core::DiskSupport::PageThorne) {
        std::cout << "  Disk:        off (no disk model for this metric)" << std::endl;
    }
    const bool uses_mass = metric_id.has_value() && core::MetricUsesMass(*metric_id);
    if (uses_mass) {
        std::cout << "  Metric mass: " << config.metric.mass << " coordinate units" << std::endl;
    }
    std::cout << "  Observer:    r=" << std::fixed << std::setprecision(1)
              << config.observer.distance << " coordinate units";
    if (uses_mass) {
        std::cout << " (r/M=" << config.observer.distance / config.metric.mass << ")";
    }
    std::cout << ", θ=" << config.observer.inclination << "°" << std::endl;
    std::cout << "  FOV:         " << config.observer.fov << "°" << std::endl;
    std::cout << "  Color mode:  " << config.color_mode << std::endl;
    std::cout << "  Output:      " << config.render.output_path << std::endl;
    std::cout << std::endl;

    if (config.volumetric.enabled) {
        std::cout << "Volumetric Disk:" << std::endl;
        std::cout << "  Scale height: H/r=" << std::fixed << std::setprecision(2)
                  << config.volumetric.h_over_r << std::endl;
        std::cout << "  Flaring:      " << config.volumetric.h_power << std::endl;
        std::cout << "  Optical depth:" << config.volumetric.tau_midplane << std::endl;
        std::cout << "  Ray samples:  " << config.volumetric.samples << std::endl;
        if (config.volumetric.enable_turbulence)
            std::cout << "  Turbulence:   enabled" << std::endl;
        if (config.volumetric.enable_corona) std::cout << "  Corona:       enabled" << std::endl;
        std::cout << std::endl;
    }

    if (config.film.enabled) {
        const auto finish = ProjectFilmFinishConfig(config.film);
        if (!finish) return;
        std::cout << "Film-Inspired Display Finish:" << std::endl;
        std::cout << "  Preset:      " << config.film.preset << std::endl;
        std::cout << "  Grain:       " << std::fixed << std::setprecision(2)
                  << finish->grain_intensity << std::endl;
        std::cout << "  Halation:    " << finish->halation_strength << std::endl;
        std::cout << "  Vignette:    " << finish->vignette_strength << std::endl;
        std::cout << std::endl;
    }

    if (verbose || config.postprocess.exposure != 1.0f) {
        std::cout << "Post-processing:" << std::endl;
        std::cout << "  Bloom:       "
                  << (config.postprocess.enable_bloom ? "enabled" : "disabled");
        if (config.postprocess.enable_bloom) {
            std::cout << " (intensity=" << std::fixed << std::setprecision(2)
                      << config.postprocess.bloom_intensity << ")";
        }
        std::cout << std::endl;
        std::cout << "  Exposure:    " << std::fixed << std::setprecision(2)
                  << config.postprocess.exposure << std::endl;
        if (config.postprocess.contrast != 1.0f || config.postprocess.saturation != 1.0f) {
            std::cout << "  Contrast:    " << config.postprocess.contrast << std::endl;
            std::cout << "  Saturation:  " << config.postprocess.saturation << std::endl;
        }
        std::cout << std::endl;
    }
}

int RenderCommand::ExecuteSequence(const SiriusConfig& config, const GlobalOptions& globals) {
    auto fail = [&](const std::string& message) {
        return cli::CommandFailure(globals.json_output, "sequence", message);
    };
    // Held across frames so an interrupt never lands between a write and its cleanup.
    const base::InterruptScope interrupt;
    std::stringstream input;
    if (scene_sequence_) {
        input << *scene_sequence_;
    } else {
        std::ifstream file(*sequence_path_);
        if (!file) return fail("cannot open sequence " + *sequence_path_);
        input << file.rdbuf();
    }
    const auto sequence = CameraSequence::Read(input, config.metric.disk_outer_m);
    if (!sequence) return fail(sequence.error());
    if (sequence->AnimatesTemperature() && !config.disk_enabled)
        return fail("diskTemperature requires an enabled disk");
    if (sequence->AnimatesAtmosphere() && !config.volumetric.enabled)
        return fail("hOverR, hPower and tauMidplane require --volumetric");
    if (shot_name_) {
        if (frame_range_) return fail("choose either --shot or --frames");
        const auto* shot = sequence->NamedShot(*shot_name_);
        if (!shot) return fail("unknown shot " + *shot_name_);
        frame_range_ = std::pair{shot->first, shot->first + shot->frames};
    }
    const auto [first, end] = frame_range_.value_or(std::pair{0, sequence->Frames()});
    if (first < 0 || first >= end || end > sequence->Frames())
        return fail("expected 0 <= first < end <= frames");

    const auto& pattern = config.render.output_path;
    const auto token = pattern.find("{frame}");
    if (token == std::string::npos || pattern.find("{frame}", token + 1) != std::string::npos ||
        pattern.find_first_of("/\\", token) != std::string::npos)
        return fail("output filename must contain exactly one {frame}");
    auto sample = [&](int index) {
        auto shot = sequence->Sample(config, index);
        std::ostringstream number;
        number << std::setfill('0') << std::setw(8) << index;
        shot.render.output_path.replace(token, 7, number.str());
        return shot;
    };

    std::shared_ptr<render::OrbitCache> orbit_cache;
    std::uint64_t map_bytes = 0, poses = 0, builds = 0, samples = 0;
    std::uint64_t map_samples = 0, direct_samples = 0, direct_poses = 0;
    int direct_frames = 0, streamed_frames = 0, grouped_frames = 0;
    std::uint64_t stream_bytes = 0;
    // Direct exposures can stream a whole frame or individual pose groups.
    std::vector<bool> direct, streamed, grouped;
    if (adaptive_orbit_ && !plan_sequence_) {
        direct.reserve(end - first);
        streamed.reserve(end - first);
        grouped.reserve(end - first);
    }
    // Dimensions, disk model and backend are fixed across this program. Use
    // the renderer's eviction order without allocating any ray records.
    using FileIdentity = std::pair<std::string, std::uint64_t>;
    struct Estimate {
        FileIdentity file;
    };
    std::optional<render::OrbitCache::Device> map_device;
    std::optional<render::SessionConfig> map_scene;
    std::vector<std::tuple<int, std::string, std::uint64_t>> map_runs;
    struct View {
        render::SessionCamera camera;
        int spp;
        double mass, spin;
        float outer;
        bool operator==(const View&) const = default;
    };
    render::OrbitMapSet<View, Estimate> maps(orbit_budget_);
    std::optional<std::string> cache_issue;
    bool spherical = false, mixed_symmetry = false, thermal = false;
    int shutter_frames = 0, batched_frames = 0, scanned_frames = 0;
    std::uint64_t accumulator_bytes = 0;
    std::vector<std::pair<int, int>> row_pose_runs, trace_pose_runs;
    std::vector<std::pair<int, int>> pose_runs, spatial_runs;
    const auto append_run = [](auto& runs, int value) {
        if (runs.empty() || runs.back().second != value)
            runs.emplace_back(1, value);
        else
            ++runs.back().first;
    };
    std::optional<std::filesystem::path> destination;
    if (map_path_ && !load_map_) {
        std::error_code ec;
        for (const auto& file : {*map_path_, *map_path_ + ".partial"}) {
            if (std::filesystem::symlink_status(file, ec).type() !=
                std::filesystem::file_type::not_found)
                return fail("orbit map or staging file already exists or cannot be inspected: " +
                            file);
        }
        const std::filesystem::path path(*map_path_);
        const auto parent =
            std::filesystem::canonical(path.has_parent_path() ? path.parent_path() : ".", ec);
        if (ec || !std::filesystem::is_directory(parent, ec) || path.filename().empty())
            return fail("orbit map requires an existing destination directory and filename");
        destination = parent / path.filename();
    }
    if (orbit_budget_) orbit_cache = std::make_shared<render::OrbitCache>(orbit_budget_);
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    if (map_runs_ && gpu_backend_requested_) {
        auto device = render::OrbitCache::ResolveVulkanDevice();
        if (!device) return fail(device.error().Description());
        map_device = std::move(*device);
    }
#endif

#if defined(_WIN32)
    base::RenderDemand largest;  // Admitted once, for the whole range.
#endif

    // Check every requested sample, including coupled intermediate lens and speed
    // constraints, before spending any render work. Keep only one frame in memory.
    for (int index = first; index < end; ++index) {
        if (base::StopRequested()) return fail("interrupted while checking the sequence");
        const auto shot = sample(index);
        const auto errors = ConfigLoader::Validate(shot);
        if (!errors.empty()) return fail("frame " + std::to_string(index) + ": " + errors.front());
        const int spp = shot.render.samples_per_pixel;
        const auto bytes = render::OrbitCache::RequiredBytes(shot.render.width, shot.render.height,
                                                             spp, shot.volumetric.enabled);
        if (orbit_budget_ || plan_sequence_) {
            if (orbit_budget_ && !adaptive_orbit_ && bytes > orbit_budget_)
                return fail("frame " + std::to_string(index) + ": orbit cache requires " +
                            std::to_string(bytes) + " bytes");
            map_bytes = std::max(map_bytes, bytes);
        }
        const auto& info = sequence->ShotAt(index);
#if defined(_WIN32)
        largest.width = std::max(largest.width, shot.render.width);
        largest.height = std::max(largest.height, shot.render.height);
        largest.samples = std::max(largest.samples, spp);
        largest.exposure = largest.exposure || info.shutter.PoseCount() > 1;
#endif
        // A cut can move the ISCO past a spot, change the symmetry group
        // or select a lens unavailable on the requested backend.
        if (index == first || index == info.first) {
            auto session = MakeSessionConfig(shot, nullptr);
            if (!session) return fail(session.error().Description());
            session->disk_spots = sequence->DiskSpots(index);
            session->disk_emission = sequence->DiskEmission(index);
            // Even steady shots must retain crossing events if later cuts
            // can relight them. The choice must survive range selection.
            thermal = (sequence->AnimatesTemperature() || sequence->MixedDiskClocks()) &&
                      session->enable_disk && !session->enable_volumetric_disk &&
                      (session->metric_id == core::MetricId::Kerr ||
                       session->metric_id == core::MetricId::Schwarzschild);
            session->cache_disk_events = thermal;
#if defined(_WIN32)
            // Backend and sky are settled per shot.
            const auto demand = SessionDemand(*session);
            largest.threads = demand.threads;
            largest.sky_texels = std::max(largest.sky_texels, demand.sky_texels);
            largest.catalogue_stars = std::max(largest.catalogue_stars, demand.catalogue_stars);
            largest.vulkan = largest.vulkan || demand.vulkan || gpu_backend_requested_;
#endif
            if (auto issue = render::SessionConfigIssue(*session))
                return fail("frame " + std::to_string(index) + ": " + *issue);
#ifdef SIRIUS_HAS_VULKAN_BACKEND
            if (gpu_backend_requested_) {
                if (auto compatible = render::ValidateVulkanRenderConfig(*session); !compatible)
                    return fail("frame " + std::to_string(index) + ": " +
                                compatible.error().Description());
            }
#endif
            if ((orbit_budget_ || plan_sequence_) && !cache_issue) {
                // Map size is checked per frame above. Price any eligible
                // scene even if the first adaptive frame must trace directly.
                session->orbit_cache =
                    std::make_shared<render::OrbitCache>(std::numeric_limits<std::size_t>::max());
                cache_issue = render::SessionConfigIssue(*session);
                if (cache_issue && orbit_budget_) return fail(*cache_issue);
            }
            const bool next = render::OrbitCache::Spherical(*session);
            if (index != first && spherical != next) mixed_symmetry = true;
            spherical = next;
            if (map_runs_) map_scene = std::move(*session);
        }
        const auto view = [&](const render::SessionCamera& camera) {
            return View{camera, spp, shot.metric.mass, shot.metric.spin, shot.metric.disk_outer_m};
        };
        if (info.shutter.PoseCount() > 1 && shot.color_mode != "TrueColor" &&
            shot.color_mode != "Bolometric")
            return fail("camera shutter requires TrueColor or Bolometric radiance");
        if (info.shutter.bands > shot.render.height)
            return fail("shutter bands cannot exceed the image height");
        if (info.shutter.bands > 1) ++scanned_frames;
        const auto before = poses;
        int band_poses = 0, max_row_poses = 0, band_traces = 0, max_row_traces = 0;
        bool shared_run = false;
        std::optional<render::SessionCamera> prior_view;
        // A persisted map must cover every shutter pose of its frame.
        bool single_map = true;
        std::optional<render::SessionCamera> first_reference;
        std::optional<render::SessionCamera> previous;
        std::optional<render::SessionCamera> shutter_reference;
        if ((plan_sequence_ || adaptive_orbit_) && info.shutter.PoseCount() > 1) {
            ++shutter_frames;
            if (orbit_budget_) {
                auto centre = MakeSessionCamera(shot);
                if (!centre) return fail(centre.error().Description());
                shutter_reference =
                    render::OrbitCache::ReferenceCamera(*centre, spherical, thermal);
            }
        }
        const bool inspect = plan_sequence_ || map_path_ || adaptive_orbit_;
        for (int i = 0; i < info.shutter.PoseCount(); ++i) {
            if (info.shutter.PoseCount() == 1 && !inspect) break;
            CameraSequence::PoseTiming times;
            const auto pose = info.shutter.PoseCount() > 1
                                  ? sequence->SampleShutter(shot, index, i, &times)
                                  : shot;
            if (info.shutter.PoseCount() > 1) {
                const auto issues = ConfigLoader::Validate(pose);
                if (!issues.empty())
                    return fail("frame " + std::to_string(index) + " shutter sample " +
                                std::to_string(i) + ": " + issues.front());
            }
            if (!inspect) continue;
            auto camera = MakeSessionCamera(pose);
            if (!camera) return fail(camera.error().Description());
            camera->observer_time_m = info.shutter.PoseCount() > 1 ? times.observer_time_m
                                                                   : sequence->ObserverTime(index);
            // RenderExposure coalesces adjacent equal poses within a frame.
            if (i % info.shutter.samples == 0) {
                previous.reset();
                band_poses = band_traces = 0;
                prior_view.reset();
            }
            if (previous == *camera) continue;
            max_row_poses = std::max(max_row_poses, ++band_poses);
            previous = *camera;
            ++poses;
            // A different spatial pattern invalidates the ray map even at a fixed pose.
            const auto reference = render::OrbitCache::ReferenceCamera(*camera, spherical, thermal);
            if (shutter_reference != reference) shutter_reference.reset();
            if (adaptive_orbit_) {
                if (prior_view == reference) {
                    shared_run = true;
                } else {
                    prior_view = reference;
                    max_row_traces = std::max(max_row_traces, ++band_traces);
                }
            }
            if (map_runs_ || adaptive_orbit_) {
                if (!first_reference)
                    first_reference = reference;
                else if (*first_reference != reference)
                    single_map = false;
            }
            if (!adaptive_orbit_ && !maps.Select(view(reference), bytes)) {
                ++builds;
                map_samples += spp;
            }
        }
        // Decide only after the entire shutter has been inspected. A direct
        // exposure must never insert an entry or evict a previous reusable view.
        const bool bypass = adaptive_orbit_ && (!single_map || bytes > orbit_budget_);
        // A worker can replay a single geometry within a pixel even
        // when the entire map would exceed the resident budget.
        const bool stream = bypass && shared_run;
        const bool group = stream && !shutter_reference;
        const auto traces = stream ? max_row_traces : max_row_poses;
        if (adaptive_orbit_) {
            if (!plan_sequence_) {
                direct.push_back(bypass);
                streamed.push_back(stream);
                grouped.push_back(group);
            }
            if (bypass) {
                if (stream) {
                    ++streamed_frames;
                    if (group) ++grouped_frames;
                    stream_bytes = std::max(stream_bytes, render::OrbitCache::RequiredBytes(
                                                              1, 1, spp, shot.volumetric.enabled));
                } else {
                    shutter_reference.reset();
                }
                ++direct_frames;
                direct_poses += poses - before;
                direct_samples += static_cast<std::uint64_t>(traces) * spp;
            } else if (plan_sequence_ && !maps.Select(view(*first_reference), bytes)) {
                ++builds;
                map_samples += spp;
            }
        }
        // Count adjacent equal shutter poses just once. The full sequence
        // fits in 64 bits per pixel even with 4096 x 4096 samples per frame.
        samples += static_cast<std::uint64_t>(max_row_poses) * spp;
        if (pose_runs_) {
            append_run(pose_runs, static_cast<int>(poses - before));
            append_run(spatial_runs, spp);
            append_run(row_pose_runs, max_row_poses);
            if (adaptive_orbit_) append_run(trace_pose_runs, traces);
        }
        if (map_runs_) {
            FileIdentity unavailable{};
            auto& file = single_map && !bypass ? maps.Current().file : unavailable;
            if (single_map && !bypass && file.first.empty()) {
                static_cast<render::SessionCamera&>(*map_scene) = maps.CurrentKey().camera;
                map_scene->samples_per_pixel = spp;
                file = render::OrbitCache::FileIdentity(*map_scene, map_device);
            }
            const auto& [id, size] = file;
            if (map_runs.empty() || std::get<1>(map_runs.back()) != id)
                map_runs.emplace_back(1, id, size);
            else
                ++std::get<0>(map_runs.back());
        }
        if (shutter_reference) {
            ++batched_frames;
        } else if (plan_sequence_ && info.shutter.PoseCount() > 1) {
            const int rows = (shot.render.height + info.shutter.bands - 1) / info.shutter.bands;
            const auto bytes_needed =
                static_cast<std::uint64_t>(shot.render.width) * rows * 3 * sizeof(double);
            accumulator_bytes = std::max(accumulator_bytes, bytes_needed);
        }
        std::error_code ec;
        if (destination) {
            const auto output = std::filesystem::weakly_canonical(
                std::filesystem::absolute(shot.render.output_path), ec);
            if (ec || *destination == output || destination->string() + ".partial" == output)
                return fail("orbit map and frame outputs require distinct paths");
        }
        const auto status = std::filesystem::symlink_status(shot.render.output_path, ec);
        if (status.type() != std::filesystem::file_type::not_found)
            return fail("output exists or cannot be inspected: " + shot.render.output_path);
    }
    if (map_path_ && builds != 1)
        return fail(
            "orbit map files require one camera geometry and spatial sample count with compatible "
            "disk transfer across all "
            "selected shutter samples");
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    if (map_path_ && !load_map_ && gpu_backend_requested_) {
        if (auto device = render::OrbitCache::ResolveVulkanDevice(); !device)
            return fail(device.error().Description());
    }
#endif
#if defined(_WIN32)
    // Before a saved map or any frame is allocated.
    if (!plan_sequence_) {
        largest.orbit_cache_bytes = orbit_budget_;
        if (const int refused = base::AdmitRender(largest)) return refused;
    }
#endif
    if (load_map_) {
        auto session = MakeSessionConfig(sample(first), nullptr);
        if (!session) return fail(session.error().Description());
        static_cast<render::SessionCamera&>(*session) = maps.CurrentKey().camera;
        session->disk_spots = sequence->DiskSpots(first);
        session->disk_emission = sequence->DiskEmission(first);
        session->cache_disk_events = thermal;
        session->orbit_cache = orbit_cache;
        if (auto issue = orbit_cache->Load(*session, *map_path_, plan_sequence_))
            return fail(*issue);
        builds = 0;
        map_samples = 0;
    }
    if (plan_sequence_) {
        const auto mib = (map_bytes + 1048575) / 1048576;
        nlohmann::json cache = {{"enabled", orbit_budget_ != 0}, {"eligible", !cache_issue}};
        if (cache_issue) {
            cache["reason"] = *cache_issue;
        } else {
            cache["symmetry"] = mixed_symmetry ? "mixed" : spherical ? "spherical" : "axial";
            cache["map_bytes"] = map_bytes;
            cache["minimum_mib"] = mib;
            cache["peak_map_bytes_if_enabled"] = maps.PeakBytes();
            cache["builds_if_enabled"] = builds;
            cache["traced_samples_per_pixel_if_enabled"] = map_samples + direct_samples;
            cache["hits_if_enabled"] = poses - direct_poses - builds;
            if (adaptive_orbit_) {
                cache["adaptive"] = true;
                cache["budget_bytes"] = orbit_budget_;
                cache["direct_frames"] = direct_frames;
                cache["streamed_frames"] = streamed_frames;
                cache["grouped_frames"] = grouped_frames;
                cache["streamed_event_bytes_per_worker"] = stream_bytes;
                cache["direct_poses"] = direct_poses;
                cache["direct_samples_per_pixel"] = direct_samples;
            }
        }
        if (globals.json_output) {
            nlohmann::json plan = {{"success", true},
                                   {"state", "Planned"},
                                   {"first", first},
                                   {"end", end},
                                   {"frames", end - first},
                                   {"fps", sequence->Fps()},
                                   {"camera_poses", poses},
                                   {"total_samples_per_pixel", samples},
                                   {"orbit_cache", cache},
                                   {"shutter_frames", shutter_frames},
                                   {"batched_shutter_frames", batched_frames},
                                   {"shutter_accumulator_bytes", accumulator_bytes}};
            if (scanned_frames) plan["rolling_shutter_frames"] = scanned_frames;
            if (map_runs_) plan["map_runs"] = map_runs;
            if (pose_runs_) {
                plan["pose_runs"] = pose_runs;
                plan["spatial_runs"] = spatial_runs;
                if (scanned_frames) plan["row_pose_runs"] = row_pose_runs;
                if (streamed_frames) plan["trace_pose_runs"] = trace_pose_runs;
            }
            std::cout << plan.dump(2) << '\n';
        } else {
            std::cout << "Planned frames [" << first << ", " << end << ") at " << sequence->Fps()
                      << " fps, " << poses << " camera poses, " << samples
                      << " total samples per pixel\n";
            if (shutter_frames)
                std::cout << "Batched " << batched_frames << " of " << shutter_frames
                          << " shutter frames, " << accumulator_bytes
                          << " peak bytes of shutter accumulation\n";
            if (adaptive_orbit_)
                std::cout << "Adaptive orbit cache, " << direct_frames << " direct frames, "
                          << streamed_frames << " streamed, " << maps.PeakBytes()
                          << " peak map bytes, " << builds << " builds and "
                          << poses - direct_poses - builds << " hits, "
                          << map_samples + direct_samples << " traced samples per pixel\n";
            else if (cache_issue)
                std::cout << "Orbit cache unavailable. " << *cache_issue << '\n';
            else
                std::cout << "Orbit cache " << (orbit_budget_ ? "enabled" : "optional") << ", "
                          << mib << " MiB minimum, " << maps.PeakBytes() << " peak map bytes, "
                          << builds << " builds and " << poses - builds << " hits, " << map_samples
                          << " traced samples per pixel if enabled\n";
        }
        return 0;
    }
    auto texture = std::make_shared<render::StarfieldTexture>();
    if (!globals.json_output)
        std::cout << "Frames [" << first << ", " << end << ") at " << sequence->Fps() << " fps\n";
    for (int index = first; index < end; ++index) {
        const auto shot = sample(index);
        if (!globals.json_output) PrintConfig(shot, globals.verbose);
        const int result = ExecuteSession(shot, globals, gpu_backend_requested_,
                                          Frame{index, first, end, *sequence, texture, orbit_cache,
                                                thermal, adaptive_orbit_ && direct[index - first],
                                                adaptive_orbit_ && streamed[index - first],
                                                adaptive_orbit_ && grouped[index - first]});
        if (result != 0) return result;
        if (base::StopRequested() && index + 1 < end)
            return fail("interrupted after frame " + std::to_string(index));
    }
    return 0;
}

int RenderCommand::ExecuteSession(const SiriusConfig& config, const GlobalOptions& globals,
                                  bool use_vulkan, std::optional<Frame> frame) {
    // A sequence explains its backend once, on its first rendered frame.
    auto adapted =
        MakeSessionConfig(config, !frame || frame->index == frame->first ? &std::clog : nullptr);
    if (!adapted) {
        return cli::CommandFailure(globals.json_output, "session_configuration",
                                   adapted.error().Description());
    }
    auto session_config = std::move(*adapted);
    session_config.verbose_diagnostics = globals.verbose;
    if (frame) {
        if (!frame->direct) session_config.orbit_cache = frame->orbit_cache;
        session_config.stream_orbit = frame->streamed && !frame->grouped;
        session_config.stream_groups = frame->grouped;
        session_config.cache_disk_events = frame->thermal;
        const auto& program = frame->program;
        session_config.disk_spots = program.DiskSpots(frame->index);
        session_config.disk_emission = program.DiskEmission(frame->index);
        session_config.observer_time_m = program.ObserverTime(frame->index);
        auto& timing = session_config.frame_timing.emplace();
        timing.index = frame->index;
        timing.fps = program.Fps();
        const auto& info = program.ShotAt(frame->index);
        if (!info.name.empty()) timing.shot = {info.name, info.first, info.frames};
        timing.scene_frame = info.scene_frame;
        timing.camera_frame = info.camera_frame;
        timing.grade_frame = info.grade_frame;
        timing.shutter_angle = info.shutter.angle;
        timing.bands = info.shutter.bands;
        timing.readout_frames = info.shutter.readout_frames;
        if (info.shutter.profile) timing.shutter_profile = *info.shutter.profile;
        if (info.shutter.PoseCount() > 1) {
            for (int i = 0; i < info.shutter.PoseCount(); ++i) {
                CameraSequence::PoseTiming times;
                const auto pose = program.SampleShutter(config, frame->index, i, &times);
                auto camera = MakeSessionCamera(pose);
                if (!camera)
                    return cli::CommandFailure(globals.json_output, "session_configuration",
                                               camera.error().Description());
                camera->observer_time_m = times.observer_time_m;
                timing.camera_samples.push_back(*camera);
                if (info.scene_frame) timing.scene_samples.push_back(times.scene_frame);
                if (info.camera_frame) timing.camera_source_samples.push_back(times.camera_frame);
            }
        }
    }
    if (use_vulkan) {
        session_config.backend = render::RenderBackend::Vulkan;
    }

    // Find a mistyped directory now instead of after the whole render.
    const auto directory = std::filesystem::path(config.render.output_path).parent_path();
    if (std::error_code ec; !directory.empty() && !std::filesystem::is_directory(directory, ec))
        return cli::CommandFailure(globals.json_output, "arguments",
                                   "output directory does not exist: " + directory.string());

#if defined(_WIN32)
    // Sequences were admitted whole; a later frame would count their cache twice.
    if (!frame) {
        if (const int refused = base::AdmitRender(SessionDemand(session_config))) return refused;
    }
#endif

    render::RenderSession session(frame ? frame->texture : nullptr);
    if (auto configured = session.Configure(session_config); !configured) {
        return cli::CommandFailure(globals.json_output, "session_configuration",
                                   configured.error().Description());
    }

    auto start_time = std::chrono::steady_clock::now();

    if (!globals.json_output) {
        session.SetProgressCallback([&](float progress, int completed, int total, double eta) {
            auto now = std::chrono::steady_clock::now();
            double elapsed = std::chrono::duration<double>(now - start_time).count();

            cli::ProgressState state;
            state.progress = progress;
            state.tiles_completed = completed;
            state.tiles_total = total;
            state.elapsed_seconds = elapsed;
            state.eta_seconds = eta;

            cli::PrintProgress(state);
        });
    }

    // The final state carries success; only the failure message needs capturing.
    std::string error_message;
    session.SetCompletionCallback([&](render::SessionState state, const std::string& message) {
        if (!globals.json_output) {
            cli::ClearProgress();
        }
        if (state != render::SessionState::Complete) {
            error_message = message;
        }
    });

    const base::InterruptScope interrupt([&session] { session.Cancel(); });
    render::SessionState result = session.Execute();
    if (frame && frame->index == frame->first && map_path_ && !load_map_ &&
        result == render::SessionState::Complete) {
        if (auto issue = frame->orbit_cache->Save(*map_path_))
            return cli::CommandFailure(
                globals.json_output, "sequence",
                "first frame written but orbit map export failed: " + *issue);
    }

    if (globals.json_output) {
        if (frame && frame->index + 1 < frame->end && result == render::SessionState::Complete)
            return 0;
        nlohmann::json j;
        if (frame) {
            j["sequence"] = {{"first", frame->first},
                             {"end", frame->end},
                             {"frame", frame->index},
                             {"fps", frame->program.Fps()},
                             {"completed", frame->index - frame->first +
                                               (result == render::SessionState::Complete ? 1 : 0)}};
            if (const auto& cache = frame->orbit_cache)
                j["sequence"]["orbit_cache"] = {{"builds", cache->Builds()},
                                                {"hits", cache->Hits()},
                                                {"budget_bytes", cache->Budget()}};
            if (adaptive_orbit_) {
                j["sequence"]["orbit_cache"]["direct"] = frame->direct;
                j["sequence"]["orbit_cache"]["streamed"] = frame->streamed;
                j["sequence"]["orbit_cache"]["grouped"] = frame->grouped;
            }
            const auto& info = frame->program.ShotAt(frame->index);
            if (info.scene_frame) j["sequence"]["scene_frame"] = *info.scene_frame;
            if (info.camera_frame) j["sequence"]["camera_frame"] = *info.camera_frame;
            if (info.grade_frame) j["sequence"]["grade_frame"] = *info.grade_frame;
            if (!info.name.empty())
                j["sequence"]["shot"] = {{"name", info.name},
                                         {"first", info.first},
                                         {"frames", info.frames},
                                         {"frame", frame->index - info.first}};
            if (info.shutter.PoseCount() > 1)
                j["sequence"]["shutter"] = {{"angle", info.shutter.angle},
                                            {"samples", info.shutter.samples}};
            if (info.shutter.bands > 1) {
                j["sequence"]["shutter"]["bands"] = info.shutter.bands;
                j["sequence"]["shutter"]["readout_frames"] = info.shutter.readout_frames;
            }
            if (info.shutter.profile)
                for (const auto& sample : *info.shutter.profile)
                    j["sequence"]["shutter"]["profile"].push_back({sample.phase, sample.weight});
        }
        j["success"] = (result == render::SessionState::Complete);
        j["output"] = config.render.output_path;
        j["state"] = std::string(render::StateName(result));
        if (result != render::SessionState::Complete) {
            j["phase"] = "session";
            j["error"] = error_message.empty() ? "Render session did not start" : error_message;
            if (const auto& failure = session.GetFailure();
                result == render::SessionState::Failed && failure) {
                j["failure"] = {{"domain", base::ToString(failure->domain())},
                                {"operation", failure->operation()},
                                {"detail", failure->detail()}};
            }
        }
        cli::PrintJson(j.dump(2, ' ', false, nlohmann::json::error_handler_t::replace));
    } else {
        std::cout << std::endl;
        cli::Rule();
        if (result == render::SessionState::Complete) {
            cli::Success("Render complete: " + config.render.output_path);
        } else if (result == render::SessionState::Cancelled) {
            cli::Warning("Render cancelled");
        } else if (error_message.empty()) {
            cli::Error("Render session did not start");
        }
    }

    return (result == render::SessionState::Complete) ? 0 : 1;
}

}  // namespace sirius::app
