// CLI command router. Ported from CRCL001A.cpp.

#include "sirius/app/cli/command_router.h"

#include "sirius/app/alignment_authority.h"
#include "sirius/app/cli/cli_output.h"
#include "sirius/app/cli/config_command.h"
#include "sirius/app/cli/info_command.h"
#include "sirius/app/cli/render_command.h"
#include "sirius/app/cli/view_command.h"
#include "sirius/app/config/config_loader.h"
#include "sirius/base/operating_model_embedded.h"

#include <algorithm>
#include <iostream>
#include <optional>
#include <utility>

namespace sirius::app {

namespace cli = cli_output;

#ifndef SIRIUS_VERSION
#define SIRIUS_VERSION "unknown"
#endif

#ifdef SIRIUS_PREVIEW_PACKAGE
static_assert(!base::kReleaseAlignmentEnforced && !base::kQualificationAlignmentEnforced,
              "a preview package can never carry release or qualification authority");
#define SIRIUS_VERSION_SUFFIX " (preview, not fully qualified)"
#else
#define SIRIUS_VERSION_SUFFIX ""
#endif

namespace {

// -h is render's image height, so it asks for help only when no value follows.
bool IsLoneHelpFlag(const std::vector<std::string>& args, std::size_t i) {
    if (i + 1 == args.size()) return true;
    const std::string& next = args[i + 1];
    for (const char* command : {"render", "info", "config", "view", "help"}) {
        if (next == command) return true;
    }
    return next.size() > 1 && next[0] == '-' && next[1] != '.' && (next[1] < '0' || next[1] > '9');
}

}  // namespace

CommandRouter::CommandRouter() {
    commands_.push_back(std::make_unique<RenderCommand>());
    commands_.push_back(std::make_unique<InfoCommand>());
    commands_.push_back(std::make_unique<ConfigCommand>());
    commands_.push_back(std::make_unique<ViewCommand>());
}

int CommandRouter::Run(int argc, char* argv[]) {
    std::vector<std::string> args;
    for (int i = 1; i < argc; ++i) {
        args.push_back(argv[i]);
    }

    GlobalOptions globals;
    std::vector<std::string> remaining = ParseGlobalOptions(args, globals);

    cli::SetColorEnabled(!globals.no_color);

    // '--help' beside a command shows that command's usage; on its own it shows
    // the global help.
    if (globals.show_help) {
        std::string help_target = ExtractCommand(remaining);
        for (const auto& cmd : commands_) {
            if (cmd->Name() == help_target) {
                std::cout << cmd->Usage() << std::endl;
                return 0;
            }
        }
        PrintHelp();
        return 0;
    }
    if (globals.show_version) {
        PrintVersion();
        return 0;
    }

    std::optional<std::string> config_path;
    if (!globals.config_path.empty()) {
        config_path = globals.config_path;
    }
    auto loaded_config = ConfigLoader::Load(config_path);
    if (!loaded_config) {
        return cli::CommandFailure(globals.json_output, "configuration",
                                   loaded_config.error().Description());
    }
    SiriusConfig config = std::move(*loaded_config);

    std::string command_name;
    std::vector<std::string> command_args;

    if (remaining.empty()) {
        PrintHelp();
        return 0;
    } else if (IsLegacySyntax(remaining)) {
        // Legacy: sirius --width 1920 --output foo.ppm, treated as render.
        command_name = "render";
        command_args = remaining;

        if (globals.verbose) {
            cli::Warning("Using legacy CLI syntax. Consider: sirius render [options]");
        }
    } else {
        command_name = ExtractCommand(remaining);
        if (!command_name.empty() && !remaining.empty() && remaining[0] == command_name) {
            command_args = std::vector<std::string>(remaining.begin() + 1, remaining.end());
        } else {
            // Preserve an unrecognised command token so RouteCommand emits a
            // non-zero diagnostic. The empty string is reserved for no command.
            command_name = remaining[0];
            command_args = std::vector<std::string>(remaining.begin() + 1, remaining.end());
        }
    }

    return RouteCommand(command_name, command_args, globals, config);
}

bool CommandRouter::StartsRenderer(int argc, char* argv[]) {
    GlobalOptions globals;
    const auto remaining = ParseGlobalOptions(
        std::vector<std::string>(argv + std::min(argc, 1), argv + argc), globals);
    if (globals.show_help || globals.show_version || remaining.empty()) return false;
    if (IsLegacySyntax(remaining)) return true;
    const auto command = ExtractCommand(remaining);
    return command == "render" || command == "view";
}

void CommandRouter::PrintHelp() {
    cli::Banner();

    std::cout << "Usage: sirius [global-options] <command> [options]\n\n";

    std::cout << "Global Options (recognised anywhere on the command line):\n";
    std::cout << "  -v, --verbose       Enable verbose output\n";
    std::cout << "  --json              Output in JSON format\n";
    std::cout << "  --no-color          Disable colored output\n";
    std::cout << "  --low-impact        Lower priority, half the processors (Windows)\n";
    std::cout << "  --config <path>     Specify config file path\n";
    std::cout << "  -h, --help          Show help (-h with a value is the render height)\n";
    std::cout << "  --version           Show version information\n";
    std::cout << "\n";

    std::cout << "Configuration layering: defaults, then config file, then\n";
    std::cout << "SIRIUS_* environment variables, then command-line flags.\n";
    std::cout << "Environment overrides: SIRIUS_WIDTH, SIRIUS_HEIGHT, SIRIUS_SAMPLES,\n";
    std::cout << "  SIRIUS_TILE_SIZE, SIRIUS_THREADS, SIRIUS_OUTPUT, SIRIUS_METRIC,\n";
    std::cout << "  SIRIUS_MASS, SIRIUS_SPIN, SIRIUS_CHARGE, SIRIUS_DISTANCE,\n";
    std::cout << "  SIRIUS_INCLINATION, SIRIUS_AZIMUTH, SIRIUS_FOV, SIRIUS_BLOOM,\n";
    std::cout << "  SIRIUS_EXPOSURE, SIRIUS_BACKEND\n";
    std::cout << "Vulkan device and memory controls use SIRIUS_VULKAN_DEVICE and\n";
    std::cout << "  SIRIUS_MEMORY_BUDGET_MB.\n";
    std::cout << "\n";

    std::cout << "Commands:\n";
    for (const auto& cmd : commands_) {
        std::cout << "  " << cmd->Name();
        std::size_t pad = 16 - cmd->Name().length();
        std::cout << std::string(pad, ' ') << cmd->Description() << "\n";
    }
    std::cout << "  help            Show this help, or a command's: help render\n";
    std::cout << "\n";

    std::cout << "Run 'sirius <command> --help' for command-specific help.\n";
    std::cout << "\n";

    std::cout << "Examples:\n";
    std::cout << "  sirius render\n";
    std::cout << "  sirius render -a 0.9 --quality standard -o kerr.png\n";
    std::cout << "  sirius info system\n";
    std::cout << "  sirius config show\n";
}

void CommandRouter::PrintVersion() {
    std::cout << "Sirius v" << SIRIUS_VERSION << SIRIUS_VERSION_SUFFIX << "\n";
    std::cout << "General Relativistic Ray Tracer\n";
    std::cout << "\n";
    std::cout << "Build info:\n";
#ifdef SIRIUS_HAS_VULKAN_BACKEND
    std::cout << "  Vulkan backend: compiled in\n";
#else
    std::cout << "  Vulkan backend: not compiled\n";
#endif
    std::cout << "  C++ standard: C++26\n";
}

std::vector<std::string> CommandRouter::ParseGlobalOptions(const std::vector<std::string>& args,
                                                           GlobalOptions& globals) {
    // Global flags are position-independent: no command defines a flag that
    // collides with this set, so a global recognised after a command name is
    // unambiguous.
    std::vector<std::string> remaining;

    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& arg = args[i];

        if (arg == "-v" || arg == "--verbose") {
            globals.verbose = true;
        } else if (arg == "--json") {
            globals.json_output = true;
        } else if (arg == "--no-color") {
            globals.no_color = true;
        } else if (arg == "--config" && i + 1 < args.size()) {
            globals.config_path = args[++i];
        } else if (arg == "--help" || (arg == "-h" && IsLoneHelpFlag(args, i))) {
            globals.show_help = true;
        } else if (arg == "--version") {
            globals.show_version = true;
        } else {
            remaining.push_back(arg);
        }
    }

    return remaining;
}

std::string CommandRouter::ExtractCommand(const std::vector<std::string>& args) {
    if (args.empty()) {
        return "";
    }

    const std::string& first = args[0];

    for (const auto& cmd : commands_) {
        if (first == cmd->Name()) {
            return first;
        }
    }

    if (first == "help") {
        return "help";
    }

    return "";
}

bool CommandRouter::IsLegacySyntax(const std::vector<std::string>& args) {
    if (args.empty()) {
        return false;
    }

    const std::string& first = args[0];

    if (first.substr(0, 2) == "--" || first.substr(0, 1) == "-") {
        for (const auto& cmd : commands_) {
            if (first == cmd->Name()) {
                return false;
            }
        }
        return true;
    }

    return false;
}

int CommandRouter::RouteCommand(const std::string& command_name,
                                const std::vector<std::string>& args, const GlobalOptions& globals,
                                SiriusConfig& config) {
    if (command_name == "help" || command_name.empty()) {
        // 'help <command>' shows that command's usage.
        if (!args.empty() && args.front() != "help") {
            for (const auto& cmd : commands_) {
                if (cmd->Name() == args.front()) {
                    std::cout << cmd->Usage() << std::endl;
                    return 0;
                }
            }
            return cli::CommandFailure(globals.json_output, "dispatch",
                                       "Unknown command: " + args.front());
        }
        PrintHelp();
        return 0;
    }

    // Render and viewer initialisation consume the installed operating volume.
    // Require its receipt to equal the compile-time authority in every mode;
    // Release binaries additionally cannot exist unless that receipt admits
    // every external ideal domain for this exact clean revision. Information
    // commands remain available so a broken volume can diagnose itself.
    if (command_name == "render" || command_name == "view") {
        auto alignment = LoadInstalledAlignmentAuthority();
        if (!alignment) {
            return cli::CommandFailure(globals.json_output, "authority",
                                       "Sirius initialisation declined: " + alignment.error());
        }
        if (alignment->release_enforced && !alignment->satisfied) {
            return cli::CommandFailure(
                globals.json_output, "authority",
                "Sirius release initialisation declined: ultimate ideal is not aligned");
        }
        if (alignment->release_enforced || alignment->qualification_enforced) {
            auto build_gate = LoadInstalledBuildGateAuthority(*alignment);
            if (!build_gate) {
                return cli::CommandFailure(
                    globals.json_output, "authority",
                    "Sirius strict initialisation declined: " + build_gate.error());
            }
        }
        if (alignment->qualification_enforced) {
            cli::Warning(
                "Qualification evidence-generation mode: this execution is candidate evidence, "
                "not a release");
        } else if (!alignment->satisfied) {
#ifdef SIRIUS_PREVIEW_PACKAGE
            cli::Warning("Preview build, not fully qualified");
#else
            cli::Warning(
                "Development mode: the ultimate ideal is not aligned; this execution is "
                "not admissible release evidence");
#endif
        }
    }

    for (auto& cmd : commands_) {
        if (cmd->Name() == command_name) {
            // --help (but not -h, which some commands use for height).
            for (const auto& arg : args) {
                if (arg == "--help") {
                    std::cout << cmd->Usage() << std::endl;
                    return 0;
                }
            }

            return cmd->Execute(args, globals, config);
        }
    }

    const int status =
        cli::CommandFailure(globals.json_output, "dispatch", "Unknown command: " + command_name);
    if (!globals.json_output) std::cout << "\nRun 'sirius help' for available commands.\n";
    return status;
}

}  // namespace sirius::app
