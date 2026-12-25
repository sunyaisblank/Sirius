// Program entry point. Routes every command line through the CLI command
// router; uncaught exceptions become a non-zero exit with a diagnostic. Ported
// from CREP001A.cpp.

#include "sirius/app/cli/command_router.h"

#if defined(_WIN32)
#include "sirius/base/windows_workload.h"
#endif

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string_view>
#include <vector>

namespace {
int RunSirius(int argc, char* argv[]) {
    try {
        sirius::app::CommandRouter router;
        return router.Run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Fatal error: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "Unknown fatal error occurred." << std::endl;
        return 1;
    }
}
}  // namespace

int main(int argc, char* argv[]) {
#if defined(_WIN32)
    const sirius::base::Utf8Console console;
    // Low-impact running is a process setting, so it is taken off the command
    // line here. The supervised worker repeats this, which is harmless.
    std::vector<char*> args(argv, argv + argc);
    const auto flags = std::erase_if(
        args, [](const char* arg) { return std::string_view(arg) == "--low-impact"; });
    const char* setting = std::getenv("SIRIUS_LOW_IMPACT");
    if (flags || (setting && *setting && std::string_view(setting) != "0"))
        sirius::base::EnterLowImpact();
    argc = static_cast<int>(args.size());
    args.push_back(nullptr);
    argv = args.data();
    try {
        if (!sirius::app::CommandRouter{}.StartsRenderer(argc, argv)) return RunSirius(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    return sirius::base::RunWindowsWorkload(argc, argv, RunSirius, false,
                                            sirius::base::WorkloadClass::Render);
#else
    return RunSirius(argc, argv);
#endif
}
