// Program entry point. Routes every command line through the CLI command
// router; uncaught exceptions become a non-zero exit with a diagnostic. Ported
// from CREP001A.cpp.

#include "sirius/app/cli/command_router.h"

#if defined(_WIN32)
#include "sirius/base/windows_workload.h"
#endif

#include <exception>
#include <iostream>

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
    try {
        if (!sirius::app::CommandRouter{}.StartsRenderer(argc, argv)) return RunSirius(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    return sirius::base::RunWindowsWorkload(argc, argv, RunSirius);
#else
    return RunSirius(argc, argv);
#endif
}
