#include "sirius/base/windows_workload.h"

#include <gtest/gtest.h>

#include <filesystem>
#include <string_view>

namespace {
int RunTests(int argc, char** argv) {
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}

// An explicit list of programs that link no renderer or device backend.
// Anything else, including a new test program, keeps the full supervisor.
sirius::base::WorkloadClass ClassOf(const char* program) {
    const auto name = std::filesystem::path(program).stem().string();
    for (const std::string_view light :
         {"sirius_base_tests", "sirius_core_tests", "sirius_oracle_tests"})
        if (name == light) return sirius::base::WorkloadClass::LightTest;
    return sirius::base::WorkloadClass::Guarded;
}
}  // namespace

int main(int argc, char** argv) {
    bool deathTestChild = false;
    for (int i = 1; i < argc; ++i)
        if (std::string_view(argv[i]).starts_with("--gtest_internal_run_death_test="))
            deathTestChild = true;
    return sirius::base::RunWindowsWorkload(argc, argv, RunTests, deathTestChild, ClassOf(argv[0]));
}
