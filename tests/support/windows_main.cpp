#include "sirius/base/windows_workload.h"

#include <gtest/gtest.h>

#include <string_view>

namespace {
int RunTests(int argc, char** argv) {
    testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
}  // namespace

int main(int argc, char** argv) {
    bool deathTestChild = false;
    for (int i = 1; i < argc; ++i)
        if (std::string_view(argv[i]).starts_with("--gtest_internal_run_death_test="))
            deathTestChild = true;
    return sirius::base::RunWindowsWorkload(argc, argv, RunTests, deathTestChild);
}
