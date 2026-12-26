#include "sirius/base/windows_workload.h"

#define NOMINMAX
#include <gtest/gtest.h>

#include <windows.h>

#include <atomic>
#include <cstdio>
#include <filesystem>
#include <string_view>

namespace {
// GoogleTest reports a fault only on the thread that runs the test. Name the
// module of a fault on any other thread, such as a driver's, then let it take
// its usual course. This runs before any handler, because a driver can replace
// the process's last-chance filter. Only the first fault is reported.
LONG WINAPI ReportFault(EXCEPTION_POINTERS* fault) {
    const auto& record = *fault->ExceptionRecord;
    if (record.ExceptionCode != EXCEPTION_ACCESS_VIOLATION &&
        record.ExceptionCode != EXCEPTION_ILLEGAL_INSTRUCTION)
        return EXCEPTION_CONTINUE_SEARCH;
    static std::atomic_flag reported;
    if (reported.test_and_set()) return EXCEPTION_CONTINUE_SEARCH;
    std::fprintf(stderr, "Exception 0x%08lX on thread %lu\n", record.ExceptionCode,
                 GetCurrentThreadId());
    if (record.ExceptionCode == EXCEPTION_ACCESS_VIOLATION && record.NumberParameters >= 2)
        std::fprintf(stderr, "  access type %llu at 0x%llx\n",
                     static_cast<unsigned long long>(record.ExceptionInformation[0]),
                     static_cast<unsigned long long>(record.ExceptionInformation[1]));
    const auto print = [](void* address) {
        HMODULE module{};
        char name[MAX_PATH] = "no loaded module";
        if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                                   GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                               static_cast<const char*>(address), &module))
            GetModuleFileNameA(module, name, MAX_PATH);
        const auto offset = static_cast<char*>(address) - reinterpret_cast<char*>(module);
        std::fprintf(stderr, "  %s+0x%llx\n", name, static_cast<unsigned long long>(offset));
    };
    print(fault->ExceptionRecord->ExceptionAddress);
    void* frames[32]{};
    const int count = CaptureStackBackTrace(0, 32, frames, nullptr);
    for (int i = 0; i < count; ++i) print(frames[i]);
    std::fflush(stderr);
    return EXCEPTION_CONTINUE_SEARCH;
}

int RunTests(int argc, char** argv) {
    AddVectoredExceptionHandler(1, ReportFault);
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
