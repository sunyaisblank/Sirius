#include "sirius/base/windows_workload.h"

#define NOMINMAX
#include <windows.h>

#include <atomic>
#include <cstdio>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace sirius::base {
namespace {
constexpr int kInterrupted = 130;
constexpr DWORD kControlExit = 0xC000013A;  // STATUS_CONTROL_C_EXIT

std::mutex interruptMutex;
std::function<void()> interruptCancel;  // Guarded by interruptMutex.
int interruptScopes = 0;                // Guarded by interruptMutex.
std::atomic<bool> stopRequested{false};
bool jsonOutput = false;

BOOL WINAPI OnConsole(DWORD event) { return HandleInterrupt(event); }

// The supervisor must outlive its worker: closing the job kills the worker
// before it can stop cleanly. The console delivers the same event to both.
BOOL WINAPI OnSupervisorConsole(DWORD event) {
    stopRequested = true;
    // Windows ends a process when its close handler returns.
    if (event != CTRL_C_EVENT && event != CTRL_BREAK_EVENT) Sleep(INFINITE);
    return TRUE;
}
constexpr wchar_t kBudget[] = L"Global\\SiriusBudgetWindowsV1";
constexpr wchar_t kAdmission[] = L"Global\\SiriusHeavyWindowsV1";
constexpr wchar_t kExecution[] = L"Global\\SiriusExecutionWindowsV1";
constexpr SIZE_T kGiB = SIZE_T{1} << 30;
constexpr SIZE_T kMax = 36 * kGiB;
constexpr SIZE_T kWarn = 28 * kGiB;
constexpr DWORD kFlags = JOB_OBJECT_LIMIT_JOB_MEMORY | JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;

struct Close {
    void operator()(HANDLE value) const { CloseHandle(value); }
};
using Handle = std::unique_ptr<void, Close>;

// Keep stdout and successful command diagnostics available to scripts. Store
// only fixed outcome names and counters, never render arguments or scene data.
void Record(DWORD pid, SIZE_T peak, DWORD code, const char* reason) {
    wchar_t directory[32768]{};
    const auto n = GetEnvironmentVariableW(L"LOCALAPPDATA", directory, 32768);
    if (n && n < 32768) {
        const std::wstring root = std::wstring(directory) + L"\\Sirius";
        if (CreateDirectoryW(root.c_str(), nullptr) || GetLastError() == ERROR_ALREADY_EXISTS) {
            const auto path = root + L"\\workloads.jsonl";
            HANDLE file =
                CreateFileW(path.c_str(), FILE_APPEND_DATA, FILE_SHARE_READ | FILE_SHARE_WRITE,
                            nullptr, OPEN_ALWAYS, FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
            if (file != INVALID_HANDLE_VALUE) {
                const Handle owned(file);
                FILETIME time{};
                GetSystemTimeAsFileTime(&time);
                const auto timestamp =
                    (static_cast<unsigned long long>(time.dwHighDateTime) << 32) |
                    time.dwLowDateTime;
                char line[512]{};
                const auto length = std::snprintf(line, sizeof(line),
                                                  "{\"filetime\":%llu,\"pid\":%lu,\"peakBytes\":%"
                                                  "zu,\"code\":%lu,\"reason\":\"%s\"}\n",
                                                  timestamp, pid, peak, code, reason);
                DWORD written{};
                if (length > 0 && static_cast<size_t>(length) < sizeof(line) &&
                    WriteFile(file, line, static_cast<DWORD>(length), &written, nullptr) &&
                    written == static_cast<DWORD>(length))
                    return;
            }
        }
    }
    std::fprintf(stderr, "Sirius cannot record PID %lu peak %zu code %lu (%s)\n", pid, peak, code,
                 reason);
}

int Refuse(const char* reason, DWORD code = 0) {
    Record(GetCurrentProcessId(), 0, code, reason);
    std::fprintf(stderr, "Sirius workload refused: %s (Windows code %lu)\n", reason, code);
    // Scripts using --json read one object from stdout, also on refusal.
    if (jsonOutput)
        std::printf(
            "{\"success\":false,\"state\":\"Failed\",\"phase\":\"admission\",\"error\":\"%s\"}\n",
            reason);
    return 75;
}

struct Lock {
    explicit Lock(const wchar_t* name) : mutex(CreateMutexW(nullptr, FALSE, name)) {
        if (mutex) {
            const auto result = WaitForSingleObject(mutex.get(), 0);
            held = result == WAIT_OBJECT_0 || result == WAIT_ABANDONED;
            if (result == WAIT_FAILED) error = GetLastError();
        } else {
            error = GetLastError();  // Another account or elevation level owns it.
        }
    }
    ~Lock() {
        if (held) ReleaseMutex(mutex.get());
    }
    Handle mutex;
    bool held{};
    DWORD error{};
};

bool ReadLimits(HANDLE job, JOBOBJECT_EXTENDED_LIMIT_INFORMATION& info) {
    return QueryInformationJobObject(job, JobObjectExtendedLimitInformation, &info, sizeof(info),
                                     nullptr) &&
           (info.BasicLimitInformation.LimitFlags & kFlags) == kFlags && info.JobMemoryLimit > 0 &&
           info.JobMemoryLimit <= kMax;
}

int Supervise(HANDLE job, HANDLE port, DWORD pid, HANDLE process) {
    bool warned = false;
    bool denied = false;
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION info{};
    for (;;) {
        DWORD event{};
        ULONG_PTR key{};
        OVERLAPPED* origin{};
        const BOOL received = GetQueuedCompletionStatus(port, &event, &key, &origin, 100);
        if (!received && GetLastError() != WAIT_TIMEOUT)
            return Refuse("completion port error", GetLastError());
        if (received && event == JOB_OBJECT_MSG_JOB_MEMORY_LIMIT) {
            denied = true;
            std::fprintf(stderr, "Sirius job memory denied for PID %zu\n",
                         reinterpret_cast<SIZE_T>(origin));
            if (!TerminateJobObject(job, 137))
                return Refuse("job termination failed", GetLastError());
        }
        if (!ReadLimits(job, info)) return Refuse("lost budget", GetLastError());
        if (!warned && info.PeakJobMemoryUsed >= kWarn) {
            warned = true;
            std::fprintf(stderr, "Sirius: committed memory crossed 28 GiB\n");
        }
        JOBOBJECT_BASIC_ACCOUNTING_INFORMATION usage{};
        if (!QueryInformationJobObject(job, JobObjectBasicAccountingInformation, &usage,
                                       sizeof(usage), nullptr))
            return Refuse("job accounting failed", GetLastError());
        if (usage.ActiveProcesses == 0 &&
            (!received || event == JOB_OBJECT_MSG_ACTIVE_PROCESS_ZERO))
            break;
    }
    // The job can report no active processes before the handle is signalled.
    if (WaitForSingleObject(process, INFINITE) != WAIT_OBJECT_0)
        return Refuse("cannot await the worker", GetLastError());
    DWORD code{};
    if (!GetExitCodeProcess(process, &code)) return Refuse("cannot read exit code", GetLastError());
    const bool interrupted = code == kControlExit || (code && stopRequested);
    if (denied)
        code = 137;
    else if (interrupted)
        code = kInterrupted;
    else if (code >= 0xC0000000)
        std::fprintf(stderr, "Sirius worker terminated abnormally (code 0x%08lX)\n", code);
    Record(pid, info.PeakJobMemoryUsed, code,
           denied        ? "memory cap"
           : interrupted ? "interrupted"
           : code        ? "child failed"
                         : "completed");
    return static_cast<int>(code);
}

// Attach at creation. Even if the launcher dies before CreateProcessW returns,
// no unconstrained worker can escape or remain suspended.
int Launch(HANDLE job, HANDLE port) {
    SIZE_T size{};
    InitializeProcThreadAttributeList(nullptr, 1, 0, &size);
    if (!size) return Refuse("attribute sizing failed", GetLastError());
    std::vector<unsigned char> storage(size);
    STARTUPINFOEXW start{};
    start.StartupInfo.cb = sizeof(start);
    start.lpAttributeList = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(storage.data());
    if (!InitializeProcThreadAttributeList(start.lpAttributeList, 1, 0, &size))
        return Refuse("attribute creation failed", GetLastError());
    const std::unique_ptr<std::remove_pointer_t<LPPROC_THREAD_ATTRIBUTE_LIST>,
                          decltype(&DeleteProcThreadAttributeList)>
        cleanup(start.lpAttributeList, DeleteProcThreadAttributeList);
    if (!UpdateProcThreadAttribute(start.lpAttributeList, 0, PROC_THREAD_ATTRIBUTE_JOB_LIST, &job,
                                   sizeof(job), nullptr, nullptr))
        return Refuse("job assignment failed", GetLastError());
    wchar_t image[32768]{};
    const DWORD length = GetModuleFileNameW(nullptr, image, 32768);
    if (!length || length == 32768) return Refuse("unresolved image", GetLastError());
    std::wstring command(GetCommandLineW());
    PROCESS_INFORMATION child{};
    if (!SetConsoleCtrlHandler(OnSupervisorConsole, TRUE))
        return Refuse("console handler failed", GetLastError());
    if (!CreateProcessW(image, command.data(), nullptr, nullptr, TRUE, EXTENDED_STARTUPINFO_PRESENT,
                        nullptr, nullptr, &start.StartupInfo, &child))
        return Refuse("contained launch failed", GetLastError());
    const Handle process(child.hProcess);
    const Handle thread(child.hThread);
    return Supervise(job, port, child.dwProcessId, process.get());
}
}  // namespace

InterruptScope::InterruptScope(std::function<void()> cancel) {
    static const BOOL installed = SetConsoleCtrlHandler(OnConsole, TRUE);
    (void)installed;  // Without a handler the default action still stops Sirius.
    const std::lock_guard lock(interruptMutex);
    if (!interruptScopes++) stopRequested = false;
    previous_ = interruptCancel;
    if (cancel) interruptCancel = std::move(cancel);
}

InterruptScope::~InterruptScope() {
    const std::lock_guard lock(interruptMutex);
    interruptCancel = std::move(previous_);
    --interruptScopes;
}

bool StopRequested() { return stopRequested; }

int HandleInterrupt(unsigned long event) {
    {
        const std::lock_guard lock(interruptMutex);
        if (!interruptScopes || stopRequested.exchange(true)) return FALSE;
    }
    // A render resets its cancellation token on start, so repeat the request.
    for (;;) {
        {
            const std::lock_guard lock(interruptMutex);
            if (!interruptScopes) break;
            if (interruptCancel) interruptCancel();
        }
        Sleep(20);
    }
    // Windows ends a process when its close handler returns; let main finish.
    if (event != CTRL_C_EVENT && event != CTRL_BREAK_EVENT) Sleep(INFINITE);
    return TRUE;
}

Utf8Console::Utf8Console() : previous_(GetConsoleOutputCP()) {
    if (previous_) SetConsoleOutputCP(CP_UTF8);  // Zero means no console.
}

Utf8Console::~Utf8Console() {
    if (previous_) SetConsoleOutputCP(previous_);
}

int RunWindowsWorkload(int argc, char** argv, int (*entry)(int, char**), bool deathTestChild) {
    for (int i = 1; i < argc; ++i)
        if (std::string_view(argv[i]) == "--json") jsonOutput = true;
    const auto run = [&] {
        const int code = entry(argc, argv);
        return code && stopRequested ? kInterrupted : code;
    };
    Handle existing(OpenJobObjectW(JOB_OBJECT_QUERY, FALSE, kBudget));
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    if (existing) {
        BOOL member{};
        if (!IsProcessInJob(GetCurrentProcess(), existing.get(), &member) || !member ||
            !ReadLimits(existing.get(), limits))
            return Refuse(
                "another Sirius render or view is running, or the parent job is unverified");
        // Holding a job handle in the worker would defeat kill-on-close.
        existing.reset();
        // A GoogleTest death-test child runs synchronously under its parent.
        if (deathTestChild) return entry(argc, argv);
        const Lock execution(kExecution);
        if (!execution.held) return Refuse("another heavy workload is running", execution.error);
        return run();
    }
    if (GetLastError() != ERROR_FILE_NOT_FOUND)
        return Refuse("cannot inspect budget", GetLastError());
    const Lock admission(kAdmission);
    if (!admission.held)
        return Refuse("another Sirius render or view is already running", admission.error);
    MEMORYSTATUSEX memory{};
    memory.dwLength = sizeof(memory);
    if (!GlobalMemoryStatusEx(&memory))
        return Refuse("cannot read physical memory", GetLastError());
    if (memory.ullAvailPhys < 12 * kGiB) {
        std::fprintf(stderr, "Sirius: %.1f of %.1f GiB physical memory is available\n",
                     static_cast<double>(memory.ullAvailPhys) / kGiB,
                     static_cast<double>(memory.ullTotalPhys) / kGiB);
        return Refuse("less than 12 GiB of physical memory available");
    }
    const Handle port(CreateIoCompletionPort(INVALID_HANDLE_VALUE, nullptr, 0, 1));
    if (!port) return Refuse("completion port creation failed", GetLastError());
    const Handle job(CreateJobObjectW(nullptr, kBudget));
    if (!job || GetLastError() == ERROR_ALREADY_EXISTS)
        return Refuse("budget unavailable", GetLastError());
    JOBOBJECT_ASSOCIATE_COMPLETION_PORT association{job.get(), port.get()};
    limits.BasicLimitInformation.LimitFlags = kFlags;
    limits.JobMemoryLimit = kMax;
    if (!SetInformationJobObject(job.get(), JobObjectAssociateCompletionPortInformation,
                                 &association, sizeof(association)) ||
        !SetInformationJobObject(job.get(), JobObjectExtendedLimitInformation, &limits,
                                 sizeof(limits)) ||
        !ReadLimits(job.get(), limits))
        return Refuse("budget verification failed", GetLastError());
    return Launch(job.get(), port.get());
}
}  // namespace sirius::base
