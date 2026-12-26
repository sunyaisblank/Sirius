#include "sirius/base/windows_workload.h"

#define NOMINMAX
#include <windows.h>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>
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
constexpr std::uint64_t kMiB = std::uint64_t{1} << 20;
constexpr std::uint64_t kReserve = 2 * kGiB;       // Left for Windows and other programs.
constexpr std::uint64_t kGuardedFree = 12 * kGiB;  // Device tests.
// Retained Vulkan can commit many GiB that no formula here predicts, so it
// keeps the free-memory requirement it had before estimates existed.
constexpr std::uint64_t kVulkanNeed = kGuardedFree - kReserve;
constexpr std::uint64_t kLightCap = 2 * kGiB;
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

// `reason` is the fixed name that is logged; `detail` is what the user reads.
// Neither may need JSON escaping.
int Refuse(const char* reason, DWORD code = 0, const char* detail = nullptr) {
    Record(GetCurrentProcessId(), 0, code, reason);
    if (!detail) detail = reason;
    if (code)
        std::fprintf(stderr, "Sirius workload refused: %s (Windows code %lu)\n", detail, code);
    else
        std::fprintf(stderr, "Sirius workload refused: %s\n", detail);
    // Scripts using --json read one object from stdout, also on refusal.
    if (jsonOutput)
        std::printf(
            "{\"success\":false,\"state\":\"Failed\",\"phase\":\"admission\",\"error\":\"%s\"}\n",
            detail);
    return 75;
}

int RefuseMemory(std::uint64_t need, std::uint64_t free, const char* remedy) {
    char detail[320]{};
    std::snprintf(detail, sizeof(detail),
                  "not enough free memory: this needs about %.1f GiB plus %.1f GiB kept for "
                  "Windows, and %.1f GiB is free. %s",
                  static_cast<double>(need) / kGiB, static_cast<double>(kReserve) / kGiB,
                  static_cast<double>(free) / kGiB, remedy);
    return Refuse("insufficient memory", 0, detail);
}

bool ReadMemory(MEMORYSTATUSEX& memory) {
    memory = {};
    memory.dwLength = sizeof(memory);
    return GlobalMemoryStatusEx(&memory);
}

// Only the spellings that pin Vulkan before configuration is read. 'auto' and
// config files are judged by AdmitRender, which sees the resolved backend.
bool NamesVulkan(const char* name) { return !_stricmp(name, "gpu") || !_stricmp(name, "vulkan"); }

bool ExplicitVulkan(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "--gpu" || (arg == "--backend" && i + 1 < argc && NamesVulkan(argv[i + 1])))
            return true;
        if (arg == "--cpu" || arg == "--no-gpu" || arg == "--backend") return false;
    }
    char value[16]{};
    const auto n = GetEnvironmentVariableA("SIRIUS_BACKEND", value, sizeof(value));
    return n && n < sizeof(value) && NamesVulkan(value);
}

// CPU-only test programs run thousands of short cases. They skip the second
// process and the one-workload lock, but still run under a kernel commit cap.
// The handle stays open for the life of the process.
int ContainSelf() {
    MEMORYSTATUSEX memory;
    if (!ReadMemory(memory)) return Refuse("cannot read physical memory", GetLastError());
    const auto room = AdmitMemory(0, memory.ullAvailPhys, memory.ullAvailPageFile).cap;
    if (room < 256 * kMiB) return Refuse("less than 2.25 GiB of memory is free");
    const HANDLE job = CreateJobObjectW(nullptr, nullptr);
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_JOB_MEMORY;
    limits.JobMemoryLimit = static_cast<SIZE_T>(std::min<std::uint64_t>(kLightCap, room));
    if (!job ||
        !SetInformationJobObject(job, JobObjectExtendedLimitInformation, &limits, sizeof(limits)) ||
        !AssignProcessToJobObject(job, GetCurrentProcess()))
        return Refuse("budget verification failed", GetLastError());
    return 0;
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

std::uint64_t RequiredRenderBytes(const RenderDemand& demand) {
    // Upper bounds that keep the sum far from overflow.
    const auto bounded = [](std::uint64_t value) {
        return std::min(value, std::uint64_t{1} << 40);
    };
    const auto count = [](int value) { return static_cast<std::uint64_t>(std::max(value, 0)); };
    const std::uint64_t pixels = count(demand.width) * count(demand.height);
    const std::uint64_t threads = demand.threads > 0
                                      ? count(demand.threads)
                                      : std::max(1u, std::thread::hardware_concurrency());
    // Code, metric tables and tile state.
    std::uint64_t bytes = 256 * kMiB;
    // Float frame and display passes (64 B), then each image's writer (64 B).
    bytes += bounded(pixels) * (64 + 64 * std::max<std::uint64_t>(count(demand.outputs), 1));
    if (demand.exposure) bytes += bounded(pixels) * 40;  // Sum and assembled frame.
    // Stack and tracer per worker, plus its per-sample orbit events.
    bytes += threads * (4 * kMiB + count(demand.samples) * 128);
    bytes += bounded(demand.sky_texels) * 12;  // RGBA8, its pyramid and the decoder's copies.
    bytes += bounded(demand.catalogue_stars) * 128;
    bytes += bounded(demand.orbit_cache_bytes);
    // Margin: a quarter again and 512 MiB for what is not counted.
    const std::uint64_t need = bytes + bytes / 4 + 512 * kMiB;
    return demand.vulkan ? std::max<std::uint64_t>(need, kVulkanNeed) : need;
}

MemoryAdmission AdmitMemory(std::uint64_t need, std::uint64_t availablePhysical,
                            std::uint64_t availableCommit) {
    const std::uint64_t free = std::min(availablePhysical, availableCommit);
    const std::uint64_t room = free > kReserve ? free - kReserve : 0;
    return {room > 0 && need <= room, std::min<std::uint64_t>(room, kMax)};
}

int AdmitRender(RenderDemand demand) {
    // Outside the shared budget (unit tests) there is nothing to enforce.
    const Handle job(OpenJobObjectW(JOB_OBJECT_QUERY, FALSE, kBudget));
    if (!job) return 0;
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    if (!ReadLimits(job.get(), limits)) return Refuse("lost budget", GetLastError());
    MEMORYSTATUSEX memory;
    if (!ReadMemory(memory)) return Refuse("cannot read physical memory", GetLastError());
    const auto need = RequiredRenderBytes(demand);
    const auto admission = AdmitMemory(need, memory.ullAvailPhys, memory.ullAvailPageFile);
    if (admission.admitted && need <= limits.JobMemoryLimit) return 0;
    const char* remedy = "Close other programs and try again.";
    if (demand.vulkan)
        remedy = "Try --cpu.";
    else if (demand.orbit_cache_bytes > need / 2)
        remedy = "Lower --orbit-cache-mib.";
    else if (static_cast<std::uint64_t>(std::max(demand.width, 0)) *
                 static_cast<std::uint64_t>(std::max(demand.height, 0)) * 128 >
             need / 2)
        remedy = "Lower --width and --height.";
    return RefuseMemory(need, std::min(memory.ullAvailPhys, memory.ullAvailPageFile), remedy);
}

std::uint64_t LowImpactMask(std::uint64_t process, std::uint64_t system) {
    std::uint64_t half = 0;
    for (int left = std::max(1, std::popcount(system) / 2); left && system; --left) {
        half |= system & (~system + 1);  // Lowest remaining processor.
        system &= system - 1;
    }
    // A caller's narrower affinity is never widened.
    return process & half ? process & half : process;
}

void EnterLowImpact() {
    // Either failing leaves Windows defaults; the render itself is unaffected.
    SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
    DWORD_PTR process{}, system{};
    if (GetProcessAffinityMask(GetCurrentProcess(), &process, &system))
        SetProcessAffinityMask(GetCurrentProcess(),
                               static_cast<DWORD_PTR>(LowImpactMask(process, system)));
}

int RunWindowsWorkload(int argc, char** argv, int (*entry)(int, char**), bool deathTestChild,
                       WorkloadClass kind) {
    for (int i = 1; i < argc; ++i)
        if (std::string_view(argv[i]) == "--json") jsonOutput = true;
    const auto run = [&] {
        const int code = entry(argc, argv);
        return code && stopRequested ? kInterrupted : code;
    };
    if (kind == WorkloadClass::LightTest) {
        // A death-test child inherits its parent's cap.
        if (deathTestChild) return entry(argc, argv);
        if (const int refused = ContainSelf()) return refused;
        return run();
    }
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
    MEMORYSTATUSEX memory;
    if (!ReadMemory(memory)) return Refuse("cannot read physical memory", GetLastError());
    std::uint64_t cap = kMax;
    if (kind == WorkloadClass::Render) {
        // The size is not known yet: require the smallest possible render and
        // cap the job at what is free. AdmitRender judges the resolved scene.
        RenderDemand smallest;
        smallest.threads = 1;
        smallest.vulkan = ExplicitVulkan(argc, argv);
        const auto need = RequiredRenderBytes(smallest);
        const auto decision = AdmitMemory(need, memory.ullAvailPhys, memory.ullAvailPageFile);
        if (!decision.admitted)
            return RefuseMemory(
                need, std::min(memory.ullAvailPhys, memory.ullAvailPageFile),
                smallest.vulkan ? "Try --cpu." : "Close other programs and try again.");
        cap = decision.cap;
    } else if (memory.ullAvailPhys < kGuardedFree) {
        char detail[160]{};
        std::snprintf(detail, sizeof(detail),
                      "device tests need 12 GiB of free physical memory and %.1f GiB is free. "
                      "Close other programs and try again.",
                      static_cast<double>(memory.ullAvailPhys) / kGiB);
        return Refuse("insufficient memory", 0, detail);
    }
    const Handle port(CreateIoCompletionPort(INVALID_HANDLE_VALUE, nullptr, 0, 1));
    if (!port) return Refuse("completion port creation failed", GetLastError());
    const Handle job(CreateJobObjectW(nullptr, kBudget));
    if (!job || GetLastError() == ERROR_ALREADY_EXISTS)
        return Refuse("budget unavailable", GetLastError());
    JOBOBJECT_ASSOCIATE_COMPLETION_PORT association{job.get(), port.get()};
    limits.BasicLimitInformation.LimitFlags = kFlags;
    limits.JobMemoryLimit = static_cast<SIZE_T>(cap);
    if (!SetInformationJobObject(job.get(), JobObjectAssociateCompletionPortInformation,
                                 &association, sizeof(association)) ||
        !SetInformationJobObject(job.get(), JobObjectExtendedLimitInformation, &limits,
                                 sizeof(limits)) ||
        !ReadLimits(job.get(), limits))
        return Refuse("budget verification failed", GetLastError());
    return Launch(job.get(), port.get());
}
}  // namespace sirius::base
