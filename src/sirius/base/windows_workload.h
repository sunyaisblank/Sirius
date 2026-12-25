#pragma once

#include <cstdint>
#include <functional>

namespace sirius::base {

#if defined(_WIN32)
// While a scope is alive, the first Ctrl+C, Ctrl+Break or console close sets
// StopRequested and repeats `cancel` until the scope ends, so work stops between
// writes. A second request takes the default action and ends the process.
// Creating the outermost scope clears an earlier request.
class InterruptScope {
  public:
    explicit InterruptScope(std::function<void()> cancel = {});
    ~InterruptScope();
    InterruptScope(const InterruptScope&) = delete;
    InterruptScope& operator=(const InterruptScope&) = delete;

  private:
    std::function<void()> previous_;
};
bool StopRequested();

// The registered console handler, exposed so tests need not raise console
// events. Returns zero when the default action should follow.
int HandleInterrupt(unsigned long event);

// Sirius writes UTF-8. Select it on the console and restore the shell's page.
class Utf8Console {
  public:
    Utf8Console();
    ~Utf8Console();
    Utf8Console(const Utf8Console&) = delete;
    Utf8Console& operator=(const Utf8Console&) = delete;

  private:
    unsigned int previous_;
};
#else
// Other platforms keep the default signal behaviour.
class InterruptScope {
  public:
    explicit InterruptScope(const std::function<void()>& = {}) {}
};
inline bool StopRequested() { return false; }
#endif

#if defined(_WIN32)
// What a render will hold, for admission. Zero fields add nothing.
struct RenderDemand {
    int width = 0;
    int height = 0;
    int samples = 0;                    // Per pixel.
    int threads = 0;                    // Zero: every logical processor.
    int outputs = 1;                    // Full-frame images held at once.
    bool exposure = false;              // Accumulates shutter poses.
    std::uint64_t sky_texels = 0;       // All sky images together.
    std::uint64_t catalogue_stars = 0;  // Point star field.
    std::uint64_t orbit_cache_bytes = 0;
    bool vulkan = false;  // Retained Vulkan, including 'auto' that resolves to it.
};

// Approximation: a deliberately high figure for committed host memory, margin
// included. It is not a measurement. Retained Vulkan has a fixed large floor.
std::uint64_t RequiredRenderBytes(const RenderDemand& demand);

struct MemoryAdmission {
    bool admitted;
    std::uint64_t cap;  // Job commit limit; zero when nothing is left.
};
// Admits `need` only if it fits in both free physical memory and free commit
// after the reserve kept for Windows and other programs.
MemoryAdmission AdmitMemory(std::uint64_t need, std::uint64_t availablePhysical,
                            std::uint64_t availableCommit);

// Call from a supervised worker once the scene is resolved, before allocating.
// Returns zero to continue, or the exit code 75 after printing why not.
int AdmitRender(RenderDemand demand);

// The affinity used for low-impact running: half of the system's processors.
// Repeating it, as the supervised worker does, changes nothing.
std::uint64_t LowImpactMask(std::uint64_t process, std::uint64_t system);
// Below-normal priority on half the processors. Child processes inherit both.
void EnterLowImpact();
#endif

enum class WorkloadClass {
    Guarded,    // Tests that may use a device: 12 GiB free, 36 GiB job.
    Render,     // The application: admitted by need, capped by what is free.
    LightTest,  // CPU-only tests: a small cap on this process, no second one.
};

// Run only in a verified process-tree budget. The first process supervises
// the same executable, unless an external supervisor already owns the job.
int RunWindowsWorkload(int argc, char** argv, int (*entry)(int, char**),
                       bool deathTestChild = false, WorkloadClass kind = WorkloadClass::Guarded);

}  // namespace sirius::base
