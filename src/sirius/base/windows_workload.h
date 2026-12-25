#pragma once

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

// Run only in a verified process-tree budget. The first process supervises
// the same executable, unless an external supervisor already owns the job.
int RunWindowsWorkload(int argc, char** argv, int (*entry)(int, char**),
                       bool deathTestChild = false);

}  // namespace sirius::base
