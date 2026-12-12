#pragma once

#include <algorithm>
#include <barrier>
#include <cstddef>
#include <new>
#include <system_error>
#include <thread>
#include <vector>

namespace sirius::core::display_detail {

// Keep small previews on the caller. The session supplies the worker limit,
// including the caller, and direct arithmetic callers default to serial.
inline int WorkerCount(int width, int height, int limit) {
    const auto pixels = static_cast<std::size_t>(width) * height;
    return std::max(1, std::min({limit, height, static_cast<int>(pixels / 131072)}));
}

// All scratch allocations precede launch. Work must not throw or leave
// early while peers can still be waiting at a band boundary.
template <typename Work>
void RunWorkers(int requested, Work work) {
    if (requested == 1) {
        work(0, 1, [] {});
        return;
    }
    std::barrier sync(requested);
    int count = 1;
    const auto run = [&](int index) {
        sync.arrive_and_wait();
        work(index, count, [&] { sync.arrive_and_wait(); });
    };
    std::vector<std::jthread> threads;
    threads.reserve(requested - 1);
    // No pixels have been touched yet. If the host cannot start the
    // entire team, partition the same image over the threads we have.
    try {
        for (; count < requested; ++count) threads.emplace_back(run, count);
    } catch (const std::system_error&) {
    } catch (const std::bad_alloc&) {
    }
    for (int i = count; i < requested; ++i) sync.arrive_and_drop();
    run(0);
}
// Contiguous strips keep pointwise operations independent of band scheduling.
template <typename Work>
void ForRows(int width, int height, int limit, Work work) {
    RunWorkers(WorkerCount(width, height, limit), [&](int index, int count, auto) {
        work(index * height / count, (index + 1) * height / count);
    });
}

}  // namespace sirius::core::display_detail
