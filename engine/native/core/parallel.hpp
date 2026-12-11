#pragma once

#include "core/trace.hpp"

#include <algorithm>
#include <cstddef>
#include <exception>
#include <thread>
#include <vector>

namespace epcsaft::core {

// Each body visits its contiguous chunk in input order.
template <class Body>
void parallel_for(std::size_t count, unsigned workers, const Body& body) {
    if (count == 0) return;
    const auto chunks = std::min<std::size_t>(count, workers ? workers : std::max(1u, std::thread::hardware_concurrency()));
    if (chunks == 1 || current_trace() || CalculationWork::current() || AssociationObservations::current()) {
        body(0, count);
        return;
    }

    std::vector<std::exception_ptr> failures(chunks);
    const auto run = [&](std::size_t chunk) {
        const auto begin = chunk * (count / chunks) + std::min(chunk, count % chunks);
        const auto end = begin + count / chunks + (chunk < count % chunks);
        try {
            body(begin, end);
        } catch (...) {
            failures[chunk] = std::current_exception();
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(chunks - 1);
    const auto join = [&] {
        for (auto& thread : threads) thread.join();
    };
    try {
        for (std::size_t chunk = 1; chunk < chunks; ++chunk) threads.emplace_back(run, chunk);
    } catch (...) {
        join();
        throw;
    }
    run(0);
    join();
    for (const auto& failure : failures)
        if (failure) std::rethrow_exception(failure);
}

}  // namespace epcsaft::core
