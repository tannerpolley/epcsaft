#pragma once

#include <chrono>
#include <functional>

#if defined(__linux__) && defined(__GLIBCXX__)
// Only the test caller substitutes a clock. Helpers use the real steady clock.
using Clock = std::chrono::steady_clock;
static thread_local std::function<Clock::time_point()> test_clock;
extern "C" Clock::time_point __real__ZNSt6chrono3_V212steady_clock3nowEv();
extern "C" Clock::time_point __wrap__ZNSt6chrono3_V212steady_clock3nowEv() {
    return test_clock ? test_clock() : __real__ZNSt6chrono3_V212steady_clock3nowEv();
}
#endif
