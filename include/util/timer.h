#pragma once
#include <chrono>

namespace util {

class Timer {
    using Clock = std::chrono::steady_clock;
    Clock::time_point start_;

public:
    Timer() : start_(Clock::now()) {}
    void reset() { start_ = Clock::now(); }
    double elapsed_ms() const {
        return std::chrono::duration<double, std::milli>(Clock::now() - start_).count();
    }
};

}  // namespace util
