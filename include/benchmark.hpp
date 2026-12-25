/**
 * @file
 * @brief Entry points for the command-line benchmarks.
 */

#pragma once

#include <atomic>
#include <cstddef>

namespace sbody {
int serialBenchmark(const std::atomic_flag &interrupt_requested);
int parallelBenchmark(std::size_t thread_num, const std::atomic_flag &interrupt_requested);
} // namespace sbody
