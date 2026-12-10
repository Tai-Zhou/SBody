/**
 * @file benchmark.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-15
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <atomic>
#include <cstddef>

namespace sbody {
int serialBenchmark(const std::atomic_flag &interrupt_requested);
int parallelBenchmark(std::size_t thread_num, const std::atomic_flag &interrupt_requested);
} // namespace sbody
