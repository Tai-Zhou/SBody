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

#include <cstddef>

namespace sbody {
int serialBenchmark();
int parallelBenchmark(std::size_t thread_num);
} // namespace sbody
