/**
 * @file precision.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-16
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#if SBODY_PRECISION == 3 || SBODY_PRECISION == 4
#include <boost/multiprecision/cpp_bin_float.hpp>
#endif

namespace sbody {
#if SBODY_PRECISION == 0
using real_t = float;
constexpr const char *PRECISION_NAME = "float";
inline constexpr double DEFAULT_ACCURACY = 1e-5f;
#elif SBODY_PRECISION == 1
using real_t = double;
constexpr const char *PRECISION_NAME = "double";
inline constexpr double DEFAULT_ACCURACY = 1e-10;
#elif SBODY_PRECISION == 2
using real_t = long double;
constexpr const char *PRECISION_NAME = "long double";
inline constexpr double DEFAULT_ACCURACY = 1e-13L;
#elif SBODY_PRECISION == 3
using real_t = boost::multiprecision::cpp_bin_float_quad;
constexpr const char *PRECISION_NAME = "float_quad";
inline const double DEFAULT_ACCURACY = 1e-25;
#elif SBODY_PRECISION == 4
using real_t = boost::multiprecision::cpp_bin_float_oct;
constexpr const char *PRECISION_NAME = "float_oct";
inline const double DEFAULT_ACCURACY = 1e-55;
#else
#error "SBODY_PRECISION must be 0 (float), 1 (double), 2 (long double), 3 (float_quad), or 4 (float_oct)"
#endif
} // namespace sbody
