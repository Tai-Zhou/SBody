/**
 * @file
 * @brief Calculation status codes and the exit code for interrupted runs.
 */

#pragma once

#include <csignal>
#include <string>

namespace sbody {
enum StatusCode {
    // General status
    CONTINUE = -1,
    SUCCESS = 0,
    FAILURE = 1,

    // Numerical
    INVALID_ARGUMENT,
    DOMAIN_ERROR,
    DIVISION_BY_ZERO,
    MAX_ITERATIONS_EXCEEDED,
    SINGULAR_MATRIX,
    NUMERIC_ERROR,
    TRUST_REGION_TOO_SMALL,
    SCALING_REQUIRED,
    STEP_SIZE_TOO_SMALL,

    // Physical
    NO_INTERSECTION_WITH_TARGET_SURFACE,
    FALL_INTO_BLACK_HOLE,

    // Other
    INPUT_OUTPUT_ERROR,
    NOT_IMPLEMENTED,
    COMPUTATION_TIMEOUT,
};

// Report a handled SIGINT with the conventional shell exit status.
inline constexpr int INTERRUPTED_EXIT_CODE = 128 + SIGINT;

std::string toString(StatusCode code);
} // namespace sbody
