/**
 * @file
 * @brief Numerical constants for photon cone sampling and angular calculations.
 */

#pragma once

#include <boost/math/constants/constants.hpp>

namespace sbody {
// [UNT-04] formulas/unt/unt.py
/// Square root of 27.
constexpr long double M_SQRT27 = 5.19615242270663188058233902451761710l;

/// Angular radius of the sampling cone in radians.
constexpr long double EPSILON = 1e-10l;

/// Sine of the sampling angle.
constexpr long double SIN_EPSILON = 1e-10l;

/// Cosine of the sampling angle.
constexpr long double COS_EPSILON = 0.999999999999999999995l;

/// Area of a circle with radius `EPSILON`.
constexpr long double EPSILON_CIRCLE_AREA = boost::math::long_double_constants::pi * EPSILON * EPSILON;

/// Sample number.
constexpr int SAMPLE_NUMBER = 100;

/// The angle corresponding to the sample number.
constexpr long double ANGLE_INTERVAL = boost::math::long_double_constants::two_pi / SAMPLE_NUMBER;

/// Area of the regular polygon with SAMPLE_NUMBER edges.
constexpr long double EPSILON_POLYGON_AREA = 0.06279051952931337 / ANGLE_INTERVAL * EPSILON_CIRCLE_AREA;
// For C++20
// constexpr long double EPSILON_POLYGON_AREA = std::sin(boost::math::long_double_constants::two_pi / SAMPLE_NUMBER) /
// ANGLE_INTERVAL * EPSILON_CIRCLE_AREA;
} // namespace sbody
