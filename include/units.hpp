/**
 * @file
 * @brief Conversion factors between physical units and geometrized units for a given central mass.
 */

#pragma once

#include <stdexcept>

namespace sbody {
/**
 * @brief Convert physical units to geometrized units with `G = c = M = 1`.
 *
 */
template <typename T>
class Unit {
  public:
    // NOLINTBEGIN(readability-identifier-naming)
    /// Solar mass.
    const T M_sun;
    /// Earth mass.
    const T M_earth;
    /// Jupiter mass.
    const T M_jup;
    /// Second
    const T s;
    /// Minute
    const T min;
    /// Hour
    const T hr;
    /// Day
    const T day;
    /// Year
    const T yr;
    /// Centimeter
    const T cm;
    /// Meter
    const T m;
    /// Kilometer
    const T km;
    /// Solar radius.
    const T R_sun;
    /// The astronomical unit
    const T AU;
    /// Milliparsec
    const T mpc;
    /// Parsec
    const T pc;
    /// Kiloparsec
    const T kpc;
    /// Megaparsec
    const T Mpc;
    /// Gigaparsec
    const T Gpc;
    /// Erg
    const T erg;
    /// Joules
    const T J;
    // NOLINTEND(readability-identifier-naming)

    /**
     * @brief Initialize the unit system
     *
     * @param mass Central black hole mass in solar masses.
     * @throws std::invalid_argument If the mass is nonpositive.
     */
    // [UNT-01] formulas/unt/unt.py
    Unit(T mass)
        : M_sun(1. / mass), M_earth(3.0034893488507934e-06 * M_sun), M_jup(9.545942339693249e-4 * M_sun),
          s(2.0302544672808357e5 * M_sun), min(60. * s), hr(60. * min), day(86400. * s), yr(365.25 * day),
          cm(6.772199944005381e-6 * M_sun), m(100. * cm), km(1000. * m), R_sun(6.957e8 * m), AU(1.495978707e11 * m),
          mpc(3.085677581491367e13 * m), pc(1000. * mpc), kpc(1000. * pc), Mpc(1000. * kpc), Gpc(1000. * Mpc),
          erg(5.595677593689533e-55 * M_sun), J(1.e7 * erg) {
        if (mass <= 0) {
            throw std::invalid_argument("Mass must be positive.");
        }
    }
};
} // namespace sbody
