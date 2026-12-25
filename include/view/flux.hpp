/**
 * @file
 * @brief Bolometric flux and spectral flux density from traced source properties.
 */

#pragma once

namespace sbody {
/**
 * @brief Compute the bolometric flux received by the observer.
 *
 * @param luminosity Intrinsic source luminosity.
 * @param magnification Combined lensing and relativistic magnification.
 * @param doppler_factor Observed frequency divided by emitted frequency.
 * @return Observed flux including the frequency integration factor.
 */
template <typename T>
T flux(T luminosity, T magnification, T doppler_factor) {
    // [OBS-03] formulas/obs/obs.py
    return luminosity * magnification * doppler_factor;
}

/**
 * @brief Compute the observed flux density at a fixed frequency.
 *
 * @param spectral_density Source spectral density evaluated at the emitted frequency.
 * @param magnification Combined lensing and relativistic magnification.
 * @return Observed flux density per unit frequency.
 */
template <typename T>
T fluxDensity(T spectral_density, T magnification) {
    // [OBS-03] formulas/obs/obs.py
    return spectral_density * magnification;
}
} // namespace sbody
