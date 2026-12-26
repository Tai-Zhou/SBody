/**
 * @file
 * @brief Schwarzschild orbital dynamics and photon tracing.
 */

#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>

#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/ellint_1.hpp>
#include <boost/math/special_functions/ellint_2.hpp>
#include <boost/math/special_functions/ellint_3.hpp>
#include <boost/math/special_functions/jacobi_elliptic.hpp>
// #include <boost/math/special_functions/next.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/toms748_solve.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/constants.hpp"
#include "math/geometry.hpp"
#include "math/solver/polynomial.hpp"
#include "math/special_functions.hpp"
#include "metric/metric.hpp"

namespace sbody {
template <typename T>
class Schwarzschild : public Metric<T> {
  public:
    Schwarzschild() = default;
    std::string name() const override { return "Schwarzschild"; }
    // [MET-03] formulas/met/metric.py
    int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                     boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const override {
        metric.clear();
        metric(0, 0) = -(1. - 2. / position[1]);
        metric(1, 1) = position[1] / (position[1] - 2.);
        metric(2, 2) = position[1] * position[1];
        metric(3, 3) = power2(position[1] * sinTheta(position[2]));
        return position[1] == 2. ? StatusCode::DIVISION_BY_ZERO : StatusCode::SUCCESS;
    }
    // [MET-04] formulas/met/metric.py
    T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1, T y2,
                   T y3) const override {
        return -(1. - 2. / position[1]) * x0 * y0 + position[1] * x1 * y1 / (position[1] - 2.) +
               position[1] * position[1] * x2 * y2 + power2(position[1] * sinTheta(position[2])) * x3 * y3;
    }
    // [MET-06] formulas/met/metric.py
    int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::sin;
        const T dt_dtau = 1. / y[4], r2 = power2(y[1]);
        y[2] = mapTheta(y[2]);
        y[4] = (y[4] - 1. + 2. / y[1]) * dt_dtau; // 1 + p_t
        y[5] *= y[1] / (y[1] - 2.) * dt_dtau;
        y[6] *= r2 * dt_dtau;
        y[7] *= r2 * power2(sin(y[2])) * dt_dtau;
        return StatusCode::SUCCESS;
    }
    // [MET-06] formulas/met/metric.py
    int hamiltonianToLagrangian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        const bool non_zero_p_phi = (y[7] != 0.);
        if (poleSign(y[2]) != 0 && non_zero_p_phi) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T r_1 = 1. / y[1], g11_1 = 1. - 2. * r_1;
        y[4] = -g11_1 / (y[4] - 1.);
        y[5] *= g11_1 * y[4];
        y[6] *= r_1 * r_1 * y[4];
        if (non_zero_p_phi) {
            y[7] *= power2(r_1 / sinTheta(y[2])) * y[4];
        }
        return StatusCode::SUCCESS;
    }
    int fastTrace(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                  const T r_object, const T theta_object, const T phi_object,
                  const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon_object,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &photon_emission_time,
                  [[maybe_unused]] T absolute_accuracy, [[maybe_unused]] T relative_accuracy,
                  const InfraContext &infra_context) const override {
        using std::abs, std::atan2, std::cos, std::copysign, std::hypot, std::isfinite, std::log, std::sin, std::sqrt,
            std::tanh;
        // [RYT-04] formulas/ryt/ray.py
        const T sin_theta_object = sinTheta(theta_object), cos_theta_object = cosTheta(theta_object),
                sin_phi_object = sin(phi_object), cos_phi_object = cos(phi_object);
        const T sin_observer_object =
            hypot(sin_theta_observer * cos_theta_object * cos_phi_object - cos_theta_observer * sin_theta_object,
                  sin_theta_observer * sin_phi_object);
        const T cos_observer_object =
            sin_theta_observer * sin_theta_object * cos_phi_object + cos_theta_observer * cos_theta_object;
        // The angular separation's sine can retain trigonometric roundoff at the antipode.
        const bool antipodal = cos_observer_object < 0. && sin_observer_object <= 4. * boost::math::tools::epsilon<T>();
        const T delta_phi = antipodal ? boost::math::constants::pi<T>() : atan2(sin_observer_object, cos_observer_object);
        const T u0 = 1. / r_observer, u1 = 1. / r_object, u12 = u1 * u1;
        const T g11_1 = 1. - 2. * u1;
        photon_object[1] = r_object;
        photon_object[2] = theta_object;
        photon_object[3] = phi_object;
        const T f_observer = 1. - 2. * u0;
        photon_object[4] = g11_1 / f_observer; // dlambda/dt = 1 at the observer.
        photon_observer.clear();
        photon_observer[1] = r_observer;
        photon_observer[2] = mapTheta(theta_observer);
        photon_observer[4] = 2. * u0; // 1 + p_t
        if (delta_phi == 0.) {
            alpha = 0.;
            beta = 0.;
            photon_object[0] = (r_object - r_observer) / f_observer;
            photon_object[5] = g11_1;
            photon_object[6] = 0.;
            photon_object[7] = 0.;
            photon_emission_time = r_object + 2. * log((r_object - 2.) / (r_observer - 2.));
            photon_observer[5] = 1.;
            return StatusCode::SUCCESS;
        }
        const bool has_turning_point = u1 * 3. < 1.;
        T lower_bound = T{0.}, upper_bound = r_object / sqrt(g11_1), turning_phi, x02[2];
        if (has_turning_point) {
            polySolveQuadratic(T{2.}, -g11_1, -g11_1 * u1, x02); // remove (x-u1) as cubic_roots[1] = u1
            // Use b3/a3 <= b2/a2 <= b1/a1 <= b4/a4 for the angular and inverse-power integrals.
            turning_phi =
                boost::math::constants::half_root_two<T>() *
                ellipticIntegral(0, u0, u1, T{1.}, T{0.}, T{1.}, T{0.}, x02[1], T{-1.}, u1, T{-1.}, -x02[0], T{1.}, false);
        } else { // there is no turning point on the trajectory
            upper_bound = T{M_SQRT27};
            turning_phi = boost::math::constants::pi<T>(); // make delta_phi <= turning_phi
        }
        const bool turned = delta_phi > turning_phi;
        T lower_value = -delta_phi, upper_value = turning_phi - delta_phi;
        // At the critical impact the angle diverges and the tanh residual tends to +1.
        if (turned) {
            lower_bound = T{M_SQRT27};
            lower_value = T{1.};
            upper_value = tanh(upper_value);
        } else if (!has_turning_point) {
            lower_value = tanh(lower_value);
            upper_value = T{1.};
        }
        std::pair<T, T> impact_root;
        std::array<T, 3> r_cubic_roots, u_cubic_roots;
        if (has_turning_point && abs(turning_phi - delta_phi) <= boost::math::tools::root_epsilon<T>()) {
            impact_root = {upper_bound, upper_bound};
        } else {
            boost::uintmax_t max_iteration = 64;
            try {
                impact_root = boost::math::tools::toms748_solve(
                    [&](T l) -> T {
                        if (l == lower_bound) {
                            return lower_value;
                        }
                        if (l == upper_bound) {
                            return upper_value;
                        }
                        const T l2 = l * l;
                        const int root_num = polySolveCubic(T{0.}, -l2, T{2.} * l2, r_cubic_roots.begin());
                        u_cubic_roots[0] = T{1.} / r_cubic_roots[0];
                        T phi;
                        if (root_num == 3) { // r^3 - l^2 * r + 2 * l^2 = 0
                            u_cubic_roots[1] = T{1.} / r_cubic_roots[2];
                            u_cubic_roots[2] = T{1.} / r_cubic_roots[1];
                            if (u_cubic_roots[1] < u1) { // cubic_roots[1] < u1 < cubic_roots[1] + EPSILON
                                phi = boost::math::constants::half_root_two<T>() *
                                      ellipticIntegral(0, u0, u1, T{1.}, T{0.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.}, u1,
                                                       T{-1.}, -u_cubic_roots[0], T{1.}, false);
                            } else if (turned) { // u1 -> turning point -> u1 -> u0
                                phi =
                                    boost::math::constants::root_two<T>() *
                                        ellipticIntegral(0, u1, u_cubic_roots[1], T{1.}, T{0.}, T{1.}, T{0.}, u_cubic_roots[2],
                                                         T{-1.}, u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                                    boost::math::constants::half_root_two<T>() *
                                        ellipticIntegral(0, u0, u1, T{1.}, T{0.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                                         u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false);
                            } else { // u1 -> u0
                                phi = boost::math::constants::half_root_two<T>() *
                                      ellipticIntegral(0, u0, u1, T{1.}, T{0.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                                       u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false);
                            }
                        } else { // impact_parameter < sqrt(27)
                            phi = boost::math::constants::half_root_two<T>() *
                                  ellipticIntegral2Complex(0, u0, u1, T{1.}, T{0.}, -0.5 * r_cubic_roots[0] / l2,
                                                           u_cubic_roots[0] - T{0.5}, T{1.}, T{1.}, T{0.}, -u_cubic_roots[0],
                                                           T{1.}, false);
                        }
                        return turned || !has_turning_point ? tanh(phi - delta_phi) : phi - delta_phi;
                    },
                    lower_bound, upper_bound, lower_value, upper_value, boost::math::tools::eps_tolerance<T>(), max_iteration);
            } catch (const std::exception &e) {
                infra_context.logger_.warning("Failed to find impact root: {}, delta_phi {} turning_phi", e.what(),
                                              delta_phi < turning_phi ? "<" : ">");
                return StatusCode::FAILURE;
            }
            if (!boost::math::tools::eps_tolerance<T>()(impact_root.first, impact_root.second)) {
                return StatusCode::MAX_ITERATIONS_EXCEEDED;
            }
        }
        T impact_root_value = 0.5 * (impact_root.first + impact_root.second),
          impact_root_value2 = impact_root_value * impact_root_value;
        const bool near_turning_point = has_turning_point && impact_root_value == upper_bound;
        int root_num = 3;
        if (near_turning_point) {
            u_cubic_roots = {x02[0], u1, x02[1]};
        } else {
            root_num = polySolveCubic(T{0.}, -impact_root_value2, T{2.} * impact_root_value2, r_cubic_roots.begin());
            u_cubic_roots[0] = T{1.} / r_cubic_roots[0];
            if (root_num == 3) {
                u_cubic_roots[1] = T{1.} / r_cubic_roots[2];
                u_cubic_roots[2] = T{1.} / r_cubic_roots[1];
            }
        }
        if (root_num == 3) {
            if (u_cubic_roots[1] < u1) { // cubic_roots[1] < u1 < cubic_roots[1] + EPSILON
                const T ellip_int_4 = ellipticIntegral(-4, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.}, u1,
                                                       T{-1.}, -u_cubic_roots[0], T{1.}, false);
                photon_object[0] =
                    -boost::math::constants::half_root_two<T>() * ellip_int_4 / (impact_root_value * (1. - 2. * u0));
                photon_emission_time =
                    r_observer - boost::math::constants::half_root_two<T>() *
                                     (ellip_int_4 +
                                      2. * ellipticIntegral(-2, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                                            u1, T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                                      4. * ellipticIntegral(-2, u0, u1, T{1.}, T{-2.}, u1, T{-1.}, -u_cubic_roots[0], T{1.},
                                                            u_cubic_roots[2], T{-1.}, T{1.}, T{0.}, false)) /
                                     impact_root_value;
            } else if (turned && !near_turning_point) { // u1 -> turning point -> u1 -> u0
                const T ellip_int_4 =
                    2. * ellipticIntegral(-4, u1, u_cubic_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                          u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                    ellipticIntegral(-4, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.}, u_cubic_roots[1], T{-1.},
                                     -u_cubic_roots[0], T{1.}, false);
                photon_object[0] =
                    -boost::math::constants::half_root_two<T>() * ellip_int_4 / (impact_root_value * (1. - 2. * u0));
                photon_emission_time =
                    r_observer -
                    boost::math::constants::half_root_two<T>() *
                        (ellip_int_4 +
                         4. * ellipticIntegral(-2, u1, u_cubic_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                               u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                         2. * ellipticIntegral(-2, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                               u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                         8. * ellipticIntegral(-2, u1, u_cubic_roots[1], T{1.}, T{-2.}, u_cubic_roots[1], T{-1.},
                                               -u_cubic_roots[0], T{1.}, u_cubic_roots[2], T{-1.}, T{1.}, T{0.}, false) +
                         4. * ellipticIntegral(-2, u0, u1, T{1.}, T{-2.}, u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.},
                                               u_cubic_roots[2], T{-1.}, T{1.}, T{0.}, false)) /
                        impact_root_value;
            } else { // u1 -> u0
                const T ellip_int_4 = ellipticIntegral(-4, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                                       u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false);
                photon_object[0] =
                    -boost::math::constants::half_root_two<T>() * ellip_int_4 / (impact_root_value * (1. - 2. * u0));
                photon_emission_time =
                    r_observer -
                    boost::math::constants::half_root_two<T>() *
                        (ellip_int_4 +
                         2. * ellipticIntegral(-2, u0, u1, T{0.}, T{1.}, T{1.}, T{0.}, u_cubic_roots[2], T{-1.},
                                               u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.}, false) +
                         4. * ellipticIntegral(-2, u0, u1, T{1.}, T{-2.}, u_cubic_roots[1], T{-1.}, -u_cubic_roots[0], T{1.},
                                               u_cubic_roots[2], T{-1.}, T{1.}, T{0.}, false)) /
                        impact_root_value;
            }
        } else { // impact_parameter < sqrt(27)
            const T ellip_int_4 =
                ellipticIntegral2Complex(-4, u0, u1, T{0.}, T{1.}, T{-0.5} / (impact_root_value2 * u_cubic_roots[0]),
                                         u_cubic_roots[0] - T{0.5}, T{1.}, T{1.}, T{0.}, -u_cubic_roots[0], T{1.}, false);
            photon_object[0] = -boost::math::constants::half_root_two<T>() * ellip_int_4 / (impact_root_value * (1. - 2. * u0));
            photon_emission_time =
                r_observer -
                boost::math::constants::half_root_two<T>() *
                    (ellip_int_4 +
                     2. * ellipticIntegral2Complex(-2, u0, u1, T{0.}, T{1.}, T{-0.5} / (impact_root_value2 * u_cubic_roots[0]),
                                                   u_cubic_roots[0] - T{0.5}, T{1.}, T{1.}, T{0.}, -u_cubic_roots[0], T{1.},
                                                   false) +
                     4. * ellipticIntegral2Complex(-2, u0, u1, T{1.}, T{-2.}, T{-0.5} / (impact_root_value2 * u_cubic_roots[0]),
                                                   u_cubic_roots[0] - T{0.5}, T{1.}, -u_cubic_roots[0], T{1.}, T{1.}, T{0.},
                                                   false)) /
                    impact_root_value;
        }
        if (near_turning_point) {
            // Retain the signed first-order displacement when the impact rounds to the tangent value.
            const T offset = delta_phi - turning_phi;
            photon_object[5] = -sqrt(g11_1) * (1. - 3. * u1) * offset;
            photon_object[0] -= r_object * sqrt(g11_1) * offset / f_observer;
            photon_emission_time -= impact_root_value * offset;
        } else if (turned) {
            photon_object[5] = -g11_1 * squareRoot(1. - g11_1 * u12 * impact_root_value2);
        } else {
            photon_object[5] = g11_1 * squareRoot(1. - g11_1 * u12 * impact_root_value2);
        }
        if (antipodal) {
            const bool object_on_axis = poleSign(theta_object) != 0;
            const T polar_velocity = object[6];
            const T azimuthal_velocity = object_on_axis ? T{0.} : sin_theta_object * object[7];
            const T transverse_speed = hypot(polar_velocity, azimuthal_velocity);
            if (!isfinite(transverse_speed)) {
                return StatusCode::NUMERIC_ERROR;
            }

            // The forward emission tangent also gives the backward screen direction after half a turn.
            // Use the target's positive polar direction when its transverse velocity vanishes.
            const T polar_direction = transverse_speed > 0. ? polar_velocity / transverse_speed : T{1.};
            const T azimuthal_direction = transverse_speed > 0. ? azimuthal_velocity / transverse_speed : T{0.};
            const T x = cos_theta_object * cos_phi_object * polar_direction - sin_phi_object * azimuthal_direction;
            const T y = cos_theta_object * sin_phi_object * polar_direction + cos_phi_object * azimuthal_direction;
            const T z = -sin_theta_object * polar_direction;
            alpha = impact_root_value * y;
            beta = impact_root_value * (sin_theta_observer * z - cos_theta_observer * x);

            const T photon_angular_speed = g11_1 * u12 * impact_root_value;
            photon_object[6] = photon_angular_speed * polar_direction;
            photon_object[7] = object_on_axis ? T{0.} : photon_angular_speed * azimuthal_direction / sin_theta_object;
        } else if (poleSign(theta_object) != 0) {
            alpha = 0.;
            beta = copysign(impact_root_value, cos_theta_object);
            photon_object[3] = 0.;
            photon_object[6] = g11_1 * u12 * beta;
            photon_object[7] = 0.;
        } else {
            alpha = impact_root_value / sin_observer_object * sin_theta_object * sin_phi_object;
            beta = impact_root_value / sin_observer_object *
                   (cos_theta_object * sin_theta_observer - sin_theta_object * cos_phi_object * cos_theta_observer);
            if (alpha == 0.) {
                photon_object[6] = copysign(g11_1 * u12 * impact_root_value,
                                            beta * cos_phi_object - alpha * cos_theta_observer * sin_phi_object);
                photon_object[7] = 0.;
            } else {
                const T azimuthal_impact = alpha * sin_theta_observer / sin_theta_object;
                photon_object[6] = copysign(g11_1 * u12 * squareRoot(impact_root_value2 - power2(azimuthal_impact)),
                                            beta * cos_phi_object - alpha * cos_theta_observer * sin_phi_object);
                photon_object[7] = -g11_1 * u12 * azimuthal_impact / sin_theta_object;
            }
        }
        if (!isfinite(photon_object[7])) {
            return StatusCode::NUMERIC_ERROR;
        }
        // The image coordinates here are signed impact components, not coordinate slopes.
        const T radial = 1. - f_observer * u0 * u0 * impact_root_value2;
        if (!(radial >= 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        photon_observer[5] = sqrt(radial);
        if (const int pole = poleSign(theta_observer); pole != 0) {
            photon_observer[3] = wrapToPi(atan2(alpha, -pole * beta));
            photon_observer[6] = -pole * f_observer * impact_root_value;
        } else {
            photon_observer[6] = f_observer * beta;
            photon_observer[7] = -f_observer * alpha * sin_theta_observer;
        }
        return StatusCode::SUCCESS;
    }
    int fastShadow([[maybe_unused]] const T r_observer, [[maybe_unused]] const T theta_observer,
                   [[maybe_unused]] const T sin_theta_observer, [[maybe_unused]] const T cos_theta_observer,
                   [[maybe_unused]] const T alpha, [[maybe_unused]] const T beta,
                   [[maybe_unused]] const T r_min) const override {
        // [RYT-04] formulas/ryt/ray.py
        if (alpha * alpha + beta * beta <= 27.) {
            return 0;
        }
        return 1;
    }
    // [ORB-07] formulas/orb/orbit.py
    T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (time == TimeSystem::T) {
                return (y[1] - 2.) / (y[1] * y[4]);
            }
            // time == TimeSystem::TAU
            return (1. - 2. / y[1]) * y[4];
        } // dynamics == DynamicalSystem::HAMILTONIAN
        return 1. - y[4];
    }
    // [ORB-07] formulas/orb/orbit.py
    T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                      DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (time == TimeSystem::T) {
                return power2(y[1] * sinTheta(y[2])) * y[7] / y[4];
            }
            // time == TimeSystem::TAU
            return power2(y[1] * sinTheta(y[2])) * y[7];
        } // dynamics == DynamicalSystem::HAMILTONIAN
        return y[7];
    }
    // [ORB-07] formulas/orb/orbit.py
    T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, [[maybe_unused]] const T mu2, TimeSystem time,
                     DynamicalSystem dynamics) const override {
        using std::tan;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (time == TimeSystem::T) {
                return power4(y[1]) * (power2(y[6]) + power2(y[7] * cosTheta(y[2]) * sinTheta(y[2]))) / power2(y[4]);
            }
            // time == TimeSystem::TAU
            return power4(y[1]) * (power2(y[6]) + power2(y[7] * cosTheta(y[2]) * sinTheta(y[2])));
        } // dynamics == DynamicalSystem::HAMILTONIAN
        if (y[7] == 0.) {
            return power2(y[6]);
        } else if (poleSign(y[2]) != 0) {
            throw std::domain_error("Non-zero angular momentum with sin(theta) == 0.");
        }
        return power2(y[6]) + power2(y[7] / tan(y[2]));
    }
    // [ORB-07] formulas/orb/orbit.py
    int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::isfinite, std::sqrt;
        const T g11_1 = 1. - 2. / y[1];
        if (g11_1 <= 0) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = sqrt(g11_1 - (power2(y[5]) / g11_1 + power2(y[1] * y[6]) + power2(y[1] * sinTheta(y[2]) * y[7])));
        return isfinite(y[4]) ? StatusCode::SUCCESS : StatusCode::DOMAIN_ERROR;
    }
    // [MET-07] formulas/met/metric.py; [ORB-07] formulas/orb/orbit.py
    int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const override {
        using std::isfinite, std::sqrt;
        if (frequency <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T g11_1 = 1. - 2. / y[1];
        if (g11_1 <= 0) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T coefficient = g11_1 / sqrt(y[5] * y[5] + g11_1 * (power2(y[1] * y[6]) + power2(y[1] * sinTheta(y[2]) * y[7])));
        if (!isfinite(coefficient)) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = frequency;
        y[5] *= coefficient;
        y[6] *= coefficient;
        y[7] *= coefficient;
        return StatusCode::SUCCESS;
    }
    // [ORB-15] formulas/met/schwarzschild.py
    int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                             TimeSystem time, DynamicalSystem dynamics,
                             MotionMode motion = MotionMode::GEODESIC) const override {
        using std::sin;
        system = nullptr;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (motion == MotionMode::GEODESIC) {
                system = [time](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    T sin_theta = 0., cos_theta = 0., cot_theta = 0.;
                    if (y[7] != 0.) {
                        if (poleSign(y[2]) != 0) {
                            throw std::domain_error("Non-zero angular velocity with sin(theta) == 0.");
                        }
                        sin_theta = sinTheta(y[2]);
                        cos_theta = cosTheta(y[2]);
                        cot_theta = cos_theta / sin_theta;
                    }
                    const T r_g11_1 = y[1] - 2., r_1 = 1. / y[1];
                    const T a = y[5] / (r_g11_1 * y[1]);
                    const T angular_speed2 = power2(y[6]) + power2(sin_theta * y[7]);
                    dydt[0] = y[4];
                    dydt[1] = y[5];
                    dydt[2] = y[6];
                    dydt[3] = y[7];
                    T b;
                    if (time == TimeSystem::T) {
                        b = (y[1] - 3.) * a;
                        dydt[4] = 2. * a * y[4];
                        dydt[5] = r_g11_1 * (angular_speed2 - power3(r_1)) + 3. * a * y[5];
                    } else {
                        b = y[5] * r_1;
                        dydt[5] = r_g11_1 * (angular_speed2 - power3(r_1) * power2(y[4])) + a * y[5];
                        dydt[4] = -2. * a * y[4];
                    }
                    dydt[6] = -2. * b * y[6] + sin_theta * cos_theta * power2(y[7]);
                    dydt[7] = -2. * (b + cot_theta * y[6]) * y[7];
                };
                return StatusCode::SUCCESS;
            }
            if (motion == MotionMode::CIRCULAR) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    dydt[0] = y[4]; // d\tau/dt
                    dydt[1] = 0.;   // dr/dt
                    dydt[2] = 0.;   // d\theta/dt
                    dydt[3] = y[7]; // d\phi/dt
                    dydt[4] = 0.;
                    dydt[5] = 0.;
                    dydt[6] = 0.;
                    dydt[7] = 0.;
                };
                return StatusCode::SUCCESS;
            }
            if (time != TimeSystem::T) {
                return StatusCode::NOT_IMPLEMENTED;
            }
            if (motion == MotionMode::CONICAL) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    const T r = y[1];
                    if (r <= 2.) {
                        throw std::domain_error("Schwarzschild orbital radius r <= 2");
                    }
                    const T sin2_theta = power2(sin(y[2]));
                    const T g00 = -1. + 2. / r, g11 = -1. / g00, g33 = r * r * sin2_theta;
                    dydt[0] = y[4]; // d\tau/dt
                    dydt[1] = y[5]; // dr/dt
                    dydt[2] = 0.;   // d\theta/dt = 0.
                    dydt[3] = y[7]; // d\phi/dt
                    // d^2\tau/dt^2 = d^2\tau/dtdr * dr/dt
                    dydt[4] = sin2_theta * y[5] * (r * (-g00 - g11 * y[5] * y[5] - y[4] * y[4]) + 1. + power2(g11 * y[5])) /
                              (y[4] * (g33 + power2(g33 * y[7] / y[4])));
                    // d^2r/dt^2 = 0.
                    dydt[5] = 0.;
                    // d^2\theta/dt^2 = 0.
                    dydt[6] = 0.;
                    // d^2\phi/dt^2 = d(d\phi/dt)/dr * dr/dt
                    dydt[7] = y[7] * (-2. / r * y[5] + dydt[4] / y[4]);
                };
                return StatusCode::SUCCESS;
            } else if (motion == MotionMode::CYLINDRICAL) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    const T r = y[1];
                    if (r <= 2.) {
                        throw std::domain_error("Schwarzschild orbital radius r <= 2");
                    }
                    const T r_1 = 1. / r;
                    const T g11 = 1. / (1. - 2. * r_1);
                    dydt[0] = y[4]; // d\tau/dt
                    dydt[1] = y[5]; // dr/dt
                    dydt[2] = y[6]; // d\theta/dt.
                    dydt[3] = y[7]; // d\phi/dt
                    // d^2r/dt^2 = r * (d\theta/dt)^2
                    dydt[5] = r * y[6] * y[6];
                    // d^2\theta/dt^2 =
                    dydt[6] = -2. * r_1 * y[5] * y[6];
                    // d^2\phi/dt^2 = 0.
                    dydt[7] = 0.;
                    // d^2\tau/dt^2 = d^2\tau/dtdr * dr/dt
                    dydt[4] = (r_1 * (1. + power2(g11 * y[5])) - 2. * g11 * dydt[5]) * r_1 * y[5] / y[4];
                };
                return StatusCode::SUCCESS;
            } else if (motion == MotionMode::CONICAL_FIXED_ENERGY) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    const T r = y[1];
                    if (r <= 2.) {
                        throw std::domain_error("Schwarzschild orbital radius r <= 2");
                    }
                    const T r_1 = 1. / r, r_2 = power2(r_1);
                    const T g00 = -1. + 2. * r_1, g11 = -1. / g00;
                    dydt[0] = y[4]; // d\tau/dt
                    dydt[1] = y[5]; // dr/dt
                    dydt[2] = 0.;   // d\theta/dt = 0.
                    dydt[3] = y[7]; // d\phi/dt
                    // dE/dt = 0 ==> d^2\tau/dt^2
                    dydt[4] = 2. * y[4] * y[5] * g11 * r_2;
                    // d^2\theta/dt^2 = 0.
                    dydt[6] = 0.;
                    // d^2\phi/dt^2 = d(d\phi/dt)/dr * dr/dt
                    dydt[7] = 2. * y[5] * y[7] * r_1 * (g11 * r_1 - 1.);
                    // Norm = -1 ==> d^2r/dt^2
                    dydt[5] = -g00 * (r_2 * (power2(g11 * y[5]) - 2. * power2(y[4]) * g11 + 1) -
                                      power2(y[7] * sinTheta(y[2])) * (2. * g11 - r));
                };
                return StatusCode::SUCCESS;
            } else if (motion == MotionMode::CYLINDRICAL_FIXED_ENERGY) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    const T r = y[1];
                    if (r <= 2.) {
                        throw std::domain_error("Schwarzschild orbital radius r <= 2");
                    }
                    const T r_1 = 1. / r, r_2 = power2(r_1);
                    const T r2 = power2(r);
                    const T sin_theta = sinTheta(y[2]), cos_theta = cosTheta(y[2]);
                    const T sin2_theta = power2(sin_theta), cos2_theta = power2(cos_theta);
                    const T g00 = -1. + 2. * r_1, g11 = -1. / g00, g33 = r2 * sin2_theta;
                    dydt[0] = y[4]; // d\tau/dt
                    dydt[1] = y[5]; // dr/dt
                    dydt[2] = y[6]; // d\theta/dt.
                    dydt[3] = y[7]; // d\phi/dt
                    // dE/dt = 0 ==> d^2\tau/dt^2
                    dydt[4] = -2. * y[4] * y[5] / (g00 * r2);
                    // dL/dt = 0 ==> d^2\phi/dt^2
                    dydt[7] = dydt[4] * y[7] / y[4];
                    // d^2\theta/dt^2 =
                    dydt[6] = (-y[4] * dydt[4] + y[5] * r_2 * (1. + power2(g11 * y[5])) -
                               r * y[5] * power2(y[6]) * (1. + g11 * (1. + cos2_theta) / sin2_theta) - g33 * y[7] * dydt[7]) /
                              (-r * y[5] * sin_theta / cos_theta - g11 * y[5] * r * cos_theta / sin_theta);
                    // d^2r/dt^2 = r * (d\theta/dt)^2
                    dydt[5] = r * ((1. + cos2_theta) * power2(y[6]) - sin_theta * cos_theta * dydt[6]) / sin2_theta;
                };
                return StatusCode::SUCCESS;
            }
        } else if (motion == MotionMode::GEODESIC) {
            // [ORB-23] formulas/met/schwarzschild.py
            system = [time](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                T J = 0., sin_1_theta = 0., cos_theta = 0.;
                if (y[7] != 0.) {
                    if (poleSign(y[2]) != 0) {
                        throw std::domain_error("Non-zero angular momentum with sin(theta) == 0.");
                    }
                    sin_1_theta = 1. / sinTheta(y[2]);
                    J = y[7] * sin_1_theta;
                    cos_theta = cosTheta(y[2]);
                }
                const T r_1 = 1. / y[1], r_2 = power2(r_1), g11_1 = 1. - 2. * r_1;
                const T E = 1. - y[4], ut = E / g11_1, L_total2 = power2(y[6]) + power2(J);
                T factor;
                if (time == TimeSystem::T) {
                    dydt[0] = g11_1 / E; // dlambda/dt
                    dydt[1] = g11_1 * y[5] * dydt[0];
                    factor = r_2 * dydt[0];
                    dydt[5] = (L_total2 * r_1 - power2(y[5])) * factor - ut * r_2;
                } else {
                    dydt[0] = ut; // dt/dlambda
                    dydt[1] = g11_1 * y[5];
                    factor = r_2;
                    dydt[5] = (L_total2 * r_1 - power2(y[5]) - power2(ut)) * factor;
                }
                dydt[2] = y[6] * factor;
                dydt[3] = J * sin_1_theta * factor;
                dydt[4] = 0.;
                dydt[6] = J * cos_theta * dydt[3];
                dydt[7] = 0.;
            };
            return StatusCode::SUCCESS;
        }
        return StatusCode::NOT_IMPLEMENTED;
    }
};
} // namespace sbody
