/**
 * @file
 * @brief Orbit initialization and evolution for particles, stars and emitting hotspots.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>

#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/numeric/odeint/stepper/controlled_step_result.hpp>

#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "metric/kerr.hpp"
#include "object/object.hpp"

namespace sbody {
/// Evolve a particle in a prescribed spacetime.
template <typename T>
class Particle : public Object<T> {
  protected:
    TimeSystem time_;
    DynamicalSystem coordinate_;
    /// 8 dimensional information
    boost::numeric::ublas::bounded_vector<T, 8> position_;
    /// if the position fixed
    const bool fixed_;
    /// integration
    std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &, boost::numeric::ublas::bounded_vector<T, 8> &, T)>
        integration_system_;
    boost::numeric::odeint::controlled_runge_kutta<boost::numeric::odeint::runge_kutta_fehlberg78<
        boost::numeric::ublas::bounded_vector<T, 8>, T, boost::numeric::ublas::bounded_vector<T, 8>, T>>
        integration_stepper_;

  public:
    /**
     * @brief Construct a particle and configure its orbit integrator.
     *
     * @param metric Spacetime metric governing the motion.
     * @param time Time variable used for integration.
     * @param coordinate Lagrangian or Hamiltonian representation of the state.
     * @param absolute_accuracy Absolute error tolerance for each integration step.
     * @param relative_accuracy Relative error tolerance for each integration step.
     * @param fixed Whether to hold the particle at a fixed position.
     */
    Particle(const Metric<T> &metric, TimeSystem time, DynamicalSystem coordinate, T absolute_accuracy, T relative_accuracy,
             bool fixed = false)
        : Object<T>(metric), time_(time), coordinate_(coordinate), fixed_(fixed),
          integration_stepper_(
              boost::numeric::odeint::make_controlled<boost::numeric::odeint::runge_kutta_fehlberg78<
                  boost::numeric::ublas::bounded_vector<T, 8>, T, boost::numeric::ublas::bounded_vector<T, 8>, T>>(
                  absolute_accuracy, relative_accuracy)) {}
    T position(std::size_t idx) { return position_[idx]; }
    void position(T *position) { std::copy(position_.begin(), position_.end(), position); }
    void position(boost::numeric::ublas::bounded_vector<T, 8> &position) { position = position_; }
    void setPosition(const boost::numeric::ublas::bounded_vector<T, 8> &position) { position_ = position; }
    // [ORB-13] formulas/orb/orbit.py
    int initializeKeplerian(T a, T e, T inclination, T periapsis, T ascending_node, T true_anomaly, T observer_inclination = 0.,
                            T observer_rotation = 0.) {
        using std::abs, std::copysign, std::cos, std::sin, std::sqrt;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::GEODESIC);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        periapsis += true_anomaly;
        T r = a * (1. - e * e) / (1. + e * cos(true_anomaly));
        const T tp1 = -r * cos(periapsis), tp2 = -r * sin(periapsis) * cos(inclination);
        const T xp1 = tp1 * cos(ascending_node) - tp2 * sin(ascending_node),
                xp2 = tp2 * cos(ascending_node) + tp1 * sin(ascending_node), xp3 = -r * sin(periapsis) * sin(inclination);
        position_[1] = (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * cos(observer_inclination) +
                       xp3 * sin(observer_inclination);
        position_[2] = xp2 * cos(observer_rotation) - xp1 * sin(observer_rotation);
        position_[3] = xp3 * cos(observer_inclination) -
                       (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * sin(observer_inclination);
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            const T vphi = sqrt((1 - e * e) * a) / r,
                    vr = copysign(squareRoot(2. / r - 1. / a - vphi * vphi), wrapToPi(true_anomaly));
            const T tp5 = vphi * sin(periapsis) - vr * cos(periapsis),
                    tp6 = -(vphi * cos(periapsis) + vr * sin(periapsis)) * cos(inclination);
            const T xp5 = tp5 * cos(ascending_node) - tp6 * sin(ascending_node),
                    xp6 = tp5 * sin(ascending_node) + tp6 * cos(ascending_node),
                    xp7 = -(vphi * cos(periapsis) + vr * sin(periapsis)) * sin(inclination);
            position_[5] = (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * cos(observer_inclination) +
                           xp7 * sin(observer_inclination);
            position_[6] = xp6 * cos(observer_rotation) - xp5 * sin(observer_rotation);
            position_[7] = xp7 * cos(observer_inclination) -
                           (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * sin(observer_inclination);
        }
        cartesianToSpherical(position_);
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-11] formulas/orb/orbit.py
    int initializeGeodesic(T orbital_radius, T inclination, T periapsis, T ascending_node, T v_r, T v_phi,
                           T observer_inclination, T observer_rotation) {
        using std::cos, std::sin;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::GEODESIC);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T sin_inclination = sin(inclination), cos_inclination = cos(inclination);
        const T sin_periapsis = sin(periapsis), cos_periapsis = cos(periapsis);
        const T sin_ascending_node = sin(ascending_node), cos_ascending_node = cos(ascending_node);
        const T sin_observer_inclination = sin(observer_inclination), cos_observer_inclination = cos(observer_inclination);
        const T sin_observer_rotation = sin(observer_rotation), cos_observer_rotation = cos(observer_rotation);
        position_[0] = 0.;
        const T tp1 = -orbital_radius * cos(periapsis), tp2 = -orbital_radius * sin_periapsis * cos_inclination;
        const T xp1 = tp1 * cos_ascending_node - tp2 * sin_ascending_node,
                xp2 = tp2 * cos_ascending_node + tp1 * sin_ascending_node,
                xp3 = -orbital_radius * sin_periapsis * sin_inclination;
        position_[1] = (xp1 * cos_observer_rotation + xp2 * sin_observer_rotation) * cos_observer_inclination +
                       xp3 * sin_observer_inclination;
        position_[2] = xp2 * cos_observer_rotation - xp1 * sin_observer_rotation;
        position_[3] = xp3 * cos_observer_inclination -
                       (xp1 * cos_observer_rotation + xp2 * sin_observer_rotation) * sin_observer_inclination;
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            const T tp5 = v_phi * sin_periapsis - v_r * cos_periapsis,
                    tp6 = -(v_phi * cos_periapsis + v_r * sin_periapsis) * cos_inclination;
            const T xp5 = tp5 * cos_ascending_node - tp6 * sin_ascending_node,
                    xp6 = tp5 * sin_ascending_node + tp6 * cos_ascending_node,
                    xp7 = -(v_phi * cos_periapsis + v_r * sin_periapsis) * sin_inclination;
            position_[5] = (xp5 * cos_observer_rotation + xp6 * sin_observer_rotation) * cos_observer_inclination +
                           xp7 * sin_observer_inclination;
            position_[6] = xp6 * cos_observer_rotation - xp5 * sin_observer_rotation;
            position_[7] = xp7 * cos_observer_inclination -
                           (xp5 * cos_observer_rotation + xp6 * sin_observer_rotation) * sin_observer_inclination;
        }
        cartesianToSpherical(position_);
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-12] formulas/orb/orbit.py
    int initializeKerrGeodesicWithEnergyAndAxialAngularMomentum(T orbital_radius, T inclination, T periapsis, T ascending_node,
                                                                T E, T L_z, T observer_inclination, T observer_rotation) {
        using std::cos, std::isfinite, std::sin, std::sqrt;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::GEODESIC);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T sin_inclination = sin(inclination), cos_inclination = cos(inclination);
        const T sin_periapsis = sin(periapsis), cos_periapsis = cos(periapsis);
        const T sin_ascending_node = sin(ascending_node), cos_ascending_node = cos(ascending_node);
        const T sin_observer_inclination = sin(observer_inclination), cos_observer_inclination = cos(observer_inclination);
        const T sin_observer_rotation = sin(observer_rotation), cos_observer_rotation = cos(observer_rotation);
        position_[0] = 0.;
        const T tp1 = -orbital_radius * cos(periapsis), tp2 = -orbital_radius * sin_periapsis * cos_inclination;
        const T xp1 = tp1 * cos_ascending_node - tp2 * sin_ascending_node,
                xp2 = tp2 * cos_ascending_node + tp1 * sin_ascending_node,
                xp3 = -orbital_radius * sin_periapsis * sin_inclination;
        position_[1] = (xp1 * cos_observer_rotation + xp2 * sin_observer_rotation) * cos_observer_inclination +
                       xp3 * sin_observer_inclination;
        position_[2] = xp2 * cos_observer_rotation - xp1 * sin_observer_rotation;
        position_[3] = xp3 * cos_observer_inclination -
                       (xp1 * cos_observer_rotation + xp2 * sin_observer_rotation) * sin_observer_inclination;
        // v_r = 0, v_phi = 1
        const T tp5 = sin_periapsis, tp6 = -cos_periapsis * cos_inclination;
        const T xp5 = tp5 * cos_ascending_node - tp6 * sin_ascending_node,
                xp6 = tp5 * sin_ascending_node + tp6 * cos_ascending_node, xp7 = -cos_periapsis * sin_inclination;
        position_[5] = (xp5 * cos_observer_rotation + xp6 * sin_observer_rotation) * cos_observer_inclination +
                       xp7 * sin_observer_inclination;
        position_[6] = xp6 * cos_observer_rotation - xp5 * sin_observer_rotation;
        position_[7] = xp7 * cos_observer_inclination -
                       (xp5 * cos_observer_rotation + xp6 * sin_observer_rotation) * sin_observer_inclination;
        cartesianToSpherical(position_);
        boost::numeric::ublas::bounded_matrix<T, 4, 4> metric;
        if (int status = this->metric_.metricTensor(position_, metric); status != StatusCode::SUCCESS) {
            return status;
        }
        // then we derive the ratio between dtheta/dt and dphi/dt
        position_[6] /= position_[7];
        // the desired dtau/dt and dphi/dt can be derived from the energy and angular momentum
        dynamic_cast<const Kerr<T> &>(this->metric_).energyAxialAngularMomentumToVelocity(position_, time_, E, L_z);
        // the desired dtheta/dt can be derived from the ratio and dphi/dt
        position_[6] *= position_[7];
        position_[5] = sqrt((-power2(position_[4]) - metric(0, 0) - metric(2, 2) * power2(position_[6]) -
                             metric(3, 3) * power2(position_[7]) - 2. * metric(0, 3) * position_[7]) /
                            metric(1, 1));
        return isfinite(position_[5]) ? StatusCode::SUCCESS : StatusCode::DOMAIN_ERROR;
    }
    // [ORB-14] formulas/orb/orbit.py
    int initializeSchwarzschildKeplerianPericenter(T a, T e, T inclination, T periapsis, T ascending_node,
                                                   T observer_inclination, T observer_rotation) {
        using std::cos, std::sin, std::sqrt;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::GEODESIC);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        T r = a * (1. - e); // pericenter
        const T tp1 = -r * cos(periapsis), tp2 = -r * sin(periapsis) * cos(inclination);
        const T xp1 = tp1 * cos(ascending_node) - tp2 * sin(ascending_node),
                xp2 = tp2 * cos(ascending_node) + tp1 * sin(ascending_node), xp3 = -r * sin(periapsis) * sin(inclination);
        position_[1] = (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * cos(observer_inclination) +
                       xp3 * sin(observer_inclination);
        position_[2] = xp2 * cos(observer_rotation) - xp1 * sin(observer_rotation);
        position_[3] = xp3 * cos(observer_inclination) -
                       (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * sin(observer_inclination);
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            const T E = (a - 2.) / sqrt(a * (a - 3.));
            const T vphi = sqrt(E * E * r * (r - 2.) - power2(r - 2.)) / (r * E);
            const T tp5 = vphi * sin(periapsis), tp6 = -vphi * cos(periapsis) * cos(inclination);
            const T xp5 = tp5 * cos(ascending_node) - tp6 * sin(ascending_node),
                    xp6 = tp5 * sin(ascending_node) + tp6 * cos(ascending_node),
                    xp7 = -vphi * cos(periapsis) * sin(inclination);
            position_[5] = (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * cos(observer_inclination) +
                           xp7 * sin(observer_inclination);
            position_[6] = xp6 * cos(observer_rotation) - xp5 * sin(observer_rotation);
            position_[7] = xp7 * cos(observer_inclination) -
                           (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * sin(observer_inclination);
        }
        cartesianToSpherical(position_);
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-14] formulas/orb/orbit.py
    int initializeSchwarzschildKeplerianApocenter(T a, T e, T inclination, T periapsis, T ascending_node,
                                                  T observer_inclination, T observer_rotation) {
        using std::cos, std::sin, std::sqrt;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::GEODESIC);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        T r = a * (1. + e); // apocenter
        const T tp1 = r * cos(periapsis), tp2 = r * sin(periapsis) * cos(inclination);
        const T xp1 = tp1 * cos(ascending_node) - tp2 * sin(ascending_node),
                xp2 = tp2 * cos(ascending_node) + tp1 * sin(ascending_node), xp3 = r * sin(periapsis) * sin(inclination);
        position_[1] = (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * cos(observer_inclination) +
                       xp3 * sin(observer_inclination);
        position_[2] = xp2 * cos(observer_rotation) - xp1 * sin(observer_rotation);
        position_[3] = xp3 * cos(observer_inclination) -
                       (xp1 * cos(observer_rotation) + xp2 * sin(observer_rotation)) * sin(observer_inclination);
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            const T E = (a - 2.) / sqrt(a * (a - 3.));
            const T vphi = sqrt(E * E * r * (r - 2.) - power2(r - 2.)) / (r * E);
            const T tp5 = -vphi * sin(periapsis), tp6 = vphi * cos(periapsis) * cos(inclination);
            const T xp5 = tp5 * cos(ascending_node) - tp6 * sin(ascending_node),
                    xp6 = tp5 * sin(ascending_node) + tp6 * cos(ascending_node), xp7 = vphi * cos(periapsis) * sin(inclination);
            position_[5] = (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * cos(observer_inclination) +
                           xp7 * sin(observer_inclination);
            position_[6] = xp6 * cos(observer_rotation) - xp5 * sin(observer_rotation);
            position_[7] = xp7 * cos(observer_inclination) -
                           (xp5 * cos(observer_rotation) + xp6 * sin(observer_rotation)) * sin(observer_inclination);
        }
        cartesianToSpherical(position_);
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-13] formulas/orb/orbit.py
    int initializeKeplerianHarmonic(T a, T e, T inclination, T periapsis, T ascending_node, T true_anomaly,
                                    T observer_inclination, T observer_rotation) {
        if (int status = initializeKeplerian(a, e, inclination, periapsis, ascending_node, true_anomaly, observer_inclination,
                                             observer_rotation);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[1] += 1.;
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-08] formulas/orb/orbit.py
    int initializeCircular(T r, T phi, T v_phi_ratio) {
        using std::sqrt;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_, MotionMode::CIRCULAR);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        position_[1] = r;
        position_[2] = boost::math::constants::half_pi<T>();
        position_[3] = phi;
        position_[5] = 0.;
        position_[6] = 0.;
        position_[7] = fixed_ ? 0. : v_phi_ratio / (r * sqrt(r));
        if (int status = this->metric_.normalizeTimelikeGeodesic(position_); status != StatusCode::SUCCESS) {
            return status;
        }
        if (time_ == TimeSystem::TAU) {
            if (position_[4] <= 0.) {
                return StatusCode::DOMAIN_ERROR;
            }
            position_[4] = 1. / position_[4];
            position_[7] *= position_[4];
        }
        return StatusCode::SUCCESS;
    }
    // [ORB-09] formulas/orb/orbit.py
    int initializeConical(T r, T theta, T phi, T v_r, T v_phi, bool fixed_energy) {
        if (int status = this->metric_.getIntegrationSystem(
                integration_system_, time_, coordinate_, fixed_energy ? MotionMode::CONICAL_FIXED_ENERGY : MotionMode::CONICAL);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        position_[1] = r;
        position_[2] = theta;
        position_[3] = phi;
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            position_[5] = v_r;
            position_[6] = 0.;
            position_[7] = v_phi;
        }
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    // [ORB-10] formulas/orb/orbit.py
    int initializeCylindrical(T r, T phi, T z, T v_z, T v_phi, bool fixed_energy) {
        using std::atan2, std::cos, std::hypot, std::sin;
        if (int status = this->metric_.getIntegrationSystem(integration_system_, time_, coordinate_,
                                                            fixed_energy ? MotionMode::CYLINDRICAL_FIXED_ENERGY
                                                                         : MotionMode::CYLINDRICAL);
            status != StatusCode::SUCCESS) {
            return status;
        }
        position_[0] = 0.;
        position_[1] = hypot(r, z);
        position_[2] = atan2(r, z);
        position_[3] = phi;
        if (fixed_) {
            position_[5] = 0.;
            position_[6] = 0.;
            position_[7] = 0.;
        } else {
            position_[5] = v_z * cos(position_[2]);
            position_[6] = -v_z * sin(position_[2]) / position_[1];
            position_[7] = v_phi;
        }
        return this->metric_.normalizeTimelikeGeodesic(position_);
    }
    static constexpr std::size_t DEFAULT_MAX_ITERATIONS = 10'000;

    // Stop at the first accepted step below cutoff_radius. Pass zero to disable the cutoff.
    int integratorApply(T &t, T t1, T &h, T cutoff_radius, std::size_t max_iteration = DEFAULT_MAX_ITERATIONS) {
        using boost::math::isfinite;
        using std::abs, std::copysign, std::isfinite, std::nextafter, std::sqrt;
        if (cutoff_radius > 0. && position_[1] < cutoff_radius) {
            return StatusCode::FALL_INTO_BLACK_HOLE;
        }
        if (fixed_) {
            t = t1;
            return StatusCode::SUCCESS;
        }
        if (t == t1) {
            return StatusCode::SUCCESS;
        }
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        if (h == 0.) {
            h = abs(t1 - t);
            if (h > 1.) {
                h = sqrt(h);
            }
        }
        h = copysign(h, t1 - t);
        T last_theta = position_[2];
        if (h > 0) {
            while (t1 - t > 0.) {
                if (max_iteration-- == 0) {
                    return StatusCode::MAX_ITERATIONS_EXCEEDED;
                }
                if (h > t1 - t) {
                    h = t1 - t;
                } else if (t + h == t) {
                    h = nextafter(t, t1) - t;
                }
                try {
                    if (auto status = integration_stepper_.try_step(std::cref(integration_system_), position_, t, h);
                        status == boost::numeric::odeint::success) {
                        if (std::ranges::any_of(position_, [](T value) { return !isfinite(value); })) {
                            return StatusCode::NUMERIC_ERROR;
                        }
                        mapTheta(position_, last_theta);
                        if (cutoff_radius > 0. && position_[1] < cutoff_radius) {
                            return StatusCode::FALL_INTO_BLACK_HOLE;
                        }
                    } else if (t + h == t) {
                        return StatusCode::STEP_SIZE_TOO_SMALL;
                    }
                } catch (const std::exception &e) {
                    return StatusCode::FAILURE;
                }
            }
        } else {
            while (t1 - t < 0.) {
                if (max_iteration-- == 0) {
                    return StatusCode::MAX_ITERATIONS_EXCEEDED;
                }
                if (h < t1 - t) {
                    h = t1 - t;
                } else if (t + h == t) {
                    h = nextafter(t, t1) - t;
                }
                try {
                    if (auto status = integration_stepper_.try_step(std::cref(integration_system_), position_, t, h);
                        status == boost::numeric::odeint::success) {
                        if (std::ranges::any_of(position_, [](T value) { return !isfinite(value); })) {
                            return StatusCode::NUMERIC_ERROR;
                        }
                        mapTheta(position_, last_theta);
                        if (cutoff_radius > 0. && position_[1] < cutoff_radius) {
                            return StatusCode::FALL_INTO_BLACK_HOLE;
                        }
                    } else if (t + h == t) {
                        return StatusCode::STEP_SIZE_TOO_SMALL;
                    }
                } catch (const std::exception &e) {
                    return StatusCode::FAILURE;
                }
            }
        }
        return StatusCode::SUCCESS;
    }
    int integratorApplyStep(T &t, T h) {
        using std::isfinite;
        if (fixed_) {
            t += h;
            return StatusCode::SUCCESS;
        }
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        if (t + h == t) {
            return StatusCode::STEP_SIZE_TOO_SMALL;
        }
        T last_theta = position_[2];
        try {
            if (auto status = integration_stepper_.try_step(std::cref(integration_system_), position_, t, h);
                status != boost::numeric::odeint::success) {
                return StatusCode::FAILURE;
            }
        } catch (const std::exception &e) {
            return StatusCode::FAILURE;
        }
        if (std::ranges::any_of(position_, [](T value) { return !isfinite(value); })) {
            return StatusCode::NUMERIC_ERROR;
        }
        mapTheta(position_, last_theta);
        return StatusCode::SUCCESS;
    }
    int normalize() { return this->metric_.normalizeTimelikeGeodesic(position_); }

    /// Always return false for a point particle.
    bool hit(const boost::numeric::ublas::bounded_vector<T, 8> &current,
             const boost::numeric::ublas::bounded_vector<T, 8> &last) const override {
        return false;
    }

    /// @copydoc Object::photonEnergy
    T photonEnergy(const boost::numeric::ublas::bounded_vector<T, 8> &photon, TimeSystem photon_time) const override {
        return this->metric_.photonEnergy(position_, photon, time_, photon_time);
    }

    int metricTensor(boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const {
        return this->metric_.metricTensor(position_, metric);
    }
    template <typename VecExp1, typename VecExp2>
    T dotProduct(const VecExp1 &x, const VecExp2 &y, bool include_time) const {
        return this->metric_.dotProduct(position_, x, y, include_time);
    }
    int localInertialFrame(boost::numeric::ublas::bounded_matrix<T, 4, 4> &frame,
                           boost::numeric::ublas::bounded_matrix<T, 4, 4> &dual_frame) const {
        return this->metric_.localInertialFrame(position_, time_, frame, dual_frame);
    }
    T energy() const { return this->metric_.energy(position_, time_, coordinate_); }
    T angularMomentum() const { return this->metric_.angularMomentum(position_, time_, coordinate_); }
    T carterConstant() const { return this->metric_.carterConstant(position_, 1., time_, coordinate_); }
};

template <typename T>
class Star : public Particle<T> {
  protected:
    /// radius
    const T radius_;
    /// radius square
    const T radius_square_;

  public:
    Star(const Metric<T> &metric, TimeSystem time, DynamicalSystem coordinate, T absolute_accuracy, T relative_accuracy,
         T radius = 0, bool fixed = false)
        : Particle<T>(metric, time, coordinate, absolute_accuracy, relative_accuracy, fixed), radius_(radius),
          radius_square_(radius * radius) {}
    bool hit(const boost::numeric::ublas::bounded_vector<T, 8> &current,
             const boost::numeric::ublas::bounded_vector<T, 8> &last) const override {
        // Project the center onto the photon segment using the spatial metric at the center throughout.
        const auto &center = this->position_;
        const T dr = last[1] - current[1], dtheta = thetaDifference(last[2], current[2]), dphi = wrapToPi(last[3] - current[3]);
        const T length2 = this->metric_.dotProduct4D(center, 0., dr, dtheta, dphi, 0., dr, dtheta, dphi);
        if (length2 == 0.) {
            return this->metric_.distanceSquare(center, current, false) <= radius_square_;
        }
        if (!(length2 > 0.)) {
            return false;
        }
        T radial = center[1] - current[1], polar = thetaDifference(center[2], current[2]);
        // Unwrap the center relative to the segment midpoint so both endpoints use the same azimuthal branch.
        T azimuthal = wrapToPi(center[3] - current[3] - 0.5 * dphi) + 0.5 * dphi;
        const T projection = this->metric_.dotProduct4D(center, 0., radial, polar, azimuthal, 0., dr, dtheta, dphi);
        const T fraction = std::clamp<T>(projection / length2, 0., 1.);
        // Project the displacement directly so the closest point needs no choice of polar chart.
        radial -= fraction * dr;
        polar -= fraction * dtheta;
        azimuthal = wrapToPi(azimuthal - fraction * dphi);
        return this->metric_.dotProduct4D(center, 0., radial, polar, azimuthal, 0., radial, polar, azimuthal) <= radius_square_;
    }
};

template <typename T>
class Hotspot : public Particle<T> {
  protected:
    const T spectral_index_;
    const T luminosity_;
    const T luminosity_mu_;
    const T luminosity_sigma_;

  public:
    Hotspot(const Metric<T> &metric, TimeSystem time, DynamicalSystem coordinate, T absolute_accuracy, T relative_accuracy,
            T spectral_index, T luminosity, T luminosity_mu, T luminosity_sigma, bool fixed)
        : Particle<T>(metric, time, coordinate, absolute_accuracy, relative_accuracy, fixed), spectral_index_(spectral_index),
          luminosity_(luminosity), luminosity_mu_(luminosity_mu), luminosity_sigma_(luminosity_sigma) {}
    // [OBS-04] formulas/obs/obs.py
    T luminosity(T t) const {
        using std::exp;
        T intrinsic_time = this->time_ == TimeSystem::T ? this->position_[0] : t;
        return luminosity_ * exp(-0.5 * power2((intrinsic_time - luminosity_mu_) / luminosity_sigma_));
    }
    /**
     * @brief Evaluate the source spectrum at the emitted frequency.
     *
     * @param t Proper time when integrating in `TAU` mode. In `T` mode the state supplies proper time.
     * @param doppler_factor Observed frequency divided by emitted frequency.
     * @return Frequency-shifted spectral density before applying magnification.
     */
    // [OBS-04] formulas/obs/obs.py
    T spectralDensity(T t, T doppler_factor) const {
        T intrinsic_time = this->time_ == TimeSystem::T ? this->position_[0] : t;
        return spectralDensityAtProperTime(intrinsic_time, doppler_factor, spectral_index_, luminosity_, luminosity_mu_,
                                           luminosity_sigma_);
    }

    // [OBS-04] formulas/obs/obs.py
    static T spectralDensityAtProperTime(T proper_time, T doppler_factor, T spectral_index, T luminosity, T peak_time,
                                         T width) {
        using std::exp;
        return luminosity * pow(doppler_factor, spectral_index) * exp(-0.5 * power2((proper_time - peak_time) / width));
    }
};
} // namespace sbody
