/**
 * @file post_newtonian.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-06
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <cmath>
#include <format>
#include <limits>

#include <boost/math/special_functions/hypot.hpp>

#include "infra/infra_context.hpp"
#include "math/geometry.hpp"
#include "metric/metric.hpp"

namespace sbody {
/// Post-Newtonian
template <typename T>
class PostNewtonian : public Metric<T> {
  protected:
    const int PN_; // NOLINT

  public:
    PostNewtonian(int PN) : PN_(PN) {};
    std::string name() const override { return "Post-Newtonian"; }
    int angularMomentumCarterConstantToAlphaBeta([[maybe_unused]] T l, [[maybe_unused]] T q2, [[maybe_unused]] T cos_theta,
                                                 [[maybe_unused]] T sin_theta, [[maybe_unused]] T &alpha,
                                                 [[maybe_unused]] T &abs_beta) const override {
        return StatusCode::NOT_IMPLEMENTED;
    }
    // harmonic radius r, u = 1/r. At nPN keep g_tt through u^(n+1) and the spatial factors through u^n.
    // fSP scales the orbital corrections only.
    int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                     boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const override {
        using std::isfinite;
        if (!(position[1] > 0.) || !isfinite(position[1])) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T u = 1. / position[1], u2 = power2(u);
        metric.clear();
        metric(0, 0) = -1. + 2. * u;
        metric(1, 1) = 1.;
        T angular = 1.;
        if (PN_ & 1) {
            metric(0, 0) -= 2. * u2;
            metric(1, 1) += 2. * u;
            angular += 2. * u;
        }
        if (PN_ & 2) {
            metric(0, 0) += 2. * u2 * u;
            metric(1, 1) += 2. * u2;
            angular += u2;
        }
        if (PN_ & 8) {
            metric(0, 0) -= 2. * power2(u2);
            metric(1, 1) += 2. * u2 * u;
        }
        metric(2, 2) = power2(position[1]) * angular;
        metric(3, 3) = metric(2, 2) * power2(sinTheta(position[2]));
        return StatusCode::SUCCESS;
    }
    T dotProduct3D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x1, T x2, T x3, T y1, T y2,
                   T y3) const override {
        return dotProduct4D(position, 0., x1, x2, x3, 0., y1, y2, y3);
    }
    T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1, T y2,
                   T y3) const override {
        boost::numeric::ublas::bounded_matrix<T, 4, 4> metric;
        if (metricTensor(position, metric) != StatusCode::SUCCESS) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        return metric(0, 0) * x0 * y0 + metric(1, 1) * x1 * y1 + metric(2, 2) * x2 * y2 + metric(3, 3) * x3 * y3;
    }
    T distanceSquare(const boost::numeric::ublas::bounded_vector<T, 8> &x, const boost::numeric::ublas::bounded_vector<T, 8> &y,
                     bool include_time) const override {
        const T dt = include_time ? x[0] - y[0] : T{0.}, dr = x[1] - y[1], dtheta = x[2] - y[2], dphi = x[3] - y[3];
        return dotProduct4D(x, dt, dr, dtheta, dphi, dt, dr, dtheta, dphi);
    }
    int lagrangianToHamiltonian([[maybe_unused]] boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        return StatusCode::NOT_IMPLEMENTED;
    }
    int hamiltonianToLagrangian([[maybe_unused]] boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        return StatusCode::NOT_IMPLEMENTED;
    }
    // use 0PM geometry and travel time, with PN null tangents at both endpoints.
    int fastTrace(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                  const T r_object, const T theta_object, const T phi_object,
                  [[maybe_unused]] const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T absolute_accuracy, T relative_accuracy,
                  const InfraContext &infra_context) const override {
        using std::cos, std::isfinite, std::sin;
        if (r_observer <= 0. || r_object <= 0. || !isfinite(r_observer) || !isfinite(r_object)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T sin_theta_object = sinTheta(theta_object);
        photon[1] = r_object * sin_theta_object * cos(phi_object);
        photon[2] = r_object * sin_theta_object * sin(phi_object);
        photon[3] = r_object * cosTheta(theta_object);
        const T dx = r_observer * sin_theta_observer - photon[1], dz = r_observer * cos_theta_observer - photon[3];
        const T distance = boost::math::hypot(dx, photon[2], dz);
        if (distance == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        // invert Metric::initializePhoton on the observer's forward screen.
        const T depth = dx * sin_theta_observer + dz * cos_theta_observer;
        if (depth <= 0. || !isfinite(depth)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T scale = r_observer / depth;
        alpha = scale * photon[2];
        beta = scale * (photon[3] * sin_theta_observer - photon[1] * cos_theta_observer);
        const T distance_1 = 1. / distance;
        photon_time = r_observer - distance;
        photon[0] = -distance; // 0PM estimate of the affine interval
        photon[4] = 1.;
        photon[5] = dx * distance_1;
        photon[6] = -photon[2] * distance_1;
        photon[7] = dz * distance_1;
        cartesianToSpherical(photon);

        // conserve -k_t = -g_tt / (dlambda/dt), with dlambda/dt = 1 at the observer.
        boost::numeric::ublas::bounded_vector<T, 8> observer;
        observer.clear();
        observer[1] = r_observer;
        observer[2] = theta_observer;
        boost::numeric::ublas::bounded_matrix<T, 4, 4> metric;
        if (int status = metricTensor(observer, metric); status != StatusCode::SUCCESS) {
            return status;
        }
        const T observer_lapse_squared = -metric(0, 0);
        if (observer_lapse_squared <= 0. || !isfinite(observer_lapse_squared)) {
            return StatusCode::DOMAIN_ERROR;
        }
        if (int status = metricTensor(photon, metric); status != StatusCode::SUCCESS) {
            return status;
        }
        return normalizeNullGeodesic(photon, -metric(0, 0) / observer_lapse_squared);
    }
    T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const override {
        using std::sin;
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1], r_2 = power2(r_1), r_3 = r_1 * r_2, r_4 = power2(r_2);
            const T v2 = power2(y[5]) + power2(y[1]) * (power2(y[6]) + power2(sin(y[2]) * y[7])), v4 = power2(v2), v6 = v2 * v4,
                    v8 = power2(v4);
            const T rdot = y[5], rdot2 = power2(rdot);
            T E = 0.5 * v2 - r_1;
            if (PN_ & 1) {
                E += 0.5 * r_2 + 0.375 * v4 + 1.5 * r_1 * v2;
            }
            if (PN_ & 2) {
                E += -0.5 * r_3 + 0.3125 * v6 + 1.75 * r_2 * v2 + 0.5 * r_2 * rdot2 + 2.625 * r_1 * v4;
            }
            if (PN_ & 8) {
                E += 0.375 * r_4 + 1.25 * r_3 * v2 + 1.5 * r_3 * rdot2 + 0.2734375 * v8 + 8.4375 * r_2 * v4 +
                     0.75 * r_2 * v2 * rdot2 + 3.4375 * r_1 * v6;
            }
            return E;
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                      DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1], r_2 = power2(r_1), r_3 = power3(r_1);
            const T sin_theta = sinTheta(y[2]), rdot2 = power2(y[5]);
            const T v2 = rdot2 + power2(y[1]) * (power2(y[6]) + power2(sin_theta * y[7])), v4 = power2(v2), v6 = v2 * v4;
            T eff = 1.;
            if (PN_ & 1) {
                eff += 3. * r_1 + 0.5 * v2;
            }
            if (PN_ & 2) {
                eff += 3.5 * r_2 + 0.375 * v4 + 3.5 * r_1 * v2;
            }
            if (PN_ & 8) {
                eff += 2.5 * r_3 + 0.3125 * v6 + 11.25 * r_2 * v2 + 0.5 * r_2 * rdot2 + 4.125 * r_1 * v4;
            }
            return power2(y[1] * sin_theta) * y[7] * eff;
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, [[maybe_unused]] const T mu2, TimeSystem time,
                     DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1], r_2 = power2(r_1), r_3 = power3(r_1);
            const T sin_theta = sinTheta(y[2]), rdot2 = power2(y[5]);
            const T v2 = rdot2 + power2(y[1]) * (power2(y[6]) + power2(sin_theta * y[7])), v4 = power2(v2), v6 = v2 * v4;
            T eff = 1.;
            if (PN_ & 1) {
                eff += 3. * r_1 + 0.5 * v2;
            }
            if (PN_ & 2) {
                eff += 3.5 * r_2 + 0.375 * v4 + 3.5 * r_1 * v2;
            }
            if (PN_ & 8) {
                eff += 2.5 * r_3 + 0.3125 * v6 + 11.25 * r_2 * v2 + 0.5 * r_2 * rdot2 + 4.125 * r_1 * v4;
            }
            return power2(power2(y[1]) * eff) * (power2(y[6]) + power2(y[7] * cosTheta(y[2]) * sin_theta));
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::isfinite, std::sqrt;
        if (!(y[1] > 0.) || !isfinite(y[1])) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T rate_squared = -dotProduct4D(y, 1., y[5], y[6], y[7], 1., y[5], y[6], y[7]);
        if (!(rate_squared > 0.) || !isfinite(rate_squared)) {
            return StatusCode::FAILURE;
        }
        y[4] = sqrt(rate_squared);
        return StatusCode::SUCCESS;
    }
    int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const override {
        using std::isfinite, std::sqrt;
        if (frequency <= 0. || !isfinite(frequency)) {
            return StatusCode::DOMAIN_ERROR;
        }
        boost::numeric::ublas::bounded_matrix<T, 4, 4> metric;
        if (int status = metricTensor(y, metric); status != StatusCode::SUCCESS) {
            return status;
        }
        const T v2 = metric(1, 1) * power2(y[5]) + metric(2, 2) * power2(y[6]) + metric(3, 3) * power2(y[7]);
        if (metric(0, 0) >= 0. || v2 <= 0. || !isfinite(v2)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T coefficient = sqrt(-metric(0, 0) / v2);
        if (coefficient <= 0. || !isfinite(coefficient)) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = frequency;
        y[5] *= coefficient;
        y[6] *= coefficient;
        y[7] *= coefficient;
        return StatusCode::SUCCESS;
    }
    int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                             TimeSystem time, DynamicalSystem dynamics,
                             MotionMode motion = MotionMode::GEODESIC) const override {
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        if (time != TimeSystem::T || dynamics != DynamicalSystem::LAGRANGIAN || motion != MotionMode::GEODESIC) {
            throw std::logic_error("PostNewtonian::getIntegrationSystem() invaild");
        }
        system = [PN = this->PN_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                  boost::numeric::ublas::bounded_vector<T, 8> &dydt, [[maybe_unused]] T t) {
            const T r_1 = 1. / y[1], r_2 = power2(r_1), sin_theta = sinTheta(y[2]), cos_theta = cosTheta(y[2]);
            const T v_tan2 = power2(y[1]) * (power2(y[6]) + power2(sin_theta * y[7]));
            const T rdot = y[5], rdot2 = power2(y[5]);
            const T v2 = rdot2 + v_tan2;
            dydt[0] = y[4];
            dydt[1] = y[5];
            dydt[2] = y[6];
            dydt[3] = y[7];
            // the harmonic time equation has C = 1/(1 - 1/r^2), with no odd powers of 1/r.
            T A = 1., B = 0., C = 1.;
            if (PN & 1) {
                A += v2 - 4. * r_1;
                B += -4. * rdot;
            }
            if (PN & 2) {
                A += r_1 * (-2. * rdot2 + 9. * r_1);
                B += 2. * r_1 * rdot;
                C += r_2;
            }
            if (PN & 8) {
                A += -16. * power3(r_1) + rdot2 * r_2;
                B += -4. * rdot * r_2;
            }
            const T B_r2 = B * r_2;
            dydt[4] = 2. * r_2 * C * rdot * y[4];
            dydt[5] = r_1 * v_tan2 - r_2 * A - B_r2 * y[5];
            if (isPole(y[2])) {
                dydt[6] = -(2. * y[5] * r_1 + B_r2) * y[6];
                dydt[7] = 0.;
            } else {
                dydt[6] = sin_theta * cos_theta * power2(y[7]) - (2. * y[5] * r_1 + B_r2) * y[6];
                dydt[7] = -(2. * cos_theta / sin_theta * y[6] + 2. * y[5] * r_1 + B_r2) * y[7];
            }
        };
        return StatusCode::SUCCESS;
    }
};
template <typename T>
class PN1 : public PostNewtonian<T> {
  protected:
    const T PN1_; // NOLINT

  public:
    PN1(T fSP) : PostNewtonian<T>(1), PN1_(fSP) {};
    std::string name() const override { return "PostNewtonian-PN1"; }
    T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const override {
        using std::sin;
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1];
            const T v2 = power2(y[5]) + power2(y[1]) * (power2(y[6]) + power2(sin(y[2]) * y[7]));
            return 0.5 * v2 - r_1 + PN1_ * (0.5 * power2(r_1) + 0.375 * power2(v2) + 1.5 * r_1 * v2);
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                      DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1], sin_theta = sinTheta(y[2]);
            const T v2 = power2(y[5]) + power2(y[1]) * (power2(y[6]) + power2(sin_theta * y[7]));
            const T eff = 1. + PN1_ * (3. * r_1 + 0.5 * v2);
            return power2(y[1] * sin_theta) * y[7] * eff;
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, [[maybe_unused]] const T mu2, TimeSystem time,
                     DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::LAGRANGIAN && time == TimeSystem::T) {
            const T r_1 = 1. / y[1], sin_theta = sinTheta(y[2]);
            const T v2 = power2(y[5]) + power2(y[1]) * (power2(y[6]) + power2(sin_theta * y[7]));
            const T eff = 1. + PN1_ * (3. * r_1 + 0.5 * v2);
            return power2(power2(y[1]) * eff) * (power2(y[6]) + power2(y[7] * cosTheta(y[2]) * sin_theta));
        }
        throw std::invalid_argument(
            std::format("{}#{} {}: only LAGRANGIAN with TimeSystem::T is supported", __FILE__, __LINE__, __func__));
    }
    int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                             TimeSystem time, DynamicalSystem dynamics,
                             MotionMode motion = MotionMode::GEODESIC) const override {
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        if (time != TimeSystem::T || dynamics != DynamicalSystem::LAGRANGIAN || motion != MotionMode::GEODESIC) {
            throw std::logic_error("PN1::getIntegrationSystem() invaild");
        }
        system = [PN1 = this->PN1_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                    boost::numeric::ublas::bounded_vector<T, 8> &dydt, [[maybe_unused]] T t) {
            const T r_1 = 1. / y[1], r_2 = r_1 * r_1, sin_theta = sinTheta(y[2]), cos_theta = cosTheta(y[2]);
            const T v_tan2 = y[1] * y[1] * (y[6] * y[6] + power2(sin_theta * y[7]));
            const T v2 = y[5] * y[5] + v_tan2;
            dydt[0] = y[4];
            dydt[1] = y[5];
            dydt[2] = y[6];
            dydt[3] = y[7];
            const T A = 1. + (v2 - 4. * r_1) * PN1, B_r2 = -4. * y[5] * PN1 * r_2;
            dydt[4] = 2. * r_2 * y[5] * y[4];
            dydt[5] = r_1 * v_tan2 - r_2 * A - B_r2 * y[5];
            if (isPole(y[2])) {
                dydt[6] = -(2. * y[5] * r_1 + B_r2) * y[6];
                dydt[7] = 0.;
            } else {
                dydt[6] = sin_theta * cos_theta * y[7] * y[7] - (2. * y[5] * r_1 + B_r2) * y[6];
                dydt[7] = -(2. * cos_theta / sin_theta * y[6] + 2. * y[5] * r_1 + B_r2) * y[7];
            }
        };
        return StatusCode::SUCCESS;
    }
};
} // namespace sbody
