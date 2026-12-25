/**
 * @file kerr_eom_test.cpp
 * @author Tai Zhou
 * @brief Structural tests for ORB-16: the Kerr Lagrangian and Hamiltonian equations of motion
 *        preserve their defining invariants under numerical integration
 * @version 0.1
 * @date 2026-10-19
 *
 * @copyright Copyright (c) 2026
 *
 */

#define BOOST_TEST_MODULE kerr_eom_test

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>

#include <boost/numeric/odeint.hpp>
#include <boost/test/included/unit_test.hpp>

#include "metric/kerr.hpp"

using namespace sbody;

namespace {

namespace ublas = boost::numeric::ublas;
namespace odeint = boost::numeric::odeint;

using State = ublas::bounded_vector<double, 8>;
using System = std::function<void(const State &, State &, double)>;

constexpr double SPIN = 0.5;
constexpr double MAX_DRIFT = 1e-9;

struct Invariants {
    double normalization;
    double energy;
    double angular_momentum;
    double carter;
};

Invariants invariants(const Kerr<double> &metric, const State &state) {
    ublas::bounded_matrix<double, 4, 4> tensor;
    if (metric.metricTensor(state, tensor) != StatusCode::SUCCESS) {
        throw std::runtime_error("Kerr::metricTensor failed");
    }
    const double four_velocity[4] = {1. / state[4], state[5] / state[4], state[6] / state[4],
                                     state[7] / state[4]};
    double normalization = 0.;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            normalization += tensor(i, j) * four_velocity[i] * four_velocity[j];
        }
    }
    return {
        normalization,
        metric.energy(state, TimeSystem::T, DynamicalSystem::LAGRANGIAN),
        metric.angularMomentum(state, TimeSystem::T, DynamicalSystem::LAGRANGIAN),
        metric.carterConstant(state, 1., TimeSystem::T, DynamicalSystem::LAGRANGIAN),
    };
}

State makeState(const Kerr<double> &metric, double radius, double angle, double radial_velocity,
                double angular_velocity, double azimuthal_velocity) {
    State state;
    state.clear();
    state[1] = radius;
    state[2] = angle;
    state[5] = radial_velocity;
    state[6] = angular_velocity;
    state[7] = azimuthal_velocity;
    if (metric.normalizeTimelikeGeodesic(state) != StatusCode::SUCCESS) {
        throw std::runtime_error("Kerr::normalizeTimelikeGeodesic failed");
    }
    return state;
}

System makeSystem(const Kerr<double> &metric, TimeSystem time, DynamicalSystem dynamics, MotionMode motion) {
    System system;
    if (metric.getIntegrationSystem(system, time, dynamics, motion) != StatusCode::SUCCESS) {
        throw std::runtime_error("Kerr::getIntegrationSystem failed");
    }
    return system;
}

struct KerrDrift {
    const Kerr<double> &metric;
    Invariants initial;
    bool check_normalization;
    bool check_energy;
    bool check_angular_momentum;
    bool check_carter;
    double normalization = 0.;
    double energy = 0.;
    double angular_momentum = 0.;
    double carter = 0.;

    void operator()(const State &state, double) {
        const Invariants current = invariants(metric, state);
        if (check_normalization) {
            normalization = std::max(normalization, std::abs(current.normalization - initial.normalization));
        }
        if (check_energy) {
            energy = std::max(energy, std::abs(current.energy - initial.energy));
        }
        if (check_angular_momentum) {
            angular_momentum = std::max(angular_momentum, std::abs(current.angular_momentum - initial.angular_momentum));
        }
        if (check_carter) {
            carter = std::max(carter, std::abs(current.carter - initial.carter));
        }
    }
};

void integrateAndCheck(const Kerr<double> &metric, MotionMode motion, const State &initial, bool check_normalization,
                       bool check_energy, bool check_angular_momentum, bool check_carter) {
    State state = initial;
    KerrDrift drift{metric, invariants(metric, initial), check_normalization, check_energy, check_angular_momentum,
                    check_carter};
    if (check_normalization) {
        BOOST_REQUIRE_SMALL(drift.initial.normalization + 1., 1e-12);
    }
    odeint::integrate_const(odeint::runge_kutta4<State>(), makeSystem(metric, TimeSystem::T,
                                                                      DynamicalSystem::LAGRANGIAN, motion),
                            state, 0., 0.2, 1e-3, drift);
    if (check_normalization) {
        BOOST_REQUIRE_LT(drift.normalization, MAX_DRIFT);
    }
    if (check_energy) {
        BOOST_REQUIRE_LT(drift.energy, MAX_DRIFT);
    }
    if (check_angular_momentum) {
        BOOST_REQUIRE_LT(drift.angular_momentum, MAX_DRIFT);
    }
    if (check_carter) {
        BOOST_REQUIRE_LT(drift.carter, MAX_DRIFT);
    }
}

struct HamiltonianDrift {
    const Kerr<double> &metric;
    double initial_pt;
    double initial_pphi;
    double null_condition = 0.;
    double pt = 0.;
    double pphi = 0.;

    void operator()(const State &state, double) {
        State lagrangian = state;
        if (metric.hamiltonianToLagrangian(lagrangian) != StatusCode::SUCCESS) {
            throw std::runtime_error("Kerr::hamiltonianToLagrangian failed");
        }
        ublas::bounded_matrix<double, 4, 4> tensor;
        if (metric.metricTensor(lagrangian, tensor) != StatusCode::SUCCESS) {
            throw std::runtime_error("Kerr::metricTensor failed");
        }
        const double four_velocity[4] = {1. / lagrangian[4], lagrangian[5] / lagrangian[4],
                                         lagrangian[6] / lagrangian[4], lagrangian[7] / lagrangian[4]};
        double value = 0.;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                value += tensor(i, j) * four_velocity[i] * four_velocity[j];
            }
        }
        null_condition = std::max(null_condition, std::abs(value));
        pt = std::max(pt, std::abs(state[4] - 1. - initial_pt));
        pphi = std::max(pphi, std::abs(state[7] - initial_pphi));
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(TestKerrGeodesic) {
    const Kerr<double> metric(SPIN);
    integrateAndCheck(metric, MotionMode::GEODESIC, makeState(metric, 6., 1., 0.01, 0.002, 0.003), true, true,
                      true, true);
}

BOOST_AUTO_TEST_CASE(TestKerrLagrangianTimeSystems) {
    for (double spin : {-0.9, 0., SPIN}) {
        const Kerr<double> metric(spin);
        const auto t_system = makeSystem(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, MotionMode::GEODESIC);
        const auto tau_system = makeSystem(metric, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, MotionMode::GEODESIC);
        for (double theta : {0., -0., std::numbers::pi, 1.e-8, -1.e-8, 0.75, -0.75, 2.4}) {
            constexpr double R = 6.;
            const double omega = poleSign(theta) == 0 ? -0.03 : 2. * spin * R / power2(R * R + spin * spin);
            const State y = makeState(metric, R, theta, -0.12, 0.02, omega);
            State u = y, dt, dtau;
            u[4] = 1. / y[4];
            for (int i = 5; i < 8; ++i) {
                u[i] *= u[4];
            }
            t_system(y, dt, 0.);
            tau_system(u, dtau, 0.);
            BOOST_CHECK_SMALL(dt[4] + dtau[4] * power3(y[4]), 1e-13);
            for (int i = 5; i < 8; ++i) {
                const double expected = (dtau[i] - y[i] * dtau[4]) * power2(y[4]);
                BOOST_CHECK_SMALL(dt[i] - expected, 1e-13 * std::max(1., std::abs(expected)));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrCircular) {
    const Kerr<double> metric(SPIN);
    integrateAndCheck(metric, MotionMode::CIRCULAR,
                      makeState(metric, 6., std::acos(-1.) / 2., 0., 0., std::pow(6., -1.5)), true, true, true,
                      false);
}

BOOST_AUTO_TEST_CASE(TestKerrConicalNormalizationAndAngularMomentum) {
    const Kerr<double> metric(SPIN);
    integrateAndCheck(metric, MotionMode::CONICAL, makeState(metric, 6., 1., 0.01, 0., 0.003), true, false, true,
                      false);
}

BOOST_AUTO_TEST_CASE(TestKerrHamiltonianNullGeodesic) {
    const Kerr<double> metric(SPIN);
    State photon;
    double photon_time;
    BOOST_REQUIRE_EQUAL(metric.initializePhoton(photon, photon_time, 0.1, 0.2, 6., 36., 1., std::sin(1.)), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(photon), StatusCode::SUCCESS);
    for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
        State state = photon;
        HamiltonianDrift drift{metric, photon[4] - 1., photon[7]};
        odeint::integrate_const(odeint::runge_kutta4<State>(),
                                makeSystem(metric, time, DynamicalSystem::HAMILTONIAN, MotionMode::GEODESIC), state, 0., 0.01,
                                1e-4, drift);
        BOOST_REQUIRE_LT(drift.null_condition, MAX_DRIFT);
        BOOST_REQUIRE_LT(drift.pt, MAX_DRIFT);
        BOOST_REQUIRE_LT(drift.pphi, MAX_DRIFT);
    }
}

// [ORB-16] Compare both parametrizations with the separated Kerr equations on each mass shell.
BOOST_AUTO_TEST_CASE(TestKerrHamiltonianTimeSystems) {
    constexpr double a = 0.8, r = 6., E = 1.125, ptheta = 0.4;
    constexpr double B = r * r + a * a, Delta = B - 2. * r;
    const Kerr<double> metric(a);
    const auto t_system = makeSystem(metric, TimeSystem::T, DynamicalSystem::HAMILTONIAN, MotionMode::GEODESIC);
    const auto tau_system = makeSystem(metric, TimeSystem::TAU, DynamicalSystem::HAMILTONIAN, MotionMode::GEODESIC);
    for (double theta : {0., -0., std::numbers::pi, 1e-10, -1e-10, 0.75, -0.75, 2.4}) {
        const double s = sinTheta(theta), c = cosTheta(theta), rho2 = r * r + a * a * c * c;
        for (double mu2 : {0., 1.}) {
            for (double J : {0., 0.5}) {
                if (poleSign(theta) != 0 && J != 0.) {
                    continue;
                }
                const double L = J * s;
                BOOST_TEST_CONTEXT("theta=" << theta << " mu2=" << mu2 << " L=" << L) {
                    State y, dt, dtau;
                    y.clear();
                    y[1] = r;
                    y[2] = theta;
                    y[4] = 1. - E;
                    y[6] = ptheta;
                    y[7] = L;
                    const double P = B * E - a * L;
                    const double K = ptheta * ptheta + mu2 * a * a * c * c + power2(J - a * E * s);
                    const double pr = -std::sqrt(P * P - Delta * (mu2 * r * r + K)) / Delta;
                    y[5] = pr;
                    t_system(y, dt, 0.);
                    tau_system(y, dtau, 0.);
                    const double angular = L == 0. ? 0. : J / s;
                    const double reference[] = {(B * P / Delta + a * (L - a * E * s * s)) / rho2,
                                                Delta * pr / rho2,
                                                ptheta / rho2,
                                                (a * P / Delta + angular - a * E) / rho2,
                                                0.,
                                                (2. * r * E * P / Delta - (r - 1.) * (pr * pr + power2(P / Delta)) - r * mu2) /
                                                    rho2,
                                                (a * a * (mu2 - E * E) + angular * angular) * s * c / rho2,
                                                0.};
                    for (int i = 0; i < 8; ++i) {
                        const double expected = (i == 0 ? 1. : reference[i]) / reference[0];
                        BOOST_CHECK_SMALL(dtau[i] - reference[i], 1e-13 * std::max(1., std::abs(reference[i])));
                        BOOST_CHECK_SMALL(dt[i] - expected, 1e-13 * std::max(1., std::abs(expected)));
                    }
                }
            }
        }
        if (poleSign(theta) != 0) {
            State y, derivative;
            y.clear();
            y[1] = r;
            y[2] = theta;
            y[7] = 0.5;
            BOOST_CHECK_THROW(t_system(y, derivative, 0.), std::domain_error);
            BOOST_CHECK_THROW(tau_system(y, derivative, 0.), std::domain_error);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrUnsupportedModes) {
    const Kerr<double> metric(SPIN);
    System system;
    for (auto dynamics : {DynamicalSystem::LAGRANGIAN, DynamicalSystem::HAMILTONIAN}) {
        for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
            BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, time, dynamics, MotionMode::GEODESIC), StatusCode::SUCCESS);
            BOOST_REQUIRE(system);
            for (auto motion : {MotionMode::CIRCULAR, MotionMode::CONICAL, MotionMode::CYLINDRICAL,
                                MotionMode::CONICAL_FIXED_ENERGY, MotionMode::CYLINDRICAL_FIXED_ENERGY}) {
                BOOST_TEST_INFO("time=" << static_cast<int>(time) << " dynamics=" << static_cast<int>(dynamics)
                                        << " motion=" << static_cast<int>(motion));
                if (dynamics == DynamicalSystem::LAGRANGIAN &&
                    (motion == MotionMode::CIRCULAR || (time == TimeSystem::T && motion == MotionMode::CONICAL))) {
                    BOOST_CHECK_EQUAL(metric.getIntegrationSystem(system, time, dynamics, motion), StatusCode::SUCCESS);
                    BOOST_CHECK(system);
                } else {
                    BOOST_CHECK_EQUAL(metric.getIntegrationSystem(system, time, dynamics, motion), StatusCode::NOT_IMPLEMENTED);
                    BOOST_CHECK(!system);
                }
            }
        }
    }
}
