/**
 * @file
 * @brief Structural tests for ORB-15 and ORB-23: the Schwarzschild Lagrangian and Hamiltonian
 *        equations of motion preserve their defining invariants under numerical integration
 */

#define BOOST_TEST_MODULE schwarzschild_eom_test

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>

#include <boost/numeric/odeint.hpp>
#include <boost/test/included/unit_test.hpp>

#include "metric/schwarzschild.hpp"

using namespace sbody;

namespace {

namespace ublas = boost::numeric::ublas;
namespace odeint = boost::numeric::odeint;

using State = ublas::bounded_vector<double, 8>;

constexpr double MAX_DRIFT = 1e-10;

struct Invariants {
    double normalization;
    double energy;
    double angular_momentum;
    double cylindrical_radius;
};

Invariants invariants(const State &state) {
    const double radius = state[1], angle = state[2], dtau_dt = state[4];
    const double radial_velocity = state[5], angular_velocity = state[6], azimuthal_velocity = state[7];
    const double f = 1. - 2. / radius;
    const double sin_angle = std::sin(angle);
    return {
        (-f + radial_velocity * radial_velocity / f + (radius * angular_velocity) * (radius * angular_velocity) +
         (radius * sin_angle * azimuthal_velocity) * (radius * sin_angle * azimuthal_velocity)) /
            (dtau_dt * dtau_dt),
        f / dtau_dt,
        (radius * sin_angle) * (radius * sin_angle) * azimuthal_velocity / dtau_dt,
        radius * sin_angle,
    };
}

State makeState(double radius, double angle, double radial_velocity, double angular_velocity,
                double azimuthal_velocity) {
    State state;
    state.clear();
    state[1] = radius;
    state[2] = angle;
    state[5] = radial_velocity;
    state[6] = angular_velocity;
    state[7] = azimuthal_velocity;
    const double f = 1. - 2. / radius;
    const double dtau_dt_squared =
        f - radial_velocity * radial_velocity / f - (radius * angular_velocity) * (radius * angular_velocity) -
        (radius * std::sin(angle) * azimuthal_velocity) * (radius * std::sin(angle) * azimuthal_velocity);
    state[4] = std::sqrt(dtau_dt_squared);
    return state;
}

using System = std::function<void(const State &, State &, double)>;

System makeSystem(MotionMode motion, DynamicalSystem dynamics = DynamicalSystem::LAGRANGIAN, TimeSystem time = TimeSystem::T) {
    System system;
    const Schwarzschild<double> metric;
    if (metric.getIntegrationSystem(system, time, dynamics, motion) != StatusCode::SUCCESS) {
        throw std::runtime_error("Schwarzschild::getIntegrationSystem failed");
    }
    return system;
}

State makePhoton() {
    State photon;
    double photon_time;
    const Schwarzschild<double> metric;
    if (metric.initializePhoton(photon, photon_time, 0.1, 0.2, 6., 36., 1., std::sin(1.)) !=
        StatusCode::SUCCESS) {
        throw std::runtime_error("Schwarzschild::initializePhoton failed");
    }
    return photon;
}

struct Drift {
    Invariants initial;
    bool check_normalization;
    bool check_energy;
    bool check_angular_momentum;
    bool check_cylindrical_radius;
    double normalization = 0.;
    double energy = 0.;
    double angular_momentum = 0.;
    double cylindrical_radius = 0.;

    void operator()(const State &state, double) {
        const Invariants current = invariants(state);
        if (check_normalization) {
            normalization = std::max(normalization, std::abs(current.normalization - initial.normalization));
        }
        if (check_energy) {
            energy = std::max(energy, std::abs(current.energy - initial.energy));
        }
        if (check_angular_momentum) {
            angular_momentum = std::max(angular_momentum, std::abs(current.angular_momentum - initial.angular_momentum));
        }
        if (check_cylindrical_radius) {
            cylindrical_radius =
                std::max(cylindrical_radius, std::abs(current.cylindrical_radius - initial.cylindrical_radius));
        }
    }
};

void integrateAndCheck(MotionMode motion, const State &initial, bool check_normalization, bool check_energy,
                       bool check_angular_momentum, bool check_cylindrical_radius) {
    State state = initial;
    Drift drift{invariants(initial), check_normalization, check_energy, check_angular_momentum,
                check_cylindrical_radius};
    if (check_normalization) {
        BOOST_REQUIRE_SMALL(drift.initial.normalization + 1., 1e-12);
    }
    odeint::integrate_const(odeint::runge_kutta4<State>(), makeSystem(motion), state, 0., 0.2, 1e-3, drift);
    if (check_normalization) {
        BOOST_REQUIRE_LT(drift.normalization, MAX_DRIFT);
    }
    if (check_energy) {
        BOOST_REQUIRE_LT(drift.energy, MAX_DRIFT);
    }
    if (check_angular_momentum) {
        BOOST_REQUIRE_LT(drift.angular_momentum, MAX_DRIFT);
    }
    if (check_cylindrical_radius) {
        BOOST_REQUIRE_LT(drift.cylindrical_radius, MAX_DRIFT);
    }
}

struct HamiltonianInvariants {
    double null_condition;
    double pt;
    double pphi;
    double carter;
};

HamiltonianInvariants hamiltonianInvariants(const Schwarzschild<double> &metric, const State &state) {
    State lagrangian = state;
    if (metric.hamiltonianToLagrangian(lagrangian) != StatusCode::SUCCESS) {
        throw std::runtime_error("Schwarzschild::hamiltonianToLagrangian failed");
    }
    const double radius = lagrangian[1], angle = lagrangian[2], dlambda_dt = lagrangian[4];
    const double f = 1. - 2. / radius, sin_angle = std::sin(angle);
    const double null_condition =
        (-f + lagrangian[5] * lagrangian[5] / f +
         (radius * lagrangian[6]) * (radius * lagrangian[6]) +
         (radius * sin_angle * lagrangian[7]) * (radius * sin_angle * lagrangian[7])) /
        (dlambda_dt * dlambda_dt);
    return {
        null_condition,
        state[4] - 1.,
        state[7],
        state[6] * state[6] + std::cos(angle) * std::cos(angle) / (sin_angle * sin_angle) * state[7] * state[7],
    };
}

struct HamiltonianDrift {
    HamiltonianInvariants initial;
    double null_condition = 0.;
    double pt = 0.;
    double pphi = 0.;
    double carter = 0.;

    explicit HamiltonianDrift(const HamiltonianInvariants &initial_invariants) : initial(initial_invariants) {}

    void operator()(const State &state, double) {
        const Schwarzschild<double> metric;
        const HamiltonianInvariants current = hamiltonianInvariants(metric, state);
        null_condition = std::max(null_condition, std::abs(current.null_condition - initial.null_condition));
        pt = std::max(pt, std::abs(current.pt - initial.pt));
        pphi = std::max(pphi, std::abs(current.pphi - initial.pphi));
        carter = std::max(carter, std::abs(current.carter - initial.carter));
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(TestGeodesic) {
    integrateAndCheck(MotionMode::GEODESIC, makeState(6., 1., 0.01, 0.002, 0.003), true, true, true, false);
}

BOOST_AUTO_TEST_CASE(TestCircular) {
    integrateAndCheck(MotionMode::CIRCULAR, makeState(6., std::acos(-1.) / 2., 0., 0., std::pow(6., -1.5)), true, true,
                      true, false);
}

// The original conical and cylindrical modes are judged mainly by preserving g(u, u) = -1; their
// energy/angular-momentum behavior is not part of this structural assertion.
BOOST_AUTO_TEST_CASE(TestConicalNormalization) {
    integrateAndCheck(MotionMode::CONICAL, makeState(6., 1., 0.01, 0., 0.003), true, false, false, false);
}

BOOST_AUTO_TEST_CASE(TestCylindricalNormalization) {
    constexpr double RADIUS = 6., ANGLE = 1., RADIAL_VELOCITY = 0.01, AZIMUTHAL_VELOCITY = 0.003;
    const double angular_velocity = -RADIAL_VELOCITY * std::tan(ANGLE) / RADIUS;
    integrateAndCheck(MotionMode::CYLINDRICAL,
                      makeState(RADIUS, ANGLE, RADIAL_VELOCITY, angular_velocity, AZIMUTHAL_VELOCITY), true, false,
                      false, false);
}

BOOST_AUTO_TEST_CASE(TestConicalFixedEnergy) {
    integrateAndCheck(MotionMode::CONICAL_FIXED_ENERGY, makeState(6., 1., 0.01, 0., 0.003), true, true, true,
                      false);
}

BOOST_AUTO_TEST_CASE(TestCylindricalFixedEnergy) {
    constexpr double RADIUS = 6., ANGLE = 1., RADIAL_VELOCITY = 0.01, AZIMUTHAL_VELOCITY = 0.003;
    const double angular_velocity = -RADIAL_VELOCITY * std::tan(ANGLE) / RADIUS;
    integrateAndCheck(MotionMode::CYLINDRICAL_FIXED_ENERGY,
                      makeState(RADIUS, ANGLE, RADIAL_VELOCITY, angular_velocity, AZIMUTHAL_VELOCITY), true, true,
                      true, true);
}

BOOST_AUTO_TEST_CASE(TestHamiltonianNullGeodesic) {
    const Schwarzschild<double> metric;
    State photon = makePhoton();
    BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(photon), StatusCode::SUCCESS);
    for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
        State state = photon;
        HamiltonianDrift drift(hamiltonianInvariants(metric, state));
        BOOST_REQUIRE_SMALL(drift.initial.null_condition, 1e-12);
        odeint::integrate_const(odeint::runge_kutta4<State>(),
                                makeSystem(MotionMode::GEODESIC, DynamicalSystem::HAMILTONIAN, time), state, 0., 0.2, 1e-3,
                                std::ref(drift));
        BOOST_REQUIRE_LT(drift.null_condition, MAX_DRIFT);
        BOOST_REQUIRE_LT(drift.pt, MAX_DRIFT);
        BOOST_REQUIRE_LT(drift.pphi, MAX_DRIFT);
        BOOST_REQUIRE_LT(drift.carter, MAX_DRIFT);
    }
}

// [ORB-23] Keep L_z / sin(theta) finite even when 1 / sin^2(theta) would overflow.
BOOST_AUTO_TEST_CASE(TestHamiltonianPolarGeodesics) {
    const auto system = makeSystem(MotionMode::GEODESIC, DynamicalSystem::HAMILTONIAN);
    const auto affine = makeSystem(MotionMode::GEODESIC, DynamicalSystem::HAMILTONIAN, TimeSystem::TAU);
    constexpr double r = 8., f = 1. - 2. / r, E = 1.125, ptheta = 0.5;
    for (double theta : {0., -0., std::numbers::pi, 1e-170, -1e-170, 0.8, -0.8}) {
        State y, derivative, affine_derivative;
        y.clear();
        y[1] = r;
        y[2] = theta;
        y[4] = 1. - E;
        y[6] = ptheta;
        const bool on_axis = poleSign(theta) != 0;
        const double s = sinTheta(theta), c = cosTheta(theta);
        for (double J : {0., -0.25}) {
            if (on_axis && J != 0.) {
                y[7] = J;
                BOOST_CHECK_THROW(system(y, derivative, 0.), std::domain_error);
                BOOST_CHECK_THROW(affine(y, affine_derivative, 0.), std::domain_error);
                continue;
            }
            y[7] = J * s;
            const double L2 = ptheta * ptheta + J * J;
            for (double mu2 : {0., 1.}) {
                const double pr = -std::sqrt(E * E - f * (mu2 + L2 / (r * r))) / f;
                y[5] = pr;
                system(y, derivative, 0.);
                affine(y, affine_derivative, 0.);
                const double rate = f / E;
                const double expected[] = {rate,
                                           f * pr * rate,
                                           ptheta * rate / (r * r),
                                           on_axis ? 0. : J * rate / (r * r * s),
                                           0.,
                                           (L2 / r - pr * pr - power2(E / f)) * rate / (r * r),
                                           on_axis ? 0. : J * J * c * rate / (r * r * s),
                                           0.};
                for (int i = 0; i < 8; ++i) {
                    BOOST_CHECK_SMALL(derivative[i] - expected[i], 1e-13 * std::max(1., std::abs(expected[i])));
                    const double expected_affine = (i == 0 ? 1. : expected[i]) / rate;
                    BOOST_CHECK_SMALL(affine_derivative[i] - expected_affine, 1e-13 * std::max(1., std::abs(expected_affine)));
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestHamiltonianMatchesLagrangian) {
    const Schwarzschild<double> metric;
    State lagrangian = makePhoton();
    State hamiltonian = lagrangian;
    BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(hamiltonian), StatusCode::SUCCESS);
    odeint::integrate_const(odeint::runge_kutta4<State>(), makeSystem(MotionMode::GEODESIC), lagrangian, 0., 0.1,
                            1e-3);
    odeint::integrate_const(odeint::runge_kutta4<State>(),
                            makeSystem(MotionMode::GEODESIC, DynamicalSystem::HAMILTONIAN), hamiltonian, 0., 0.1,
                            1e-3);
    BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(hamiltonian), StatusCode::SUCCESS);
    for (int index = 0; index < 8; ++index) {
        BOOST_CHECK_SMALL(hamiltonian[index] - lagrangian[index], 1e-8);
    }
}

BOOST_AUTO_TEST_CASE(TestAffineGeodesics) {
    const Schwarzschild<double> metric;
    const auto lag = makeSystem(MotionMode::GEODESIC, DynamicalSystem::LAGRANGIAN, TimeSystem::TAU);
    const auto ham = makeSystem(MotionMode::GEODESIC, DynamicalSystem::HAMILTONIAN, TimeSystem::TAU);
    const auto coordinate = makeSystem(MotionMode::GEODESIC);
    for (State initial : {makePhoton(), makeState(6., 1., 0.01, 0.002, 0.003), makeState(8., -0.4, -0.1, 0.02, 0.)}) {
        const double initial_affine = initial[0];
        State velocity = initial, momentum = initial;
        BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(momentum), StatusCode::SUCCESS);
        // In the affine systems slot 0 holds coordinate time, starting at t = 0.
        velocity[0] = momentum[0] = 0.;
        velocity[4] = 1. / initial[4];
        for (int i = 5; i < 8; ++i) {
            velocity[i] *= velocity[4];
        }
        constexpr double duration = 0.125, step = 1. / 1024.;
        odeint::integrate_const(odeint::runge_kutta4<State>(), lag, velocity, 0., duration, step);
        odeint::integrate_const(odeint::runge_kutta4<State>(), ham, momentum, 0., duration, step);
        BOOST_CHECK_SMALL(momentum[0] - velocity[0], 1e-12);
        // Compare at the same event using coordinate time, with slot 0 now holding lambda.
        odeint::integrate_adaptive(odeint::runge_kutta4<State>(), coordinate, initial, 0., velocity[0], step);
        BOOST_CHECK_SMALL(initial[0] - initial_affine - duration, 1e-12);
        BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(momentum), StatusCode::SUCCESS);
        for (int i = 1; i < 8; ++i) {
            const double expected = i < 4 ? velocity[i] : (i == 4 ? 1. : velocity[i]) / velocity[4];
            BOOST_CHECK_SMALL(momentum[i] - expected, 1e-12);
            BOOST_CHECK_SMALL(initial[i] - expected, 1e-12);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestDomainGuards) {
    System system = makeSystem(MotionMode::CONICAL);
    State state = makeState(6., 1., 0.01, 0., 0.003);
    State derivative;
    state[1] = 2.;
    BOOST_CHECK_THROW(system(state, derivative, 0.), std::domain_error);

    for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
        system = makeSystem(MotionMode::GEODESIC, DynamicalSystem::LAGRANGIAN, time);
        for (double theta : {0., -0., std::numbers::pi}) {
            state = makeState(6., theta, 0.01, 0.02, 0.);
            if (time == TimeSystem::TAU) {
                state[4] = 1. / state[4];
                state[5] *= state[4];
                state[6] *= state[4];
            }
            system(state, derivative, 0.);
            BOOST_CHECK_EQUAL(derivative[7], 0.);
            state[7] = 0.01;
            BOOST_CHECK_THROW(system(state, derivative, 0.), std::domain_error);
        }
    }

    const Schwarzschild<double> metric;
    for (auto motion : {MotionMode::CIRCULAR, MotionMode::CONICAL, MotionMode::CYLINDRICAL, MotionMode::CONICAL_FIXED_ENERGY,
                        MotionMode::CYLINDRICAL_FIXED_ENERGY}) {
        if (motion != MotionMode::CIRCULAR) {
            BOOST_CHECK_EQUAL(metric.getIntegrationSystem(system, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, motion),
                              StatusCode::NOT_IMPLEMENTED);
            BOOST_CHECK(!system);
        }
        for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
            BOOST_CHECK_EQUAL(metric.getIntegrationSystem(system, time, DynamicalSystem::HAMILTONIAN, motion),
                              StatusCode::NOT_IMPLEMENTED);
            BOOST_CHECK(!system);
        }
    }
}
