/**
 * @file inertial_frame_test.cpp
 * @author Tai Zhou
 * @brief Numerical comparison for MET-05; reference values come from sympy via
 *        formulas/met/metric.py
 * @version 0.1
 * @date 2026-10-14
 *
 * @copyright Copyright (c) 2026
 *
 */

#define BOOST_TEST_MODULE inertial_frame_test

#include <cmath>
#include <functional>
#include <stdexcept>

#include <boost/math/constants/constants.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/test/included/unit_test.hpp>

#include "metric/kerr.hpp"
#include "metric/reissner_nordstrom.hpp"
#include "metric/schwarzschild.hpp"

using namespace sbody;

namespace {

namespace ublas = boost::numeric::ublas;

constexpr double RELATIVE_TOLERANCE = 1e-13;
constexpr double ABSOLUTE_TOLERANCE = 1e-14;

// [MET-05] reference values, printed by `uv run python -m formulas.met.metric`: the local inertial
// frame of the circular Schwarzschild orbit at r = 6, theta = pi/2, dtau/dt = 1/sqrt(2) and
// dphi/dt = 1/(6 sqrt 6). The rows are eps^mu_a, a = 0..3.
constexpr double FRAME_RADIUS = 6.;
constexpr double FRAME_THETA = boost::math::constants::half_pi<double>();
constexpr double FRAME_OMEGA = 0.06804138174397717;
constexpr double FRAME_REFERENCE[4][4] = {
    {1.4142135623730951, 0., 0., 0.09622504486493763},
    {0., 0.816496580927726, 0., 0.},
    {0., 0., 0.16666666666666666, 0.},
    {0.7071067811865476, 0., 0., 0.19245008972987526},
};

// The circular orbit at `radius` in the equatorial plane, in the TimeSystem::T convention:
// [tau, r, theta, phi, dtau/dt, dr/dt, dtheta/dt, dphi/dt]
ublas::bounded_vector<double, 8> makeCircularOrbitState(double radius) {
    ublas::bounded_vector<double, 8> position;
    position.clear();
    position[1] = radius;
    position[2] = boost::math::constants::half_pi<double>();
    position[4] = std::sqrt(1. - 3. / radius); // dtau/dt = 1/u^t, u^t = 1/sqrt(1 - 3M/r)
    position[7] = 1. / (radius * std::sqrt(radius)); // dphi/dt of a circular orbit
    return position;
}

// The same state in the TimeSystem::TAU convention: slot 0 is the observer time and slot 4 owns the
// four-velocity, so every velocity is scaled by u^t = 1/(dtau/dt).
ublas::bounded_vector<double, 8> toTimeSystemTau(const ublas::bounded_vector<double, 8> &state) {
    ublas::bounded_vector<double, 8> position;
    position.clear();
    position[0] = 0.;
    position[1] = state[1];
    position[2] = state[2];
    position[3] = state[3];
    const double u_t = 1. / state[4];
    position[4] = u_t;
    position[5] = u_t * state[5];
    position[6] = u_t * state[6];
    position[7] = u_t * state[7];
    return position;
}

template <typename T>
void checkDualFrame(const ublas::bounded_matrix<T, 4, 4> &frame, const ublas::bounded_matrix<T, 4, 4> &dual_frame) {
    const ublas::bounded_matrix<T, 4, 4> product = ublas::prod(dual_frame, ublas::trans(frame));
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            BOOST_CHECK_SMALL(product(i, j) - (i == j ? T{1.} : T{0.}), ABSOLUTE_TOLERANCE);
        }
    }
}

// g(eps_i, eps_j) must be the flat metric: the frame is orthonormal and the first vector is the
// (timelike, future directed) four-velocity direction
template <typename T>
void checkFrameIsOrthonormal(const Metric<T> &metric, const ublas::bounded_vector<T, 8> &position) {
    ublas::bounded_matrix<T, 4, 4> frame, dual_frame;
    BOOST_REQUIRE_EQUAL(metric.localInertialFrame(position, TimeSystem::T, frame, dual_frame), StatusCode::SUCCESS);
    checkDualFrame(frame, dual_frame);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const ublas::matrix_row<const ublas::bounded_matrix<T, 4, 4>> row_i(frame, i), row_j(frame, j);
            const T product = metric.dotProduct(position, row_i, row_j, true);
            if (i == j) {
                BOOST_CHECK_CLOSE_FRACTION(product, i == 0 ? T{-1.} : T{1.}, RELATIVE_TOLERANCE);
            } else {
                BOOST_CHECK_SMALL(product, ABSOLUTE_TOLERANCE);
            }
        }
    }
    BOOST_CHECK_GT(frame(0, 0), T{0.});
}

} // namespace

BOOST_AUTO_TEST_CASE(TestSchwarzschildFrameReference) {
    const Schwarzschild<double> schwarzschild;
    ublas::bounded_matrix<double, 4, 4> frame, dual_frame;
    BOOST_REQUIRE_EQUAL(
        schwarzschild.localInertialFrame(makeCircularOrbitState(FRAME_RADIUS), TimeSystem::T, frame, dual_frame),
        StatusCode::SUCCESS);
    checkDualFrame(frame, dual_frame);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            BOOST_CHECK_SMALL(frame(i, j) - FRAME_REFERENCE[i][j], ABSOLUTE_TOLERANCE);
        }
    }
    BOOST_CHECK_CLOSE_FRACTION(frame(0, 0), std::sqrt(2.), RELATIVE_TOLERANCE); // the row is w/sqrt(-g(w, w))
}

BOOST_AUTO_TEST_CASE(TestStaticFrameAtPoles) {
    constexpr double r = 10., spin = 0.8, charge = 1.2;
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(spin);
    const ReissnerNordstrom<double> rn(charge);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn};
    const double pi = boost::math::constants::pi<double>();
    for (const auto *metric : metrics) {
        const double h = r * r + (metric == &kerr ? spin * spin : 0.);
        const double q2 = metric == &rn ? charge * charge / (4. * pi) : 0.;
        const double f = 1. - (2. * r - q2) / h;
        const double diagonal[] = {1. / std::sqrt(f), std::sqrt(f), 1. / std::sqrt(h), 1. / std::sqrt(h)};
        for (double theta : {0., pi}) {
            BOOST_TEST_CONTEXT(metric->name() << " theta=" << theta) {
                ublas::bounded_vector<double, 8> position;
                position.clear();
                position[1] = r;
                position[2] = theta;
                position[4] = std::sqrt(f);
                ublas::bounded_matrix<double, 4, 4> frame, dual_frame, g;
                BOOST_REQUIRE_EQUAL(metric->localInertialFrame(position, TimeSystem::T, frame, dual_frame),
                                    StatusCode::SUCCESS);
                checkDualFrame(frame, dual_frame);
                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        BOOST_CHECK_SMALL(frame(i, j) - (i == j ? diagonal[i] : 0.), ABSOLUTE_TOLERANCE);
                    }
                }
                // The coordinate metric itself still has a degenerate azimuthal direction.
                BOOST_REQUIRE_EQUAL(metric->metricTensor(position, g), StatusCode::SUCCESS);
                BOOST_CHECK_SMALL(g(3, 3), ABSOLUTE_TOLERANCE);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestMovingFrameAtPoles) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(0.8);
    const ReissnerNordstrom<double> rn(1.2);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn};
    constexpr double r = 10., vxz = 0.12, vy = 0.16;
    const double pi = boost::math::constants::pi<double>();
    for (const auto *metric : metrics) {
        for (double theta : {0., -0., pi}) {
            BOOST_TEST_CONTEXT(metric->name() << " theta=" << theta) {
                const double sign = theta == 0. && !std::signbit(theta) ? 1. : -1.;
                ublas::bounded_vector<double, 8> observer;
                observer.clear();
                observer[1] = r;
                observer[2] = theta;
                observer[3] = std::atan2(-vy, sign * vxz);
                observer[6] = sign * std::hypot(vxz, vy) / r;
                BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(observer), StatusCode::SUCCESS);
                ublas::bounded_matrix<double, 4, 4> frame, dual_frame, frame_tau, dual_tau, limit, dual_limit, g;
                BOOST_REQUIRE_EQUAL(metric->localInertialFrame(observer, TimeSystem::T, frame, dual_frame),
                                    StatusCode::SUCCESS);
                checkDualFrame(frame, dual_frame);
                BOOST_REQUIRE_EQUAL(metric->localInertialFrame(toTimeSystemTau(observer), TimeSystem::TAU, frame_tau, dual_tau),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_SMALL(frame(0, 2) * observer[4] - vxz / r, ABSOLUTE_TOLERANCE);
                BOOST_CHECK_SMALL(frame(0, 3) * observer[4] + vy / r, ABSOLUTE_TOLERANCE);

                // Approach on the reference meridian, then convert the azimuthal column to the regular basis.
                auto nearby = observer;
                // Kerr's g_tphi / sin(theta) gives the dual frame a first-order correction in the angular offset.
                nearby[2] = sign > 0. ? 1e-13 : pi - 1e-13;
                nearby[3] = 0.;
                nearby[6] = vxz / r;
                nearby[7] = -vy / (r * std::sin(nearby[2]));
                BOOST_REQUIRE_EQUAL(metric->localInertialFrame(nearby, TimeSystem::T, limit, dual_limit), StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(metric->metricTensor(observer, g), StatusCode::SUCCESS);
                for (int i = 0; i < 4; ++i) {
                    limit(i, 3) *= std::sin(nearby[2]);
                    dual_limit(i, 3) /= std::sin(nearby[2]);
                    for (int j = 0; j < 4; ++j) {
                        BOOST_CHECK_SMALL(frame(i, j) - limit(i, j), RELATIVE_TOLERANCE);
                        BOOST_CHECK_SMALL(frame(i, j) - frame_tau(i, j), ABSOLUTE_TOLERANCE);
                        BOOST_CHECK_SMALL(dual_frame(i, j) - dual_limit(i, j), RELATIVE_TOLERANCE);
                        BOOST_CHECK_SMALL(dual_frame(i, j) - dual_tau(i, j), ABSOLUTE_TOLERANCE);
                        const double product = g(0, 0) * frame(i, 0) * frame(j, 0) + g(1, 1) * frame(i, 1) * frame(j, 1) +
                                               g(2, 2) * (frame(i, 2) * frame(j, 2) + frame(i, 3) * frame(j, 3));
                        BOOST_CHECK_SMALL(product - (i == j ? (i == 0 ? -1. : 1.) : 0.), ABSOLUTE_TOLERANCE);
                    }
                }

                // Resolve an independent ray's meridian using its Cartesian tangent.
                for (double phi : {0., 0.7, -pi / 2.}) {
                    auto ray = observer;
                    ray[3] = phi;
                    ray[5] = 1.;
                    ray[6] = -sign * 0.04;
                    BOOST_REQUIRE_EQUAL(metric->normalizeNullGeodesic(ray), StatusCode::SUCCESS);
                    auto cartesian = ray;
                    sphericalToCartesian(cartesian);
                    ublas::bounded_vector<double, 4> momentum;
                    momentum[0] = g(0, 0) / ray[4];
                    momentum[1] = g(1, 1) * ray[5] / ray[4];
                    momentum[2] = g(2, 2) * sign * cartesian[5] / (r * ray[4]);
                    momentum[3] = g(2, 2) * cartesian[6] / (r * ray[4]);
                    ublas::bounded_vector<double, 4> expected = ublas::prod(frame, momentum);
                    expected[0] = -expected[0];
                    const double energy = metric->photonEnergy(observer, ray, TimeSystem::T, TimeSystem::T);
                    BOOST_CHECK_SMALL(expected[0] - energy, ABSOLUTE_TOLERANCE);
                    for (auto dynamics : {DynamicalSystem::LAGRANGIAN, DynamicalSystem::HAMILTONIAN}) {
                        auto state = ray;
                        if (dynamics == DynamicalSystem::HAMILTONIAN) {
                            BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(state), StatusCode::SUCCESS);
                        }
                        const auto original = state;
                        BOOST_REQUIRE_EQUAL(metric->momentumToLocalFrame(state, frame, dual_frame, TimeSystem::T, dynamics),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_EQUAL(state[3], 0.);
                        for (int i = 0; i < 4; ++i) {
                            BOOST_CHECK_SMALL(state[i + 4] - expected[i], ABSOLUTE_TOLERANCE);
                        }
                        auto equivalent = original;
                        equivalent[3] = wrapToPi(phi + pi);
                        equivalent[6] = -equivalent[6];
                        BOOST_REQUIRE_EQUAL(
                            metric->momentumToLocalFrame(equivalent, frame, dual_frame, TimeSystem::T, dynamics),
                            StatusCode::SUCCESS);
                        for (int i = 4; i < 8; ++i) {
                            BOOST_CHECK_SMALL(equivalent[i] - state[i], ABSOLUTE_TOLERANCE);
                        }
                        BOOST_REQUIRE_EQUAL(metric->momentumToGlobalFrame(state, frame, dual_frame, TimeSystem::T, dynamics),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_EQUAL(poleSign(state[2]), poleSign(theta));
                        BOOST_CHECK_EQUAL(state[7], 0.);
                        for (int i = 3; i < 8; ++i) {
                            BOOST_CHECK_SMALL(state[i] - original[i], RELATIVE_TOLERANCE);
                        }
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestFrameOrthonormality) {
    const Schwarzschild<double> schwarzschild;
    checkFrameIsOrthonormal(schwarzschild, makeCircularOrbitState(6.));
    checkFrameIsOrthonormal(schwarzschild, makeCircularOrbitState(20.));

    // Frame construction uses the tensor, while the independent check uses dotProduct.
    const Kerr<double> kerr(0.9);
    ublas::bounded_vector<double, 8> position;
    position.clear();
    position[1] = 20.;
    position[2] = 1.;
    position[4] = 1.;
    position[7] = 1. / 20.;
    checkFrameIsOrthonormal(kerr, position);
    position[6] = 0.1 / position[1];
    position[7] = -0.2 / (position[1] * std::sin(position[2]));
    BOOST_REQUIRE_EQUAL(kerr.normalizeTimelikeGeodesic(position), StatusCode::SUCCESS);
    checkFrameIsOrthonormal(kerr, position);
}

BOOST_AUTO_TEST_CASE(TestInvalidObserverFrame) {
    const Schwarzschild<double> metric;
    ublas::bounded_matrix<double, 4, 4> frame, dual_frame;
    auto position = makeCircularOrbitState(6.);
    position[7] = 1.;
    BOOST_CHECK_EQUAL(metric.localInertialFrame(position, TimeSystem::T, frame, dual_frame), StatusCode::DOMAIN_ERROR);
    position[1] = 2.;
    BOOST_CHECK_EQUAL(metric.localInertialFrame(position, TimeSystem::T, frame, dual_frame), StatusCode::DIVISION_BY_ZERO);
}

BOOST_AUTO_TEST_CASE(TestMomentumFrameRoundTrip) {
    const Kerr<double> metric(0.8);
    const auto y = makeCircularOrbitState(10.);
    ublas::bounded_matrix<double, 4, 4> frame, dual_frame, tensor;
    BOOST_REQUIRE_EQUAL(metric.localInertialFrame(y, TimeSystem::T, frame, dual_frame), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(metric.metricTensor(y, tensor), StatusCode::SUCCESS);
    auto local = y;
    local[0] = 7.;
    local[3] = -0.7;
    local[5] = 3.;
    local[6] = -4.;
    local[7] = 12.;
    for (double energy : {13., 15.}) {
        local[4] = energy;
        const ublas::bounded_vector<double, 4> velocity = ublas::prod(ublas::subrange(local, 4, 8), frame);
        const ublas::bounded_vector<double, 4> covector = ublas::prod(tensor, velocity);
        for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
            for (auto dynamics : {DynamicalSystem::LAGRANGIAN, DynamicalSystem::HAMILTONIAN}) {
                auto state = local;
                BOOST_REQUIRE_EQUAL(metric.momentumToGlobalFrame(state, frame, dual_frame, time, dynamics),
                                    StatusCode::SUCCESS);
                for (int i = 0; i < 4; ++i) {
                    BOOST_CHECK_EQUAL(state[i], local[i]);
                    double expected = velocity[i];
                    if (dynamics == DynamicalSystem::HAMILTONIAN) {
                        expected = covector[i] + (i == 0 ? 1. : 0.);
                    } else if (time == TimeSystem::T) {
                        expected = (i == 0 ? 1. : velocity[i]) / velocity[0];
                    }
                    BOOST_CHECK_CLOSE_FRACTION(state[i + 4], expected, RELATIVE_TOLERANCE);
                }
                BOOST_REQUIRE_EQUAL(metric.momentumToLocalFrame(state, frame, dual_frame, time, dynamics), StatusCode::SUCCESS);
                for (int i = 0; i < 8; ++i) {
                    BOOST_CHECK_SMALL(state[i] - local[i], RELATIVE_TOLERANCE);
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestRadialMomentumAtPoles) {
    const Kerr<double> metric(0.8);
    for (double theta : {0., -0., boost::math::constants::pi<double>()}) {
        ublas::bounded_vector<double, 8> observer;
        observer.clear();
        observer[1] = 20.;
        observer[2] = theta;
        ublas::bounded_matrix<double, 4, 4> frame, dual_frame;
        BOOST_REQUIRE_EQUAL(metric.localInertialFrame(observer, TimeSystem::T, frame, dual_frame), StatusCode::SUCCESS);
        for (auto dynamics : {DynamicalSystem::LAGRANGIAN, DynamicalSystem::HAMILTONIAN}) {
            auto ray = observer;
            ray[3] = 1.;
            ray[4] = ray[5] = 1.;
            BOOST_REQUIRE_EQUAL(metric.momentumToGlobalFrame(ray, frame, dual_frame, TimeSystem::T, dynamics),
                                StatusCode::SUCCESS);
            BOOST_CHECK_EQUAL(poleSign(ray[2]), poleSign(theta));
            BOOST_CHECK_EQUAL(ray[3], 0.);
            BOOST_CHECK_EQUAL(ray[6], 0.);
            BOOST_CHECK_EQUAL(ray[7], 0.);
            if (dynamics == DynamicalSystem::HAMILTONIAN) {
                auto invalid = ray;
                invalid[7] = 1.;
                BOOST_CHECK_EQUAL(metric.momentumToLocalFrame(invalid, frame, dual_frame, TimeSystem::T, dynamics),
                                  StatusCode::DOMAIN_ERROR);
            } else {
                // A finite coordinate angular velocity makes no transverse contribution on the axis.
                ray[7] = 0.01;
            }
            BOOST_REQUIRE_EQUAL(metric.momentumToLocalFrame(ray, frame, dual_frame, TimeSystem::T, dynamics),
                                StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(ray[4] - 1., ABSOLUTE_TOLERANCE);
            BOOST_CHECK_SMALL(ray[5] - 1., ABSOLUTE_TOLERANCE);
            BOOST_CHECK_EQUAL(ray[6], 0.);
            BOOST_CHECK_EQUAL(ray[7], 0.);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestTimelikeMomentumToLocalFrame) {
    const Schwarzschild<double> metric;
    const auto y = makeCircularOrbitState(FRAME_RADIUS);
    ublas::bounded_matrix<double, 4, 4> frame, dual_frame;
    BOOST_REQUIRE_EQUAL(metric.localInertialFrame(y, TimeSystem::T, frame, dual_frame), StatusCode::SUCCESS);
    auto hamiltonian = y;
    BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(hamiltonian), StatusCode::SUCCESS);
    hamiltonian[4] = 1. + 2. * (hamiltonian[4] - 1.);
    ublas::subrange(hamiltonian, 5, 8) *= 2.;
    BOOST_REQUIRE_EQUAL(
        metric.momentumToLocalFrame(hamiltonian, frame, dual_frame, TimeSystem::T, DynamicalSystem::HAMILTONIAN),
        StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(hamiltonian[4] - 2., 1e-13); // E = m in the particle's rest frame
    for (int i = 5; i < 8; ++i) {
        BOOST_CHECK_SMALL(hamiltonian[i], 1e-13);
    }
}

// [MET-06] Folding the polar coordinate preserves the meridian and the polar velocity.
BOOST_AUTO_TEST_CASE(TestPolarMomentumConversion) {
    constexpr double PI = boost::math::constants::pi<double>();
    constexpr double R = 10., SPIN = 0.8;
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(SPIN);
    const ReissnerNordstrom<double> rn(1.2);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn};
    for (const auto *metric : metrics) {
        for (double theta : {0., -0., PI, 0.75 * PI, -0.25 * PI, std::nextafter(PI, 0.), 1e-10, 1e-18, -1e-18}) {
            BOOST_TEST_CONTEXT(metric->name() << " theta=" << theta) {
                ublas::bounded_vector<double, 8> y;
                y.clear();
                y[1] = R;
                y[2] = theta;
                y[3] = 0.3;
                y[5] = 0.1;
                y[6] = -0.02;
                y[7] = 0.01;
                BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
                const auto initial = y;
                BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(y), StatusCode::SUCCESS);
                const double expected_theta = theta > PI / 2. ? theta - PI : theta;
                BOOST_CHECK_EQUAL(y[2], expected_theta);
                BOOST_CHECK_EQUAL(poleSign(y[2]), poleSign(theta));
                BOOST_CHECK_EQUAL(y[3], initial[3]);
                const double q = metric->carterConstant(initial, 1., TimeSystem::T, DynamicalSystem::LAGRANGIAN);
                BOOST_CHECK_CLOSE_FRACTION(metric->carterConstant(y, 1., TimeSystem::T, DynamicalSystem::HAMILTONIAN), q,
                                           RELATIVE_TOLERANCE);
                if (poleSign(theta) != 0) {
                    BOOST_CHECK_EQUAL(y[7], 0.);
                    auto invalid = y;
                    invalid[2] = theta;
                    invalid[7] = 0.1;
                    BOOST_CHECK_THROW(metric->carterConstant(invalid, 1., TimeSystem::T, DynamicalSystem::HAMILTONIAN),
                                      std::domain_error);
                    const auto original = invalid;
                    BOOST_CHECK_EQUAL(metric->hamiltonianToLagrangian(invalid), StatusCode::DOMAIN_ERROR);
                    BOOST_CHECK_EQUAL_COLLECTIONS(invalid.begin(), invalid.end(), original.begin(), original.end());
                } else {
                    BOOST_CHECK_NE(y[7], 0.);
                }
                BOOST_REQUIRE_EQUAL(metric->hamiltonianToLagrangian(y), StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(poleSign(y[2]), poleSign(theta));
                for (int i : {0, 1, 3, 4, 5, 6}) {
                    BOOST_CHECK_SMALL(y[i] - initial[i], RELATIVE_TOLERANCE);
                }
                if (poleSign(theta) != 0) {
                    const double drag = metric == &kerr ? 2. * SPIN * R / power2(R * R + SPIN * SPIN) : 0.;
                    BOOST_CHECK_SMALL(y[7] - drag, ABSOLUTE_TOLERANCE);
                } else {
                    BOOST_CHECK_CLOSE_FRACTION(y[7], initial[7], RELATIVE_TOLERANCE);
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestReissnerNordstromPolarGeodesic) {
    using State = ublas::bounded_vector<double, 8>;
    const ReissnerNordstrom<double> rn(1.2);
    std::function<void(const State &, State &, double)> system;
    BOOST_REQUIRE_EQUAL(rn.getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::LAGRANGIAN), StatusCode::SUCCESS);
    State y, derivative;
    y.clear();
    y[1] = 10.;
    y[6] = 0.02;
    for (double theta : {0., -0., boost::math::constants::pi<double>()}) {
        y[2] = theta;
        y[7] = 0.;
        BOOST_REQUIRE_EQUAL(rn.normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
        system(y, derivative, 0.);
        BOOST_CHECK_EQUAL(derivative[7], 0.);
        y[7] = 0.01;
        BOOST_CHECK_THROW(system(y, derivative, 0.), std::domain_error);
    }
    for (double theta : {1e-18, -1e-18}) {
        y[2] = theta;
        y[7] = 0.01;
        BOOST_REQUIRE_EQUAL(rn.normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
        system(y, derivative, 0.);
        BOOST_CHECK_CLOSE_FRACTION(derivative[7], -2. * y[6] * y[7] / std::tan(theta), RELATIVE_TOLERANCE);
    }
}

BOOST_AUTO_TEST_CASE(TestTimeSystemConvention) {
    const Schwarzschild<double> schwarzschild;
    const ublas::bounded_vector<double, 8> state = makeCircularOrbitState(FRAME_RADIUS);
    ublas::bounded_matrix<double, 4, 4> frame_t, dual_t, frame_tau, dual_tau;
    BOOST_REQUIRE_EQUAL(schwarzschild.localInertialFrame(state, TimeSystem::T, frame_t, dual_t), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(schwarzschild.localInertialFrame(toTimeSystemTau(state), TimeSystem::TAU, frame_tau, dual_tau),
                        StatusCode::SUCCESS);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            BOOST_CHECK_SMALL(frame_t(i, j) - frame_tau(i, j), ABSOLUTE_TOLERANCE);
            BOOST_CHECK_SMALL(dual_t(i, j) - dual_tau(i, j), ABSOLUTE_TOLERANCE);
        }
    }
}
