/**
 * @file kerr_newman_taub_nut_test.cpp
 * @brief KNTN metric limits, phase space conversions and separated geodesics.
 */

#define BOOST_TEST_MODULE kerr_newman_taub_nut_test

#include <cmath>
#include <functional>
#include <numbers>

#include <boost/math/constants/constants.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/test/included/unit_test.hpp>

#include "metric/metrics.hpp"

using namespace sbody;

namespace {
using State = boost::numeric::ublas::bounded_vector<double, 8>;
using Tensor = boost::numeric::ublas::bounded_matrix<double, 4, 4>;
using System = std::function<void(const State &, State &, double)>;

constexpr double SPIN = 0.61, CHARGE = 1.2, NUT = -0.27;
constexpr double Q2 = CHARGE * CHARGE / (4. * std::numbers::pi);
constexpr auto LAG = DynamicalSystem::LAGRANGIAN, HAM = DynamicalSystem::HAMILTONIAN;

State initialState() {
    State y;
    y.clear();
    y[1] = 6.5;
    y[2] = -1.1;
    y[5] = -0.14;
    y[6] = 0.024;
    y[7] = 0.051;
    return y;
}

void checkLimit(const KerrNewmanTaubNUT<double> &metric, const Metric<double> &reference) {
    const State y = initialState();
    Tensor g, reference_tensor;
    BOOST_REQUIRE_EQUAL(metric.metricTensor(y, g), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(reference.metricTensor(y, reference_tensor), StatusCode::SUCCESS);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const double component = reference.dotProduct4D(y, i == 0, i == 1, i == 2, i == 3, j == 0, j == 1, j == 2, j == 3);
            BOOST_CHECK_SMALL(g(i, j) - component, 2e-14);
            BOOST_CHECK_SMALL(reference_tensor(i, j) - component, 2e-14);
        }
    }
    State other = y;
    other[0] += 1.;
    other[1] -= 0.5;
    other[2] += 0.125;
    other[3] += 2. * std::numbers::pi + 0.25;
    const double spatial = g(1, 1) / 4. + g(2, 2) / 64. + g(3, 3) / 16.;
    BOOST_CHECK_SMALL(reference.distanceSquare(y, other, false) - spatial, 2e-14);
    BOOST_CHECK_SMALL(reference.distanceSquare(y, other, true) - (spatial + g(0, 0) + 0.5 * g(0, 3)), 2e-14);
}
} // namespace

BOOST_AUTO_TEST_CASE(TestUnsupportedIntegrationClearsCallback) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(SPIN);
    const ReissnerNordstrom<double> rn(CHARGE);
    const KerrNewman<double> kn(SPIN, CHARGE);
    const KerrTaubNUT<double> ktn(SPIN, NUT);
    const KerrNewmanTaubNUT<double> kntn(SPIN, CHARGE, NUT);
    const PostNewtonian<double> pn(3);
    const PN1<double> pn1(1.);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn, &kn, &ktn, &kntn, &pn, &pn1};
    System system;
    for (const auto *metric : metrics) {
        BOOST_REQUIRE_EQUAL(schwarzschild.getIntegrationSystem(system, TimeSystem::T, HAM), StatusCode::SUCCESS);
        BOOST_REQUIRE(system);
        BOOST_CHECK_EQUAL(metric->getIntegrationSystem(system, TimeSystem::T, HAM, MotionMode::CIRCULAR),
                          StatusCode::NOT_IMPLEMENTED);
        BOOST_CHECK(!system);
    }
    BOOST_REQUIRE_EQUAL(ktn.getIntegrationSystem(system, TimeSystem::T, LAG), StatusCode::SUCCESS);
    BOOST_CHECK_EQUAL(ktn.getIntegrationSystem(system, TimeSystem::T, HAM), StatusCode::NOT_IMPLEMENTED);
    BOOST_CHECK(!system);
}

BOOST_AUTO_TEST_CASE(TestKNTNMetricAndLimits) {
    const auto metric =
        createMetric<double>(getMetricType("Kerr-Newman-Taub-NUT"), {.charge_ = CHARGE, .spin_ = SPIN, .NUT_ = NUT});
    BOOST_CHECK_EQUAL(metric->name(), "Kerr-Newman-Taub-NUT");
    State y = initialState();
    Tensor g;
    BOOST_REQUIRE_EQUAL(metric->metricTensor(y, g), StatusCode::SUCCESS);
    const double r = y[1], c = -std::cos(y[2]), s2 = power2(std::sin(y[2]));
    const double sigma = r * r + power2(NUT + SPIN * c), A = r * r + SPIN * SPIN + NUT * NUT;
    const double delta = r * r - 2. * r + SPIN * SPIN - NUT * NUT + Q2, chi = SPIN * s2 - 2. * NUT * c;
    BOOST_CHECK_SMALL(g(0, 0) - (SPIN * SPIN * s2 - delta) / sigma, 1e-14);
    BOOST_CHECK_SMALL(g(0, 3) - (delta * chi - SPIN * A * s2) / sigma, 1e-14);
    BOOST_CHECK_SMALL(g(3, 3) - (A * A * s2 - delta * chi * chi) / sigma, 2e-14);
    BOOST_CHECK_SMALL(g(0, 0) * g(3, 3) - power2(g(0, 3)) + delta * s2, 2e-14);
    BOOST_CHECK_SMALL(g(1, 1) - sigma / delta, 1e-14);
    BOOST_CHECK_SMALL(g(2, 2) - sigma, 1e-14);
    State other = y;
    other[0] += 1.;
    other[3] += 2. * std::numbers::pi + 0.25;
    BOOST_CHECK_SMALL(metric->distanceSquare(y, other, true) - (g(0, 0) + 0.5 * g(0, 3) + g(3, 3) / 16.), 2e-14);
    BOOST_CHECK_SMALL(metric->distanceSquare(y, other, false) - g(3, 3) / 16., 2e-14);
    boost::numeric::ublas::bounded_vector<double, 4> x, z;
    x[0] = 2.;
    z[0] = -3.;
    x[1] = z[1] = 0.;
    x[2] = z[2] = 1.;
    x[3] = 2.;
    z[3] = -1.;
    const double spatial = sigma - 2. * g(3, 3);
    BOOST_CHECK_SMALL(metric->dotProduct(y, x, z, false) - spatial, 2e-14);
    BOOST_CHECK_SMALL(metric->dotProduct(y, x, z, true) - (spatial - 6. * g(0, 0) - 8. * g(0, 3)), 2e-14);
    checkLimit({SPIN, CHARGE, 0.}, KerrNewman<double>(SPIN, CHARGE));
    checkLimit({SPIN, 0., NUT}, KerrTaubNUT<double>(SPIN, NUT));
    checkLimit({0., CHARGE, 0.}, ReissnerNordstrom<double>(CHARGE));
    checkLimit({SPIN, 0., 0.}, Kerr<double>(SPIN));
    checkLimit({0., 0., 0.}, Schwarzschild<double>());
    checkLimit({0., 0., NUT}, KerrTaubNUT<double>(0., NUT));
    checkLimit({0., CHARGE, NUT}, KerrNewmanTaubNUT<double>(0., -CHARGE, NUT));
    y[2] = 0.;
    BOOST_CHECK_EQUAL(metric->metricTensor(y, g), StatusCode::DOMAIN_ERROR);
    y = initialState();
    y[1] = 2.;
    const KerrNewmanTaubNUT<double> horizon(0.5, 0., 0.5);
    BOOST_CHECK_EQUAL(horizon.metricTensor(y, g), StatusCode::DIVISION_BY_ZERO);
}

BOOST_AUTO_TEST_CASE(TestKTNMetricBoundaries) {
    const KerrTaubNUT<double> ktn(0.5, 0.5);
    Tensor g;
    State y = initialState();
    y[1] = 2.;
    BOOST_CHECK_EQUAL(ktn.metricTensor(y, g), StatusCode::DIVISION_BY_ZERO);
    y[1] = 6.;
    const KerrTaubNUT<double> kerr(SPIN, 0.);
    for (double pole : {0., std::numbers::pi}) {
        y[2] = pole;
        BOOST_CHECK_EQUAL(ktn.metricTensor(y, g), StatusCode::DOMAIN_ERROR);
        BOOST_CHECK_EQUAL(kerr.metricTensor(y, g), StatusCode::SUCCESS);
    }
}

BOOST_AUTO_TEST_CASE(TestRNMetricHorizons) {
    const double unit_charge = 2. / boost::math::constants::root_one_div_pi<double>();
    const ReissnerNordstrom<double> charged(0.5 * unit_charge), uncharged(0.), extremal(unit_charge);
    Tensor g;
    State y = initialState();
    y[1] = 2.;
    BOOST_CHECK_EQUAL(uncharged.metricTensor(y, g), StatusCode::DIVISION_BY_ZERO);
    BOOST_REQUIRE_EQUAL(charged.metricTensor(y, g), StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(g(0, 0), -1. / 16., 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(g(1, 1), 16., 1e-14);

    const double offset = std::sqrt(0.75);
    for (double r : {0., 1. - offset, 0.25 / (1. + offset), 1. + offset}) {
        y[1] = r;
        BOOST_CHECK_EQUAL(charged.metricTensor(y, g), StatusCode::DIVISION_BY_ZERO);
    }
    y[1] = 1.;
    BOOST_CHECK_EQUAL(extremal.metricTensor(y, g), StatusCode::DIVISION_BY_ZERO);
    BOOST_REQUIRE_EQUAL(charged.metricTensor(y, g), StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(g(0, 0), 0.75, 1e-14);
    y[1] = std::nextafter(1., 2.);
    BOOST_REQUIRE_EQUAL(extremal.metricTensor(y, g), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(g(0, 0) * g(1, 1) + 1., 1e-14);
}

BOOST_AUTO_TEST_CASE(TestKNTNStateRoundTrip) {
    const KerrNewmanTaubNUT<double> metric(SPIN, CHARGE, NUT);
    for (double mu2 : {0., 1.}) {
        State y = initialState();
        BOOST_REQUIRE_EQUAL(mu2 == 0. ? metric.normalizeNullGeodesic(y, 0.7) : metric.normalizeTimelikeGeodesic(y),
                            StatusCode::SUCCESS);
        if (mu2 == 0.) {
            BOOST_CHECK_EQUAL(y[4], 0.7);
            y[4] = -y[4];
        }
        const double norm = metric.dotProduct4D(y, 1., y[5], y[6], y[7], 1., y[5], y[6], y[7]) / power2(y[4]);
        BOOST_CHECK_SMALL(norm + mu2, 1e-14);
        const double E = metric.energy(y, TimeSystem::T, LAG), L = metric.angularMomentum(y, TimeSystem::T, LAG);
        const double Q = metric.carterConstant(y, mu2, TimeSystem::T, LAG);
        State p = y;
        BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(p), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(1. - p[4] - E, 1e-14);
        BOOST_CHECK_SMALL(p[7] - L, 1e-14);
        BOOST_CHECK_SMALL(metric.carterConstant(p, mu2, TimeSystem::T, HAM) - Q, 5e-14);
        const double r = p[1], delta = r * r - 2. * r + SPIN * SPIN + Q2 - NUT * NUT;
        const double P = (r * r + SPIN * SPIN + NUT * NUT) * E - SPIN * L;
        const double K = Q + power2(L - SPIN * E);
        BOOST_CHECK_SMALL((P * P - power2(delta * p[5])) / delta - mu2 * r * r - K, 2e-13);
        BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(p), StatusCode::SUCCESS);
        for (int i = 0; i < 8; ++i) {
            BOOST_CHECK_SMALL(p[i] - y[i], 1e-14);
        }
    }
    State photon;
    double t;
    constexpr double theta = 1.18, alpha = -3., beta = 1.4;
    BOOST_REQUIRE_EQUAL(metric.initializePhoton(photon, t, alpha, beta, 1e10, 1e20, theta, std::sin(theta)),
                        StatusCode::SUCCESS);
    const double E = metric.energy(photon, TimeSystem::T, LAG), l = metric.angularMomentum(photon, TimeSystem::T, LAG) / E;
    const double q2 = metric.carterConstant(photon, 0., TimeSystem::T, LAG) / power2(E);
    // [MET-08] The NUT shift enters the asymptotic angular momentum in the symmetric gauge.
    const double expected_l = -alpha * std::sin(theta) - 2. * NUT * std::cos(theta);
    BOOST_CHECK_SMALL(l - expected_l, 1e-8);
    BOOST_CHECK_SMALL(q2 + power2(l - SPIN) - power2(beta) - power2(alpha + SPIN * std::sin(theta)), 1e-8);
    State distant = photon;
    BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(distant), StatusCode::SUCCESS);
    const double c = std::cos(theta), w = NUT + SPIN * c, chi = SPIN * power2(std::sin(theta)) - 2. * NUT * c;
    const double h = (2. * (photon[1] + NUT * w) - Q2) / (power2(photon[1]) + w * w);
    BOOST_CHECK_SMALL(distant[4] - (h * (1. - chi * photon[7]) - 2. * NUT * c * photon[7]), 1e-24);
    BOOST_CHECK_EQUAL(metric.normalizeNullGeodesic(photon, 0.), StatusCode::DOMAIN_ERROR);
    photon[5] = photon[6] = photon[7] = 0.;
    BOOST_CHECK_EQUAL(metric.normalizeNullGeodesic(photon), StatusCode::DOMAIN_ERROR);
    photon[5] = 2.;
    BOOST_CHECK_EQUAL(metric.normalizeTimelikeGeodesic(photon), StatusCode::DOMAIN_ERROR);
}

BOOST_AUTO_TEST_CASE(TestKNTNGeodesicSystems) {
    namespace odeint = boost::numeric::odeint;
    const KerrNewmanTaubNUT<double> metric(SPIN, CHARGE, NUT);
    State turning = initialState();
    turning[2] = 1.1;
    turning[5] = turning[6] = 0.;
    for (const State &seed : {initialState(), turning}) {
        for (double mu2 : {0., 1.}) {
            State initial = seed;
            BOOST_REQUIRE_EQUAL(mu2 == 0. ? metric.normalizeNullGeodesic(initial, 0.7)
                                          : metric.normalizeTimelikeGeodesic(initial),
                                StatusCode::SUCCESS);
            const double E = metric.energy(initial, TimeSystem::T, LAG),
                         L = metric.angularMomentum(initial, TimeSystem::T, LAG);
            const double Q = metric.carterConstant(initial, mu2, TimeSystem::T, LAG), K = Q + power2(L - SPIN * E);
            for (auto time : {TimeSystem::T, TimeSystem::TAU}) {
                const bool use_t = time == TimeSystem::T;
                // Independent separated system. Evolve Sigma dr/dlambda and p_theta using R'/2 and Theta'/2.
                State reference = initial;
                const double sigma0 = power2(initial[1]) + power2(NUT + SPIN * cosTheta(initial[2]));
                reference[5] *= sigma0 / initial[4];
                reference[6] *= sigma0 / initial[4];
                const auto separated = [=](const State &z, State &dz, double) {
                    const double r = z[1], c = cosTheta(z[2]), s = sinTheta(z[2]), w = NUT + SPIN * c;
                    const double sigma = r * r + w * w, delta = r * r - 2. * r + SPIN * SPIN + Q2 - NUT * NUT;
                    const double A = r * r + SPIN * SPIN + NUT * NUT, chi = SPIN * s * s - 2. * NUT * c;
                    const double P = A * E - SPIN * L, W = L - chi * E;
                    const double dt = A * P / delta + chi * W / (s * s), scale = 1. / (use_t ? dt : sigma);
                    dz.clear();
                    dz[0] = (use_t ? sigma : dt) * scale;
                    dz[1] = z[5] * scale;
                    dz[2] = z[6] * scale;
                    dz[3] = (SPIN * P / delta + W / (s * s)) * scale;
                    dz[5] = (2. * r * E * P - (r - 1.) * (K + mu2 * r * r) - mu2 * r * delta) * scale;
                    dz[6] = (mu2 * SPIN * w * s + 2. * E * w * W / s + W * W * c / (s * s * s)) * scale;
                };
                const double end = mu2 == 0. ? -1. : 1., step = end / 128.;
                odeint::integrate_const(odeint::runge_kutta4<State>(), separated, reference, 0., end, step);
                State velocity;
                separated(reference, velocity, end);
                for (auto dynamics : {LAG, HAM}) {
                    State y = initial;
                    if (dynamics == HAM) {
                        BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(y), StatusCode::SUCCESS);
                    } else if (!use_t) {
                        y[4] = 1. / initial[4];
                        for (int i = 5; i < 8; ++i) {
                            y[i] *= y[4];
                        }
                    }
                    System system;
                    BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, time, dynamics), StatusCode::SUCCESS);
                    odeint::integrate_const(odeint::runge_kutta4<State>(), system, y, 0., end, step);
                    BOOST_CHECK_SMALL(metric.energy(y, time, dynamics) - E, 1e-11);
                    BOOST_CHECK_SMALL(metric.angularMomentum(y, time, dynamics) - L, 1e-11);
                    BOOST_CHECK_SMALL(metric.carterConstant(y, mu2, time, dynamics) - Q, 1e-10);
                    State derivative;
                    system(y, derivative, end);
                    for (int i = 0; i < 4; ++i) {
                        BOOST_CHECK_SMALL(y[i] - reference[i], 1e-11);
                        BOOST_CHECK_SMALL(derivative[i] - velocity[i], 1e-11);
                    }
                }
            }
        }
    }
}
