/**
 * @file
 * @brief Tests of post-Newtonian metric truncation and orbital clock rates.
 */

#define BOOST_TEST_MODULE post_newtonian_test

#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <numbers>

#include <boost/numeric/odeint.hpp>
#include <boost/test/included/unit_test.hpp>

#include "metric/post_newtonian.hpp"

using namespace sbody;

namespace {
namespace ublas = boost::numeric::ublas;
using State = ublas::bounded_vector<double, 8>;
using System = std::function<void(const State &, State &, double)>;
} // namespace

BOOST_AUTO_TEST_CASE(TestHarmonicMetricTruncation) {
    const PostNewtonian<double> newtonian(0), first(1), second(3), third(11);
    const PN1<double> disabled(0.), scaled(0.35);
    const Metric<double> *metrics[] = {&newtonian, &first, &second, &third, &disabled, &scaled};
    // diagonal components at r = 10, theta = pi/6, in harmonic coordinates
    const double lapse_squared[] = {0.8, 0.82, 0.818, 0.8182, 0.82, 0.82};
    const double radial[] = {1., 1.2, 1.22, 1.222, 1.2, 1.2};
    const double angular[] = {100., 120., 121., 121., 120., 120.};
    State y;
    y.clear();
    y[1] = 10.;
    y[2] = std::numbers::pi / 6.;
    y[3] = 0.5;
    y[5] = 0.1;
    y[6] = 0.02;
    y[7] = -0.03;
    ublas::bounded_vector<double, 4> velocity = ublas::subrange(y, 4, 8);
    velocity[0] = 1.;
    const InfraContext context(LogLevel::OFF);
    for (std::size_t i = 0; i < std::size(metrics); ++i) {
        BOOST_TEST_CONTEXT("model " << i) {
            const auto &metric = *metrics[i];
            ublas::bounded_matrix<double, 4, 4> g;
            BOOST_REQUIRE_EQUAL(metric.metricTensor(y, g), StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(g(0, 0) + lapse_squared[i], 1e-14);
            BOOST_CHECK_SMALL(g(1, 1) - radial[i], 1e-14);
            BOOST_CHECK_SMALL(g(2, 2) - angular[i], 1e-13);
            BOOST_CHECK_SMALL(g(3, 3) - angular[i] / 4., 1e-13);
            const double speed_squared = radial[i] * 0.01 + angular[i] * (0.0004 + 0.0009 / 4.);
            const double norm = speed_squared - lapse_squared[i];
            BOOST_CHECK_SMALL(metric.dotProduct(y, velocity, velocity, false) - speed_squared, 1e-14);
            BOOST_CHECK_SMALL(metric.dotProduct(y, velocity, velocity, true) - norm, 1e-14);
            BOOST_CHECK_SMALL(metric.dotProduct4D(y, 1., y[5], y[6], y[7], 1., y[5], y[6], y[7]) - norm, 1e-14);
            State other = y;
            other[0] += 1.;
            for (int j = 1; j <= 3; ++j) {
                other[j] += y[j + 4];
            }
            BOOST_CHECK_SMALL(metric.distanceSquare(y, other, false) - speed_squared, 1e-14);
            BOOST_CHECK_SMALL(metric.distanceSquare(y, other, true) - norm, 1e-14);
            other[3] += 2. * std::numbers::pi;
            BOOST_CHECK_SMALL(metric.distanceSquare(y, other, false) - speed_squared, 1e-14);
            BOOST_CHECK_SMALL(metric.distanceSquare(y, other, true) - norm, 1e-14);
            BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(y[4] - std::sqrt(-norm), 1e-14);

            State emitted, received = y;
            double alpha, beta, emission_time, arrival_time;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(20., 0.9, std::sin(0.9), std::cos(0.9), y[1], y[2], y[3], y, alpha, beta,
                                                 emitted, received, emission_time, 1e-14, 1e-14, context),
                                StatusCode::SUCCESS);
            for (double component : received) {
                BOOST_CHECK_EQUAL(component, 0.);
            }
            BOOST_REQUIRE_EQUAL(metric.initializePhoton(received, arrival_time, alpha, beta, 20., 400., 0.9, std::sin(0.9)),
                                StatusCode::SUCCESS);
            for (const auto &k : {emitted, received}) {
                BOOST_CHECK_SMALL(metric.dotProduct4D(k, 1., k[5], k[6], k[7], 1., k[5], k[6], k[7]), 1e-14);
            }
            BOOST_REQUIRE_EQUAL(metric.metricTensor(received, g), StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(lapse_squared[i] / emitted[4] + g(0, 0) / received[4], 1e-14);
            const double projection = radial[i] * y[5] * emitted[5] + angular[i] * (y[6] * emitted[6] + y[7] * emitted[7] / 4.);
            BOOST_CHECK_CLOSE_FRACTION(metric.photonEnergy(y, emitted, TimeSystem::T, TimeSystem::T),
                                       (lapse_squared[i] - projection) / (y[4] * emitted[4]), 1e-13);
        }
    }
    y[5] = 0.9;
    BOOST_CHECK_NE(first.normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
    y[1] = 0.;
    BOOST_CHECK_EQUAL(first.normalizeTimelikeGeodesic(y), StatusCode::DOMAIN_ERROR);
    BOOST_CHECK_EQUAL(first.normalizeNullGeodesic(y), StatusCode::DOMAIN_ERROR);
    y[1] = 10.;
    for (double rate : {0., -1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        BOOST_CHECK_EQUAL(first.normalizeNullGeodesic(y, rate), StatusCode::DOMAIN_ERROR);
    }
    y[5] = y[6] = y[7] = 0.;
    BOOST_CHECK_EQUAL(first.normalizeNullGeodesic(y), StatusCode::DOMAIN_ERROR);
    y[5] = std::numeric_limits<double>::quiet_NaN();
    BOOST_CHECK_EQUAL(first.normalizeNullGeodesic(y), StatusCode::DOMAIN_ERROR);
}

BOOST_AUTO_TEST_CASE(TestProperTimeAlongOrbit) {
    const PostNewtonian<double> newtonian(0), first(1), second(3), third(11);
    const PostNewtonian<double> second_only(2), third_only(8);
    const PN1<double> disabled(0.), scaled(0.35), full(1.);
    const Metric<double> *metrics[] = {&newtonian,  &first,    &second, &third, &second_only,
                                       &third_only, &disabled, &scaled, &full};
    for (const auto *metric : metrics) {
        BOOST_TEST_CONTEXT(metric->name()) {
            State y;
            y.clear();
            y[1] = 24.;
            y[2] = 0.9;
            y[5] = 0.04;
            y[6] = 0.003;
            y[7] = -0.006;
            BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
            System system;
            BOOST_REQUIRE_EQUAL(metric->getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::LAGRANGIAN),
                                StatusCode::SUCCESS);
            // integrate d(ln q)/du = -2 C(u) analytically, then integrate q over time with Simpson's rule.
            const bool has_second_order = metric == &second || metric == &third || metric == &second_only;
            const double u0 = 1. / y[1], q0 = y[4];
            boost::numeric::odeint::runge_kutta4<State> stepper;
            constexpr double H = 0.125;
            constexpr int STEPS = 640;
            double sum = q0;
            for (int i = 1; i <= STEPS; ++i) {
                stepper.do_step(system, y, (i - 1) * H, H);
                const double u = 1. / y[1];
                const double correction = has_second_order ? (power3(u0) - power3(u)) / 3. : 0.;
                const double q = q0 * std::exp(2. * (u0 - u + correction));
                BOOST_CHECK_SMALL(y[4] - q, 1e-12);
                sum += (i == STEPS ? 1. : (i % 2 ? 4. : 2.)) * q;
            }
            BOOST_CHECK_SMALL(y[0] - H * sum / 3., 1e-10);
            BOOST_CHECK_LT(y[0], H * STEPS);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestPN1PolarClockRate) {
    const PostNewtonian<double> first(1);
    State y;
    y.clear();
    y[1] = 20.;
    y[5] = -0.04;
    y[6] = 0.005;
    BOOST_REQUIRE_EQUAL(first.normalizeTimelikeGeodesic(y), StatusCode::SUCCESS);
    for (double scale : {0., 0.35, 1.}) {
        const PN1<double> metric(scale);
        System system;
        BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::LAGRANGIAN),
                            StatusCode::SUCCESS);
        State derivative;
        system(y, derivative, 0.);
        BOOST_CHECK_SMALL(derivative[7], 1e-15);
        BOOST_CHECK_SMALL(derivative[5] - (-0.002 + scale * 0.000487), 1e-15);
        BOOST_CHECK_SMALL(derivative[4] / y[4] + 0.0002, 1e-15);
    }
}
