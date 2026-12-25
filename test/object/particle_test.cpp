/**
 * @file
 * @brief Tests of particle motion, radial cutoffs and photon intersections with stars.
 */

#define BOOST_TEST_MODULE particle_test

#include <cmath>
#include <numbers>

#include <boost/test/included/unit_test.hpp>

#include "metric/kerr.hpp"
#include "metric/post_newtonian.hpp"
#include "metric/schwarzschild.hpp"
#include "object/particle.hpp"

using namespace sbody;

BOOST_AUTO_TEST_CASE(TestUnsupportedParticleMotion) {
    const PostNewtonian<double> metric(3);
    Particle<double> particle(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12, false);
    BOOST_REQUIRE_EQUAL(particle.initializeKeplerian(10., 0.1, 0., 0., 0., 0.), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(particle.initializeConical(10., 1., 0., 0., 0., false), StatusCode::NOT_IMPLEMENTED);
    double t = 0., h = 0.01;
    BOOST_CHECK_EQUAL(particle.integratorApply(t, 1., h, 0.), StatusCode::NOT_IMPLEMENTED);
    BOOST_CHECK_EQUAL(particle.integratorApplyStep(t, h), StatusCode::NOT_IMPLEMENTED);
    BOOST_CHECK_EQUAL(t, 0.);

    Particle<double> hamiltonian(metric, TimeSystem::T, DynamicalSystem::HAMILTONIAN, 1e-12, 1e-12, false);
    BOOST_CHECK_EQUAL(hamiltonian.initializeKeplerianHarmonic(10., 0.1, 0., 0., 0., 0., 0., 0.), StatusCode::NOT_IMPLEMENTED);
}

BOOST_AUTO_TEST_CASE(TestParticleCutoffRadius) {
    const Schwarzschild<double> metric;
    constexpr double CUTOFF_RADIUS = 3.;
    for (double direction : {1., -1.}) {
        Particle<double> particle(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12);
        BOOST_REQUIRE_EQUAL(particle.initializeGeodesic(5., 0., 0., 0., -0.2 * direction, 0., 0., 0.), StatusCode::SUCCESS);
        boost::numeric::ublas::bounded_vector<double, 8> initial;
        particle.position(initial);
        const double end = direction * 12.;
        double t = 0., h = 0.1;
        BOOST_CHECK_EQUAL(particle.integratorApply(t, end, h, CUTOFF_RADIUS, 0), StatusCode::MAX_ITERATIONS_EXCEEDED);
        BOOST_REQUIRE_EQUAL(particle.integratorApply(t, end, h, CUTOFF_RADIUS), StatusCode::FALL_INTO_BLACK_HOLE);
        BOOST_CHECK_GT(direction * t, 0.);
        BOOST_CHECK_LT(direction * t, direction * end);
        BOOST_CHECK_LT(particle.position(1), CUTOFF_RADIUS);
        BOOST_CHECK_GT(particle.position(1), 2.);
        const double stopped_at = t;
        const double stopped_radius = particle.position(1);
        BOOST_CHECK_EQUAL(particle.integratorApply(t, end, h, CUTOFF_RADIUS), StatusCode::FALL_INTO_BLACK_HOLE);
        BOOST_CHECK_EQUAL(t, stopped_at);

        particle.setPosition(initial);
        for (std::size_t i = 0; i < initial.size(); ++i) {
            BOOST_CHECK_EQUAL(particle.position(i), initial[i]);
        }
        t = 0.;
        h = 0.1;
        BOOST_REQUIRE_EQUAL(particle.integratorApply(t, end, h, 0.), StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(t, end);
        BOOST_CHECK_LT(particle.position(1), stopped_radius);
    }
}

BOOST_AUTO_TEST_CASE(TestCircularTimeSystems) {
    const Schwarzschild<double> metric;
    constexpr double R = 8., PHI = 0.3, DURATION = 5.;
    for (bool fixed : {false, true}) {
        for (double ratio : {1., -0.75}) {
            Particle<double> coordinate(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-13, 1e-13, fixed);
            Particle<double> proper(metric, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, 1e-13, 1e-13, fixed);
            BOOST_REQUIRE_EQUAL(coordinate.initializeCircular(R, PHI, ratio), StatusCode::SUCCESS);
            BOOST_REQUIRE_EQUAL(proper.initializeCircular(R, PHI, ratio), StatusCode::SUCCESS);
            const double omega = fixed ? 0. : ratio / std::pow(R, 1.5);
            const double rate = std::sqrt(1. - 2. / R - R * R * omega * omega);
            BOOST_CHECK_CLOSE_FRACTION(coordinate.position(4), rate, 1e-13);
            BOOST_CHECK_CLOSE_FRACTION(coordinate.position(7), omega, 1e-13);
            BOOST_CHECK_CLOSE_FRACTION(proper.position(4), 1. / rate, 1e-13);
            BOOST_CHECK_CLOSE_FRACTION(proper.position(7), omega / rate, 1e-13);
            for (int i : {5, 6}) {
                BOOST_CHECK_EQUAL(proper.position(i), 0.);
            }
            if (!fixed) {
                double t = 0., tau = 0., h = 0.1, h_tau = h * rate;
                BOOST_REQUIRE_EQUAL(coordinate.integratorApply(t, DURATION, h, 0.), StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(proper.integratorApply(tau, DURATION * rate, h_tau, 0.), StatusCode::SUCCESS);
                BOOST_CHECK_CLOSE_FRACTION(coordinate.position(0UL), tau, 1e-13);
                BOOST_CHECK_CLOSE_FRACTION(proper.position(0UL), t, 1e-13);
                BOOST_CHECK_CLOSE_FRACTION(proper.position(3), PHI + DURATION * omega, 1e-13);
                for (int i : {1, 2, 3}) {
                    BOOST_CHECK_CLOSE_FRACTION(proper.position(i), coordinate.position(i), 1e-13);
                }
            }
        }
    }
    Particle<double> proper(metric, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, 1e-13, 1e-13);
    BOOST_CHECK_EQUAL(proper.initializeCircular(R, PHI, 4.), StatusCode::DOMAIN_ERROR);
}

BOOST_AUTO_TEST_CASE(TestKerrCircularProperTime) {
    const Kerr<double> metric(0.7);
    Particle<double> coordinate(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-13, 1e-13);
    Particle<double> proper(metric, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, 1e-13, 1e-13);
    for (double ratio : {1., -0.75}) {
        BOOST_REQUIRE_EQUAL(coordinate.initializeCircular(8., 0.3, ratio), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(proper.initializeCircular(8., 0.3, ratio), StatusCode::SUCCESS);
        const double rate = coordinate.position(4);
        BOOST_CHECK_CLOSE_FRACTION(proper.position(4), 1. / rate, 1e-13);
        BOOST_CHECK_CLOSE_FRACTION(proper.position(7), coordinate.position(7) / rate, 1e-13);
        double t = 0., tau = 0., h = 0.1, h_tau = h * rate;
        BOOST_REQUIRE_EQUAL(coordinate.integratorApply(t, 5., h, 0.), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(proper.integratorApply(tau, 5. * rate, h_tau, 0.), StatusCode::SUCCESS);
        BOOST_CHECK_CLOSE_FRACTION(proper.position(0UL), t, 1e-13);
        BOOST_CHECK_CLOSE_FRACTION(coordinate.position(0UL), tau, 1e-13);
        for (int i : {1, 2, 3}) {
            BOOST_CHECK_CLOSE_FRACTION(proper.position(i), coordinate.position(i), 1e-13);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestDistanceSquareFoldedTheta) {
    const Schwarzschild<double> metric;
    constexpr double PI = std::numbers::pi;
    boost::numeric::ublas::bounded_vector<double, 8> x;
    x.clear();
    x[1] = 10.;
    auto y = x;
    x[2] = PI / 2. - 0.02;
    y[0] = 1.;
    for (double theta : {PI / 2. + 0.02, -PI / 2. + 0.02}) {
        y[2] = theta;
        BOOST_CHECK_SMALL(metric.distanceSquare(x, y, false) - 0.16, 1e-13);
        BOOST_CHECK_SMALL(metric.distanceSquare(y, x, false) - 0.16, 1e-13);
        BOOST_CHECK_SMALL(metric.distanceSquare(x, y, true) + 0.64, 1e-13);
    }
    x[2] = 0.;
    y[2] = -0.;
    BOOST_CHECK_CLOSE_FRACTION(metric.distanceSquare(x, y, false), power2(10. * PI), 1e-13);
    x[2] = PI;
    BOOST_CHECK_EQUAL(metric.distanceSquare(x, y, false), 0.);
    x[2] = -1e-18;
    BOOST_CHECK_CLOSE_FRACTION(metric.distanceSquare(x, y, false), 1e-34, 1e-13);
}

BOOST_AUTO_TEST_CASE(TestStarHitFoldedTheta) {
    const Schwarzschild<double> metric;
    Star<double> star(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12, 0.5, true);
    BOOST_REQUIRE_EQUAL(star.initializeCircular(10., 0., 0.), StatusCode::SUCCESS);
    boost::numeric::ublas::bounded_vector<double, 8> current;
    star.position(current);
    auto last = current;
    current[2] -= 0.1;
    last[2] = mapTheta(last[2] + 0.1);
    BOOST_CHECK(star.hit(current, last));
    BOOST_CHECK(star.hit(last, current));

    // A segment crossing the equator never passes through the north pole.
    BOOST_REQUIRE_EQUAL(star.initializeConical(10., 0.1, 0., 0., 0., false), StatusCode::SUCCESS);
    BOOST_CHECK(!star.hit(current, last));
    BOOST_CHECK(!star.hit(last, current));

    BOOST_REQUIRE_EQUAL(star.initializeConical(10., std::numbers::pi, 0., 0., 0., false), StatusCode::SUCCESS);
    current[2] = last[2] = -0.;
    current[1] = 9.;
    last[1] = 11.;
    BOOST_CHECK(star.hit(current, last));
    BOOST_CHECK(star.hit(last, current));
    last[1] = current[1] = 10.;
    BOOST_CHECK(star.hit(current, last));
}

BOOST_AUTO_TEST_CASE(TestStarHitUsesSpatialCoordinates) {
    const Schwarzschild<double> metric;
    Star<double> star(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12, 0.5, true);
    BOOST_REQUIRE_EQUAL(star.initializeCircular(10., 0., 0.), StatusCode::SUCCESS);
    boost::numeric::ublas::bounded_vector<double, 8> center;
    star.position(center);

    auto current = center, last = center;
    for (double affine : {0., 100.}) {
        current[0] = affine;
        last[0] = -2. * affine;
        current[1] = 12.;
        last[1] = 13.;
        BOOST_CHECK(!star.hit(current, last));
        current[1] = 10.25;
        BOOST_CHECK(star.hit(current, last));
        BOOST_CHECK(star.hit(last, current));
        current[1] = 9.;
        last[1] = 11.;
        BOOST_CHECK(star.hit(current, last));
    }
}

BOOST_AUTO_TEST_CASE(TestStarHitClosestPoint) {
    const Schwarzschild<double> metric;
    Star<double> star(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12, 0.5, true);
    BOOST_REQUIRE_EQUAL(star.initializeCircular(10., 0., 0.), StatusCode::SUCCESS);
    boost::numeric::ublas::bounded_vector<double, 8> center;
    star.position(center);
    auto current = center, last = center;
    BOOST_CHECK(star.hit(current, current));
    current[1] = 11.;
    BOOST_CHECK(!star.hit(current, current));

    // The tangent segment stays at a transverse distance of 10 * 0.05 in the center's metric.
    last[1] = 9.;
    current[3] = last[3] = 0.05;
    BOOST_CHECK(star.hit(current, last));
    current[3] = last[3] = 0.051;
    BOOST_CHECK(!star.hit(current, last));

    // Both endpoints are outside. At closest approach only the polar displacement remains.
    current[1] = last[1] = center[1];
    current[3] = -0.1;
    last[3] = 0.1;
    for (double offset : {0.04, 0.1}) {
        current[2] = last[2] = center[2] + offset;
        BOOST_CHECK_EQUAL(star.hit(current, last), offset < 0.05);
        BOOST_CHECK_EQUAL(star.hit(last, current), offset < 0.05);
    }

    current[2] = last[2] = center[2];
    current[3] = 2. * std::numbers::pi - 0.1;
    BOOST_CHECK(star.hit(current, last));
    current[3] = std::numbers::pi - 0.1;
    last[3] = -std::numbers::pi + 0.1;
    BOOST_CHECK(!star.hit(current, last));
}
