/**
 * @file
 * @brief Comparison of hotspot arrival-time matching methods in Kerr spacetime.
 */

#define BOOST_TEST_MODULE hotspot_arrival_test

#include <array>
#include <cmath>
#include <print>

#include <boost/math/constants/constants.hpp>
#include <boost/test/included/unit_test.hpp>

#include "hotspot_arrival.hpp"
#include "metric/kerr.hpp"
#include "units.hpp"

using namespace sbody;
using namespace sbody::test;

namespace {
// Paper I HS0527, phase 2, row 786376. The second epoch is close to superior conjunction.
constexpr std::array<double, 8> TARGETS{0.8993844 * 60., 210.7516104,  410.1586254,  690.7825338,
                                        1250.879313,     1495.5367218, 1903.5281316, 2419.7360058};

template <typename T>
ArrivalRun<T> matchHS0527(ArrivalMethod method, T tolerance) {
    const Unit<T> unit(4.15e6);
    const Kerr<T> metric(0.13203811989264103);
    const InfraContext context(LogLevel::OFF);
    const T distance = 8180. * unit.pc;
    const T degree = boost::math::constants::degree<T>();
    const T inclination = 88.67610530894486 * degree, rotation = 368.9590640606656 * degree;
    const View<T> view(metric, distance, inclination, rotation);
    // Tighten only the independent reference orbit. Trial solvers use the Paper I tolerances.
    const T accuracy = method == ArrivalMethod::BISECTION ? 1.e-14 : 1.e-11;
    Particle<T> orbit(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, accuracy, accuracy);
    BOOST_REQUIRE_EQUAL(orbit.initializeGeodesic(0.06514628443306511 * distance * mas<T>(), 84.021375828311 * degree,
                                                 419.32084624545195 * degree, 508.67426088192286 * degree, -0.7665894257052772,
                                                 0.3472578404681839, inclination, rotation),
                        StatusCode::SUCCESS);
    return traceArrivalTimes(orbit, view, unit.s, TARGETS, method, tolerance, context);
}
} // namespace

BOOST_AUTO_TEST_CASE(TestKerrArrivalTimeMatching) {
    // Retain the measured nine-stage result for this epoch, including its extrapolation error.
    constexpr double LEGACY_TIME = 274.7943759485586, LEGACY_ALPHA = 4.404520994803544, LEGACY_BETA = 4.726712890690366;
    constexpr std::size_t LEGACY_TRACES = 1 + 9 * TARGETS.size();
    // Near conjunction the arrival residual is amplified in emission time. Keep the reference error below 1 ns.
    constexpr long double REFERENCE_ARRIVAL_TOLERANCE = 1.e-10L;
    const auto reference = matchHS0527(ArrivalMethod::BISECTION, REFERENCE_ARRIVAL_TOLERANCE);
    BOOST_REQUIRE_EQUAL(reference.status_, StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(reference.samples_.size(), TARGETS.size());
    const auto &second = reference.samples_[1];
    std::println("Nine stages (fixture): {} traces, epoch 2 errors {:.6g} s and {:.6g} M", LEGACY_TRACES,
                 std::abs(second.time_ - LEGACY_TIME), std::hypot(second.alpha_ - LEGACY_ALPHA, second.beta_ - LEGACY_BETA));
    for (const auto method : {ArrivalMethod::NEWTON, ArrivalMethod::NEWTON_INTERPOLATION}) {
        const bool interpolate = method == ArrivalMethod::NEWTON_INTERPOLATION;
        // Compare a 0.5 ms arrival residual to a 10 ms emission-time bracket.
        const auto result = matchHS0527(method, interpolate ? 0.01 : 0.0005);
        BOOST_REQUIRE_EQUAL(result.status_, StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(result.samples_.size(), TARGETS.size());
        BOOST_CHECK_LT(result.traces_, LEGACY_TRACES);
        // Allow at least three times the peak errors measured across the eight HS0527 epochs.
        const long double max_time_error = interpolate ? 2.e-6L : 1.e-3L;   // seconds
        const long double max_screen_error = interpolate ? 1.e-6L : 3.e-5L; // M
        for (std::size_t i = 0; i < TARGETS.size(); ++i) {
            const auto &sample = result.samples_[i];
            const auto &expected = reference.samples_[i];
            const auto time_error = std::abs(sample.time_ - expected.time_);
            const auto screen_error = std::hypot(sample.alpha_ - expected.alpha_, sample.beta_ - expected.beta_);
            BOOST_CHECK_SMALL(time_error, max_time_error);
            BOOST_CHECK_SMALL(screen_error, max_screen_error);
            if (i == 1) {
                std::println("{}: {} traces, epoch 2 errors {:.6g} s and {:.6g} M",
                             interpolate ? "Newton with interpolation" : "Newton", result.traces_, time_error, screen_error);
            }
        }
    }
}
