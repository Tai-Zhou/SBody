/**
 * @file view_test.cpp
 * @author Tai Zhou
 * @brief Cross-check Schwarzschild/Kerr fastTrace against the numerical View::traceToPlane path
 * @version 0.1
 * @date 2026-10-21
 *
 * @copyright Copyright (c) 2026
 *
 */

#define BOOST_TEST_MODULE view_test

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <boost/test/included/unit_test.hpp>

#include "metric/kerr.hpp"
#include "metric/post_newtonian.hpp"
#include "metric/schwarzschild.hpp"
#include "view/view.hpp"

using namespace sbody;

namespace {

namespace ublas = boost::numeric::ublas;

using State = ublas::bounded_vector<double, 8>;

constexpr double R_OBSERVER = 1e5;
constexpr double THETA_OBSERVER = std::acos(-1.) / 2.;
constexpr double ABSOLUTE_ACCURACY = 1e-14;
constexpr double RELATIVE_ACCURACY = 1e-14;
constexpr double SCREEN_TOLERANCE = 2e-7;
constexpr double PHOTON_TOLERANCE = 1e-7;

struct TraceCase {
    const char *name;
    double radius;
    double theta;
    double phi;
    bool check_schwarzschild_branch;
    bool impact_above_critical;
    bool wrapped;
};

const TraceCase DIRECT_CASES[] = {
    {"direct high impact", 10., 1., 0.05, true, true, false},
    {"direct low impact", 8., 1.1, 0.5, true, false, false},
    {"critical impact below", 8., 1.1, 0.5294, true, false, false},
    {"critical impact above", 8., 1.1, 0.5298, true, true, false},
    {"wrapped high impact", 8., 1.4, 2.5, true, true, true},
    {"near photon sphere", 4., std::acos(-1.) / 2., 0.8, true, false, false},
};

const TraceCase KERR_CASES[] = {
    {"direct high impact", 10., 1., 0.05, false, false, false},
    {"inclined", 8., 1.1, 0.5298, false, false, false},
    {"wrapped", 8., 1.4, 2.5, false, false, false},
    {"near photon sphere", 4., 1.2, 0.8, false, false, false},
};

State makeTarget(const TraceCase &trace_case) {
    State target;
    target.clear();
    target[1] = trace_case.radius;
    target[2] = trace_case.theta;
    target[3] = trace_case.phi;
    target[4] = std::sqrt(1. - 2. / trace_case.radius);
    return target;
}

class IntegrationOnlySchwarzschild final : public Schwarzschild<double> {
  public:
    int fastTrace(double, double, double, double, double, double, double, const State &, double &, double &, State &, double &,
                  double, double, const InfraContext &) const override {
        return StatusCode::FAILURE;
    }
};

class IntegrationOnlyKerr final : public Kerr<double> {
  public:
    explicit IntegrationOnlyKerr(double spin) : Kerr<double>(spin) {}
    int fastTrace(double, double, double, double, double, double, double, const State &, double &, double &, State &, double &,
                  double, double, const InfraContext &) const override {
        return StatusCode::FAILURE;
    }
};

template <typename MetricType>
void checkNumericalPhoton(const MetricType &metric, const TraceCase &trace_case, bool compare_affine = true) {
    const State target = makeTarget(trace_case);
    const double sin_theta_object = std::sin(target[2]), cos_theta_object = std::cos(target[2]);
    const double sin_phi_object = std::sin(target[3]), cos_phi_object = std::cos(target[3]);

    double alpha = 0., beta = 0., photon_time = 0.;
    State photon;
    InfraContext context(LogLevel::OFF);
    // [RYT-04] include/metric/schwarzschild.hpp: Schwarzschild::fastTrace
    // [RYT-08] include/metric/kerr.hpp: Kerr::fastTrace
    BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, THETA_OBSERVER, std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER),
                                         target[1], target[2], target[3], target, alpha, beta, photon, photon_time,
                                         ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                        StatusCode::SUCCESS);
    if (trace_case.check_schwarzschild_branch) {
        const double impact_parameter = std::hypot(alpha, beta);
        const double critical_impact_parameter = std::sqrt(27.);
        if (trace_case.impact_above_critical) {
            BOOST_CHECK_GT(impact_parameter, critical_impact_parameter);
        } else {
            BOOST_CHECK_LT(impact_parameter, critical_impact_parameter);
        }
        if (trace_case.wrapped) {
            BOOST_CHECK_LT(photon[5], 0.);
        } else {
            BOOST_CHECK_GT(photon[5], 0.);
        }
    }

    double numerical_photon_time = 0.;
    TraceParameters<double> parameters(metric, numerical_photon_time, R_OBSERVER, R_OBSERVER * R_OBSERVER, THETA_OBSERVER,
                                       std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER), target[1], sin_theta_object,
                                       cos_theta_object, sin_phi_object, cos_phi_object, -2e4, ABSOLUTE_ACCURACY,
                                       RELATIVE_ACCURACY);
    ublas::bounded_vector<double, 2> alpha_beta, residual;
    alpha_beta[0] = alpha;
    alpha_beta[1] = beta;
    // [RYT-03] include/view/view.hpp: View::traceToPlane
    BOOST_REQUIRE_EQUAL(View<double>::traceToPlane(alpha_beta, residual, parameters), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(residual[0], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(residual[1], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(numerical_photon_time - photon_time, PHOTON_TOLERANCE);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    // Kerr::fastTrace uses its own affine-parameter origin in slot 0.
    for (int index = compare_affine ? 0 : 1; index < 8; ++index) {
        BOOST_TEST_CONTEXT("photon slot " << index)
        BOOST_CHECK_SMALL(parameters.photon_hit_[index] - photon[index], PHOTON_TOLERANCE);
    }
}

template <typename ReferenceMetric, typename NumericalMetric>
void checkFallback(const ReferenceMetric &metric, const NumericalMetric &numerical_metric, const TraceCase &trace_case) {
    State target = makeTarget(trace_case);
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
    InfraContext context(LogLevel::OFF);

    View<double> fast_view(metric, R_OBSERVER, THETA_OBSERVER, 0.);
    ublas::bounded_vector<double, 5> fast_record;
    BOOST_REQUIRE_EQUAL(
        fast_view.trace(target, TimeSystem::T, fast_record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, false, context),
        StatusCode::SUCCESS);
    View<double> view(numerical_metric, R_OBSERVER, THETA_OBSERVER, 0.);
    ublas::bounded_vector<double, 5> record;
    BOOST_REQUIRE_EQUAL(view.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, false, context),
                        StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(record[0] - fast_record[0], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(record[1] - fast_record[1], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(record[2] - fast_record[2], PHOTON_TOLERANCE);
    BOOST_CHECK_SMALL(record[3] - fast_record[3], PHOTON_TOLERANCE);
    State observer{};
    observer[1] = R_OBSERVER;
    observer[2] = THETA_OBSERVER;
    ublas::bounded_matrix<double, 4, 4> emitter_metric, observer_metric;
    BOOST_REQUIRE_EQUAL(metric.metricTensor(target, emitter_metric), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(metric.metricTensor(observer, observer_metric), StatusCode::SUCCESS);
    const double expected_factor = std::sqrt(emitter_metric(0, 0) / observer_metric(0, 0));
    BOOST_CHECK_CLOSE_FRACTION(fast_record[2], expected_factor, 1e-12);
    // The numerical ray reaches the emitter within the trace solver's spatial tolerance.
    BOOST_CHECK_CLOSE_FRACTION(record[2], expected_factor, PHOTON_TOLERANCE);
}

} // namespace

BOOST_AUTO_TEST_CASE(TestPostNewtonianFrequencyShiftAtFiniteObserverRadius) {
    PostNewtonian<double> metric(1);
    const double observer_radius = 20.;
    const State target = makeTarget({"static emitter", 10., 1., 0.5, false, false, false});
    const double expected = std::sqrt((1. - 2. / target[1]) / (1. - 2. / observer_radius));
    View<double> view(metric, observer_radius, THETA_OBSERVER, 0.);
    const InfraContext context(LogLevel::OFF);
    ublas::bounded_vector<double, 5> record;
    BOOST_REQUIRE_EQUAL(view.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
                        StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(record[2], expected, 1e-12);

    State emitted_photon;
    double alpha, beta, photon_time;
    BOOST_REQUIRE_EQUAL(metric.fastTrace(observer_radius, THETA_OBSERVER, std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER),
                                         target[1], target[2], target[3], target, alpha, beta, emitted_photon, photon_time,
                                         ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                        StatusCode::SUCCESS);

    const double observer_speed = 0.15;
    const double observer_lapse_squared = 1. - 2. / observer_radius;
    const double polar_direction = beta / std::hypot(observer_radius, alpha, beta);
    const double observer_shift = (1. - observer_speed * polar_direction / std::sqrt(observer_lapse_squared)) *
                                  std::sqrt(observer_lapse_squared / (observer_lapse_squared - power2(observer_speed)));
    View<double> moving_view(metric, observer_radius, THETA_OBSERVER, 0., 0., observer_speed);
    BOOST_REQUIRE_EQUAL(
        moving_view.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
        StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(record[2], expected * observer_shift, 1e-12);

    const double emitted_energy = metric.photonEnergy(target, emitted_photon, TimeSystem::T, TimeSystem::T);
    emitted_photon[4] = 2.;
    BOOST_CHECK_EQUAL(metric.photonEnergy(target, emitted_photon, TimeSystem::T, TimeSystem::T), emitted_energy);
}

BOOST_AUTO_TEST_CASE(TestTraceToPlaneAtFastTraceSolution) {
    const Schwarzschild<double> metric;
    for (const TraceCase &trace_case : DIRECT_CASES) {
        BOOST_TEST_MESSAGE(trace_case.name);
        checkNumericalPhoton(metric, trace_case);
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildAntipodalEmissionFollowsMotion) {
    constexpr double PI = std::numbers::pi;
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    const double observed_energy = std::sqrt(1. - 2. / R_OBSERVER);
    for (double theta_observer : {0., 0.7, PI}) {
        const bool axial = theta_observer == 0. || theta_observer == PI;
        const double theta_target = PI - theta_observer;
        const double sin_theta_observer = axial ? 0. : std::sin(theta_observer);
        View<double> view(metric, R_OBSERVER, theta_observer, 0.);
        State target = makeTarget({"antipodal", 8., theta_target, PI, false, false, false});
        for (double direction : {1., -1.}) {
            const double polar_velocity = direction * 0.015;
            const double azimuthal_velocity = axial ? 0. : direction * 0.03;
            const double transverse_speed = std::hypot(polar_velocity, azimuthal_velocity);
            target[6] = polar_velocity;
            target[7] = axial ? 0. : azimuthal_velocity / std::sin(theta_target);
            BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);

            double alpha, beta, photon_time;
            State photon;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, theta_observer, sin_theta_observer, std::cos(theta_observer),
                                                 target[1], target[2], target[3], target, alpha, beta, photon, photon_time,
                                                 ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                                StatusCode::SUCCESS);
            const double impact = std::hypot(alpha, beta);
            BOOST_CHECK_CLOSE_FRACTION(impact, 7.228481905356, 1e-10);
            BOOST_CHECK_SMALL(alpha / impact + azimuthal_velocity / transverse_speed, 1e-12);
            BOOST_CHECK_SMALL(beta / impact + polar_velocity / transverse_speed, 1e-12);
            BOOST_CHECK_GT(photon[6] * target[6], 0.);
            BOOST_CHECK_SMALL(photon[6] * target[7] - photon[7] * target[6], 1e-14);
            if (axial) {
                BOOST_CHECK_EQUAL(photon[7], 0.);
            }
            BOOST_CHECK_SMALL(
                metric.dotProduct4D(photon, 1., photon[5], photon[6], photon[7], 1., photon[5], photon[6], photon[7]), 1e-12);

            ublas::bounded_vector<double, 5> record;
            BOOST_REQUIRE_EQUAL(
                view.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
                StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(record[0] - alpha, 1e-12);
            BOOST_CHECK_SMALL(record[1] - beta, 1e-12);
            BOOST_CHECK_SMALL(record[3] - photon_time, 1e-12);
            const double emitted_energy = metric.photonEnergy(target, photon, TimeSystem::T, TimeSystem::T);
            BOOST_CHECK_CLOSE_FRACTION(record[2], observed_energy / emitted_energy, 1e-12);
            photon[6] = -photon[6];
            photon[7] = -photon[7];
            BOOST_CHECK_LT(emitted_energy, metric.photonEnergy(target, photon, TimeSystem::T, TimeSystem::T));
        }
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildPolarEmissionEnergy) {
    constexpr double PI = std::numbers::pi;
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    const double f_observer = 1. - 2. / R_OBSERVER;
    const auto to_tau = [](State state) {
        const double rate = state[4];
        state[4] = 1. / rate;
        for (int i = 5; i < 8; ++i) {
            state[i] /= rate;
        }
        return state;
    };

    for (double pole : {0., PI}) {
        const double theta_observer = pole == 0. ? 0.7 : 2.4;
        const double adjacent_pole = pole == 0. ? PI * std::numeric_limits<double>::epsilon() : std::nextafter(PI, 0.);
        const double near_pole = pole == 0. ? 1e-8 : PI - 1e-8;
        View<double> view(metric, R_OBSERVER, theta_observer, 0.);
        for (double theta : {pole, adjacent_pole, near_pole}) {
            State target = makeTarget({"polar emitter", 8., theta, PI / 2., false, false, false});
            target[6] = 0.04;
            BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
            // In the polar limit the emitter moves along y and the ray lies in the x-z plane.
            const double expected_energy = f_observer / target[4];
            const double tolerance = theta == pole ? 1e-12 : 1e-8;
            double alpha, beta, photon_time;
            State photon;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, theta_observer, std::sin(theta_observer), std::cos(theta_observer),
                                                 target[1], target[2], target[3], target, alpha, beta, photon, photon_time,
                                                 ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                                StatusCode::SUCCESS);
            if (theta == pole) {
                BOOST_CHECK_EQUAL(alpha, 0.);
                BOOST_CHECK_EQUAL(photon[3], 0.);
            }
            const State target_tau = to_tau(target), photon_tau = to_tau(photon);
            for (TimeSystem object_time : {TimeSystem::T, TimeSystem::TAU}) {
                const State &object = object_time == TimeSystem::T ? target : target_tau;
                for (TimeSystem photon_time_system : {TimeSystem::T, TimeSystem::TAU}) {
                    const State &ray = photon_time_system == TimeSystem::T ? photon : photon_tau;
                    BOOST_CHECK_CLOSE_FRACTION(metric.photonEnergy(object, ray, object_time, photon_time_system),
                                               expected_energy, tolerance);
                }
                ublas::bounded_vector<double, 5> record;
                BOOST_REQUIRE_EQUAL(
                    view.trace(object, object_time, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
                    StatusCode::SUCCESS);
                BOOST_CHECK_CLOSE_FRACTION(record[2], std::sqrt(f_observer) / expected_energy, tolerance);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildPolarObserverEnergyWithOffsetPhoton) {
    const Schwarzschild<double> metric;
    constexpr double RADIUS = 20.;
    for (double pole : {0., std::numbers::pi}) {
        State observer;
        observer.clear();
        observer[1] = RADIUS;
        observer[2] = pole;
        observer[6] = 0.3 / RADIUS;
        BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(observer), StatusCode::SUCCESS);

        State photon;
        double photon_time;
        BOOST_REQUIRE_EQUAL(metric.initializePhoton(photon, photon_time, 5., 0., RADIUS, RADIUS * RADIUS, pole, std::sin(pole)),
                            StatusCode::SUCCESS);
        BOOST_REQUIRE_NE(photon[2], observer[2]);
        // At both poles the observer moves along x and the ray's transverse motion is along y.
        const double expected_energy = (1. - 2. / RADIUS) / observer[4];
        BOOST_CHECK_CLOSE_FRACTION(metric.photonEnergy(observer, photon, TimeSystem::T, TimeSystem::T), expected_energy, 1e-12);
    }
}

BOOST_AUTO_TEST_CASE(TestPolarObserverFrequencyShift) {
    constexpr double RADIUS = 20.;
    constexpr double TRANSVERSE_SPEED = 0.3;
    constexpr double PI = std::numbers::pi;
    const double f_observer = 1. - 2. / RADIUS;
    const double perpendicular_shift = std::sqrt(f_observer / (f_observer - TRANSVERSE_SPEED * TRANSVERSE_SPEED));
    const Schwarzschild<double> schwarzschild;
    const PostNewtonian<double> post_newtonian(1);
    const Metric<double> *metrics[] = {&schwarzschild, &post_newtonian};
    const InfraContext context(LogLevel::OFF);

    for (const Metric<double> *metric : metrics) {
        for (double theta : {0., 1e-18, PI}) {
            BOOST_TEST_CONTEXT(metric->name() << " theta=" << theta) {
                const double target_theta = theta < PI / 2. ? 0.7 : PI - 0.7;
                State target = makeTarget({"polar observer", 8., target_theta, PI / 2., false, false, false});
                BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
                const View<double> resting(*metric, RADIUS, theta, 0.);
                const View<double> moving(*metric, RADIUS, theta, 0., 0., TRANSVERSE_SPEED);
                ublas::bounded_vector<double, 5> static_record, moving_record;
                BOOST_REQUIRE_EQUAL(resting.trace(target, TimeSystem::T, static_record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY,
                                                  false, true, context),
                                    StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(moving.trace(target, TimeSystem::T, moving_record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY,
                                                 false, true, context),
                                    StatusCode::SUCCESS);
                // The observer's transverse velocity is perpendicular to the ray's meridian.
                BOOST_CHECK_CLOSE_FRACTION(moving_record[2] / static_record[2], perpendicular_shift, 1e-12);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestFastTraceFallback) {
    const Schwarzschild<double> metric;
    const IntegrationOnlySchwarzschild numerical_metric;
    for (const TraceCase &trace_case : DIRECT_CASES) {
        BOOST_TEST_MESSAGE(trace_case.name);
        checkFallback(metric, numerical_metric, trace_case);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrTraceToPlaneAtFastTraceSolution) {
    for (double spin : {0.5, 0.9}) {
        const Kerr<double> metric(spin);
        for (const TraceCase &trace_case : KERR_CASES) {
            BOOST_TEST_MESSAGE("spin=" << spin << ", " << trace_case.name);
            checkNumericalPhoton(metric, trace_case, false);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrFastTraceFallback) {
    for (double spin : {0.5, 0.9}) {
        const Kerr<double> metric(spin);
        const IntegrationOnlyKerr numerical_metric(spin);
        for (const TraceCase &trace_case : KERR_CASES) {
            BOOST_TEST_MESSAGE("spin=" << spin << ", " << trace_case.name);
            checkFallback(metric, numerical_metric, trace_case);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrEquatorialFastTrace) {
    constexpr double TARGET_RADIUS = 8.;
    for (double target_phi : {0.5, -0.5, 2.5, -2.5}) {
        const TraceCase trace_case{"equatorial", TARGET_RADIUS, std::acos(-1.) / 2., target_phi, false, false, false};
        for (double spin : {0.5, 0.9}) {
            const Kerr<double> metric(spin);
            const IntegrationOnlyKerr numerical_metric(spin);

            BOOST_TEST_CONTEXT("spin " << spin << ", phi " << target_phi) {
                checkNumericalPhoton(metric, trace_case, false);
                checkFallback(metric, numerical_metric, trace_case);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildPhotonPath) {
    constexpr double OBSERVER_RADIUS = 20.;
    constexpr double OBSERVER_THETA = std::acos(0.5);
    constexpr double TARGET_RADIUS = 6.;
    constexpr double TARGET_PHI = 0.5;
    const Schwarzschild<double> metric;
    View<double> view(metric, OBSERVER_RADIUS, OBSERVER_THETA, 0.);
    State target;
    target.clear();
    target[1] = TARGET_RADIUS;
    target[2] = std::acos(-1.) / 2.;
    target[3] = TARGET_PHI;

    double alpha = 0., beta = 0., photon_time = 0.;
    State target_photon;
    InfraContext context(LogLevel::OFF);
    BOOST_REQUIRE_EQUAL(metric.fastTrace(OBSERVER_RADIUS, OBSERVER_THETA, std::sin(OBSERVER_THETA), std::cos(OBSERVER_THETA),
                                         target[1], target[2], target[3], target, alpha, beta, target_photon, photon_time,
                                         ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                        StatusCode::SUCCESS);

    std::vector<PhotonPathPoint<double>> path;
    BOOST_REQUIRE_EQUAL(view.photonPath(target_photon, -photon_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path),
                        StatusCode::SUCCESS);
    BOOST_REQUIRE_GT(path.size(), 2);
    BOOST_CHECK_SMALL(path.front().coordinate_time_, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(path.back().coordinate_time_, -photon_time, 1e-10);
    BOOST_CHECK_SMALL(path.front().photon_[1] - TARGET_RADIUS, 1e-8);
    BOOST_CHECK_SMALL(phiDifference(path.front().photon_[3] - target[3]), 1e-8);
    BOOST_CHECK_CLOSE_FRACTION(path.front().photon_[4], target_photon[4], 1e-12);
    BOOST_CHECK_SMALL(path.back().photon_[1] - OBSERVER_RADIUS, 1e-8);
    BOOST_CHECK_SMALL(path.back().photon_[2] - OBSERVER_THETA, 1e-8);
    BOOST_CHECK_SMALL(phiDifference(path.back().photon_[3]), 1e-8);
    BOOST_CHECK_CLOSE_FRACTION(path.back().photon_[4], 1., 1e-10);
    for (std::size_t index = 0; index < path.size(); ++index) {
        BOOST_TEST_CONTEXT("path point " << index) {
            BOOST_CHECK_GT(path[index].photon_[1], 2.);
            BOOST_CHECK(std::isfinite(path[index].photon_[4]));
            BOOST_CHECK_NE(path[index].photon_[4], 0.);
            if (index > 0) {
                BOOST_CHECK_GT(path[index].coordinate_time_, path[index - 1].coordinate_time_);
            }
        }
    }
}
