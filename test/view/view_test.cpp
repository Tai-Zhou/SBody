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

    const State plane_photon = parameters.photon_hit_;
    ublas::bounded_vector<double, 3> alpha_beta_time, position_residual;
    alpha_beta_time[0] = alpha;
    alpha_beta_time[1] = beta;
    alpha_beta_time[2] = photon_time;
    BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(alpha_beta_time, position_residual, nullptr, parameters),
                        StatusCode::SUCCESS);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(ublas::norm_inf(position_residual), SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(numerical_photon_time - photon_time, PHOTON_TOLERANCE);
    State endpoint = parameters.photon_hit_;
    BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(endpoint), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(ublas::norm_inf(endpoint - plane_photon), PHOTON_TOLERANCE);

    // Recover the same image from a nearby screen position and an earlier endpoint.
    alpha_beta_time[0] += 0.01;
    alpha_beta_time[1] -= 0.01;
    alpha_beta_time[2] -= 0.1;
    GaussNewtonSolver<double, 3, TraceParameters<double>, NonlinearSystemAnalyticSolver> solver(View<double>::photonAtTime,
                                                                                                parameters, 0b100);
    BOOST_REQUIRE_EQUAL(solver.set(alpha_beta_time), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(solver.solve(1e-9, 32), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(solver.root()[0] - alpha, SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(solver.root()[1] - beta, SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(solver.root()[2] - photon_time, PHOTON_TOLERANCE);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(numerical_photon_time - photon_time, PHOTON_TOLERANCE);
}

template <typename ReferenceMetric, typename NumericalMetric>
void checkFallback(const ReferenceMetric &metric, const NumericalMetric &numerical_metric, const TraceCase &trace_case) {
    State target = makeTarget(trace_case);
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
    InfraContext context(LogLevel::OFF);

    View<double> fast_view(metric, R_OBSERVER, THETA_OBSERVER, 0.);
    ublas::bounded_vector<double, 5> fast_record;
    BOOST_REQUIRE_EQUAL(
        fast_view.trace(target, TimeSystem::T, fast_record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
        StatusCode::SUCCESS);
    View<double> view(numerical_metric, R_OBSERVER, THETA_OBSERVER, 0.);
    State observer{};
    observer[1] = R_OBSERVER;
    observer[2] = THETA_OBSERVER;
    ublas::bounded_matrix<double, 4, 4> emitter_metric, observer_metric;
    BOOST_REQUIRE_EQUAL(metric.metricTensor(target, emitter_metric), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(metric.metricTensor(observer, observer_metric), StatusCode::SUCCESS);
    const double expected_factor = std::sqrt(emitter_metric(0, 0) / observer_metric(0, 0));
    BOOST_CHECK_CLOSE_FRACTION(fast_record[2], expected_factor, 1e-12);
    for (double accuracy : {ABSOLUTE_ACCURACY, 1e-12}) {
        BOOST_TEST_CONTEXT(trace_case.name << ", accuracy=" << accuracy) {
            ublas::bounded_vector<double, 5> record;
            BOOST_REQUIRE_EQUAL(view.trace(target, TimeSystem::T, record, accuracy, accuracy, false, false, context),
                                StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(record[0] - fast_record[0], SCREEN_TOLERANCE);
            BOOST_CHECK_SMALL(record[1] - fast_record[1], SCREEN_TOLERANCE);
            BOOST_CHECK_SMALL(record[2] - fast_record[2], PHOTON_TOLERANCE);
            BOOST_CHECK_SMALL(record[3] - fast_record[3], PHOTON_TOLERANCE);
            // The numerical ray reaches the emitter within the trace solver's spatial tolerance.
            BOOST_CHECK_CLOSE_FRACTION(record[2], expected_factor, PHOTON_TOLERANCE);
        }
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(TestPostNewtonianFrequencyShiftAtFiniteObserverRadius) {
    PostNewtonian<double> metric(1);
    const double observer_radius = 20.;
    State target = makeTarget({"static emitter", 10., 1., 0.5, false, false, false});
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
    const double emitter_lapse_squared = 1. - 2. / target[1] + 2. / power2(target[1]);
    const double observer_lapse_squared = 1. - 2. / observer_radius + 2. / power2(observer_radius);
    const double expected = std::sqrt(emitter_lapse_squared / observer_lapse_squared);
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
    // The observer is on the x axis at t = observer_radius and lambda = 0.
    const double distance = std::sqrt(power2(observer_radius) + power2(target[1]) -
                                      2. * observer_radius * target[1] * std::sin(target[2]) * std::cos(target[3]));
    BOOST_CHECK_SMALL(photon_time - (observer_radius - distance), 1e-12);
    BOOST_CHECK_SMALL(record[3] - photon_time, 1e-12);
    BOOST_CHECK_SMALL(emitted_photon[0] + distance, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(emitter_lapse_squared / emitted_photon[4], observer_lapse_squared, 1e-12);
    // the 0PM line determines direction, while the local 1PN metric determines coordinate speed.
    State ray = emitted_photon;
    sphericalToCartesian(ray);
    const double emitter_light_speed = std::sqrt(emitter_lapse_squared / (1. + 2. / target[1]));
    BOOST_CHECK_SMALL(ray[1] + distance * ray[5] / emitter_light_speed - observer_radius, 1e-12);
    BOOST_CHECK_SMALL(ray[2] + distance * ray[6] / emitter_light_speed, 1e-12);
    BOOST_CHECK_SMALL(ray[3] + distance * ray[7] / emitter_light_speed, 1e-12);
    BOOST_CHECK_SMALL(alpha - observer_radius * ray[2] / (observer_radius - ray[1]), 1e-12);
    BOOST_CHECK_SMALL(beta - observer_radius * ray[3] / (observer_radius - ray[1]), 1e-12);

    // reconstruct the ray from the screen coordinates at different observer inclinations.
    const double receiver_light_speed = std::sqrt(observer_lapse_squared / (1. + 2. / observer_radius));
    for (double theta : {0., 0.7, THETA_OBSERVER, 2.4, std::numbers::pi}) {
        const View<double> inclined(metric, observer_radius, theta, 0.);
        BOOST_REQUIRE_EQUAL(
            inclined.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
            StatusCode::SUCCESS);
        State received;
        double arrival_time;
        BOOST_REQUIRE_EQUAL(inclined.initializePhoton(received, arrival_time, record[0], record[1]), StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(received[4], 1.);
        sphericalToCartesian(received);
        for (int i = 1; i <= 3; ++i) {
            BOOST_CHECK_SMALL(received[i] - (arrival_time - record[3]) * received[i + 4] / receiver_light_speed - ray[i],
                              1e-12);
        }
    }

    const double observer_speed = 0.15;
    const double polar_direction = ray[3] / distance;
    const double local_speed = observer_speed / receiver_light_speed;
    const double observer_shift = (1. - local_speed * polar_direction) / std::sqrt(1. - power2(local_speed));
    View<double> moving_view(metric, observer_radius, THETA_OBSERVER, 0., 0., observer_speed);
    BOOST_REQUIRE_EQUAL(
        moving_view.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
        StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(record[2], expected * observer_shift, 1e-12);

    const double emitted_energy = metric.photonEnergy(target, emitted_photon, TimeSystem::T, TimeSystem::T);
    emitted_photon[4] *= 2.;
    BOOST_CHECK_EQUAL(metric.photonEnergy(target, emitted_photon, TimeSystem::T, TimeSystem::T), emitted_energy / 2.);

    // a target in the observer plane or behind it has no forward screen projection.
    const double target_z = target[1] * std::cos(target[2]);
    for (double radius : {target_z, target_z - 1.}) {
        const View<double> polar(metric, radius, 0., 0.);
        BOOST_CHECK_EQUAL(
            polar.trace(target, TimeSystem::T, record, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, false, true, context),
            StatusCode::DOMAIN_ERROR);
    }

    constexpr double INF = std::numeric_limits<double>::infinity();
    for (double radius : {0., -1., INF, -INF, std::numeric_limits<double>::quiet_NaN()}) {
        BOOST_CHECK_EQUAL(metric.fastTrace(radius, THETA_OBSERVER, 1., 0., target[1], target[2], target[3], target, alpha, beta,
                                           emitted_photon, photon_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                          StatusCode::DOMAIN_ERROR);
        BOOST_CHECK_EQUAL(metric.fastTrace(observer_radius, THETA_OBSERVER, 1., 0., radius, target[2], target[3], target, alpha,
                                           beta, emitted_photon, photon_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                          StatusCode::DOMAIN_ERROR);
    }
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
    const Schwarzschild<double> schwarzschild;
    const PostNewtonian<double> post_newtonian(1);
    const Metric<double> *metrics[] = {&schwarzschild, &post_newtonian};
    const InfraContext context(LogLevel::OFF);

    for (const Metric<double> *metric : metrics) {
        const double lapse_squared = 1. - 2. / RADIUS + (metric == &post_newtonian ? 2. / power2(RADIUS) : 0.);
        const double angular = metric == &post_newtonian ? 1. + 2. / RADIUS : 1.;
        const double perpendicular_shift = 1. / std::sqrt(1. - angular * power2(TRANSVERSE_SPEED) / lapse_squared);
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

BOOST_AUTO_TEST_CASE(TestPhotonAtTimeBeforeTargetPlane) {
    const Schwarzschild<double> metric;
    constexpr double RADIUS = 20.;
    double photon_time = 0.;
    // The observer is on the x axis and the target is at (0, 3, 4).
    TraceParameters<double> parameters(metric, photon_time, RADIUS, RADIUS * RADIUS, THETA_OBSERVER, 1., 0., 5., 0.6, 0.8, 1.,
                                       0., -2e4, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
    ublas::bounded_vector<double, 3> alpha_beta_time, residual;
    alpha_beta_time.clear();
    // A radial Schwarzschild ray takes the tortoise coordinate difference to reach r = 18.
    const double duration = 2. + 2. * std::log(18. / 16.);
    alpha_beta_time[2] = RADIUS - duration;
    ublas::bounded_matrix<double, 3, 3> jacobian;
    BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(alpha_beta_time, residual, &jacobian, parameters), StatusCode::SUCCESS);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(photon_time - (RADIUS - duration), 1e-12);
    BOOST_CHECK_SMALL(residual[0] - 18., 1e-12);
    BOOST_CHECK_SMALL(residual[1] + 3., 1e-12);
    BOOST_CHECK_SMALL(residual[2] + 4., 1e-12);
    BOOST_CHECK_SMALL(jacobian(0, 2) - (1. - 2. / 18.), 1e-12);
    BOOST_CHECK_SMALL(jacobian(1, 2), 1e-12);
    BOOST_CHECK_SMALL(jacobian(2, 2), 1e-12);

    alpha_beta_time[2] = RADIUS + 1.;
    BOOST_CHECK_EQUAL(View<double>::photonAtTime(alpha_beta_time, residual, nullptr, parameters), StatusCode::INVALID_ARGUMENT);
    BOOST_CHECK(!parameters.photon_hit_valid_);
}

BOOST_AUTO_TEST_CASE(TestKerrMinoTimeOriginAndRadialRay) {
    const Kerr<double> metric(0.);
    constexpr double RADIUS = 20.;
    // Observer at (20, 0, 0), target at (0, 3, 4).
    KerrFastTraceParameters<double> params(&metric, RADIUS, RADIUS * RADIUS, 1. / RADIUS, 0.2, 0., 0.8, THETA_OBSERVER, 1.,
                                           std::atan2(4., 3.), 0.8, 0.6, THETA_OBSERVER, false);
    ublas::bounded_vector<double, 3> x, residual;
    x.clear();
    ublas::bounded_matrix<double, 3, 3> jacobian;
    jacobian.clear();
    jacobian(0, 0) = 5.;
    jacobian(1, 1) = 6.;
    for (const double r : {RADIUS, 18., 5.}) {
        // A radial Schwarzschild ray has du/dgamma = 1.
        x[2] = 1. / r - 1. / RADIUS;
        BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, &jacobian, params), StatusCode::SUCCESS);
        BOOST_REQUIRE(params.photon_hit_valid_);
        BOOST_CHECK_SMALL(params.photon_hit_[1] - r, 1e-12);
        BOOST_CHECK_SMALL(params.photon_hit_[0] - (r - RADIUS) / (1. - 2. / RADIUS), 1e-12);
        BOOST_CHECK_SMALL(params.t_ - (r + 2. * std::log((r - 2.) / (RADIUS - 2.))), 1e-12);
        BOOST_CHECK_SMALL(residual[0] - r, 1e-12);
        BOOST_CHECK_SMALL(residual[1] + 3., 1e-12);
        BOOST_CHECK_SMALL(residual[2] + 4., 1e-12);
        BOOST_CHECK_SMALL(jacobian(0, 2) + r * r, 1e-12);
        BOOST_CHECK_SMALL(jacobian(1, 2), 1e-12);
        BOOST_CHECK_SMALL(jacobian(2, 2), 1e-12);
        BOOST_CHECK_EQUAL(jacobian(0, 0), 5.);
        BOOST_CHECK_EQUAL(jacobian(1, 1), 6.);
    }
    x[2] = 0.5;
    BOOST_CHECK_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, nullptr, params), StatusCode::FALL_INTO_BLACK_HOLE);
    BOOST_CHECK(!params.photon_hit_valid_);
    x[2] = -0.1;
    BOOST_CHECK_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, nullptr, params), StatusCode::INVALID_ARGUMENT);
    BOOST_CHECK(!params.photon_hit_valid_);
    x[2] = std::numeric_limits<double>::quiet_NaN();
    BOOST_CHECK_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, nullptr, params), StatusCode::NUMERIC_ERROR);
    BOOST_CHECK(!params.photon_hit_valid_);
}

BOOST_AUTO_TEST_CASE(TestKerrMinoTimeAgainstCoordinateTime) {
    for (double spin : {0.5, 0.9}) {
        const Kerr<double> metric(spin);
        for (double beta : {-3., 0., 3.}) {
            const double theta = beta == 0. ? THETA_OBSERVER : 1.;
            const double st = std::sin(theta), ct = std::cos(theta);
            const double so = std::sin(1.2), co = std::cos(1.2), sp = std::sin(0.8), cp = std::cos(0.8);
            double iota, si, ci, separation, time = 0.;
            rotationAngleOfPerpendicularCoordiante(st, ct, so, co, sp, cp, iota, si, ci, separation);
            KerrFastTraceParameters<double> params(&metric, R_OBSERVER, R_OBSERVER * R_OBSERVER, 1. / R_OBSERVER, 0.125, ct, co,
                                                   theta, st, iota, si, ci, separation, false);
            TraceParameters<double> reference(metric, time, R_OBSERVER, R_OBSERVER * R_OBSERVER, theta, st, ct, 8., so, co, sp,
                                              cp, -2e4, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
            ublas::bounded_vector<double, 3> x, residual, expected, plus, minus;
            ublas::bounded_matrix<double, 3, 3> jacobian;
            // Small impact parameters reach the horizon without an exterior radial turn.
            for (double alpha : {-9., 1., 9.}) {
                x[0] = alpha;
                x[1] = beta;
                x[2] = 0.;
                BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, &jacobian, params), StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(params.t_, R_OBSERVER);
                State initial;
                BOOST_REQUIRE_EQUAL(
                    metric.initializePhoton(initial, time, alpha, beta, R_OBSERVER, R_OBSERVER * R_OBSERVER, theta, st),
                    StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(initial), StatusCode::SUCCESS);
                BOOST_CHECK_SMALL(ublas::norm_inf(initial - params.photon_hit_), 1e-10);
                for (double gamma : {0.15, 0.30}) {
                    BOOST_TEST_CONTEXT("spin=" << spin << ", alpha=" << alpha << ", beta=" << beta << ", gamma=" << gamma) {
                        x[2] = gamma;
                        BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, &jacobian, params),
                                            StatusCode::SUCCESS);
                        BOOST_REQUIRE(params.photon_hit_valid_);
                        BOOST_REQUIRE_LT(params.t_, R_OBSERVER);
                        const State photon = params.photon_hit_;
                        if (std::abs(alpha) == 9. && gamma == 0.30) {
                            BOOST_CHECK_LT(photon[5], 0.);
                        } else {
                            BOOST_CHECK_GT(photon[5], 0.);
                        }
                        auto at_time = x;
                        at_time[2] = params.t_;
                        BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(at_time, expected, nullptr, reference),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(ublas::norm_inf(residual - expected), PHOTON_TOLERANCE);
                        BOOST_CHECK_SMALL(ublas::norm_inf(photon - reference.photon_hit_), PHOTON_TOLERANCE);
                        constexpr double H = 1e-6;
                        x[2] = gamma + H;
                        BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, plus, nullptr, params), StatusCode::SUCCESS);
                        x[2] = gamma - H;
                        BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, minus, nullptr, params), StatusCode::SUCCESS);
                        for (std::size_t j = 0; j < 3; ++j) {
                            BOOST_CHECK_SMALL(jacobian(j, 2) - (plus[j] - minus[j]) / (2. * H), 2e-7);
                        }
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrMinoTimeAtRadialTurn) {
    // Independent coordinate-time integration from (alpha, beta) = (9, 3), stopped at p_r = 0.
    const Kerr<double> metric(0.9);
    constexpr double THETA = 1., R_TARGET = 7.946174555824522, THETA_TARGET = 1.5446726600996723,
                     PHI_TARGET = 2.0460769641064673;
    const double st = std::sin(THETA), ct = std::cos(THETA), co = std::cos(THETA_TARGET);
    double iota, si, ci, separation;
    rotationAngleOfPerpendicularCoordiante(st, ct, std::sin(THETA_TARGET), co, std::sin(PHI_TARGET), std::cos(PHI_TARGET), iota,
                                           si, ci, separation);
    KerrFastTraceParameters<double> params(&metric, R_OBSERVER, R_OBSERVER * R_OBSERVER, 1. / R_OBSERVER, 1. / R_TARGET, ct, co,
                                           THETA, st, iota, si, ci, separation, false);
    ublas::bounded_vector<double, 3> x, plus, minus;
    x[0] = 9.01;
    x[1] = 2.99;
    x[2] = separation / std::hypot(x[0], x[1]);
    GaussNewtonSolver<double, 3, KerrFastTraceParameters<double>, NonlinearSystemAnalyticSolver> solver(
        Kerr<double>::photonAtMinoTime, params, 0b100);
    BOOST_REQUIRE_EQUAL(solver.set(x), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(solver.solve(1e-11, 32), StatusCode::SUCCESS);
    BOOST_REQUIRE(params.photon_hit_valid_);
    BOOST_CHECK_SMALL(solver.root()[0] - 9., 1e-10);
    BOOST_CHECK_SMALL(solver.root()[1] - 3., 1e-10);
    BOOST_CHECK_SMALL(params.t_ + 23.595824185620693, 1e-8);
    BOOST_CHECK_SMALL(params.photon_hit_[5], 1e-10);

    x = solver.root();
    ublas::bounded_vector<double, 3> residual;
    ublas::bounded_matrix<double, 3, 3> jacobian;
    BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, residual, &jacobian, params), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(ublas::norm_inf(residual), 1e-11);
    constexpr double H = 1e-6;
    x[2] = solver.root()[2] - H;
    BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, minus, nullptr, params), StatusCode::SUCCESS);
    BOOST_CHECK_GT(params.photon_hit_[5], 0.);
    x[2] = solver.root()[2] + H;
    BOOST_REQUIRE_EQUAL(Kerr<double>::photonAtMinoTime(x, plus, nullptr, params), StatusCode::SUCCESS);
    BOOST_CHECK_LT(params.photon_hit_[5], 0.);
    for (std::size_t j = 0; j < 3; ++j) {
        BOOST_CHECK_SMALL(jacobian(j, 2) - (plus[j] - minus[j]) / (2. * H), 2e-7);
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
    const double propagation_time = OBSERVER_RADIUS - photon_time;
    BOOST_REQUIRE_EQUAL(view.photonPath(target_photon, propagation_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path),
                        StatusCode::SUCCESS);
    BOOST_REQUIRE_GT(path.size(), 2);
    BOOST_CHECK_SMALL(path.front().coordinate_time_, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(path.back().coordinate_time_, propagation_time, 1e-10);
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
