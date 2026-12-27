/**
 * @file
 * @brief Cross-check Schwarzschild/Kerr fastTrace against the numerical View::traceToPlane path
 */

#define BOOST_TEST_MODULE view_test

#include <cmath>
#include <functional>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/test/included/unit_test.hpp>

#include "kerr_mino_reference.hpp"
#include "metric/kerr.hpp"
#include "metric/kerr_newman_taub_nut.hpp"
#include "metric/post_newtonian.hpp"
#include "metric/reissner_nordstrom.hpp"
#include "metric/schwarzschild.hpp"
#include "view/camera.hpp"
#include "view/view.hpp"

using namespace sbody;
using sbody::test::KerrMinoReference;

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

class TestCamera final : public Camera<double> {
  public:
    using Camera::Camera;
    using Camera::initial_positions_;
    using Camera::initial_times_;
    using Camera::observed_energies_;
    using Camera::screen_;
};

// Sample a radially moving emitter at the first accepted step of each ray.
class FirstStepEmitter final : public Object<double> {
  public:
    using Object::Object;
    bool hit(const State &, const State &) const override { return true; }
    double photonEnergy(const State &photon, TimeSystem photon_time) const override {
        State emitter = photon;
        emitter[5] = -0.1;
        emitter[6] = emitter[7] = 0.;
        if (metric_.normalizeTimelikeGeodesic(emitter) != StatusCode::SUCCESS) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return metric_.photonEnergy(emitter, photon, TimeSystem::T, photon_time);
    }
};

void checkCameraInitialization(const Metric<double> &metric, double r, double theta) {
    namespace odeint = boost::numeric::odeint;
    const InfraContext context(LogLevel::OFF);
    constexpr auto lagrangian = DynamicalSystem::LAGRANGIAN, hamiltonian = DynamicalSystem::HAMILTONIAN;
    FirstStepEmitter emitter(metric);
    std::vector<Object<double> *> objects{&emitter};
    std::function<void(const State &, State &, double)> system;
    BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, TimeSystem::T, hamiltonian), StatusCode::SUCCESS);

    // A 3x3 screen with alpha, beta in {-4, 0, 4}.
    TestCamera camera(metric, 3, 6. / r, r, theta, 0.);
    BOOST_REQUIRE_EQUAL(camera.trace(objects, context), StatusCode::SUCCESS);
    State observer;
    observer.clear();
    observer[1] = r;
    observer[2] = mapTheta(theta);
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(observer), StatusCode::SUCCESS);
    for (int p = 0; p < 9; ++p) {
        const double alpha = 4. * (p / 3 - 1), beta = 4. * (p % 3 - 1);
        BOOST_TEST_CONTEXT(metric.name() << " r=" << r << " theta=" << theta << " pixel=" << p) {
            State ray;
            double time;
            BOOST_REQUIRE_EQUAL(camera.initializePhoton(ray, time, alpha, beta, lagrangian), StatusCode::SUCCESS);
            const double received = metric.photonEnergy(observer, ray, TimeSystem::T, TimeSystem::T);
            BOOST_CHECK_CLOSE_FRACTION(received, 1., 1e-13);
            BOOST_CHECK_EQUAL(camera.observed_energies_[p], 1.);
            const double energy = metric.energy(ray, TimeSystem::T, lagrangian);
            const double lz = metric.angularMomentum(ray, TimeSystem::T, lagrangian);
            const double q = metric.carterConstant(ray, 0., TimeSystem::T, lagrangian);
            BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(ray), StatusCode::SUCCESS);

            odeint::controlled_runge_kutta<odeint::runge_kutta_fehlberg78<State>> stepper;
            if (r > 1000.) {
                State direct;
                double arrival;
                BOOST_REQUIRE_EQUAL(camera.initializePhoton(direct, arrival, alpha, beta, hamiltonian), StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(arrival, time);
                // The two energy representations can round r / E to adjacent doubles.
                BOOST_CHECK_CLOSE_FRACTION(direct[0], ray[0], std::numeric_limits<double>::epsilon());
                for (int k = 1; k < 8; ++k) {
                    BOOST_CHECK_SMALL(direct[k] - ray[k], 1e-13);
                }
                const double preintegration_end = 1000. + 2. * std::log(r);
                BOOST_REQUIRE_GT(odeint::integrate_adaptive(stepper, system, ray, time, preintegration_end, -1.), 0u);
                time = preintegration_end;
            }

            BOOST_CHECK_EQUAL(camera.initial_times_[p], time);
            const auto &actual = camera.initial_positions_[p];
            for (int k = 0; k < 8; ++k) {
                BOOST_CHECK_SMALL(actual[k] - ray[k], 1e-12 * (1. + std::abs(ray[k])));
            }
            BOOST_CHECK_SMALL(metric.energy(actual, TimeSystem::T, hamiltonian) - energy, 1e-13);
            BOOST_CHECK_SMALL(metric.angularMomentum(actual, TimeSystem::T, hamiltonian) - lz, 1e-13);
            BOOST_CHECK_SMALL(metric.carterConstant(actual, 0., TimeSystem::T, hamiltonian) - q, 1e-10);

            double h = -1.;
            BOOST_REQUIRE_EQUAL(stepper.try_step(system, ray, time, h), odeint::success);
            BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(ray), StatusCode::SUCCESS);
            const double redshift = emitter.photonEnergy(ray, TimeSystem::T) / received;
            BOOST_CHECK_CLOSE_FRACTION(camera.screen_[p / 3][p % 3], redshift, 1e-12);
        }
    }
}

class IntegrationOnlySchwarzschild final : public Schwarzschild<double> {
  public:
    int fastTrace(double, double, double, double, double, double, double, const State &, double &, double &, State &, State &,
                  double &, double, double, const InfraContext &) const override {
        return StatusCode::FAILURE;
    }
};

class IntegrationOnlyKerr final : public Kerr<double> {
  public:
    explicit IntegrationOnlyKerr(double spin) : Kerr<double>(spin) {}
    using Kerr<double>::completePhoton;
    int fastTrace(double, double, double, double, double, double, double, const State &, double &, double &, State &, State &,
                  double &, double, double, const InfraContext &) const override {
        return StatusCode::FAILURE;
    }
};

template <typename MetricType>
void checkNumericalPhoton(const MetricType &metric, const TraceCase &trace_case) {
    const State target = makeTarget(trace_case);
    const double sin_theta_object = std::sin(target[2]), cos_theta_object = std::cos(target[2]);
    const double sin_phi_object = std::sin(target[3]), cos_phi_object = std::cos(target[3]);

    double alpha = 0., beta = 0., photon_emission_time = 0.;
    State photon, photon_observer;
    InfraContext context(LogLevel::OFF);
    // [RYT-04] include/metric/schwarzschild.hpp: Schwarzschild::fastTrace
    // [RYT-08] include/metric/kerr.hpp: Kerr::fastTrace
    BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, THETA_OBSERVER, std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER),
                                         target[1], target[2], target[3], target, alpha, beta, photon, photon_observer,
                                         photon_emission_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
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

    double numerical_photon_emission_time = 0.;
    TraceParameters<double> parameters(metric, numerical_photon_emission_time, R_OBSERVER, R_OBSERVER * R_OBSERVER,
                                       THETA_OBSERVER, std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER), target[1],
                                       sin_theta_object, cos_theta_object, sin_phi_object, cos_phi_object, -2e4,
                                       ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
    ublas::bounded_vector<double, 2> alpha_beta, residual;
    alpha_beta[0] = alpha;
    alpha_beta[1] = beta;
    // [RYT-03] include/view/view.hpp: View::traceToPlane
    BOOST_REQUIRE_EQUAL(View<double>::traceToPlane(alpha_beta, residual, nullptr, parameters), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(residual[0], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(residual[1], SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(numerical_photon_emission_time - photon_emission_time, PHOTON_TOLERANCE);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    for (int index = 0; index < 8; ++index) {
        BOOST_TEST_CONTEXT("photon slot " << index)
        BOOST_CHECK_SMALL(parameters.photon_hit_[index] - photon[index], PHOTON_TOLERANCE);
    }

    const State plane_photon = parameters.photon_hit_;
    ublas::bounded_vector<double, 3> alpha_beta_time, position_residual;
    alpha_beta_time[0] = alpha;
    alpha_beta_time[1] = beta;
    alpha_beta_time[2] = photon_emission_time;
    BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(alpha_beta_time, position_residual, nullptr, parameters),
                        StatusCode::SUCCESS);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(ublas::norm_inf(position_residual), SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(numerical_photon_emission_time - photon_emission_time, PHOTON_TOLERANCE);
    State endpoint = parameters.photon_hit_;
    BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(endpoint), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(ublas::norm_inf(endpoint - plane_photon), PHOTON_TOLERANCE);

    // Recover the same image from a nearby screen position and an earlier endpoint.
    alpha_beta_time[0] += 0.01;
    alpha_beta_time[1] -= 0.01;
    alpha_beta_time[2] -= 0.1;
    GaussNewtonSolver<double, 3, TraceParameters<double>> solver(View<double>::photonAtTime, parameters, 0b100);
    BOOST_REQUIRE_EQUAL(solver.set(alpha_beta_time), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(solver.solve(1e-9, 32), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(solver.root()[0] - alpha, SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(solver.root()[1] - beta, SCREEN_TOLERANCE);
    BOOST_CHECK_SMALL(solver.root()[2] - photon_emission_time, PHOTON_TOLERANCE);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(numerical_photon_emission_time - photon_emission_time, PHOTON_TOLERANCE);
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

BOOST_AUTO_TEST_CASE(TestLocalScreenPhoton) {
    const Schwarzschild<double> metric;
    constexpr double r = 20., alpha = 3., beta = -4.;
    const double lapse = std::sqrt(1. - 2. / r), length = std::hypot(r, alpha, beta);
    for (double theta : {0., -0., 1e-18, -1e-18, 0.8, 2.4, std::numbers::pi}) {
        const View<double> view(metric, r, theta, 0.);
        State ray;
        double time;
        BOOST_REQUIRE_EQUAL(view.initializePhoton(ray, time, alpha, beta), StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(time, r + 2. * std::log(r));
        BOOST_CHECK_CLOSE_FRACTION(ray[0], r / lapse, 1e-14);
        BOOST_CHECK_EQUAL(ray[2], mapTheta(theta));
        BOOST_CHECK_EQUAL(poleSign(ray[2]), poleSign(theta));
        if (const int pole = poleSign(theta); pole != 0) {
            BOOST_CHECK_SMALL(wrapToPi(ray[3] - std::atan2(alpha, -pole * beta)), 1e-14);
            BOOST_CHECK_EQUAL(ray[7], 0.);
        } else {
            BOOST_CHECK_EQUAL(ray[3], 0.);
        }
        BOOST_CHECK_CLOSE_FRACTION(ray[4], lapse, 1e-14);
        BOOST_CHECK_CLOSE_FRACTION(ray[5], lapse * lapse * r / length, 1e-14);
        BOOST_CHECK_SMALL(metric.dotProduct4D(ray, 1., ray[5], ray[6], ray[7], 1., ray[5], ray[6], ray[7]), 1e-14);
        // The Cartesian tangent resolves the signs of both screen axes even at the poles.
        sphericalToCartesian(ray);
        BOOST_CHECK_SMALL(ray[6] + alpha * lapse / length, 1e-14);
        BOOST_CHECK_SMALL(ray[5] * cosTheta(theta) - ray[7] * sinTheta(theta) - beta * lapse / length, 1e-14);
    }
    State ray;
    double time;
    const View<double> invalid(metric, r, 1., 0., 2.);
    BOOST_CHECK_EQUAL(invalid.initializePhoton(ray, time, alpha, beta), StatusCode::DOMAIN_ERROR);
    const View<double> view(metric, r, 1., 0.);
    BOOST_CHECK_EQUAL(view.initializePhoton(ray, time, std::numeric_limits<double>::infinity(), beta),
                      StatusCode::DOMAIN_ERROR);
}

BOOST_AUTO_TEST_CASE(TestPhotonOnScreen) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(0.8);
    const ReissnerNordstrom<double> rn(1.2);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn};
    for (const auto *metric : metrics) {
        for (double theta : {0., -0., std::numbers::pi, 1e-18, -1e-18, 0.8, 2.4}) {
            const View<double> view(*metric, 20., theta, 0.37, 0.1, -0.15);
            for (double beta : {-4., 0., 4.}) {
                State ray, hamiltonian;
                double time;
                BOOST_REQUIRE_EQUAL(view.initializePhoton(ray, time, 3., beta), StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(view.initializePhoton(hamiltonian, time, 3., beta, DynamicalSystem::HAMILTONIAN),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_CLOSE_FRACTION(hamiltonian[0] * (1. - hamiltonian[4]), 20., 1e-13);
                auto converted = ray;
                BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(converted), StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(poleSign(hamiltonian[2]), poleSign(theta));
                for (int i = 0; i < 8; ++i) {
                    BOOST_CHECK_SMALL(hamiltonian[i] - converted[i], 1e-13);
                }
                for (double scale : {1., 2.5}) {
                    auto scaled = ray;
                    scaled[4] /= scale;
                    double x, y, energy;
                    BOOST_REQUIRE_EQUAL(view.photonOnScreen(scaled, x, y, energy), StatusCode::SUCCESS);
                    BOOST_CHECK_SMALL(x - 3., 1e-13);
                    BOOST_CHECK_SMALL(y - beta, 1e-13);
                    BOOST_CHECK_CLOSE_FRACTION(energy, scale, 1e-13);
                    scaled = hamiltonian;
                    scaled[4] = 1. + scale * (scaled[4] - 1.);
                    ublas::subrange(scaled, 5, 8) *= scale;
                    BOOST_REQUIRE_EQUAL(view.photonOnScreen(scaled, x, y, energy, DynamicalSystem::HAMILTONIAN),
                                        StatusCode::SUCCESS);
                    BOOST_CHECK_SMALL(x - 3., 1e-13);
                    BOOST_CHECK_SMALL(y - beta, 1e-13);
                    BOOST_CHECK_CLOSE_FRACTION(energy, scale, 1e-13);
                }
            }
        }
    }

    const View<double> view(schwarzschild, 20., 1., 0.);
    State photon;
    photon.clear();
    photon[1] = 20.;
    photon[2] = 1.;
    photon[4] = 1.;
    double x, y, energy;
    for (double radial : {0., -1.}) {
        photon[5] = radial;
        BOOST_CHECK_EQUAL(view.photonOnScreen(photon, x, y, energy), StatusCode::DOMAIN_ERROR);
    }
}

BOOST_AUTO_TEST_CASE(TestCameraHamiltonianInitialization) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(0.8);
    for (double r : {20., 1500.}) {
        for (double theta : {0.8, 0., std::numbers::pi}) {
            checkCameraInitialization(schwarzschild, r, theta);
            checkCameraInitialization(kerr, r, theta);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestMovingObserverPhotonEnergy) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(0.8);
    const KerrNewmanTaubNUT<double> kntn(0.6, 1.2, -0.27);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &kntn};
    constexpr double r = 20., v_alpha = 0.13, v_beta = -0.17;
    for (const auto *metric : metrics) {
        for (double theta : {0., -0., 1., 2.4, std::numbers::pi}) {
            const View<double> view(*metric, r, theta, 0., v_alpha, v_beta);
            State ray;
            double time;
            const int status = view.initializePhoton(ray, time, -3., 2.);
            const int pole = poleSign(theta);
            if (metric == &kntn && pole != 0) {
                BOOST_CHECK_NE(status, StatusCode::SUCCESS);
                continue;
            }
            BOOST_REQUIRE_EQUAL(status, StatusCode::SUCCESS);
            BOOST_CHECK_EQUAL(poleSign(ray[2]), pole);
            State observer;
            observer.clear();
            observer[1] = r;
            observer[2] = theta;
            if (pole != 0) {
                observer[3] = std::atan2(-v_alpha, pole * v_beta);
                observer[6] = pole * std::hypot(v_alpha, v_beta) / r;
            } else {
                observer[6] = v_beta / r;
                observer[7] = -v_alpha / (r * std::sin(theta));
            }
            BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(observer), StatusCode::SUCCESS);
            BOOST_CHECK_CLOSE_FRACTION(metric->photonEnergy(observer, ray, TimeSystem::T, TimeSystem::T), 1., 1e-13);
            BOOST_CHECK_CLOSE_FRACTION(ray[0] * metric->energy(ray, TimeSystem::T, DynamicalSystem::LAGRANGIAN), r, 1e-13);
            BOOST_CHECK_SMALL(metric->dotProduct4D(ray, 1., ray[5], ray[6], ray[7], 1., ray[5], ray[6], ray[7]), 1e-13);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestPhotonRedshiftUnderAffineRescaling) {
    namespace odeint = boost::numeric::odeint;
    const Kerr<double> metric(0.8);
    constexpr double r = 20., theta = 1.1;
    const View<double> view(metric, r, theta, 0., 0.1, -0.15);
    State observer;
    observer.clear();
    observer[1] = r;
    observer[2] = theta;
    observer[6] = -0.15 / r;
    observer[7] = -0.1 / (r * std::sin(theta));
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(observer), StatusCode::SUCCESS);
    State local, original;
    double time;
    BOOST_REQUIRE_EQUAL(view.initializePhoton(local, time, 3., -2.), StatusCode::SUCCESS);
    // Give the coordinate-screen initializer the same ray, with dlambda/dt = 1.
    const double alpha = -r * r * std::sin(theta) * local[7] / local[5], beta = r * r * local[6] / local[5];
    BOOST_REQUIRE_EQUAL(metric.initializePhoton(original, time, alpha, beta, r, r * r, theta, std::sin(theta)),
                        StatusCode::SUCCESS);
    const double received = metric.photonEnergy(observer, original, TimeSystem::T, TimeSystem::T);
    BOOST_CHECK_CLOSE_FRACTION(received, local[4], 1e-13);
    BOOST_CHECK_CLOSE_FRACTION(local[0], received * original[0], 1e-13);
    std::function<void(const State &, State &, double)> system;
    BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::HAMILTONIAN), StatusCode::SUCCESS);
    for (State *ray : {&local, &original}) {
        BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(*ray), StatusCode::SUCCESS);
        odeint::integrate_const(odeint::runge_kutta4<State>(), system, *ray, time, time - 4., -1. / 64.);
        BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(*ray), StatusCode::SUCCESS);
    }
    for (int i : {1, 2, 3, 5, 6, 7}) {
        BOOST_CHECK_SMALL(local[i] - original[i], 1e-12);
    }
    State emitter = local;
    emitter[5] = emitter[6] = 0.;
    emitter[7] = 0.01;
    BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(emitter), StatusCode::SUCCESS);
    const double g_local = 1. / metric.photonEnergy(emitter, local, TimeSystem::T, TimeSystem::T);
    const double g_original = received / metric.photonEnergy(emitter, original, TimeSystem::T, TimeSystem::T);
    BOOST_CHECK_CLOSE_FRACTION(g_local, g_original, 1e-12);
}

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

    State emitted_photon, photon_observer;
    double alpha, beta, photon_emission_time;
    BOOST_REQUIRE_EQUAL(metric.fastTrace(observer_radius, THETA_OBSERVER, std::sin(THETA_OBSERVER), std::cos(THETA_OBSERVER),
                                         target[1], target[2], target[3], target, alpha, beta, emitted_photon, photon_observer,
                                         photon_emission_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                        StatusCode::SUCCESS);
    // The observer is on the x axis at t = observer_radius and lambda = 0.
    const double distance = std::sqrt(power2(observer_radius) + power2(target[1]) -
                                      2. * observer_radius * target[1] * std::sin(target[2]) * std::cos(target[3]));
    BOOST_CHECK_SMALL(photon_emission_time - (observer_radius - distance), 1e-12);
    BOOST_CHECK_SMALL(record[3] - (photon_emission_time + 2. * std::log(observer_radius)), 1e-12);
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
        BOOST_CHECK_CLOSE_FRACTION(received[4], std::sqrt(observer_lapse_squared), 1e-14);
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
                                           emitted_photon, photon_observer, photon_emission_time, ABSOLUTE_ACCURACY,
                                           RELATIVE_ACCURACY, context),
                          StatusCode::DOMAIN_ERROR);
        BOOST_CHECK_EQUAL(metric.fastTrace(observer_radius, THETA_OBSERVER, 1., 0., radius, target[2], target[3], target, alpha,
                                           beta, emitted_photon, photon_observer, photon_emission_time, ABSOLUTE_ACCURACY,
                                           RELATIVE_ACCURACY, context),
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

BOOST_AUTO_TEST_CASE(TestSchwarzschildDistantObserver) {
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    constexpr double R = 41189405531.27301, r = 8., f = 1. - 2. / R;
    // 50-digit radial quadrature for two direct rays and one turning ray, with u = u_turn - z^2 at the turn.
    const double angles[] = {0., 0.5, 1.2, 2.5};
    const double affine[] = {r / f, 7.142677844859092, 3.521503078061148, -5.1135082371482305};
    const double times[] = {r + 2. * std::log((r - 2.) / f), 10.600281689834837, 6.354216323563319, -5.19879231265552};
    for (std::size_t i = 0; i < std::size(angles); ++i) {
        const State target = makeTarget({"distant observer", r, THETA_OBSERVER, angles[i], false, false, false});
        State hit, observer;
        double alpha, beta, emission;
        BOOST_REQUIRE_EQUAL(metric.fastTrace(R, THETA_OBSERVER, 1., std::cos(THETA_OBSERVER), r, target[2], target[3], target,
                                             alpha, beta, hit, observer, emission, 1e-12, 1e-12, context),
                            StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(observer[0], R / f);
        BOOST_CHECK_SMALL(hit[0] - affine[i], 1e-12);
        BOOST_CHECK_SMALL(emission - times[i], 1e-12);
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildNearTurningPoint) {
    constexpr double ro = 1000., r = 4.;
    // Independent radial quadrature with r = r_source + s^2 at the turning point.
    constexpr double turning_phi = 2.6571895362841165;
    const double emission_at_turn = -18.707119879939 + 2. * std::log(ro);
    constexpr double affine_at_turn = -1004.525140446909 + ro / (1. - 2. / ro);
    const double f = 1. - 2. / r, impact = r / std::sqrt(f);
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    for (double offset : {0., -1e-9, 1e-9}) {
        const State target = makeTarget({"near turning point", r, THETA_OBSERVER, turning_phi + offset, true, true, false});
        State hit, observer;
        double alpha, beta, emission;
        BOOST_REQUIRE_EQUAL(metric.fastTrace(ro, THETA_OBSERVER, 1., std::cos(THETA_OBSERVER), r, target[2], target[3], target,
                                             alpha, beta, hit, observer, emission, 1e-11, 1e-11, context),
                            StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(std::hypot(alpha, beta) - impact, 1e-13);
        BOOST_CHECK_SMALL(hit[5] + std::sqrt(f) * (1. - 3. / r) * offset, 1e-14);
        BOOST_CHECK_SMALL(emission - emission_at_turn + impact * offset, 1e-10);
        BOOST_CHECK_SMALL(hit[0] - affine_at_turn + r * std::sqrt(f) * offset / (1. - 2. / ro), 1e-10);
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildCriticalEndpoint) {
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    for (double r : {2.5, 3., 8.}) {
        for (double phi : {1e-14, 1e-12, std::numbers::pi}) {
            const State target = makeTarget({"critical endpoint", r, THETA_OBSERVER, phi, true, false, false});
            State hit, observer;
            double alpha, beta, emission;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(1000., THETA_OBSERVER, 1., std::cos(THETA_OBSERVER), r, target[2], phi, target,
                                                 alpha, beta, hit, observer, emission, 1e-11, 1e-11, context),
                                StatusCode::SUCCESS);
            const double impact = std::hypot(alpha, beta);
            BOOST_CHECK_GT(impact, 0.);
            if (phi < 1.) {
                BOOST_CHECK_SMALL(impact * (1. / r - 1. / 1000.) / phi - 1., 1e-11);
            }
            BOOST_CHECK(std::isfinite(emission));
            BOOST_CHECK(std::isfinite(hit[0]));
            const bool turned = r > 3. && phi == std::numbers::pi;
            BOOST_CHECK_EQUAL(impact > std::sqrt(27.), turned);
            BOOST_CHECK_EQUAL(hit[5] < 0., turned);
        }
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

            double alpha, beta, photon_emission_time;
            State photon, photon_observer;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, theta_observer, sin_theta_observer, std::cos(theta_observer),
                                                 target[1], target[2], target[3], target, alpha, beta, photon, photon_observer,
                                                 photon_emission_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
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
            const double scale = observed_energy / std::sqrt(1. - power2(observed_energy * impact / R_OBSERVER));
            BOOST_CHECK_SMALL(record[0] - alpha * scale, 1e-12);
            BOOST_CHECK_SMALL(record[1] - beta * scale, 1e-12);
            BOOST_CHECK_SMALL(record[3] - photon_emission_time, 1e-12);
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
            double alpha, beta, photon_emission_time;
            State photon, photon_observer;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, theta_observer, std::sin(theta_observer), std::cos(theta_observer),
                                                 target[1], target[2], target[3], target, alpha, beta, photon, photon_observer,
                                                 photon_emission_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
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

// [MET-07] The ray's meridian encodes both transverse components at an exact pole.
BOOST_AUTO_TEST_CASE(TestMetricPolarPhotonInitialization) {
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> kerr(0.8);
    const ReissnerNordstrom<double> rn(1.2);
    const Metric<double> *metrics[] = {&schwarzschild, &kerr, &rn};
    constexpr double R = 20.;
    for (const auto *metric : metrics) {
        for (double theta : {0., -0., std::numbers::pi}) {
            const int pole = poleSign(theta);
            for (double alpha : {-3., 0., 3.}) {
                for (double beta : {-4., 0., 4.}) {
                    BOOST_TEST_CONTEXT(metric->name() << " pole=" << pole << " alpha=" << alpha << " beta=" << beta) {
                        State ray;
                        double time;
                        BOOST_REQUIRE_EQUAL(metric->initializePhoton(ray, time, alpha, beta, R, R * R, theta, sinTheta(theta)),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_EQUAL(time, R + 2. * std::log(R));
                        BOOST_CHECK_CLOSE_FRACTION(ray[0] * metric->energy(ray, TimeSystem::T, DynamicalSystem::LAGRANGIAN), R,
                                                   1e-13);
                        BOOST_CHECK_EQUAL(ray[2], 0.);
                        BOOST_CHECK_EQUAL(poleSign(ray[2]), pole);
                        BOOST_CHECK_EQUAL(ray[7], 0.);
                        if (alpha == 0. && beta == 0.) {
                            BOOST_CHECK_EQUAL(ray[3], 0.);
                            BOOST_CHECK_EQUAL(ray[6], 0.);
                        }
                        BOOST_CHECK_SMALL(metric->dotProduct4D(ray, 1., ray[5], ray[6], ray[7], 1., ray[5], ray[6], ray[7]),
                                          1e-13);
                        auto cartesian = ray;
                        sphericalToCartesian(cartesian);
                        BOOST_CHECK_SMALL(R * cartesian[5] / ray[5] - pole * beta, 1e-13);
                        BOOST_CHECK_SMALL(R * cartesian[6] / ray[5] + alpha, 1e-13);
                        BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(ray), StatusCode::SUCCESS);
                        BOOST_CHECK_EQUAL(ray[7], 0.);
                    }
                }
            }
        }
        for (double theta : {1e-18, -1e-18, std::nextafter(std::numbers::pi, 0.)}) {
            State ray;
            double time;
            const double s = sinTheta(theta);
            BOOST_REQUIRE_EQUAL(metric->initializePhoton(ray, time, 3., -4., R, R * R, theta, s), StatusCode::SUCCESS);
            BOOST_CHECK_EQUAL(ray[2], theta);
            BOOST_CHECK_EQUAL(ray[3], 0.);
            BOOST_CHECK_SMALL(R * R * ray[6] / ray[5] + 4., 1e-13);
            BOOST_CHECK_SMALL(R * R * s * ray[7] / ray[5] + 3., 1e-13);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestSchwarzschildPolarObserverEnergy) {
    const Schwarzschild<double> metric;
    constexpr double RADIUS = 20.;
    for (double pole : {0., -0., std::numbers::pi}) {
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
        BOOST_REQUIRE_EQUAL(poleSign(photon[2]), poleSign(pole));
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

BOOST_AUTO_TEST_CASE(TestMissingHamiltonianSystem) {
    const PN1<double> metric(1.);
    const View<double> view(metric, 20., THETA_OBSERVER, 0.);
    const InfraContext context(LogLevel::OFF);
    State ray;
    ray.clear();
    ray[1] = 8.;
    ray[4] = 1.;
    std::vector<PhotonPathPoint<double>> path;
    BOOST_CHECK_EQUAL(view.photonPath(ray, 1., ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path), StatusCode::NOT_IMPLEMENTED);
    BOOST_CHECK(path.empty());
    BOOST_CHECK_EQUAL(view.shadow("unused", context), StatusCode::NOT_IMPLEMENTED);

    double photon_emission_time = 0.;
    TraceParameters<double> parameters(metric, photon_emission_time, 20., 400., THETA_OBSERVER, 1., 0., 5., 0.6, 0.8, 1., 0.,
                                       -2e4, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
    BOOST_REQUIRE(!parameters.integration_system_);
    parameters.photon_hit_valid_ = true;
    ublas::bounded_vector<double, 2> screen, delta;
    screen.clear();
    BOOST_CHECK_EQUAL(View<double>::traceToPlane(screen, delta, nullptr, parameters), StatusCode::NOT_IMPLEMENTED);
    BOOST_CHECK(!parameters.photon_hit_valid_);
}

BOOST_AUTO_TEST_CASE(TestPhotonAtTimeBeforeTargetPlane) {
    const Schwarzschild<double> metric;
    constexpr double RADIUS = 20.;
    double photon_emission_time = 0.;
    // The observer is on the x axis and the target is at (0, 3, 4).
    TraceParameters<double> parameters(metric, photon_emission_time, RADIUS, RADIUS * RADIUS, THETA_OBSERVER, 1., 0., 5., 0.6,
                                       0.8, 1., 0., -2e4, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
    ublas::bounded_vector<double, 3> alpha_beta_time, residual;
    alpha_beta_time.clear();
    // A radial Schwarzschild ray takes the tortoise coordinate difference to reach r = 18.
    const double duration = 2. + 2. * std::log(18. / 16.);
    const double arrival = RADIUS + 2. * std::log(RADIUS);
    alpha_beta_time[2] = arrival - duration;
    ublas::bounded_matrix<double, 3, 3> jacobian;
    BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(alpha_beta_time, residual, &jacobian, parameters), StatusCode::SUCCESS);
    BOOST_REQUIRE(parameters.photon_hit_valid_);
    BOOST_CHECK_SMALL(arrival - photon_emission_time - duration, 1e-12);
    BOOST_CHECK_SMALL(parameters.photon_hit_[0] - 18. / (1. - 2. / RADIUS), 1e-12);
    BOOST_CHECK_SMALL(residual[0] - 18., 1e-12);
    BOOST_CHECK_SMALL(residual[1] + 3., 1e-12);
    BOOST_CHECK_SMALL(residual[2] + 4., 1e-12);
    BOOST_CHECK_SMALL(jacobian(0, 2) - (1. - 2. / 18.), 1e-12);
    BOOST_CHECK_SMALL(jacobian(1, 2), 1e-12);
    BOOST_CHECK_SMALL(jacobian(2, 2), 1e-12);

    alpha_beta_time[2] = arrival;
    BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(alpha_beta_time, residual, nullptr, parameters), StatusCode::SUCCESS);
    BOOST_CHECK_EQUAL(parameters.photon_hit_[1], RADIUS);
    alpha_beta_time[2] = std::nextafter(arrival, std::numeric_limits<double>::infinity());
    BOOST_CHECK_EQUAL(View<double>::photonAtTime(alpha_beta_time, residual, nullptr, parameters), StatusCode::INVALID_ARGUMENT);
    BOOST_CHECK(!parameters.photon_hit_valid_);
}

BOOST_AUTO_TEST_CASE(TestKerrMinoTimeOriginAndRadialRay) {
    const KerrMinoReference<double> metric(0.);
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
        BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, &jacobian, params), StatusCode::SUCCESS);
        BOOST_REQUIRE(params.photon_hit_valid_);
        BOOST_CHECK_SMALL(params.photon_hit_[1] - r, 1e-12);
        BOOST_CHECK_SMALL(params.photon_hit_[0] - r / (1. - 2. / RADIUS), 1e-12);
        BOOST_CHECK_SMALL(params.t_ - (r + 2. * std::log((r - 2.) / (1. - 2. / RADIUS))), 1e-12);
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
    BOOST_CHECK_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, nullptr, params),
                      StatusCode::FALL_INTO_BLACK_HOLE);
    BOOST_CHECK(!params.photon_hit_valid_);
    x[2] = -0.1;
    BOOST_CHECK_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, nullptr, params), StatusCode::INVALID_ARGUMENT);
    BOOST_CHECK(!params.photon_hit_valid_);
    x[2] = std::numeric_limits<double>::quiet_NaN();
    BOOST_CHECK_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, nullptr, params), StatusCode::NUMERIC_ERROR);
    BOOST_CHECK(!params.photon_hit_valid_);
}

BOOST_AUTO_TEST_CASE(TestKerrMinoTimeAgainstCoordinateTime) {
    for (double spin : {0.5, 0.9}) {
        const KerrMinoReference<double> metric(spin);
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
                BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, &jacobian, params),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(params.t_, R_OBSERVER + 2. * std::log(R_OBSERVER));
                State initial;
                BOOST_REQUIRE_EQUAL(
                    metric.initializePhoton(initial, time, alpha, beta, R_OBSERVER, R_OBSERVER * R_OBSERVER, theta, st),
                    StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(metric.lagrangianToHamiltonian(initial), StatusCode::SUCCESS);
                BOOST_CHECK_SMALL(ublas::norm_inf(initial - params.photon_hit_), 1e-10);
                for (double gamma : {0.15, 0.30}) {
                    BOOST_TEST_CONTEXT("spin=" << spin << ", alpha=" << alpha << ", beta=" << beta << ", gamma=" << gamma) {
                        x[2] = gamma;
                        BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, &jacobian, params),
                                            StatusCode::SUCCESS);
                        BOOST_REQUIRE(params.photon_hit_valid_);
                        BOOST_REQUIRE_LT(params.t_, R_OBSERVER + 2. * std::log(R_OBSERVER));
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
                        BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, plus, nullptr, params),
                                            StatusCode::SUCCESS);
                        x[2] = gamma - H;
                        BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, minus, nullptr, params),
                                            StatusCode::SUCCESS);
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
    const KerrMinoReference<double> metric(0.9);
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
    GaussNewtonSolver<double, 3, KerrFastTraceParameters<double>> solver(KerrMinoReference<double>::photonAtMinoTime, params,
                                                                         0b100);
    BOOST_REQUIRE_EQUAL(solver.set(x), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(solver.solve(1e-11, 32), StatusCode::SUCCESS);
    BOOST_REQUIRE(params.photon_hit_valid_);
    BOOST_CHECK_SMALL(solver.root()[0] - 9., 1e-10);
    BOOST_CHECK_SMALL(solver.root()[1] - 3., 1e-10);
    BOOST_CHECK_SMALL(params.t_ - (2. * std::log(R_OBSERVER) - 23.595824185620693), 1e-8);
    BOOST_CHECK_SMALL(params.photon_hit_[5], 1e-10);

    x = solver.root();
    ublas::bounded_vector<double, 3> residual;
    ublas::bounded_matrix<double, 3, 3> jacobian;
    BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, residual, &jacobian, params), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(ublas::norm_inf(residual), 1e-11);
    constexpr double H = 1e-6;
    x[2] = solver.root()[2] - H;
    BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, minus, nullptr, params), StatusCode::SUCCESS);
    BOOST_CHECK_GT(params.photon_hit_[5], 0.);
    x[2] = solver.root()[2] + H;
    BOOST_REQUIRE_EQUAL(KerrMinoReference<double>::photonAtMinoTime(x, plus, nullptr, params), StatusCode::SUCCESS);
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

BOOST_AUTO_TEST_CASE(TestPolarReceptionState) {
    const Schwarzschild<double> metric;
    const InfraContext context(LogLevel::OFF);
    constexpr double radius = 20., lapse_squared = 1. - 2. / radius;
    for (double theta : {0., -0., std::numbers::pi}) {
        const int pole = poleSign(theta);
        const View<double> view(metric, radius, theta, 0.);
        for (bool radial : {true, false}) {
            const double target_theta = radial ? mapTheta(theta) : pole * 0.7;
            State target = makeTarget({"polar reception", 8., target_theta, 0.9, false, false, false});
            State emitted, received;
            double alpha, beta, emission_time;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(radius, theta, sinTheta(mapTheta(theta)), cosTheta(theta), target[1],
                                                 target[2], target[3], target, alpha, beta, emitted, received, emission_time,
                                                 1e-12, 1e-12, context),
                                StatusCode::SUCCESS);
            BOOST_CHECK_EQUAL(received[0], radius / lapse_squared);
            BOOST_CHECK_EQUAL(received[1], radius);
            BOOST_CHECK_EQUAL(poleSign(received[2]), pole);
            BOOST_CHECK_SMALL(wrapToPi(received[3] - (radial ? 0. : target[3])), 1e-13);
            BOOST_CHECK_SMALL(received[4] - 2. / radius, 1e-14);
            BOOST_CHECK_SMALL(received[6] + pole * lapse_squared * std::hypot(alpha, beta), 1e-13);
            BOOST_CHECK_EQUAL(received[7], 0.);
            double x, y, energy;
            BOOST_REQUIRE_EQUAL(view.photonOnScreen(received, x, y, energy, DynamicalSystem::HAMILTONIAN), StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(energy - std::sqrt(lapse_squared), 1e-13);
            BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(received), StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(received[4] - 1., 1e-14);
            State ray;
            double time;
            BOOST_REQUIRE_EQUAL(view.initializePhoton(ray, time, x, y), StatusCode::SUCCESS);
            for (int i : {3, 5, 6, 7}) {
                BOOST_CHECK_SMALL(ray[i] - received[i], 1e-13);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrPolarTrace) {
    namespace odeint = boost::numeric::odeint;
    const InfraContext context(LogLevel::OFF);
    constexpr double R_OBS = 40., PI = std::numbers::pi;
    for (double spin : {-1., -0.5, 0.9, 1.}) {
        const Kerr<double> metric(spin);
        std::function<void(const State &, State &, double)> system;
        BOOST_REQUIRE_EQUAL(metric.getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::HAMILTONIAN),
                            StatusCode::SUCCESS);
        for (double pole : {0., -0., PI}) {
            const int pole_sign = poleSign(pole);
            for (bool receiver_on_axis : {true, false}) {
                for (double separation : {0., 1e-10, 0.01, 0.7, PI / 2., 2.5, PI}) {
                    const double other = pole_sign > 0 ? separation : PI - separation;
                    const double theta_obs = receiver_on_axis ? pole : other;
                    const double theta_obj = receiver_on_axis ? other : pole;
                    BOOST_TEST_CONTEXT("a=" << spin << " observer=" << theta_obs << " source=" << theta_obj) {
                        State target = makeTarget({"polar", 8., theta_obj, 0.7, false, false, false});
                        target[6] = pole_sign * 0.015;
                        BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
                        State hit, observer;
                        double alpha, beta, emission;
                        BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBS, theta_obs, sinTheta(theta_obs), cosTheta(theta_obs),
                                                             target[1], theta_obj, target[3], target, alpha, beta, hit,
                                                             observer, emission, 1e-12, 1e-12, context),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_EQUAL(observer[7], 0.);
                        BOOST_CHECK_EQUAL(poleSign(observer[2]), poleSign(theta_obs));
                        if (separation == 0.) {
                            BOOST_CHECK_EQUAL(alpha, 0.);
                            BOOST_CHECK_EQUAL(beta, 0.);
                            BOOST_CHECK_EQUAL(hit[6], 0.);
                        }
                        if (separation == PI) {
                            BOOST_CHECK_GT(hit[6] * target[6], 0.);
                        }
                        // Trace back with the independent coordinate-time Hamiltonian equations.
                        State ray = observer;
                        ray[2] = thetaDifference(theta_obs, 0.);
                        auto stepper = odeint::make_controlled(1e-14, 1e-14, odeint::runge_kutta_fehlberg78<State>());
                        odeint::integrate_adaptive(stepper, system, ray, R_OBS + 2. * std::log(R_OBS), emission, -0.1);
                        BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(ray), StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(ray[1] - target[1], 2e-9);
                        BOOST_CHECK_SMALL(ray[2] - thetaDifference(theta_obj, 0.), 2e-9);
                        for (int i : {0, 4, 5, 7}) {
                            BOOST_CHECK_SMALL(ray[i] - hit[i], 2e-9);
                        }
                        // At a pole, reversing p_theta and changing meridian by pi describes the same tangent.
                        if (poleSign(theta_obj)) {
                            BOOST_CHECK_SMALL(ray[6] * std::cos(ray[3]) - hit[6] * std::cos(hit[3]), 2e-10);
                            BOOST_CHECK_SMALL(ray[6] * std::sin(ray[3]) - hit[6] * std::sin(hit[3]), 2e-10);
                        } else {
                            BOOST_CHECK_SMALL(wrapToPi(ray[3] - target[3]), 2e-9);
                            BOOST_CHECK_SMALL(ray[6] - hit[6], 2e-10);
                        }
                        const View<double> view(metric, R_OBS, theta_obs, 0.);
                        double x, y, energy;
                        BOOST_REQUIRE_EQUAL(view.photonOnScreen(observer, x, y, energy, DynamicalSystem::HAMILTONIAN),
                                            StatusCode::SUCCESS);
                        ublas::bounded_vector<double, 5> record;
                        BOOST_REQUIRE_EQUAL(view.trace(target, TimeSystem::T, record, 1e-12, 1e-12, false, true, context),
                                            StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(record[0] - x, 1e-12);
                        BOOST_CHECK_SMALL(record[1] - y, 1e-12);
                        BOOST_CHECK_SMALL(record[3] - emission, 1e-12);
                        ray[2] = theta_obj;
                        BOOST_CHECK_SMALL(record[2] - energy / metric.photonEnergy(target, ray, TimeSystem::T, TimeSystem::T),
                                          2e-9);
                        BOOST_REQUIRE_EQUAL(metric.hamiltonianToLagrangian(observer), StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(observer[4] - 1., 1e-13);
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrPolarRing) {
    const InfraContext context(LogLevel::OFF);
    const Kerr<double> metric(0.5);
    State target = makeTarget({"ring", 8., std::numbers::pi, 0.4, false, false, false});
    double previous_alpha = 0., previous_beta = 0., previous_time = 0.;
    for (double velocity : {0., 0.01, -0.01}) {
        target[6] = velocity;
        State hit, observer, legacy;
        double alpha, beta, emission, old_alpha, old_beta, old_time;
        BOOST_REQUIRE_EQUAL(metric.fastTrace(R_OBSERVER, 0., 0., 1., target[1], target[2], target[3], target, alpha, beta, hit,
                                             observer, emission, 1e-12, 1e-12, context),
                            StatusCode::SUCCESS);
        // Independent radial quadrature from the turn to both endpoints, matched to 2 K(|a|/b) / b.
        BOOST_CHECK_SMALL(-observer[6] / (1. - observer[4]) - 7.2202102340, 1e-10);
        BOOST_CHECK_LT(hit[5], 0.);
        BOOST_CHECK_GT(hit[6] * (velocity < 0. ? -1. : 1.), 0.);
        BOOST_CHECK_SMALL(wrapToPi(observer[3] - std::atan2(alpha, -beta)), 1e-13);
        BOOST_REQUIRE_EQUAL(metric.fastTrace2D(R_OBSERVER, 0., 0., 1., target[1], target[2], target[3], target, old_alpha,
                                               old_beta, legacy, old_time, 1e-12, 1e-12, context),
                            StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(old_alpha, alpha);
        BOOST_CHECK_EQUAL(old_beta, beta);
        BOOST_CHECK_EQUAL(old_time, emission);
        if (velocity == 0.) {
            previous_alpha = alpha;
            previous_beta = beta;
            previous_time = emission;
        } else {
            BOOST_CHECK_SMALL(alpha - std::copysign(1., velocity) * previous_alpha, 1e-12);
            BOOST_CHECK_SMALL(beta - std::copysign(1., velocity) * previous_beta, 1e-12);
            BOOST_CHECK_EQUAL(emission, previous_time);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrPolarTurningPoint) {
    const InfraContext context(LogLevel::OFF);
    const Kerr<double> metric(0.9);
    // Independent quadrature with r = 8 + x^2 at tangency and with b = |a| on the separatrix.
    constexpr double TURN_ANGLE = 1.807134699317804, SEPARATRIX_ANGLE = 0.10303747529862997;
    const double time_offset = 2. * std::log(100.);
    for (double angle : {TURN_ANGLE, SEPARATRIX_ANGLE}) {
        for (double offset : {-1e-9, 0., 1e-9}) {
            State target = makeTarget({"polar", 8., angle + offset, 0.6, false, false, false});
            State hit, observer;
            double alpha, beta, emission;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(100., 0., 0., 1., target[1], target[2], target[3], target, alpha, beta, hit,
                                                 observer, emission, 1e-12, 1e-12, context),
                                StatusCode::SUCCESS);
            const double b = -observer[6] / (1. - observer[4]);
            if (angle == TURN_ANGLE) {
                BOOST_CHECK_SMALL(b - 9.276574091750562, 1e-12);
                if (offset == 0.) {
                    BOOST_CHECK_SMALL(hit[5], 1e-13);
                    BOOST_CHECK_SMALL(emission - (time_offset - 8.524213632971738), 1e-11);
                } else {
                    BOOST_CHECK_LT(hit[5] * offset, 0.);
                }
            } else if (offset == 0.) {
                BOOST_CHECK_SMALL(b - 0.9, 1e-13);
                BOOST_CHECK_SMALL(emission - (time_offset + 2.3856689532161674), 1e-11);
            } else {
                BOOST_CHECK_GT((b - 0.9) * offset, 0.);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrPolarSchwarzschildLimit) {
    const InfraContext context(LogLevel::OFF);
    const Kerr<double> zero_spin(0.), small_spin(1.e-9);
    for (double radius : {2.5, 8.}) {
        for (double angle : {0., 0.25, 1.2, 2.7, std::numbers::pi}) {
            const State target = makeTarget({"polar", radius, angle, 0.7, false, false, false});
            State hit, observer, expected_hit, expected_observer;
            double alpha, beta, emission, expected_alpha, expected_beta, expected_emission;
            BOOST_REQUIRE_EQUAL(zero_spin.fastTrace(1000., 0., 0., 1., radius, angle, target[3], target, expected_alpha,
                                                    expected_beta, expected_hit, expected_observer, expected_emission, 1e-12,
                                                    1e-12, context),
                                StatusCode::SUCCESS);
            BOOST_REQUIRE_EQUAL(small_spin.fastTrace(1000., 0., 0., 1., radius, angle, target[3], target, alpha, beta, hit,
                                                     observer, emission, 1e-12, 1e-12, context),
                                StatusCode::SUCCESS);
            BOOST_CHECK_SMALL(alpha - expected_alpha, 1e-8);
            BOOST_CHECK_SMALL(beta - expected_beta, 1e-8);
            BOOST_CHECK_SMALL(emission - expected_emission, 1e-9);
            BOOST_CHECK_SMALL(hit[5] - expected_hit[5], 1e-10);
            BOOST_CHECK_SMALL(observer[6] - expected_observer[6], 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestPolarObserverFallback) {
    const Schwarzschild<double> metric;
    const IntegrationOnlySchwarzschild numerical_metric;
    const InfraContext context(LogLevel::OFF);
    constexpr double PI = std::numbers::pi;
    for (double theta : {0., -0., PI, std::nextafter(PI, 0.), PI - 1.e-10, 2.6}) {
        BOOST_TEST_CONTEXT("observer theta=" << theta) {
            const double target_theta = cosTheta(theta) > 0. ? 0.7 : PI - 0.7;
            State target = makeTarget({"polar fallback", 8., target_theta, 0.9, false, false, false});
            BOOST_REQUIRE_EQUAL(metric.normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
            const View<double> fast(metric, 20., theta, 0.);
            const View<double> numerical(numerical_metric, 20., theta, 0.);
            ublas::bounded_vector<double, 5> expected, actual;
            BOOST_REQUIRE_EQUAL(fast.trace(target, TimeSystem::T, expected, 1e-12, 1e-12, false, true, context),
                                StatusCode::SUCCESS);
            BOOST_REQUIRE_EQUAL(numerical.trace(target, TimeSystem::T, actual, 1e-12, 1e-12, false, false, context),
                                StatusCode::SUCCESS);
            for (int i = 0; i < 4; ++i) {
                BOOST_CHECK_SMALL(actual[i] - expected[i], 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrTraceToPlaneAtFastTraceSolution) {
    for (double spin : {0.5, 0.9}) {
        const Kerr<double> metric(spin);
        for (const TraceCase &trace_case : KERR_CASES) {
            BOOST_TEST_MESSAGE("spin=" << spin << ", " << trace_case.name);
            checkNumericalPhoton(metric, trace_case);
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

BOOST_AUTO_TEST_CASE(TestKerrFastTraceEarliestImage) {
    // Shift the finite-radius continuation data to reception at r_obs + 2 log(r_obs).
    const double offset = 2. * std::log(1000.);
    auto check = [](double spin, double ro, double to, double r, double theta, double phi, double x, double y, double time) {
        const Kerr<double> metric(spin);
        InfraContext context(LogLevel::OFF);
        State target, hit, observer;
        target.clear();
        target[1] = r;
        target[2] = theta;
        target[3] = phi;
        double alpha, beta, emission;
        BOOST_REQUIRE_EQUAL(metric.fastTrace(ro, to, std::sin(to), std::cos(to), r, theta, phi, target, alpha, beta, hit,
                                             observer, emission, 1e-11, 1e-11, context),
                            StatusCode::SUCCESS);
        const double energy = 1. - observer[4];
        BOOST_CHECK_SMALL(-observer[7] / (energy * std::sin(to)) - x, 1e-6);
        BOOST_CHECK_SMALL(observer[6] / energy - y, 1e-6);
        BOOST_CHECK_SMALL(emission - time, 1e-7);
        const double l = metric.angularMomentum(hit, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const double e = metric.energy(hit, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        BOOST_CHECK_SMALL(l / e + x * std::sin(to), 1e-6);
    };
    // Arrival order switches between two distinct images across the equal-time locus.
    check(0.99, 1000., 1.5707963267948966, 5., 1.5702727280192983, 2.873859146333863, 7.251521005219354, 0.7429461203402582,
          offset - 21.78128932155971);
    check(0.99, 1000., 1.5707963267948966, 5., 1.5702727280192983, 2.874033679259062, -4.739541627372966, 0.46191543243798716,
          offset - 21.781826450133963);
    // Rotating the first converged ray instead of the geometric seed misses the earlier image.
    check(0.871285672956465, 1000., 0.8209487289347428, 3.7232239660202744, -0.819059912138825, 2.7939220748967686,
          -4.041592231485903, -2.3561710340493094, offset - 21.20418742803986);
    // Near extremality the earlier candidate is sensitive to cancellation in the radial azimuth.
    check(0.9999471960132524, 1000., 1.6059195663049595, 3.9475442410109434, 1.5348630481022152, 2.762988048841168,
          6.831009697143455, 0.23534696377437606, offset - 21.13538772578704);
    // The delay gap is below one ulp at r_obs. The time comes from 52-digit quadrature of the subtracted
    // radial integrand on both sides of the turn and the polar contribution in Mino time.
    check(0.948368810238351, 41189405531.27301, 0.4777102144409359, 7.688092423011861, -0.47790491784208006, 2.9887294142789056,
          6.8859173888043275, 3.163515334226067, -9.971431164238434);
    // Equatorial rays on both sides of the opposition threshold must agree.
    for (double phi : {-2.048420792457587, -2.048420794457587}) {
        check(0.5, 1000., 1.5707963267948966, 2.5, 1.5707963267948966, phi, -3.4620354675, 0., offset - 16.118510045);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrFastTrace2DObserverTime) {
    const Kerr<double> metric(0.9);
    const InfraContext context(LogLevel::OFF);
    constexpr double THETA = 1.;
    // Off the equator and away from the axis, fastTrace2D uses its own radial integrals.
    for (double ro : {20., 1e16}) {
        for (double phi : {0.5, 2.5}) {
            BOOST_TEST_CONTEXT("ro=" << ro << ", phi=" << phi) {
                const State target = makeTarget({"off equator", 8., 1.2, phi, false, false, false});
                State hit, observer, hit_2d;
                double alpha, beta, emission, alpha_2d, beta_2d, emission_2d;
                BOOST_REQUIRE_EQUAL(metric.fastTrace(ro, THETA, std::sin(THETA), std::cos(THETA), target[1], target[2], phi,
                                                     target, alpha, beta, hit, observer, emission, 1e-12, 1e-12, context),
                                    StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(metric.fastTrace2D(ro, THETA, std::sin(THETA), std::cos(THETA), target[1], target[2], phi,
                                                       target, alpha_2d, beta_2d, hit_2d, emission_2d, 1e-12, 1e-12, context),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_EQUAL(hit_2d[5] < 0., phi == 2.5);
                BOOST_CHECK_SMALL(alpha_2d - alpha, 1e-10);
                BOOST_CHECK_SMALL(beta_2d - beta, 1e-10);
                BOOST_CHECK_SMALL(emission_2d - emission, 1e-10);
                BOOST_CHECK_SMALL(hit_2d[0] - hit[0], 1e-10);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrEquatorialBranches) {
    constexpr double ro = 1000., pi = std::numbers::pi, half_pi = pi / 2.;
    InfraContext context(LogLevel::OFF);
    boost::math::quadrature::tanh_sinh<double> quadrature;

    // Keep the old numerical quadrature as a check independent of the Carlson integrals.
    auto check = [&](double a, double phi, double expected_phi, bool turned, double r = 10.) {
        const Kerr<double> metric(a);
        State target = makeTarget({"equatorial", r, half_pi, phi, false, false, false});
        State hit, observer;
        double alpha, beta, emission;
        BOOST_REQUIRE_EQUAL(metric.fastTrace(ro, half_pi, 1., 0., r, half_pi, phi, target, alpha, beta, hit, observer, emission,
                                             1e-12, 1e-12, context),
                            StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(beta, 0.);
        BOOST_CHECK_EQUAL(hit[6], 0.);
        BOOST_CHECK_EQUAL(hit[5] < 0., turned);
        const double l = observer[7] / (1. - observer[4]);
        const double c = a * a - l * l, d = 2. * power2(a - l);
        auto numerator = [&](double u, bool time) {
            const double delta = power2(1. - u) - (1. - a * a) * u * u;
            return (time ? 1. / (u * u) + a * a + 2. * a * (a - l) * u : l + 2. * (a - l) * u) / delta;
        };
        auto integral = [&](bool time) {
            if (!turned) {
                return quadrature.integrate([&](double u) { return numerator(u, time) / std::sqrt(1. + u * u * (c + d * u)); },
                                            1. / ro, 1. / r, 1e-12);
            }
            double roots[3];
            BOOST_REQUIRE_EQUAL(polySolveCubic(0., c, d, roots), 3);
            const double ut = 1. / roots[2];
            auto segment = [&](double start) {
                return quadrature.integrate(
                    [&](double s) {
                        const double u = ut - s * s;
                        return 2. * numerator(u, time) / std::sqrt(-c * (u + ut) - d * (u * u + u * ut + ut * ut));
                    },
                    0., std::sqrt(ut - start), 1e-12);
            };
            return segment(1. / ro) + segment(1. / r);
        };
        BOOST_CHECK_SMALL(-integral(false) - expected_phi, 1e-10);
        BOOST_CHECK_SMALL(ro + 2. * std::log(ro) - integral(true) - emission, 1e-8);
        BOOST_CHECK_LT(hit[0], observer[0]);
        State legacy;
        double old_alpha, old_beta, old_time;
        BOOST_REQUIRE_EQUAL(metric.fastTrace2D(ro, half_pi, 1., 0., r, half_pi, phi, target, old_alpha, old_beta, legacy,
                                               old_time, 1e-12, 1e-12, context),
                            StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(old_alpha, alpha);
        BOOST_CHECK_EQUAL(old_beta, beta);
        BOOST_CHECK_EQUAL(old_time, emission);
    };
    // Frame dragging makes the zero of azimuth different from the zero of l.
    check(0.9, -0.001, -0.001, false);
    check(0.9, -0.5, -0.5, false);
    check(0.9, 173.77 * pi / 180., 173.77 * pi / 180., true);
    check(0.9, 173.78 * pi / 180., -186.22 * pi / 180., true);
    check(0.9, 179. * pi / 180., -181. * pi / 180., true);
    check(-0.9, -179. * pi / 180., 181. * pi / 180., true);
    check(-0.9, pi, pi, true);
    check(1., pi, -pi, true);
    check(0.9, 0.5, 0.5, false, 2.);
    check(1., 0.5, 0.5 - 32. * pi, false, 1.01);
}

BOOST_AUTO_TEST_CASE(TestKerrEquatorialGrazingHit) {
    constexpr double ro = 1000., r = 10., half_pi = std::numbers::pi / 2.;
    const Kerr<double> metric(0.9);
    InfraContext context(LogLevel::OFF);
    // The tangency is at the source radius. The source azimuth determines which side is traversed.
    for (double angle : {-102.18465743567164, 105.40352626853618}) {
        for (double offset : {-1e-9, 0., 1e-9}) {
            const double phi = std::copysign(std::abs(angle) * std::numbers::pi / 180. + offset, angle);
            const State target = makeTarget({"grazing", r, half_pi, phi, false, false, false});
            State hit, observer;
            double alpha, beta, emission;
            BOOST_REQUIRE_EQUAL(metric.fastTrace(ro, half_pi, 1., 0., r, half_pi, phi, target, alpha, beta, hit, observer,
                                                 emission, 1e-12, 1e-12, context),
                                StatusCode::SUCCESS);
            if (offset == 0.) {
                BOOST_CHECK_SMALL(hit[5], 1e-12);
            } else {
                BOOST_CHECK_LT(hit[5] * offset, 0.);
            }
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
                checkNumericalPhoton(metric, trace_case);
                checkFallback(metric, numerical_metric, trace_case);
            }
        }
    }
    // A nonzero latitude must retain the out-of-plane component even below sqrt(epsilon).
    const Kerr<double> metric(0.9);
    const State target = makeTarget({"near equator", TARGET_RADIUS, THETA_OBSERVER - 1e-9, 0.5, false, false, false});
    State hit, observer;
    double alpha, beta, emission;
    InfraContext context(LogLevel::OFF);
    BOOST_REQUIRE_EQUAL(metric.fastTrace(1000., THETA_OBSERVER, 1., 0., target[1], target[2], target[3], target, alpha, beta,
                                         hit, observer, emission, 1e-13, 1e-13, context),
                        StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(beta - 8.1644232e-9, 1e-13);
}

BOOST_AUTO_TEST_CASE(TestKerrSignedPolarMomentumAtGamma) {
    constexpr double r = 20., theta = 1.1, spin = 0.8, X = 4.;
    const double s = std::sin(theta), c = std::cos(theta);
    const IntegrationOnlyKerr metric(spin);
    KerrFastTraceParameters<double> params(&metric, r, r * r, 1. / r, 0.125, c, 0.2, theta, s, 0., 0., 1., 0.5, false);
    ublas::bounded_vector<double, 3> trial, residual, plus, minus;
    ublas::bounded_matrix<double, 3, 3> jacobian;
    for (double Y : {-2., 0., 2.}) {
        trial[0] = X;
        trial[1] = Y;
        trial[2] = 0.;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(trial, residual, nullptr, params), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(metric.completePhoton(trial, params), StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(params.tau_, r);
        BOOST_CHECK_EQUAL(params.t_, r + 2. * std::log(r));
        BOOST_CHECK_EQUAL(params.E_, 1.);
        BOOST_CHECK_SMALL(params.L_ + s * X, 1e-14);
        BOOST_CHECK_SMALL(params.Q_ - (Y * Y + c * c * (X * X - spin * spin)), 1e-14);
        BOOST_CHECK_SMALL(params.photon_hit_[6] - Y, 1e-14);
        constexpr double gamma = 0.04, step = 1e-6;
        trial[2] = gamma;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(trial, residual, &jacobian, params), StatusCode::SUCCESS);
        trial[2] = gamma + step;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(trial, plus, nullptr, params), StatusCode::SUCCESS);
        trial[2] = gamma - step;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(trial, minus, nullptr, params), StatusCode::SUCCESS);
        for (int i = 0; i < 3; ++i) {
            BOOST_CHECK_SMALL(jacobian(i, 2) - (plus[i] - minus[i]) / (2. * step), 1e-7);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestFastTraceLocalScreenClosure) {
    namespace odeint = boost::numeric::odeint;
    const InfraContext context(LogLevel::OFF);
    const Schwarzschild<double> schwarzschild;
    const Kerr<double> zero_spin(0.), prograde(0.8), retrograde(-0.6);
    const Metric<double> *metrics[] = {&schwarzschild, &zero_spin, &prograde, &retrograde};
    constexpr double theta = std::numbers::pi / 3.;
    for (const auto *metric : metrics) {
        std::function<void(const State &, State &, double)> system;
        BOOST_REQUIRE_EQUAL(metric->getIntegrationSystem(system, TimeSystem::T, DynamicalSystem::HAMILTONIAN),
                            StatusCode::SUCCESS);
        for (double radius : {20., 50., R_OBSERVER}) {
            for (double phi : {0.5, 2.5}) {
                State target = makeTarget({"finite screen", 6., THETA_OBSERVER, phi, false, false, false});
                target[7] = 0.04;
                BOOST_REQUIRE_EQUAL(metric->normalizeTimelikeGeodesic(target), StatusCode::SUCCESS);
                State endpoint, photon_observer;
                double x, y, photon_emission_time;
                BOOST_REQUIRE_EQUAL(metric->fastTrace(radius, theta, std::sin(theta), std::cos(theta), target[1], target[2],
                                                      target[3], target, x, y, endpoint, photon_observer, photon_emission_time,
                                                      1e-11, 1e-11, context),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_CLOSE_FRACTION(photon_observer[0] * (1. - photon_observer[4]), radius, 1e-13);
                BOOST_CHECK_EQUAL(photon_observer[1], radius);
                BOOST_CHECK_EQUAL(photon_observer[2], theta);
                BOOST_CHECK_EQUAL(photon_observer[3], 0.);
                for (double speed : {0., 0.12}) {
                    BOOST_TEST_CONTEXT(metric->name() << " r=" << radius << " phi=" << phi << " v=" << speed) {
                        const double rotation = speed == 0. ? 0. : 0.35;
                        const View<double> view(*metric, radius, theta, rotation, speed, -0.5 * speed);
                        ublas::bounded_vector<double, 5> record;
                        BOOST_REQUIRE_EQUAL(view.trace(target, TimeSystem::T, record, 1e-11, 1e-11, false, true, context),
                                            StatusCode::SUCCESS);
                        State ray;
                        double time;
                        const double alpha = record[0] * std::cos(rotation) + record[1] * std::sin(rotation);
                        const double beta = record[1] * std::cos(rotation) - record[0] * std::sin(rotation);
                        BOOST_REQUIRE_EQUAL(view.initializePhoton(ray, time, alpha, beta), StatusCode::SUCCESS);
                        // Restore the solver's affine scale before checking each reception momentum component.
                        const double scale = ray[4];
                        BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(ray), StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(scale * (ray[4] - 1.) - (photon_observer[4] - 1.), 1e-13);
                        for (int i = 5; i < 8; ++i) {
                            BOOST_CHECK_SMALL(scale * ray[i] - photon_observer[i], 1e-10);
                        }
                        BOOST_CHECK_SMALL(record[3] - photon_emission_time, 1e-12);
                        BOOST_CHECK_CLOSE_FRACTION(
                            record[2], scale / metric->photonEnergy(target, endpoint, TimeSystem::T, TimeSystem::T), 1e-12);
                        auto stepper = odeint::make_controlled(1e-15, 1e-15, odeint::runge_kutta_fehlberg78<State>());
                        odeint::integrate_adaptive(stepper, system, ray, time, record[3], -0.1);
                        BOOST_REQUIRE_EQUAL(metric->hamiltonianToLagrangian(ray), StatusCode::SUCCESS);
                        BOOST_CHECK_SMALL(ray[1] - target[1], 2e-8);
                        BOOST_CHECK_SMALL(ray[2] - target[2], 2e-8);
                        BOOST_CHECK_SMALL(wrapToPi(ray[3] - target[3]), 2e-8);
                        const double emitted = metric->photonEnergy(target, ray, TimeSystem::T, TimeSystem::T);
                        BOOST_CHECK_CLOSE_FRACTION(record[2], 1. / emitted, 2e-9);
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestDensePhotonStaysOnAxis) {
    const Schwarzschild<double> metric;
    const View<double> view(metric, 20., 0., 0.);
    for (double theta : {0., -0., std::numbers::pi}) {
        State ray;
        ray.clear();
        ray[1] = 10.;
        ray[2] = theta;
        ray[4] = 1.;
        ray[5] = 1.;
        std::vector<PhotonPathPoint<double>> path;
        BOOST_REQUIRE_EQUAL(view.photonPath(ray, 1., ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path), StatusCode::SUCCESS);
        BOOST_REQUIRE_GT(path.size(), 2);
        for (const auto &point : path) {
            BOOST_CHECK_EQUAL(poleSign(point.photon_[2]), poleSign(theta));
            BOOST_CHECK_EQUAL(point.photon_[3], 0.);
            BOOST_CHECK_EQUAL(point.photon_[6], 0.);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestDensePhotonCrossesPole) {
    const Schwarzschild<double> metric;
    constexpr double r = 10., duration = 0.001;
    for (double sign : {1., -1.}) {
        // Cross the axis inside the final integration step in both time directions.
        const double theta = sign * 1e-6, beta = sign * 4.;
        const double s = sinTheta(theta), c = cosTheta(theta);
        double time = 0.;
        TraceParameters<double> reference(metric, time, r, r * r, theta, s, c, r, s, c, 0., 1., 0., ABSOLUTE_ACCURACY,
                                          RELATIVE_ACCURACY);
        ublas::bounded_vector<double, 3> trial, residual;
        trial[0] = 0.;
        trial[1] = beta;
        trial[2] = r + 2. * std::log(r) - duration;
        BOOST_REQUIRE_EQUAL(View<double>::photonAtTime(trial, residual, nullptr, reference), StatusCode::SUCCESS);
        const auto &target = reference.photon_hit_;
        BOOST_REQUIRE_GT(sign * target[2], 0.);
        BOOST_REQUIRE_SMALL(target[3] + std::numbers::pi, 1e-13);
        TraceParameters<double> params(metric, time, r, r * r, theta, s, c, target[1], sinTheta(target[2]), cosTheta(target[2]),
                                       0., -1., 0., ABSOLUTE_ACCURACY, RELATIVE_ACCURACY);
        ublas::bounded_vector<double, 2> screen, delta;
        screen[0] = 0.;
        screen[1] = beta;
        BOOST_REQUIRE_EQUAL(View<double>::traceToPlane(screen, delta, nullptr, params), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(time - trial[2], 1e-11);
        BOOST_CHECK_SMALL(delta[0], 1e-11);
        BOOST_CHECK_SMALL(delta[1], 1e-11);
        BOOST_CHECK_LT(sign * params.photon_hit_[6], 0.);

        const View<double> view(metric, r, theta, 0.);
        std::vector<PhotonPathPoint<double>> path;
        BOOST_REQUIRE_EQUAL(view.photonPath(params.photon_hit_, duration, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path),
                            StatusCode::SUCCESS);
        State expected;
        BOOST_REQUIRE_EQUAL(metric.initializePhoton(expected, time, 0., beta, r, r * r, theta, s), StatusCode::SUCCESS);
        auto endpoint = path.back().photon_;
        sphericalToCartesian(expected);
        sphericalToCartesian(endpoint);
        for (int i : {1, 2, 3, 5, 6, 7}) {
            BOOST_CHECK_SMALL(endpoint[i] - expected[i], 1e-11);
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

    double alpha = 0., beta = 0., photon_emission_time = 0.;
    State target_photon, photon_observer;
    InfraContext context(LogLevel::OFF);
    BOOST_REQUIRE_EQUAL(metric.fastTrace(OBSERVER_RADIUS, OBSERVER_THETA, std::sin(OBSERVER_THETA), std::cos(OBSERVER_THETA),
                                         target[1], target[2], target[3], target, alpha, beta, target_photon, photon_observer,
                                         photon_emission_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, context),
                        StatusCode::SUCCESS);

    std::vector<PhotonPathPoint<double>> path;
    const double propagation_time = OBSERVER_RADIUS + 2. * std::log(OBSERVER_RADIUS) - photon_emission_time;
    BOOST_REQUIRE_EQUAL(view.photonPath(target_photon, propagation_time, ABSOLUTE_ACCURACY, RELATIVE_ACCURACY, path),
                        StatusCode::SUCCESS);
    BOOST_REQUIRE_GT(path.size(), 2);
    BOOST_CHECK_SMALL(path.front().coordinate_time_, 1e-14);
    BOOST_CHECK_CLOSE_FRACTION(path.back().coordinate_time_, propagation_time, 1e-10);
    BOOST_CHECK_SMALL(path.front().photon_[1] - TARGET_RADIUS, 1e-8);
    BOOST_CHECK_SMALL(wrapToPi(path.front().photon_[3] - target[3]), 1e-8);
    BOOST_CHECK_CLOSE_FRACTION(path.front().photon_[4], target_photon[4], 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(path.back().photon_[0], photon_observer[0], 1e-10);
    BOOST_CHECK_SMALL(path.back().photon_[1] - OBSERVER_RADIUS, 1e-8);
    BOOST_CHECK_SMALL(path.back().photon_[2] - OBSERVER_THETA, 1e-8);
    BOOST_CHECK_SMALL(wrapToPi(path.back().photon_[3]), 1e-8);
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
