/**
 * @file
 * @brief Observer frames, photon trajectories, magnification and shadow boundaries.
 */

#pragma once

#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <boost/algorithm/algorithm.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "file/file.hpp"
#include "infra/infra_context.hpp"
#include "infra/log.hpp"
#include "infra/progress.hpp"
#include "infra/status.hpp"
#include "math/constants.hpp"
#include "math/geometry.hpp"
#include "math/solver/system/gauss_newton.hpp"
#include "metric/metric.hpp"

namespace sbody {
/**
 * @brief One sampled point on a traced photon path.
 *
 * The photon state uses Lagrangian coordinates and TimeSystem::T. In
 * particular, photon[0] is the affine parameter and photon[4] is
 * d(affine parameter)/dt.
 */
template <typename T>
struct PhotonPathPoint {
    /// Coordinate time along the path.
    T coordinate_time_;
    /// Photon position and velocity in Lagrangian coordinates.
    boost::numeric::ublas::bounded_vector<T, 8> photon_;
};

template <typename T>
struct TraceParameters {
    const Metric<T> &metric_;
    std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &, boost::numeric::ublas::bounded_vector<T, 8> &,
                       const T)>
        integration_system_;
    T &photon_emission_time_;
    /// Hamiltonian for photonAtTime, Lagrangian for traceToPlane.
    boost::numeric::ublas::bounded_vector<T, 8> photon_hit_;
    bool photon_hit_valid_ = false;
    const T r_, r2_;
    const T theta_obs_, sin_theta_obs_, cos_theta_obs_;
    const T r_obj_, x_obj_, y_obj_, z_obj_;
    const T t_final_;
    const T absolute_accuracy_;
    const T relative_accuracy_;
    TraceParameters(const Metric<T> &metric, T &photon_emission_time, T r, T r2, T theta_obs, T sin_theta_obs, T cos_theta_obs,
                    T r_obj, T sin_theta_obj, T cos_theta_obj, T sin_phi_obj, T cos_phi_obj, T t_final, T absolute_accuracy,
                    T relative_accuracy)
        : metric_(metric), photon_emission_time_(photon_emission_time), r_(r), r2_(r2), theta_obs_(theta_obs),
          sin_theta_obs_(sin_theta_obs), cos_theta_obs_(cos_theta_obs), r_obj_(r_obj),
          x_obj_(r_obj * sin_theta_obj * cos_phi_obj), y_obj_(r_obj * sin_theta_obj * sin_phi_obj),
          z_obj_(r_obj * cos_theta_obj), t_final_(t_final), absolute_accuracy_(absolute_accuracy),
          relative_accuracy_(relative_accuracy) {
        // An empty callback marks numerical tracing as unavailable.
        (void)metric.getIntegrationSystem(integration_system_, TimeSystem::T, DynamicalSystem::HAMILTONIAN);
    }
};
template <typename T>
class View {
  protected:
    const Metric<T> &metric_;
    std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &, boost::numeric::ublas::bounded_vector<T, 8> &,
                       const T)>
        integration_system_;
    /// Distance to the center black hole
    const T r_;
    /// Square of the distance to the center black hole
    const T r2_;
    /// Observer polar angle relative to the z axis.
    const T theta_;
    /// Sine of the observer polar angle.
    const T sin_theta_;
    /// Cosine of the observer polar angle.
    const T cos_theta_;
    /// Screen rotation angle in radians.
    const T iota_;
    /// Sine of the screen rotation angle.
    const T sin_iota_;
    /// Cosine of the screen rotation angle.
    const T cos_iota_;
    /// Position and velocity of the observer.
    boost::numeric::ublas::bounded_vector<T, 8> position_;
    /// Orthonormal basis vectors as rows in Metric::localInertialFrame order, before screen rotation.
    boost::numeric::ublas::bounded_matrix<T, 4, 4> observer_frame_;
    boost::numeric::ublas::bounded_matrix<T, 4, 4> observer_dual_frame_;
    int observer_frame_status_;
    /// Shift both ends of the backward integration window by the asymptotic logarithmic delay.
    const T observer_time_offset_;
    /// Lower coordinate-time limit for backward integration.
    const T t_final_;

  public:
    /**
     * @brief Set up the observer and the orientation of the screen.
     *
     * @param metric Spacetime metric for the observer and photon rays.
     * @param r Observer radius.
     * @param theta Observer polar angle in radians.
     * @param iota Screen rotation angle in radians.
     * @param v_alpha Observer transverse velocity along the horizontal screen axis.
     * @param v_beta Observer transverse velocity along the vertical screen axis.
     */
    View(const Metric<T> &metric, T r, T theta, T iota, T v_alpha = 0.0, T v_beta = 0.0)
        : metric_(metric), r_(r), r2_(r * r), theta_(mapTheta(theta)), sin_theta_(sinTheta(theta_)),
          cos_theta_(cosTheta(theta_)), iota_(iota), sin_iota_([iota]() -> T {
              using std::sin;
              return sin(iota);
          }()),
          cos_iota_([iota]() -> T {
              using std::cos;
              return cos(iota);
          }()),
          observer_time_offset_(r > 0. ? 2. * log(r) : 0.), t_final_(observer_time_offset_ - 2e4) {
        using std::atan2, std::hypot;
        position_[0] = 0.0;
        position_[1] = r_;
        position_[2] = theta_;
        position_[4] = 1.0;
        position_[5] = 0.0;
        T v_y = v_alpha * cos_iota_ + v_beta * sin_iota_, v_xz = v_beta * cos_iota_ - v_alpha * sin_iota_;
        if (const int pole = poleSign(theta_); pole != 0) {
            const T v = hypot(v_y, v_xz);
            position_[3] = v == 0. ? T{0.} : atan2(-v_y, pole * v_xz);
            position_[6] = pole * v / r_;
            position_[7] = 0.0;
        } else {
            position_[3] = 0.0;
            position_[6] = v_xz / r_;
            position_[7] = -v_y / (r * sin_theta_);
        }
        observer_frame_status_ = metric_.normalizeTimelikeGeodesic(position_);
        if (observer_frame_status_ == StatusCode::SUCCESS) {
            observer_frame_status_ =
                metric_.localInertialFrame(position_, TimeSystem::T, observer_frame_, observer_dual_frame_);
        }
        if (observer_frame_status_ != StatusCode::SUCCESS) {
            observer_frame_.clear();
            observer_dual_frame_.clear();
        }
        // A metric may provide fastTrace without a Hamiltonian system.
        (void)metric_.getIntegrationSystem(integration_system_, TimeSystem::T, DynamicalSystem::HAMILTONIAN);
        // record[0] = alpha * cos_iota_ - beta * sin_iota_; // alpha
        // record[1] = beta * cos_iota_ + alpha * sin_iota_; // beta
    }

    /**
     * @brief Initialize a future-directed photon with unit energy in the observer frame.
     * The unrotated local screen has axes -e_phi and +e_theta and focal length r.
     *
     * @param[out] photon Initial photon state with affine parameter `r_obs / E`, where `E = -p_t`.
     * @param[out] photon_time Initial coordinate time, t_obs = r_obs + 2 log(r_obs) in units of M.
     * @param alpha x position of the target in the observer's view.
     * @param beta y position of the target in the observer's view.
     * @param dynamics Global representation of the returned T-system state.
     * @return `StatusCode::SUCCESS` or the first initialization error.
     */
    int initializePhoton(boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T alpha, T beta,
                         DynamicalSystem dynamics = DynamicalSystem::LAGRANGIAN) const {
        using std::hypot, std::isfinite;
        if (observer_frame_status_ != StatusCode::SUCCESS) {
            return observer_frame_status_;
        }
        const T length = hypot(r_, hypot(alpha, beta));
        if (!(r_ > 0.) || !isfinite(length)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T inv_length = 1. / length;
        photon[1] = r_;
        photon[2] = theta_;
        photon[3] = 0.;
        photon[4] = 1.;
        photon[5] = r_ * inv_length;
        photon[6] = beta * inv_length;
        photon[7] = -alpha * inv_length;
        if (int status =
                Metric<T>::momentumToGlobalFrame(photon, observer_frame_, observer_dual_frame_, TimeSystem::T, dynamics);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (dynamics == DynamicalSystem::LAGRANGIAN && !(photon[4] > 0.)) {
            return StatusCode::NUMERIC_ERROR;
        }
        const T E = metric_.energy(photon, TimeSystem::T, dynamics);
        if (E == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        photon[0] = r_ / E;
        photon_time = r_ + observer_time_offset_;
        return isfinite(E) && isfinite(photon[0]) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
    }

    /// Project a received T-system state onto the unrotated screen of initializePhoton.
    /// The returned local energy retains the input affine scale.
    /// @param photon_observer Photon state at reception.
    /// @param[out] alpha Horizontal screen coordinate.
    /// @param[out] beta Vertical screen coordinate.
    /// @param[out] observer_photon_energy Energy measured by the observer.
    /// @param dynamics Representation of the received state.
    int photonOnScreen(const boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &alpha, T &beta,
                       T &observer_photon_energy, DynamicalSystem dynamics = DynamicalSystem::LAGRANGIAN) const {
        using std::isfinite;
        if (observer_frame_status_ != StatusCode::SUCCESS) {
            return observer_frame_status_;
        }
        auto local = photon_observer;
        if (int status = Metric<T>::momentumToLocalFrame(local, observer_frame_, observer_dual_frame_, TimeSystem::T, dynamics);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (!(local[5] > 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        alpha = -r_ * local[7] / local[5];
        beta = r_ * local[6] / local[5];
        observer_photon_energy = local[4];
        if (!isfinite(alpha) || !isfinite(beta) || !isfinite(observer_photon_energy) || observer_photon_energy <= 0.) {
            return StatusCode::NUMERIC_ERROR;
        }
        return StatusCode::SUCCESS;
    }

    /**
     * @brief Trace a photon from the object to the observer.
     *
     * @param position Eight-component state of the emitting object.
     * @param object_time Time variable used by the object state.
     * @param[out] record Screen coordinates, Doppler factor, emission time and magnification, in that order.
     *                    The reception time is r_obs + 2 log(r_obs).
     * @param absolute_accuracy Absolute tolerance for ray tracing.
     * @param relative_accuracy Relative tolerance for ray tracing.
     * @param calculate_magnification Whether to compute magnification. If false, the last entry remains NaN.
     * @param fast_trace_only If true, return a fast-tracing failure without attempting numerical integration.
     * @param infra_context Runtime context for tracing and diagnostics.
     * @return `StatusCode::SUCCESS` or the first error from tracing or magnification.
     */
    int trace(const boost::numeric::ublas::bounded_vector<T, 8> &position, TimeSystem object_time,
              boost::numeric::ublas::bounded_vector<T, 5> &record, T absolute_accuracy, T relative_accuracy,
              bool calculate_magnification, bool fast_trace_only, const InfraContext &infra_context) const {
        namespace ublas = boost::numeric::ublas;
        using std::atan2, std::cos, std::hypot, std::sin, std::sqrt;
        T alpha, beta;
        ublas::bounded_vector<T, 8> photon_object, photon_observer;
        T photon_emission_time;
        int status = StatusCode::SUCCESS;
        try {
            status = metric_.fastTrace(r_, theta_, sin_theta_, cos_theta_, position[1], position[2], position[3], position,
                                       alpha, beta, photon_object, photon_observer, photon_emission_time, absolute_accuracy,
                                       relative_accuracy, infra_context);
        } catch (...) {
            status = StatusCode::FAILURE;
        }
        if (status == StatusCode::SUCCESS) {
            status = photonInformation(position, object_time, record, photon_object, photon_emission_time, alpha, beta,
                                       photon_observer[1] != 0. ? &photon_observer : nullptr);
            if (status != StatusCode::SUCCESS) {
                return status;
            }
            return calculate_magnification ? magnification(position, object_time, record[4], photon_object, record[2])
                                           : StatusCode::SUCCESS;
        }
        if (fast_trace_only) {
            return status;
        }
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        const T r_object = position[1], sin_theta_object = sinTheta(position[2]), cos_theta_object = cosTheta(position[2]),
                sin_phi_object = sin(position[3]), cos_phi_object = cos(position[3]);
        if (r_object <= 3.) {
            infra_context.logger_.warning("Object orbit radius = {}", formatScalar(r_object, 6));
            if (r_object <= 0.) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
        }
        // [RYT-01] formulas/ryt/ray.py
        const T cos_observer_object = sin_theta_ * sin_theta_object * cos_phi_object + cos_theta_ * cos_theta_object;
        // [RYT-02] formulas/ryt/ray.py
        const T alpha_coefficient = sin_theta_object * sin_phi_object,
                beta_coefficient = cos_theta_object * sin_theta_ - sin_theta_object * cos_phi_object * cos_theta_,
                sin_observer_object = hypot(alpha_coefficient, beta_coefficient),
                theta_observer_object = atan2(sin_observer_object, cos_observer_object);
        ublas::bounded_vector<T, 2> alpha_beta_initial_value;
        if (cos_observer_object == -1.) {
            infra_context.logger_.warning("Object behind black hole, cos(theta) = {}\n", formatScalar(cos_observer_object, 6));
            alpha_beta_initial_value[0] = 2. * sqrt(r_object);
            alpha_beta_initial_value[1] = 0.;
        } else if (sin_observer_object == 0.) {
            alpha_beta_initial_value[0] = 0.;
            alpha_beta_initial_value[1] = 0.;
        } else { // initial guessing
            T effective_radius;
            if (theta_observer_object < boost::math::constants::half_pi<T>()) {
                effective_radius =
                    r_object + power3(theta_observer_object / boost::math::constants::half_pi<T>()) / sin_observer_object;
            } else {
                // b-r*sin(theta)=(b-1.)*(2.*theta/pi-1.)+1.+(b-4.)/pi*sin(theta*2.)
                // b=(r*sin(theta)*boost::math::constants::pi<T>()+M_2_PI-2.*theta-8.*sin(theta)*cos(theta))/(2.*(boost::math::constants::pi<T>()t::math::constants::pi<T>()-theta-sin(theta)*cos(theta)))
                effective_radius =
                    1. / sin_observer_object +
                    (boost::math::constants::half_pi<T>() * r_object - 3. * cos_observer_object) /
                        (boost::math::constants::pi<T>() - theta_observer_object - sin_observer_object * cos_observer_object);
            }
            alpha_beta_initial_value[0] = effective_radius * alpha_coefficient;
            alpha_beta_initial_value[1] = effective_radius * beta_coefficient;
        }
        TraceParameters trace_parameters(metric_, photon_emission_time, r_, r2_, theta_, sin_theta_, cos_theta_, position[1],
                                         sin_theta_object, cos_theta_object, sin_phi_object, cos_phi_object, t_final_,
                                         absolute_accuracy, relative_accuracy);
        GaussNewtonSolver<T, 2, TraceParameters<T>> alpha_beta_solver(traceToPlane, trace_parameters);
        if (status = alpha_beta_solver.set(alpha_beta_initial_value); status != StatusCode::SUCCESS) {
            return status;
        }
        if (status = alpha_beta_solver.solve(r_object * boost::math::tools::root_epsilon<double>(), 256);
            status != StatusCode::SUCCESS) {
            return status;
        }
        // DNewtonRotationMultiFunctionSolver<T, 2, TraceParameters<T>> alpha_beta_rotation_solver(TraceToPlane,
        // trace_parameters); if (alpha_beta_rotation_solver.Set(alpha_beta_initial_value, theta_, sin_theta_, cos_theta_,
        // r_object, sin_theta_object, cos_theta_object, position[3], sin_phi_object, cos_phi_object, SPIN_CENTER_OFFSET *
        // metric_->a_ * sin_theta_object / r_object, 0., true) != StatusCode::SUCCESS ||
        // alpha_beta_rotation_solver.solve(r_object * boost::math::tools::root_epsilon<double>()) != StatusCode::SUCCESS) {
        // 	DNewtonTranslationMultiFunctionSolver<T, 2, TraceParameters<T>> alpha_beta_translation_solver(TraceToPlane,
        // trace_parameters); 	if (alpha_beta_translation_solver.Set(alpha_beta_rotation_solver.Root(), theta_, sin_theta_,
        // cos_theta_, r_object, sin_theta_object, cos_theta_object, position[3], sin_phi_object, cos_phi_object, true) !=
        // StatusCode::SUCCESS || alpha_beta_translation_solver.solve(r_object * boost::math::tools::root_epsilon<double>()) !=
        // StatusCode::SUCCESS) { 		DirectionMultiFunctionSolver<T, 2, TraceParameters<T>>
        // alpha_beta_direction_solver(TraceToPlane, trace_parameters); 		if (status =
        // alpha_beta_direction_solver.Set(alpha_beta_translation_solver.Root()); status != StatusCode::SUCCESS)
        // return status; 		if (status = alpha_beta_direction_solver.solve(r_object *
        // boost::math::tools::root_epsilon<double>()); status != StatusCode::SUCCESS) 			return status;
        // alpha = alpha_beta_direction_solver.Root()(0); 		beta = alpha_beta_direction_solver.Root()(1); 	} else {
        // alpha = alpha_beta_translation_solver.Root()(0); 		beta = alpha_beta_translation_solver.Root()(1);
        // 	}
        // } else {
        // 	alpha = alpha_beta_rotation_solver.Root()(0);
        // 	beta = alpha_beta_rotation_solver.Root()(1);
        // }
        alpha = alpha_beta_solver.root()[0];
        beta = alpha_beta_solver.root()[1];
        if (!trace_parameters.photon_hit_valid_) {
            return StatusCode::NUMERIC_ERROR;
        }
        photon_object = trace_parameters.photon_hit_;
        // Recover the received state from the numerical solver's coordinate slopes.
        T arrival_time;
        if (int result = metric_.initializePhoton(photon_observer, arrival_time, alpha, beta, r_, r2_, theta_, sin_theta_);
            result != StatusCode::SUCCESS) {
            return result;
        }
        if (int result = metric_.lagrangianToHamiltonian(photon_observer); result != StatusCode::SUCCESS) {
            return result;
        }
        status = photonInformation(position, object_time, record, photon_object, photon_emission_time, alpha, beta,
                                   &photon_observer);
        if (status != StatusCode::SUCCESS) {
            return status;
        }
        return calculate_magnification ? magnification(position, object_time, record[4], photon_object, record[2])
                                       : StatusCode::SUCCESS;
    }

    /**
     * @brief Trace a photon path by retaining accepted dense-output steps.
     *
     * The returned path starts at the target at coordinate time zero and ends
     * at the observer after one positive lookback time. Consecutive accepted
     * adaptive steps are retained directly; no additional uniform or
     * physically weighted resampling is applied.
     *
     * @param target_photon target photon state in Lagrangian coordinates and TimeSystem::T
     * @param propagation_time positive coordinate time from the target to the observer
     * @param absolute_accuracy absolute integration accuracy
     * @param relative_accuracy relative integration accuracy
     * @param[out] results Photon path, replaced on success.
     * @return `StatusCode::SUCCESS` or a path integration error.
     */
    int photonPath(const boost::numeric::ublas::bounded_vector<T, 8> &target_photon, T propagation_time, T absolute_accuracy,
                   T relative_accuracy, std::vector<PhotonPathPoint<T>> &results) const {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::isfinite;
        if (!isfinite(propagation_time) || propagation_time <= 0.) {
            return StatusCode::INVALID_ARGUMENT;
        }
        for (const T value : target_photon) {
            if (!isfinite(value)) {
                return StatusCode::INVALID_ARGUMENT;
            }
        }
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        ublas::bounded_vector<T, 8> photon = target_photon;
        if (int status = metric_.normalizeNullGeodesic(photon, abs(target_photon[4])); status != StatusCode::SUCCESS) {
            return status;
        }
        if (int status = metric_.lagrangianToHamiltonian(photon); status != StatusCode::SUCCESS) {
            return status;
        }
        auto integration_stepper = boost::numeric::odeint::make_dense_output(
            absolute_accuracy, relative_accuracy, boost::numeric::odeint::runge_kutta_dopri5<ublas::bounded_vector<T, 8>, T>());
        integration_stepper.initialize(photon, 0., 0.01 * target_photon[1]);
        T last_theta = photon[2], time_upper = 0.;
        std::vector<PhotonPathPoint<T>> trajectory;
        trajectory.push_back({0., photon});
        bool hit_observer = false;
        constexpr std::size_t MAX_PATH_STEPS = 10'000;
        std::size_t step_count = 0;
        for (; time_upper < propagation_time && step_count < MAX_PATH_STEPS; ++step_count) {
            try {
                integration_stepper.do_step(std::cref(integration_system_));
            } catch (const std::exception &) {
                return StatusCode::FAILURE;
            }
            time_upper = integration_stepper.current_time();
            const ublas::bounded_vector<T, 8> &photon_state = integration_stepper.current_state();
            if (!isfinite(photon_state[1]) || photon_state[1] <= 2.) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            if (std::ranges::any_of(photon_state, [](T value) { return !isfinite(value); })) {
                return StatusCode::NUMERIC_ERROR;
            }
            if (time_upper >= propagation_time) {
                ublas::bounded_vector<T, 8> photon_hit;
                integration_stepper.calc_state(propagation_time, photon_hit);
                mapTheta(photon_hit, last_theta);
                trajectory.push_back({propagation_time, photon_hit});
                hit_observer = true;
                break;
            }
            denseStepperMapTheta(integration_stepper, last_theta);
            trajectory.push_back({integration_stepper.current_time(), integration_stepper.current_state()});
        }
        if (!hit_observer) {
            return step_count >= MAX_PATH_STEPS ? StatusCode::MAX_ITERATIONS_EXCEEDED : StatusCode::NUMERIC_ERROR;
        }
        std::vector<PhotonPathPoint<T>> output;
        output.reserve(trajectory.size());
        for (const PhotonPathPoint<T> &point : trajectory) {
            ublas::bounded_vector<T, 8> lagrangian_photon = point.photon_;
            if (int status = metric_.hamiltonianToLagrangian(lagrangian_photon); status != StatusCode::SUCCESS) {
                return status;
            }
            output.push_back({point.coordinate_time_, std::move(lagrangian_photon)});
        }
        results = std::move(output);
        return StatusCode::SUCCESS;
    }

    /**
     * @brief Trace back to a specified coordinate time and evaluate the Cartesian endpoint minus the target.
     *
     * @param alpha_beta_time Screen coordinates and coordinate time from t_final_ through reception, inclusive.
     * @param[out] residual Cartesian position residual in x, y, z order.
     * @param[out] jacobian If non-null, receives the Cartesian coordinate velocity in column 2 only.
     * @param[in,out] params Tracing inputs. On success, caches the Hamiltonian endpoint and time relative to the
     *                       observer, even for a miss.
     */
    static int photonAtTime(const boost::numeric::ublas::bounded_vector<T, 3> &alpha_beta_time,
                            boost::numeric::ublas::bounded_vector<T, 3> &residual,
                            boost::numeric::ublas::bounded_matrix<T, 3, 3> *jacobian, TraceParameters<T> &params) {
        namespace odeint = boost::numeric::odeint;
        using std::cos, std::sin;
        params.photon_hit_valid_ = false;
        const T alpha = alpha_beta_time[0], beta = alpha_beta_time[1], end_time = alpha_beta_time[2];
        if (!std::ranges::all_of(alpha_beta_time, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (end_time < params.t_final_) {
            return StatusCode::INVALID_ARGUMENT;
        }
        if (!params.integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        T photon_time;
        boost::numeric::ublas::bounded_vector<T, 8> photon;
        if (int status = params.metric_.initializePhoton(photon, photon_time, alpha, beta, params.r_, params.r2_,
                                                         params.theta_obs_, params.sin_theta_obs_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (end_time > photon_time) {
            return StatusCode::INVALID_ARGUMENT;
        }
        if (int status = params.metric_.lagrangianToHamiltonian(photon); status != StatusCode::SUCCESS) {
            return status;
        }
        auto stepper =
            odeint::make_controlled(params.absolute_accuracy_, params.relative_accuracy_,
                                    odeint::runge_kutta_fehlberg78<boost::numeric::ublas::bounded_vector<T, 8>, T>());
        T h = -0.01 * params.r_, last_theta = photon[2];
        constexpr std::size_t MAX_PATH_STEPS = 10'000;
        for (std::size_t step = 0; photon_time > end_time; ++step) {
            if (step >= MAX_PATH_STEPS) {
                return StatusCode::MAX_ITERATIONS_EXCEEDED;
            }
            // Limit far-field steps to resolve the accumulated coordinate delay.
            if (h < -0.1 * photon[1]) {
                h = -0.1 * photon[1];
            }
            const bool final_step = h <= end_time - photon_time;
            if (final_step) {
                h = end_time - photon_time;
            }
            if (photon_time + h == photon_time) {
                return StatusCode::STEP_SIZE_TOO_SMALL;
            }
            try {
                if (stepper.try_step(std::cref(params.integration_system_), photon, photon_time, h) == odeint::fail) {
                    continue;
                }
            } catch (const std::exception &) {
                return StatusCode::FAILURE;
            }
            if (!std::ranges::all_of(photon, boost::math::isfinite<T>)) {
                return StatusCode::NUMERIC_ERROR;
            }
            if (photon[1] <= 0.) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            mapTheta(photon, last_theta);
            if (final_step) {
                break;
            }
        }
        const T cylindrical_radius = photon[1] * sinTheta(photon[2]);
        residual[0] = cylindrical_radius * cos(photon[3]) - params.x_obj_;
        residual[1] = cylindrical_radius * sin(photon[3]) - params.y_obj_;
        residual[2] = photon[1] * cosTheta(photon[2]) - params.z_obj_;
        if (!std::ranges::all_of(photon, boost::math::isfinite<T>) ||
            !std::ranges::all_of(residual, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (jacobian) {
            auto endpoint = photon;
            if (int status = params.metric_.hamiltonianToLagrangian(endpoint); status != StatusCode::SUCCESS) {
                return status;
            }
            sphericalToCartesian(endpoint);
            for (std::size_t i = 0; i < 3; ++i) {
                (*jacobian)(i, 2) = endpoint[i + 5];
            }
        }
        params.photon_hit_ = photon;
        params.photon_emission_time_ = end_time;
        params.photon_hit_valid_ = true;
        return StatusCode::SUCCESS;
    }

    static int traceToPlane(const boost::numeric::ublas::bounded_vector<T, 2> &alpha_beta,
                            boost::numeric::ublas::bounded_vector<T, 2> &delta_apparent_alpha_beta,
                            boost::numeric::ublas::bounded_matrix<T, 2, 2> *, TraceParameters<T> &params) {
        using std::abs, std::cos, std::isfinite, std::sin;
        // [RYT-03] formulas/ryt/ray.py
        T alpha = alpha_beta[0], beta = alpha_beta[1];
        if (!isfinite(alpha) || !isfinite(beta)) {
            return StatusCode::NUMERIC_ERROR;
        }
        params.photon_hit_valid_ = false;
        if (!params.integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        T photon_time;
        boost::numeric::ublas::bounded_vector<T, 8> integration_photon;
        if (int status = params.metric_.initializePhoton(integration_photon, photon_time, alpha, beta, params.r_, params.r2_,
                                                         params.theta_obs_, params.sin_theta_obs_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (int status = params.metric_.lagrangianToHamiltonian(integration_photon); status != StatusCode::SUCCESS) {
            return status;
        }
        T h = -0.01 * params.r_, last_h;
#ifdef SBODY_RELEASE
        auto wall_clock_start_time = std::chrono::steady_clock::now();
#endif
        auto integration_stepper = boost::numeric::odeint::make_dense_output(
            params.absolute_accuracy_, params.relative_accuracy_,
            boost::numeric::odeint::runge_kutta_dopri5<boost::numeric::ublas::bounded_vector<T, 8>, T>());
        integration_stepper.initialize(integration_photon, photon_time, h);
        T photon_last_theta = integration_photon[2], photon_hit_time, photon_hit_time_lower_bound,
          photon_hit_time_upper_bound = photon_time;
        constexpr std::size_t MAX_PATH_STEPS = 10'000;
        std::size_t step_count = 0;
        for (; photon_hit_time_upper_bound > params.t_final_ && step_count < MAX_PATH_STEPS; ++step_count) {
            try {
                integration_stepper.do_step(std::cref(params.integration_system_));
            } catch (const std::exception &e) {
                return StatusCode::FAILURE;
            }
            auto photon_state = integration_stepper.current_state();
            if (std::ranges::any_of(photon_state, [](T value) { return !isfinite(value); })) {
                return StatusCode::NUMERIC_ERROR;
            }
            // Keep the dense interpolant intact. Each sample starts in the same chart as the step.
            T sample_theta = photon_last_theta;
            mapTheta(photon_state, sample_theta);
            if (const T cos_observer_object_photon =
                    (params.x_obj_ - photon_state[1] * sinTheta(photon_state[2]) * cos(photon_state[3])) *
                        params.sin_theta_obs_ +
                    (params.z_obj_ - photon_state[1] * cosTheta(photon_state[2])) * params.cos_theta_obs_;
                cos_observer_object_photon >= 0.) {
                // photon goes through the plane of the object
                photon_hit_time_lower_bound = integration_stepper.current_time();
                boost::numeric::ublas::bounded_vector<T, 8> photon_hit_state;
                while (true) {
                    photon_hit_time = 0.5 * (photon_hit_time_upper_bound + photon_hit_time_lower_bound);
                    integration_stepper.calc_state(photon_hit_time, photon_hit_state);
                    sample_theta = photon_last_theta;
                    mapTheta(photon_hit_state, sample_theta);
                    if (photon_hit_time == photon_hit_time_lower_bound || photon_hit_time == photon_hit_time_upper_bound) {
                        break;
                    }
                    if ((params.x_obj_ - photon_hit_state[1] * sinTheta(photon_hit_state[2]) * cos(photon_hit_state[3])) *
                                params.sin_theta_obs_ +
                            (params.z_obj_ - photon_hit_state[1] * cosTheta(photon_hit_state[2])) * params.cos_theta_obs_ >
                        0.) {
                        photon_hit_time_lower_bound = photon_hit_time;
                    } else {
                        photon_hit_time_upper_bound = photon_hit_time;
                    }
                }
                // photon in the same plane with the object
                params.photon_emission_time_ = photon_hit_time;
                params.photon_hit_ = photon_hit_state;
                if (int status = params.metric_.hamiltonianToLagrangian(params.photon_hit_); status != StatusCode::SUCCESS) {
                    return status;
                }
                params.photon_hit_valid_ = true;
                delta_apparent_alpha_beta[0] =
                    params.y_obj_ - photon_hit_state[1] * sinTheta(photon_hit_state[2]) * sin(photon_hit_state[3]);
                delta_apparent_alpha_beta[1] =
                    (params.z_obj_ - photon_hit_state[1] * cosTheta(photon_hit_state[2])) * params.sin_theta_obs_ -
                    (params.x_obj_ - photon_hit_state[1] * sinTheta(photon_hit_state[2]) * cos(photon_hit_state[3])) *
                        params.cos_theta_obs_;
                return StatusCode::SUCCESS;
            }
            // photon fall into the BH
            if (abs(photon_state[5]) * boost::math::tools::root_epsilon<T>() > 1.) {
                delta_apparent_alpha_beta[0] = 1.1;
                return StatusCode::SCALING_REQUIRED;
            }
#ifdef SBODY_RELEASE
            if (std::chrono::steady_clock::now() - wall_clock_start_time > std::chrono::milliseconds(100)) {
                delta_apparent_alpha_beta[0] = 1.1;
                return StatusCode::COMPUTATION_TIMEOUT;
            }
#endif
            // photon has not reached the plane of the object
            photon_hit_time_upper_bound = integration_stepper.current_time();
            denseStepperMapTheta(integration_stepper, photon_last_theta);
        }
        // photon failed to hit the plane, the impact params need to be larger
        delta_apparent_alpha_beta[0] = 1.01;
        return step_count >= MAX_PATH_STEPS ? StatusCode::MAX_ITERATIONS_EXCEEDED : StatusCode::SCALING_REQUIRED;
    }

    // [OBS-01] formulas/obs/obs.py
    int photonInformation(const boost::numeric::ublas::bounded_vector<T, 8> &position, TimeSystem object_time,
                          boost::numeric::ublas::bounded_vector<T, 5> &record,
                          const boost::numeric::ublas::bounded_vector<T, 8> &photon, T photon_emission_time, T alpha, T beta,
                          const boost::numeric::ublas::bounded_vector<T, 8> *photon_observer = nullptr) const {
        using std::isfinite;
        T observer_photon_energy;
        if (photon_observer) {
            if (int status =
                    photonOnScreen(*photon_observer, alpha, beta, observer_photon_energy, DynamicalSystem::HAMILTONIAN);
                status != StatusCode::SUCCESS) {
                return status;
            }
        } else {
            // The post-Newtonian straight-line model uses a coordinate screen and reception at r_obs.
            photon_emission_time += observer_time_offset_;
            boost::numeric::ublas::bounded_vector<T, 8> initial_photon;
            T initial_photon_time;
            if (int status =
                    metric_.initializePhoton(initial_photon, initial_photon_time, alpha, beta, r_, r2_, theta_, sin_theta_);
                status != StatusCode::SUCCESS) {
                return status;
            }
            observer_photon_energy = metric_.photonEnergy(position_, initial_photon, TimeSystem::T, TimeSystem::T);
            if (!isfinite(alpha) || !isfinite(beta) || !isfinite(observer_photon_energy) || observer_photon_energy <= 0.) {
                return StatusCode::NUMERIC_ERROR;
            }
        }
        // Both endpoints use the same affine scale. Their energy ratio is invariant under rescaling.
        const T emitted_energy = metric_.photonEnergy(position, photon, object_time, TimeSystem::T);
        if (!isfinite(emitted_energy) || emitted_energy <= 0.) {
            return StatusCode::NUMERIC_ERROR;
        }
        record[0] = alpha * cos_iota_ - beta * sin_iota_;    // alpha
        record[1] = beta * cos_iota_ + alpha * sin_iota_;    // beta
        record[2] = observer_photon_energy / emitted_energy; // Doppler factor g
        record[3] = photon_emission_time;                    // emission time with t_obs = r_obs + 2 log(r_obs)
        record[4] = std::numeric_limits<T>::quiet_NaN();     // magnification is optional
        return StatusCode::SUCCESS;
    }

    /**
     * @brief Calculate the magnification of the object.
     *
     * @param position 8 dimensional vector
     * @param object_time time system of the object
     * @param[out] magnification Magnification computed from the photon cone.
     * @param photon 8 dimensional vector of the photon traced to the object
     * @param doppler_factor Doppler factor `g = 1/(1+z)` of the photon
     * @return `StatusCode::SUCCESS` or a magnification error.
     */
    // [OBS-02] formulas/obs/obs.py
    int magnification(const boost::numeric::ublas::bounded_vector<T, 8> &position, TimeSystem object_time, T &magnification,
                      const boost::numeric::ublas::bounded_vector<T, 8> &photon, T doppler_factor) const {
        using std::cos, std::isfinite, std::sin, std::sqrt;
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        namespace ublas = boost::numeric::ublas;
        boost::numeric::odeint::controlled_runge_kutta<
            boost::numeric::odeint::runge_kutta_fehlberg78<ublas::bounded_vector<T, 8>, T>>
            integration_stepper;
        ublas::bounded_matrix<T, 4, 4> gmunu; // object local metric tensor
        ublas::bounded_matrix<T, 4, 4> frame, dual_frame;
        ublas::bounded_vector<T, 4> photon_transform; // photon in TimeSystem TAU
        ublas::bounded_vector<T, 4> photon_in_object_frame_cartesian, photon_in_object_frame_spherical;
        metric_.metricTensor(position, gmunu);
        if (int status = metric_.localInertialFrame(position, object_time, frame, dual_frame); status != StatusCode::SUCCESS) {
            return status;
        }
        ublas::bounded_matrix<T, 4, 4> coordinate_gmunu = ublas::prod(frame, gmunu);
        std::copy(photon.begin() + 5, photon.end(), photon_transform.begin() + 1);
        photon_transform[0] = 1.;
        photon_in_object_frame_cartesian = ublas::prod(coordinate_gmunu, photon_transform);
        photon_in_object_frame_cartesian /= T{-photon_in_object_frame_cartesian[0]};
        cartesianToSpherical(photon_in_object_frame_cartesian, photon_in_object_frame_spherical);
#ifndef SBODY_RELEASE
        ublas::bounded_matrix<T, 4, 4> coordinate_static;       // object local static frame (only dt/d\tau != 0)
        ublas::bounded_matrix<T, 4, 4> coordinate_static_gmunu; // object local static frame measured by observer
        ublas::bounded_vector<T, 4> photon_in_static_frame_cartesian;
        coordinate_static(0, 0) = sqrt(-1. / gmunu(0, 0));
        coordinate_static(1, 1) = sqrt(1. / gmunu(1, 1));
        coordinate_static(2, 2) = sqrt(1. / gmunu(2, 2));
        coordinate_static(3, 3) = sqrt(1. / gmunu(3, 3));
        coordinate_static_gmunu = ublas::prod(coordinate_static, gmunu);
        photon_in_static_frame_cartesian = ublas::prod(coordinate_static_gmunu, photon_transform);
        // gsl_blas_dsymm(CblasRight, CblasUpper, 1., gmunu_gsl, coordinate_static, 0., coordinate_static_gmunu);
        // gsl_blas_dgemv(CblasNoTrans, 1., coordinate_static_gmunu, photon_transform, 0., photon_in_static_frame_cartesian);
        // local_redshift should equal to sqrt(EPSILON_POLYGON_AREA / cone_local_solid_angle),
        // the main error comes from the calculation of the cone_local_solid_angle, due to the limited SAMPLE_NUMBER.
        const T local_redshift = photon_in_object_frame_cartesian[0] / photon_in_static_frame_cartesian[0];
        photon_in_static_frame_cartesian /= T{photon_in_static_frame_cartesian[0]};
#endif
        ublas::bounded_vector<T, 8> forward_photon = photon;
        ublas::bounded_vector<T, 3> cone_record[SAMPLE_NUMBER], local_cone_record[SAMPLE_NUMBER], center_photon_velocity;
        metric_.normalizeNullGeodesic(forward_photon);
        metric_.lagrangianToHamiltonian(forward_photon);
        const T t1 = 1000.;
        constexpr std::size_t MAX_STEPS = 10'000;
        const auto observer = [t1, step_count = std::size_t{0}](const auto &, auto t) mutable {
            if (step_count++ == MAX_STEPS && t < t1) {
                throw std::runtime_error("Photon integration step limit exceeded");
            }
        };
        try {
            boost::numeric::odeint::integrate_adaptive(integration_stepper, std::cref(integration_system_), forward_photon,
                                                       T{0}, t1, T{1.}, observer);
        } catch (const std::exception &e) {
            return StatusCode::FAILURE;
        }
        if (std::ranges::any_of(forward_photon, [](T value) { return !isfinite(value); })) {
            return StatusCode::NUMERIC_ERROR;
        }
        metric_.hamiltonianToLagrangian(forward_photon);
        sphericalToCartesian(forward_photon);
        std::copy(forward_photon.begin() + 5, forward_photon.end(), center_photon_velocity.begin());
        center_photon_velocity /= ublas::norm_2(center_photon_velocity);
        ublas::permutation_matrix<std::size_t> permutation(4); // permutation used in the LU decomposition
        if (ublas::lu_factorize(coordinate_gmunu, permutation) != StatusCode::SUCCESS) {
            return StatusCode::SINGULAR_MATRIX;
        }
        auto forward_photon_velocity = ublas::vector_range(forward_photon, ublas::range(4, 8));
        for (int i = 0; i < SAMPLE_NUMBER; ++i) {
            const T angle = i * ANGLE_INTERVAL;
            std::copy(photon.begin(), photon.begin() + 4, forward_photon.begin());
            forward_photon[4] = -1.;
            forward_photon[5] = cos(angle) * T{SIN_EPSILON};
            forward_photon[6] = sin(angle) * T{SIN_EPSILON};
            forward_photon[7] = COS_EPSILON;
            rotateAroundAxis(forward_photon, true, Axis::Y, photon_in_object_frame_spherical[2]);
            rotateAroundAxis(forward_photon, true, Axis::Z, photon_in_object_frame_spherical[3]);
            ublas::lu_substitute(coordinate_gmunu, permutation, forward_photon_velocity);
            metric_.normalizeNullGeodesic(forward_photon);
#ifndef SBODY_RELEASE
            // local_cone_record[i][0] = metric_->DotProduct(photon, forward_photon + 4, coordinate_static->data + 4, 4);
            local_cone_record[i][0] = ublas::inner_prod(forward_photon_velocity, ublas::matrix_row(coordinate_static_gmunu, 1));
            // local_cone_record[i][1] = metric_->DotProduct(photon, forward_photon + 4, coordinate_static->data + 8, 4);
            local_cone_record[i][1] = ublas::inner_prod(forward_photon_velocity, ublas::matrix_row(coordinate_static_gmunu, 2));
            // local_cone_record[i][2] = metric_->DotProduct(photon, forward_photon + 4, coordinate_static->data + 12, 4);
            local_cone_record[i][2] = ublas::inner_prod(forward_photon_velocity, ublas::matrix_row(coordinate_static_gmunu, 3));
            local_cone_record[i] /= ublas::inner_prod(forward_photon_velocity, ublas::matrix_row(coordinate_static_gmunu, 0));
#endif
            metric_.lagrangianToHamiltonian(forward_photon);
            try {
                boost::numeric::odeint::integrate_adaptive(integration_stepper, std::cref(integration_system_), forward_photon,
                                                           T{0.}, t1, T{1.}, observer);
            } catch (const std::exception &e) {
                return StatusCode::FAILURE;
            }
            if (std::ranges::any_of(forward_photon, [](T value) { return !isfinite(value); })) {
                return StatusCode::NUMERIC_ERROR;
            }
            metric_.hamiltonianToLagrangian(forward_photon);
            sphericalToCartesian(forward_photon);
            std::copy(forward_photon.begin() + 5, forward_photon.end(), cone_record[i].begin());
            cone_record[i] /= ublas::norm_2(cone_record[i]);
        }
        T cone_solid_angle = triangleArea(center_photon_velocity, cone_record[0], cone_record[SAMPLE_NUMBER - 1]);
#ifndef SBODY_RELEASE
        boost::numeric::ublas::bounded_vector<T, 3> photon_in_static_frame_cartesian_position;
        photon_in_static_frame_cartesian_position = ublas::vector_range(photon_in_static_frame_cartesian, ublas::range(1, 4));
        T cone_local_solid_angle =
            triangleArea(photon_in_static_frame_cartesian_position, local_cone_record[0], local_cone_record[SAMPLE_NUMBER - 1]);
#endif
        for (int i = 1; i < SAMPLE_NUMBER; ++i) {
            cone_solid_angle += triangleArea(center_photon_velocity, cone_record[i], cone_record[i - 1]);
#ifndef SBODY_RELEASE
            cone_local_solid_angle +=
                triangleArea(photon_in_static_frame_cartesian_position, local_cone_record[i], local_cone_record[i - 1]);
#endif
        }
        if (!isfinite(cone_solid_angle) || cone_solid_angle <= 0.) {
            return StatusCode::NUMERIC_ERROR;
        }
        // The documented magnification is Omega_emit * g / cone_solid_angle.
        magnification = EPSILON_POLYGON_AREA * doppler_factor / cone_solid_angle;
        return StatusCode::SUCCESS;
    }

    /**
     * @brief Sample the black hole shadow boundary and save its screen coordinates.
     *
     * @param file_name Output path for the NumPy array.
     * @param infra_context Runtime context for optional progress reporting.
     * @throws std::invalid_argument If the output filename is invalid.
     * @throws std::filesystem::filesystem_error If the output path or directory cannot be prepared.
     * @throws std::ios_base::failure If opening or writing the temporary file fails.
     * @return Tracing error or the status from closing the output file.
     */
    int shadow(std::string file_name, const InfraContext &infra_context) const {
        using std::cos, std::sin;
        if (!integration_system_) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        boost::numeric::odeint::controlled_runge_kutta<
            boost::numeric::odeint::runge_kutta_fehlberg78<boost::numeric::ublas::bounded_vector<T, 8>, T>>
            integration_stepper;
        File record(FileFormat::NUMPY, file_name, {2});
        T h, rin = 2., rout = 10., rmid = 6.;
        boost::numeric::ublas::bounded_vector<T, 8> photon;
        T photon_time;
        int progress_bar_index = -1;
        if (infra_context.progress_bar_ != nullptr) {
            progress_bar_index = infra_context.progress_bar_->emplace_back(
                indicators::option::ShowElapsedTime{true}, indicators::option::ShowRemainingTime{true},
                indicators::option::ForegroundColor{indicators::Color(4)},
                indicators::option::FontStyles{std::vector<indicators::FontStyle>{indicators::FontStyle::bold}},
                indicators::option::MaxProgress{SAMPLE_NUMBER}, indicators::option::PrefixText{"? Shadow"});
        }
        for (int i = 0; i < SAMPLE_NUMBER; ++i) {
            const T angle = i * ANGLE_INTERVAL, sin_angle = sin(angle), cos_angle = cos(angle);
            while (rout - rin > boost::math::tools::root_epsilon<T>() * (rin + rout)) {
                rmid = 0.5 * (rin + rout);
                // Keep the shadow search on the same coordinate screen as the trace solvers.
                if (int status = metric_.initializePhoton(photon, photon_time, rmid * cos_angle, rmid * sin_angle, r_, r2_,
                                                          theta_, sin_theta_);
                    status != StatusCode::SUCCESS) {
                    return status;
                }
                h = -1.;
                while (photon_time > t_final_) {
                    integration_stepper.try_step(std::cref(integration_system_), photon, photon_time, h);
                    if (photon[4] >= 1e6 || photon[5] <= 0 || photon[1] <= 0) {
                        break;
                    }
                }
                if (photon[5] <= 0) {
                    rout = rmid;
                } else {
                    rin = rmid;
                }
            }
            rin -= 2. * ANGLE_INTERVAL * rmid;
            rout += 2. * ANGLE_INTERVAL * rmid;
            record.save({rmid * (cos_angle * cos_iota_ - sin_angle * sin_iota_),
                         rmid * (sin_angle * cos_iota_ + cos_angle * sin_iota_)});
            if (progress_bar_index >= 0) {
                infra_context.progress_bar_->tick(progress_bar_index);
            }
        }
        if (progress_bar_index >= 0) {
            infra_context.progress_bar_->setComplete(progress_bar_index, "! Shadow");
        }
        return record.close();
    }
};
} // namespace sbody
