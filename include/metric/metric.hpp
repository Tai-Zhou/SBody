/**
 * @file metric.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2022-07-25
 *
 * @copyright Copyright (c) 2022
 *
 */

#pragma once

#include <cmath>
#include <functional>
#include <numeric>
#include <string>

// #include <boost/math/tools/quartic_roots.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/geometry.hpp"

namespace sbody {
/**
 * @brief The time system used in the record of the object.
 *
 * - T: the time step of the integrator is the observer's time \f$t\f$, and the first element of the object vector is its
 * intrinsic time \f$\tau\f$.
 * - TAU: the time step of the integrator is the intrinsic time of the object, and the first element is the observer's time.
 *
 */
enum class TimeSystem { T, TAU };

/**
 * @brief The dynamical system to describe the motion of the object.
 *
 * - LAGRANGIAN: the velocity part of the object vector is \f$\mathrm d{x^\mu}/\mathrm dt\f$ or \f$\mathrm d{x^\mu}/\mathrm
 * d\tau\f$.
 * - HAMILTONIAN: the velocity is recorded as \f$p_\mu\f$.
 *
 */
enum class DynamicalSystem { LAGRANGIAN, HAMILTONIAN };

/**
 * @brief The mode of the motion of the object.
 *
 * - GEODESIC: the motion is described by the geodesic equation.
 * - CIRCULAR: the orbit has fixed radius.
 * - CONICAL: the motion is described by the conical orbit equation.
 *
 */
enum class MotionMode { GEODESIC, CIRCULAR, CONICAL, CYLINDRICAL, CONICAL_FIXED_ENERGY, CYLINDRICAL_FIXED_ENERGY };

/**
 * @brief The base class of all kinds of metrics.
 *
 */
template <typename T>
class Metric {
  public:
    virtual ~Metric() = default;
    /**
     * @brief Return the name of the metric.
     *
     * @return name of the metric.
     */
    virtual std::string name() const = 0;

    /**
     * @brief Calculate the metric tensor at `position`, stored in `metric`.
     *
     * @param position 4 dimensional vector
     * @param metric matrix with size 4×4
     * @return status
     */
    virtual int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                             boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const = 0;

    virtual T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1,
                           T y2, T y3) const = 0;

    /**
     * @brief Dot product of vector `x` and `y` at `position`. \f$g_{\mu\nu}x^\mu y^\nu\f$
     *
     * @param position 4 dimensional vector, position to calcuate the dot product of `x` and `y`.
     * @param x 4 dimensional vector
     * @param y 4 dimensional vector
     * @param include_time include time related terms if true.
     * @return result
     */
    // [MET-04] formulas/met/metric.py
    template <typename VecExp1, typename VecExp2>
    T dotProduct(const boost::numeric::ublas::bounded_vector<T, 8> &position, const VecExp1 &x, const VecExp2 &y,
                 bool include_time) const {
        const T x0 = include_time ? x(0) : T{0.}, y0 = include_time ? y(0) : T{0.};
        return dotProduct4D(position, x0, x(1), x(2), x(3), y0, y(1), y(2), y(3));
    }

    /**
     * @brief Calculate the square of the distance between `x` and `y` at `x`. \f$g_{\mu\nu}(x^\mu-y^\mu)(x^\nu-y^\nu)\f$
     *
     * @param x 8 dimensional vector
     * @param y 8 dimensional vector
     * @param include_time Include the time component and its cross terms if true.
     * @return result
     */
    // [MET-04] formulas/met/metric.py
    T distanceSquare(const boost::numeric::ublas::bounded_vector<T, 8> &x, const boost::numeric::ublas::bounded_vector<T, 8> &y,
                     bool include_time) const {
        const T dt = include_time ? x[0] - y[0] : T{0.};
        const T dr = x[1] - y[1], dtheta = thetaDifference(x[2], y[2]), dphi = wrapToPi(x[3] - y[3]);
        return dotProduct4D(x, dt, dr, dtheta, dphi, dt, dr, dtheta, dphi);
    }

    /**
     * @brief Construct the local inertial frame and its dual at `position`.
     *
     * At a regular pole, position[3] selects the meridian of the signed polar velocity
     * position[6]. Express that velocity in the limiting transverse basis at phi = 0.
     * A finite azimuthal angular velocity has no transverse contribution on the axis.
     *
     * @param position 8 dimensional Lagrangian state with the above polar convention
     * @param time time system of the object
     * @param frame basis vectors as rows. At a pole the last two columns refer to
     *              the limits of (partial_theta, partial_phi / sin(theta)) at phi = 0.
     * @param dual_frame dual covectors as rows, satisfying dual_frame * transpose(frame) = I.
     * @return status
     */
    // [MET-05] formulas/met/metric.py
    int localInertialFrame(const boost::numeric::ublas::bounded_vector<T, 8> &position, TimeSystem time,
                           boost::numeric::ublas::bounded_matrix<T, 4, 4> &frame,
                           boost::numeric::ublas::bounded_matrix<T, 4, 4> &dual_frame) const {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::cos, std::isfinite, std::sin, std::sqrt;
        frame = ublas::identity_matrix<T>(4);
        dual_frame = ublas::identity_matrix<T>(4);
        ublas::bounded_matrix<T, 4, 4> metric, product_LU;
        if (int status = metricTensor(position, metric); status != StatusCode::SUCCESS) {
            return status;
        }
        const int pole = poleSign(position[2]);
        if (pole != 0) {
            // Regular-axis limits of g_tphi / sin(theta) and g_phiphi / sin^2(theta).
            metric(0, 3) = metric(3, 0) = 0.;
            metric(3, 3) = metric(2, 2);
        }
        ublas::permutation_matrix<std::size_t> permutation(4);
        for (int i = 0; i < 4; ++i) {
            auto coordinate_row = ublas::matrix_row<ublas::bounded_matrix<T, 4, 4>>(frame, i);
            if (i == 0) {
                if (time == TimeSystem::T) {
                    std::copy(position.begin() + 5, position.end(), coordinate_row.begin() + 1);
                } else {
                    std::copy(position.begin() + 4, position.end(), coordinate_row.begin());
                }
                if (pole != 0) {
                    coordinate_row[2] = position[6] * cos(position[3]);
                    coordinate_row[3] = pole * position[6] * sin(position[3]);
                }
            } else {
                product_LU = dual_frame;
                std::iota(permutation.begin(), permutation.end(), 0);
                if (ublas::lu_factorize(product_LU, permutation) != StatusCode::SUCCESS) {
                    return StatusCode::SINGULAR_MATRIX;
                }
                ublas::lu_substitute(product_LU, permutation, coordinate_row);
            }
            auto covariant_row = ublas::matrix_row<ublas::bounded_matrix<T, 4, 4>>(dual_frame, i);
            covariant_row.assign(ublas::prod(metric, coordinate_row));
            const T norm = ublas::inner_prod(coordinate_row, covariant_row);
            if (!isfinite(norm) || (i == 0 ? norm >= 0. : norm <= 0.)) {
                return StatusCode::DOMAIN_ERROR;
            }
            const T scale = 1. / sqrt(abs(norm));
            coordinate_row *= scale;
            covariant_row *= scale;
        }
        // Raise the local index of F g with eta = diag(-1, 1, 1, 1).
        ublas::row(dual_frame, 0) *= -1.;
        return isfinite(frame(3, 0)) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
    }

    /// Convert local (E, p^r, p^theta, p^phi) in y[4..7] to the requested global state.
    /// Preserve y[0..2]. At a pole, encode the transverse direction in the ray's meridian y[3].
    static int momentumToGlobalFrame(boost::numeric::ublas::bounded_vector<T, 8> &y,
                                     const boost::numeric::ublas::bounded_matrix<T, 4, 4> &frame,
                                     const boost::numeric::ublas::bounded_matrix<T, 4, 4> &dual_frame, TimeSystem time,
                                     DynamicalSystem dynamics) {
        namespace ublas = boost::numeric::ublas;
        using std::atan2, std::hypot, std::isfinite;
        ublas::bounded_vector<T, 4> local = ublas::subrange(y, 4, 8);
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            local[0] = -local[0];
        }
        ublas::bounded_vector<T, 4> global = ublas::prod(local, dynamics == DynamicalSystem::LAGRANGIAN ? frame : dual_frame);
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            global[0] += 1.;
        } else if (time == TimeSystem::T) {
            if (global[0] == 0.) {
                return StatusCode::DIVISION_BY_ZERO;
            }
            global[0] = 1. / global[0];
            ublas::subrange(global, 1, 4) *= global[0];
        }
        T phi = y[3];
        if (const int pole = poleSign(y[2]); pole != 0) {
            phi = global[2] == 0. && global[3] == 0. ? T{0.} : wrapToPi(atan2(-global[3], -pole * global[2]));
            global[2] = -pole * hypot(global[2], global[3]);
            global[3] = 0.;
        }
        if (!isfinite(phi) || !isfinite(global[0]) || !isfinite(global[1]) || !isfinite(global[2]) || !isfinite(global[3])) {
            return StatusCode::NUMERIC_ERROR;
        }
        y[3] = phi;
        ublas::subrange(y, 4, 8) = global;
        return StatusCode::SUCCESS;
    }

    /// Recover contravariant local four-momentum. Time and dynamics describe only the global input.
    /// On the axis, resolve the state's meridian in the frame's fixed phi = 0 basis.
    static int momentumToLocalFrame(boost::numeric::ublas::bounded_vector<T, 8> &y,
                                    const boost::numeric::ublas::bounded_matrix<T, 4, 4> &frame,
                                    const boost::numeric::ublas::bounded_matrix<T, 4, 4> &dual_frame, TimeSystem time,
                                    DynamicalSystem dynamics) {
        namespace ublas = boost::numeric::ublas;
        using std::cos, std::isfinite, std::sin;
        ublas::bounded_vector<T, 4> global = ublas::subrange(y, 4, 8);
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            global[0] -= 1.;
        } else if (time == TimeSystem::T) {
            if (global[0] == 0.) {
                return StatusCode::DIVISION_BY_ZERO;
            }
            global[0] = 1. / global[0];
            ublas::subrange(global, 1, 4) *= global[0];
        }
        const int pole = poleSign(y[2]);
        if (pole != 0) {
            if (dynamics == DynamicalSystem::HAMILTONIAN && global[3] != 0.) {
                return StatusCode::DOMAIN_ERROR;
            }
            global[3] = pole * global[2] * sin(y[3]);
            global[2] *= cos(y[3]);
        }
        ublas::bounded_vector<T, 4> local = ublas::prod(dynamics == DynamicalSystem::LAGRANGIAN ? dual_frame : frame, global);
        if (!isfinite(local[0]) || !isfinite(local[1]) || !isfinite(local[2]) || !isfinite(local[3])) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            local[0] = -local[0];
        }
        if (pole != 0) {
            y[3] = 0.;
        }
        ublas::subrange(y, 4, 8) = local;
        return StatusCode::SUCCESS;
    }

    /**
     * @brief Convert the coordinate system from Lagrangian to Hamiltonian.
     *
     * @param y 8 dimensional vector
     * @return status
     */
    // [MET-06] formulas/met/metric.py
    virtual int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    /**
     * @brief Convert the coordinate system from Hamiltonian to Lagrangian.
     *
     * @param y 8 dimensional vector
     * @return status
     */
    // [MET-06] formulas/met/metric.py
    virtual int hamiltonianToLagrangian(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    // [MET-07] formulas/met/metric.py
    int initializePhoton(boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T alpha, T beta, T r, T r2,
                         T theta, T sin_theta) const {
        using std::atan2, std::hypot;
        photon[0] = 0.;
        photon[1] = r;
        photon[4] = 1.;
        photon[5] = 1.;
        photon_time = r;
        if (const int pole = poleSign(theta); pole != 0) {
            // Use the ray's meridian on the axis and phi = 0 for a radial ray.
            const T k = hypot(alpha, beta);
            photon[2] = mapTheta(theta);
            photon[3] = k == 0. ? T{0.} : atan2(alpha, -pole * beta);
            photon[6] = -pole * k / r2;
            photon[7] = 0.;
        } else {
            photon[2] = theta;
            photon[3] = 0.;
            photon[6] = beta / r2;
            photon[7] = -alpha / (r2 * sin_theta);
        }
        return normalizeNullGeodesic(photon, 1.);
    }

    /**
     * @brief Trace the photon from the observer to the target, using elliptic integrals.
     *
     * @param r_observer radius of the observer, \f$r_\text{obs}\f$.
     * @param theta_observer theta of the observer, \f$\theta_\text{obs}\f$.
     * @param sin_theta_observer sin(theta_observer), \f$\sin\theta_\text{obs}\f$.
     * @param cos_theta_observer cos(theta_observer), \f$\cos\theta_\text{obs}\f$.
     * @param r_object radius of the target, \f$r_\text{tar}\f$.
     * @param theta_object theta of the target, \f$\theta_\text{tar}\f$.
     * @param phi_object phi of the target, \f$\phi_\text{tar}\f$.
     * @param object target Lagrangian state, including the velocity used to select an image at the antipode.
     * @param alpha x position of the target in the observer's view.
     * @param beta y position of the target in the observer's view.
     * @param photon_object Lagrangian T-system photon state at emission.
     * @param photon_observer Hamiltonian state at reception, with lambda = 0 and the emission state's affine scale.
     *                        The post-Newtonian model clears this output and uses its own screen coordinates.
     * @param photon_emission_time Emission coordinate time, t_emit = r_observer - propagation_time.
     * @param absolute_accuracy absolute accuracy for the trace.
     * @param relative_accuracy relative accuracy for the trace.
     * @param infra_context context for log and output.
     * @return status
     */
    virtual int fastTrace(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                          const T r_object, const T theta_object, const T phi_object,
                          const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                          boost::numeric::ublas::bounded_vector<T, 8> &photon_object,
                          boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &photon_emission_time,
                          T absolute_accuracy, T relative_accuracy, const InfraContext &infra_context) const = 0;

    virtual int fastShadow(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                           const T alpha, const T beta, const T r_min) const {
        return StatusCode::NOT_IMPLEMENTED;
    }

    /**
     * @brief Calculate the energy of the object.
     *
     * @param y 8 dimensional vector
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @return result
     */
    virtual T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const = 0;
    /**
     * @brief Calculate the signed axial angular momentum \f$L_z = p_\phi\f$ of the object.
     *
     * @param y 8 dimensional vector
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @return result
     */
    virtual T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                              DynamicalSystem dynamics) const = 0;

    /**
     * @brief Calculate the Carter constant of the object.
     *
     * @param y 8 dimensional vector
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @return result
     */
    virtual T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, const T mu2, TimeSystem time,
                             DynamicalSystem dynamics) const = 0;

    /**
     * @brief Calculate the photon energy \f$-u_\mu k^\mu\f$ in the local rest frame of the object.
     *
     * @param y 8 dimensional vector of the object
     * @param photon_position photon state at the object's position
     * @param object_time time system of the object
     * @param photon_time time system of the photon
     * @return result
     */
    // [MET-09] formulas/met/metric.py
    virtual T photonEnergy(const boost::numeric::ublas::bounded_vector<T, 8> &y,
                           const boost::numeric::ublas::bounded_vector<T, 8> &photon_position, TimeSystem object_time,
                           TimeSystem photon_time) const {
        using std::cos;
        const bool object_uses_t = object_time == TimeSystem::T, photon_uses_t = photon_time == TimeSystem::T;
        const T object_t = object_uses_t ? T{1.} : y[4], photon_t = photon_uses_t ? T{1.} : photon_position[4];
        const T object_rate = object_uses_t ? y[4] : T{1.}, photon_rate = photon_uses_t ? photon_position[4] : T{1.};
        T polar_velocity = y[6];
        // At the object's pole the two transverse projections contract to cos(phi_object - phi_ray).
        if (poleSign(y[2]) != 0 && y[3] != photon_position[3]) {
            polar_velocity *= cos(y[3] - photon_position[3]);
        }
        return -dotProduct4D(y, object_t, y[5], polar_velocity, y[7], photon_t, photon_position[5], photon_position[6],
                             photon_position[7]) /
               (object_rate * photon_rate);
    }

    /**
     * @brief Normalize the timelike geodesic.
     *
     * @param y 8 dimensional vector
     * @return status
     */
    virtual int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    /**
     * @brief Normalize the null geodesic.
     *
     * The 8-vector follows TimeSystem::T: y[4] = dlambda/dt. The affine rate
     * `frequency` must be positive (future-directed); it is not the photon energy.
     *
     * @param y 8 dimensional vector
     * @param frequency affine rate dlambda/dt (> 0)
     * @return status
     */
    virtual int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const = 0;

    /**
     * @brief Get the integration system to calculate the motion of the object.
     *
     * @param[out] system Equation callback on success, empty on failure.
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @param motion motion mode of the object
     * @return StatusCode::SUCCESS or StatusCode::NOT_IMPLEMENTED for an unsupported combination.
     */
    virtual int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                        boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                                     TimeSystem time, DynamicalSystem dynamics,
                                     MotionMode motion = MotionMode::GEODESIC) const = 0;

    virtual T innermostStableCircularOrbitRadius(bool prograde) const { return 6.; }
};
} // namespace sbody
