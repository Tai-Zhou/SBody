/**
 * @file
 * @brief Common interfaces for spacetime geometry, local frames and geodesic motion.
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
 * @brief Select the independent variable of the trajectory.
 *
 * - `T` advances coordinate time. The first state entry tracks proper time or the photon affine parameter.
 * - `TAU` advances proper time or the affine parameter. The first state entry tracks coordinate time.
 */
enum class TimeSystem { T, TAU };

/**
 * @brief Choose the representation of the last four state components.
 *
 * - `LAGRANGIAN` uses derivatives with respect to the selected time variable.
 * - `HAMILTONIAN` uses canonical momenta with the metric's time-component convention.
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
    /// Return the metric name.
    virtual std::string name() const = 0;

    /**
     * @brief Calculate the metric tensor at `position`, stored in `metric`.
     *
     * @param position Eight-component state specifying the evaluation point.
     * @param[out] metric Covariant metric tensor at that point.
     * @return `StatusCode::SUCCESS` or a metric evaluation error.
     */
    virtual int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                             boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const = 0;

    virtual T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1,
                           T y2, T y3) const = 0;

    /**
     * @brief Contract two four-vectors using the metric at `position`.
     *
     * @param position Eight-component state specifying the evaluation point.
     * @param x First four-vector.
     * @param y Second four-vector.
     * @param include_time Set both time components to zero if false.
     * @return Metric inner product of `x` and `y`.
     */
    // [MET-04] formulas/met/metric.py
    template <typename VecExp1, typename VecExp2>
    T dotProduct(const boost::numeric::ublas::bounded_vector<T, 8> &position, const VecExp1 &x, const VecExp2 &y,
                 bool include_time) const {
        const T x0 = include_time ? x(0) : T{0.}, y0 = include_time ? y(0) : T{0.};
        return dotProduct4D(position, x0, x(1), x(2), x(3), y0, y(1), y(2), y(3));
    }

    /**
     * @brief Contract a coordinate displacement using the metric at `x`.
     *
     * @param x First state and metric evaluation point.
     * @param y Second state.
     * @param include_time Include the time component and its cross terms if true.
     * @return Signed squared interval using the wrapped azimuthal difference.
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
     * @param[out] frame Basis vectors as rows. At a pole the last two columns refer to
     *                   the limits of (partial_theta, partial_phi / sin(theta)) at phi = 0.
     * @param[out] dual_frame Dual covectors as rows, satisfying dual_frame * transpose(frame) = I.
     * @return `StatusCode::SUCCESS` or the first error encountered while constructing the bases.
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
    /// @param[in,out] y Photon state, transformed from local to global coordinates.
    /// @param frame Local basis vectors.
    /// @param dual_frame Dual basis covectors.
    /// @param time Time variable of the global state.
    /// @param dynamics Representation of the global state.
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
    /// @param[in,out] y Global state whose last four entries receive the local four-momentum.
    /// @param frame Local basis vectors.
    /// @param dual_frame Dual basis covectors.
    /// @param time Time variable of the global state.
    /// @param dynamics Representation of the global state.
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
     * @param[in,out] y State whose velocities are converted to canonical momenta.
     * @return `StatusCode::SUCCESS` or a momentum conversion error.
     */
    // [MET-06] formulas/met/metric.py
    virtual int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    /**
     * @brief Convert the coordinate system from Hamiltonian to Lagrangian.
     *
     * @param[in,out] y State whose canonical momenta are converted to velocities.
     * @return `StatusCode::SUCCESS` or a velocity conversion error.
     */
    // [MET-06] formulas/met/metric.py
    virtual int hamiltonianToLagrangian(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    /// Initialize a coordinate-screen ray at t_obs = r + 2 log(r) in units of M.
    // [MET-07] formulas/met/metric.py
    int initializePhoton(boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T alpha, T beta, T r, T r2,
                         T theta, T sin_theta) const {
        using std::atan2, std::hypot, std::isfinite, std::log;
        if (!(r > 0.) || !isfinite(r)) {
            return StatusCode::DOMAIN_ERROR;
        }
        photon[1] = r;
        photon[4] = 1.;
        photon[5] = 1.;
        photon_time = r + 2. * log(r);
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
        if (int status = normalizeNullGeodesic(photon, 1.); status != StatusCode::SUCCESS) {
            return status;
        }
        // Set the affine origin in the E = 1 normalization, then rescale to the observer's photon.
        const T E = energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        if (E == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        photon[0] = r / E;
        return isfinite(E) && isfinite(photon[0]) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
    }

    /**
     * @brief Trace a photon using the metric's fast path.
     *
     * @param r_observer Observer radius.
     * @param theta_observer Observer polar angle in radians.
     * @param sin_theta_observer Sine of `theta_observer`.
     * @param cos_theta_observer Cosine of `theta_observer`.
     * @param r_object Target radius.
     * @param theta_object Target polar angle in radians.
     * @param phi_object Target azimuth in radians.
     * @param object Target Lagrangian state, including the velocity used to select an image at the antipode.
     * @param[out] alpha Horizontal screen coordinate.
     * @param[out] beta Vertical screen coordinate.
     * @param[out] photon_object Lagrangian T-system photon state at emission.
     * @param[out] photon_observer Hamiltonian state at reception with lambda_obs = r_observer / E and the emission
     *                             state's affine scale.
     *                             The post-Newtonian model clears this output and uses its own screen coordinates.
     * @param[out] photon_emission_time Reception time minus propagation time. Reception is at r_observer + 2 log(r_observer)
     *                                  for Schwarzschild and Kerr, and at r_observer for the post-Newtonian model.
     * @param absolute_accuracy absolute accuracy for the trace.
     * @param relative_accuracy relative accuracy for the trace.
     * @param infra_context context for log and output.
     * @return `StatusCode::SUCCESS` or a tracing error.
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
     * @throws std::invalid_argument In post-Newtonian models, if the state is not Lagrangian or time is not TimeSystem::T.
     * @return Energy in the selected metric and normalization.
     */
    virtual T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const = 0;
    /**
     * @brief Calculate the signed axial angular momentum `L_z = p_phi` of the object.
     *
     * @param y 8 dimensional vector
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @throws std::invalid_argument In post-Newtonian models, if the state is not Lagrangian or time is not TimeSystem::T.
     * @return Signed momentum conjugate to the azimuth.
     */
    virtual T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                              DynamicalSystem dynamics) const = 0;

    /**
     * @brief Calculate the Carter constant of the object.
     *
     * @param y 8 dimensional vector
     * @param mu2 Squared rest mass, 1 for a unit-mass particle and 0 for a photon.
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @throws std::invalid_argument In post-Newtonian models, if the state is not Lagrangian or time is not TimeSystem::T.
     * @throws std::domain_error In Schwarzschild, Reissner-Nordstrom and Kerr, if a Hamiltonian state
     *         has nonzero axial angular momentum at a pole.
     * @return Carter constant `Q` for the supplied state and mass.
     */
    virtual T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, const T mu2, TimeSystem time,
                             DynamicalSystem dynamics) const = 0;

    /**
     * @brief Calculate the photon energy `-u · k` in the local rest frame of the object.
     *
     * @param y 8 dimensional vector of the object
     * @param photon_position photon state at the object's position
     * @param object_time time system of the object
     * @param photon_time time system of the photon
     * @return Photon energy measured in the object's rest frame.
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
     * @param[in,out] y Timelike state to normalize in place.
     * @return `StatusCode::SUCCESS` or a timelike normalization error.
     */
    virtual int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const = 0;

    /**
     * @brief Normalize the null geodesic.
     *
     * The 8-vector follows TimeSystem::T: y[4] = dlambda/dt. The affine rate
     * `frequency` must be positive (future-directed); it is not the photon energy.
     *
     * @param[in,out] y Photon state to normalize in place.
     * @param frequency affine rate dlambda/dt (> 0)
     * @return `StatusCode::SUCCESS` or a null normalization error.
     */
    virtual int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const = 0;

    /**
     * @brief Get the integration system to calculate the motion of the object.
     *
     * @param[out] system Equation callback on success, empty on failure.
     * @param time time system of the object
     * @param dynamics dynamical system of the object
     * @param motion motion mode of the object
     * @retval StatusCode::SUCCESS The callback is ready for integration.
     * @retval StatusCode::NOT_IMPLEMENTED The requested combination is unsupported.
     */
    virtual int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                        boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                                     TimeSystem time, DynamicalSystem dynamics,
                                     MotionMode motion = MotionMode::GEODESIC) const = 0;

    virtual T innermostStableCircularOrbitRadius(bool prograde) const { return 6.; }
};
} // namespace sbody
