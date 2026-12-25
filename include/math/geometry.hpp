/**
 * @file
 * @brief Coordinate transformations, polar angle conventions and vector geometry.
 */

#pragma once

#include <cmath>
#include <format>
#include <numeric>

#include <boost/math/constants/constants.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include "math/scalar.hpp"

namespace sbody {
enum class Axis { X, Y, Z };

// [UNT-02] formulas/unt/unt.py
/// Minute of arc, in unit of rad
template <typename T>
constexpr T min() {
    return boost::math::constants::degree<T>() / 60;
}
/// Second of arc, in unit of rad
template <typename T>
constexpr T sec() {
    return boost::math::constants::degree<T>() / 3600;
}
/// Millisecond of arc, in unit of rad
template <typename T>
constexpr T mas() {
    return boost::math::constants::degree<T>() / 3600'000;
}
/// Microsecond of arc, in unit of rad
template <typename T>
constexpr T uas() {
    return boost::math::constants::degree<T>() / 3600'000'000;
}

/// Return the nonnegative sine of the physical polar angle for either angular convention.
template <typename T>
T sinTheta(T theta) {
    using std::abs, std::sin;
    return abs(sin(theta));
}

/// Return the cosine of the physical polar angle, interpreting negative zero as the south pole.
template <typename T>
T cosTheta(T theta) {
    using std::cos, std::signbit;
    if (signbit(theta)) {
        return -cos(theta);
    }
    return cos(theta);
}

/// Return +1 at the north pole (+0), -1 at the south pole (pi or -0), and 0 elsewhere.
template <typename T>
constexpr int poleSign(T theta) {
    using std::signbit;
    if (theta == T{0.}) {
        return signbit(theta) ? -1 : 1;
    }
    return theta == boost::math::constants::pi<T>() ? -1 : 0;
}

/// Return the scalar triple product of `x`, `y` and `z` in that order.
// [DAT-04] formulas/dat/dat.py
template <typename T>
T dotCross(const boost::numeric::ublas::bounded_vector<T, 3> &x, const boost::numeric::ublas::bounded_vector<T, 3> &y,
           const boost::numeric::ublas::bounded_vector<T, 3> &z) {
    return x[0] * (y[1] * z[2] - y[2] * z[1]) + x[1] * (y[2] * z[0] - y[0] * z[2]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
}

/**
 * @brief Calculate the area of a triangle from its three vertices.
 *
 * @param x First vertex in Cartesian coordinates.
 * @param y Second vertex in Cartesian coordinates.
 * @param z Third vertex in Cartesian coordinates.
 * @return Area of the triangle.
 */
// [DAT-04] formulas/dat/dat.py
template <typename T>
T triangleArea(const boost::numeric::ublas::bounded_vector<T, 3> &x, const boost::numeric::ublas::bounded_vector<T, 3> &y,
               const boost::numeric::ublas::bounded_vector<T, 3> &z) {
    using std::sqrt;
    const T a = sqrt(power2(y[0] - x[0]) + power2(y[1] - x[1]) + power2(y[2] - x[2])),
            b = sqrt(power2(z[0] - y[0]) + power2(z[1] - y[1]) + power2(z[2] - y[2])),
            c = sqrt(power2(x[0] - z[0]) + power2(x[1] - z[1]) + power2(x[2] - z[2])), s = 0.5 * (a + b + c);
    return sqrt(s * (s - a) * (s - b) * (s - c));
}

// Calculate the area of a triangle from side lengths a, b and c.
// template <typename T>
// T TriangleArea(T a, T b, T c) {
// 	const T s = 0.5 * (a + b + c);
// 	return sqrt(s * (s - a) * (s - b) * (s - c));
// }

/**
 * @brief Test whether a point lies inside a triangle or on its boundary.
 *
 * @param xa First vertex x coordinate.
 * @param ya First vertex y coordinate.
 * @param xb Second vertex x coordinate.
 * @param yb Second vertex y coordinate.
 * @param xc Third vertex x coordinate.
 * @param yc Third vertex y coordinate.
 * @param x Test point x coordinate, defaulting to zero.
 * @param y Test point y coordinate, defaulting to zero.
 * @return True if the three oriented edge tests agree, counting zero as either sign.
 */
// [DAT-04] formulas/dat/dat.py
template <typename T>
bool pointInTriangle(T xa, T ya, T xb, T yb, T xc, T yc, T x = 0.0, T y = 0.0) {
    const T ap_cross_ab = (x - xa) * (yb - ya) - (y - ya) * (xb - xa);
    const T bp_cross_bc = (x - xb) * (yc - yb) - (y - yb) * (xc - xb);
    const T cp_cross_ca = (x - xc) * (ya - yc) - (y - yc) * (xa - xc);
    return (ap_cross_ab >= 0. && bp_cross_bc >= 0. && cp_cross_ca >= 0.) ||
           (ap_cross_ab <= 0. && bp_cross_bc <= 0. && cp_cross_ca <= 0.);
}

template <typename T>
bool pointInTriangle(const boost::numeric::ublas::bounded_vector<T, 2> &a, const boost::numeric::ublas::bounded_vector<T, 2> &b,
                     const boost::numeric::ublas::bounded_vector<T, 2> &c) {
    return PointInTriangle(a[0], a[1], b[0], b[1], c[0], c[1]);
}

/// Return true if `p` lies inside triangle `abc` or on its boundary.
template <typename T>
bool pointInTriangle(const boost::numeric::ublas::bounded_vector<T, 2> &a, const boost::numeric::ublas::bounded_vector<T, 2> &b,
                     const boost::numeric::ublas::bounded_vector<T, 2> &c,
                     const boost::numeric::ublas::bounded_vector<T, 2> &p) {
    return PointInTriangle(a[0], a[1], b[0], b[1], c[0], c[1], p[0], p[1]);
}

/**
 * @brief Rotate vector `x` around the `axis` by `angle`.
 *
 * @param[in,out] x State whose selected three components are rotated in place.
 * @param rotate_velocity if true, rotate velocity part, else rotate position part
 * @param axis the rotation axis
 * @param angle in rad
 */
// [MET-10] formulas/met/metric.py
template <typename T>
void rotateAroundAxis(boost::numeric::ublas::bounded_vector<T, 8> &x, bool rotate_velocity, Axis axis, T angle) {
    using std::cos, std::sin;
    const T sin_angle = sin(angle), cos_angle = cos(angle);
    const std::size_t offset = rotate_velocity ? 5 : 1;
    switch (axis) {
    case Axis::X:
        angle = x[offset + 1] * cos_angle - x[offset + 2] * sin_angle;
        x[offset + 2] = x[offset + 1] * sin_angle + x[offset + 2] * cos_angle;
        x[offset + 1] = angle;
        return;
    case Axis::Y:
        angle = x[offset + 2] * cos_angle - x[offset] * sin_angle;
        x[offset] = x[offset + 2] * sin_angle + x[offset] * cos_angle;
        x[offset + 2] = angle;
        return;
    case Axis::Z:
        angle = x[offset] * cos_angle - x[offset + 1] * sin_angle;
        x[offset + 1] = x[offset] * sin_angle + x[offset + 1] * cos_angle;
        x[offset] = angle;
        return;
    }
}

/**
 * @brief Convert a Cartesian position to spherical coordinates.
 *
 * @param cartesian Input four-position.
 * @param[out] spherical Converted four-position.
 * @throws std::domain_error If the spatial position is the origin.
 */
// [MET-10] formulas/met/metric.py
template <typename T>
void cartesianToSpherical(const boost::numeric::ublas::bounded_vector<T, 4> &cartesian,
                          boost::numeric::ublas::bounded_vector<T, 4> &spherical) {
    using std::atan2, std::hypot;
    const T r_xy = hypot(cartesian[1], cartesian[2]);
    if (spherical[1] = hypot(r_xy, cartesian[3]); spherical[1] == 0.) {
        throw std::domain_error(
            std::format("{}#{} {}: Cartesian coordinates (0, 0, 0) is not allowed.", __FILE__, __LINE__, __func__));
    }
    spherical[0] = cartesian[0];
    spherical[2] = atan2(r_xy, cartesian[3]);
    spherical[3] = atan2(cartesian[2], cartesian[1]);
}

/**
 * @brief Convert a Cartesian state to spherical coordinates.
 *
 * @param cartesian Input eight-component state.
 * @param[out] spherical Converted eight-component state.
 * @throws std::domain_error If the spatial position is the origin.
 */
// [MET-10] formulas/met/metric.py
template <typename T>
void cartesianToSpherical(const boost::numeric::ublas::bounded_vector<T, 8> &cartesian,
                          boost::numeric::ublas::bounded_vector<T, 8> &spherical) {
    using std::atan2, std::copysign, std::hypot;
    const T r_xy = hypot(cartesian[1], cartesian[2]);
    if (spherical[1] = hypot(r_xy, cartesian[3]); spherical[1] == 0.) {
        throw std::domain_error(
            std::format("{}#{} {}: Cartesian coordinates (0, 0, 0) is not allowed.", __FILE__, __LINE__, __func__));
    }
    const T r_1 = 1. / spherical[1];
    spherical[0] = cartesian[0];
    spherical[2] = atan2(r_xy, cartesian[3]);
    spherical[4] = cartesian[4];
    spherical[5] = std::inner_product(cartesian.begin() + 1, cartesian.begin() + 4, cartesian.begin() + 5, T{0.}) * r_1;
    if (r_xy == 0.) {
        spherical[3] = atan2(cartesian[6], cartesian[5]);
        spherical[6] = copysign(r_1, cartesian[3]) * hypot(cartesian[5], cartesian[6]);
        spherical[7] = 0.;
    } else {
        spherical[3] = atan2(cartesian[2], cartesian[1]);
        spherical[6] = (-cartesian[7] + cartesian[3] * r_1 * spherical[5]) / r_xy;
        spherical[7] = (cartesian[6] * cartesian[1] - cartesian[5] * cartesian[2]) / power2(r_xy);
    }
}

/**
 * @brief Convert Cartesian coordinates to spherical coordinates in place.
 *
 * @param[in,out] x Four-position or eight-component state.
 * @throws std::domain_error If the spatial position is the origin.
 */
template <typename T, std::size_t N>
void cartesianToSpherical(boost::numeric::ublas::bounded_vector<T, N> &x) {
    static_assert(N == 4 || N == 8, "Invalid dimension");
    const boost::numeric::ublas::bounded_vector<T, N> cartesian(x);
    cartesianToSpherical(cartesian, x);
}

/**
 * @brief Convert a spherical position to Cartesian coordinates.
 *
 * @param spherical Input four-position.
 * @param[out] cartesian Converted four-position.
 */
// [MET-10] formulas/met/metric.py
template <typename T>
void sphericalToCartesian(const boost::numeric::ublas::bounded_vector<T, 4> &spherical,
                          boost::numeric::ublas::bounded_vector<T, 4> &cartesian) {
    using std::cos, std::sin;
    const T sin_theta = sinTheta(spherical[2]), cos_theta = cosTheta(spherical[2]);
    cartesian[0] = spherical[0];
    cartesian[1] = spherical[1] * sin_theta * cos(spherical[3]);
    cartesian[2] = spherical[1] * sin_theta * sin(spherical[3]);
    cartesian[3] = spherical[1] * cos_theta;
}

// [MET-10] formulas/met/metric.py
template <typename T>
void sphericalToCartesian(const boost::numeric::ublas::bounded_vector<T, 8> &spherical,
                          boost::numeric::ublas::bounded_vector<T, 8> &cartesian) {
    using std::cos, std::sin;
    const T sin_theta = sinTheta(spherical[2]), cos_theta = cosTheta(spherical[2]), sin_phi = sin(spherical[3]),
            cos_phi = cos(spherical[3]);
    cartesian[0] = spherical[0];
    cartesian[1] = spherical[1] * sin_theta * cos_phi;
    cartesian[2] = spherical[1] * sin_theta * sin_phi;
    cartesian[3] = spherical[1] * cos_theta;
    cartesian[4] = spherical[4];
    cartesian[5] = spherical[5] * sin_theta * cos_phi +
                   spherical[1] * (cos_theta * cos_phi * spherical[6] - sin_theta * sin_phi * spherical[7]);
    cartesian[6] = spherical[5] * sin_theta * sin_phi +
                   spherical[1] * (cos_theta * sin_phi * spherical[6] + sin_theta * cos_phi * spherical[7]);
    cartesian[7] = spherical[5] * cos_theta - spherical[1] * sin_theta * spherical[6];
}

/**
 * @brief Convert spherical coordinates to Cartesian coordinates in place.
 *
 * @param[in,out] x Four-position or eight-component state.
 */
template <typename T, std::size_t N>
void sphericalToCartesian(boost::numeric::ublas::bounded_vector<T, N> &x) {
    static_assert(N == 4 || N == 8, "Invalid dimension");
    const boost::numeric::ublas::bounded_vector<T, N> cartesian(x);
    sphericalToCartesian(cartesian, x);
}

// [MET-11] formulas/met/metric.py
template <typename T>
T sphericalAngle(T sin_theta_x, T cos_theta_x, T sin_theta_y, T cos_theta_y, T delta_phi_xy) {
    using std::atan2, std::cos, std::hypot, std::sin;
    const T sin_delta_phi = sin(delta_phi_xy);
    const T cos_delta_phi = cos(delta_phi_xy);
    return atan2(hypot(sin_theta_x * cos_theta_y * cos_delta_phi - cos_theta_x * sin_theta_y, sin_theta_x * sin_delta_phi),
                 sin_theta_x * sin_theta_y * cos_delta_phi + cos_theta_x * cos_theta_y);
}

// [MET-11] formulas/met/metric.py
template <typename T>
void rotationAngleOfPerpendicularCoordiante(T sin_theta_observer, T cos_theta_observer, T sin_theta0, T cos_theta0, T sin_phi0,
                                            T cos_phi0, T &iota, T &sin_iota, T &cos_iota, T &phi1) {
    using std::atan2, std::hypot;
    const T x = sin_theta0 * cos_phi0;
    const T y = sin_theta0 * sin_phi0;
    // const T z = cos_theta0;
    const T x1 = sin_theta_observer * x + cos_theta_observer * cos_theta0;
    // const T y1 = y;
    const T z1 = -cos_theta_observer * x + sin_theta_observer * cos_theta0;
    const T yz1 = hypot(y, z1); // yz1 >= 0.0
    if (yz1 <= 64. * boost::math::tools::epsilon<T>()) {
        phi1 = x1 >= 0. ? 0. : boost::math::constants::pi<T>();
        iota = 0.0;
        sin_iota = 0.0;
        cos_iota = 1.0;
        return;
    }
    sin_iota = z1 / yz1;
    cos_iota = y / yz1;
    iota = atan2(sin_iota, cos_iota);
    phi1 = atan2(yz1, x1); // 0.0 <= phi1 <= pi
}

// [MET-11] formulas/met/metric.py
template <typename T>
void rotateSphericalAxis(T sin_theta_observer, T cos_theta_observer, T sin_theta0, T cos_theta0, T sin_phi0, T cos_phi0,
                         T &theta1, T &sin_theta1, T &cos_theta1, T &phi1, T &sin_phi1, T &cos_phi1) {
    using std::atan2, std::hypot;
    const T x = sin_theta0 * cos_phi0;
    const T y = sin_theta0 * sin_phi0;
    const T x1 = x * cos_theta_observer - cos_theta0 * sin_theta_observer;
    sin_theta1 = hypot(x1, y);
    cos_theta1 = x * sin_theta_observer + cos_theta0 * cos_theta_observer;
    theta1 = atan2(sin_theta1, cos_theta1);
    sin_phi1 = y / sin_theta1;
    cos_phi1 = x1 / sin_theta1;
    phi1 = atan2(y, x1);
}

// [MET-11] formulas/met/metric.py
template <typename T>
void rotateSphericalAxisWithIota(T sin_theta_observer, T cos_theta_observer, T sin_iota, T cos_iota, T sin_theta0, T cos_theta0,
                                 T sin_phi0, T cos_phi0, T &theta1, T &sin_theta1, T &cos_theta1, T &phi1, T &sin_phi1,
                                 T &cos_phi1) {
    using std::atan2, std::cos, std::hypot, std::sin;
    const T x = sin_theta0 * cos_phi0;
    const T y = sin_theta0 * sin_phi0;
    // const T z = cos_theta0;
    const T x1 = x * sin_theta_observer + cos_theta0 * cos_theta_observer;
    const T z1 = cos_theta0 * sin_theta_observer - x * cos_theta_observer;
    const T y2 = y * cos_iota + z1 * sin_iota;
    sin_theta1 = hypot(x1, y2);
    cos_theta1 = z1 * cos_iota - y * sin_iota;
    theta1 = atan2(sin_theta1, cos_theta1);
    phi1 = atan2(y2, x1);
    if (phi1 < 0.0) {
        phi1 += boost::math::constants::two_pi<T>();
    }
    sin_phi1 = sin(phi1);
    cos_phi1 = cos(phi1);
}

// [MET-11] formulas/met/metric.py
template <typename T>
void rotateSphericalAxisToLineOfSight(T sin_theta_observer, T cos_theta_observer,
                                      const boost::numeric::ublas::bounded_vector<T, 2> &source,
                                      boost::numeric::ublas::bounded_vector<T, 2> &target, bool parallel) {
    using std::atan2, std::cos, std::hypot, std::sin;
    T sin_theta_obj = sinTheta(source[0]);
    T x = sin_theta_obj * cos(source[1]);
    T y = sin_theta_obj * sin(source[1]);
    T z = cosTheta(source[0]);
    T x_target, z_target;
    if (parallel) {
        x_target = cos_theta_observer * x - sin_theta_observer * z;
        z_target = sin_theta_observer * x + cos_theta_observer * z;
    } else {
        x_target = sin_theta_observer * x + cos_theta_observer * z;
        z_target = -cos_theta_observer * x + sin_theta_observer * z;
    }
    target[0] = atan2(hypot(x_target, y), z_target);
    target[1] = atan2(y, x_target);
}

/// Wrap `phi` in radians to `[-pi, pi)`, mapping positive pi to negative pi.
// [MET-12] formulas/met/metric.py
template <typename T>
T wrapToPi(T phi) {
    using std::remainder;
    const T pi = boost::math::constants::pi<T>();
    if (phi >= -pi && phi < pi) {
        return phi;
    }
    const T wrapped = remainder(phi, boost::math::constants::two_pi<T>());
    return wrapped == pi ? -pi : wrapped;
}

template <typename T>
constexpr T mapTheta(T theta) {
    const T half_pi = boost::math::constants::half_pi<T>();
    if (theta > half_pi) { // (pi/2, pi] -> (-pi/2, -0]
        return -(boost::math::constants::pi<T>() - theta);
    }
    if (theta <= -half_pi) {
        return theta + boost::math::constants::pi<T>();
    }
    return theta;
}

/// Signed difference in physical colatitude for standard and folded angles.
/// A negative sign bit (including -0) represents theta + pi.
template <typename T>
constexpr T thetaDifference(T x, T y) {
    using std::signbit;
    if (signbit(x) == signbit(y)) {
        return x - y;
    }
    // Subtract pi from the standard angle to preserve small offsets from the south pole.
    const T pi = boost::math::constants::pi<T>();
    if (signbit(x)) {
        return x - (y - pi);
    }
    return (x - pi) - y;
}

/**
 * @brief The modified spherical coordinate maps the polar angle from \f$\theta\in[0,\pi]\f$ to \f[
 * \theta'\equiv\begin{cases}\theta & (\theta\leq\pi/2)\\
 * \theta-\pi & (\theta>\pi/2)\end{cases}.
 * \f]
 * Preserve +0 at the north pole and -0 at the south pole. On arrival keep the
 * incoming meridian until the trajectory crosses the axis.
 * @param[in,out] y State to fold into the modified spherical coordinates.
 * @param[in,out] last_theta Previous polar angle, updated to the folded angle.
 */
template <typename T>
void mapTheta(boost::numeric::ublas::bounded_vector<T, 8> &y, T &last_theta) {
    using std::copysign, std::signbit;
    const T pi = boost::math::constants::pi<T>();
    if (y[2] == 0.) {
        // Arithmetic cancellation can lose the sign of a folded south pole.
        y[2] = copysign(T{0.}, last_theta);
    } else if (y[2] == pi) {
        y[2] = -T{0.};
    } else {
        // The first step may start in the standard chart and cross pi before folding.
        if (signbit(last_theta) != signbit(y[2]) || y[2] > pi) {
            y[2] = y[2] > pi ? pi - y[2] : -y[2];
            y[3] = wrapToPi(y[3] + pi);
            y[6] = -y[6];
        }
        y[2] = mapTheta(y[2]);
    }
    last_theta = y[2];
}

template <typename Stepper, typename T>
void denseStepperMapTheta(Stepper &stepper, T &last_theta) {
    using std::signbit;
    const T current_theta = stepper.current_state()[2], half_pi = boost::math::constants::half_pi<T>();
    if (signbit(last_theta) == signbit(current_theta) && current_theta > -half_pi && current_theta <= half_pi) {
        last_theta = current_theta;
        return;
    }
    auto refreshed_state = stepper.current_state();
    mapTheta(refreshed_state, last_theta);
    stepper.initialize(refreshed_state, stepper.current_time(), stepper.current_time_step());
}
} // namespace sbody
