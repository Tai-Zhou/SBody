/**
 * @file
 * @brief Carlson symmetric integrals and elliptic integrals with real or complex roots.
 */

#pragma once

#include <cmath>
#include <limits>

#include <boost/math/special_functions/ellint_rc.hpp>
#include <boost/math/special_functions/ellint_rd.hpp>
#include <boost/math/special_functions/ellint_rf.hpp>
#include <boost/math/special_functions/ellint_rj.hpp>

#include "math/scalar.hpp"

namespace sbody {
/**
 * @brief Evaluate the finite endpoint contribution to the regularized integral for `p5 = -4`.
 *
 * Let `R(u) = sqrt(U(u) / U(0))`, where `R(u)^2 = (1 + p u + q u^2)(1 + r u + t u^2)`.
 * The endpoint function is `E(u) = (R(u) / (1 + k u) - 1) / u`, with `E(0) = (p + r) / 2 - k`.
 * Divided differences avoid subtracting nearly equal endpoint values.
 *
 * @tparam T Real floating-point type.
 * @param x Upper integration limit.
 * @param y Lower integration limit.
 * @param Rx Normalized square root `R(x)`.
 * @param Ry Normalized square root `R(y)`.
 * @param p Linear coefficient of the first normalized factor.
 * @param q Quadratic coefficient of the first normalized factor.
 * @param r Linear coefficient of the second normalized factor.
 * @param t Quadratic coefficient of the second normalized factor.
 * @param k Slope of the denominator `1 + k u`. Use zero when there is no linear denominator.
 * @return The difference `E(y) - E(x)`, including the limit at zero.
 */
template <typename T>
T regularizedEllipticEndpointDifference(T x, T y, T Rx, T Ry, T p, T q, T r, T t, T k) {
    const T s = p + r, c = q + p * r + t, d = p * t + q * r, e = q * t;
    // Rationalize H(u) = (R(u) - 1) / u, then form divided differences of R and H.
    const T Hy = (s + y * (c + y * (d + y * e))) / (1. + Ry);
    const T sum = x + y, squares = x * x + y * y;
    const T dR = (s + c * sum + d * (squares + x * y) + e * sum * squares) / (Rx + Ry);
    const T dH = (c + d * sum + e * (squares + x * y) - Hy * dR) / (1. + Rx);
    return (x - y) * (k * (Hy - k) / (1. + k * y) - dH) / (1. + k * x);
}

/**
 * @brief Elliptic integral with four linear factors.
 *
 * Integrate `(a5 + b5 u)^(p5/2) / sqrt(U(u))` from `y` to `x`.
 * Here `U(u) = (a1 + b1 u)(a2 + b2 u)(a3 + b3 u)(a4 + b4 u)`.
 * For a cubic radicand use a constant factor `(1, 0)`. The caller supplies the factor order.
 * For positive intercepts and a fifth factor proportional to u, prefer `b3/a3 <= b2/a2 <= b1/a1 <= b4/a4`.
 * On a nonnegative interval this puts the turning factor in slot 3 and keeps the Carlson argument `W2` positive.
 * Regularization requires `W2 > 0` and a nonzero first factor at `x`.
 * For `p5 = -4`, keep factor 4 nonzero at both endpoints.
 * For `p5 = 0`, the fifth factor is ignored. Pass `(a5, b5) = (1, 0)` by convention.
 * For negative powers, `a5` and `b5` cannot both be zero.
 *
 * @tparam T Real floating-point type.
 * @param p5 Twice the exponent of the fifth factor. Allowed values are 0, -2 and -4.
 * @param y Lower integration limit. Must be nonnegative when `regularize` is true.
 * @param x Upper integration limit. Must satisfy `x >= y`.
 * @param a5 Constant term of the fifth factor `a5 + b5 u`.
 * @param b5 Slope of the fifth factor.
 * @param a1 Constant term of the first linear factor.
 * @param b1 Slope of the first linear factor.
 * @param a2 Constant term of the second linear factor.
 * @param b2 Slope of the second linear factor.
 * @param a3 Constant term of the third linear factor.
 * @param b3 Slope of the third linear factor.
 * @param a4 Constant term of the fourth linear factor.
 * @param b4 Slope of the fourth linear factor.
 * @param regularize If true, subtract `F(0)` for `p5 = -2` or `F(0) + u F'(0)` for `p5 = -4`
 *                   from `F(u) = 1 / sqrt(U(u))` before applying the fifth factor. This requires
 *                   `a5 = 0`, `b5 != 0` and positive radicand factors at zero.
 * @return The ordinary or regularized definite integral, with zero for a valid empty interval.
 *         Invalid limits, exponents, fifth factors or regularization requests return NaN.
 *         The regularized integrand uses its continuous limit at zero.
 */
template <typename T>
T ellipticIntegral(int p5, T y, T x, T a5, T b5, T a1, T b1, T a2, T b2, T a3, T b3, T a4, T b4, bool regularize) {
    using std::atanh, std::sqrt;
    if ((p5 != 0 && p5 != -2 && p5 != -4) || (p5 < 0 && a5 == 0. && b5 == 0.) || (regularize && (p5 == 0 || a5 != 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x < y || (regularize && (y < 0. || a1 <= 0. || a2 <= 0. || a3 <= 0. || a4 <= 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x == y) {
        return 0.;
    }
    const T d12 = a1 * b2 - a2 * b1, d13 = a1 * b3 - a3 * b1, d14 = a1 * b4 - a4 * b1;
    const T d23 = a2 * b3 - a3 * b2, d24 = a2 * b4 - a4 * b2, d34 = a3 * b4 - a4 * b3;
    const T X1 = sqrt(a1 + b1 * x), X2 = sqrt(a2 + b2 * x), X3 = sqrt(a3 + b3 * x), X4 = sqrt(a4 + b4 * x);
    const T Y1 = sqrt(a1 + b1 * y), Y2 = sqrt(a2 + b2 * y), Y3 = sqrt(a3 + b3 * y), Y4 = sqrt(a4 + b4 * y);
    const T A = X1 * X2 * Y3 * Y4, B = Y1 * Y2 * X3 * X4;
    const T U2_12 = power2((A + B) / (x - y));
    const T U2_13 = U2_12 - d14 * d23;
    const T U2_14 = U2_12 - d13 * d24;
    const T I1 = 2. * boost::math::ellint_rf(U2_12, U2_13, U2_14);
    if (p5 == 0) {
        return I1;
    }
    if (b5 == 0.) {
        return p5 == -2 ? I1 / a5 : I1 / power2(a5);
    }
    T scale = 1.;
    if (regularize) {
        scale = 1. / (p5 == -2 ? b5 : power2(b5));
        b5 = 1.;
    } else if (a5 == 0. && b5 < 0. && y > 0.) {
        // Carlson's RC term assumes a positive fifth factor.
        b5 = -b5;
        scale = p5 == -2 ? -1. : 1.;
    }
    const T X52 = a5 + b5 * x, Y52 = a5 + b5 * y, b52 = b5 * b5;
    const T d15 = a1 * b5 - a5 * b1, d15_1 = 1. / d15, d25 = a2 * b5 - a5 * b2, d35 = a3 * b5 - a5 * b3,
            d45 = a4 * b5 - a5 * b4;
    const T W2 = U2_12 - d13 * d14 * d25 * d15_1;
    T RC_P2_Q2 = 0.;
    if (regularize) {
        if (W2 <= 0. || X1 == 0. || (p5 == -4 && X4 == 0.)) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        // Combine asinh(z / (W sqrt(x y))) with -log(x/y)/2 using the hyperbolic half-angle identity.
        const T root0 = sqrt(a1 * a2 * a3 * a4);
        const T dx = x - y, W = sqrt(W2), z = root0 * X1 * Y1 / a1;
        // Rationalize 2 z - dx W using deltaA = z^2 - A^2 and deltaB = z^2 - B^2.
        const T C = a4 * d13 / a1;
        const T deltaA = -power2(X1) * (a2 * y * (C + b4 * power2(Y3)) + b2 * x * power2(Y3 * Y4));
        const T deltaB = -power2(Y1) * (a2 * x * (C + b4 * power2(X3)) + b2 * y * power2(X3 * X4));
        const T difference = (2. * (deltaA + deltaB) + power2(A - B) + dx * dx * d13 * d14 * a2 / a1) / (2. * z + dx * W);
        RC_P2_Q2 = 2. * a1 / root0 * atanh(difference / (2. * sqrt(z * z + x * y * W2) + W * (x + y)));
    } else if (X1 != 0. && Y1 != 0.) {
        const T Q2 = X52 * Y52 * W2 / power2(X1 * Y1);
        RC_P2_Q2 = boost::math::ellint_rc(Q2 + d25 * d35 * d45 * d15_1, Q2);
    }
    const T I3 = 2. * (d12 * d13 * d14 * d15_1 / 3. * boost::math::ellint_rj(U2_12, U2_13, U2_14, W2) + RC_P2_Q2);
    if (p5 == -2) {
        return scale * (b5 * I3 - b1 * I1) * d15_1;
    }
    const T I2 = 2. * (d12 * d13 * boost::math::ellint_rd(U2_12, U2_13, U2_14) / 3. + X1 * Y1 / (X4 * Y4 * sqrt(U2_14)));
    // The I3 coefficient already includes the logarithm from subtracting u F'(0).
    T endpoint;
    if (regularize) {
        const T root0 = sqrt(a1 * a2 * a3 * a4);
        const T k1 = b1 / a1, k2 = b2 / a2, k3 = b3 / a3, k4 = b4 / a4;
        endpoint = regularizedEllipticEndpointDifference(x, y, X1 * X2 * X3 * X4 / root0, Y1 * Y2 * Y3 * Y4 / root0, k1 + k4,
                                                         k1 * k4, k2 + k3, k2 * k3, k4) /
                   root0;
    } else {
        endpoint = b52 / (d15 * d25 * d35) * (Y1 * Y2 * Y3 / (Y4 * Y52) - X1 * X2 * X3 / (X4 * X52));
    }
    return scale * (-0.5 * d15_1 * (b1 / d15 + b2 / d25 + b3 / d35 + b4 / d45) * b5 * I3 +
                    b52 * d24 * d34 / (2. * d15 * d25 * d35 * d45) * I2 +
                    (b1 * b1 - d12 * d13 * b52 / (2. * d25 * d35)) * power2(d15_1) * I1 + endpoint);
}

/**
 * @brief Elliptic integral with one quadratic and two linear factors.
 *
 * Integrate `(a5 + b5 u)^(p5/2) / sqrt(U(u))` from `y` to `x`.
 * Here `U(u) = (a1 + b1 u)(f + g u + h u^2)(a4 + b4 u)`.
 * For a cubic radicand use a constant factor `(1, 0)`. The caller supplies the factor order.
 * For positive intercepts and a fifth factor proportional to u, prefer `b1/a1 <= b4/a4`.
 * On a nonnegative interval this puts the turning factor in slot 1.
 * For `p5 = -4`, keep factor 4 nonzero at both endpoints.
 * For `p5 = 0`, the fifth factor is ignored. Pass `(a5, b5) = (1, 0)` by convention.
 * For negative powers, `a5` and `b5` cannot both be zero.
 *
 * @tparam T Real floating-point type.
 * @param p5 Twice the exponent of the fifth factor. Allowed values are 0, -2 and -4.
 * @param y Lower integration limit. Must be nonnegative when `regularize` is true.
 * @param x Upper integration limit. Must satisfy `x >= y`.
 * @param a5 Constant term of the fifth factor `a5 + b5 u`.
 * @param b5 Slope of the fifth factor.
 * @param f Constant term of the quadratic factor.
 * @param g Linear coefficient of the quadratic factor.
 * @param h Quadratic coefficient of the quadratic factor.
 * @param a1 Constant term of the linear factor in slot 1.
 * @param b1 Slope of the linear factor in slot 1.
 * @param a4 Constant term of the linear factor in slot 4.
 * @param b4 Slope of the linear factor in slot 4.
 * @param regularize If true, subtract `F(0)` for `p5 = -2` or `F(0) + u F'(0)` for `p5 = -4`
 *                   from `F(u) = 1 / sqrt(U(u))` before applying the fifth factor. This requires
 *                   `a5 = 0`, `b5 != 0` and positive radicand factors at zero.
 * @return The ordinary or regularized definite integral, with zero for a valid empty interval.
 *         Invalid limits, exponents, fifth factors or regularization requests return NaN.
 *         The regularized integrand uses its continuous limit at zero.
 */
template <typename T>
T ellipticIntegral2Complex(int p5, T y, T x, T a5, T b5, T f, T g, T h, T a1, T b1, T a4, T b4, bool regularize) {
    using std::log1p, std::sqrt;
    if ((p5 != 0 && p5 != -2 && p5 != -4) || (p5 < 0 && a5 == 0. && b5 == 0.) || (regularize && (p5 == 0 || a5 != 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x < y || (regularize && (y < 0. || f <= 0. || a1 <= 0. || a4 <= 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x == y) {
        return 0.;
    }
    const T b12 = b1 * b1;
    const T X1 = sqrt(a1 + b1 * x), X4 = sqrt(a4 + b4 * x);
    const T Y1 = sqrt(a1 + b1 * y), Y4 = sqrt(a4 + b4 * y);
    const T xi = sqrt(f + (g + h * x) * x), eta = sqrt(f + (g + h * y) * y);
    const T U = (X1 * X4 * eta + Y1 * Y4 * xi) / (x - y), U2 = U * U;
    const T M2 = power2(X1 * Y4 + X4 * Y1) * (power2((xi + eta) / (x - y)) - h);
    const T c2_11 = 2 * (f * b12 - g * a1 * b1 + h * a1 * a1), c2_44 = 2 * (f * b4 * b4 - g * a4 * b4 + h * a4 * a4);
    const T c2_14 = 2. * f * b1 * b4 - g * (a1 * b4 + a4 * b1) + 2. * h * a1 * a4;
    const T c11 = sqrt(c2_11), c44 = sqrt(c2_44), c11_c44 = c11 * c44;
    const T L2p = M2 + c2_14 + c11_c44;
    // The product L2m L2p = 4 M2 U2 avoids cancellation near a conjugate pair close to a turn.
    const T L2m = 4. * M2 * U2 / L2p;
    const T I1 = 4. * boost::math::ellint_rf(M2, L2m, L2p);
    if (p5 == 0) {
        return I1;
    }
    if (b5 == 0.) {
        return p5 == -2 ? I1 / a5 : I1 / power2(a5);
    }
    T scale = 1.;
    if (regularize) {
        scale = 1. / (p5 == -2 ? b5 : power2(b5));
        b5 = 1.;
    } else if (a5 == 0. && b5 < 0. && y > 0.) {
        // Carlson's RC term assumes a positive fifth factor.
        b5 = -b5;
        scale = p5 == -2 ? -1. : 1.;
    }
    const T X52 = a5 + b5 * x, Y52 = a5 + b5 * y, b52 = b5 * b5;
    const T c2_15 = 2. * f * b1 * b5 - g * (a1 * b5 + a5 * b1) + 2. * h * a1 * a5;
    const T c2_55 = 2 * (f * b52 - g * a5 * b5 + h * a5 * a5), c55 = sqrt(c2_55);
    const T d14 = a1 * b4 - a4 * b1, d15 = a1 * b5 - a5 * b1, d15_1 = 1. / d15, d45 = a4 * b5 - a5 * b4;
    const T W2p_minus_M2 = d14 * (c2_15 + c11 * c55) * d15_1;
    const T W2p = M2 + W2p_minus_M2;
    T RC_U2_W2 = 0., RC_P2_Q2 = 0.;
    if (regularize) {
        if (p5 == -4 && X4 == 0.) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        // Combine both RC terms with -log(x/y)/2 before evaluation. The ratio remains finite
        // even when X1 and y both vanish. Rationalize (Y4 eta - c Y1) / y.
        const T c = sqrt(f * a4 / a1);
        const T slope = (f * d14 / a1 + a4 * g + y * (b4 * g + h * (a4 + b4 * y))) / (Y4 * eta + c * Y1);
        const T denominator = Y1 * X4 * xi + X1 * (c * Y1 + x * slope);
        const T dx = x - y;
        const T cross = dx * (b1 * f - a1 * (g + h * (x + y)) - b1 * h * x * y) / (X1 * eta + Y1 * xi);
        const T difference = dx * (c11 * sqrt(0.5 * a4 / a1) - X1 * slope + b4 * cross / (X4 + Y4));
        RC_P2_Q2 = a1 / sqrt(f * a1 * a4) * log1p(difference / denominator);
    } else {
        T W2;
        if (a5 == 0. && d14 >= 0. && a1 > 0. && a4 > 0. && f > 0. && y > 0.) {
            // Expand the numerator of W2 using
            // c2_11 (x-y)^2 / 2 = X1^4 eta^2 + Y1^4 xi^2 - X1^2 Y1^2 (2f + g(x+y) + 2hxy).
            // At X1 = 0 only the term proportional to y survives.
            const T X1Y1 = X1 * Y1;
            W2 = (d14 / a1 * (x * power2(X1 * eta) + y * power2(Y1 * xi)) +
                  X1Y1 * (2. * X4 * Y4 * xi * eta + a4 / a1 * X1Y1 * (2. * f + g * (x + y) + 2. * h * x * y))) /
                 power2(x - y);
        } else {
            W2 = U2 - 0.5 * c2_11 * d45 * d15_1;
        }
        RC_U2_W2 = boost::math::ellint_rc(U2, W2);
        if (X1 != 0. && Y1 != 0.) {
            const T Q2 = X52 * Y52 * W2 / power2(X1 * Y1);
            RC_P2_Q2 = boost::math::ellint_rc(Q2 + 0.5 * c2_55 * d45 * d15_1, Q2);
        }
    }
    const T I3 =
        2. * (c11 / (3. * c55) * (4. * W2p_minus_M2 * boost::math::ellint_rj(M2, L2m, L2p, W2p) - 1.5 * I1 + 3. * RC_U2_W2) +
              RC_P2_Q2);
    if (p5 == -2) {
        return scale * (b5 * I3 - b1 * I1) * d15_1;
    }
    const T I2 = 2. * (c11 / (3. * c44) * (4. * (c2_14 + c11_c44) * boost::math::ellint_rd(M2, L2m, L2p) - 1.5 * I1 + 3. / U) +
                       X1 * Y1 / (X4 * Y4 * U));
    T endpoint;
    if (regularize) {
        const T root0 = sqrt(a1 * f * a4);
        const T k1 = b1 / a1, k4 = b4 / a4;
        endpoint = regularizedEllipticEndpointDifference(x, y, X1 * xi * X4 / root0, Y1 * eta * Y4 / root0, k1 + k4, k1 * k4,
                                                         g / f, h / f, k4) /
                   root0;
    } else {
        endpoint = b52 / (0.5 * d15 * c2_55) * (Y1 * eta / (Y4 * Y52) - X1 * xi / (X4 * X52));
    }
    return scale *
           (-0.5 * d15_1 * ((b1 * b5) / d15 + 2. * b5 * (g * b5 - 2. * h * a5) / c2_55 + (b4 * b5) / d45) * I3 +
            b52 * 0.5 * c2_44 / (d15 * d45 * c2_55) * I2 + (b12 - 0.5 * c2_11 * b52 / c2_55) * power2(d15_1) * I1 + endpoint);
}

/**
 * @brief Elliptic integral with two quadratic factors.
 *
 * Integrate `(a5 + b5 u)^(p5/2) / sqrt(U(u))` from `y` to `x`.
 * Here `U(u) = (f1 + g1 u + h1 u^2)(f2 + g2 u + h2 u^2)`.
 * For `p5 = 0`, the fifth factor is ignored. Pass `(a5, b5) = (1, 0)` by convention.
 * For negative powers, `a5` and `b5` cannot both be zero.
 *
 * @tparam T Real floating-point type.
 * @param p5 Twice the exponent of the fifth factor. Allowed values are 0, -2 and -4.
 * @param y Lower integration limit. Must be nonnegative when `regularize` is true.
 * @param x Upper integration limit. Must satisfy `x >= y`.
 * @param a5 Constant term of the fifth factor `a5 + b5 u`.
 * @param b5 Slope of the fifth factor.
 * @param f1 Constant term of the first quadratic factor.
 * @param g1 Linear coefficient of the first quadratic factor.
 * @param h1 Quadratic coefficient of the first quadratic factor.
 * @param f2 Constant term of the second quadratic factor.
 * @param g2 Linear coefficient of the second quadratic factor.
 * @param h2 Quadratic coefficient of the second quadratic factor.
 * @param regularize If true, subtract `F(0)` for `p5 = -2` or `F(0) + u F'(0)` for `p5 = -4`
 *                   from `F(u) = 1 / sqrt(U(u))` before applying the fifth factor. This requires
 *                   `a5 = 0`, `b5 != 0` and positive radicand factors at zero.
 * @return The ordinary or regularized definite integral, with zero for a valid empty interval.
 *         Invalid limits, exponents, fifth factors or regularization requests return NaN.
 *         The regularized integrand uses its continuous limit at zero.
 */
template <typename T>
T ellipticIntegral4Complex(int p5, T y, T x, T a5, T b5, T f1, T g1, T h1, T f2, T g2, T h2, bool regularize) {
    using std::abs, std::atanh, std::sqrt;
    if ((p5 != 0 && p5 != -2 && p5 != -4) || (p5 < 0 && a5 == 0. && b5 == 0.) || (regularize && (p5 == 0 || a5 != 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x < y || (regularize && (y < 0. || f1 <= 0. || f2 <= 0.))) {
        return std::numeric_limits<T>::quiet_NaN();
    }
    if (x == y) {
        return 0.;
    }
    const T x_y_1 = 1. / (x - y);
    const T xi12 = f1 + (g1 + h1 * x) * x, eta12 = f1 + (g1 + h1 * y) * y;
    const T xi22 = f2 + (g2 + h2 * x) * x, eta22 = f2 + (g2 + h2 * y) * y;
    const T xi1 = sqrt(xi12), eta1 = sqrt(eta12);
    const T xi2 = sqrt(xi22), eta2 = sqrt(eta22);
    const T theta1 = xi12 + eta12 - h1 * power2(x - y);
    const T theta2 = xi22 + eta22 - h2 * power2(x - y);
    const T zeta1 = sqrt(2. * xi1 * eta1 + theta1), zeta2 = sqrt(2. * xi2 * eta2 + theta2);
    const T U = (xi1 * eta2 + xi2 * eta1) * x_y_1, U2 = U * U;
    const T M = zeta1 * zeta2 * x_y_1;
    const T M2 = M * M;
    const T delta11_2 = 4. * f1 * h1 - g1 * g1, delta12_2 = 2. * (f1 * h2 + f2 * h1) - g1 * g2,
            delta22_2 = 4. * f2 * h2 - g2 * g2;
    T Delta;
    if (f1 > 0. && f2 > 0. && delta11_2 >= 0. && delta22_2 >= 0.) {
        // Avoid subtracting nearly equal products when the conjugate pairs coalesce.
        const T A = delta11_2 * f2 / f1, B = delta22_2 * f1 / f2;
        const T C = power2(g1 * f2 - g2 * f1) / (f1 * f2);
        Delta = 0.5 * sqrt(power2(A - B) + C * (2. * (A + B) + C));
    } else {
        Delta = sqrt(delta12_2 * delta12_2 - delta11_2 * delta22_2);
    }
    const T Delta_p = delta12_2 + Delta;
    const T L2p = M2 + Delta_p, L2m = 4. * M2 * U2 / L2p;
    const T RF = boost::math::ellint_rf(M2, L2m, L2p);
    if (p5 == 0) {
        return 4. * RF;
    }
    if (b5 == 0.) {
        return p5 == -2 ? 4. * RF / a5 : 4. * RF / power2(a5);
    }
    T scale = 1.;
    if (regularize) {
        scale = 1. / (p5 == -2 ? b5 : power2(b5));
        b5 = 1.;
    }
    const T alpha15 = 2. * f1 * b5 - g1 * a5, beta15 = g1 * b5 - 2. * h1 * a5;
    const T alpha25 = 2. * f2 * b5 - g2 * a5, beta25 = g2 * b5 - 2. * h2 * a5;
    const T gamma1 = 0.5 * (alpha15 * b5 - beta15 * a5), gamma2 = 0.5 * (alpha25 * b5 - beta25 * a5);
    const T gamma1_1 = 1. / gamma1, gamma2_1 = 1. / gamma2;
    const T Lambda = delta11_2 * gamma2 * gamma1_1;
    const T Omega2 = M2 + Lambda;
    const T psi = 0.5 * (alpha15 * beta25 - alpha25 * beta15);
    const T S = 0.5 * (M2 + delta12_2) - U2, S2 = S * S;
    const T a = S * Omega2 / U + 2. * Lambda * U, a2 = a * a;
    const T Z2 = S2 / U2 + Lambda;
    const T b2 = Z2 * Omega2 * Omega2;
    // Divided difference of Q2(x) Q1(y) - Q1(x) Q2(y) for the two quadratic factors.
    const T cross = f1 * g2 - f2 * g1 + (f1 * h2 - f2 * h1) * (x + y) + (g1 * h2 - g2 * h1) * x * y;
    T X_RC;
    if (regularize) {
        // The RC logarithm contains log(x/y). Remove it using the hyperbolic half-angle identity.
        const T root0 = sqrt(f1 * f2), dx = x - y, dx_U = dx / U;
        const T K = S * dx_U, Z = dx * sqrt(Z2);
        // K = xi1 xi2 + eta1 eta2 - (dx/U)(h2 xi1 eta1 + h1 xi2 eta2).
        // Rationalize K - 2 root0 and Z - 2 root0 to retain precision near zero.
        const T Rx_minus_root0 = x * ((g1 + h1 * x) * xi22 + f1 * (g2 + h2 * x)) / (xi1 * xi2 + root0);
        const T Ry_minus_root0 = y * ((g1 + h1 * y) * eta22 + f1 * (g2 + h2 * y)) / (eta1 * eta2 + root0);
        const T Km = Rx_minus_root0 + Ry_minus_root0 - dx_U * (h2 * xi1 * eta1 + h1 * xi2 * eta2);
        const T Zm = (Km * (K + 2. * root0) + Lambda * dx * dx) / (Z + 2. * root0);
        const T numerator = dx * (2. * root0 * (g1 / f1 * x * y - cross / U2) - (x + y) * Zm);
        const T denominator = 2. * abs(2. * f2 * xi1 * eta1 * dx_U + x * y * K) + (x * x + y * y) * Z;
        X_RC = atanh(numerator / denominator) / root0;
    } else {
        const T xi5 = a5 + b5 * x, eta5 = a5 + b5 * y;
        const T X = 0.5 * x_y_1 * (xi5 * (alpha15 + beta15 * y) * eta2 / eta1 + eta5 * (alpha15 + beta15 * x) * xi2 / xi1);
        const T mu = gamma1 * xi5 * eta5 / (xi1 * eta1);
        const T T_root = mu * S + 2. * gamma1 * gamma2;
        const T V_factor = S2 + Lambda * U2;
        X_RC = X * boost::math::ellint_rc(power2(T_root), mu * mu * V_factor);
    }
    const T H = delta11_2 * psi * gamma1_1 * gamma1_1 *
                    (boost::math::ellint_rj(M2, L2m, L2p, Omega2) / 3. + 0.5 * boost::math::ellint_rc(a2, b2)) -
                X_RC;
    if (p5 == -2) {
        return -2. * scale * (b5 * H + beta15 * RF * gamma1_1);
    }
    T B;
    if (regularize) {
        // Divided difference of sqrt(Q2/Q1) keeps B proportional to the interval length.
        const T slope = cross / ((xi2 / xi1 + eta2 / eta1) * xi12 * eta12);
        B = (x - y) * (h1 * xi2 / xi1 + (0.5 * g1 + h1 * y) * slope);
    } else {
        const T xi1p = (g1 + 2. * h1 * x) / (2. * xi1), eta_1p = (g1 + 2. * h1 * y) / (2. * eta1);
        B = xi1p * xi2 - eta_1p * eta2;
    }
    const T G = 2. * Delta * Delta_p * boost::math::ellint_rd(M2, L2m, L2p) / 3. + Delta / (2. * U) +
                (delta12_2 * theta1 - delta11_2 * theta2) / (4. * xi1 * eta1 * U);
    const T Sigma = G - Delta_p * RF + B;
    T endpoint;
    if (regularize) {
        const T root0 = sqrt(f1 * f2);
        endpoint = root0 * regularizedEllipticEndpointDifference(x, y, xi1 * xi2 / root0, eta1 * eta2 / root0, g1 / f1, h1 / f1,
                                                                 g2 / f2, h2 / f2, T{0});
    } else {
        endpoint = b5 * (eta1 * eta2 / (a5 + b5 * y) - xi1 * xi2 / (a5 + b5 * x));
    }
    return scale * (b5 * (beta15 * gamma1_1 + beta25 * gamma2_1) * H + power2(beta15 * gamma1_1) * RF +
                    b5 * b5 * (Sigma + endpoint) * gamma1_1 * gamma2_1);
}
} // namespace sbody
