/**
 * @file
 * @brief Numerical checks of Carlson, Legendre and Jacobi elliptic functions and integrals.
 */

#define BOOST_TEST_MODULE special_functions_test

#include <array>
#include <cmath>

#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/ellint_1.hpp>
#include <boost/math/special_functions/ellint_2.hpp>
#include <boost/math/special_functions/ellint_3.hpp>
#include <boost/math/special_functions/ellint_rc.hpp>
#include <boost/math/special_functions/ellint_rj.hpp>
#include <boost/math/special_functions/jacobi_elliptic.hpp>
#include <boost/test/included/unit_test.hpp>

#include "math/special_functions.hpp"

using namespace std;
using namespace sbody;

BOOST_AUTO_TEST_CASE(TestCarlsonRC) {
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rc(static_cast<long double>(0.1), static_cast<long double>(-0.2)),
                               1.2022125790504758, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rc(static_cast<long double>(1.0), static_cast<long double>(2.0)),
                               0.7853981633974483, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rc(static_cast<long double>(0.5), static_cast<long double>(1.0)),
                               1.1107207345395915, 1e-15);
}

BOOST_AUTO_TEST_CASE(TestCarlsonRJ) {
    // For p = -1, partial fractions give 3/2 times the difference RC(0, -1) - RC(0, 1).
    // The first term has zero Cauchy principal value.
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rj(0.0l, 1.0l, 1.0l, -1.0l),
                               -0.75l * boost::math::constants::pi<long double>(), 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rj(0.2l, 0.1l, 0.3l, 0.4l), 7.584662876718954, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rj(1.0l, 2.0l, 3.0l, 4.0l), 0.2398480997495678l, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_rj(0.5l, 0.5l, 1.0l, 0.5l), 2.260648559158617l, 1e-15);
}

BOOST_AUTO_TEST_CASE(TestEllint_1) {
    const long double phi = 0.5l;
    const long double k = 0.2l;
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_1(k, phi), 0.5007959922424561, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_1(k), 1.5868678474541662, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_1(0.5l, 1.0l), 1.0373561200021773l, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_1(0.0l), boost::math::constants::pi<long double>() / 2., 1e-15);
}

BOOST_AUTO_TEST_CASE(TestEllint_2) {
    const long double phi = 0.5l;
    const long double k = 0.2l;
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_2(k, phi), 0.49920624167354444, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_2(k), 1.5549685462425293, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_2(0.5l, 1.0l), 0.9648764542686275l, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(boost::math::ellint_2(0.0l), boost::math::constants::pi<long double>() / 2., 1e-15);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegralFifthFactor) {
    // A constant fourth factor also makes d45 vanish when the fifth factor is constant.
    const auto evaluate = [](int p5, double a5, double b5, bool regularize, double x) {
        return std::array{ellipticIntegral(p5, 0.1, x, a5, b5, 1., 1., 2., 1., 3., 1., 1., 0., regularize),
                          ellipticIntegral2Complex(p5, 0.1, x, a5, b5, 6., 5., 1., 1., 1., 1., 0., regularize),
                          ellipticIntegral4Complex(p5, 0.1, x, a5, b5, 2., 3., 1., 12., 7., 1., regularize)};
    };

    // Validate parameters before returning zero for an empty interval.
    for (double x : {0.1, 0.2}) {
        for (double value : evaluate(0, 0., 1., true, x)) {
            BOOST_CHECK(std::isnan(value));
        }
        for (int p5 : {-2, -4}) {
            for (bool regularize : {false, true}) {
                for (double value : evaluate(p5, 0., 0., regularize, x)) {
                    BOOST_CHECK(std::isnan(value));
                }
            }
            for (double value : evaluate(p5, 1., -2., true, x)) {
                BOOST_CHECK(std::isnan(value));
            }
            for (double value : evaluate(p5, 0., 2., true, x)) {
                BOOST_CHECK(std::isfinite(value));
            }
        }
    }

    const auto base = evaluate(0, 1., 0., false, 0.2);
    // The unit factor is a call-site convention only. A zero exponent ignores both coefficients.
    const auto ignored = evaluate(0, 0., 0., false, 0.2);
    const auto simple = evaluate(-2, -2., 0., false, 0.2);
    const auto squared = evaluate(-4, -2., 0., false, 0.2);
    for (std::size_t i = 0; i < base.size(); ++i) {
        BOOST_CHECK_EQUAL(ignored[i], base[i]);
        BOOST_CHECK_EQUAL(simple[i], -base[i] / 2.);
        BOOST_CHECK_EQUAL(squared[i], base[i] / 4.);
    }
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegralLimits) {
    const auto evaluate = [](double y, double x, bool regularize) {
        const int p5 = regularize ? -2 : 0;
        const double a5 = regularize ? 0. : 1., b5 = regularize ? 1. : 0.;
        return std::array{ellipticIntegral(p5, y, x, a5, b5, 1., 1., 2., 1., 3., 1., 1., 0., regularize),
                          ellipticIntegral2Complex(p5, y, x, a5, b5, 6., 5., 1., 1., 1., 1., 0., regularize),
                          ellipticIntegral4Complex(p5, y, x, a5, b5, 2., 3., 1., 12., 7., 1., regularize)};
    };
    for (bool regularize : {false, true}) {
        for (double value : evaluate(0.2, 0.1, regularize)) {
            BOOST_CHECK(std::isnan(value));
        }
        for (double value : evaluate(0., 0., regularize)) {
            BOOST_CHECK_EQUAL(value, 0.);
        }
    }
    // A negative lower limit is invalid for regularization even on an empty interval.
    for (double x : {-0.2, -0.1, 0.1}) {
        for (double value : evaluate(-0.2, x, true)) {
            BOOST_CHECK(std::isnan(value));
        }
        for (double value : evaluate(-0.2, x, false)) {
            BOOST_CHECK(std::isfinite(value));
        }
    }
}

BOOST_AUTO_TEST_CASE(TestRegularizedEllipticIntegrals) {
    // Independent 72-digit quadrature of the Taylor-subtracted integrands, including a turn at x = 1/8.
    for (double y : {0., 0x1p-36}) {
        for (double b5 : {1., -2., 10.}) {
            for (int p5 : {-2, -4}) {
                const double scale = p5 == -2 ? 1. / b5 : 1. / (b5 * b5);
                const double real = p5 == -2 ? 2.373405320272546 : (y == 0. ? 28.30353229164989 : 28.303532289694836);
                const double mixed = p5 == -2 ? 0.6777570798533467 : (y == 0. ? 7.506409627141854 : 7.506409626805791);
                const double complex =
                    p5 == -2 ? -0.003305982231461195 : (y == 0. ? -0.052453982374820185 : -0.05245398236887939);
                BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral(p5, y, 0.125, 0., b5, 1., -1., 1., -2., 0.125, -1., 1., 11., true),
                                           scale * real, 1e-13);
                BOOST_CHECK_CLOSE_FRACTION(
                    ellipticIntegral2Complex(p5, y, 0.125, 0., b5, 3., 18., 36., 0.125, -1., 2., 4., true), scale * mixed,
                    1e-13);
                BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(p5, y, 0.125, 0., b5, 2., -2., 4., 3., 3., 3., true),
                                           scale * complex, 1e-12);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestRegularizedEllipticIntegralLinearTerm) {
    // All three factorizations give U = (1+u)(2+u)(3+u) with U(0) = 6 and U'(0) = 11.
    for (int p5 : {-2, -4}) {
        const double expected = p5 == -2 ? -0.04450922333070464 : 0.036916051965887826;
        BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral(p5, 0., 0.125, 0., 1., 1., 1., 2., 1., 3., 1., 1., 0., true), expected,
                                   1e-13);
        BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral2Complex(p5, 0., 0.125, 0., 1., 6., 5., 1., 1., 1., 1., 0., true), expected,
                                   1e-13);
        BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(p5, 0., 0.125, 0., 1., 2., 3., 1., 3., 1., 0., true), expected,
                                   1e-13);
    }
}

BOOST_AUTO_TEST_CASE(TestRegularizedEllipticIntegralEndpoints) {
    // The first order gives W2 < 0. The second uses the same factors with the turn in slot 3.
    BOOST_CHECK(std::isnan(ellipticIntegral(-2, 0., 1., 0., 1., 1., 2., 1., 0.5, 1., -1., 1., 0., true)));
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral(-2, 0., 1., 0., 1., 1., 0.5, 1., 0., 1., -1., 1., 2., true),
                               0.009768100842486472, 1e-13);
    // Singular endpoint denominators are rejected without changing the supplied factor order.
    BOOST_CHECK(std::isnan(ellipticIntegral(-2, 0., 0.125, 0., 1., 0.125, -1., 1., 11., 1., -2., 1., -1., true)));
    BOOST_CHECK(std::isnan(ellipticIntegral(-4, 0., 0.125, 0., 1., 1., -1., 1., -2., 1., 11., 0.125, -1., true)));
    BOOST_CHECK(std::isnan(ellipticIntegral2Complex(-4, 0., 0.125, 0., 1., 3., 18., 36., 2., 4., 0.125, -1., true)));
    // Adjacent floating-point endpoints and two nearly coincident conjugate pairs.
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral4Complex(-4, std::nextafter(0.1, 0.), 0.1, 0., 1., 2., -2., 4., 3., 3., 3., true),
        -5.911686641273606e-18, 1e-13);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral4Complex(-2, 0.01, 0.125, 0., 1., 1., 0.126, 1.01, 1., 0.1260000001, 1.0100000001, true),
        -0.02198609052400541, 1e-13);
}

BOOST_AUTO_TEST_CASE(TestRegularizedEllipticIntegralAtOrigin) {
    // U(u) = (1+u^2)^2 gives -u/(1+u^2) and -1/(1+u^2) after subtraction.
    for (int p5 : {-2, -4}) {
        for (double y : {0., 0.05}) {
            constexpr double X = 0.1;
            const double expected = p5 == -2 ? 0.5 * (std::log1p(y * y) - std::log1p(X * X)) : std::atan(y) - std::atan(X);
            BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(p5, y, X, 0., 1., 1., 0., 1., 1., 0., 1., true), expected,
                                       1e-13);
        }
    }
    // A very short interval at zero has a J2 of order x^2, much smaller than machine epsilon.
    BOOST_CHECK_SMALL(
        ellipticIntegral(-2, 0., 1e-10, 0., 1., 1., -1., 1., -2., 0.125, -1., 1., 11., true) - 6.71751441999941e-19, 1e-24);
    BOOST_CHECK_SMALL(
        ellipticIntegral2Complex(-2, 0., 1e-10, 0., 1., 3., 18., 36., 0.125, -1., 2., 4., true) - 1.154700538702568e-19, 1e-24);
    BOOST_CHECK_SMALL(ellipticIntegral4Complex(-2, 0., 1e-10, 0., 1., 2., -2., 4., 3., 3., 3., true) + 2.041241452387357e-21,
                      1e-25);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegralRadialFactors) {
    // References from 75-digit mpmath quadrature with u = 1/8 - z^2 at the turn.
    // In the cubic case the first factor is constant, so b1 = 0.
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral(-4, 0x1p-36, 0.125, 0., 1., 1., 0., 1., -2., 0.125, -1., 1., 10., false),
                               194368032002.22083, 1e-13);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral(-2, 0x1p-36, 0.1, 0., -2., 1., -1., 1., -2., 0.125, -1., 1., 11., false),
                               -0.5 * 64.87974930636282, 1e-13);

    // A non-unit quadratic and a turn in the first linear factor.
    for (double x : {0.1, 0.125}) {
        const double I2 = x == 0.125 ? 27.090212024618108 : 26.355628682443854;
        const double I4 = x == 0.125 ? 79350416782.46846 : 79350416776.10613;
        for (double b5 : {1., -2.}) {
            BOOST_CHECK_CLOSE_FRACTION(
                ellipticIntegral2Complex(-2, 0x1p-36, x, 0., b5, 3., 18., 36., 0.125, -1., 2., 4., false), I2 / b5, 1e-13);
            BOOST_CHECK_CLOSE_FRACTION(
                ellipticIntegral2Complex(-4, 0x1p-36, x, 0., b5, 3., 18., 36., 0.125, -1., 2., 4., false), I4 / (b5 * b5),
                1e-13);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegral) {
    // Integral of (0.5+u)^(p5/2) / sqrt((1+u)(2+u)(3+u)(4+u)) from 0.1 to 0.2;
    // the reference values come from mpmath.quad.
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral(0, 0.1l, 0.2l, 1.0l, 0.0l, 1.0l, 1.0l, 2.0l, 1.0l, 3.0l, 1.0l, 4.0l, 1.0l, false),
        0.017600181810740477l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral(-2, 0.1l, 0.2l, 0.5l, 1.0l, 1.0l, 1.0l, 2.0l, 1.0l, 3.0l, 1.0l, 4.0l, 1.0l, false),
        0.027163810536225407l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral(-4, 0.1l, 0.2l, 0.5l, 1.0l, 1.0l, 1.0l, 2.0l, 1.0l, 3.0l, 1.0l, 4.0l, 1.0l, false),
        0.042007168764765724l, 1e-12);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegral2Complex) {
    // xi^2 = (2+u)(3+u), X1^2 = 1+u, X4^2 = 4+u: the same integral as TestEllipticIntegral.
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral2Complex(0, 0.1l, 0.2l, 1.0l, 0.0l, 6.0l, 5.0l, 1.0l, 1.0l, 1.0l, 4.0l, 1.0l, false),
        0.017600181810740477l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral2Complex(-2, 0.1l, 0.2l, 0.5l, 1.0l, 6.0l, 5.0l, 1.0l, 1.0l, 1.0l, 4.0l, 1.0l, false),
        0.027163810536225407l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral2Complex(-4, 0.1l, 0.2l, 0.5l, 1.0l, 6.0l, 5.0l, 1.0l, 1.0l, 1.0l, 4.0l, 1.0l, false),
        0.042007168764765724l, 1e-12);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegral2ComplexNearDoubleRoot) {
    // The quadratic (1 - 8u)^2 + 2^-26 u^2 nearly vanishes at the turn.
    // References from 65-digit mpmath quadrature with u = (1 - z^2) / 8.
    constexpr double H = 64. + 0x1p-26;
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral2Complex(0, 0.015625, 0.125, 1., 0., 1., -16., H, 1., -8., 1., 24., false),
                               59.25209348700324, 1e-11);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral2Complex(-2, 0.015625, 0.125, 0., 1., 1., -16., H, 1., -8., 1., 24., false),
                               476.1980822661145, 1e-11);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral2Complex(-2, 0.015625, 0.125, 0., 1., 1., -16., H, 1., -8., 1., 24., true),
                               474.11864072443467, 1e-11);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegral4Complex) {
    // Coalescing conjugate pairs on a polar Kerr ray give the elementary integral of 1/(1+a^2 u^2).
    constexpr double A = 0.9;
    for (double g : {0., 1.e-10}) {
        const double integral = ellipticIntegral4Complex(0, 0.01, 0.125, 1., 0., 1., -g, A * A, 1., g, A * A, false);
        BOOST_CHECK_SMALL(integral - (std::atan(0.125 * A) - std::atan(0.01 * A)) / A, 1e-14);
    }
    // With h2 one ulp above h1, the direct difference of products for Delta^2 rounds negative.
    // The integral agrees with the coincident-pair limit to double precision.
    const double h2 = std::nextafter(1., 2.);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(0, 0.01, 0.125, 1., 0., 1., 0., 1., 1., 0., h2, false),
                               std::atan(0.125) - std::atan(0.01), 1e-14);
    // xi1^2 = (1+u)(2+u), xi2^2 = (3+u)(4+u): the same integral as TestEllipticIntegral.
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(0, 0.1l, 0.2l, 1.0l, 0.0l, 2.0l, 3.0l, 1.0l, 12.0l, 7.0l, 1.0l, false),
                               0.017600181810740477l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(-2, 0.1l, 0.2l, 0.5l, 1.0l, 2.0l, 3.0l, 1.0l, 12.0l, 7.0l, 1.0l, false),
                               0.027163810536225407l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(ellipticIntegral4Complex(-4, 0.1l, 0.2l, 0.5l, 1.0l, 2.0l, 3.0l, 1.0l, 12.0l, 7.0l, 1.0l, false),
                               0.042007168764765724l, 1e-12);
}

BOOST_AUTO_TEST_CASE(TestEllipticIntegralGeokerrPattern) {
    // The real call pattern: a5 = 0, b5 = 1 and the four roots alternate in sign
    // (u1 = -2, u2 = 5, u3 = 10, u4 = 20).  The exact integral is
    // int_0.1^0.2 du / (u sqrt((2+u)(5-u)(10-u)(20-u))) = 0.1108085561343723.
    // All three routines must agree with that value for p5 = -4.
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral(-4, 0.1l, 0.2l, 0.0l, 1.0l, 2.0l, 1.0l, 5.0l, -1.0l, 10.0l, -1.0l, 20.0l, -1.0l, false),
        0.1108085561343723l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral2Complex(-4, 0.1l, 0.2l, 0.0l, 1.0l, 50.0l, -15.0l, 1.0l, 2.0l, 1.0l, 20.0l, -1.0l, false),
        0.1108085561343723l, 1e-12);
    BOOST_CHECK_CLOSE_FRACTION(
        ellipticIntegral4Complex(-4, 0.1l, 0.2l, 0.0l, 1.0l, 10.0l, 3.0l, -1.0l, 200.0l, -30.0l, 1.0l, false),
        0.1108085561343723l, 1e-12);
}

BOOST_AUTO_TEST_CASE(TestJacobiElliptic) {
    const double k = 0.2l;
    const double u = 0.5l;
    double cn, dn;
    double sn = boost::math::jacobi_elliptic(k, u, &cn, &dn);
    BOOST_CHECK_CLOSE_FRACTION(sn, 0.47873005322805676, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(cn, 0.8779621496034222, 1e-15);
    BOOST_CHECK_CLOSE_FRACTION(dn, 0.9954057973738401, 1e-15);
}
