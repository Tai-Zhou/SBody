/**
 * @file
 * @brief Numerical comparison for MET-01/MET-02/MET-08 and the ORB-06/ORB-07 positive-rate
 *        guard; reference values come from sympy via formulas/met/metric.py
 */

#define BOOST_TEST_MODULE kerr_metric_test

#include <array>
#include <cmath>
#include <limits>
#include <tuple>

#include <boost/test/included/unit_test.hpp>

#include "metric/kerr.hpp"
#include "metric/schwarzschild.hpp"

using namespace sbody;

namespace {

constexpr double RELATIVE_TOLERANCE = 1e-13;

// Standard parameter points, see CPP_POINTS in formulas/common/checks.py
struct MetricReference {
    double spin;
    double radius;
    double theta;
    double g_00;
    double g_03;
    double g_11;
    double g_22;
    double g_33;
};

struct AuxiliaryReference {
    double spin;
    double radius;
    double theta;
    double u_plus_1;
    double u_plus;
    double u_r;
    double delta;
    double rho2;
};

struct CarterReference {
    double spin;
    double l;
    double q2;
    double cos_theta;
    double sin_theta;
    double alpha;
    double beta;
};

struct IscoReference {
    double spin;
    double prograde;
    double retrograde;
};

// [MET-01] reference values, printed by `uv run python -m formulas.met.metric`
const MetricReference METRIC_REFERENCE[] = {
    {0.5, 6.0, 1.5707963267948966, -0.6666666666666666, -0.16666666666666666, 1.4845360824742269, 36.0, 36.333333333333336},
    {0.5, 20.0, 1.0, -0.9000182420830148, -0.035397212546640196, 1.11054262774582, 400.0729816454316, 283.4189175766395},
    {0.9, 6.0, 1.0, -0.6688418288075241, -0.21103586843893282, 1.4605586671180333, 36.23646053119841, 26.198668526519654},
    {0.9, 20.0, 1.5707963267948966, -0.9, -0.09, 1.1086167234832738, 400.0, 400.891},
};

// [MET-02] reference values, printed by `uv run python -m formulas.met.metric`
const AuxiliaryReference AUXILIARY_REFERENCE[] = {
    {0.5, 6.0, 1.5707963267948966, 1.8660254037844386, 0.5358983848622454, -0.5773502691896257, 24.25, 36.0},
    {0.5, 20.0, 1.0, 1.8660254037844386, 0.5358983848622454, -0.5773502691896257, 360.25, 400.0729816454316},
    {0.9, 6.0, 1.0, 1.4358898943540674, 0.6964322291925095, -1.1470786693528088, 24.81, 36.23646053119841},
    {0.9, 20.0, 1.5707963267948966, 1.4358898943540674, 0.6964322291925095, -1.1470786693528088, 360.81, 400.0},
};

// [MET-08] reference values, printed by `uv run python -m formulas.met.metric`
const CarterReference CARTER_REFERENCE[] = {
    {0.0, 0.3, 0.2, 0.5, 0.8660254037844386, -0.34641016151377546, 0.41231056256176607},
    {0.5, 0.3, 0.2, 0.5, 0.8660254037844386, -0.34641016151377546, 0.4821825380496477},
    {0.9, 0.3, 0.2, 0.5, 0.8660254037844386, -0.34641016151377546, 0.6103277807866851},
};

// [ORB-17] reference values, printed by `uv run python -m formulas.orb.orbit`
const IscoReference ISCO_REFERENCE[] = {
    {0.5, 4.2330025295308256773, 7.5545847145123584417},
    {0.9, 2.3208830417618872468, 8.7173522796064893159},
};

boost::numeric::ublas::bounded_vector<double, 8> makePosition(double radius, double theta) {
    boost::numeric::ublas::bounded_vector<double, 8> position;
    position.clear();
    position[1] = radius;
    position[2] = theta;
    return position;
}

// Expose the protected radial integrals and horizon constants for comparison.
class KerrProbe : public Kerr<double> {
  public:
    explicit KerrProbe(double spin) : Kerr<double>(spin) {}
    using Kerr<double>::completePhoton;
    using Kerr<double>::equatorialIntegral;
    using Kerr<double>::fastTraceNearOpposition;
    using Kerr<double>::radialPathIntegral;
    using Kerr<double>::radialSegmentIntegral;
    using Kerr<double>::Vector;
    using Kerr<double>::uIntegral;

    // Reconstruct the two time integrals from the same limits as the azimuth integrals.
    int radialIntegrals(double l, double q2, double u_obs, double gamma, double &u, double &du, double &I_u_plus,
                        double &I_u_minus, double &I_u_2, double &I_u_4, double &I_double) const {
        std::array<double, 4> r_roots;
        int root_num;
        double m, quadratic1, quadratic2, u_turn, u_integral_end, delta_gamma;
        if (int status = radialInverseIntegral(l, q2, u_obs, gamma, u, du, r_roots, root_num, m, quadratic1, quadratic2, u_turn,
                                               u_integral_end, delta_gamma, I_u_plus, I_u_minus, I_double);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (u_turn == 0.) {
            I_u_2 = std::log1p(gamma / u_obs);
            I_u_4 = gamma / (u_obs * u);
        } else {
            I_u_2 = radialPathIntegral(-2, 0., 1., u_obs, u_integral_end, u_turn, du < 0., r_roots, root_num, m, quadratic1,
                                       quadratic2, false) +
                    delta_gamma / u_integral_end;
            I_u_4 = radialPathIntegral(-4, 0., 1., u_obs, u_integral_end, u_turn, du < 0., r_roots, root_num, m, quadratic1,
                                       quadratic2, false) +
                    delta_gamma / power2(u_integral_end);
        }
        return StatusCode::SUCCESS;
    }
    double uPlus1() const { return u_plus_1_; }
    double uPlus() const { return u_plus_; }
    double uMinus1() const { return u_minus_1_; }
    double uMinus() const { return u_minus_; }
    double uR() const { return u_r_; }
};

} // namespace

BOOST_AUTO_TEST_CASE(TestKerrRadialSegmentAtDistantObserver) {
    // Integrate to the exact turn. References from 65-digit mpmath quadrature with u = 1/8 - z^2.
    const KerrProbe kerr(0.9);
    constexpr double U_OBS = 0x1p-36, U_TURN = 0.125;
    const std::array<double, 4> real{-11., 1., 2., 8.}, mixed{-2., 8., 0., 0.};
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-2, 0., 1., U_OBS, U_TURN, real, 4, 0., 0., 0., true, false),
                               23.71298245671267, RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-4, 0., 1., U_OBS, U_TURN, real, 4, 0., 0., 0., true, false),
                               68719476738.00681, RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-2, 0., 1., U_OBS, U_TURN, mixed, 2, -3., 12., 0., true, false),
                               23.46081180722595, RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-4, 0., 1., U_OBS, U_TURN, mixed, 2, -3., 12., 0., true, false),
                               68719476734.50074, RELATIVE_TOLERANCE);
}

BOOST_AUTO_TEST_CASE(TestKerrRadialSegmentBetweenTurns) {
    // Both endpoints are roots. Integrate with u = (1 + sin^2(z)) / 16 for the reference.
    const KerrProbe kerr(0.9);
    const std::array<double, 4> roots{-59., 8., 16., 35.};
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(0, 1., 0., 0.0625, 0.125, roots, 4, 0., 0., 0., false, false),
                               0.07814053407156008, RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-2, 0., 1., 0.0625, 0.125, roots, 4, 0., 0., 0., false, false),
                               0.9469902653836287, RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr.radialSegmentIntegral(-4, 0., 1., 0.0625, 0.125, roots, 4, 0., 0., 0., false, false),
                               12.102255739532657, RELATIVE_TOLERANCE);
    // The inner interval has no connection to infinity. Only shift the reference at the observer.
    BOOST_CHECK_SMALL(kerr.radialPathIntegral(-2, 0., 1., 0.0625, 0.125, 1. / 35., false, roots, 4, 0., 0., 0., true) -
                          (0.9469902653836287 - std::log(16.)),
                      1e-13);
    BOOST_CHECK_SMALL(kerr.radialPathIntegral(-4, 0., 1., 0.0625, 0.125, 1. / 35., false, roots, 4, 0., 0., 0., true) -
                          (12.102255739532657 - 16.),
                      1e-13);
}

BOOST_AUTO_TEST_CASE(TestKerrRadialMinoRoundTrip) {
    constexpr double U_OBS = 1e-5, U_OBJ = 0.08;
    // Both scattering and captured rays, including cubic, quartic and constant potentials.
    for (const auto &[a, l, q2, turns] :
         {std::tuple{0.9, -8., 9., true}, std::tuple{0.5, 7., 0., true}, std::tuple{0.9, -2., 0., false},
          std::tuple{0.9, 1., 4., false}, std::tuple{0.9, 0.2, -0.3, false}, std::tuple{0.9, -0.1, -0.01, false},
          std::tuple{0.5, 0.5, 0., false}, std::tuple{0., 0., 36., true}, std::tuple{0., 0., 0., false}}) {
        BOOST_TEST_CONTEXT("a=" << a << ", l=" << l << ", q2=" << q2) {
            const KerrProbe kerr(a);
            double times[2]{}, plus[2]{}, minus[2]{}, second[2]{}, fourth[2]{};
            BOOST_REQUIRE_EQUAL(kerr.uIntegral(a, a * a, kerr.uPlus1(), kerr.uMinus1(), kerr.uPlus(), kerr.uMinus(), l, l * l,
                                               q2, U_OBS, U_OBJ, times[0], times[1], plus[0], plus[1], minus[0], minus[1],
                                               second[0], second[1], fourth[0], fourth[1]),
                                StatusCode::SUCCESS);
            BOOST_CHECK_EQUAL(times[1] > 0., turns);
            for (int j = 0; j <= int(turns); ++j) {
                double u, du, p, m, i2, i4, I_double;
                BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(l, q2, U_OBS, times[j], u, du, p, m, i2, i4, I_double),
                                    StatusCode::SUCCESS);
                BOOST_CHECK_SMALL(u - U_OBJ, 1e-12);
                BOOST_CHECK_EQUAL(du < 0., j == 1);
                const double potential =
                    1. + power2(u) * (a * a - l * l - q2 + u * (2. * (power2(a - l) + q2) - u * a * a * q2));
                BOOST_CHECK_SMALL(du * du - potential, 1e-12);
                BOOST_CHECK_SMALL(p - plus[j], 1e-11);
                BOOST_CHECK_SMALL(m - minus[j], 1e-11);
                BOOST_CHECK_SMALL(i2 + std::log(U_OBS) - second[j], 1e-10);
                BOOST_CHECK_SMALL(i4 - 1. / U_OBS - fourth[j], 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrRadialMinoTurningPoint) {
    const KerrProbe kerr(0.9);
    constexpr double U_OBS = 1e-5;
    double t0, t1, p0, p1, m0, m1, s0, s1, f0, f1;
    BOOST_REQUIRE_EQUAL(kerr.uIntegral(0.9, 0.81, kerr.uPlus1(), kerr.uMinus1(), kerr.uPlus(), kerr.uMinus(), -8., 64., 9.,
                                       U_OBS, 0.08, t0, t1, p0, p1, m0, m1, s0, s1, f0, f1),
                        StatusCode::SUCCESS);
    const double turn = 0.5 * (t0 + t1);
    double u, du, p, m, i2, i4, I_double;
    BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(-8., 9., U_OBS, 0., u, du, p, m, i2, i4, I_double), StatusCode::SUCCESS);
    BOOST_CHECK_EQUAL(u, U_OBS);
    BOOST_CHECK_GT(du, 0.);
    for (double integral : {p, m, i2, i4}) {
        BOOST_CHECK_EQUAL(integral, 0.);
    }
    BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(-8., 9., U_OBS, turn, u, du, p, m, i2, i4, I_double), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(du, 1e-12);
    BOOST_CHECK_SMALL(p - 0.5 * (p0 + p1), 1e-12);
    BOOST_CHECK_SMALL(m - 0.5 * (m0 + m1), 1e-12);
    BOOST_CHECK_SMALL(i2 + std::log(U_OBS) - 0.5 * (s0 + s1), 1e-11);
    BOOST_CHECK_SMALL(i4 - 1. / U_OBS - 0.5 * (f0 + f1), 1e-8);
    const double u_turn = u, p_turn = p;
    for (double h : {-1e-10, 1e-10}) {
        BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(-8., 9., U_OBS, turn + h, u, du, p, m, i2, i4, I_double), StatusCode::SUCCESS);
        BOOST_CHECK_LT(du * h, 0.);
        BOOST_CHECK_SMALL(u - u_turn, 1e-14);
        BOOST_CHECK_SMALL(p - p_turn + h / (1. - kerr.uPlus1() * u_turn), 1e-14);
    }
    BOOST_CHECK_EQUAL(kerr.radialIntegrals(-8., 9., U_OBS, 3. * turn, u, du, p, m, i2, i4, I_double), StatusCode::DOMAIN_ERROR);
    BOOST_CHECK_EQUAL(kerr.radialIntegrals(1., 4., U_OBS, 1., u, du, p, m, i2, i4, I_double), StatusCode::FALL_INTO_BLACK_HOLE);
    BOOST_CHECK_EQUAL(kerr.radialIntegrals(1., 4., U_OBS, -1., u, du, p, m, i2, i4, I_double), StatusCode::INVALID_ARGUMENT);
    BOOST_CHECK_EQUAL(
        kerr.radialIntegrals(1., 4., U_OBS, std::numeric_limits<double>::quiet_NaN(), u, du, p, m, i2, i4, I_double),
        StatusCode::NUMERIC_ERROR);
}

BOOST_AUTO_TEST_CASE(TestKerrRadialMinoPrincipalRay) {
    // At q2 = -a^2 and l = 0, U = (1+a^2 u^2)^2. Check coincident and nearly coincident factors.
    const KerrProbe kerr(0.5);
    constexpr double U_OBS = 0.02, GAMMA = 0.2;
    const double start = std::atan(0.5 * U_OBS), end = start + 0.5 * GAMMA;
    const double expected = 2. * std::tan(end);
    for (double q2 : {-0.25, -0.25 + 1e-14}) {
        double u, du, p, m, i2, i4, I_double;
        BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(0., q2, U_OBS, GAMMA, u, du, p, m, i2, i4, I_double), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(u - expected, 1e-13);
        BOOST_CHECK_SMALL(du - (1. + 0.25 * power2(expected)), 1e-13);
        BOOST_CHECK_SMALL(i2 - std::log(std::sin(end) / std::sin(start)), 1e-13);
        BOOST_CHECK_SMALL(i4 - (1. / U_OBS - 1. / expected - 0.25 * GAMMA), 1e-12);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrRadialMinoExtremal) {
    // U = (1-u)^3 (1+3u). With y = sqrt(4/(1-u)-3), y' = 2 and y goes from 2 to 3.
    const KerrProbe kerr(1.);
    double u, du, p, m, i2, i4, I_double;
    BOOST_REQUIRE_EQUAL(kerr.radialIntegrals(2., 3., 3. / 7., 0.5, u, du, p, m, i2, i4, I_double), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(u - 2. / 3., 1e-14);
    BOOST_CHECK_SMALL(du - 1. / 3., 1e-14);
    BOOST_CHECK_SMALL(p + 7. / 6., 1e-14);
    BOOST_CHECK_EQUAL(m, p);
    BOOST_CHECK_SMALL(i2 - 0.5 - std::log(1.5), 1e-14);
    BOOST_CHECK_SMALL(i4 - 5. / 3., 1e-14);
}

BOOST_AUTO_TEST_CASE(TestKerrPositionOnlyIntegrals) {
    const KerrProbe metric(1.);
    constexpr double U_OBS = 0.01, GAMMA = 0.05;
    KerrFastTraceParameters<double> params(&metric, 100., 1.e4, U_OBS, 0.125, 0., 0., std::acos(0.), 1., 0., 0., 1., 0.5,
                                           false);
    // The principal ray has U = 1 and needs the double horizon pole even for the position.
    KerrProbe::Vector point, residual;
    point[0] = -1.;
    point[1] = 0.;
    point[2] = GAMMA;
    params.t_ = params.tau_ = -1.;
    BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, nullptr, params), StatusCode::SUCCESS);
    BOOST_CHECK(!params.photon_hit_valid_);
    BOOST_CHECK_EQUAL(params.t_, -1.);
    BOOST_CHECK_EQUAL(params.tau_, -1.);
    BOOST_CHECK_EQUAL(params.I_u_minus_, params.I_u_plus_);
    BOOST_CHECK_SMALL(params.I_double_ - GAMMA / ((1. - U_OBS) * (1. - params.u_f_)), 1e-14);
    BOOST_REQUIRE_EQUAL(metric.completePhoton(point, params), StatusCode::SUCCESS);
    BOOST_CHECK_SMALL(params.tau_ - 1. / (U_OBS + GAMMA), 1e-13);
    double I_u_4 = -1.;
    double emission = -1., du_dgamma = -1.;
    const double phi = metric.equatorialIntegral(1., false, params, I_u_4, emission, du_dgamma, false);
    BOOST_CHECK_EQUAL(I_u_4, -1.);
    BOOST_CHECK_EQUAL(emission, -1.);
    BOOST_CHECK_EQUAL(du_dgamma, -1.);
    BOOST_CHECK_SMALL(phi - metric.equatorialIntegral(1., false, params, I_u_4, emission, du_dgamma, true), 1e-14);
    BOOST_CHECK_EQUAL(I_u_4, -1. / params.u_obj_);
    BOOST_CHECK_EQUAL(du_dgamma, 1.);
}

BOOST_AUTO_TEST_CASE(TestKerrDeferredPolarTime) {
    // At q2 = l = 0 the polar solution is sech(z), with z = z0 + a * gamma.
    constexpr double U_OBS = 0.05, GAMMA = 0.2;
    // These binary fractions give exactly q2 = 0 even when hypot rounds the polar root separation up or down.
    for (const auto &[spin, mu_obs] :
         {std::tuple{0.5, 0.5}, std::tuple{0.5, 0.5625}, std::tuple{0.5, 0.7333984375}, std::tuple{0.75, 0.646484375}}) {
        const KerrProbe metric(spin);
        double u, du, I_u_plus, I_u_minus, I_u_2, I_u_4, I_double;
        BOOST_REQUIRE_EQUAL(metric.radialIntegrals(0., 0., U_OBS, GAMMA, u, du, I_u_plus, I_u_minus, I_u_2, I_u_4, I_double),
                            StatusCode::SUCCESS);
        const double sin_theta = std::sqrt(1. - mu_obs * mu_obs);
        const double Y0 = spin * mu_obs;
        // The adjacent screen values approach the same solution from opposite sides of q2 = 0.
        for (double Y : {-Y0, Y0, std::nextafter(Y0, 0.), std::nextafter(Y0, 1.)}) {
            BOOST_TEST_CONTEXT("spin=" << spin << ", mu_obs=" << mu_obs << ", Y - Y0=" << Y - Y0) {
                KerrFastTraceParameters<double> params(&metric, 20., 400., U_OBS, 0.125, mu_obs, 0.2, std::acos(mu_obs),
                                                       sin_theta, 0., 0., 1., 0.5, false);
                KerrProbe::Vector point, residual;
                point[0] = 0.;
                point[1] = Y;
                point[2] = GAMMA;
                BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, nullptr, params), StatusCode::SUCCESS);
                BOOST_REQUIRE_EQUAL(metric.completePhoton(point, params), StatusCode::SUCCESS);
                if (std::abs(Y) == Y0) {
                    BOOST_CHECK_EQUAL(params.Q_, 0.);
                    BOOST_CHECK_EQUAL(params.k_mu_, 1.);
                } else {
                    BOOST_CHECK_GT(params.Q_ * (Y - Y0), 0.);
                    BOOST_CHECK_LE(params.k_mu_, 1.);
                }
                const double z0 = -std::copysign(std::atanh(sin_theta), Y), z = z0 + spin * GAMMA;
                BOOST_CHECK_SMALL(params.mu_f_ - 1. / std::cosh(z), 1e-14);
                BOOST_CHECK_SMALL(params.tau_ - 1. / U_OBS + I_u_4 + spin * (std::tanh(z) - std::tanh(z0)), 1e-13);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TestKerrDifferencePreservesPhotonCache) {
    namespace ublas = boost::numeric::ublas;
    constexpr double THETA = 1.1;
    for (double spin : {-1., 0.9, 1.}) {
        const KerrProbe metric(spin);
        KerrFastTraceParameters<double> params(&metric, 20., 400., 0.05, 0.125, std::cos(THETA), 0.2, THETA, std::sin(THETA),
                                               0., 0., 1., 0.5, false);
        ublas::bounded_vector<double, 3> point, residual, expected;
        ublas::bounded_matrix<double, 3, 3> jacobian, expected_jacobian;
        point[0] = 4.;
        point[1] = -2.;
        point[2] = 0.04;
        BOOST_CHECK_EQUAL(metric.completePhoton(point, params), StatusCode::INVALID_ARGUMENT);
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, &jacobian, params), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(metric.completePhoton(point, params), StatusCode::SUCCESS);
        const auto accepted = params;
        point[0] += 0.1;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, nullptr, params), StatusCode::SUCCESS);
        BOOST_CHECK(params.photon_hit_valid_);
        BOOST_CHECK_EQUAL(params.t_, accepted.t_);
        BOOST_CHECK_EQUAL(ublas::norm_inf(params.photon_hit_ - accepted.photon_hit_), 0.);
        BOOST_CHECK_EQUAL(metric.completePhoton(accepted.xy_gamma_, params), StatusCode::INVALID_ARGUMENT);
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, expected, &expected_jacobian, params), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(ublas::norm_inf(residual - expected), 1e-12);
        BOOST_REQUIRE_EQUAL(metric.completePhoton(point, params), StatusCode::SUCCESS);
        BOOST_CHECK_EQUAL(ublas::norm_inf(params.xy_gamma_ - point), 0.);
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, &jacobian, params), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(ublas::norm_inf(residual - expected), 1e-12);
        BOOST_CHECK_SMALL(ublas::norm_inf(ublas::column(jacobian, 2) - ublas::column(expected_jacobian, 2)), 1e-12);
        point[2] = -1.;
        BOOST_CHECK_EQUAL(metric.photonPositionResidual(point, residual, nullptr, params), StatusCode::INVALID_ARGUMENT);
        point[2] = 0.04;
        BOOST_CHECK_EQUAL(metric.completePhoton(point, params), StatusCode::INVALID_ARGUMENT);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrDistantObserverTimeGap) {
    // The two candidates of TestKerrFastTraceEarliestImage are separated by less than one ulp at the observer.
    // Reference emission times and E = 1 affine parameters from 52-digit radial and polar quadrature.
    constexpr double R = 41189405531.27301, THETA = 0.4777102144409359, THETA_OBJ = -0.47790491784208006;
    constexpr double PHI = 2.9887294142789056;
    const KerrProbe metric(0.948368810238351);
    double iota, si, ci, separation;
    rotationAngleOfPerpendicularCoordiante(std::sin(THETA), std::cos(THETA), sinTheta(THETA_OBJ), cosTheta(THETA_OBJ),
                                           std::sin(PHI), std::cos(PHI), iota, si, ci, separation);
    KerrFastTraceParameters<double> params(&metric, R, R * R, 1. / R, 1. / 7.688092423011861, std::cos(THETA),
                                           cosTheta(THETA_OBJ), THETA, std::sin(THETA), iota, si, ci, separation, false);
    constexpr double rays[][5] = {
        {6.885917388802637, 3.1635153342294635, 0.41631619370159284, -9.971431164238432, -7.494371988269447},
        {-6.016335196771003, 2.7037272821685394, 0.47896872712825084, -9.971433941622272, -7.545415610087447}};
    for (const auto &[x, y, gamma, time, affine] : rays) {
        KerrProbe::Vector point, residual;
        point[0] = x;
        point[1] = y;
        point[2] = gamma;
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(point, residual, nullptr, params), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(metric.completePhoton(point, params), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(params.t_ - time, 1e-11);
        BOOST_CHECK_SMALL(params.tau_ - affine, 1e-11);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrOppositionWinningCache) {
    namespace ublas = boost::numeric::ublas;
    constexpr double R_OBS = 1000., THETA_OBJ = 1.5702727280192983;
    const KerrProbe metric(0.99);
    for (double phi : {2.873859146333863, 2.874033679259062}) {
        double iota, sin_iota, cos_iota, separation;
        rotationAngleOfPerpendicularCoordiante(1., 0., std::sin(THETA_OBJ), std::cos(THETA_OBJ), std::sin(phi), std::cos(phi),
                                               iota, sin_iota, cos_iota, separation);
        KerrFastTraceParameters<double> params(&metric, R_OBS, R_OBS * R_OBS, 1. / R_OBS, 0.2, 0., std::cos(THETA_OBJ),
                                               std::acos(0.), 1., iota, sin_iota, cos_iota, separation, false);
        ublas::bounded_vector<double, 3> root, residual;
        BOOST_REQUIRE_EQUAL(metric.fastTraceNearOpposition(params, 1e-11, root), StatusCode::SUCCESS);
        BOOST_REQUIRE(params.photon_hit_valid_);
        KerrFastTraceParameters<double> check(&metric, R_OBS, R_OBS * R_OBS, 1. / R_OBS, 0.2, 0., std::cos(THETA_OBJ),
                                              std::acos(0.), 1., iota, sin_iota, cos_iota, separation, false);
        BOOST_REQUIRE_EQUAL(metric.photonPositionResidual(root, residual, nullptr, check), StatusCode::SUCCESS);
        BOOST_REQUIRE_EQUAL(metric.completePhoton(root, check), StatusCode::SUCCESS);
        BOOST_CHECK_SMALL(ublas::norm_1(residual), 5e-13);
        BOOST_CHECK_SMALL(ublas::norm_inf(params.photon_hit_ - check.photon_hit_), 1e-11);
        BOOST_CHECK_SMALL(params.t_ - check.t_, 1e-11);
        BOOST_CHECK_SMALL(params.tau_ - check.tau_, 1e-11);
        BOOST_CHECK_EQUAL(params.E_, check.E_);
        BOOST_CHECK_EQUAL(params.L_, check.L_);
        BOOST_CHECK_EQUAL(params.Q_, check.Q_);
        BOOST_CHECK_EQUAL(params.u_dir_, check.u_dir_);
        BOOST_CHECK_EQUAL(params.mu_dir_, check.mu_dir_);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrMetricTensor) {
    for (const MetricReference &reference : METRIC_REFERENCE) {
        const Kerr<double> kerr(reference.spin);
        boost::numeric::ublas::bounded_matrix<double, 4, 4> metric;
        BOOST_REQUIRE_EQUAL(kerr.metricTensor(makePosition(reference.radius, reference.theta), metric), StatusCode::SUCCESS);
        BOOST_CHECK_CLOSE_FRACTION(metric(0, 0), reference.g_00, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(metric(0, 3), reference.g_03, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(metric(3, 0), reference.g_03, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(metric(1, 1), reference.g_11, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(metric(2, 2), reference.g_22, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(metric(3, 3), reference.g_33, RELATIVE_TOLERANCE);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrMetricTensorStructure) {
    const boost::numeric::ublas::bounded_vector<double, 8> position = makePosition(6., 1.);
    Kerr<double> kerr(0.9);
    boost::numeric::ublas::bounded_matrix<double, 4, 4> metric;
    BOOST_REQUIRE_EQUAL(kerr.metricTensor(position, metric), StatusCode::SUCCESS);
    // Only six entries are assigned after clear(), the remaining ones must be exactly 0
    BOOST_CHECK_EQUAL(metric(0, 1), 0.);
    BOOST_CHECK_EQUAL(metric(0, 2), 0.);
    BOOST_CHECK_EQUAL(metric(1, 0), 0.);
    BOOST_CHECK_EQUAL(metric(1, 2), 0.);
    BOOST_CHECK_EQUAL(metric(1, 3), 0.);
    BOOST_CHECK_EQUAL(metric(2, 3), 0.);

    // a = 0 must agree entry by entry with the independent Schwarzschild implementation
    const Kerr<double> non_spinning(0.);
    const Schwarzschild<double> schwarzschild;
    boost::numeric::ublas::bounded_matrix<double, 4, 4> kerr_metric, schwarzschild_metric;
    BOOST_REQUIRE_EQUAL(non_spinning.metricTensor(position, kerr_metric), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(schwarzschild.metricTensor(position, schwarzschild_metric), StatusCode::SUCCESS);
    BOOST_CHECK_CLOSE_FRACTION(kerr_metric(0, 0), schwarzschild_metric(0, 0), RELATIVE_TOLERANCE);
    BOOST_CHECK_EQUAL(kerr_metric(0, 3), 0.);
    BOOST_CHECK_CLOSE_FRACTION(kerr_metric(1, 1), schwarzschild_metric(1, 1), RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr_metric(2, 2), schwarzschild_metric(2, 2), RELATIVE_TOLERANCE);
    BOOST_CHECK_CLOSE_FRACTION(kerr_metric(3, 3), schwarzschild_metric(3, 3), RELATIVE_TOLERANCE);
}

BOOST_AUTO_TEST_CASE(TestKerrAuxiliaryQuantities) {
    for (const AuxiliaryReference &reference : AUXILIARY_REFERENCE) {
        KerrProbe kerr(reference.spin);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uPlus1(), reference.u_plus_1, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uPlus(), reference.u_plus, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uR(), reference.u_r, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.getDelta(reference.radius), reference.delta, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.getRho2(reference.radius, reference.theta), reference.rho2, RELATIVE_TOLERANCE);
    }
}

BOOST_AUTO_TEST_CASE(TestKerrInnerHorizonPole) {
    // [MET-02] The u-integral decomposition needs the two poles u_+- = 1/r_+- (the roots of
    // 1 - 2u + a^2 u^2 = 0): in the code u_plus = 1/r_+ (smaller root) and
    // u_minus = 1/r_- = r_+/a^2 (larger root), while u_minus_1 is the reciprocal of u_-, i.e.
    // umi = 1/u_- = r_- of geokerr.f:1575.
    for (const AuxiliaryReference &reference : AUXILIARY_REFERENCE) {
        const KerrProbe kerr(reference.spin);
        const double inner_horizon_radius = 1. - std::sqrt(1. - reference.spin * reference.spin);
        const double spin2 = reference.spin * reference.spin;
        BOOST_CHECK_CLOSE_FRACTION(kerr.uMinus1(), spin2 * kerr.uPlus(), RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uMinus1(), inner_horizon_radius, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uMinus1(), spin2 / (1. + std::sqrt(1. - spin2)), RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.uMinus(), 1. / inner_horizon_radius, RELATIVE_TOLERANCE);
    }
}

BOOST_AUTO_TEST_CASE(TestAsymptoticPhotonConstants) {
    constexpr double R = 1e15;
    const Schwarzschild<double> schwarzschild;
    for (const auto &reference : CARTER_REFERENCE) {
        const Kerr<double> kerr(reference.spin);
        const Metric<double> *metric = &kerr;
        if (reference.spin == 0.) {
            metric = &schwarzschild;
        }
        for (double beta : {-reference.beta, reference.beta}) {
            auto ray = makePosition(R, std::atan2(reference.sin_theta, reference.cos_theta));
            ray[5] = 1.;
            ray[6] = beta / power2(R);
            ray[7] = -reference.alpha / (power2(R) * reference.sin_theta);
            BOOST_REQUIRE_EQUAL(metric->normalizeNullGeodesic(ray), StatusCode::SUCCESS);
            const double energy = metric->energy(ray, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
            const double l = metric->angularMomentum(ray, TimeSystem::T, DynamicalSystem::LAGRANGIAN) / energy;
            const double q2 = metric->carterConstant(ray, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN) / power2(energy);
            BOOST_CHECK_CLOSE_FRACTION(l, reference.l, RELATIVE_TOLERANCE);
            BOOST_CHECK_CLOSE_FRACTION(q2, reference.q2, RELATIVE_TOLERANCE);
            BOOST_REQUIRE_EQUAL(metric->lagrangianToHamiltonian(ray), StatusCode::SUCCESS);
            BOOST_CHECK_CLOSE_FRACTION(ray[6] / energy, beta, RELATIVE_TOLERANCE);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestNullNormalizationRequiresPositiveFrequency) {
    // [ORB-06] / [ORB-07] y[4] = dlambda/dt is the affine rate and must be positive
    const Kerr<double> kerr(0.5);
    const Schwarzschild<double> schwarzschild;
    boost::numeric::ublas::bounded_vector<double, 8> photon;
    photon.clear();
    photon[1] = 6.;
    photon[2] = 1.;
    photon[5] = 1.;
    photon[6] = 0.02;
    photon[7] = 0.03;
    for (double frequency : {0., -1.}) {
        auto kerr_photon = photon;
        auto schwarzschild_photon = photon;
        BOOST_CHECK_EQUAL(kerr.normalizeNullGeodesic(kerr_photon, frequency), StatusCode::DOMAIN_ERROR);
        BOOST_CHECK_EQUAL(schwarzschild.normalizeNullGeodesic(schwarzschild_photon, frequency), StatusCode::DOMAIN_ERROR);
    }
    auto kerr_photon = photon;
    auto schwarzschild_photon = photon;
    BOOST_CHECK_EQUAL(kerr.normalizeNullGeodesic(kerr_photon, 1.), StatusCode::SUCCESS);
    BOOST_CHECK_EQUAL(schwarzschild.normalizeNullGeodesic(schwarzschild_photon, 1.), StatusCode::SUCCESS);
}

BOOST_AUTO_TEST_CASE(TestKerrIsco) {
    for (const IscoReference &reference : ISCO_REFERENCE) {
        const Kerr<double> kerr(reference.spin);
        BOOST_CHECK_CLOSE_FRACTION(kerr.innermostStableCircularOrbitRadius(true), reference.prograde, RELATIVE_TOLERANCE);
        BOOST_CHECK_CLOSE_FRACTION(kerr.innermostStableCircularOrbitRadius(false), reference.retrograde, RELATIVE_TOLERANCE);
    }
}
