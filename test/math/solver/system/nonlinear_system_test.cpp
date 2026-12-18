/**
 * @file TestUtility.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2024-02-21
 *
 * @copyright Copyright (c) 2024
 *
 */

#define BOOST_TEST_MODULE TestUtility

#include <array>
#include <chrono>
#include <csignal>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include <boost/math/special_functions/ellint_1.hpp>
#include <boost/math/special_functions/ellint_2.hpp>
#include <boost/math/special_functions/ellint_3.hpp>
#include <boost/math/special_functions/jacobi_elliptic.hpp>
#include <boost/test/included/unit_test.hpp>

#include "math/solver/system/gauss_newton.hpp"
#include "math/solver/system/nonlinear_system.hpp"
#include "metric/kerr.hpp"
#include "metric/metric.hpp"
#include "view/view.hpp"

using namespace std;
using namespace sbody;

BOOST_AUTO_TEST_CASE(TestLUDecomposition) {
    namespace ublas = boost::numeric::ublas;
    ublas::bounded_matrix<long double, 3, 3> A, LU;
    ublas::permutation_matrix permutation(3);
    ublas::bounded_vector<long double, 3> b, x;
    A(0, 0) = 4.;
    A(0, 1) = 3.;
    A(0, 2) = 2.;
    A(1, 0) = 3.;
    A(1, 1) = 5.;
    A(1, 2) = 1.;
    A(2, 0) = 2.;
    A(2, 1) = 1.;
    A(2, 2) = 6.;
    b[0] = 1.;
    b[1] = 3.;
    b[2] = 2.;
    LU = A;
    x = b;
    int res = ublas::lu_factorize(LU, permutation);
    BOOST_CHECK_EQUAL(res, 0);
    ublas::lu_substitute(LU, permutation, x);
    x = ublas::prod(A, x);
    for (int i = 0; i < 3; ++i) {
        BOOST_CHECK_CLOSE_FRACTION(x[i], b[i], 1e-15);
    }
}

BOOST_AUTO_TEST_CASE(TestTwoSidedJacobian) {
    namespace ublas = boost::numeric::ublas;
    auto func = [](const boost::numeric::ublas::bounded_vector<long double, 2> &x,
                   boost::numeric::ublas::bounded_vector<long double, 2> &f, double &_) -> int {
        f[0] = x[0] * x[0] * x[1] + std::sin(x[1]);
        f[1] = x[0] * x[1] * x[1] + std::cos(x[0]);
        return StatusCode::SUCCESS;
    };
    double no_use = 0.;
    GaussNewtonSolver<long double, 2, double> solver(func, no_use);
    boost::numeric::ublas::bounded_vector<long double, 2> x, x_dir, f;
    x[0] = 0.5;
    x[1] = 1.;
    x_dir[0] = 0.5;
    x_dir[1] = 0.5;
    f[0] = 0.25 + std::sin(1);
    f[1] = 0.5 + std::cos(0.5);
    boost::numeric::ublas::bounded_matrix<long double, 2, 2> jacobian, directional_jacobian;
    long double relative_epsilon = 1e-7;
    solver.twoSidedJacobian(x, f, relative_epsilon, jacobian);
    solver.twoSidedDirectionalJacobian(x, x_dir, f, relative_epsilon, directional_jacobian);
    BOOST_CHECK_CLOSE_FRACTION(jacobian(0, 0), directional_jacobian(0, 0), 1e-10);
    BOOST_CHECK_CLOSE_FRACTION(jacobian(0, 1), directional_jacobian(0, 1), 1e-10);
    BOOST_CHECK_CLOSE_FRACTION(jacobian(1, 0), directional_jacobian(1, 0), 1e-10);
    BOOST_CHECK_CLOSE_FRACTION(jacobian(1, 1), directional_jacobian(1, 1), 1e-10);
}

BOOST_AUTO_TEST_CASE(TestAnalyticJacobianAndResidualHessian) {
    using Solver = GaussNewtonSolver<double, 3, int, NonlinearSystemAnalyticSolver>;
    using Vector = Solver::Vector;
    using Matrix = Solver::Matrix;
    auto function = [](const Vector &x, Vector &f, Matrix *jacobian, int &calls) -> int {
        ++calls;
        f[0] = x[0] + 2. * x[2];
        f[1] = x[1] * x[1];
        f[2] = x[0] * x[2];
        if (jacobian) {
            jacobian->clear();
            (*jacobian)(0, 0) = 1.;
            (*jacobian)(0, 2) = 2.;
            (*jacobian)(1, 1) = 2. * x[1];
            (*jacobian)(2, 0) = x[2];
            (*jacobian)(2, 2) = x[0];
        }
        return StatusCode::SUCCESS;
    };
    Vector x, f, gradient;
    x[0] = 1.;
    x[1] = 2.;
    x[2] = 3.;
    Matrix jacobian, hessian;
    int calls = 0;
    Solver solver(function, calls, 0b111);
    BOOST_REQUIRE_EQUAL(solver.eval(x, f, jacobian), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(solver.twoSidedJacobian(x, f, 1e-5, jacobian), StatusCode::SUCCESS);
    BOOST_CHECK_EQUAL(calls, 1);
    BOOST_CHECK_EQUAL(jacobian(2, 0), 3.);
    BOOST_CHECK_EQUAL(jacobian(1, 1), 4.);
    BOOST_CHECK_EQUAL(jacobian(0, 2), 2.);
    BOOST_REQUIRE_EQUAL(solver.hessian(x, f, 1e-3, gradient, hessian), StatusCode::SUCCESS);
    // Nonzero residuals contribute to both the diagonal and mixed second derivatives.
    BOOST_CHECK_SMALL(hessian(1, 1) - 24., 1e-5);
    BOOST_CHECK_SMALL(hessian(0, 2) - 8., 1e-7);
    BOOST_CHECK_SMALL(hessian(2, 0) - 8., 1e-7);

    // A rejected step must retain the center's analytic column for the directional retry.
    x[0] = 2.1;
    x[2] = 1.;
    calls = 0;
    Solver mixed(function, calls, 0b100);
    BOOST_REQUIRE_EQUAL(mixed.set(x, 20.), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(calls, 1);
    BOOST_REQUIRE_EQUAL(mixed.iterate(), StatusCode::CONTINUE);
    BOOST_CHECK_EQUAL(calls, 6);
    const Vector rejected = mixed.lastStep();
    BOOST_CHECK_SMALL(boost::numeric::ublas::norm_inf(mixed.root() - x), 1e-14);
    BOOST_REQUIRE_EQUAL(mixed.iterate(), StatusCode::CONTINUE);
    BOOST_CHECK_EQUAL(calls, 11);
    BOOST_CHECK_SMALL(boost::numeric::ublas::norm_inf(mixed.lastStep() - 0.25 * rejected), 1e-5);
}

BOOST_AUTO_TEST_CASE(TestPhotonEndpointTimeColumn) {
    using Solver = GaussNewtonSolver<double, 3, TraceParameters<double>, NonlinearSystemAnalyticSolver>;
    using Vector = Solver::Vector;
    using Matrix = Solver::Matrix;
    const Kerr<double> metric(0.5);
    double photon_time = 0.;
    TraceParameters<double> params(metric, photon_time, 20., 400., 1., std::sin(1.), std::cos(1.), 8., 1., 0., 0., 1., -2e4,
                                   1e-14, 1e-14);
    Vector x, f;
    x[0] = 4.;
    x[1] = 2.;
    x[2] = 5.;
    Matrix mixed, numerical;
    Solver solver(View<double>::photonAtTime, params, 0b100);
    BOOST_REQUIRE_EQUAL(solver.eval(x, f, mixed), StatusCode::SUCCESS);
    const Vector time_column(boost::numeric::ublas::column(mixed, 2));
    BOOST_REQUIRE_EQUAL(solver.twoSidedJacobian(x, f, 1e-5, mixed), StatusCode::SUCCESS);
    Solver reference(View<double>::photonAtTime, params, 0b000);
    BOOST_REQUIRE_EQUAL(reference.eval(x, f, numerical), StatusCode::SUCCESS);
    BOOST_REQUIRE_EQUAL(reference.twoSidedJacobian(x, f, 1e-5, numerical), StatusCode::SUCCESS);
    for (std::size_t i = 0; i < 3; ++i) {
        BOOST_CHECK_EQUAL(mixed(i, 2), time_column[i]);
        for (std::size_t j = 0; j < 3; ++j) {
            BOOST_CHECK_SMALL(mixed(i, j) - numerical(i, j), 1e-8);
        }
    }
    Solver missing_column(View<double>::photonAtTime, params, 0b110);
    BOOST_CHECK_EQUAL(missing_column.eval(x, f, mixed), StatusCode::NUMERIC_ERROR);
}
