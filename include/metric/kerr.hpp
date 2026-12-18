/**
 * @file kerr.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-06
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>

#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/special_functions/ellint_1.hpp>
#include <boost/math/special_functions/ellint_2.hpp>
#include <boost/math/special_functions/ellint_3.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/jacobi_elliptic.hpp>
// #include <boost/math/special_functions/next.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/toms748_solve.hpp>

#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/scalar.hpp"
#include "math/solver/polynomial.hpp"
#include "math/solver/system/gauss_newton.hpp"
#include "math/special_functions.hpp"
#include "metric/metric.hpp"

namespace sbody {
template <typename T>
struct KerrFastTraceParameters;

template <typename T>
class Kerr : public Metric<T> {
  protected:
    const T a_, a2_, a4_;
    const T sqrt_delta_a2_;
    const T u_plus_1_, u_plus_, u_minus_1_, u_minus_, u_r_;
    static int deltaUMuPhi(const boost::numeric::ublas::bounded_vector<T, 2> &alpha_beta,
                           boost::numeric::ublas::bounded_vector<T, 2> &delta_u_mu_phi, KerrFastTraceParameters<T> &params) {
        using std::abs, std::cos, std::isfinite, std::sin, std::sqrt;
        // The photon in the observer's frame has the tetrad velocity: [1, r / R, beta / R, -alpha / R], where R = sqrt(r^2
        // + alpha^2 + beta^2).
        T alpha = alpha_beta[0], beta = alpha_beta[1];
        if (!isfinite(alpha) || !isfinite(beta)) {
            return StatusCode::NUMERIC_ERROR;
        }
        boost::numeric::ublas::bounded_vector<T, 8> photon;
        T photon_time;
        int status;
        if (status = params.kerr_->initializePhoton(photon, photon_time, alpha, beta, params.r_, params.r2_, params.theta_obs_,
                                                    params.sin_theta_obs_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T a = params.kerr_->a_, a2 = params.kerr_->a2_;
        const T sqrt_delta_a2 = params.kerr_->sqrt_delta_a2_;
        params.E_ = params.kerr_->energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T E_1 = 1. / params.E_;
        params.L_ = params.kerr_->angularMomentum(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T l = params.L_ * E_1, l2 = power2(l);
        params.Q_ = params.kerr_->carterConstant(photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T q2 = params.Q_ * power2(E_1);
        T I_u_0, I_u_1 = 0., I_u_plus_0, I_u_plus_1, I_u_minus_0, I_u_minus_1, I_u_2_0, I_u_2_1, I_u_4_0, I_u_4_1;
        if (uIntegral(a, a2, params.kerr_->u_plus_1_, params.kerr_->u_minus_1_, params.kerr_->u_plus_, params.kerr_->u_minus_,
                      l, l2, q2, params.r_, params.u_obs_, params.u_obj_, I_u_0, I_u_1, I_u_plus_0, I_u_plus_1, I_u_minus_0,
                      I_u_minus_1, I_u_2_0, I_u_2_1, I_u_4_0, I_u_4_1) == StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE) {
            // photon failed to hit the r_obj surface, the impact params need to be smaller
            delta_u_mu_phi[0] = std::min(T{0.99999999}, I_u_0 - boost::math::tools::root_epsilon<T>());
            return StatusCode::SCALING_REQUIRED;
        } else if (params.turning_point_branch_ == 1 && I_u_1 == 0.) {
            delta_u_mu_phi[0] = 1.01;
            return StatusCode::SCALING_REQUIRED;
        }
        // M = q^2 + (a^2-q^2-l^2)*mu^2-a^2*mu^4
        T M_minus_plus[2];
        T delta_M, delta_M_plus;
        if (const int root_num = polySolveQuadratic(-a2, (a + l) * (a - l) - q2, q2, M_minus_plus); root_num == 0) {
            return StatusCode::FAILURE;
        }
        delta_M = sqrt(power2((a + l) * (a - l) - q2) + 4. * a2 * q2) / a2;
        if (M_minus_plus[1] > 1.) {
            M_minus_plus[1] = 1.;
            delta_M_plus = 0.;
        } else if (M_minus_plus[1] > 0.9) {
            delta_M_plus = 2. * l2 / (a2 + l2 + q2 + sqrt((power2(a + l) + q2) * (power2(a - l) + q2)));
            M_minus_plus[1] = 1. - delta_M_plus;
        } else {
            delta_M_plus = 1. - M_minus_plus[1];
        }
        T mu_plus, mu_minus;
        T A, k, n;
        T I_mu_0, I_mu_full_turn;
        T I_t_mu_0, I_t_mu_full_turn;
        T I_phi_mu_0, I_phi_mu_full_turn;
        // Here the first turning point is determined by `beta` of the observer.
        int alpha_1, alpha_2;
        if (status = mu0Integral(a, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, sign(beta), params.mu_obs_,
                                 mu_plus, mu_minus, A, k, n, alpha_1, I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn,
                                 I_phi_mu_0, I_phi_mu_full_turn);
            status != StatusCode::SUCCESS) {
            return status;
        }
        T mu_f_0, mu_f_1, sin_theta_0, sin_theta_1, t_mu, phi_mu_0, phi_mu_1;
        if (status = muFIntegral(a, a2, l, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, mu_plus, mu_minus,
                                 I_u_0, I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn, I_phi_mu_0, I_phi_mu_full_turn, A,
                                 k, n, alpha_1, alpha_2, mu_f_0, sin_theta_0, t_mu, phi_mu_0);
            status != StatusCode::SUCCESS) {
            return status;
        }
        T theta_f, sin_theta_f, cos_theta_f;
        // T iota_f, sin_iota_f, cos_iota_f;
        T phi_f, sin_phi_f, cos_phi_f;
        // RotateSphericalAxisWithIota(params.sin_theta_obs, params.mu_obs, params.sin_iota, params.cos_iota,squareRoot(1. -
        // mu_f_0 * mu_f_0), mu_f_0, -sin(phi_0), cos(phi_0), theta_f, sin_theta_f, cos_theta_f, phi_f, sin_phi_f,
        // cos_phi_f);
        if (params.turning_point_branch_ < 1) {
            const T phi_0 = phi_mu_0 + params.kerr_->u_r_ * ((l * params.kerr_->u_plus_1_ + 2. * (a - l)) * I_u_plus_0 -
                                                             (l * params.kerr_->u_minus_1_ + 2. * (a - l)) * I_u_minus_0);
            // I_u_4 (p5=-4) enters photon_time, which View::photonInformation stores as the
            // look-back time used by the GR-delay observation matching.
            params.tau_ = -t_mu - I_u_4_0;
            params.t_ = params.tau_ + params.r_ -
                        2. * params.kerr_->u_r_ *
                            ((a * (a - l) + power2(params.kerr_->u_plus_1_)) * I_u_plus_0 -
                             (a * (a - l) + power2(params.kerr_->u_minus_1_)) * I_u_minus_0 - 2. * sqrt_delta_a2 * I_u_2_0);
            params.u_dir_ = -1.;
            params.mu_dir_ = sign(mu_plus) * alpha_2;
            // delta_u_mu_phi(0) = cos(theta_f_rotate) - params.mu_obj;
            if (params.line_of_sight_axis_) {
                rotationAngleOfPerpendicularCoordiante(params.sin_theta_obs_, params.mu_obs_, sin_theta_0, mu_f_0, -sin(phi_0),
                                                       cos(phi_0), phi_f, sin_phi_f, cos_phi_f, theta_f);
                if (alpha * cos_phi_f + beta * sin_phi_f < T{0.}) {
                    phi_f += boost::math::constants::pi<T>();
                    theta_f = boost::math::constants::two_pi<T>() - theta_f;
                }
                delta_u_mu_phi[0] = theta_f - params.theta_obs_obj_;
                delta_u_mu_phi[1] = phiDifference(phi_f - params.iota_);
            } else {
                rotateSphericalAxisWithIota(params.sin_theta_obs_, params.mu_obs_, params.sin_iota_, params.cos_iota_,
                                            sin_theta_0, mu_f_0, -sin(phi_0), cos(phi_0), theta_f, sin_theta_f, cos_theta_f,
                                            phi_f, sin_phi_f, cos_phi_f);
                delta_u_mu_phi[0] = cos_theta_f;
                delta_u_mu_phi[1] = phiDifference(phi_f - params.theta_obs_obj_);
            }
            // delta_u_mu_phi(0) = cos_theta_f;
            // if (negative_direction && phi_f > boost::math::constants::pi<T>())
            // 	phi_f -= boost::math::constants::two_pi<T>();
            // delta_u_mu_phi(1) = phi_f - params.theta_observer_object;
            if (params.turning_point_branch_ == 0) {
                return StatusCode::SUCCESS;
            }
            if (I_u_1 == 0.) {
                params.turning_point_branch_ = 0;
                return StatusCode::SUCCESS;
            }
        }
        if (status = muFIntegral(a, a2, l, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, mu_plus, mu_minus,
                                 I_u_1, I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn, I_phi_mu_0, I_phi_mu_full_turn, A,
                                 k, n, alpha_1, alpha_2, mu_f_1, sin_theta_1, t_mu, phi_mu_1);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T phi_1 = phi_mu_1 + params.kerr_->u_r_ * ((l * params.kerr_->u_plus_1_ + 2. * (a - l)) * I_u_plus_1 -
                                                         (l * params.kerr_->u_minus_1_ + 2. * (a - l)) * I_u_minus_1);

        T delta_theta_1, delta_phi_1;
        // T delta_phi_1 = phi_f - params.theta_observer_object;
        if (params.line_of_sight_axis_) {
            rotationAngleOfPerpendicularCoordiante(params.sin_theta_obs_, params.mu_obs_, sin_theta_1, mu_f_1, -sin(phi_1),
                                                   cos(phi_1), phi_f, sin_phi_f, cos_phi_f, theta_f);
            if (alpha * cos_phi_f + beta * sin_phi_f < T{0.}) {
                phi_f += boost::math::constants::pi<T>();
                theta_f = boost::math::constants::two_pi<T>() - theta_f;
            }
            delta_theta_1 = theta_f - params.theta_obs_obj_;
            delta_phi_1 = phiDifference(phi_f - params.iota_);
        } else {
            rotateSphericalAxisWithIota(params.sin_theta_obs_, params.mu_obs_, params.sin_iota_, params.cos_iota_, sin_theta_1,
                                        mu_f_1, -sin(phi_1), cos(phi_1), theta_f, sin_theta_f, cos_theta_f, phi_f, sin_phi_f,
                                        cos_phi_f);
            delta_theta_1 = cos_theta_f;
            delta_phi_1 = phiDifference(phi_f - params.theta_obs_obj_);
        }
        if (params.turning_point_branch_ < 0) {
            const T angle_diff_0 = power2(delta_u_mu_phi[0]) + power2(delta_u_mu_phi[1]);
            const T angle_diff_1 = power2(delta_theta_1) + power2(delta_phi_1);
            if (angle_diff_0 <= angle_diff_1) {
                params.turning_point_branch_ = 0;
                return StatusCode::SUCCESS;
            }
            params.turning_point_branch_ = 1;
        }
        params.tau_ = -t_mu - I_u_4_1;
        params.t_ = params.tau_ + params.r_ -
                    2. * params.kerr_->u_r_ *
                        ((a * (a - l) + power2(params.kerr_->u_plus_1_)) * I_u_plus_1 -
                         (a * (a - l) + power2(params.kerr_->u_minus_1_)) * I_u_minus_1 - 2. * sqrt_delta_a2 * I_u_2_1);
        params.u_dir_ = 1.;
        params.mu_dir_ = sign(mu_plus) * alpha_2;
        delta_u_mu_phi[0] = delta_theta_1;
        delta_u_mu_phi[1] = delta_phi_1;
        return StatusCode::SUCCESS;
    }
    static int uIntegral(T a, T a2, T u_plus_1, T u_minus_1, T u_plus, T u_minus, T l, T l2, T q2, T r_obs, T u_obs, T u_obj,
                         T &I_u_0, T &I_u_1, T &I_u_plus_0, T &I_u_plus_1, T &I_u_minus_0, T &I_u_minus_1, T &I_u_2_0,
                         T &I_u_2_1, T &I_u_4_0, T &I_u_4_1) {
        using std::abs, std::isfinite, std::log, std::sqrt;
        // U=1+[a^2−q^2−l^2]u^2+2[(a−l)^2+q^2]u^3−a^2q^2u^4
        const T c = (a + l) * (a - l) - q2, d = 2. * (power2(a - l) + q2), e = -a2 * q2;
        std::array<T, 4> r_roots;
        std::array<T, 4> u_roots;
        if (e == 0.) {
            // The radial polynomial is cubic for q2 = 0 or a = 0.
            if (d == 0.) { // U=1.
                I_u_0 = u_obj - u_obs;
                I_u_plus_0 = u_plus * log((u_obj - u_plus) / (u_obs - u_plus));
                I_u_minus_0 = u_minus_1 == 0. ? -I_u_0 : u_minus * log((u_obj - u_minus) / (u_obs - u_minus));
                I_u_2_0 = log(u_obj * r_obs);
                I_u_4_0 = r_obs - 1. / u_obj;
                return StatusCode::SUCCESS;
            }
            // r^3 + c * r + d = 0
            const T d_1 = 1. / d, sqrt_d_1 = sqrt(d_1);
            if (const int root_num = polySolveCubic(T{0.}, c, d, r_roots.data()); root_num == 1) {
                u_roots[0] = T{1.} / r_roots[0];
                const T f = -d_1 * r_roots[0], g = f * r_roots[0];
                I_u_0 = sqrt_d_1 * ellipticIntegral2Complex(0, u_obs, u_obj, T{1.}, T{0.}, f, g, T{1.}, -u_roots[0], T{1.});
                I_u_plus_0 =
                    sqrt_d_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, -u_roots[0], T{1.});
                I_u_minus_0 =
                    sqrt_d_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.}, -u_roots[0], T{1.});
                I_u_2_0 = sqrt_d_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.});
                I_u_4_0 = sqrt_d_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.});
                return StatusCode::SUCCESS;
            }
            // root_num == 3
            for (int i = 0; i < 3; ++i) {
                u_roots[i] = T{1.} / r_roots[i];
            }
            std::sort(u_roots.begin(), u_roots.begin() + 3);
            if (u_roots[1] < u_obj) {
                I_u_0 = u_roots[1] / u_obj;
                return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
            }
            if (u_roots[1] >= u_plus) { // photon falls into the BH
                I_u_0 = sqrt_d_1 * ellipticIntegral(0, u_obs, u_obj, T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.});
                I_u_plus_0 = sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                          T{1.}, u_roots[2], T{-1.});
                I_u_minus_0 = sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                           T{1.}, u_roots[2], T{-1.});
                I_u_2_0 = sqrt_d_1 * ellipticIntegral(-2, u_obs, u_obj, T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                      u_roots[2], T{-1.});
                I_u_4_0 = sqrt_d_1 * ellipticIntegral(-4, u_obs, u_obj, T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                      u_roots[2], T{-1.});
                return StatusCode::SUCCESS;
            }
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(0, u_obs, u_roots[1], T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        sqrt_d_1 * ellipticIntegral(0, u_obj, u_roots[1], T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        I_u_0, I_u_1);
            aMinusPlusB(sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}),
                        sqrt_d_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}),
                        I_u_plus_0, I_u_plus_1);
            aMinusPlusB(sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}),
                        sqrt_d_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}),
                        I_u_minus_0, I_u_minus_1);
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(-2, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        sqrt_d_1 * ellipticIntegral(-2, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        I_u_2_0, I_u_2_1);
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(-4, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        sqrt_d_1 * ellipticIntegral(-4, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                    u_roots[2], T{-1.}),
                        I_u_4_0, I_u_4_1);
            return StatusCode::SUCCESS;
        }
        // r^4 + c * r^2 + d * r + e = 0
        const T e_1 = 1. / e, sqrt_e = sqrt(abs(e)), sqrt_e_1 = 1. / sqrt_e;
        const T c_sqrt_e = c * sqrt_e_1, d_e = d * e_1;
        if (const int root_num = polySolveQuartic(T{0.}, c, d, e, r_roots.data()); root_num == 0) {
            // if (int root_num = polySolveQuartic(d_e, c * e_1, T{0.}, e_1, u_roots); root_num == 0) { // q2 < 0., e > 0.
            const T h1 = boost::math::tools::halley_iterate(
                // Equation (21) in Dexter & Agol (2009) ApJ 696
                [c_sqrt_e, cubic_coeff = 2. * c_sqrt_e - sqrt_e * power2(d_e)](T h) -> std::tuple<T, T, T> {
                    const T h12 = power2(h), h14 = power2(h12);
                    return {(h12 - 1.) * (h14 - 1.) - h * (c_sqrt_e * (h14 + 1.) - cubic_coeff * h12),
                            h * (6. * h14 - 4. * h12 - 2.) - c_sqrt_e * (5. * h14 + 1.) + 3. * cubic_coeff * h12,
                            30. * h14 - (c_sqrt_e * 20. * h + 12.) * h12 + 6. * cubic_coeff * h - 2.};
                },
                // f(0) = 1, f(1) = -sqrt(e) * (d/e)^2 < 0
                T{0.5}, T{0.0}, T{1.0}, std::numeric_limits<T>::digits);
            const T h2 = 1. / h1, g1 = d_e / (h2 - h1);
            I_u_0 = sqrt_e_1 * ellipticIntegral4Complex(0, u_obs, u_obj, T{1.}, T{0.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2);
            I_u_plus_0 =
                sqrt_e_1 * -ellipticIntegral4Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2);
            I_u_minus_0 =
                sqrt_e_1 * -ellipticIntegral4Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2);
            I_u_2_0 = sqrt_e_1 * ellipticIntegral4Complex(-2, u_obs, u_obj, T{0.}, T{1.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2);
            I_u_4_0 = sqrt_e_1 * ellipticIntegral4Complex(-4, u_obs, u_obj, T{0.}, T{1.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2);
            if (isfinite(I_u_0) && isfinite(I_u_plus_0) && isfinite(I_u_minus_0) && isfinite(I_u_2_0) && isfinite(I_u_4_0)) {
                return StatusCode::SUCCESS;
            }
            return StatusCode::NUMERIC_ERROR;
        } else if (root_num == 2) {
            u_roots[0] = T{1.} / r_roots[0];
            u_roots[1] = T{1.} / r_roots[1];
            if (u_roots[1] < u_roots[0]) {
                std::swap(u_roots[0], u_roots[1]);
            }
            const T f = e_1 * r_roots[0] * r_roots[1],
                    g = (r_roots[0] + r_roots[1]) * f; // 1. / (−a^2*q^2*u_1*u_4)
            if (q2 < 0.) {
                // root[0] < root[1] < 0.
                I_u_0 = sqrt_e_1 * ellipticIntegral2Complex(0, u_obs, u_obj, T{1.}, T{0.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                            -u_roots[1], T{1.});
                I_u_plus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, -u_roots[0],
                                                                  T{1.}, -u_roots[1], T{1.});
                I_u_minus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.},
                                                                   -u_roots[0], T{1.}, -u_roots[1], T{1.});
                I_u_2_0 = sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                              -u_roots[1], T{1.});
                I_u_4_0 = sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                              -u_roots[1], T{1.});
                if (isfinite(I_u_0) && isfinite(I_u_plus_0) && isfinite(I_u_minus_0) && isfinite(I_u_2_0) &&
                    isfinite(I_u_4_0)) {
                    return StatusCode::SUCCESS;
                }
                return StatusCode::NUMERIC_ERROR;
            }
            if (u_roots[1] < u_obj) {
                I_u_0 = u_roots[1] / u_obj;
                return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
            }
            if (u_roots[1] >= u_plus) { // photon falls into the BH
                I_u_0 = sqrt_e_1 * ellipticIntegral2Complex(0, u_obs, u_obj, T{1.}, T{0.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                            -u_roots[0], T{1.});
                I_u_plus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                                  T{-1.}, -u_roots[0], T{1.});
                I_u_minus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                                   T{-1.}, -u_roots[0], T{1.});
                I_u_2_0 = sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                              -u_roots[0], T{1.});
                I_u_4_0 = sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                              -u_roots[0], T{1.});
                if (isfinite(I_u_0) && isfinite(I_u_plus_0) && isfinite(I_u_minus_0) && isfinite(I_u_2_0) &&
                    isfinite(I_u_4_0)) {
                    return StatusCode::SUCCESS;
                }
                return StatusCode::NUMERIC_ERROR;
            }
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(0, u_obs, u_roots[1], T{1.}, T{0.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                            -u_roots[0], T{1.}),
                        sqrt_e_1 * ellipticIntegral2Complex(0, u_obj, u_roots[1], T{1.}, T{0.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                            -u_roots[0], T{1.}),
                        I_u_0, I_u_1);
            aMinusPlusB(sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}),
                        sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}),
                        I_u_plus_0, I_u_plus_1);
            aMinusPlusB(sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}),
                        sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}),
                        I_u_minus_0, I_u_minus_1);
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}),
                        sqrt_e_1 * ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}),
                        I_u_2_0, I_u_2_1);
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}),
                        sqrt_e_1 * ellipticIntegral2Complex(-4, u_obj, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}),
                        I_u_4_0, I_u_4_1);
            return StatusCode::SUCCESS;
        }
        // root_num == 4
        for (int i = 0; i < 4; ++i) {
            u_roots[i] = T{1.} / r_roots[i];
        }
        std::sort(u_roots.begin(), u_roots.end());
        if (u_roots[1] < u_obj) {
            I_u_0 = u_roots[1] / u_obj;
            return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
        }
        if (u_roots[1] >= 1.) { // photon falls into the BH
            I_u_0 = sqrt_e_1 * ellipticIntegral(0, u_obs, u_obj, T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.});
            I_u_plus_0 = sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                      T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.});
            I_u_minus_0 = sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                       T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.});
            I_u_2_0 = sqrt_e_1 * ellipticIntegral(-2, u_obs, u_obj, T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                  u_roots[2], T{-1.}, u_roots[3], T{-1.});
            I_u_4_0 = sqrt_e_1 * ellipticIntegral(-4, u_obs, u_obj, T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                  u_roots[2], T{-1.}, u_roots[3], T{-1.});
            return StatusCode::SUCCESS;
        }
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(0, u_obs, u_roots[1], T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    sqrt_e_1 * ellipticIntegral(0, u_obj, u_roots[1], T{1.}, T{0.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    I_u_0, I_u_1);
        aMinusPlusB(sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    sqrt_e_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    I_u_plus_0, I_u_plus_1);
        aMinusPlusB(sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    sqrt_e_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    I_u_minus_0, I_u_minus_1);
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(-2, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    sqrt_e_1 * ellipticIntegral(-2, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    I_u_2_0, I_u_2_1);
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(-4, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    sqrt_e_1 * ellipticIntegral(-4, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[1], T{-1.}, -u_roots[0], T{1.},
                                                u_roots[2], T{-1.}, u_roots[3], T{-1.}),
                    I_u_4_0, I_u_4_1);
        return StatusCode::SUCCESS;
    }
    /**
     * @brief Invert the radial Mino integral from an initially inward observer ray.
     * @param gamma Nonnegative elapsed Mino time, in the same convention as uIntegral.
     * @param du Signed du/dgamma, positive up to the outer radial turn.
     * @param I_u_plus Integral of -1/(1-r_plus*u) over gamma.
     * @param I_u_minus Integral of -1/(1-r_minus*u) over gamma.
     * @param I_u_2 Integral of 1/u over gamma.
     * @param I_u_4 Integral of 1/u^2 over gamma.
     */
    int uFIntegral(T l, T q2, T u_obs, T gamma, T &u_f, T &du, T &I_u_plus, T &I_u_minus, T &I_u_2, T &I_u_4) const try {
        using std::abs, std::asin, std::atan2, std::copysign, std::hypot, std::isfinite, std::sqrt;
        if (!isfinite(l) || !isfinite(q2) || !isfinite(gamma) || !isfinite(u_obs)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (gamma < 0. || u_obs <= 0. || !(u_obs < u_plus_)) {
            return StatusCode::INVALID_ARGUMENT;
        }
        const T c = (a_ + l) * (a_ - l) - q2, d = 2. * (power2(a_ - l) + q2), e = -a2_ * q2;
        const T potential = 1. + power2(u_obs) * (c + u_obs * (d + u_obs * e));
        if (!isfinite(potential) || potential < -32. * boost::math::tools::epsilon<T>()) {
            return StatusCode::DOMAIN_ERROR;
        }
        if (gamma == 0.) {
            u_f = u_obs;
            du = squareRoot(potential);
            I_u_plus = I_u_minus = I_u_2 = I_u_4 = 0.;
            return StatusCode::SUCCESS;
        }
        if (c == 0. && d == 0. && e == 0.) {
            u_f = u_obs + gamma;
            if (u_f >= u_plus_) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            du = 1.;
            I_u_plus = std::log1p(-gamma / (u_plus_ - u_obs)) / u_plus_1_;
            I_u_minus = a_ == 0. ? -gamma : std::log1p(-gamma / (u_minus_ - u_obs)) / u_minus_1_;
            I_u_2 = std::log1p(gamma / u_obs);
            I_u_4 = gamma / (u_obs * u_f);
            return StatusCode::SUCCESS;
        }
        // Use r^4 + c r^2 + d r + e throughout. For a cubic in u, the fourth r root is zero.
        std::array<T, 4> roots{};
        int count;
        if (a2_ == 1. && a_ * l == 2. && q2 >= -1.) {
            // P(r) = (r-1)^2 (r^2+2r-q2). Preserve the repeated horizon root exactly.
            const T s = sqrt(1. + q2);
            roots = {-1. - s, std::min(T{1}, s - 1.), T{1}, std::max(T{1}, s - 1.)};
            count = 4;
        } else {
            count = polySolveQuartic(T{0}, c, d, e, roots.data());
        }
        T sn, cn, dn, m = 0., quadratic1 = 0., quadratic2 = 0.;
        if (count == 4) {
            const auto [r1, r2, r3, r4] = roots;
            const T scale = sqrt((r3 - r1) * (r4 - r2));
            if (r2 == 1. && r2 == r3 && r3 == r4) {
                // Triple horizon root: w = 1/(1-u) satisfies w'' = 2.
                const T w = 1. / (1. - u_obs);
                const T v = sqrt(4. * w - 3.);
                const T w_f = w + gamma * (v + gamma);
                u_f = 1. - 1. / w_f;
                du = (v + 2. * gamma) / power2(w_f);
            } else if (!(scale > 0.)) {
                return StatusCode::DOMAIN_ERROR;
            } else if (r3 == r4) {
                // A double root is approached asymptotically. Evolve sqrt((r-r2)/(r-r1)) by tanh addition.
                const T x = sqrt((1. - r2 * u_obs) / (1. - r1 * u_obs));
                const T b = sqrt((r4 - r2) / (r4 - r1));
                const T t = std::tanh(0.5 * scale * gamma) * sign(1. - r4 * u_obs);
                const T y = b * (x + b * t) / (b + x * t);
                u_f = (1. - y * y) / (r2 - r1 * y * y);
                du = abs(1. - r4 * u_f) * sqrt((1. - r1 * u_f) * (1. - r2 * u_f));
            } else {
                // GEOR cases 1, 2, 7 and 8. Use the Jacobi modulus k, not the complementary parameter.
                const T k = sqrt(std::min(T{1}, (r4 - r1) * (r3 - r2) / ((r3 - r1) * (r4 - r2))));
                const bool outer = r4 * u_obs <= 1.;
                if (!outer && (r3 * u_obs < 1. || r2 * u_obs >= 1.)) {
                    return StatusCode::DOMAIN_ERROR;
                }
                const T b = outer ? r4 : r3, p = outer ? r3 : r4;
                const T ratio = outer ? (r4 - r1) / (r3 - r1) : (r3 - r2) / (r4 - r2);
                const auto phase = [&](T u) {
                    const T sin2 = (1. - b * u) / ((1. - p * u) * ratio);
                    return boost::math::ellint_1(k, asin(sqrt(std::clamp(sin2, T{0}, T{1}))));
                };
                const T z = phase(u_obs) + (outer ? -0.5 : 0.5) * scale * gamma;
                if (outer && r4 > u_plus_1_) {
                    if (z <= -phase(T{0})) {
                        return StatusCode::DOMAIN_ERROR;
                    }
                } else if (outer ? z <= phase(u_plus_) : z >= phase(u_plus_)) {
                    return StatusCode::FALL_INTO_BLACK_HOLE;
                }
                sn = boost::math::jacobi_elliptic(k, z, &cn, &dn);
                const T y = ratio * power2(sn), denominator = b - p * y;
                u_f = (1. - y) / denominator;
                du = scale * abs(b - p) * ratio * sn * cn * dn / power2(denominator);
            }
        } else if (count == 2) {
            // One conjugate pair m +/- i n. A single cn inversion covers GEOR cases 3 and 5.
            const T p = roots[0], b = roots[1];
            m = -0.5 * (p + b);
            quadratic1 = p * b == 0. ? c + 4. * power2(m) : e / (p * b);
            const T n2 = quadratic1 - power2(m);
            const T A = sqrt(power2(b - m) + n2), B = sqrt(power2(p - m) + n2);
            const T scale = sqrt(A * B);
            if (!(scale > 0.) || b == p) {
                return StatusCode::NUMERIC_ERROR;
            }
            const T k = sqrt(std::clamp((power2(A + B) - power2(b - p)) / (4. * A * B), T{0}, T{1}));
            const auto phase = [&](T u) {
                return boost::math::ellint_1(k, 2. * atan2(sqrt(B * (1. - b * u)), sqrt(A * (1. - p * u))));
            };
            const T z = phase(u_obs) - scale * gamma;
            if (b > u_plus_1_) {
                if (z <= -phase(T{0})) {
                    return StatusCode::DOMAIN_ERROR;
                }
            } else if (z <= phase(u_plus_)) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            sn = boost::math::jacobi_elliptic(k, z, &cn, &dn);
            const T x = A * (1. - cn), y = B * (1. + cn), denominator = b * y - p * x;
            u_f = (y - x) / denominator;
            du = 2. * A * B * (b - p) * scale * sn * dn / power2(denominator);
        } else if (count == 0) {
            // GEOR case 6. Factor P(r) = ((r-m)^2+n^2)((r+m)^2+s^2) with the cubic resolvent.
            // Solve for x = d/(4m^2) instead of 4m^2. As d tends to zero the two
            // quadratics coincide, and c^2 - 4e = d(2al + d/4) loses precision.
            std::array<T, 3> x_roots;
            const int n_roots = polySolveCubic(-2. * a_ * l - 0.25 * d, -2. * c, -d, x_roots.data());
            if (!n_roots || !(x_roots[n_roots - 1] > 0.) || d < 0.) {
                return StatusCode::NUMERIC_ERROR;
            }
            const T x = x_roots[n_roots - 1];
            m = 0.5 * sqrt(d / x);
            const T gap = sqrt(d * x);
            quadratic1 = 0.5 * (c + gap) + 2. * m * m;
            quadratic2 = e / quadratic1;
            const T n = sqrt(quadratic1 - m * m), s2 = quadratic2 - m * m;
            // r = m + n tan(theta). Rotate theta to diagonalize the remaining quadratic form.
            const T a11 = 4. * m * m + s2, a22 = n * n, a12 = 2. * m * n;
            const T diff = hypot(a11 - a22, 2. * a12), scale2 = 0.5 * (a11 + a22 + diff);
            const T shift = 0.5 * atan2(2. * a12, a11 - a22);
            const T k = sqrt(diff / scale2), scale = sqrt(scale2);
            if (!isfinite(k) || !isfinite(n)) {
                return StatusCode::NUMERIC_ERROR;
            }
            const auto phase = [&](T u) { return boost::math::ellint_1(k, atan2(1. - m * u, n * u) - shift); };
            const T z = phase(u_obs) - scale * gamma;
            if (z <= phase(u_plus_)) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            sn = boost::math::jacobi_elliptic(k, z, &cn, &dn);
            const T cos_theta = cn * std::cos(shift) - sn * std::sin(shift);
            const T sin_theta = sn * std::cos(shift) + cn * std::sin(shift);
            const T denominator = m * cos_theta + n * sin_theta;
            u_f = cos_theta / denominator;
            du = n * scale * dn / power2(denominator);
        } else {
            return StatusCode::NUMERIC_ERROR;
        }
        if (!isfinite(u_f) || !isfinite(du)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (u_f >= u_plus_) {
            return StatusCode::FALL_INTO_BLACK_HOLE;
        }
        if (u_f <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }

        // Reuse the roots in factors 1 - r_i*u. A root near r = 0 needs no reciprocal.
        const T turn = count > 0 && roots[count - 1] > u_plus_1_ ? 1. / roots[count - 1] : u_plus_;
        const bool outer = u_obs <= turn;
        if (outer && turn < u_plus_) {
            u_f = std::min(u_f, turn);
        }
        const auto segment = [&](int power, T a5, T b5, T from, T to) {
            if (count == 4) {
                if (outer) {
                    if (roots[3] == u_plus_1_) {
                        // Carlson's first linear factor must be distinct from the horizon pole.
                        return ellipticIntegral(power, from, to, a5, b5, T{1}, -roots[0], T{1}, -roots[3], T{1}, -roots[2],
                                                T{1}, -roots[1]);
                    }
                    const T u4 = 1. / roots[3];
                    return sqrt(u4) * ellipticIntegral(power, from, to, a5, b5, u4, T{-1}, T{1}, -roots[0], T{1}, -roots[2],
                                                       T{1}, -roots[1]);
                }
                return ellipticIntegral(power, from, to, a5, b5, T{-1}, roots[2], T{1}, -roots[0], T{-1}, roots[3], T{1},
                                        -roots[1]);
            }
            if (count == 2) {
                return ellipticIntegral2Complex(power, from, to, a5, b5, T{1}, -2. * m, quadratic1, T{1}, -roots[0], T{1},
                                                -roots[1]);
            }
            return ellipticIntegral4Complex(power, from, to, a5, b5, T{1}, -2. * m, quadratic1, T{1}, 2. * m, quadratic2);
        };
        const auto integral = [&](int power, T a5, T b5) {
            if (du < 0.) {
                return segment(power, a5, b5, u_obs, turn) + segment(power, a5, b5, u_f, turn);
            }
            return segment(power, a5, b5, u_obs, u_f);
        };
        // Correct the phase error of the inverse by one first-order update, including the four integrals.
        // Near a turn u_f can round to u_turn, so keep the signed Jacobi derivative there.
        const T delta = gamma - integral(0, T{1}, T{0});
        if (!isfinite(delta) || abs(delta) > 32. * boost::math::tools::root_epsilon<T>() * std::max(T{1}, gamma)) {
            return StatusCode::NUMERIC_ERROR;
        }
        I_u_plus = -integral(-2, T{1}, -u_plus_1_) - delta / (1. - u_plus_1_ * u_f);
        I_u_minus = a_ == 0. ? -gamma : -integral(-2, T{1}, -u_minus_1_) - delta / (1. - u_minus_1_ * u_f);
        I_u_2 = integral(-2, T{0}, T{1}) + delta / u_f;
        I_u_4 = integral(-4, T{0}, T{1}) + delta / power2(u_f);
        if (du * du > boost::math::tools::root_epsilon<T>()) {
            u_f += du * delta;
            du = copysign(squareRoot(1. + power2(u_f) * (c + u_f * (d + u_f * e))), du);
        }
        return isfinite(I_u_plus) && isfinite(I_u_minus) && isfinite(I_u_2) && isfinite(I_u_4) ? StatusCode::SUCCESS
                                                                                               : StatusCode::NUMERIC_ERROR;
    } catch (const std::domain_error &) {
        return StatusCode::NUMERIC_ERROR;
    } catch (const std::overflow_error &) {
        return StatusCode::NUMERIC_ERROR;
    }
    static int mu0Integral(T a, T q2, T M_plus, T M_minus, T delta_M, T delta_M_plus, int beta_sign, T mu_obs, T &mu_plus,
                           T &mu_minus, T &A, T &k, T &n, int &alpha_1, T &I_mu_0, T &I_mu_full_turn, T &I_t_mu_0,
                           T &I_t_mu_full_turn, T &I_phi_mu_0, T &I_phi_mu_full_turn) {
        using std::abs, std::atan2, std::atanh, std::copysign;
        if (abs(q2) < boost::math::tools::root_epsilon<T>()) { // M_minus == 0.
            mu_plus = copysign(squareRoot(M_plus), mu_obs);
            mu_minus = 0.;
            alpha_1 = beta_sign * sign(mu_obs);
            A = mu_plus * abs(a);
            k = 1.;
            I_mu_full_turn = std::numeric_limits<T>::infinity();
            I_t_mu_full_turn = std::numeric_limits<T>::max();
            const T mu0_mu_plus = std::min(T{1.}, abs(mu_obs) / mu_plus);
            const T sin_phi = squareRoot((1. - mu0_mu_plus) * (1. + mu0_mu_plus));
            const T phi = atan2(sin_phi, mu0_mu_plus);
            I_t_mu_0 = sin_phi;
            I_mu_0 = atanh(sin_phi) / A;
            if (M_plus == 1.) {
                return StatusCode::SUCCESS;
            }
            n = M_plus / delta_M_plus;
            I_phi_mu_full_turn = std::numeric_limits<T>::max();
            I_phi_mu_0 = boost::math::ellint_3(k, -n, phi); // TODO: Simplify
            return StatusCode::SUCCESS;
        }
        if (M_minus > 0.) {
            mu_plus = copysign(squareRoot(M_plus), mu_obs);
            mu_minus = copysign(squareRoot(M_minus), mu_obs);
            alpha_1 = beta_sign * sign(mu_obs);
            A = mu_plus * abs(a);
            k = squareRoot(delta_M / M_plus);
            // const T x = std::min(T{1.}, squareRoot((M_plus - power2(mu_obs)) / delta_M));
            I_mu_full_turn = boost::math::ellint_1(k) / A;
            I_t_mu_full_turn = boost::math::ellint_2(k);
            const T mu2_obs = power2(mu_obs);
            const T phi = atan2(squareRoot(M_plus - mu2_obs), squareRoot(mu2_obs - M_minus));
            I_mu_0 = boost::math::ellint_1(k, phi) / A;
            I_t_mu_0 = boost::math::ellint_2(k, phi);
            if (M_plus == 1.) {
                return StatusCode::SUCCESS;
            }
            n = delta_M / delta_M_plus;
            I_phi_mu_full_turn = boost::math::ellint_3(k, -n);
            I_phi_mu_0 = boost::math::ellint_3(k, -n, phi);
            return StatusCode::SUCCESS;
        }
        // M_minus < 0.
        mu_plus = squareRoot(M_plus);
        mu_minus = -mu_plus;
        alpha_1 = beta_sign;
        A = squareRoot(delta_M) * abs(a);
        k = squareRoot(M_plus / delta_M);
        // const T x =squareRoot(1. -power2(mu_obs / mu_plus));
        I_mu_full_turn = 2. * boost::math::ellint_1(k) / A;
        I_t_mu_full_turn = 2. * boost::math::ellint_2(k);
        const T phi = atan2(squareRoot((mu_plus - mu_obs) * (mu_plus + mu_obs)), abs(mu_obs));
        if (mu_obs >= 0.) {
            I_mu_0 = boost::math::ellint_1(k, phi) / A;
            I_t_mu_0 = boost::math::ellint_2(k, phi);
            if (M_plus == 1.) {
                return StatusCode::SUCCESS;
            }
            n = M_plus / delta_M_plus;
            I_phi_mu_full_turn = 2. * boost::math::ellint_3(k, -n);
            I_phi_mu_0 = boost::math::ellint_3(k, -n, phi);
            return StatusCode::SUCCESS;
        }
        // the photon has to cross the equatorial plane.
        I_mu_0 = I_mu_full_turn - boost::math::ellint_1(k, phi) / A;
        I_t_mu_0 = I_t_mu_full_turn - boost::math::ellint_2(k, phi);
        if (M_plus == 1.) {
            return StatusCode::SUCCESS;
        }
        n = M_plus / delta_M_plus;
        I_phi_mu_full_turn = 2. * boost::math::ellint_3(k, -n);
        I_phi_mu_0 = I_phi_mu_full_turn - boost::math::ellint_3(k, -n, phi);
        return StatusCode::SUCCESS;
    }
    static int muFIntegral(T a, T a2, T l, T q2, T M_plus, T M_minus, T delta_M, T delta_M_plus, T mu_plus, T mu_minus, T I_u,
                           T I_mu_0, T I_mu_full_turn, T I_t_mu_0, T I_t_mu_full_turn, T I_phi_mu_0, T I_phi_mu_full_turn, T A,
                           T k, T n, int alpha_1, int &alpha_2, T &mu_f, T &sin_theta_f, T &t_mu, T &phi_mu) {
        using std::abs, std::atan2, std::ceil, std::copysign, std::cosh, std::floor, std::tanh;
        const T turns =
            alpha_1 > 0 ? ceil((I_u - I_mu_0) / I_mu_full_turn) : floor((I_u + I_mu_0) / I_mu_full_turn); // s_mu = alpha_1
        const int N = static_cast<int>(turns);
        int alpha_3;
        // Here we follow the calculation in the code GEOKERR.
        // alpha_2 = (N & 1) ? alpha_1 : -alpha_1;
        // alpha_3 = 2 * floor((2 * N + 1 - alpha_1) / 4);
        if (N & 1) {
            alpha_2 = alpha_1;
            alpha_3 = alpha_1 == 1 ? N - 1 : N + 1;
        } else {
            alpha_2 = -alpha_1;
            alpha_3 = N;
        }
        T phi;
        if (abs(q2) < boost::math::tools::root_epsilon<T>()) {
            // assert alpha_3 == 0
            const T cos_phi = 1. / cosh(abs(a * mu_plus) * (I_u - alpha_1 * I_mu_0));
            const T sin_phi = tanh(abs(a * mu_plus) * (I_u - alpha_1 * I_mu_0));
            mu_f = mu_plus * cos_phi;
            phi = atan2(sin_phi, cos_phi);
            t_mu = A * (alpha_1 * I_t_mu_0 + alpha_2 * sin_phi + alpha_3 * I_t_mu_full_turn);
            if (M_plus == 1.) {
                if (alpha_1 != alpha_2) {
                    phi_mu = 0.;
                } else {
                    phi_mu = copysign(boost::math::constants::pi<T>(), l);
                }
            } else {
                phi_mu = l * (-I_u + (alpha_1 * I_phi_mu_0 + alpha_2 * boost::math::ellint_3(k, -n, phi) +
                                      alpha_3 * I_phi_mu_full_turn) /
                                         (A * delta_M_plus)); // TODO: simplify;
            }
            sin_theta_f = squareRoot(delta_M_plus + M_plus * power2(sin_phi));
            return StatusCode::SUCCESS;
        }
        const T I = (I_u - alpha_1 * I_mu_0 - alpha_3 * I_mu_full_turn) / alpha_2;
        // T J;
        T sn, cn, dn;
        if (M_minus > 0.) {
            sn = boost::math::jacobi_elliptic(k, mu_plus * abs(a) * I, &cn, &dn);
            mu_f = mu_plus * dn;
            const T mu2_f = power2(mu_f);
            phi = atan2(squareRoot(M_plus - mu2_f), squareRoot(mu2_f - M_minus));
            t_mu = A * (alpha_1 * I_t_mu_0 + alpha_2 * boost::math::ellint_2(k, phi) + alpha_3 * I_t_mu_full_turn);
            if (M_plus == 1.) {
                if (alpha_1 != alpha_2) {
                    phi_mu = 0.;
                } else {
                    phi_mu = copysign(boost::math::constants::pi<T>(), l);
                }
            } else {
                phi_mu = l * (-I_u + (alpha_1 * I_phi_mu_0 + alpha_2 * boost::math::ellint_3(k, -n, phi) +
                                      alpha_3 * I_phi_mu_full_turn) /
                                         (A * delta_M_plus));
            }
            sin_theta_f = squareRoot(delta_M_plus + delta_M * power2(sn));
            return StatusCode::SUCCESS;
        }
        // M_minus < 0.
        if (I <= 0.5 * I_mu_full_turn) {
            sn = boost::math::jacobi_elliptic(k, squareRoot(delta_M) * abs(a) * I, &cn, &dn);
            mu_f = mu_plus * cn;
            phi = atan2(sn, cn);
            t_mu = a2 * M_minus * I_u +
                   A * (alpha_1 * I_t_mu_0 + alpha_2 * boost::math::ellint_2(k, phi) + alpha_3 * I_t_mu_full_turn);
            if (M_plus == 1.) {
                if (alpha_1 != alpha_2) {
                    phi_mu = 0.;
                } else {
                    phi_mu = copysign(boost::math::constants::pi<T>(), l);
                }
            } else {
                phi_mu = l * (-I_u + (alpha_1 * I_phi_mu_0 + alpha_2 * boost::math::ellint_3(k, -n, phi) +
                                      alpha_3 * I_phi_mu_full_turn) /
                                         (A * delta_M_plus));
            }
            sin_theta_f = squareRoot(delta_M_plus + M_plus * power2(sn));
            return StatusCode::SUCCESS;
        }
        // I > 0.5 * I_mu_full_turn, the photon has to cross the equatorial plane.
        sn = boost::math::jacobi_elliptic(k, squareRoot(delta_M) * abs(a) * (I_mu_full_turn - I), &cn, &dn);
        mu_f = mu_minus * cn;
        phi = atan2(sn, cn);
        t_mu = a2 * M_minus * I_u +
               A * (alpha_1 * I_t_mu_0 - alpha_2 * boost::math::ellint_2(k, phi) + (alpha_2 + alpha_3) * I_t_mu_full_turn);
        if (M_plus == 1.) {
            if (alpha_1 != alpha_2) {
                phi_mu = 0.;
            } else {
                phi_mu = copysign(boost::math::constants::pi<T>(), l);
            }
        } else {
            phi_mu = l * (-I_u + (alpha_1 * I_phi_mu_0 - alpha_2 * boost::math::ellint_3(k, -n, phi) +
                                  (alpha_2 + alpha_3) * I_phi_mu_full_turn) /
                                     (A * delta_M_plus));
        }
        sin_theta_f = squareRoot(delta_M_plus + M_plus * power2(sn));
        return StatusCode::SUCCESS;
    }
    int fastTraceEquatorial(T r_observer, T r2_observer, T u_observer,
                            [[maybe_unused]] const boost::numeric::ublas::bounded_vector<T, 8> &object, T u_object,
                            T g00_object, T g03_object, T g11_object, T g22_object, T g33_object, T &alpha, T &beta,
                            boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T absolute_accuracy,
                            [[maybe_unused]] T relative_accuracy,
                            [[maybe_unused]] const InfraContext &infra_context) const { // [RYT-08] formulas/ryt/ray.py
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::isfinite, std::sqrt;

        const T target_phi = phiDifference(object[3]);
        // U(u_object) = 0 gives the two impact parameters at which the target radius is
        // a radial turning point.
        T impact_parameter_bounds[2];
        const T u2_object = power2(u_object);
        if (polySolveQuadratic(u2_object * (T{2.} * u_object - T{1.}), T{-4} * a_ * power3(u_object),
                               T{1.} + a2_ * u2_object + T{2.} * a2_ * power3(u_object), impact_parameter_bounds) != 2) {
            return StatusCode::FAILURE;
        }

        // The two double roots of U(u) are the prograde and retrograde circular photon
        // orbits. Their impact parameters split the direct and turning branches.
        T critical_impact_parameters[2];
        if (abs(a_) < boost::math::tools::root_epsilon<T>()) {
            critical_impact_parameters[0] = -sqrt(27.);
            critical_impact_parameters[1] = sqrt(27.);
        } else {
            const auto circularImpactParameter = [this](T radius) {
                return (power2(radius) - a2_ - radius * (power2(radius) - 2. * radius + a2_)) / (a_ * (radius - 1.));
            };
            const T retrograde_radius = 2. * (1. + cos(2. * acos(-a_) / 3.));
            const T prograde_radius = 2. * (1. + cos(2. * acos(a_) / 3.));
            critical_impact_parameters[0] = circularImpactParameter(retrograde_radius);
            critical_impact_parameters[1] = circularImpactParameter(prograde_radius);
        }
        if (critical_impact_parameters[0] > critical_impact_parameters[1]) {
            std::swap(critical_impact_parameters[0], critical_impact_parameters[1]);
        }

        boost::math::quadrature::tanh_sinh<T> quadrature;
        const T quadrature_tolerance = std::max(absolute_accuracy, T{64} * boost::math::tools::epsilon<T>());
        const auto evaluateEquatorial = [&](T l, bool turned, T &phi, T &tau, T &time) -> int {
            const auto radialPotential = [&](T u) {
                return 1. + (a_ + l) * (a_ - l) * power2(u) + 2. * power2(a_ - l) * power3(u);
            };
            if (radialPotential(u_object) < -quadrature_tolerance) {
                return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
            }
            T u_turn = std::numeric_limits<T>::infinity();
            if (turned) {
                const T d = 2. * power2(a_ - l);
                if (d == 0.) {
                    return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                }
                T roots[3];
                const int root_count = polySolveCubic((a_ + l) * (a_ - l) / d, T{0.}, T{1.} / d, roots);
                if (root_count < 2) {
                    return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                }
                for (int index = 0; index < root_count; ++index) {
                    if (roots[index] > u_object) {
                        u_turn = std::min(u_turn, roots[index]);
                    }
                }
                if (!isfinite(u_turn)) {
                    return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                }
            }

            const auto derivatives = [&](T u) -> std::pair<T, T> {
                const T r = 1. / u;
                const T g00 = -(1. - 2. / r);
                const T g03 = -2. * a_ / r;
                const T g33 = r * r + a2_ + 2. * a2_ / r;
                const T determinant = g00 * g33 - power2(g03);
                const T radial = radialPotential(u);
                if (!(radial > 0.) || determinant == 0.) {
                    return {std::numeric_limits<T>::quiet_NaN(), std::numeric_limits<T>::quiet_NaN()};
                }
                const T common = determinant * power2(u) * sqrt(radial);
                return {(g03 + g00 * l) / common, -(g33 + g03 * l) / common};
            };

            try {
                if (turned) {
                    const auto turnedSegment = [&](T u_start, bool time_component) {
                        const T upper = sqrt(std::max(T{0.}, u_turn - u_start));
                        return 2. * quadrature.integrate(
                                        [&](T s) {
                                            const T u = u_turn - power2(s);
                                            const T r = 1. / u;
                                            const T g00 = -(1. - 2. / r);
                                            const T g03 = -2. * a_ / r;
                                            const T g33 = r * r + a2_ + 2. * a2_ / r;
                                            const T determinant = g00 * g33 - power2(g03);
                                            const T polynomial_scale = 2. * power2(a_ - l);
                                            const T linear_coefficient = (a_ + l) * (a_ - l) / polynomial_scale + u_turn;
                                            const T constant_coefficient = -1. / (polynomial_scale * u_turn);
                                            const T radial_factor =
                                                -polynomial_scale * (power2(u) + linear_coefficient * u + constant_coefficient);
                                            const T common = determinant * power2(u) * sqrt(radial_factor);
                                            return (time_component ? -(g33 + g03 * l) : (g03 + g00 * l)) / common;
                                        },
                                        T{0.}, upper, quadrature_tolerance);
                    };
                    phi = -(turnedSegment(u_observer, false) + turnedSegment(u_object, false));
                    const T u_split = std::min(u_object, std::max(u_observer, T{1e-3}));
                    T outer_time = 0.;
                    if (u_split > u_observer) {
                        outer_time = quadrature.integrate(
                            [&](T r) {
                                const T u = 1. / r;
                                const T g00 = -(1. - 2. / r);
                                const T g03 = -2. * a_ / r;
                                const T g33 = r * r + a2_ + 2. * a2_ / r;
                                const T determinant = g00 * g33 - power2(g03);
                                return -(g33 + g03 * l) / (determinant * sqrt(radialPotential(u)));
                            },
                            1. / u_split, r_observer, quadrature_tolerance);
                    }
                    time = -(outer_time + turnedSegment(u_split, true) +
                             (u_split < u_object ? turnedSegment(u_object, true) : T{0.}));
                } else {
                    phi = -quadrature.integrate([&](T u) { return derivatives(u).first; }, u_observer, u_object,
                                                quadrature_tolerance);
                    time = -quadrature.integrate([&](T u) { return derivatives(u).second; }, u_observer, u_object,
                                                 quadrature_tolerance);
                }
            } catch (const std::exception &) {
                return StatusCode::NUMERIC_ERROR;
            }
            tau = 0.;
            return isfinite(phi) && isfinite(time) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
        };

        const T branch_epsilon =
            1e-5 * std::max(T{1.}, std::max(abs(impact_parameter_bounds[0]), abs(impact_parameter_bounds[1])));
        const T direct_lower = impact_parameter_bounds[0] + branch_epsilon;
        const T direct_upper = impact_parameter_bounds[1] - branch_epsilon;

        const auto locateRoot = [&](T lower, T upper, bool turned, T &root) {
            if (!(lower < upper)) {
                return false;
            }
            T phi_lower, phi_upper, unused_tau, unused_time;
            int lower_status = StatusCode::NUMERIC_ERROR, upper_status = StatusCode::NUMERIC_ERROR;
            for (int attempt = 0; attempt < 16 && (lower_status != StatusCode::SUCCESS || upper_status != StatusCode::SUCCESS);
                 ++attempt) {
                if (lower_status != StatusCode::SUCCESS) {
                    lower_status = evaluateEquatorial(lower, turned, phi_lower, unused_tau, unused_time);
                }
                if (upper_status != StatusCode::SUCCESS) {
                    upper_status = evaluateEquatorial(upper, turned, phi_upper, unused_tau, unused_time);
                }
                if (lower_status != StatusCode::SUCCESS) {
                    lower = 0.5 * (lower + upper);
                }
                if (upper_status != StatusCode::SUCCESS) {
                    upper = 0.5 * (lower + upper);
                }
            }
            if (lower_status != StatusCode::SUCCESS || upper_status != StatusCode::SUCCESS || !(lower < upper)) {
                return false;
            }
            if (target_phi < std::min(phi_lower, phi_upper) || target_phi > std::max(phi_lower, phi_upper)) {
                return false;
            }
            const bool increasing = phi_upper > phi_lower;
            for (int iteration = 0; iteration < 128; ++iteration) {
                const T middle = 0.5 * (lower + upper);
                T phi, tau, time;
                if (evaluateEquatorial(middle, turned, phi, tau, time) != StatusCode::SUCCESS) {
                    return false;
                }
                if ((phi < target_phi) == increasing) {
                    lower = middle;
                } else {
                    upper = middle;
                }
            }
            root = 0.5 * (lower + upper);
            return true;
        };

        bool turned;
        T l_final;
        if (target_phi >= 0.) {
            turned = false;
            if (!locateRoot(direct_lower, T{0.}, false, l_final)) {
                turned = true;
                if (!locateRoot(direct_lower, critical_impact_parameters[0] - branch_epsilon, true, l_final)) {
                    return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                }
            }
        } else {
            turned = false;
            if (!locateRoot(T{0.}, direct_upper, false, l_final)) {
                turned = true;
                if (!locateRoot(critical_impact_parameters[1] + branch_epsilon, direct_upper, true, l_final)) {
                    return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                }
            }
        }
        if (!isfinite(l_final)) {
            return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
        }

        T phi_final, tau_final, time_final;
        if (int final_status = evaluateEquatorial(l_final, turned, phi_final, tau_final, time_final);
            final_status != StatusCode::SUCCESS) {
            return final_status;
        }
        if (abs(phi_final - target_phi) > 1e3 * boost::math::tools::root_epsilon<T>()) {
            return StatusCode::FAILURE;
        }

        // At finite observer radius, alpha = -l is only the distant-observer
        // limit. Invert the screen-coordinate relation through the same
        // initialization used by the numerical geodesic path.
        const auto impactParameterAtScreenCoordinate = [&](T screen_alpha) {
            ublas::bounded_vector<T, 8> trial_photon;
            T trial_photon_time;
            this->initializePhoton(trial_photon, trial_photon_time, screen_alpha, 0., r_observer, r2_observer,
                                   boost::math::constants::half_pi<T>(), 1.);
            return angularMomentum(trial_photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN) /
                   energy(trial_photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        };
        T alpha_lower = std::min(T{0.}, -l_final) - std::max(T{1.}, abs(l_final));
        T alpha_upper = std::max(T{0.}, -l_final) + std::max(T{1.}, abs(l_final));
        const T alpha_step = alpha_upper - alpha_lower;
        while (impactParameterAtScreenCoordinate(alpha_lower) < l_final) {
            alpha_lower -= alpha_step;
        }
        while (impactParameterAtScreenCoordinate(alpha_upper) > l_final) {
            alpha_upper += alpha_step;
        }
        boost::uintmax_t max_iteration = 128;
        const auto alpha_bracket = boost::math::tools::toms748_solve(
            [&](T screen_alpha) { return impactParameterAtScreenCoordinate(screen_alpha) - l_final; }, alpha_lower, alpha_upper,
            boost::math::tools::eps_tolerance<T>(), max_iteration);
        alpha = 0.5 * (alpha_bracket.first + alpha_bracket.second);
        beta = 0.;
        ublas::bounded_vector<T, 8> initial_photon;
        T initial_photon_time;
        if (int initialization_status = this->initializePhoton(initial_photon, initial_photon_time, alpha, beta, r_observer,
                                                               r2_observer, boost::math::constants::half_pi<T>(), 1.);
            initialization_status != StatusCode::SUCCESS) {
            return initialization_status;
        }
        const T energy_ray = energy(initial_photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T angular_momentum_ray = angularMomentum(initial_photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T carter_constant_ray = carterConstant(initial_photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        if (abs(carter_constant_ray) > 64. * boost::math::tools::root_epsilon<T>() * power2(energy_ray)) {
            return StatusCode::NUMERIC_ERROR;
        }
        photon[0] = tau_final; // not important
        photon[1] = object[1];
        photon[2] = object[2];
        photon[3] = object[3];
        photon[4] =
            (power2(g03_object) - g00_object * g33_object) / (energy_ray * g33_object + angular_momentum_ray * g03_object);
        photon[6] = 0.;
        photon[7] = -(g00_object * angular_momentum_ray + g03_object * energy_ray) /
                    (g03_object * angular_momentum_ray + g33_object * energy_ray);
        photon[5] = (turned ? -1. : 1.) * squareRoot(-(g00_object + g22_object * power2(photon[6]) +
                                                       2. * g03_object * photon[7] + g33_object * power2(photon[7])) /
                                                     g11_object); // solved by normalization
        photon_time = r_observer + time_final;
        return StatusCode::SUCCESS;
    }
    int fastTracePolar(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                       const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                       boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T absolute_accuracy,
                       [[maybe_unused]] T relative_accuracy, [[maybe_unused]] const InfraContext &infra_context) const {

        return StatusCode::NOT_IMPLEMENTED;
    }

  private:
    // Laurent coefficients of h^2 wp(h) for x'^2 = f0 + c x^2 + d x^3 + e x^4.
    // DLMF 23.9.2-5. Both separated equations have this form.
    static std::array<T, 11> minoCoefficients(T f0, T c, T d, T e) {
        std::array<T, 11> coefficients{};
        coefficients[0] = 1.;
        coefficients[2] = (e * f0 + power2(c) / 12.) / 20.;
        coefficients[3] = (e * c * f0 / 6. - power3(c) / 216. - power2(d) * f0 / 16.) / 28.;
        for (std::size_t n = 4; n < coefficients.size(); ++n) {
            for (std::size_t i = 2; i <= n - 2; ++i) {
                coefficients[n] += coefficients[i] * coefficients[n - i];
            }
            coefficients[n] *= T{3} / ((n - 3) * (2 * n + 1));
        }
        return coefficients;
    }

    // Biermann-Weierstrass inversion and its derivative, starting with signed velocity v.
    // See Cieslik et al., arXiv:2305.07771, Eq. (28). Scaling removes the pole at h = 0.
    static std::pair<T, T> minoStep(T x, T v, T h, T c, T d, T e, const std::array<T, 11> &coefficients) {
        const T h2 = h * h, h4 = h2 * h2;
        T wp = 0., wp_prime = 0.;
        for (std::size_t n = coefficients.size() - 1; n >= 2; --n) {
            wp = wp * h2 + coefficients[n];
            wp_prime = wp_prime * h2 + (2 * n - 2) * coefficients[n];
        }
        wp = 1. + h4 * wp;
        wp_prime = -2. + h4 * wp_prime;
        const T wp_second = 6. * power2(wp) - 10. * coefficients[2] * h4;
        const T half_f_prime = x * (c + x * (1.5 * d + 2. * e * x));
        const T w = wp - h2 * (c / 12. + x * (0.25 * d + 0.5 * e * x));
        const T denominator = 2. * power2(w) - 0.5 * power2(v) * e * h4;
        const T slope = (-v * wp_prime + h * (half_f_prime * w + power2(v) * h2 * (0.25 * d + e * x))) / denominator;
        return {x + h * slope, (-v * wp_second + (h * half_f_prime - 4. * w * slope) * wp_prime) / denominator};
    }

  public:
    // [MET-02] formulas/met/metric.py
    Kerr(T spin)
        : a_(spin), a2_(a_ * a_), a4_(a2_ * a2_), sqrt_delta_a2_([this]() -> T {
              using std::sqrt;
              return sqrt((1. - a_) * (1. + a_));
          }()),
          u_plus_1_(1. + sqrt_delta_a2_), u_plus_(1. / u_plus_1_), u_minus_1_(a2_ * u_plus_), u_minus_(1. / u_minus_1_),
          u_r_(-0.5 / sqrt_delta_a2_) {}
    std::string name() const override { return "Kerr"; }

    /**
     * @brief Backtrace a photon from gamma = 0 with d gamma = -E d lambda / Sigma.
     * @param alpha_beta_gamma Screen coordinates and nonnegative normalized Mino time.
     * @param residual Cartesian endpoint minus target, including for a miss.
     * @param jacobian Optional output for column 2 only, at fixed screen coordinates.
     * @param params Caches the Hamiltonian endpoint and the signed coordinate time from the observer.
     */
    static int photonAtMinoTime(const boost::numeric::ublas::bounded_vector<T, 3> &alpha_beta_gamma,
                                boost::numeric::ublas::bounded_vector<T, 3> &residual,
                                boost::numeric::ublas::bounded_matrix<T, 3, 3> *jacobian, KerrFastTraceParameters<T> &params) {
        using std::abs, std::acos, std::cos, std::isfinite, std::sin, std::sqrt;
        params.photon_hit_valid_ = false;
        const T alpha = alpha_beta_gamma[0], beta = alpha_beta_gamma[1], gamma = alpha_beta_gamma[2];
        if (!isfinite(alpha) || !isfinite(beta) || !isfinite(gamma)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (!params.kerr_ || gamma < 0. || !(params.u_obj_ > 0.) || !(params.u_obs_ > 0.)) {
            return StatusCode::INVALID_ARGUMENT;
        }
        const auto &metric = *params.kerr_;
        const T a = metric.a_, a2 = metric.a2_;
        if (!(params.u_obs_ < metric.u_plus_) || !(abs(params.mu_obs_) < 1.) || isPole(params.theta_obs_)) {
            return StatusCode::DOMAIN_ERROR;
        }
        boost::numeric::ublas::bounded_vector<T, 8> photon;
        T time;
        if (int status = metric.initializePhoton(photon, time, alpha, beta, params.r_, params.r2_, params.theta_obs_,
                                                 params.sin_theta_obs_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T E = metric.energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        if (!(E > 0.) || !isfinite(E)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T L = metric.angularMomentum(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T Q = metric.carterConstant(photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T l = L / E, q2 = Q / power2(E), c = a2 - q2 - power2(l), d = 2. * (power2(a - l) + q2), e = -a2 * q2;
        // u'^2 = 1 + c u^2 + d u^3 + e u^4, mu'^2 = q2 + c mu^2 - a^2 mu^4.
        const auto radial = minoCoefficients(1., c, d, e);
        const auto polar = minoCoefficients(q2, c, 0., -a2);
        T u = params.u_obs_, mu = params.theta_obs_ == boost::math::constants::half_pi<T>() ? T{0} : params.mu_obs_;
        const T scale = (params.r2_ + a2 * power2(mu)) / (E * photon[4]);
        T du = scale * power2(u) * photon[5], dmu = scale * params.sin_theta_obs_ * photon[6];
        T phi = 0., affine = 0., delay = 0.;
        // Stay in the local Laurent expansion and resolve the 1/u^2, horizon and polar factors in the quadrature.
        using Quadrature = boost::math::quadrature::gauss<T, 10>;
        const T frequency = sqrt(1. + a2 + q2 + power2(l));
        constexpr std::size_t MAX_PATH_STEPS = 10'000;
        T elapsed = 0.;
        for (std::size_t step = 0; elapsed < gamma; ++step) {
            if (step == MAX_PATH_STEPS) {
                return StatusCode::MAX_ITERATIONS_EXCEEDED;
            }
            const T radial_limit = std::min(u, metric.u_plus_ - u) / std::max(T{1}, abs(du));
            const T polar_limit = sqrt(1. - power2(mu)) / frequency;
            const T trial = std::min(gamma - elapsed, T{0.4} * polar_limit);
            const T h = std::min(trial, T{0.4} * radial_limit);
            // The coordinate-time integral diverges at the horizon. Do not approach it in ever smaller steps.
            if (h < trial && du > 0. && 2. * u > metric.u_plus_ &&
                minoStep(u, du, trial, c, d, e, radial).first >= metric.u_plus_) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            if (!(h > 0.) || elapsed + h == elapsed) {
                return StatusCode::STEP_SIZE_TOO_SMALL;
            }
            for (std::size_t i = 0; i < Quadrature::abscissa().size(); ++i) {
                const T weight = 0.5 * h * Quadrature::weights()[i];
                for (T sign : {T{-1}, T{1}}) {
                    const T offset = 0.5 * h * (1. + sign * Quadrature::abscissa()[i]);
                    const T x = minoStep(u, du, offset, c, d, e, radial).first;
                    const T z = minoStep(mu, dmu, offset, c, 0., -a2, polar).first;
                    const T delta = 1. - 2. * x + a2 * power2(x);
                    const T sigma = 1. / power2(x) + a2 * power2(z);
                    affine -= weight * sigma / E;
                    delay -= weight * (sigma + 2. * (1. + a * (a - l) * power2(x)) / (x * delta));
                    phi -= weight * (l / (1. - power2(z)) + a * x * (2. - a * l * x) / delta);
                }
            }
            std::tie(u, du) = minoStep(u, du, h, c, d, e, radial);
            std::tie(mu, dmu) = minoStep(mu, dmu, h, c, 0., -a2, polar);
            if (u >= metric.u_plus_) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            if (!(u > 0.) || !(abs(mu) < 1.)) {
                return StatusCode::DOMAIN_ERROR;
            }
            elapsed += h;
        }

        const T r = 1. / u, sin_theta = sqrt(1. - power2(mu)), delta = 1. - 2. * u + a2 * power2(u);
        photon[0] = affine;
        photon[1] = r;
        // Use the same folded polar angle as mapTheta after crossing the equator.
        photon[2] = mu < 0. ? -acos(-mu) : acos(mu);
        photon[3] = phi;
        photon[4] = 1. - E;
        photon[5] = E * du / delta;
        photon[6] = E * dmu / sin_theta;
        photon[7] = L;
        // Invert rotationAngleOfPerpendicularCoordiante for the target in the observer's meridian frame.
        const T along = cos(params.theta_obs_obj_) / params.u_obj_;
        const T transverse = sin(params.theta_obs_obj_) / params.u_obj_;
        residual[0] =
            r * sin_theta * cos(phi) - (along * params.sin_theta_obs_ - transverse * params.sin_iota_ * params.mu_obs_);
        residual[1] = r * sin_theta * sin(phi) - transverse * params.cos_iota_;
        residual[2] = r * mu - params.mu_obj_ / params.u_obj_;
        if (!isfinite(delay) || !std::ranges::all_of(photon, boost::math::isfinite<T>) ||
            !std::ranges::all_of(residual, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (jacobian) {
            auto endpoint = photon;
            endpoint[5] = -du / power2(u);
            endpoint[6] = -dmu / sin_theta;
            endpoint[7] = -l / power2(sin_theta) - a * u * (2. - a * l * u) / delta;
            sphericalToCartesian(endpoint);
            if (!std::ranges::all_of(endpoint, boost::math::isfinite<T>)) {
                return StatusCode::NUMERIC_ERROR;
            }
            for (std::size_t i = 0; i < 3; ++i) {
                (*jacobian)(i, 2) = endpoint[i + 5];
            }
        }
        params.E_ = E;
        params.L_ = L;
        params.Q_ = Q;
        params.t_ = params.r_ + delay;
        params.tau_ = affine;
        params.u_dir_ = -sign(du);
        params.mu_dir_ = -sign(dmu);
        params.photon_hit_ = photon;
        params.photon_hit_valid_ = true;
        return StatusCode::SUCCESS;
    }
    // [MET-08] formulas/met/metric.py
    int angularMomentumCarterConstantToAlphaBeta(T l, T q2, T cos_theta, T sin_theta, T &alpha, T &abs_beta) const override {
        using std::sqrt;
        if (sin_theta == 0.) {
            return StatusCode::FAILURE;
        }
        alpha = -l / sin_theta;
        const T beta2 = q2 - (power2(alpha) - a2_) * power2(cos_theta);
        if (beta2 < 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        abs_beta = sqrt(beta2);
        return StatusCode::SUCCESS;
    }
    T getRho2(T r, T theta) const {
        using std::cos;
        return r * r + a2_ * power2(cos(theta));
    }
    T getDelta(T r) const { return r * r - 2. * r + a2_; }
    // [MET-01] formulas/met/metric.py
    int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                     boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const override {
        using std::cos, std::sin;
        const T r = position[1], r2 = r * r, Delta = r2 - 2. * r + a2_, rho2 = r2 + a2_ * power2(cos(position[2])),
                sin2_theta = power2(sin(position[2]));
        if (rho2 == 0. || Delta == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        const T r_rho_2 = 2. * r / rho2;
        metric.clear();
        metric(0, 0) = -(1. - r_rho_2);
        metric(0, 3) = metric(3, 0) = -r_rho_2 * a_ * sin2_theta;
        metric(1, 1) = rho2 / Delta;
        metric(2, 2) = rho2;
        metric(3, 3) = (r2 + a2_ * (1. + r_rho_2 * sin2_theta)) * sin2_theta;
        return StatusCode::SUCCESS;
    }
    // [MET-04] formulas/met/metric.py
    T dotProduct3D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x1, T x2, T x3, T y1, T y2,
                   T y3) const override {
        using std::cos, std::sin;
        const T r = position[1], r2 = power2(r), Delta = r2 - 2. * r + a2_, rho2 = r2 + a2_ * power2(cos(position[2])),
                r_rho_2 = 2. * r / rho2, sin2_theta = power2(sin(position[2]));
        return (rho2 / Delta) * x1 * y1 + rho2 * x2 * y2 +
               ((r2 + a2_) * sin2_theta + r_rho_2 * a2_ * sin2_theta * sin2_theta) * x3 * y3;
    }
    // [MET-04] formulas/met/metric.py
    T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1, T y2,
                   T y3) const override {
        using std::cos, std::sin;
        const T r = position[1], r2 = power2(r), Delta = r2 - 2. * r + a2_, rho2 = r2 + a2_ * power2(cos(position[2])),
                r_rho_2 = 2. * r / rho2, sin2_theta = power2(sin(position[2]));
        return (r_rho_2 - 1.) * x0 * y0 - r_rho_2 * a_ * sin2_theta * (x0 * y3 + x3 * y0) + (rho2 / Delta) * x1 * y1 +
               rho2 * x2 * y2 + ((r2 + a2_) * sin2_theta + r_rho_2 * a2_ * sin2_theta * sin2_theta) * x3 * y3;
    }
    // [MET-04] formulas/met/metric.py
    T distanceSquare(const boost::numeric::ublas::bounded_vector<T, 8> &x, const boost::numeric::ublas::bounded_vector<T, 8> &y,
                     bool include_time) const override {
        using std::cos, std::sin;
        const T r = x[1], r2 = r * r, d0 = x[0] - y[0], d3 = phiDifference(x[3] - y[3]);
        const T Delta = r2 - 2. * r + a2_, rho2 = r2 + a2_ * power2(cos(x[2])), r_rho_2 = 2. * r / rho2,
                sin2_theta = power2(sin(x[2]));
        if (include_time) {
            return (r_rho_2 - 1.) * power2(d0) - 2. * r_rho_2 * a_ * sin2_theta * d0 * d3 +
                   (rho2 / Delta) * power2(x[1] - y[1]) + rho2 * power2(x[2] - y[2]) +
                   ((r2 + a2_) * sin2_theta + r_rho_2 * a2_ * power2(sin2_theta)) * power2(d3);
        }
        return (rho2 / Delta) * power2(x[1] - y[1]) + rho2 * power2(x[2] - y[2]) +
               ((r2 + a2_) * sin2_theta + 2. * r * a2_ * power2(sin2_theta) / rho2) * power2(d3);
    }
    // [MET-06] formulas/met/metric.py
    int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::cos, std::sin;
        const T dt_dtau = 1. / y[4], r2 = power2(y[1]), sin2_theta = power2(sin(y[2]));
        const T Delta = r2 - 2. * y[1] + a2_, rho2 = r2 + a2_ * power2(cos(y[2]));
        if (rho2 == 0. || Delta == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        const T r_rho_2 = 2. * y[1] / rho2;
        y[4] = (y[4] - 1. + r_rho_2 * (1. - a_ * sin2_theta * y[7])) * dt_dtau; // 1 + p_t
        y[5] *= rho2 / Delta * dt_dtau;
        y[6] *= rho2 * dt_dtau;
        y[7] = (-r_rho_2 * a_ + (r2 + a2_ * (1. + r_rho_2 * sin2_theta)) * y[7]) * sin2_theta * dt_dtau;
        return StatusCode::SUCCESS;
    }
    // [MET-06] formulas/met/metric.py
    int hamiltonianToLagrangian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::cos, std::sin;
        const bool non_zero_p_phi = (y[7] != 0.);
        if (isPole(y[2]) && non_zero_p_phi) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T pt = y[4] - 1., r2 = power2(y[1]), sin2_theta = power2(sin(y[2]));
        const T Delta = r2 - 2. * y[1] + a2_, rho2 = r2 + a2_ * power2(cos(y[2]));
        if (rho2 == 0. || Delta == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        const T rho_2 = 1. / rho2, r_rho_2 = 2. * y[1] * rho_2;
        y[4] = -Delta / ((Delta + r_rho_2 * (a2_ + r2)) * pt + r_rho_2 * a_ * y[7]);
        y[5] *= Delta * y[4] * rho_2;
        y[6] *= y[4] * rho_2;
        if (non_zero_p_phi) {
            y[7] = (-r_rho_2 * a_ * pt + (1. - r_rho_2) / sin2_theta * y[7]) / Delta * y[4];
        } else {
            y[7] = -r_rho_2 * a_ * pt / Delta * y[4];
        }
        return StatusCode::SUCCESS;
    }
    int fastTrace(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                  const T r_object, const T theta_object, const T phi_object,
                  [[maybe_unused]] const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_time, T absolute_accuracy,
                  [[maybe_unused]] T relative_accuracy, [[maybe_unused]] const InfraContext &infra_context) const override {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::acos, std::cos, std::hypot, std::isfinite, std::sin, std::sqrt;
        const T sin_theta_object = sinTheta(theta_object), cos_theta_object = cosTheta(theta_object),
                sin_phi_object = sin(phi_object), cos_phi_object = cos(phi_object);
        const T sin2_theta_object = power2(sin_theta_object), cos2_theta_object = power2(cos_theta_object);
        const T r2_object = power2(object[1]), r2_observer = power2(r_observer), u_observer = 1. / r_observer,
                u_object = 1. / object[1];
        const T Delta_object = object[1] * (object[1] - 2.) + a2_, rho2_object = r2_object + a2_ * cos2_theta_object;
        const T rho_2_object = 1. / rho2_object;
        const T r_rho_2_object = 2. * object[1] * rho_2_object;
        const T g00_object = -(1. - r_rho_2_object), g03_object = -r_rho_2_object * a_ * sin2_theta_object;
        const T g11_object = rho2_object / Delta_object, g22_object = rho2_object,
                g33_object = (r2_object + a2_) * sin2_theta_object - g03_object * a_ * sin2_theta_object;
        if (abs(cos_theta_observer) < boost::math::tools::root_epsilon<T>() &&
            abs(cos_theta_object) < boost::math::tools::root_epsilon<T>()) {
            return fastTraceEquatorial(r_observer, r2_observer, u_observer, object, u_object, g00_object, g03_object,
                                       g11_object, g22_object, g33_object, alpha, beta, photon, photon_time, absolute_accuracy,
                                       relative_accuracy, infra_context);
        }
        if (isPole(theta_observer) || isPole(theta_object)) {
            return fastTracePolar(r_observer, theta_observer, sin_theta_observer, cos_theta_observer, object, alpha, beta,
                                  photon, photon_time, absolute_accuracy, relative_accuracy, infra_context);
        }
        T iota, sin_iota, cos_iota, theta_observer_object;
        int status;
        rotationAngleOfPerpendicularCoordiante(sin_theta_observer, cos_theta_observer, sin_theta_object, cos_theta_object,
                                               sin_phi_object, cos_phi_object, iota, sin_iota, cos_iota, theta_observer_object);
        const T sin_observer_object =
            hypot(sin_theta_object * sin_phi_object,
                  cos_theta_object * sin_theta_observer - sin_theta_object * cos_phi_object * cos_theta_observer);
        KerrFastTraceParameters<T> fast_trace_parameters(
            this, r_observer, r2_observer, u_observer, u_object, cos_theta_observer, cos_theta_object, theta_observer,
            sin_theta_observer, iota, sin_iota, cos_iota, theta_observer_object, false);
        const T effective_radius =
            object[1] * sin_observer_object + power3(theta_observer_object / boost::math::constants::half_pi<T>());
        auto photonInfo = [&]() {
            photon[0] = fast_trace_parameters.tau_; // not important
            photon[1] = object[1];
            photon[2] = theta_object;
            photon[3] = phi_object;
            if (isPole(theta_object)) {
                photon[4] = -g00_object / fast_trace_parameters.E_;
                photon[7] = (r_rho_2_object * this->a_) / (r2_object + this->a2_);
            } else {
                photon[4] = (power2(g03_object) - g00_object * g33_object) /
                            (fast_trace_parameters.E_ * g33_object + fast_trace_parameters.L_ * g03_object);
                photon[7] = -(g00_object * fast_trace_parameters.L_ + g03_object * fast_trace_parameters.E_) /
                            (g03_object * fast_trace_parameters.L_ + g33_object * fast_trace_parameters.E_);
            }
            photon[6] = -fast_trace_parameters.mu_dir_ *
                        squareRoot(fast_trace_parameters.Q_ * power2(photon[4]) -
                                   cos2_theta_object *
                                       (power2(-r_rho_2_object * a_ +
                                               (a2_ + r2_object + r_rho_2_object * a2_ * sin2_theta_object) * photon[7]) *
                                            sin2_theta_object -
                                        a2_ * power2(r_rho_2_object * (1. - a_ * sin2_theta_object * photon[7]) - 1.))) *
                        rho_2_object;
            photon[5] =
                -fast_trace_parameters.u_dir_ * squareRoot(-(g00_object + g22_object * power2(photon[6]) +
                                                             2. * g03_object * photon[7] + g33_object * power2(photon[7])) /
                                                           g11_object); // solved by normalization
            photon_time = fast_trace_parameters.t_;
            return StatusCode::SUCCESS;
        };
        // const T alpha_coefficient = sin_theta_object * sin_phi_object, beta_coefficient = cos_theta_object *
        // sin_theta_observer - sin_theta_object * cos_phi_object * cos_theta_observer;
        ublas::bounded_vector<T, 2> alpha_beta_initial_value;
        alpha_beta_initial_value[0] = effective_radius * cos_iota;
        alpha_beta_initial_value[1] = effective_radius * sin_iota;
        GaussNewtonSolver<T, 2, KerrFastTraceParameters<T>> alpha_beta_solver(deltaUMuPhi, fast_trace_parameters);
        if ((status = alpha_beta_solver.set(alpha_beta_initial_value)) == StatusCode::SUCCESS &&
            (status = alpha_beta_solver.solve(absolute_accuracy, 512)) == StatusCode::SUCCESS) {
            alpha = alpha_beta_solver.root()[0];
            beta = alpha_beta_solver.root()[1];
            return photonInfo();
        }
        if (fast_trace_parameters.turning_point_branch_ != -1) {
            fast_trace_parameters.turning_point_branch_ ^= 1;
            if ((status = alpha_beta_solver.set(alpha_beta_initial_value)) == StatusCode::SUCCESS &&
                (status = alpha_beta_solver.solve(absolute_accuracy, 512)) == StatusCode::SUCCESS) {
                alpha = alpha_beta_solver.root()[0];
                beta = alpha_beta_solver.root()[1];
                return photonInfo();
            }
        }
        fast_trace_parameters.line_of_sight_axis_ = true;
        fast_trace_parameters.turning_point_branch_ = -1;
        GaussNewtonSolver<T, 2, KerrFastTraceParameters<T>> alpha_beta_line_of_sight_solver(deltaUMuPhi, fast_trace_parameters);
        if ((status = alpha_beta_line_of_sight_solver.set(alpha_beta_initial_value)) == StatusCode::SUCCESS &&
            (status = alpha_beta_line_of_sight_solver.solve(absolute_accuracy, 512)) == StatusCode::SUCCESS) {
            alpha = alpha_beta_line_of_sight_solver.root()[0];
            beta = alpha_beta_line_of_sight_solver.root()[1];
            return photonInfo();
        }
        if (fast_trace_parameters.turning_point_branch_ == -1) {
            return status;
        }
        fast_trace_parameters.turning_point_branch_ ^= 1;
        if ((status = alpha_beta_line_of_sight_solver.set(alpha_beta_initial_value)) == StatusCode::SUCCESS &&
            (status = alpha_beta_line_of_sight_solver.solve(absolute_accuracy, 512)) == StatusCode::SUCCESS) {
            alpha = alpha_beta_line_of_sight_solver.root()[0];
            beta = alpha_beta_line_of_sight_solver.root()[1];
            return photonInfo();
        }
        return status;
    }
    int calcThetaPhi(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                     T alpha, T beta, const boost::numeric::ublas::vector<T> &u, T theta_0[], T theta_1[], T phi_0[],
                     T phi_1[]) const {
        namespace ublas = boost::numeric::ublas;
        using std::atan2, std::isfinite, std::sqrt;
        // The photon in the observer's frame has the tetrad velocity: [1, r / R, beta / R, -alpha / R], where R = sqrt(r^2
        // + alpha^2 + beta^2).
        std::size_t N = u.size();
        ublas::bounded_vector<T, 8> photon;
        T photon_time;
        if (int status = this->initializePhoton(photon, photon_time, alpha, beta, r_observer, power2(r_observer),
                                                theta_observer, sin_theta_observer);
            status != StatusCode::SUCCESS) {
            return status;
        }
        const T e_1 = 1. / energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T l = angularMomentum(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN) * e_1, l2 = power2(l);
        const T q2 = carterConstant(photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN) * power2(e_1);
        const T u_obs = 1. / r_observer;
        const T mu_obs = cos_theta_observer;
        // U=1+[a^2−q^2−l^2]u^2+2[(a−l)^2+q^2]u^3−a^2q^2u^4
        ublas::vector<T> I_u_0(N), I_u_1(N);
        I_u_1 = ublas::zero_vector<T>(N);
        ublas::vector<T> int_u_plus_0(N), int_u_plus_1(N);
        ublas::vector<T> int_u_minus_0(N), int_u_minus_1(N);
        ublas::vector<T> int_u_2_0(N), int_u_2_1(N);
        // uIntegral also returns the u^4 integrals; calcThetaPhi does not use them.
        ublas::vector<T> int_u_4_0(N), int_u_4_1(N);
        for (size_t i = 0; i < N; ++i) {
            if (int status = uIntegral(a_, a2_, u_plus_1_, u_minus_1_, u_plus_, u_minus_, l, l2, q2, r_observer, u_obs, u[i],
                                       I_u_0[i], I_u_1[i], int_u_plus_0[i], int_u_plus_1[i], int_u_minus_0[i], int_u_minus_1[i],
                                       int_u_2_0[i], int_u_2_1[i], int_u_4_0[i], int_u_4_1[i]);
                status != StatusCode::SUCCESS) {
                break;
            }
        }
        // M = q^2 + (a^2-q^2-l^2)*mu^2-a^2*mu^4
        T M_minus_plus[2];
        T delta_M, delta_M_plus;
        if (int root_num = polySolveQuadratic(-a2_, (a_ + l) * (a_ - l) - q2, q2, M_minus_plus); root_num == 0) {
            return StatusCode::FAILURE;
        }
        delta_M = sqrt(power2((a_ + l) * (a_ - l) - q2) + 4. * a2_ * q2) / a2_;
        if (M_minus_plus[1] > 1.) {
            M_minus_plus[1] = 1.;
            delta_M_plus = 0.;
        } else if (M_minus_plus[1] > 0.9) {
            delta_M_plus = 2. * l2 / (a2_ + l2 + q2 + sqrt(power2(a2_ + l2 + q2) - 4. * a2_ * l2));
        } else {
            delta_M_plus = 1. - M_minus_plus[1];
        }
        T mu_plus, mu_minus;
        T A, k, n;
        T I_mu_0, I_mu_full_turn;
        T I_t_mu_0, I_t_mu_full_turn;
        T I_phi_mu_0, I_phi_mu_full_turn;
        // Here the first turning point is determined by `beta` of the observer.
        int alpha_1, alpha_2;
        mu0Integral(a_, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, sign(beta), mu_obs, mu_plus, mu_minus, A,
                    k, n, alpha_1, I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn, I_phi_mu_0, I_phi_mu_full_turn);
        T mu_f_0, mu_f_1, sin_theta_0, sin_theta_1, t_mu, phi_mu_0, phi_mu_1;
        for (size_t i = 0; i < N; ++i) {
            if (int status = muFIntegral(a_, a2_, l, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, mu_plus,
                                         mu_minus, I_u_0[i], I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn, I_phi_mu_0,
                                         I_phi_mu_full_turn, A, k, n, alpha_1, alpha_2, mu_f_0, sin_theta_0, t_mu, phi_mu_0);
                status != StatusCode::SUCCESS) {
                return status;
            }
            theta_0[i] = atan2(sin_theta_0, mu_f_0);
            const T phi_u_0 = u_r_ * ((l * u_plus_1_ + 2. * (a_ - l)) * int_u_plus_0[i] -
                                      (l * u_minus_1_ + 2. * (a_ - l)) * int_u_minus_0[i]);
            phi_0[i] = phi_u_0 + phi_mu_0;
            if (!isfinite(phi_0[i])) {
                return StatusCode::FAILURE;
            }
        }
        for (size_t i = 0; i < N; ++i) {
            if (I_u_1[i] == 0.) {
                continue;
            }
            if (int status = muFIntegral(a_, a2_, l, q2, M_minus_plus[1], M_minus_plus[0], delta_M, delta_M_plus, mu_plus,
                                         mu_minus, I_u_1[i], I_mu_0, I_mu_full_turn, I_t_mu_0, I_t_mu_full_turn, I_phi_mu_0,
                                         I_phi_mu_full_turn, A, k, n, alpha_1, alpha_2, mu_f_1, sin_theta_1, t_mu, phi_mu_1);
                status != StatusCode::SUCCESS) {
                return status;
            }
            theta_1[i] = atan2(sin_theta_1, mu_f_1);
            const T phi_u_1 = u_r_ * ((l * u_plus_1_ + 2. * (a_ - l)) * int_u_plus_1[i] -
                                      (l * u_minus_1_ + 2. * (a_ - l)) * int_u_minus_1[i]);
            phi_1[i] = phi_u_1 + phi_mu_1;
            if (!isfinite(phi_1[i])) {
                return StatusCode::FAILURE;
            }
        }
        return StatusCode::SUCCESS;
    }
    int fastShadow(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                   const T alpha, const T beta, const T r_min) const override {
        return StatusCode::NOT_IMPLEMENTED;
        // boost::numeric::ublas::bounded_vector<T, 8> photon;
        // T photon_time;
        // if (int status = this->InitializePhoton(photon, photon_time, alpha, beta, r_observer, power2(r_observer),
        //                                         theta_observer, sin_theta_observer);
        //     status != StatusCode::SUCCESS)
        //     return status;
        // const T E = Energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN), E_1 = 1. / E;
        // const T L = AngularMomentum(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN), l = L * E_1, l2 = power2(l);
        // const T Q = CarterConstant(photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN), q2 = Q * power2(E_1);
        // const T c = (a_ + l) * (a_ - l) - q2, d = 2. * (power2(a_ - l) + q2), e = -a2_ * q2;
        // T u_roots[4];
        // if (abs(e) < absolute_accuracy) {
        //     // U=1+[a^2−l^2]u^2+2(a−l)^2u^3
        //     // This means the observer and the object are on the equatorial plane.
        //     if (a_ == l) // U=1.
        //         return 0;
        //     const T d_1 = 1. / d, sqrt_d_1 = boost::math::constants::half_root_two<T>() / abs(a_ - l);
        //     if (int root_num = polySolveCubic(c * d_1, T{0.}, d_1, u_roots); root_num == 1) {
        //         return 0;
        //     }
        //     if (u_roots[1] >= 1.) { // photon falls into the BH
        //         return 0;
        //     }
        //     return 1;
        // }
        // const T e_1 = 1. / e, sqrt_e = sqrt(abs(e)), sqrt_e_1 = 1. / sqrt_e;
        // const T c_sqrt_e = c * sqrt_e_1, d_e = d * e_1;
        // if (int root_num = polySolveQuartic(d_e, c * e_1, T{0.}, e_1, u_roots); root_num == 0) { // q2 < 0., e > 0.
        //     return 0;
        // } else if (root_num == 2) {
        //     const T f = e_1 / (u_roots[0] * u_roots[1]), g = (1. / u_roots[0] + 1. / u_roots[1]) * f; // 1. /
        //     (−a^2*q^2*u_1*u_4) if (q2 < 0.) {
        //         // root[0] < root[1] < 0.
        //         return 0;
        //     }
        //     if (u_roots[1] >= 1.) { // photon falls into the BH
        //         return 0;
        //     }
        //     return 1;
        // }
        // // root_num == 4
        // if (u_roots[1] >= 1.) { // photon falls into the BH
        //     return 0;
        // }
        // return 1;
    }
    // [ORB-02] formulas/orb/orbit.py
    T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const override {
        using std::cos, std::sin;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (time == TimeSystem::T) {
                return (1. - 2. * y[1] / (power2(y[1]) + a2_ * power2(cos(y[2]))) * (1. - a_ * power2(sin(y[2])) * y[7])) /
                       y[4];
            }
            // time == TimeSystem::TAU
            return y[4] - 2. * y[1] / (power2(y[1]) + a2_ * power2(cos(y[2]))) * (y[4] - a_ * power2(sin(y[2])) * y[7]);
        } // dynamics == DynamicalSystem::HAMILTONIAN
        return 1. - y[4];
    }
    // [ORB-03] formulas/orb/orbit.py
    T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                      DynamicalSystem dynamics) const override {
        using std::cos, std::sin;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            const T r2 = power2(y[1]), sin2_theta = power2(sin(y[2]));
            const T r_rho_2 = 2. * y[1] / (r2 + a2_ * power2(cos(y[2])));
            if (time == TimeSystem::T) {
                return (-r_rho_2 * a_ + (a2_ + r2 + r_rho_2 * a2_ * sin2_theta) * y[7]) * sin2_theta / y[4];
            }
            // time == TimeSystem::TAU
            return (-r_rho_2 * a_ * y[4] + (a2_ + r2 + r_rho_2 * a2_ * sin2_theta) * y[7]) * sin2_theta;
        } // dynamics == DynamicalSystem::HAMILTONIAN
        return y[7];
    }
    // [ORB-04] formulas/orb/orbit.py
    T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, const T mu2, TimeSystem time,
                     DynamicalSystem dynamics) const override {
        using std::cos, std::sin;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            const T r2 = power2(y[1]), sin2_theta = power2(sin(y[2])), cos2_theta = power2(cos(y[2]));
            const T rho2 = r2 + a2_ * cos2_theta;
            const T r_rho_2 = 2. * y[1] / rho2;
            if (time == TimeSystem::T) {
                return mu2 * cos2_theta * a2_ +
                       (power2(rho2 * y[6]) +
                        cos2_theta * (power2(-r_rho_2 * a_ + (a2_ + r2 + r_rho_2 * a2_ * sin2_theta) * y[7]) * sin2_theta -
                                      a2_ * power2(r_rho_2 * (1. - a_ * sin2_theta * y[7]) - 1.))) /
                           power2(y[4]);
            }
            // time == TimeSystem::TAU
            return mu2 * cos2_theta * a2_ + power2(rho2 * y[6]) +
                   cos2_theta * (power2(-r_rho_2 * a_ * y[4] + (a2_ + r2 + r_rho_2 * a2_ * sin2_theta) * y[7]) * sin2_theta -
                                 a2_ * power2(r_rho_2 * (y[4] - a_ * sin2_theta * y[7]) - y[4]));
        } // dynamics == DynamicalSystem::HAMILTONIAN
        return power2(y[6]) + power2(cos(y[2])) * (a2_ * (mu2 - power2(1. - y[4])) + power2(y[7] / sinTheta(y[2])));
    }
    // [ORB-05] formulas/orb/orbit.py
    int energyAxialAngularMomentumToVelocity(boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, T E,
                                             T L_z) const {
        using std::cos, std::sin;
        const T r = y[1], r2 = power2(r), sin2_theta = power2(sin(y[2]));
        const T rho2 = r2 + a2_ * power2(cos(y[2]));
        const T Delta = r2 - 2. * r + a2_;
        if (time == TimeSystem::T) {
            y[4] = rho2 / ((power2(r2 + a2_) * E - 2. * r * a_ * L_z) / Delta - a2_ * E * sin2_theta);
            y[7] = (a_ / Delta * (2. * r * E - a_ * L_z) + L_z / sin2_theta) / rho2 * y[4];
        } else {
            y[4] = ((power2(r2 + a2_) * E - 2. * r * a_ * L_z) / Delta - a2_ * E * sin2_theta) / rho2;
            y[7] = (a_ / Delta * (2. * r * E - a_ * L_z) + L_z / sin2_theta) / rho2;
        }
        return StatusCode::SUCCESS;
    }
    // [ORB-01] formulas/orb/orbit.py
    int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::cos, std::isfinite, std::sin, std::sqrt;
        const T r = y[1], r2 = power2(r), a2_r2 = a2_ + r2;
        const T sin2_theta = power2(sin(y[2])), sin4_theta = power2(sin2_theta);
        const T rho2 = r2 + a2_ * power2(cos(y[2]));
        const T r_rho_2 = 2. * r / rho2;
        // y[7] += 2. * a_ * r / (power2(a2_r2) - a2_ * Delta * sin2_theta);
        y[4] = sqrt(1. - r_rho_2 + 2. * r_rho_2 * a_ * sin2_theta * y[7] -
                    (rho2 / (r2 - 2. * r + a2_) * power2(y[5]) + rho2 * power2(y[6]) +
                     (a2_r2 * sin2_theta + r_rho_2 * a2_ * sin4_theta) * power2(y[7])));
        return isfinite(y[4]) ? StatusCode::SUCCESS : StatusCode::DOMAIN_ERROR;
    }
    // [MET-07] formulas/met/metric.py; [ORB-06] formulas/orb/orbit.py
    int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const override {
        using std::cos, std::isfinite, std::sin, std::sqrt;
        if (frequency <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T r = y[1], r2 = r * r;
        const T sin2_theta = power2(sin(y[2]));
        const T rho2 = r2 + a2_ * power2(cos(y[2]));
        const T r_rho_2 = 2. * r / rho2;
        const T a = rho2 / (r2 - 2. * r + a2_) * y[5] * y[5] + rho2 * y[6] * y[6] +
                    (a2_ + r2 + r_rho_2 * a2_ * sin2_theta) * sin2_theta * y[7] * y[7];
        const T b = -2. * r_rho_2 * a_ * sin2_theta * y[7];
        const T c = r_rho_2 - 1.;
        const T coefficient = 0.5 / a * (-b + sqrt(b * b - 4. * a * c));
        if (!isfinite(coefficient)) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = frequency;
        y[5] *= coefficient;
        y[6] *= coefficient;
        y[7] *= coefficient;
        return StatusCode::SUCCESS;
    }
    // [ORB-16] formulas/met/kerr.py
    int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                             TimeSystem time, DynamicalSystem dynamics,
                             MotionMode motion = MotionMode::GEODESIC) const override {
        using std::cos, std::sin;
        if (time == TimeSystem::T) {
            if (dynamics == DynamicalSystem::LAGRANGIAN) {
                if (motion == MotionMode::GEODESIC) {
                    system = [a = this->a_, a2 = this->a2_,
                              a4 = this->a4_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                              boost::numeric::ublas::bounded_vector<T, 8> &dydt, [[maybe_unused]] T t) {
                        dydt[0] = y[4]; // d\tau/dt
                        dydt[1] = y[5]; // dr/dt
                        dydt[2] = y[6]; // d\theta/dt
                        dydt[3] = y[7]; // d\phi/dt
                        const T r = y[1], r2 = power2(r), r4 = power2(r2), a2_r2 = a2 + r2;
                        const T sin_theta = sinTheta(y[2]), sin2_theta = power2(sin_theta), sin4_theta = power2(sin2_theta),
                                cos_theta = cosTheta(y[2]), cos2_theta = power2(cos_theta),
                                sin_theta_cos_theta = sin_theta * cos_theta, cot_theta = cos_theta / sin_theta;
                        const T Delta = r2 - 2. * r + a2, Delta_1 = 1. / Delta;
                        const T rho2 = r2 + a2 * cos2_theta, rho_2 = 1. / rho2, rho4 = power2(rho2), rho_4 = power2(rho_2),
                                rho_6 = rho_2 * rho_4, r2_a2_cos2_theta = r2 - a2 * cos2_theta;
                        const T dydt4 =
                            2. * rho_4 *
                            (Delta_1 * a2_r2 * r2_a2_cos2_theta * y[5] -
                             2. * a2 * r * sin_theta_cos_theta * y[6] * (1. - a * sin2_theta * y[7]) -
                             Delta_1 * a * (2. * r4 + r2 * rho2 + a2 * r2_a2_cos2_theta) * sin2_theta * y[5] * y[7]);
                        // d^2\tau/dt^2=-(d\tau/dt)^3*(d^2t/d\tau^2)
                        dydt[4] = dydt4 * y[4];
                        // d^2r/dt^2=(d^2r/d\tau^2)*(d\tau/dt)^2+(dr/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                        dydt[5] = (-Delta * r2_a2_cos2_theta * power2(1. - a * sin2_theta * y[7]) -
                                   (r * (a2 * sin2_theta - r) + a2 * cos2_theta) * Delta_1 * rho4 * power2(y[5]) +
                                   2. * a2 * sin_theta_cos_theta * rho4 * y[5] * y[6] + r * Delta * rho4 * power2(y[6]) +
                                   Delta * sin2_theta * r * rho4 * power2(y[7])) *
                                      rho_6 +
                                  dydt4 * y[5];
                        // d^2\theta/dt^2=(d^2\theta/d\tau^2)*(d\tau/dt)^2+(d\theta/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                        dydt[6] =
                            (2. * a2 * r * sin_theta_cos_theta -
                             a2 * sin_theta_cos_theta * rho4 * (Delta_1 * power2(y[5]) - power2(y[6])) -
                             2. * r * rho4 * y[5] * y[6] - 4. * a * r * sin_theta_cos_theta * a2_r2 * y[7] +
                             sin_theta_cos_theta * (2. * a4 * r * sin4_theta + 4. * a2 * r * sin2_theta * rho2 + a2_r2 * rho4) *
                                 power2(y[7])) *
                                rho_6 +
                            dydt4 * y[6];
                        // d^2\phi/dt^2=(d^2\phi/d\tau^2)*(d\tau/dt)^2+(d\phi/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                        dydt[7] =
                            (-2. * a * r2_a2_cos2_theta * Delta_1 * y[5] + 4. * a * r * cot_theta * y[6] -
                             2. * Delta_1 * (r * rho4 - 2. * r2 * rho2 - r2_a2_cos2_theta * a2 * sin2_theta) * y[5] * y[7] -
                             2. * cot_theta * (rho4 + 2. * a2 * r * sin2_theta) * y[6] * y[7]) *
                                rho_4 +
                            dydt4 * y[7];
                    };
                    return StatusCode::SUCCESS;
                } else if (motion == MotionMode::CIRCULAR) {
                    system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                boost::numeric::ublas::bounded_vector<T, 8> &dydt, [[maybe_unused]] T t) {
                        dydt[0] = y[4]; // d\tau/dt
                        dydt[1] = 0.;   // dr/dt
                        dydt[2] = 0.;   // d\theta/dt
                        dydt[3] = y[7]; // d\phi/dt
                        dydt[4] = 0.;
                        dydt[5] = 0.;
                        dydt[6] = 0.;
                        dydt[7] = 0.;
                    };
                    return StatusCode::SUCCESS;
                } else if (motion == MotionMode::CONICAL) {
                    system = [a = this->a_, a2 = this->a2_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                                            boost::numeric::ublas::bounded_vector<T, 8> &dydt,
                                                            [[maybe_unused]] T t) {
                        dydt[0] = y[4]; // d\tau/dt
                        dydt[1] = y[5]; // dr/dt
                        dydt[2] = 0.;   // d\theta/dt = 0.
                        dydt[3] = y[7]; // d\phi/dt
                        const T r = y[1], r2 = power2(r);
                        const T sin2_theta = power2(sin(y[2]));
                        const T Delta_1 = 1. / (r2 - 2. * r + a2);
                        const T rho2 = r2 + a2 * power2(cos(y[2])), rho_2 = 1. / rho2;
                        const T r_rho_2 = 2. * y[1] * rho_2;
                        const T g00 = -(1. - r_rho_2), g11 = rho2 * Delta_1, g03 = -r_rho_2 * a * sin2_theta,
                                g33 = (r2 + a2 - g03 * a) * sin2_theta;
                        const T L_1 = y[4] / (g03 + g33 * y[7]), L_2 = power2(L_1);
                        const T A = g33 * (g33 * L_2 + 1.), A_1 = 1. / A, B = 2. * g03 * (g33 * L_2 + 1.),
                                C = g00 + g11 * power2(y[5]) + power2(g03) * L_2;
                        const T dg00_dr = (2. - 4. * r2 * rho_2) * rho_2, dg11_dr = 2. * (r - g11 * (r - 1.)) * Delta_1,
                                dg03_dr = -dg00_dr * a * sin2_theta, dg33_dr = 2. * r * sin2_theta - dg03_dr * a * sin2_theta;
                        const T dA_dr = dg33_dr * (2. * g33 * L_2 + 1.),
                                dB_dr = 2. * (dg03_dr * (g33 * L_2 + 1.) + g03 * dg33_dr * L_2),
                                dC_dr = dg00_dr + dg11_dr * power2(y[5]) + 2. * g03 * dg03_dr * L_2;
                        // d^2r/dt^2 = 0.
                        dydt[5] = 0.;
                        // d^2\theta/dt^2 = 0.
                        dydt[6] = 0.;
                        // d^2\phi/dt^2 = d(d\phi/dt)/dr * dr/dt
                        dydt[7] =
                            y[5] * A_1 *
                            (-y[7] * dA_dr + 0.5 * (-dB_dr + (B * dB_dr - 2. * (A * dC_dr + C * dA_dr)) / (2. * A * y[7] + B)));
                        // d^2\tau/dt^2 = d^2\tau/dtdr * dr/dt = d((g03 + g33 * d\phi/dt) / L)/dr * dr/dt
                        dydt[4] = (y[5] * (dg03_dr + dg33_dr * y[7]) + g33 * dydt[7]) * L_1;
                    };
                    return StatusCode::SUCCESS;
                }
            } else if (dynamics == DynamicalSystem::HAMILTONIAN && motion == MotionMode::GEODESIC) {
                system = [a = this->a_, a2 = this->a2_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                                        boost::numeric::ublas::bounded_vector<T, 8> &dydt,
                                                        [[maybe_unused]] T t) {
                    const T r = y[1], r2 = y[1] * y[1], a2_r2 = a2 + r2, pr2 = y[5] * y[5], ptheta2 = y[6] * y[6];
                    const T E = 1. - y[4], E2 = E * E, delta_E2 = (2. - y[4]) * y[4], L2 = y[7] * y[7];
                    const T sin_theta = sinTheta(y[2]), sin2_theta = sin_theta * sin_theta, sin_2_theta = 1. / sin2_theta,
                            sin_4_theta = sin_2_theta * sin_2_theta, cos_theta = cosTheta(y[2]),
                            cos2_theta = cos_theta * cos_theta;
                    const T Delta = a2_r2 - 2. * r, Delta_1 = 1. / Delta, Delta_2 = Delta_1 * Delta_1;
                    const T rho2 = r2 + a2 * cos2_theta, rho_2 = 1. / rho2, rho_4 = rho_2 * rho_2;
                    const T Q = ptheta2 + cos2_theta * (a2 * delta_E2 + L2 * sin_2_theta);
                    const T R =
                        -a2_r2 * r2 * delta_E2 + E2 * 2. * r * a2 + 2. * r * r2 - Delta * Q - (r2 - 2. * r) * L2 -
                        4. * r * a * E * y[7]; // R =power2(E * a2_r2 - a * y[7]) - Delta * (r2 +power2(y[7] - a * E) + Q);
                    //[\tau,r,\theta>\pi/2?\theta-\pi:\theta,\phi,1+p_t,p_r,p_\theta,p_\phi]
                    dydt[0] =
                        rho2 * Delta / (a2_r2 * (E * a2_r2 - a * y[7]) + a * Delta * (y[7] - a * E * sin2_theta)); // d\tau/dt
                    dydt[1] = Delta * rho_2 * y[5] * dydt[0];                                                      // dr/dt
                    dydt[2] = rho_2 * y[6] * dydt[0];                                                              // d\theta/dt
                    dydt[3] = (2. * E * a * r - y[7] * (a2 - Delta * (1. + cos2_theta * sin_2_theta))) * Delta_1 * rho_2 *
                              dydt[0]; // d\phi/dt
                    dydt[4] = 0.;
                    dydt[5] =
                        ((a2 * cos2_theta + r * a2 * sin2_theta - r2) * pr2 +
                         ((-2. * delta_E2 * r2 - a2 * delta_E2 + 3. * r - L2 - Q) * r + a2 * E2 + L2 - 2. * a * E * y[7] + Q) *
                             rho2 * Delta_1 -
                         ((r - 1.) * rho2 + Delta * r) * R * Delta_2) *
                        rho_4 * dydt[0];
                    dydt[6] = (-(Delta * pr2 - R * Delta_1) * a2 * rho_2 + a2 * delta_E2 + L2 * sin_2_theta +
                               cos2_theta * sin_4_theta * L2) *
                              sin_theta * cos_theta * rho_2 * dydt[0];
                    dydt[7] = 0.;
                };
                return StatusCode::SUCCESS;
            }
        } else if (time == TimeSystem::TAU) {
            if (dynamics == DynamicalSystem::LAGRANGIAN) {
                system = [a = this->a_, a2 = this->a2_, a4 = this->a4_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                                                        boost::numeric::ublas::bounded_vector<T, 8> &dydt,
                                                                        [[maybe_unused]] T t) {
                    dydt[0] = y[4]; // dt/d\tau
                    dydt[1] = y[5]; // dr/d\tau
                    dydt[2] = y[6]; // d\theta/d\tau
                    dydt[3] = y[7]; // d\phi/d\tau
                    const T r = y[1], r2 = power2(r), a2_r2 = a2 + r2;
                    const T sin_theta = sinTheta(y[2]), sin2_theta = power2(sin_theta), sin4_theta = power2(sin2_theta),
                            cos_theta = cosTheta(y[2]), cos2_theta = power2(cos_theta),
                            sin_theta_cos_theta = sin_theta * cos_theta, cot_theta = cos_theta / sin_theta;
                    const T Delta = r2 - 2. * r + a2, Delta_1 = 1. / Delta;
                    const T rho2 = r2 + a2 * cos2_theta, rho_2 = 1. / rho2, rho4 = power2(rho2), rho_4 = power2(rho_2),
                            rho_6 = rho_2 * rho_4, r2_a2_cos2_theta = r2 - a2 * cos2_theta;
                    dydt[4] = -2. * rho_4 *
                              (Delta_1 * a2_r2 * r2_a2_cos2_theta * y[5] * (y[4] - a * sin2_theta * y[7]) -
                               2. * a2 * r * sin_theta_cos_theta * y[6] * (y[4] - a * sin2_theta * y[7]) -
                               2. * Delta_1 * r2 * rho2 * a * sin2_theta * y[5] * y[7]);
                    // d^2r/dt^2=(d^2r/d\tau^2)*(d\tau/dt)^2+(dr/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                    dydt[5] = (-Delta * r2_a2_cos2_theta * power2(y[4] - a * sin2_theta * y[7]) -
                               (r * (a2 * sin2_theta - r) + a2 * cos2_theta) * Delta_1 * rho4 * power2(y[5]) +
                               2. * a2 * sin_theta_cos_theta * rho4 * y[5] * y[6] + r * Delta * rho4 * power2(y[6]) +
                               Delta * sin2_theta * r * rho4 * power2(y[7])) *
                              rho_6;
                    // d^2\theta/dt^2=(d^2\theta/d\tau^2)*(d\tau/dt)^2+(d\theta/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                    dydt[6] = (2. * a2 * r * sin_theta_cos_theta * power2(y[4]) -
                               a2 * sin_theta_cos_theta * rho4 * (Delta_1 * power2(y[5]) - power2(y[6])) -
                               2. * r * rho4 * y[5] * y[6] - 4. * a * r * sin_theta_cos_theta * a2_r2 * y[4] * y[7] +
                               sin_theta_cos_theta *
                                   (2. * a4 * r * sin4_theta + 4. * a2 * r * sin2_theta * rho2 + a2_r2 * rho4) * power2(y[7])) *
                              rho_6;
                    // d^2\phi/dt^2=(d^2\phi/d\tau^2)*(d\tau/dt)^2+(d\phi/dt)*(d^2\tau/dt^2)*(dt/d\tau)
                    dydt[7] = (-2. * a * r2_a2_cos2_theta * Delta_1 * y[4] * y[5] + 4. * a * r * cot_theta * y[4] * y[6] -
                               2. * Delta_1 * (r * rho4 - 2. * r2 * rho2 - r2_a2_cos2_theta * a2 * sin2_theta) * y[5] * y[7] -
                               2. * cot_theta * (rho4 + 2. * a2 * r * sin2_theta) * y[6] * y[7]) *
                              rho_4;
                };
                return StatusCode::SUCCESS;
            } else if (dynamics == DynamicalSystem::HAMILTONIAN) {
                system = [a = this->a_, a2 = this->a2_](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                                        boost::numeric::ublas::bounded_vector<T, 8> &dydt,
                                                        [[maybe_unused]] T t) {
                    const T r = y[1], r2 = power2(y[1]), a2_r2 = a2 + r2, pr2 = power2(y[5]), ptheta2 = power2(y[6]);
                    const T E = 1. - y[4], E2 = power2(E), delta_E2 = (2. - y[4]) * y[4], L2 = power2(y[7]);
                    const T sin_theta = sinTheta(y[2]), sin2_theta = power2(sin_theta), sin_2_theta = 1. / sin2_theta,
                            sin_4_theta = power2(sin_2_theta), cos_theta = cosTheta(y[2]), cos2_theta = power2(cos_theta);
                    const T Delta = a2_r2 - 2. * r, Delta_1 = 1. / Delta, Delta_2 = power2(Delta_1);
                    const T rho2 = r2 + a2 * cos2_theta, rho_2 = 1. / rho2, rho_4 = power2(rho_2);
                    const T Q = ptheta2 + cos2_theta * (a2 * delta_E2 + L2 * sin_2_theta);
                    const T R =
                        -a2_r2 * r2 * delta_E2 + E2 * 2. * r * a2 + 2. * r * r2 - Delta * Q - (r2 - 2. * r) * L2 -
                        4. * r * a * E * y[7]; // R =power2(E * a2_r2 - a * y[7]) - Delta * (r2 +power2(y[7] - a * E) + Q);
                    //[t,r,\theta>\pi/2?\theta-\pi:\theta,\phi,1+p_t,p_r,p_\theta,p_\phi]
                    dydt[0] = (a2_r2 * (E * a2_r2 - a * y[7]) * Delta_1 + a * (y[7] - a * E * sin2_theta)) * rho_2; // dt/d\tau
                    dydt[1] = Delta * rho_2 * y[5];                                                                 // dr/d\tau
                    dydt[2] = rho_2 * y[6]; // d\theta/d\tau
                    dydt[3] = (2. * E * a * r - y[7] * (a2 - Delta * (1. + cos2_theta * sin_2_theta))) * Delta_1 *
                              rho_2; // d\phi/d\tau
                    dydt[4] = 0.;
                    dydt[5] =
                        ((a2 * cos2_theta + r * a2 * sin2_theta - r2) * pr2 +
                         ((-2. * delta_E2 * r2 - a2 * delta_E2 + 3. * r - L2 - Q) * r + a2 * E2 + L2 - 2. * a * E * y[7] + Q) *
                             rho2 * Delta_1 -
                         ((r - 1.) * rho2 + Delta * r) * R * Delta_2) *
                        rho_4;
                    dydt[6] = (-(Delta * pr2 - R * Delta_1) * a2 * rho_2 + a2 * delta_E2 + L2 * sin_2_theta +
                               cos2_theta * sin_4_theta * L2) *
                              sin_theta * cos_theta * rho_2;
                    dydt[7] = 0.;
                };
                return StatusCode::SUCCESS;
            }
        }
        throw std::logic_error("Kerr::getIntegrationSystem() invaild");
    }
    // [ORB-17] formulas/met/kerr.py
    T innermostStableCircularOrbitRadius(bool prograde) const override {
        using std::cbrt, std::sqrt;
        const T Z1 = 1. + cbrt(1. - a2_) * (cbrt(1. + a_) + cbrt(1. - a_));
        const T Z2 = sqrt(3. * a2_ + power2(Z1));
        if (prograde) {
            return 3. + Z2 - sqrt((3. - Z1) * (3. + Z1 + 2. * Z2));
        }
        return 3. + Z2 + sqrt((3. - Z1) * (3. + Z1 + 2. * Z2));
    }
};

template <typename T>
struct KerrFastTraceParameters {
    const Kerr<T> *const kerr_;
    const T r_, r2_;
    const T u_obs_, u_obj_;
    const T mu_obs_, mu_obj_;
    const T theta_obs_, sin_theta_obs_;
    const T iota_, sin_iota_, cos_iota_;
    const T theta_obs_obj_;
    bool line_of_sight_axis_;
    T E_, L_, Q_; // NOLINT
    T t_, tau_;
    int u_dir_, mu_dir_;
    int turning_point_branch_;
    /// Hamiltonian endpoint of the last successful photonAtMinoTime call.
    boost::numeric::ublas::bounded_vector<T, 8> photon_hit_;
    bool photon_hit_valid_ = false;
    KerrFastTraceParameters(const Kerr<T> *kerr, T r, T r2, T u_obs, T u_obj, T mu_obs, T mu_obj, T theta_obs, T sin_theta_obs,
                            T iota, T sin_iota, T cos_iota, T theta_obs_obj, bool line_of_sight_axis)
        : kerr_(kerr), r_(r), r2_(r2), u_obs_(u_obs), u_obj_(u_obj), mu_obs_(mu_obs), mu_obj_(mu_obj), theta_obs_(theta_obs),
          sin_theta_obs_(sin_theta_obs), iota_(iota), sin_iota_(sin_iota), cos_iota_(cos_iota), theta_obs_obj_(theta_obs_obj),
          line_of_sight_axis_(line_of_sight_axis), turning_point_branch_(-1) {}
};
} // namespace sbody
