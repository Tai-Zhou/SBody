/**
 * @file
 * @brief Kerr geodesics, conserved quantities and photon tracing using Mino time.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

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
#include "math/solver/system/dogleg.hpp"
#include "math/solver/system/gauss_newton.hpp"
#include "math/special_functions.hpp"
#include "metric/metric.hpp"
#include "metric/schwarzschild.hpp"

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
                           boost::numeric::ublas::bounded_vector<T, 2> &delta_u_mu_phi,
                           boost::numeric::ublas::bounded_matrix<T, 2, 2> *, KerrFastTraceParameters<T> &params) {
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
        params.E_ = params.kerr_->energy(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T E_1 = 1. / params.E_;
        params.L_ = params.kerr_->angularMomentum(photon, TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T l = params.L_ * E_1, l2 = power2(l);
        params.Q_ = params.kerr_->carterConstant(photon, 0., TimeSystem::T, DynamicalSystem::LAGRANGIAN);
        const T q2 = params.Q_ * power2(E_1);
        T I_u_0, I_u_1 = 0., I_u_plus_0, I_u_plus_1, I_u_minus_0, I_u_minus_1, I_u_2_0, I_u_2_1, I_u_4_0, I_u_4_1;
        if (status = uIntegral(a, a2, params.kerr_->u_plus_1_, params.kerr_->u_minus_1_, params.kerr_->u_plus_,
                               params.kerr_->u_minus_, l, l2, q2, params.u_obs_, params.u_obj_, I_u_0, I_u_1, I_u_plus_0,
                               I_u_plus_1, I_u_minus_0, I_u_minus_1, I_u_2_0, I_u_2_1, I_u_4_0, I_u_4_1);
            status == StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE) {
            // photon failed to hit the r_obj surface, the impact params need to be smaller
            delta_u_mu_phi[0] = std::min(T{0.99999999}, I_u_0 - boost::math::tools::root_epsilon<T>());
            return StatusCode::SCALING_REQUIRED;
        } else if (status != StatusCode::SUCCESS) {
            return status;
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
            // I_u_4 (p5=-4) enters photon_emission_time, the emission coordinate time used for GR-delay matching.
            params.tau_ = -t_mu - I_u_4_0;
            params.t_ = params.tau_ - 2. * I_u_2_0 -
                        2. * params.kerr_->u_r_ *
                            ((a * (a - l) + power2(params.kerr_->u_plus_1_)) * I_u_plus_0 -
                             (a * (a - l) + power2(params.kerr_->u_minus_1_)) * I_u_minus_0);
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
                delta_u_mu_phi[1] = wrapToPi(phi_f - params.iota_);
            } else {
                rotateSphericalAxisWithIota(params.sin_theta_obs_, params.mu_obs_, params.sin_iota_, params.cos_iota_,
                                            sin_theta_0, mu_f_0, -sin(phi_0), cos(phi_0), theta_f, sin_theta_f, cos_theta_f,
                                            phi_f, sin_phi_f, cos_phi_f);
                delta_u_mu_phi[0] = cos_theta_f;
                delta_u_mu_phi[1] = wrapToPi(phi_f - params.theta_obs_obj_);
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
            delta_phi_1 = wrapToPi(phi_f - params.iota_);
        } else {
            rotateSphericalAxisWithIota(params.sin_theta_obs_, params.mu_obs_, params.sin_iota_, params.cos_iota_, sin_theta_1,
                                        mu_f_1, -sin(phi_1), cos(phi_1), theta_f, sin_theta_f, cos_theta_f, phi_f, sin_phi_f,
                                        cos_phi_f);
            delta_theta_1 = cos_theta_f;
            delta_phi_1 = wrapToPi(phi_f - params.theta_obs_obj_);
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
        params.t_ = params.tau_ - 2. * I_u_2_1 -
                    2. * params.kerr_->u_r_ *
                        ((a * (a - l) + power2(params.kerr_->u_plus_1_)) * I_u_plus_1 -
                         (a * (a - l) + power2(params.kerr_->u_minus_1_)) * I_u_minus_1);
        params.u_dir_ = 1.;
        params.mu_dir_ = sign(mu_plus) * alpha_2;
        delta_u_mu_phi[0] = delta_theta_1;
        delta_u_mu_phi[1] = delta_phi_1;
        return StatusCode::SUCCESS;
    }
    // Return I_u_2 - log(r_obs) and I_u_4 - r_obs. Apply the finite endpoint terms to the observer
    // segment before subtracting or adding the ordinary segment from the source to the turn.
    static int uIntegral(T a, T a2, T u_plus_1, T u_minus_1, T u_plus, T u_minus, T l, T l2, T q2, T u_obs, T u_obj, T &I_u_0,
                         T &I_u_1, T &I_u_plus_0, T &I_u_plus_1, T &I_u_minus_0, T &I_u_minus_1, T &I_u_2_0, T &I_u_2_1,
                         T &I_u_4_0, T &I_u_4_1) {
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
                I_u_2_0 = log(u_obj);
                I_u_4_0 = -1. / u_obj;
                return StatusCode::SUCCESS;
            }
            // r^3 + c * r + d = 0
            const T d_1 = 1. / d, sqrt_d_1 = sqrt(d_1);
            if (const int root_num = polySolveCubic(T{0.}, c, d, r_roots.data()); root_num == 1) {
                u_roots[0] = T{1.} / r_roots[0];
                const T f = -d_1 * r_roots[0], g = f * r_roots[0];
                I_u_0 = sqrt_d_1 * ellipticIntegral2Complex(0, u_obs, u_obj, T{1.}, T{0.}, f, g, T{1.}, T{1.}, T{0.},
                                                            -u_roots[0], T{1.}, false);
                I_u_plus_0 = sqrt_d_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, -u_roots[0],
                                                                  T{1.}, T{1.}, T{0.}, false);
                I_u_minus_0 = sqrt_d_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.},
                                                                   -u_roots[0], T{1.}, T{1.}, T{0.}, false);
                I_u_2_0 = sqrt_d_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, T{1.}, T{0.},
                                                              -u_roots[0], T{1.}, true) +
                          log(u_obj);
                I_u_4_0 = sqrt_d_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, T{1.}, T{0.},
                                                              -u_roots[0], T{1.}, true) -
                          1. / u_obj;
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
            // For I_u_0, I_u_2 and I_u_4, b_i/a_i increases in slots 3, 2, 1, 4.
            if (u_roots[1] >= u_plus) { // photon falls into the BH
                I_u_0 = sqrt_d_1 * ellipticIntegral(0, u_obs, u_obj, T{1.}, T{0.}, T{1.}, T{0.}, u_roots[2], T{-1.}, u_roots[1],
                                                    T{-1.}, -u_roots[0], T{1.}, false);
                I_u_plus_0 = sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                          T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false);
                I_u_minus_0 = sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                           T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false);
                I_u_2_0 = sqrt_d_1 * ellipticIntegral(-2, u_obs, u_obj, T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                      u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) +
                          log(u_obj);
                I_u_4_0 = sqrt_d_1 * ellipticIntegral(-4, u_obs, u_obj, T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                      u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) -
                          1. / u_obj;
                return StatusCode::SUCCESS;
            }
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(0, u_obs, u_roots[1], T{1.}, T{0.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                        sqrt_d_1 * ellipticIntegral(0, u_obj, u_roots[1], T{1.}, T{0.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                        I_u_0, I_u_1);
            aMinusPlusB(sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false),
                        sqrt_d_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false),
                        I_u_plus_0, I_u_plus_1);
            aMinusPlusB(sqrt_d_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false),
                        sqrt_d_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                     T{1.}, u_roots[2], T{-1.}, T{1.}, T{0.}, false),
                        I_u_minus_0, I_u_minus_1);
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(-2, u_obs, u_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) +
                            log(u_roots[1]),
                        sqrt_d_1 * ellipticIntegral(-2, u_obj, u_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                        I_u_2_0, I_u_2_1);
            aMinusPlusB(sqrt_d_1 * ellipticIntegral(-4, u_obs, u_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) -
                            1. / u_roots[1],
                        sqrt_d_1 * ellipticIntegral(-4, u_obj, u_roots[1], T{0.}, T{1.}, T{1.}, T{0.}, u_roots[2], T{-1.},
                                                    u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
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
            I_u_0 =
                sqrt_e_1 * ellipticIntegral4Complex(0, u_obs, u_obj, T{1.}, T{0.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2, false);
            I_u_plus_0 = sqrt_e_1 * -ellipticIntegral4Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, sqrt_e_1, g1, h1, sqrt_e_1,
                                                              -g1, h2, false);
            I_u_minus_0 = sqrt_e_1 * -ellipticIntegral4Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, sqrt_e_1, g1, h1, sqrt_e_1,
                                                               -g1, h2, false);
            I_u_2_0 =
                sqrt_e_1 * ellipticIntegral4Complex(-2, u_obs, u_obj, T{0.}, T{1.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2, true) +
                log(u_obj);
            I_u_4_0 =
                sqrt_e_1 * ellipticIntegral4Complex(-4, u_obs, u_obj, T{0.}, T{1.}, sqrt_e_1, g1, h1, sqrt_e_1, -g1, h2, true) -
                1. / u_obj;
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
                I_u_0 = sqrt_e_1 * ellipticIntegral2Complex(0, u_obs, u_obj, T{1.}, T{0.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                            -u_roots[1], T{1.}, false);
                I_u_plus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, -u_roots[0],
                                                                  T{1.}, -u_roots[1], T{1.}, false);
                I_u_minus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.},
                                                                   -u_roots[0], T{1.}, -u_roots[1], T{1.}, false);
                I_u_2_0 = sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                              -u_roots[1], T{1.}, true) +
                          log(u_obj);
                I_u_4_0 = sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, -u_roots[0], T{1.},
                                                              -u_roots[1], T{1.}, true) -
                          1. / u_obj;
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
                                                            -u_roots[0], T{1.}, false);
                I_u_plus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                                  T{-1.}, -u_roots[0], T{1.}, false);
                I_u_minus_0 = sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_obj, T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                                   T{-1.}, -u_roots[0], T{1.}, false);
                I_u_2_0 = sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                              -u_roots[0], T{1.}, true) +
                          log(u_obj);
                I_u_4_0 = sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_obj, T{0.}, T{1.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                              -u_roots[0], T{1.}, true) -
                          1. / u_obj;
                if (isfinite(I_u_0) && isfinite(I_u_plus_0) && isfinite(I_u_minus_0) && isfinite(I_u_2_0) &&
                    isfinite(I_u_4_0)) {
                    return StatusCode::SUCCESS;
                }
                return StatusCode::NUMERIC_ERROR;
            }
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(0, u_obs, u_roots[1], T{1.}, T{0.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                            -u_roots[0], T{1.}, false),
                        sqrt_e_1 * ellipticIntegral2Complex(0, u_obj, u_roots[1], T{1.}, T{0.}, f, g, T{1.}, u_roots[1], T{-1.},
                                                            -u_roots[0], T{1.}, false),
                        I_u_0, I_u_1);
            aMinusPlusB(sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}, false),
                        sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}, false),
                        I_u_plus_0, I_u_plus_1);
            aMinusPlusB(sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}, false),
                        sqrt_e_1 * -ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, f, g, T{1.}, u_roots[1],
                                                             T{-1.}, -u_roots[0], T{1.}, false),
                        I_u_minus_0, I_u_minus_1);
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(-2, u_obs, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}, true) +
                            log(u_roots[1]),
                        sqrt_e_1 * ellipticIntegral2Complex(-2, u_obj, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}, false),
                        I_u_2_0, I_u_2_1);
            aMinusPlusB(sqrt_e_1 * ellipticIntegral2Complex(-4, u_obs, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}, true) -
                            1. / u_roots[1],
                        sqrt_e_1 * ellipticIntegral2Complex(-4, u_obj, u_roots[1], T{0.}, T{1.}, f, g, T{1.}, u_roots[1],
                                                            T{-1.}, -u_roots[0], T{1.}, false),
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
        // As in the cubic case, put the outer turn in factor 3 and the negative root in factor 4.
        if (u_roots[1] >= 1.) { // photon falls into the BH
            I_u_0 = sqrt_e_1 * ellipticIntegral(0, u_obs, u_obj, T{1.}, T{0.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, false);
            I_u_plus_0 = sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                      T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false);
            I_u_minus_0 = sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_obj, T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                       T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false);
            I_u_2_0 = sqrt_e_1 * ellipticIntegral(-2, u_obs, u_obj, T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                  u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) +
                      log(u_obj);
            I_u_4_0 = sqrt_e_1 * ellipticIntegral(-4, u_obs, u_obj, T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                  u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) -
                      1. / u_obj;
            return StatusCode::SUCCESS;
        }
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(0, u_obs, u_roots[1], T{1.}, T{0.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                    sqrt_e_1 * ellipticIntegral(0, u_obj, u_roots[1], T{1.}, T{0.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                    I_u_0, I_u_1);
        aMinusPlusB(sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false),
                    sqrt_e_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_plus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false),
                    I_u_plus_0, I_u_plus_1);
        aMinusPlusB(sqrt_e_1 * -ellipticIntegral(-2, u_obs, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false),
                    sqrt_e_1 * -ellipticIntegral(-2, u_obj, u_roots[1], T{1.}, -u_minus_1, u_roots[1], T{-1.}, -u_roots[0],
                                                 T{1.}, u_roots[2], T{-1.}, u_roots[3], T{-1.}, false),
                    I_u_minus_0, I_u_minus_1);
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(-2, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) +
                        log(u_roots[1]),
                    sqrt_e_1 * ellipticIntegral(-2, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                    I_u_2_0, I_u_2_1);
        aMinusPlusB(sqrt_e_1 * ellipticIntegral(-4, u_obs, u_roots[1], T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, true) -
                        1. / u_roots[1],
                    sqrt_e_1 * ellipticIntegral(-4, u_obj, u_roots[1], T{0.}, T{1.}, u_roots[3], T{-1.}, u_roots[2], T{-1.},
                                                u_roots[1], T{-1.}, -u_roots[0], T{1.}, false),
                    I_u_4_0, I_u_4_1);
        return StatusCode::SUCCESS;
    }
    // Integrate one monotone segment using the factorization of the radial potential.
    T radialSegmentIntegral(int power, T a5, T b5, T u_lower, T u_upper, const std::array<T, 4> &r_roots, int root_num, T m,
                            T quadratic1, T quadratic2, bool outer, bool regularize) const {
        using std::sqrt;
        const bool radial_power = power == 0 || a5 == 0.;
        if (root_num == 4) {
            if (outer) {
                const T u4 = 1. / r_roots[3];
                if (radial_power) {
                    // b_i/a_i = -r_j. Keep the exact turning factor u4 - u in slot 3.
                    return sqrt(u4) * ellipticIntegral(power, u_lower, u_upper, a5, b5, T{1}, -r_roots[1], T{1}, -r_roots[2],
                                                       u4, T{-1}, T{1}, -r_roots[0], regularize);
                }
                if (r_roots[3] == u_plus_1_) {
                    // Carlson's first linear factor must be distinct from the horizon pole.
                    return ellipticIntegral(power, u_lower, u_upper, a5, b5, T{1}, -r_roots[0], T{1}, -r_roots[3], T{1},
                                            -r_roots[2], T{1}, -r_roots[1], false);
                }
                return sqrt(u4) * ellipticIntegral(power, u_lower, u_upper, a5, b5, u4, T{-1}, T{1}, -r_roots[0], T{1},
                                                   -r_roots[2], T{1}, -r_roots[1], false);
            }
            if (radial_power) {
                // On the inner interval the two endpoint roots belong in slots 1 and 2, away from the slot 4 denominator.
                return ellipticIntegral(power, u_lower, u_upper, a5, b5, T{-1}, r_roots[2], T{1}, -r_roots[1], T{1},
                                        -r_roots[0], T{-1}, r_roots[3], false);
            }
            return ellipticIntegral(power, u_lower, u_upper, a5, b5, T{-1}, r_roots[2], T{1}, -r_roots[0], T{-1}, r_roots[3],
                                    T{1}, -r_roots[1], false);
        }
        if (root_num == 2) {
            if (radial_power) {
                return ellipticIntegral2Complex(power, u_lower, u_upper, a5, b5, T{1}, -2. * m, quadratic1, T{1}, -r_roots[1],
                                                T{1}, -r_roots[0], regularize);
            }
            return ellipticIntegral2Complex(power, u_lower, u_upper, a5, b5, T{1}, -2. * m, quadratic1, T{1}, -r_roots[0], T{1},
                                            -r_roots[1], false);
        }
        return ellipticIntegral4Complex(power, u_lower, u_upper, a5, b5, T{1}, -2. * m, quadratic1, T{1}, 2. * m, quadratic2,
                                        regularize);
    }

    // For the time integrals return I_u_2 - log(r_obs) or I_u_4 - r_obs.
    T radialPathIntegral(int power, T a5, T b5, T u_obs, T u_f, T u_turn, bool turned, const std::array<T, 4> &r_roots,
                         int root_num, T m, T quadratic1, T quadratic2, bool regularize) const {
        using std::log;
        const bool outer = u_obs <= u_turn;
        const T u_end = turned ? u_turn : u_f;
        T integral = radialSegmentIntegral(power, a5, b5, u_obs, u_end, r_roots, root_num, m, quadratic1, quadratic2, outer,
                                           regularize && outer);
        if (regularize) {
            // Inner four-root factors change sign before u = 0. Keep their ordinary integral and shift only the origin.
            const T u_offset = outer ? u_end : u_obs;
            integral += power == -4 ? -1. / u_offset : log(u_offset);
        }
        if (turned) {
            integral +=
                radialSegmentIntegral(power, a5, b5, u_f, u_turn, r_roots, root_num, m, quadratic1, quadratic2, outer, false);
        }
        return integral;
    }

    /**
     * @brief Invert the radial Mino integral from an initially inward observer ray.
     * @param l Axial angular momentum per unit energy, `L_z/E`.
     * @param q2 Normalized Carter constant, `Q/E^2`.
     * @param u_obs Inverse observer radius, `1/r_obs`.
     * @param gamma Nonnegative elapsed Mino time, in the same convention as uIntegral.
     * @param[out] u_f Inverse radius reached at the requested Mino time.
     * @param[out] du_dgamma Signed du/dgamma, positive up to the outer radial turn.
     * @param[out] r_roots Real roots of the radial polynomial in `r`, in ascending order.
     * @param[out] root_num Number of entries used in r_roots, zero if root finding was skipped.
     * @param[out] m Real part of the first complex conjugate pair, when present.
     * @param[out] quadratic1 Squared modulus of either root in the first conjugate pair, if present.
     * @param[out] quadratic2 Squared modulus of either root in the second conjugate pair, if present.
     * @param[out] u_turn Inverse outer turning radius, or the inverse horizon radius if no exterior turn exists.
     *                    Remains zero when the solution bypasses root finding.
     * @param[out] u_integral_end Endpoint before applying the first-order correction delta_gamma.
     * @param[out] delta_gamma Requested Mino time minus the radial integral evaluated at u_integral_end.
     * @param[out] I_u_plus Integral of -1/(1-r_plus*u) over gamma.
     * @param[out] I_u_minus Integral of -1/(1-r_minus*u) over gamma.
     * @param[out] I_double Integral of 1/(1-u)^2 when needed for the azimuth of an extremal Kerr ray, zero otherwise.
     */
    int radialInverseIntegral(T l, T q2, T u_obs, T gamma, T &u_f, T &du_dgamma, std::array<T, 4> &r_roots, int &root_num, T &m,
                              T &quadratic1, T &quadratic2, T &u_turn, T &u_integral_end, T &delta_gamma, T &I_u_plus,
                              T &I_u_minus, T &I_double) const try {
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
        r_roots = {};
        root_num = 0;
        m = quadratic1 = quadratic2 = 0.;
        u_turn = delta_gamma = 0.;
        I_double = 0.;
        const bool double_horizon = a2_ == 1. && a_ * l != 2.;
        if (gamma == 0.) {
            u_f = u_integral_end = u_obs;
            du_dgamma = squareRoot(potential);
            I_u_plus = I_u_minus = 0.;
            return StatusCode::SUCCESS;
        }
        if (c == 0. && d == 0. && e == 0.) {
            u_f = u_integral_end = u_obs + gamma;
            if (u_f >= u_plus_) {
                return StatusCode::FALL_INTO_BLACK_HOLE;
            }
            du_dgamma = 1.;
            I_u_plus = std::log1p(-gamma / (u_plus_ - u_obs)) / u_plus_1_;
            I_u_minus = a2_ == 1. ? I_u_plus : (a_ == 0. ? -gamma : std::log1p(-gamma / (u_minus_ - u_obs)) / u_minus_1_);
            if (double_horizon) {
                I_double = gamma / ((1. - u_obs) * (1. - u_f));
            }
            return StatusCode::SUCCESS;
        }
        // Use r^4 + c r^2 + d r + e throughout. For a cubic in u, the fourth r root is zero.
        if (a2_ == 1. && a_ * l == 2. && q2 >= -1.) {
            // P(r) = (r-1)^2 (r^2+2r-q2). Preserve the repeated horizon root exactly.
            const T s = sqrt(1. + q2);
            r_roots = {-1. - s, std::min(T{1}, s - 1.), T{1}, std::max(T{1}, s - 1.)};
            root_num = 4;
        } else {
            root_num = polySolveQuartic(T{0}, c, d, e, r_roots.data());
        }
        T sn, cn, dn;
        if (root_num == 4) {
            const auto [r1, r2, r3, r4] = r_roots;
            const T scale = sqrt((r3 - r1) * (r4 - r2));
            if (r2 == 1. && r2 == r3 && r3 == r4) {
                // Triple horizon root: w = 1/(1-u) satisfies w'' = 2.
                const T w = 1. / (1. - u_obs);
                const T v = sqrt(4. * w - 3.);
                const T w_f = w + gamma * (v + gamma);
                u_f = 1. - 1. / w_f;
                du_dgamma = (v + 2. * gamma) / power2(w_f);
            } else if (!(scale > 0.)) {
                return StatusCode::DOMAIN_ERROR;
            } else if (r3 == r4) {
                // A double root is approached asymptotically. Evolve sqrt((r-r2)/(r-r1)) by tanh addition.
                const T x = sqrt((1. - r2 * u_obs) / (1. - r1 * u_obs));
                const T b = sqrt((r4 - r2) / (r4 - r1));
                const T t = std::tanh(0.5 * scale * gamma) * sign(1. - r4 * u_obs);
                const T y = b * (x + b * t) / (b + x * t);
                u_f = (1. - y * y) / (r2 - r1 * y * y);
                du_dgamma = abs(1. - r4 * u_f) * sqrt((1. - r1 * u_f) * (1. - r2 * u_f));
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
                du_dgamma = scale * abs(b - p) * ratio * sn * cn * dn / power2(denominator);
            }
        } else if (root_num == 2) {
            // One conjugate pair m +/- i n. A single cn inversion covers GEOR cases 3 and 5.
            const T p = r_roots[0], b = r_roots[1];
            const T real_part = -0.5 * (p + b);
            const T modulus2 = p * b == 0. ? c + 4. * power2(real_part) : e / (p * b);
            const T n2 = modulus2 - power2(real_part);
            const T A = sqrt(power2(b - real_part) + n2), B = sqrt(power2(p - real_part) + n2);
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
            du_dgamma = 2. * A * B * (b - p) * scale * sn * dn / power2(denominator);
            m = real_part;
            quadratic1 = modulus2;
        } else if (root_num == 0) {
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
            du_dgamma = n * scale * dn / power2(denominator);
        } else {
            return StatusCode::NUMERIC_ERROR;
        }
        if (!isfinite(u_f) || !isfinite(du_dgamma)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (u_f >= u_plus_) {
            return StatusCode::FALL_INTO_BLACK_HOLE;
        }
        if (u_f <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }

        // Reuse the same integration limits when completing the time integrals after convergence.
        u_turn = root_num > 0 && r_roots[root_num - 1] > u_plus_1_ ? 1. / r_roots[root_num - 1] : u_plus_;
        if (u_obs <= u_turn && u_turn < u_plus_) {
            u_f = std::min(u_f, u_turn);
        }
        u_integral_end = u_f;
        const bool turned = du_dgamma < 0.;
        delta_gamma = gamma - radialPathIntegral(0, T{1}, T{0}, u_obs, u_integral_end, u_turn, turned, r_roots, root_num, m,
                                                 quadratic1, quadratic2, false);
        if (!isfinite(delta_gamma) || abs(delta_gamma) > 32. * boost::math::tools::root_epsilon<T>() * std::max(T{1}, gamma)) {
            return StatusCode::NUMERIC_ERROR;
        }
        I_u_plus = -radialPathIntegral(-2, T{1}, -u_plus_1_, u_obs, u_integral_end, u_turn, turned, r_roots, root_num, m,
                                       quadratic1, quadratic2, false) -
                   delta_gamma / (1. - u_plus_1_ * u_f);
        if (a2_ == 1.) {
            I_u_minus = I_u_plus;
        } else {
            I_u_minus = a_ == 0. ? -gamma
                                 : -radialPathIntegral(-2, T{1}, -u_minus_1_, u_obs, u_integral_end, u_turn, turned, r_roots,
                                                       root_num, m, quadratic1, quadratic2, false) -
                                       delta_gamma / (1. - u_minus_1_ * u_f);
        }
        if (double_horizon) {
            I_double = radialPathIntegral(-4, T{1}, T{-1}, u_obs, u_integral_end, u_turn, turned, r_roots, root_num, m,
                                          quadratic1, quadratic2, false) +
                       delta_gamma / power2(1. - u_f);
            if (!isfinite(I_double)) {
                return StatusCode::NUMERIC_ERROR;
            }
        }
        // Near a turn u_f can round to u_turn, so keep the signed Jacobi derivative there.
        if (du_dgamma * du_dgamma > boost::math::tools::root_epsilon<T>()) {
            u_f += du_dgamma * delta_gamma;
            du_dgamma = copysign(squareRoot(1. + power2(u_f) * (c + u_f * (d + u_f * e))), du_dgamma);
        }
        return isfinite(I_u_plus) && isfinite(I_u_minus) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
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
    // Integrate (a5 + b5*u)^(power/2) / sqrt(1 + c*u^2 + d*u^3) over one radial segment.
    static T equatorialSegmentIntegral(int power, T a5, T b5, T u_lower, T u_upper, T c, T d,
                                       const std::array<T, 3> &r_cubic_roots, int root_num, T u_turn, bool regularize) {
        using std::sqrt;
        if (d == 0.) {
            if (regularize) {
                return 0.;
            }
            if (a5 == 0.) {
                return power == -4 ? (u_upper - u_lower) / (u_lower * u_upper) : std::log(u_upper / u_lower);
            }
            if (power == -4) {
                return (u_upper - u_lower) / ((1. - u_lower) * (1. - u_upper));
            }
            return std::log1p(b5 * (u_upper - u_lower) / (1. + b5 * u_lower)) / b5;
        }
        if (root_num == 1) {
            if (a5 == 0.) {
                return ellipticIntegral2Complex(power, u_lower, u_upper, a5, b5, T{1}, r_cubic_roots[0],
                                                c + power2(r_cubic_roots[0]), T{1.}, T{0.}, T{1}, -r_cubic_roots[0],
                                                regularize);
            }
            return ellipticIntegral2Complex(power, u_lower, u_upper, a5, b5, T{1}, r_cubic_roots[0],
                                            c + power2(r_cubic_roots[0]), T{1}, -r_cubic_roots[0], T{1.}, T{0.}, false);
        }
        if (a5 == 0.) {
            return sqrt(u_turn) * ellipticIntegral(power, u_lower, u_upper, a5, b5, T{1}, T{0}, T{1}, -r_cubic_roots[1], u_turn,
                                                   T{-1}, T{1}, -r_cubic_roots[0], regularize);
        }
        // Carlson's first linear factor must be distinct from the horizon pole.
        if (a5 * r_cubic_roots[2] == -b5) {
            return ellipticIntegral(power, u_lower, u_upper, a5, b5, T{1}, -r_cubic_roots[0], T{1}, -r_cubic_roots[2], T{1},
                                    -r_cubic_roots[1], T{1.}, T{0.}, false);
        }
        // Use u_turn - u so that the endpoint factor vanishes exactly at the turn.
        return sqrt(u_turn) * ellipticIntegral(power, u_lower, u_upper, a5, b5, u_turn, T{-1}, T{1}, -r_cubic_roots[0], T{1},
                                               -r_cubic_roots[1], T{1.}, T{0.}, false);
    }

    // Return the signed azimuth. A nonzero known_u_turn fixes a known tangent endpoint.
    T equatorialIntegral(T l, bool turned, const KerrFastTraceParameters<T> &params, T &I_u_4, T &photon_emission_time,
                         T &du_dgamma, bool compute_photon, T known_u_turn = T{0}) const {
        // Factor U(u) using the roots in r, as in radialInverseIntegral.
        const T c = (a_ + l) * (a_ - l), d = 2. * power2(a_ - l);
        std::array<T, 3> r_cubic_roots{};
        int root_num;
        if (known_u_turn != 0.) {
            // At tangency the largest root is known. Divide by (r - r_turn).
            r_cubic_roots[2] = 1. / known_u_turn;
            polySolveQuadratic(T{1}, r_cubic_roots[2], -d * known_u_turn, r_cubic_roots.data());
            root_num = 3;
        } else {
            root_num = polySolveCubic(T{0}, c, d, r_cubic_roots.data());
            if (root_num != 1 && root_num != 3) {
                throw std::domain_error("Invalid equatorial radial roots");
            }
        }
        const T u_turn =
            known_u_turn != 0. ? known_u_turn : (root_num == 3 && r_cubic_roots[2] > 0. ? 1. / r_cubic_roots[2] : T{0});
        if (turned && !(u_turn >= std::max(params.u_obs_, params.u_obj_) && u_turn < 1 / u_plus_1_)) {
            throw std::domain_error("Inaccessible equatorial turn");
        }

        // Only the horizon poles are needed during root finding.
        T I_u_plus = 0., I_u_minus = 0., I_double = 0., I_u_2 = 0.;
        const T u_upper = turned ? u_turn : params.u_obj_;
        if (compute_photon) {
            // Only the segment starting at the observer uses the subtracted integrands.
            using std::log;
            I_u_2 = log(u_upper);
            I_u_4 = -1. / u_upper;
        }
        for (int i = 0; i < (turned ? 2 : 1); ++i) {
            const T u_lower = i == 0 ? params.u_obs_ : params.u_obj_;
            I_u_plus -=
                equatorialSegmentIntegral(-2, 1, -u_plus_1_, u_lower, u_upper, c, d, r_cubic_roots, root_num, u_turn, false);
            if (a2_ != 1.) {
                I_u_minus -= equatorialSegmentIntegral(-2, 1, -u_minus_1_, u_lower, u_upper, c, d, r_cubic_roots, root_num,
                                                       u_turn, false);
            } else if (a_ * l != 2.) {
                I_double +=
                    equatorialSegmentIntegral(-4, 1, -1, u_lower, u_upper, c, d, r_cubic_roots, root_num, u_turn, false);
            }
            if (compute_photon) {
                I_u_4 += equatorialSegmentIntegral(-4, 0, 1, u_lower, u_upper, c, d, r_cubic_roots, root_num, u_turn, i == 0);
                I_u_2 += equatorialSegmentIntegral(-2, 0, 1, u_lower, u_upper, c, d, r_cubic_roots, root_num, u_turn, i == 0);
            }
        }
        T delta_phi;
        if (a2_ == 1.) {
            delta_phi = -a_ * ((2. - a_ * l) * I_double - 2. * (a_ * l - 1.) * I_u_plus);
        } else {
            delta_phi = ((l * u_plus_1_ - 2. * a_) * I_u_minus - (l * u_minus_1_ - 2. * a_) * I_u_plus) / (2. * sqrt_delta_a2_);
        }
        if (compute_photon) {
            const T horizon_time =
                a2_ == 1.
                    ? 2. * ((2. - a_ * l) * I_double - a_ * l * I_u_plus)
                    : -((a_ * (a_ - l) + power2(u_plus_1_)) * I_u_plus - (a_ * (a_ - l) + power2(u_minus_1_)) * I_u_minus) /
                          sqrt_delta_a2_;
            photon_emission_time = -I_u_4 - 2. * I_u_2 - horizon_time;
            const T U = root_num == 3 && d != 0. ? (u_turn - params.u_obj_) / u_turn * (1 - r_cubic_roots[0] * params.u_obj_) *
                                                       (1 - r_cubic_roots[1] * params.u_obj_)
                                                 : 1 + params.u_obj_ * params.u_obj_ * (c + params.u_obj_ * d);
            du_dgamma = (turned ? -1 : 1) * squareRoot(U);
        }
        return delta_phi;
    }

    // Equatorial rays have Q = 0. Use the signed l = L_z/E on both sides of a radial turn.
    int fastTraceEquatorial(T r_object, T phi_object, bool near_opposition, T tolerance, KerrFastTraceParameters<T> &params,
                            boost::numeric::ublas::bounded_vector<T, 3> &root) const {
        using std::abs, std::acos, std::cos, std::isfinite, std::sqrt, std::tanh;
        const T r_min = std::min(params.r_, r_object);
        const T delta = (r_min - u_plus_1_) * (r_min - u_minus_1_);
        const T epsilon = std::numeric_limits<T>::epsilon();
        const T angle_tolerance = std::max(tolerance * params.u_obj_, T{64} * epsilon);
        std::array<T, 2> critical_impact, turning_impact, turning_phi;
        for (int i = 0; i < 2; ++i) {
            const T direction = i == 0 ? -1. : 1.;
            const T photon_orbit_radius = 2. * (1. + cos(2. * acos(-direction * a_) / 3.));
            critical_impact[i] = a_ + direction * photon_orbit_radius * sqrt(photon_orbit_radius);
            // Below this side's photon orbit there is no exterior turning branch.
            turning_impact[i] =
                r_min > photon_orbit_radius ? a_ + power2(r_min) / (a_ + direction * sqrt(delta)) : critical_impact[i];
        }

        T I_u_4, photon_emission_time, du_dgamma;
        T reference_phi = 0.;
        try {
            // Inside the equatorial static limit even a zero-angular-momentum ray can wind around the hole.
            if (r_object < 2. && params.u_obj_ > params.u_obs_) {
                reference_phi = equatorialIntegral(T{0}, false, params, I_u_4, photon_emission_time, du_dgamma, false);
                if (!isfinite(reference_phi)) {
                    return StatusCode::NUMERIC_ERROR;
                }
            }
            for (int i = 0; i < 2; ++i) {
                if (turning_impact[i] == critical_impact[i]) {
                    turning_phi[i] = i == 0 ? std::numeric_limits<T>::infinity() : -std::numeric_limits<T>::infinity();
                } else {
                    turning_phi[i] = equatorialIntegral(turning_impact[i], params.u_obj_ < params.u_obs_, params, I_u_4,
                                                        photon_emission_time, du_dgamma, false, 1. / r_min);
                    if (!isfinite(turning_phi[i])) {
                        return StatusCode::NUMERIC_ERROR;
                    }
                }
            }
        } catch (const std::exception &) {
            return StatusCode::NUMERIC_ERROR;
        }

        const T offset = wrapToPi(phi_object - reference_phi);
        const T delta_phi = reference_phi + offset;
        const T opposite = delta_phi - std::copysign(boost::math::constants::two_pi<T>(), offset);
        const int direction_num = near_opposition || reference_phi != 0. ? 2 : 1;
        T latest_emission_time = -std::numeric_limits<T>::infinity();
        int status = StatusCode::FAILURE;
        for (int i = 0; i < direction_num; ++i) {
            const T target = i == 0 ? delta_phi : opposite;
            const int turn_side = target > turning_phi[0] ? 0 : (target < turning_phi[1] ? 1 : -1);
            const bool turned = turn_side >= 0;
            // Just outside a photon orbit, the tangent impact can still round to the critical value.
            const bool use_tanh = turned || turning_impact[0] == critical_impact[0] || turning_impact[1] == critical_impact[1];
            if (!turned && params.u_obj_ < params.u_obs_) {
                status = StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
                continue;
            }
            std::array<T, 2> impact_bounds = turning_impact;
            std::array<T, 2> endpoint_residuals{turning_phi[0] - target, turning_phi[1] - target};
            if (turned) {
                // The critical endpoint lies opposite the tangent endpoint of the same branch.
                impact_bounds[1 - turn_side] = critical_impact[turn_side];
                endpoint_residuals[1 - turn_side] =
                    turn_side == 0 ? std::numeric_limits<T>::infinity() : -std::numeric_limits<T>::infinity();
            }
            T l, phi_residual;
            try {
                if (abs(endpoint_residuals[0]) <= angle_tolerance || abs(endpoint_residuals[1]) <= angle_tolerance) {
                    l = impact_bounds[abs(endpoint_residuals[0]) < abs(endpoint_residuals[1]) ? 0 : 1];
                } else {
                    if (use_tanh) {
                        endpoint_residuals[0] = tanh(endpoint_residuals[0]);
                        endpoint_residuals[1] = tanh(endpoint_residuals[1]);
                    }
                    boost::uintmax_t max_iteration = 64;
                    const auto impact_root = boost::math::tools::toms748_solve(
                        [&](T l) {
                            if (l == impact_bounds[0]) {
                                return endpoint_residuals[0];
                            }
                            if (l == impact_bounds[1]) {
                                return endpoint_residuals[1];
                            }
                            const T value =
                                equatorialIntegral(l, turned, params, I_u_4, photon_emission_time, du_dgamma, false) - target;
                            if (!isfinite(value)) {
                                throw std::domain_error("Non-finite equatorial azimuth");
                            }
                            return use_tanh ? tanh(value) : value;
                        },
                        impact_bounds[0], impact_bounds[1], endpoint_residuals[0], endpoint_residuals[1],
                        boost::math::tools::eps_tolerance<T>(), max_iteration);
                    l = std::midpoint(impact_root.first, impact_root.second);
                }
                const bool near_turning_point =
                    (l == turning_impact[0] && l != critical_impact[0]) || (l == turning_impact[1] && l != critical_impact[1]);
                phi_residual = equatorialIntegral(l, turned, params, I_u_4, photon_emission_time, du_dgamma, true,
                                                  near_turning_point ? 1. / r_min : T{0}) -
                               target;
            } catch (const std::exception &) {
                status = StatusCode::NUMERIC_ERROR;
                continue;
            }
            // Near a turning point, l -> delta_phi loses half the significant digits. Use dphi/dgamma
            // to correct the short final segment, including its time and signed radial velocity.
            const T delta_obj = (1 - u_plus_1_ * params.u_obj_) * (1 - u_minus_1_ * params.u_obj_);
            if (!isfinite(phi_residual) || abs(phi_residual) > std::max(angle_tolerance, 8 * sqrt(epsilon))) {
                status = StatusCode::NUMERIC_ERROR;
                continue;
            }
            if (abs(du_dgamma) < sqrt(sqrt(epsilon))) {
                const T delta_gamma = phi_residual * delta_obj / (l + 2 * params.u_obj_ * (a_ - l));
                I_u_4 += delta_gamma / power2(params.u_obj_);
                photon_emission_time -=
                    delta_gamma * (1 / power2(params.u_obj_) + a2_ + 2 * params.u_obj_ * a_ * (a_ - l)) / delta_obj;
                du_dgamma += delta_gamma * params.u_obj_ * (a2_ - l * l + 3 * params.u_obj_ * power2(a_ - l));
            }
            if (!isfinite(I_u_4) || !isfinite(photon_emission_time) || !isfinite(du_dgamma) || !(delta_obj > 0.)) {
                status = StatusCode::NUMERIC_ERROR;
                continue;
            }
            if (photon_emission_time > latest_emission_time) {
                latest_emission_time = photon_emission_time;
                root.clear();
                root[0] = -l;
                auto &photon_hit = params.photon_hit_;
                photon_hit.clear();
                photon_hit[0] = -I_u_4;
                photon_hit[1] = r_object;
                photon_hit[2] = boost::math::constants::half_pi<T>();
                photon_hit[3] = phi_object;
                photon_hit[5] = du_dgamma / delta_obj;
                photon_hit[7] = l;
            }
        }
        if (!isfinite(latest_emission_time)) {
            return status;
        }
        params.t_ = latest_emission_time;
        params.photon_hit_valid_ = true;
        return StatusCode::SUCCESS;
    }
    // At either pole L_z = 0. With b^2 = q2 + a^2, R = (r^2 + a^2)^2 - b^2 Delta.
    T axialRadialIntegral(T b, T u_obs, T u_obj, bool turned, T &I_u_plus, T &I_u_minus, T &I_u_2, T &I_u_4, T &I_double,
                          T &du_dgamma, bool compute_photon, T known_u_turn = T{0}) const {
        using std::sqrt;
        const T b2 = power2(b), c = 2. * a2_ - b2, d = 2. * b2, e = a2_ * (a2_ - b2);
        std::array<T, 4> r_roots{};
        int root_num;
        if (known_u_turn != 0.) {
            // Remove the known largest root so the endpoint factor vanishes exactly.
            const T r_turn = 1. / known_u_turn;
            root_num = polySolveCubic(r_turn, c + power2(r_turn), -e * known_u_turn, r_roots.data()) + 1;
            if (root_num != 4) {
                throw std::domain_error("Invalid polar tangent roots");
            }
            r_roots[3] = r_turn;
        } else {
            root_num = polySolveQuartic(T{0}, c, d, e, r_roots.data());
        }
        T m = 0., quadratic1 = 0., quadratic2 = 0.;
        if (root_num == 2) {
            m = -0.5 * (r_roots[0] + r_roots[1]);
            const T product = r_roots[0] * r_roots[1];
            quadratic1 = product == 0. ? c + 4. * power2(m) : e / product;
        } else if (root_num == 0) {
            // Same resolvent x = d/(4m^2) as in radialInverseIntegral, specialized to l = 0.
            std::array<T, 3> x_roots;
            const int n = polySolveCubic(-0.25 * d, -2. * c, -d, x_roots.data());
            if (!n || !(x_roots[n - 1] > 0.)) {
                throw std::domain_error("Invalid polar radial factors");
            }
            const T x = x_roots[n - 1];
            m = 0.5 * sqrt(d / x);
            quadratic1 = 0.5 * (c + sqrt(d * x)) + 2. * m * m;
            quadratic2 = e / quadratic1;
        } else if (root_num != 4) {
            throw std::domain_error("Invalid polar radial roots");
        }
        const T u_turn =
            known_u_turn != 0. ? known_u_turn : (root_num == 4 && r_roots[3] > u_plus_1_ ? 1. / r_roots[3] : u_plus_);
        if (turned && !(u_turn >= std::max(u_obs, u_obj) && u_turn < u_plus_)) {
            throw std::domain_error("Inaccessible polar turn");
        }
        const T gamma =
            radialPathIntegral(0, 1., 0., u_obs, u_obj, u_turn, turned, r_roots, root_num, m, quadratic1, quadratic2, false);
        if (compute_photon) {
            I_u_plus = -radialPathIntegral(-2, 1., -u_plus_1_, u_obs, u_obj, u_turn, turned, r_roots, root_num, m, quadratic1,
                                           quadratic2, false);
            if (a2_ == 1.) {
                I_u_minus = I_u_plus;
                I_double = radialPathIntegral(-4, 1., -1., u_obs, u_obj, u_turn, turned, r_roots, root_num, m, quadratic1,
                                              quadratic2, false);
            } else {
                I_u_minus = -radialPathIntegral(-2, 1., -u_minus_1_, u_obs, u_obj, u_turn, turned, r_roots, root_num, m,
                                                quadratic1, quadratic2, false);
                I_double = 0.;
            }
            I_u_2 = radialPathIntegral(-2, 0., 1., u_obs, u_obj, u_turn, turned, r_roots, root_num, m, quadratic1, quadratic2,
                                       true);
            I_u_4 = radialPathIntegral(-4, 0., 1., u_obs, u_obj, u_turn, turned, r_roots, root_num, m, quadratic1, quadratic2,
                                       true);
            // Use the same endpoint factor as radialSegmentIntegral near a radial turn.
            const T U = root_num == 4 && u_turn < u_plus_ ? (u_turn - u_obj) / u_turn * (1. - r_roots[0] * u_obj) *
                                                                (1. - r_roots[1] * u_obj) * (1. - r_roots[2] * u_obj)
                                                          : 1. + power2(u_obj) * (c + u_obj * (d + u_obj * e));
            du_dgamma = (turned ? -1. : 1.) * squareRoot(U);
        }
        return gamma;
    }

    // Integrate from a pole to the first encounter with the requested colatitude.
    T axialPolarIntegral(T b, T separation, T &t_mu, bool compute_photon) const {
        using boost::math::ellint_1, boost::math::ellint_2;
        using std::abs, std::asin, std::asinh, std::sin, std::tan;
        const T spin = abs(a_);
        if (b > spin) {
            const T k = spin / b;
            const bool antipodal = separation == boost::math::constants::pi<T>();
            const T gamma = (antipodal ? 2. * ellint_1(k) : ellint_1(k, separation)) / b;
            if (compute_photon) {
                t_mu = b * (antipodal ? 2. * ellint_2(k) : ellint_2(k, separation)) - (b - spin) * (b + spin) * gamma;
            }
            return gamma;
        }
        if (separation >= boost::math::constants::half_pi<T>()) {
            return std::numeric_limits<T>::infinity();
        }
        if (b == spin) {
            if (compute_photon) {
                t_mu = spin * sin(separation);
            }
            return asinh(tan(separation)) / spin;
        }
        // Reciprocal modulus transformation for motion confined to one hemisphere.
        const T k = b / spin, psi = asin(std::min(T{1}, spin * sin(separation) / b));
        if (compute_photon) {
            t_mu = spin * ellint_2(k, psi);
        }
        return ellint_1(k, psi) / spin;
    }

    int fastTraceAxial(T r_observer, T theta_observer, T r_object, T theta_object, T phi_object,
                       const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                       boost::numeric::ublas::bounded_vector<T, 8> &photon_object,
                       boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &photon_emission_time,
                       T absolute_accuracy, T relative_accuracy) const try {
        using std::abs, std::cos, std::isfinite, std::log, std::log1p, std::sin, std::sqrt, std::tanh;
        const int observer_pole = poleSign(theta_observer), object_pole = poleSign(theta_object);
        const T pi = boost::math::constants::pi<T>(), half_pi = boost::math::constants::half_pi<T>();
        const T u_obs = 1. / r_observer, u_obj = 1. / r_object;
        const T sin_obs = observer_pole ? T{0} : sinTheta(theta_observer);
        const T sin_obj = object_pole ? T{0} : sinTheta(theta_object);
        const T delta_obs = (1. - u_plus_1_ * u_obs) * (1. - u_minus_1_ * u_obs);
        const T delta_obj = (1. - u_plus_1_ * u_obj) * (1. - u_minus_1_ * u_obj);
        T b = 0., dragging_angle = 0., affine, du_dgamma;
        if (observer_pole == object_pole) {
            // Along the axis b = 0. Integrate dt/dr = 1 + 2r/Delta, cancelling the observer radius analytically.
            if (!(r_observer > r_object)) {
                return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
            }
            affine = r_object;
            du_dgamma = 1. + a2_ * power2(u_obj);
            const T radial_difference = (r_observer - r_object) / (r_observer - u_minus_1_) / (r_object - u_plus_1_);
            const T pole_term =
                a2_ == 1. ? 2. * radial_difference : log1p(2. * sqrt_delta_a2_ * radial_difference) / sqrt_delta_a2_;
            photon_emission_time = r_object + log(r_object - u_plus_1_) + log(r_object - u_minus_1_) -
                                   log1p(-u_plus_1_ * u_obs) - log1p(-u_minus_1_ * u_obs) - pole_term;
        } else {
            const T separation = abs(thetaDifference(theta_observer, theta_object));
            const T r_min = std::min(r_observer, r_object);
            // The outer stationary point of b(r) = (r^2 + a^2)/sqrt(Delta) is the polar photon orbit.
            std::array<T, 3> orbit_roots;
            const int root_num = polySolveCubic(T{-3}, a2_, a2_, orbit_roots.data());
            if (root_num == 0) {
                return StatusCode::NUMERIC_ERROR;
            }
            const T r_ph = orbit_roots[root_num - 1];
            const T b_critical = (power2(r_ph) + a2_) / sqrt(getDelta(r_ph));
            const T b_turn = r_min > r_ph ? (power2(r_min) + a2_) / sqrt(getDelta(r_min)) : b_critical;
            const bool has_turning_point = b_turn > b_critical;
            const T b_min = separation < half_pi ? abs(a_) * sin(separation) : abs(a_);
            T I_u_plus, I_u_minus, I_u_2, I_u_4, I_double, t_mu;
            T tangent_residual = std::numeric_limits<T>::infinity();
            if (has_turning_point) {
                const T I_u = axialRadialIntegral(b_turn, u_obs, u_obj, r_object > r_observer, I_u_plus, I_u_minus, I_u_2,
                                                  I_u_4, I_double, du_dgamma, false, 1. / r_min);
                tangent_residual = b_turn * (I_u - axialPolarIntegral(b_turn, separation, t_mu, false));
                if (!isfinite(tangent_residual)) {
                    return StatusCode::NUMERIC_ERROR;
                }
            }
            if (r_object > r_observer && tangent_residual > 0.) {
                return StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE;
            }
            const bool turned = tangent_residual < 0.;
            const bool use_tanh = turned || !has_turning_point || separation >= half_pi;
            const T lower_bound = turned ? b_critical : b_min;
            const T upper_value = use_tanh ? tanh(tangent_residual) : tangent_residual;
            // The critical radial endpoint and the equator-crossing polar endpoint have infinite Mino time.
            const auto residual = [&](T impact) {
                if (impact == b_turn) {
                    return upper_value;
                }
                if (turned && impact == b_critical) {
                    return T{1};
                }
                if (impact == abs(a_) && separation >= half_pi) {
                    return T{-1};
                }
                const T I_u = axialRadialIntegral(impact, u_obs, u_obj, turned, I_u_plus, I_u_minus, I_u_2, I_u_4, I_double,
                                                  du_dgamma, false);
                const T I_mu = axialPolarIntegral(impact, separation, t_mu, false);
                const T value = impact * (I_u - I_mu);
                if (!isfinite(value)) {
                    throw std::domain_error("Non-finite polar residual");
                }
                return use_tanh ? tanh(value) : value;
            };
            const T lower_value = residual(lower_bound);
            // Use the same impact-parameter iteration budget as the equatorial solver.
            constexpr boost::uintmax_t MAX_ITERATIONS = 64;
            boost::uintmax_t max_iteration = MAX_ITERATIONS;
            auto tolerance = boost::math::tools::eps_tolerance<T>();
            const auto bracket = boost::math::tools::toms748_solve(residual, lower_bound, b_turn, lower_value, upper_value,
                                                                   tolerance, max_iteration);
            if (!tolerance(bracket.first, bracket.second)) {
                return StatusCode::MAX_ITERATIONS_EXCEEDED;
            }
            b = std::midpoint(bracket.first, bracket.second);
            const T I_u = axialRadialIntegral(b, u_obs, u_obj, turned, I_u_plus, I_u_minus, I_u_2, I_u_4, I_double, du_dgamma,
                                              true, b == b_turn ? 1. / r_min : T{0});
            const T I_mu = axialPolarIntegral(b, separation, t_mu, true);
            const T delta_gamma = I_mu - I_u;
            const T angle_tolerance = std::max(absolute_accuracy * u_obj, relative_accuracy);
            // As at equatorial tangency the impact loses half its significant digits.
            constexpr T TURN_ERROR_FACTOR = 8.;
            const T root_epsilon = boost::math::tools::root_epsilon<T>();
            if (!isfinite(delta_gamma) || b * abs(delta_gamma) > std::max(angle_tolerance, TURN_ERROR_FACTOR * root_epsilon)) {
                return StatusCode::NUMERIC_ERROR;
            }
            const T P = 1. + a2_ * power2(u_obj);
            const T horizon_time =
                a2_ == 1. ? 4. * I_double : 2. * (u_minus_1_ * I_u_minus - u_plus_1_ * I_u_plus) / sqrt_delta_a2_;
            dragging_angle = a2_ == 1. ? 2. * a_ * (I_double + I_u_plus) : a_ * (I_u_minus - I_u_plus) / sqrt_delta_a2_;
            affine = -I_u_4 - t_mu;
            photon_emission_time = affine - 2. * I_u_2 - horizon_time;
            if (power2(du_dgamma) < root_epsilon) {
                // Only the radial integrals need the missing segment. The polar integral already ends at the source.
                affine -= delta_gamma / power2(u_obj);
                photon_emission_time -= delta_gamma * (1. / power2(u_obj) + 2. / u_obj + 4. / delta_obj);
                dragging_angle += delta_gamma * 2. * a_ * u_obj / delta_obj;
                du_dgamma += delta_gamma * u_obj * (2. * a2_ * P - power2(b) * (1. - 3. * u_obj + 2. * a2_ * power2(u_obj)));
            }
        }

        // The forward polar momentum has a fixed sign between the two endpoints.
        const int direction = observer_pole ? -observer_pole : object_pole;
        const T p_theta_obs = direction * squareRoot(power2(b) - power2(a_ * sin_obs));
        T p_theta_obj = direction * squareRoot(power2(b) - power2(a_ * sin_obj));
        T phi_obs = 0., phi_obj = phi_object;
        if (observer_pole && b != 0.) {
            phi_obs = phi_object + dragging_angle;
            if (object_pole) {
                // Select the ring ray along the emitter's transverse motion, as in Schwarzschild.
                if (!isfinite(object[6])) {
                    return StatusCode::NUMERIC_ERROR;
                }
                p_theta_obj = object[6] < 0. ? -b : b;
                if (p_theta_obj * direction < 0.) {
                    phi_obs += pi;
                }
            }
            phi_obs = wrapToPi(phi_obs);
        } else if (object_pole && !observer_pole) {
            phi_obj = wrapToPi(-dragging_angle);
        }

        const T P_obs = 1. + a2_ * power2(u_obs);
        const T radial_obs = power2(P_obs) - power2(b * u_obs) * delta_obs;
        if (!(radial_obs > 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T du_obs = sqrt(radial_obs);
        const T scale =
            (power2(P_obs) / delta_obs - power2(a_ * u_obs * sin_obs)) / (1. + a2_ * power2(u_obs * cosTheta(theta_observer)));
        alpha = observer_pole ? b * sin(phi_obs) / du_obs : -2. * a_ * u_obs * sin_obs / (delta_obs * du_obs);
        beta = p_theta_obs * cos(phi_obs) / du_obs;

        photon_observer.clear();
        photon_observer[0] = r_observer * scale;
        photon_observer[1] = r_observer;
        photon_observer[2] = mapTheta(theta_observer);
        photon_observer[3] = phi_obs;
        photon_observer[4] = (scale - 1.) / scale;
        photon_observer[5] = du_obs / (delta_obs * scale);
        photon_observer[6] = p_theta_obs / scale;

        photon_object.clear();
        photon_object[0] = affine * scale;
        photon_object[1] = r_object;
        photon_object[2] = theta_object;
        photon_object[3] = phi_obj;
        photon_object[5] = du_dgamma / delta_obj;
        photon_object[6] = p_theta_obj;
        if (int status = hamiltonianToLagrangian(photon_object); status != StatusCode::SUCCESS) {
            return status;
        }
        photon_object[4] *= scale;
        if (!(scale > 0.) || !isfinite(alpha) || !isfinite(beta) || !isfinite(photon_emission_time) ||
            !std::ranges::all_of(photon_object, boost::math::isfinite<T>) ||
            !std::ranges::all_of(photon_observer, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        return StatusCode::SUCCESS;
    } catch (const std::exception &) {
        return StatusCode::NUMERIC_ERROR;
    }

    using Vector = boost::numeric::ublas::bounded_vector<T, 3>;
    using Matrix = boost::numeric::ublas::bounded_matrix<T, 3, 3>;

    // The polar angle psi is measured about (X_center, 0) in normalized momentum coordinates.
    static Vector oppositionToXYGamma(const Vector &rho_gamma_psi, T X_center) {
        using std::cos, std::sin;
        Vector xy_gamma;
        xy_gamma[0] = X_center + rho_gamma_psi[0] * cos(rho_gamma_psi[2]);
        xy_gamma[1] = rho_gamma_psi[0] * sin(rho_gamma_psi[2]);
        xy_gamma[2] = rho_gamma_psi[1];
        return xy_gamma;
    }

    // Resolve a Cartesian vector along the line of sight, the radius and the tangent of the ring.
    static Vector projectOppositionVector(const Vector &vector, T sin_psi, T cos_psi,
                                          const KerrFastTraceParameters<T> &params) {
        const T Y = params.sin_theta_obs_ * vector[2] - params.mu_obs_ * vector[0];
        Vector projected;
        projected[0] = params.sin_theta_obs_ * vector[0] + params.mu_obs_ * vector[2];
        projected[1] = cos_psi * vector[1] + sin_psi * Y;
        projected[2] = -sin_psi * vector[1] + cos_psi * Y;
        return projected;
    }

    // Differentiate the Cartesian residual. Use a one-sided difference if only one trial is valid.
    int oppositionFiniteDifference(const Vector &rho_gamma_psi, const Vector &residual, std::size_t column, T difference_step,
                                   KerrFastTraceParameters<T> &params, Vector &derivative) const {
        const T X_center = a_ * params.sin_theta_obs_;
        Vector residual_plus, residual_minus, trial = rho_gamma_psi;
        trial[column] += difference_step;
        const int forward_status = photonPositionResidual(oppositionToXYGamma(trial, X_center), residual_plus, nullptr, params);
        trial[column] = rho_gamma_psi[column] - difference_step;
        const int backward_status =
            photonPositionResidual(oppositionToXYGamma(trial, X_center), residual_minus, nullptr, params);
        if (forward_status != StatusCode::SUCCESS && backward_status != StatusCode::SUCCESS) {
            return forward_status;
        }
        if (forward_status != StatusCode::SUCCESS) {
            residual_plus = residual;
        } else if (backward_status != StatusCode::SUCCESS) {
            residual_minus = residual;
        } else {
            difference_step *= 2.;
        }
        derivative = (residual_plus - residual_minus) / difference_step;
        return StatusCode::SUCCESS;
    }

    int solveOppositionCandidate(T initial_rho, T initial_psi, T tolerance, KerrFastTraceParameters<T> &params,
                                 Vector &xy_gamma) const {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::cos, std::hypot, std::isfinite, std::sin;
        constexpr int MAX_OUTER_ITERATIONS = 32;
        constexpr int MAX_INNER_ITERATIONS = 10;
        constexpr T MAX_ANGLE_STEP = 0.5;
        constexpr T INNER_TOLERANCE_RATIO = 0.4;
        constexpr T DIFFERENCE_STEP = 1.e-6;

        const T X_center = a_ * params.sin_theta_obs_;
        Vector rho_gamma_psi, previous_point, bracket_endpoint;
        rho_gamma_psi[0] = initial_rho;
        rho_gamma_psi[1] =
            boost::math::constants::pi<T>() / hypot(X_center + initial_rho * cos(initial_psi), initial_rho * sin(initial_psi));
        rho_gamma_psi[2] = initial_psi;
        T previous_H = 0.;
        bool bracketed = false;
        ublas::permutation_matrix<std::size_t> permutation(3);
        for (int outer = 0; outer < MAX_OUTER_ITERATIONS; ++outer) {
            const T sin_psi = sin(rho_gamma_psi[2]), cos_psi = cos(rho_gamma_psi[2]);
            Vector residual, projected_residual, derivative;
            Matrix jacobian;

            // At fixed psi correct only the longitudinal and radial residuals.
            for (int inner = 0; inner < MAX_INNER_ITERATIONS; ++inner) {
                if (!(rho_gamma_psi[0] > 0.) || !(rho_gamma_psi[1] >= 0.)) {
                    return StatusCode::DOMAIN_ERROR;
                }
                xy_gamma = oppositionToXYGamma(rho_gamma_psi, X_center);
                if (int status = photonPositionResidual(xy_gamma, residual, &jacobian, params); status != StatusCode::SUCCESS) {
                    return status;
                }
                if (ublas::norm_1(residual) <= tolerance) {
                    return completePhoton(xy_gamma, params);
                }
                projected_residual = projectOppositionVector(residual, sin_psi, cos_psi, params);
                // The analytic gamma column moves from index 2 in (X, Y, gamma) to index 1 in (rho, gamma, psi).
                ublas::column(jacobian, 1) = projectOppositionVector(ublas::column(jacobian, 2), sin_psi, cos_psi, params);
                const T rho_step = DIFFERENCE_STEP * std::max(T{1}, rho_gamma_psi[0]);
                if (int status = oppositionFiniteDifference(rho_gamma_psi, residual, 0, rho_step, params, derivative);
                    status != StatusCode::SUCCESS) {
                    return status;
                }
                ublas::column(jacobian, 0) = projectOppositionVector(derivative, sin_psi, cos_psi, params);
                if (abs(projected_residual[0]) + abs(projected_residual[1]) < INNER_TOLERANCE_RATIO * tolerance) {
                    break;
                }
                if (inner + 1 == MAX_INNER_ITERATIONS) {
                    return StatusCode::MAX_ITERATIONS_EXCEEDED;
                }
                const T determinant = jacobian(0, 0) * jacobian(1, 1) - jacobian(1, 0) * jacobian(0, 1);
                if (determinant == 0. || !isfinite(determinant)) {
                    return StatusCode::SINGULAR_MATRIX;
                }
                rho_gamma_psi[0] +=
                    (jacobian(0, 1) * projected_residual[1] - jacobian(1, 1) * projected_residual[0]) / determinant;
                rho_gamma_psi[1] +=
                    (jacobian(1, 0) * projected_residual[0] - jacobian(0, 0) * projected_residual[1]) / determinant;
            }

            // Use a fixed arc length for the psi difference and account for the rotating basis.
            const T psi_step = DIFFERENCE_STEP / rho_gamma_psi[0];
            if (int status = oppositionFiniteDifference(rho_gamma_psi, residual, 2, psi_step, params, derivative);
                status != StatusCode::SUCCESS) {
                return status;
            }
            ublas::column(jacobian, 2) = projectOppositionVector(derivative, sin_psi, cos_psi, params);
            jacobian(1, 2) += projected_residual[2];
            jacobian(2, 2) -= projected_residual[1];

            // Bracket sign changes of the tangential residual H on the unwrapped psi axis.
            if (outer > 0 && std::signbit(previous_H) != std::signbit(projected_residual[2])) {
                bracket_endpoint = previous_point;
                bracketed = true;
            }
            previous_point = rho_gamma_psi;
            previous_H = projected_residual[2];

            // The full Newton step predicts both the angle and the next inner seed.
            // Do not require residual decrease until the fixed-angle correction.
            std::iota(permutation.begin(), permutation.end(), 0);
            if (ublas::lu_factorize(jacobian, permutation) != 0) {
                if (!bracketed) {
                    return StatusCode::SINGULAR_MATRIX;
                }
                rho_gamma_psi = 0.5 * (previous_point + bracket_endpoint);
                continue;
            }
            Vector newton_step = -projected_residual;
            ublas::lu_substitute(jacobian, permutation, newton_step);
            if (abs(newton_step[2]) > MAX_ANGLE_STEP) {
                newton_step *= MAX_ANGLE_STEP / abs(newton_step[2]);
            }
            rho_gamma_psi += newton_step;
            if (bracketed && !(rho_gamma_psi[2] > std::min(previous_point[2], bracket_endpoint[2]) &&
                               rho_gamma_psi[2] < std::max(previous_point[2], bracket_endpoint[2]))) {
                rho_gamma_psi = 0.5 * (previous_point + bracket_endpoint);
            }
        }
        return StatusCode::MAX_ITERATIONS_EXCEEDED;
    }

    int fastTraceNearOpposition(KerrFastTraceParameters<T> &params, T tolerance, Vector &root) const {
        using std::isfinite, std::sqrt;
        constexpr T RELATIVE_TOLERANCE_LIMIT = 1.e-13;
        const T pi = boost::math::constants::pi<T>();
        // Sereno & De Luca (2008), Eqs. (7)-(11): retain the spin shift and the nonrotating radius corrections.
        const T effective_distance = 1. / (params.u_obs_ + params.u_obj_);
        const T einstein_radius = 2. * sqrt(effective_distance);
        const T initial_rho =
            einstein_radius + 15. * pi / 32. +
            (4. + 4. * power2(effective_distance) * params.u_obs_ * params.u_obj_ - 675. * power2(pi) / 2048.) /
                einstein_radius;
        // The angular residual becomes very flat near a caustic.
        tolerance = std::min(tolerance, RELATIVE_TOLERANCE_LIMIT / params.u_obj_);
        // A later trial can fail or converge to a later image. Keep its cache separate from the winning ray.
        KerrFastTraceParameters<T> candidate(this, params.r_, params.r2_, params.u_obs_, params.u_obj_, params.mu_obs_,
                                             params.mu_obj_, params.theta_obs_, params.sin_theta_obs_, params.iota_,
                                             params.sin_iota_, params.cos_iota_, params.theta_obs_obj_,
                                             params.line_of_sight_axis_);
        params.photon_hit_valid_ = false;
        int status = StatusCode::FAILURE;
        const std::array<T, 4> angle_offsets{0., pi, pi / 2., -pi / 2.};
        for (std::size_t i = 0; i < angle_offsets.size(); ++i) {
            // Try the perpendicular directions only if both geometric seeds failed.
            if (i == 2 && params.photon_hit_valid_) {
                break;
            }
            Vector xy_gamma;
            status = solveOppositionCandidate(initial_rho, params.iota_ + angle_offsets[i], tolerance, candidate, xy_gamma);
            if (status != StatusCode::SUCCESS) {
                continue;
            }
            if (!candidate.photon_hit_valid_ || !isfinite(candidate.t_)) {
                status = StatusCode::NUMERIC_ERROR;
                continue;
            }
            if (!params.photon_hit_valid_ || candidate.t_ > params.t_) {
                root = xy_gamma;
                params.E_ = candidate.E_;
                params.L_ = candidate.L_;
                params.Q_ = candidate.Q_;
                params.t_ = candidate.t_;
                params.tau_ = candidate.tau_;
                params.u_dir_ = candidate.u_dir_;
                params.mu_dir_ = candidate.mu_dir_;
                params.photon_hit_ = candidate.photon_hit_;
                params.photon_hit_valid_ = true;
            }
        }
        return params.photon_hit_valid_ ? StatusCode::SUCCESS : status;
    }

    // Invert the polar integral and retain the Jacobi arguments for the time integral.
    int polarInverseIntegral(T l, T q2, T mu_obs, T dmu_dgamma_obs, T gamma, T &mu_f, T &dmu_dgamma, T &phi_mu, T &A_mu, T &k,
                             T &psi, T &sn, T &sn_product, T &a2_M_minus) const {
        using boost::math::ellint_1, boost::math::ellint_3;
        using std::abs, std::atan2, std::hypot, std::isfinite, std::sqrt;
        const T c = (a_ + l) * (a_ - l) - q2;
        const T curvature = 2. * a2_ * power2(mu_obs) - c;
        const T a2_delta_M = hypot(curvature, 2. * a_ * dmu_dgamma_obs);
        if (gamma == 0. || (dmu_dgamma_obs == 0. && (mu_obs == 0. || a2_delta_M == 0.))) {
            mu_f = mu_obs;
            dmu_dgamma = dmu_dgamma_obs;
            A_mu = k = psi = sn = sn_product = a2_M_minus = 0.;
            phi_mu = l * gamma / (1. - power2(mu_obs));
            return StatusCode::SUCCESS;
        }
        // Work with a^2 M_+ and a^2 M_- to keep the Schwarzschild limit regular.
        const T a2_M_plus = c < 0. ? 2. * a2_ * q2 / (a2_delta_M - c) : 0.5 * (a2_delta_M + c);
        a2_M_minus = c > 0. ? -2. * a2_ * q2 / (a2_delta_M + c) : 0.5 * (c - a2_delta_M);
        const T amplitude2 = c < 0. ? 2. * q2 / (a2_delta_M - c) : a2_M_plus / a2_;
        const T complement = amplitude2 > 0.5 ? power2(l) / (a2_ - a2_M_minus) : 1. - amplitude2;
        const T amplitude = sign(mu_obs) * sqrt(amplitude2);
        const bool crossing = q2 > 0.;
        const T A_mu2 = crossing ? a2_delta_M : a2_M_plus;
        const T numerator = crossing ? a2_M_plus : a2_delta_M;
        A_mu = sqrt(A_mu2);
        // Delta_M = M_+ - M_- gives 1 - k^2 = |a^2 M_-| / A_mu^2 on either branch.
        // Compute the smaller of k^2 and its complement directly to preserve k = 1 at q2 = 0.
        const T k2 = numerator > 0.5 * A_mu2 ? 1. - abs(a2_M_minus) / A_mu2 : numerator / A_mu2;
        if (!(A_mu > 0.) || !isfinite(amplitude) || !(k2 >= 0. && k2 <= 1.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        // Jacobi addition keeps the initial velocity sign and avoids subtracting two
        // nearly infinite phases for a ray starting near the equatorial separatrix.
        k = sqrt(k2);
        const T z = A_mu * gamma;
        const T pi = boost::math::constants::pi<T>();
        const T period = k < 1. ? 2. * ellint_1(k) : std::numeric_limits<T>::infinity();
        const T half_cycles = std::floor(z / period + 0.5);
        const T reduced = k < 1. ? z - half_cycles * period : z;
        T cn, dn;
        sn = boost::math::jacobi_elliptic(k, reduced, &cn, &dn);
        psi = atan2(sn, cn) + half_cycles * pi;
        if (std::fmod(half_cycles, T{2}) != 0.) {
            cn = -cn;
            sn = -sn;
        }
        const T psi0 = crossing
                           ? atan2(-sign(amplitude) * dmu_dgamma_obs, abs(mu_obs) * sqrt(a2_ * power2(mu_obs) - a2_M_minus))
                           : 0.5 * atan2(-2. * abs(a_) * sign(amplitude) * dmu_dgamma_obs, curvature);
        const T sn0 = std::sin(psi0), cn0 = crossing ? mu_obs / amplitude : std::cos(psi0);
        const T dn0 = crossing ? sqrt((a2_ * power2(mu_obs) - a2_M_minus) / a2_delta_M) : mu_obs / amplitude;
        const T denominator = power2(dn) + k2 * power2(sn * cn0);
        const T snf = (sn0 * cn * dn + sn * cn0 * dn0) / denominator;
        const T cnf = (cn0 * cn - sn0 * sn * dn0 * dn) / denominator;
        const T dnf = (dn0 * dn - k2 * sn0 * sn * cn0 * cn) / denominator;
        if (crossing) {
            mu_f = amplitude * cnf;
            dmu_dgamma = -A_mu * amplitude * snf * dnf;
        } else {
            mu_f = amplitude * dnf;
            dmu_dgamma = -A_mu * amplitude * k2 * snf * cnf;
        }

        // Legendre addition theorems (DLMF 19.11). Integrate over the increment
        // starting at zero, then translate by the initial phase.
        sn_product = sn0 * sn * snf;
        if (l == 0.) {
            // Longitude changes by pi at each axis crossing.
            const T z0 = k == 1. ? std::asinh(std::tan(psi0)) : ellint_1(k, psi0);
            const T crossings = k == 1. ? T(z0 < 0. && z0 + z >= 0.) : std::floor((z0 + z) / period) - std::floor(z0 / period);
            phi_mu = pi * crossings;
        } else {
            const T n = -amplitude2 * (crossing ? 1. : k2) / complement;
            const T scale = abs(l) / (A_mu * complement);
            const T integral_pi = k == 1. ? abs(l) * gamma + atan2(A_mu * sn, abs(l)) : scale * ellint_3(k, n, psi);
            phi_mu = sign(l) * (integral_pi - atan2(-n * scale * sn_product, 1. - n * (1. - cn0 * cn * cnf)));
        }
        return isfinite(phi_mu) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
    }

    // Complete each converged ray before comparing emission times.
    int completePhoton(const Vector &xy_gamma, KerrFastTraceParameters<T> &params) const try {
        namespace ublas = boost::numeric::ublas;
        using std::acos, std::isfinite, std::sqrt;
        if (params.kerr_ != this || !params.integrals_valid_ || !std::ranges::equal(xy_gamma, params.xy_gamma_)) {
            return StatusCode::INVALID_ARGUMENT;
        }
        const T gamma = xy_gamma[2];
        T I_u_2, I_u_4;
        if (params.u_turn_ == 0.) {
            // For gamma = 0 or U = 1 the subtracted integrals vanish.
            using std::log;
            I_u_2 = log(params.u_f_);
            I_u_4 = -1. / params.u_f_;
        } else {
            const bool turned = params.du_dgamma_ < 0.;
            I_u_2 =
                radialPathIntegral(-2, 0., 1., params.u_obs_, params.u_integral_end_, params.u_turn_, turned, params.r_roots_,
                                   params.root_num_, params.m_, params.quadratic1_, params.quadratic2_, true) +
                params.delta_gamma_ / params.u_integral_end_;
            I_u_4 =
                radialPathIntegral(-4, 0., 1., params.u_obs_, params.u_integral_end_, params.u_turn_, turned, params.r_roots_,
                                   params.root_num_, params.m_, params.quadratic1_, params.quadratic2_, true) +
                params.delta_gamma_ / power2(params.u_integral_end_);
        }
        T t_mu;
        if (params.A_mu_ == 0.) {
            t_mu = a2_ * power2(params.mu_f_) * gamma;
        } else {
            const T integral_e = params.k_mu_ == 1. ? params.sn_mu_ : boost::math::ellint_2(params.k_mu_, params.psi_mu_);
            t_mu = params.A_mu_ * (integral_e - power2(params.k_mu_) * params.sn_product_) +
                   (params.q2_ > 0. ? params.a2_M_minus_ * gamma : 0.);
        }
        const T affine = -I_u_4 - t_mu;
        T emission_time = affine - 2. * I_u_2;
        if (a2_ == 1.) {
            emission_time -= 2. * ((2. - a_ * params.l_) * params.I_double_ - a_ * params.l_ * params.I_u_plus_);
        } else {
            emission_time -= 2. * u_r_ *
                             ((a_ * (a_ - params.l_) + power2(u_plus_1_)) * params.I_u_plus_ -
                              (a_ * (a_ - params.l_) + power2(u_minus_1_)) * params.I_u_minus_);
        }
        ublas::bounded_vector<T, 8> photon;
        photon[0] = affine;
        photon[1] = 1. / params.u_f_;
        photon[2] = params.mu_f_ < 0. ? -acos(-params.mu_f_) : acos(params.mu_f_);
        photon[3] = params.phi_f_;
        photon[4] = 0.;
        photon[5] = params.du_dgamma_ / (1. - 2. * params.u_f_ + a2_ * power2(params.u_f_));
        photon[6] = params.dmu_dgamma_ / sqrt((1. - params.mu_f_) * (1. + params.mu_f_));
        photon[7] = params.l_;
        if (!isfinite(emission_time) || !std::ranges::all_of(photon, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        params.E_ = 1.;
        params.L_ = params.l_;
        params.Q_ = params.q2_;
        params.t_ = emission_time;
        params.tau_ = photon[0];
        params.u_dir_ = -sign(params.du_dgamma_);
        params.mu_dir_ = -sign(params.dmu_dgamma_);
        params.photon_hit_ = photon;
        params.photon_hit_valid_ = true;
        return StatusCode::SUCCESS;
    } catch (const std::domain_error &) {
        return StatusCode::DOMAIN_ERROR;
    } catch (const std::overflow_error &) {
        return StatusCode::NUMERIC_ERROR;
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

    /// X = -L_z/(E sin(theta_obs)), Y = p_theta_obs/E. The third Jacobian column is the
    /// backward Cartesian tangent. Only the most recent successful evaluation can be completed.
    /// @param xy_gamma Screen parameters X and Y and elapsed Mino time.
    /// @param[out] residual Cartesian endpoint minus target.
    /// @param[out] jacobian If non-null, receives the tangent in column 2 only.
    /// @param[in,out] params Tracing inputs and cached integrals for the current ray.
    static int photonPositionResidual(const Vector &xy_gamma, Vector &residual, Matrix *jacobian,
                                      KerrFastTraceParameters<T> &params) try {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::acos, std::cos, std::isfinite, std::sin, std::sqrt;
        params.integrals_valid_ = false;
        const T X = xy_gamma[0], Y = xy_gamma[1], gamma = xy_gamma[2];
        if (!std::ranges::all_of(xy_gamma, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (!params.kerr_ || gamma < 0. || !(params.u_obj_ > 0.) || !(params.u_obs_ > 0.)) {
            return StatusCode::INVALID_ARGUMENT;
        }
        const auto &metric = *params.kerr_;
        const T a = metric.a_, a2 = metric.a2_;
        if (!(params.u_obs_ < metric.u_plus_) || !(abs(params.mu_obs_) < 1.) || poleSign(params.theta_obs_) != 0) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T l = -X * params.sin_theta_obs_;
        const T mu_obs = params.theta_obs_ == boost::math::constants::half_pi<T>() ? T{0} : params.mu_obs_;
        const T q2 = power2(Y) + power2(mu_obs) * (power2(X) - a2);
        if (int status = metric.radialInverseIntegral(
                l, q2, params.u_obs_, gamma, params.u_f_, params.du_dgamma_, params.r_roots_, params.root_num_, params.m_,
                params.quadratic1_, params.quadratic2_, params.u_turn_, params.u_integral_end_, params.delta_gamma_,
                params.I_u_plus_, params.I_u_minus_, params.I_double_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        T phi_mu;
        if (int status = metric.polarInverseIntegral(l, q2, mu_obs, params.sin_theta_obs_ * Y, gamma, params.mu_f_,
                                                     params.dmu_dgamma_, phi_mu, params.A_mu_, params.k_mu_, params.psi_mu_,
                                                     params.sn_mu_, params.sn_product_, params.a2_M_minus_);
            status != StatusCode::SUCCESS) {
            return status;
        }
        if (!(abs(params.mu_f_) < 1.)) {
            return StatusCode::DOMAIN_ERROR;
        }

        const T r = 1. / params.u_f_, sin_theta = sqrt((1. - params.mu_f_) * (1. + params.mu_f_)),
                delta = 1. - 2. * params.u_f_ + a2 * power2(params.u_f_);
        T phi = l * gamma - phi_mu;
        if (a2 == 1.) {
            // Coalescing horizon poles have a finite partial fraction expansion in 1/(1-u).
            phi -= a * ((2. - a * l) * params.I_double_ - 2. * (a * l - 1.) * params.I_u_plus_);
        } else {
            phi -= metric.u_r_ * ((l * metric.u_plus_1_ + 2. * (a - l)) * params.I_u_plus_ -
                                  (l * metric.u_minus_1_ + 2. * (a - l)) * params.I_u_minus_);
        }
        const T along = cos(params.theta_obs_obj_) / params.u_obj_;
        const T transverse = sin(params.theta_obs_obj_) / params.u_obj_;
        residual[0] =
            r * sin_theta * cos(phi) - (along * params.sin_theta_obs_ - transverse * params.sin_iota_ * params.mu_obs_);
        residual[1] = r * sin_theta * sin(phi) - transverse * params.cos_iota_;
        residual[2] = r * params.mu_f_ - params.mu_obj_ / params.u_obj_;
        if (!std::ranges::all_of(residual, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        if (jacobian) {
            ublas::bounded_vector<T, 8> tangent;
            tangent[0] = tangent[4] = 0.;
            tangent[1] = r;
            tangent[2] = params.mu_f_ < 0. ? -acos(-params.mu_f_) : acos(params.mu_f_);
            tangent[3] = phi;
            tangent[5] = -params.du_dgamma_ * r * r;
            tangent[6] = -params.dmu_dgamma_ / sin_theta;
            tangent[7] = -l / power2(sin_theta) - a * params.u_f_ * (2. - a * l * params.u_f_) / delta;
            sphericalToCartesian(tangent);
            for (std::size_t i = 0; i < 3; ++i) {
                if (!isfinite(tangent[i + 5])) {
                    return StatusCode::NUMERIC_ERROR;
                }
                (*jacobian)(i, 2) = tangent[i + 5];
            }
        }
        params.xy_gamma_ = xy_gamma;
        params.l_ = l;
        params.q2_ = q2;
        params.phi_f_ = phi;
        params.integrals_valid_ = true;
        return StatusCode::SUCCESS;
    } catch (const std::domain_error &) {
        return StatusCode::DOMAIN_ERROR;
    } catch (const std::overflow_error &) {
        return StatusCode::NUMERIC_ERROR;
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
    T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1, T y2,
                   T y3) const override {
        using std::cos, std::sin;
        const T r = position[1], r2 = power2(r), Delta = r2 - 2. * r + a2_, rho2 = r2 + a2_ * power2(cos(position[2])),
                r_rho_2 = 2. * r / rho2, sin2_theta = power2(sin(position[2]));
        return (r_rho_2 - 1.) * x0 * y0 - r_rho_2 * a_ * sin2_theta * (x0 * y3 + x3 * y0) + (rho2 / Delta) * x1 * y1 +
               rho2 * x2 * y2 + ((r2 + a2_) * sin2_theta + r_rho_2 * a2_ * sin2_theta * sin2_theta) * x3 * y3;
    }
    // [MET-06] formulas/met/metric.py
    int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::cos, std::sin;
        const T theta = mapTheta(y[2]), r2 = power2(y[1]);
        const T Delta = r2 - 2. * y[1] + a2_, rho2 = r2 + a2_ * power2(cos(theta));
        if (rho2 == 0. || Delta == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        const T dt_dtau = 1. / y[4], sin2_theta = power2(sin(theta)), r_rho_2 = 2. * y[1] / rho2;
        y[2] = theta;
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
        if (poleSign(y[2]) != 0 && non_zero_p_phi) {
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
                  const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon_object,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &photon_emission_time, T absolute_accuracy,
                  T relative_accuracy, const InfraContext &infra_context) const override {
        namespace ublas = boost::numeric::ublas;
        using std::cos, std::hypot, std::isfinite, std::sin;
        if (!(r_observer > u_plus_1_) || !(r_object > u_plus_1_)) {
            return StatusCode::FALL_INTO_BLACK_HOLE;
        }
        if (a_ == 0.) {
            // At the antipode an Einstein ring makes the 3D Jacobian singular. Use the
            // spherical solver's image convention and convert impact to screen radius.
            const int status =
                Schwarzschild<T>{}.fastTrace(r_observer, theta_observer, sin_theta_observer, cos_theta_observer, r_object,
                                             theta_object, phi_object, object, alpha, beta, photon_object, photon_observer,
                                             photon_emission_time, absolute_accuracy, relative_accuracy, infra_context);
            if (status != StatusCode::SUCCESS) {
                return status;
            }
            const T radial = 1. - (1. - 2. / r_observer) * power2(hypot(alpha, beta) / r_observer);
            if (!(radial > 0.)) {
                return StatusCode::DOMAIN_ERROR;
            }
            const T scale = 1. / std::sqrt(radial);
            alpha *= scale;
            beta *= scale;
            return StatusCode::SUCCESS;
        }
        if (poleSign(theta_observer) != 0 || poleSign(theta_object) != 0) {
            return fastTraceAxial(r_observer, theta_observer, r_object, theta_object, phi_object, object, alpha, beta,
                                  photon_object, photon_observer, photon_emission_time, absolute_accuracy, relative_accuracy);
        }
        const T half_pi = boost::math::constants::half_pi<T>();
        const T mu_obs = std::abs(theta_observer) == half_pi ? T{0} : cos_theta_observer;
        const T mu_obj = std::abs(theta_object) == half_pi ? T{0} : cosTheta(theta_object);
        T iota, sin_iota, cos_iota, separation;
        rotationAngleOfPerpendicularCoordiante(sin_theta_observer, mu_obs, sinTheta(theta_object), mu_obj, sin(phi_object),
                                               cos(phi_object), iota, sin_iota, cos_iota, separation);
        KerrFastTraceParameters<T> params(this, r_observer, power2(r_observer), 1. / r_observer, 1. / r_object, mu_obs, mu_obj,
                                          theta_observer, sin_theta_observer, iota, sin_iota, cos_iota, separation, false);
        // Project the flat-space chord onto the observer's screen and retain the 2D bending correction.
        const T projection = 1. - r_object / r_observer * cos(separation);
        if (!(projection > 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T projected_radius = r_object * sin(separation) / projection;
        const T bending = power3(separation / half_pi);
        const T tolerance = std::max(absolute_accuracy, relative_accuracy * r_object);
        ublas::bounded_vector<T, 3> root;
        const bool near_opposition = separation > half_pi && projected_radius <= bending;
        if (std::abs(theta_observer) == half_pi && std::abs(theta_object) == half_pi) {
            if (int status = fastTraceEquatorial(r_object, phi_object, near_opposition, tolerance, params, root);
                status != StatusCode::SUCCESS) {
                return status;
            }
        } else if (!near_opposition || fastTraceNearOpposition(params, tolerance, root) != StatusCode::SUCCESS) {
            // For small source radii all ring seeds can be captured. Retry with the projected chord.
            const T radius = projected_radius + bending;
            ublas::bounded_vector<T, 3> initial;
            const T initial_impact = radius / hypot(1., radius / r_observer);
            initial[0] = initial_impact * cos_iota;
            initial[1] = initial_impact * sin_iota;
            initial[2] = separation == 0. ? params.u_obj_ - params.u_obs_ : separation / initial_impact;
            DoglegSolver<T, 3, KerrFastTraceParameters<T>> solver(photonPositionResidual, params, 0b100);
            // Near opposition a full first Newton step can jump outside the physical gamma interval.
            int status = solver.set(initial, 0.25 * std::max(T{1}, initial_impact));
            if (status == StatusCode::SUCCESS) {
                status = solver.solve(tolerance, 128);
            }
            if (status != StatusCode::SUCCESS && separation > half_pi) {
                // Retry behind the hole with a spin-displaced projection and an Einstein-ring scale.
                const T x = projected_radius * cos_iota - a_ * sin_theta_observer;
                const T y = projected_radius * sin_iota;
                const T offset = hypot(x, y);
                // Include the first correction to the aligned impact from 4/b + 15 pi/(4 b^2).
                const T impact = 0.5 * offset + hypot(0.5 * offset, 2. * std::sqrt(r_object / projection)) +
                                 15. * boost::math::constants::pi<T>() / 32.;
                const T retry_impact = impact / hypot(1., impact / r_observer);
                initial[0] = offset > 0. ? retry_impact * (x / offset) : retry_impact;
                initial[1] = offset > 0. ? retry_impact * (y / offset) : T{0};
                initial[2] = separation / retry_impact;
                status = solver.set(initial, 0.25 * retry_impact);
                if (status == StatusCode::SUCCESS) {
                    status = solver.solve(tolerance, 128);
                }
            }
            if (status != StatusCode::SUCCESS) {
                return status;
            }
            root = solver.root();
            if (int completion_status = completePhoton(root, params); completion_status != StatusCode::SUCCESS) {
                return completion_status;
            }
        }
        if (!params.photon_hit_valid_) {
            return StatusCode::NUMERIC_ERROR;
        }
        photon_object = params.photon_hit_;
        photon_object[1] = r_object;
        photon_object[2] = theta_object;
        photon_object[3] = phi_object;
        if (int status = hamiltonianToLagrangian(photon_object); status != StatusCode::SUCCESS) {
            return status;
        }
        // Reconstruct the incoming ray at the observer, with -p_t = 1 and positive forward p_r.
        const T X = root[0], Y = root[1], l = -X * sin_theta_observer;
        const T u = params.u_obs_, u2 = u * u, delta = 1. - 2. * u + a2_ * u2;
        const T P = 1. + a_ * (a_ - l) * u2, K = power2(Y) + power2(X + a_ * sin_theta_observer);
        const T radial = P * P - u2 * delta * K;
        if (!(radial > 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T du = std::sqrt(radial);
        // Direct callers use coordinate slopes and dlambda/dt = 1 at the observer.
        alpha = (X - a_ * sin_theta_observer * u * (2. - a_ * l * u) / delta) / du;
        beta = Y / du;
        const T scale =
            ((1. + a2_ * u2) * P / delta + a_ * u2 * (l - a_ * power2(sin_theta_observer))) / (1. + a2_ * power2(mu_obs) * u2);
        photon_object[0] *= scale;
        photon_object[4] *= scale;
        if (!(scale > 0.) || !isfinite(alpha) || !isfinite(beta) || !isfinite(params.t_) ||
            !std::ranges::all_of(photon_object, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        photon_observer[0] = r_observer * scale;
        photon_observer[1] = r_observer;
        photon_observer[2] = mapTheta(theta_observer);
        photon_observer[3] = 0.;
        photon_observer[4] = (scale - 1.) / scale;
        photon_observer[5] = du / (delta * scale);
        photon_observer[6] = Y / scale;
        photon_observer[7] = l / scale;
        photon_emission_time = params.t_;
        return StatusCode::SUCCESS;
    }

    /// Legacy fixed-radius solver off the equatorial plane. Both entries use the same strict equatorial path.
    /// @param r_observer Observer radius.
    /// @param theta_observer Observer polar angle.
    /// @param sin_theta_observer Sine of the observer polar angle.
    /// @param cos_theta_observer Cosine of the observer polar angle.
    /// @param r_object Target radius.
    /// @param theta_object Target polar angle.
    /// @param phi_object Target azimuth.
    /// @param object Target state.
    /// @param[out] alpha Horizontal screen coordinate.
    /// @param[out] beta Vertical screen coordinate.
    /// @param[out] photon Photon state at emission with lambda_obs = r_observer / E.
    /// @param[out] photon_emission_time Emission coordinate time with reception at r_observer + 2 log(r_observer).
    /// @param absolute_accuracy Absolute tracing tolerance.
    /// @param relative_accuracy Relative tolerance passed to the shared tracing path.
    /// @param infra_context Runtime context for tracing.
    int fastTrace2D(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                    const T r_object, const T theta_object, const T phi_object,
                    [[maybe_unused]] const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                    boost::numeric::ublas::bounded_vector<T, 8> &photon, T &photon_emission_time, T absolute_accuracy,
                    [[maybe_unused]] T relative_accuracy, [[maybe_unused]] const InfraContext &infra_context) const {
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
        const T half_pi = boost::math::constants::half_pi<T>();
        if ((abs(theta_observer) == half_pi && abs(theta_object) == half_pi) || poleSign(theta_observer) != 0 ||
            poleSign(theta_object) != 0) {
            ublas::bounded_vector<T, 8> photon_observer;
            return Kerr<T>::fastTrace(r_observer, theta_observer, sin_theta_observer, cos_theta_observer, r_object,
                                      theta_object, phi_object, object, alpha, beta, photon, photon_observer,
                                      photon_emission_time, absolute_accuracy, relative_accuracy, infra_context);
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
            photon[0] = fast_trace_parameters.tau_ / fast_trace_parameters.E_;
            photon[1] = object[1];
            photon[2] = theta_object;
            photon[3] = phi_object;
            if (poleSign(theta_object) != 0) {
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
            photon_emission_time = fast_trace_parameters.t_;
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
        if (y[7] == 0.) {
            return power2(y[6]) + power2(cos(y[2])) * (a2_ * (mu2 - power2(1. - y[4])));
        } else if (poleSign(y[2]) != 0) {
            throw std::domain_error("Non-zero angular momentum with sin(theta) == 0.");
        }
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
        T roots[2];
        const int root_num = polySolveQuadratic(a, b, c, roots);
        if (root_num == 0) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T coefficient = roots[root_num == 2 && a > 0. ? 1 : 0];
        if (!isfinite(coefficient) || coefficient <= 0.) {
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
        system = nullptr;
        if (dynamics == DynamicalSystem::LAGRANGIAN) {
            if (motion == MotionMode::GEODESIC) {
                system = [a = this->a_, a2 = this->a2_, time](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                                              boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    const T r = y[1], r2 = power2(r), a2_r2 = a2 + r2;
                    const T sin_theta = sinTheta(y[2]), cos_theta = cosTheta(y[2]), sin2_theta = power2(sin_theta),
                            sin_theta_cos_theta = sin_theta * cos_theta;
                    const T Delta = r2 - 2. * r + a2, Delta_1 = 1. / Delta;
                    const T a2_cos2_theta = a2 * power2(cos_theta), rho2 = r2 + a2_cos2_theta, rho_2 = 1. / rho2,
                            r2_a2_cos2_theta = r2 - a2_cos2_theta;
                    // b = (dt - a sin^2(theta) dphi) / (rho^2 ds), with s = t or tau.
                    T b;
                    if (time == TimeSystem::T) {
                        b = (1. - a * sin2_theta * y[7]) * rho_2;
                    } else {
                        b = (y[4] - a * sin2_theta * y[7]) * rho_2;
                    }
                    const T c = a * b;
                    // d = Gamma^t_{mu nu} (dx^mu/ds) (dx^nu/ds).
                    const T d = 2. * rho_2 *
                                (Delta_1 * y[5] * (a2_r2 * r2_a2_cos2_theta * b - 2. * r2 * a * sin2_theta * y[7]) -
                                 2. * a * r * sin_theta_cos_theta * c * y[6]);
                    const T dr2_Delta = power2(y[5]) * Delta_1, dtheta2 = power2(y[6]), dphi2 = power2(y[7]);
                    dydt[0] = y[4];
                    dydt[1] = y[5];
                    dydt[2] = y[6];
                    dydt[3] = y[7];
                    dydt[5] = rho_2 * (Delta * (r * (dtheta2 + sin2_theta * dphi2) - r2_a2_cos2_theta * power2(b)) +
                                       (r2_a2_cos2_theta - r * a2 * sin2_theta) * dr2_Delta +
                                       2. * a2 * sin_theta_cos_theta * y[5] * y[6]);
                    dydt[6] = rho_2 * (sin_theta_cos_theta *
                                           (2. * r * c * (c - 2. * y[7]) + a2_r2 * dphi2 + a2 * (dtheta2 - dr2_Delta)) -
                                       2. * r * y[5] * y[6]);
                    if (time == TimeSystem::T) {
                        dydt[4] = d * y[4];
                        dydt[5] += d * y[5];
                        dydt[6] += d * y[6];
                    } else {
                        dydt[4] = -d;
                    }
                    const T rho_4 = power2(rho_2);
                    if (poleSign(y[2]) != 0) {
                        const T polar_term = (a2 - 3. * r2) * rho_2 * y[5];
                        if (time == TimeSystem::T) {
                            dydt[7] = 2. * a * rho_4 * polar_term;
                        } else {
                            dydt[7] = 2. * a * rho_4 * (polar_term * y[4] + r * dydt[4]);
                        }
                    } else {
                        const T cot_theta = cos_theta / sin_theta, rho4 = power2(rho2);
                        const T e = -2. * a * r2_a2_cos2_theta * Delta_1, f = 4. * a * r * cot_theta;
                        if (time == TimeSystem::T) {
                            dydt[7] =
                                (e * y[5] + f * y[6] -
                                 2. * Delta_1 * (r * rho4 - 2. * r2 * rho2 - r2_a2_cos2_theta * a2 * sin2_theta) * y[5] * y[7] -
                                 2. * cot_theta * (rho4 + 2. * a2 * r * sin2_theta) * y[6] * y[7]) *
                                    rho_4 +
                                d * y[7];
                        } else {
                            dydt[7] =
                                (e * y[4] * y[5] + f * y[4] * y[6] -
                                 2. * Delta_1 * (r * rho4 - 2. * r2 * rho2 - r2_a2_cos2_theta * a2 * sin2_theta) * y[5] * y[7] -
                                 2. * cot_theta * (rho4 + 2. * a2 * r * sin2_theta) * y[6] * y[7]) *
                                rho_4;
                        }
                    }
                };
                return StatusCode::SUCCESS;
            }
            if (motion == MotionMode::CIRCULAR) {
                system = [](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                            boost::numeric::ublas::bounded_vector<T, 8> &dydt, T) {
                    dydt[0] = y[4];
                    dydt[1] = 0.;
                    dydt[2] = 0.;
                    dydt[3] = y[7];
                    dydt[4] = 0.;
                    dydt[5] = 0.;
                    dydt[6] = 0.;
                    dydt[7] = 0.;
                };
                return StatusCode::SUCCESS;
            }
            if (time != TimeSystem::T) {
                return StatusCode::NOT_IMPLEMENTED;
            }
            if (motion == MotionMode::CONICAL) {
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
        } else if (motion == MotionMode::GEODESIC) {
            system = [a = this->a_, time](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                          boost::numeric::ublas::bounded_vector<T, 8> &dydt, [[maybe_unused]] T t) {
                const T E = 1. - y[4], E2 = power2(E), L = y[7];
                const T r = y[1], r2 = power2(r), a2 = power2(a), pr2 = power2(y[5]);
                const T sin_theta = sinTheta(y[2]), sin2_theta = power2(sin_theta), cos_theta = cosTheta(y[2]);
                const T a2_cos2_theta = a2 * power2(cos_theta), rho2 = r2 + a2_cos2_theta, rho_2 = 1. / rho2;
                const T Delta = r2 + a2 - 2. * r;
                // b = P / Delta - E, evaluated without subtracting nearly equal terms at large r.
                const T b = (2. * r * E - a * L) / Delta, b2 = power2(b);
                T Phi_theta = 0.;
                if (L != 0.) {
                    if (poleSign(y[2]) != 0) {
                        throw std::domain_error("Non-zero angular momentum with sin(theta) == 0.");
                    }
                    Phi_theta = L / sin2_theta;
                }
                const T c = power2(y[6]) + L * Phi_theta - Delta * b2;
                const T d = (2. * r * E2 - Delta * pr2 - c) * rho_2; // -2H - E^2
                const T rho2_ut = E * rho2 + 2. * r * (E + b);
                T factor;
                if (time == TimeSystem::T) {
                    factor = 1. / rho2_ut;
                    dydt[0] = rho2 * factor; // dlambda/dt
                } else {
                    factor = rho_2;
                    dydt[0] = rho2_ut * factor; // dt/dlambda
                }
                dydt[1] = Delta * y[5] * factor;
                dydt[2] = y[6] * factor;
                dydt[3] = (a * b + Phi_theta) * factor;
                dydt[4] = 0.;
                dydt[5] = (2. * E * b - (r - 1.) * b2 +
                           ((a2_cos2_theta - r2) * (E2 + pr2) + r * (c + a2 * sin2_theta * pr2)) * rho_2) *
                          factor;
                dydt[6] = (a2 * d * sin_theta + Phi_theta * (Phi_theta * sin_theta)) * cos_theta * factor;
                dydt[7] = 0.;
            };
            return StatusCode::SUCCESS;
        }
        return StatusCode::NOT_IMPLEMENTED;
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
    // Intermediate results belong to the last successful position evaluation.
    boost::numeric::ublas::bounded_vector<T, 3> xy_gamma_;
    bool integrals_valid_ = false;
    T l_, q2_, phi_f_;

    // Radial inverse and the factorization used for the remaining time integrals.
    std::array<T, 4> r_roots_;
    int root_num_;
    T m_, quadratic1_, quadratic2_;
    T u_f_, du_dgamma_, u_turn_, u_integral_end_, delta_gamma_;
    T I_u_plus_, I_u_minus_, I_double_;

    // Polar inverse and Jacobi addition terms.
    T mu_f_, dmu_dgamma_, A_mu_, k_mu_, psi_mu_, sn_mu_, sn_product_, a2_M_minus_;

    /// Hamiltonian endpoint of the last completed photon.
    boost::numeric::ublas::bounded_vector<T, 8> photon_hit_;
    bool photon_hit_valid_ = false;
    KerrFastTraceParameters(const Kerr<T> *kerr, T r, T r2, T u_obs, T u_obj, T mu_obs, T mu_obj, T theta_obs, T sin_theta_obs,
                            T iota, T sin_iota, T cos_iota, T theta_obs_obj, bool line_of_sight_axis)
        : kerr_(kerr), r_(r), r2_(r2), u_obs_(u_obs), u_obj_(u_obj), mu_obs_(mu_obs), mu_obj_(mu_obj), theta_obs_(theta_obs),
          sin_theta_obs_(sin_theta_obs), iota_(iota), sin_iota_(sin_iota), cos_iota_(cos_iota), theta_obs_obj_(theta_obs_obj),
          line_of_sight_axis_(line_of_sight_axis), turning_point_branch_(-1) {}
};
} // namespace sbody
