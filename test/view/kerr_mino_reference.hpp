/**
 * @file
 * @brief Segmented Kerr ray integration for checking direct Mino-time endpoints.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <utility>

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/scalar.hpp"
#include "metric/kerr.hpp"

namespace sbody::test {
template <typename T>
class KerrMinoReference final : public Kerr<T> {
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
    using Kerr<T>::Kerr;

    /**
     * @brief Segmented reference for comparison with the direct Jacobi endpoint at gamma.
     * @param alpha_beta_gamma Screen coordinates and nonnegative normalized Mino time.
     * @param[out] residual Cartesian endpoint minus target, including for a miss.
     * @param[out] jacobian Optional output for column 2 only, at fixed screen coordinates.
     * @param[in,out] params Tracing inputs and cached Hamiltonian endpoint and signed time from the observer.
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
        const auto *reference = dynamic_cast<const KerrMinoReference *>(params.kerr_);
        if (!reference || gamma < 0. || !(params.u_obj_ > 0.) || !(params.u_obs_ > 0.)) {
            return StatusCode::INVALID_ARGUMENT;
        }
        const auto &metric = *reference;
        const T a = metric.a_, a2 = metric.a2_;
        if (!(params.u_obs_ < metric.u_plus_) || !(abs(params.mu_obs_) < 1.) || poleSign(params.theta_obs_) != 0) {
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
        T phi = 0., affine = photon[0], delay = 0.;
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
        params.t_ = time + delay;
        params.tau_ = affine;
        params.u_dir_ = -sign(du);
        params.mu_dir_ = -sign(dmu);
        params.photon_hit_ = photon;
        params.photon_hit_valid_ = true;
        return StatusCode::SUCCESS;
    }
};
} // namespace sbody::test
