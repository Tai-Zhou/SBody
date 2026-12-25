/**
 * @file kerr_newman_taub_nut.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-06
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <cmath>
#include <limits>
#include <stdexcept>

#include <boost/math/constants/constants.hpp>

#include "metric/metric.hpp"

namespace sbody {
template <typename T>
class KerrNewmanTaubNUT : public Metric<T> {
  protected:
    const T a_, a2_, a4_;
    const T r_Q_, r_Q2_, r_Q4_; // NOLINT
    const T n_, n2_, n4_;
    const T sqrt_delta_a2_;
    const T u_plus_1_, u_plus_, u_minus_1_, u_minus_, u_r_;

  public:
    KerrNewmanTaubNUT(T spin, T charge, T NUT)
        : a_(spin), a2_(a_ * a_), a4_(a2_ * a2_), r_Q_(0.5 * boost::math::constants::one_div_root_pi<T>() * charge),
          r_Q2_(r_Q_ * r_Q_), r_Q4_(r_Q2_ * r_Q2_), n_(NUT), n2_(n_ * n_), n4_(n2_ * n2_), sqrt_delta_a2_([this]() -> T {
              using std::sqrt;
              const T discriminant = (1. - a_) * (1. + a_) + (n2_ - r_Q2_);
              return discriminant < 0. ? std::numeric_limits<T>::quiet_NaN() : sqrt(discriminant);
          }()),
          u_plus_1_(1. + sqrt_delta_a2_), u_plus_(1. / u_plus_1_), u_minus_1_((a2_ + r_Q2_ - n2_) * u_plus_),
          u_minus_(u_minus_1_ == 0. ? std::numeric_limits<T>::infinity() : 1. / u_minus_1_),
          u_r_(sqrt_delta_a2_ == 0. ? -std::numeric_limits<T>::infinity() : -0.5 / sqrt_delta_a2_) {}
    std::string name() const override { return "Kerr-Newman-Taub-NUT"; }
    int metricTensor(const boost::numeric::ublas::bounded_vector<T, 8> &position,
                     boost::numeric::ublas::bounded_matrix<T, 4, 4> &metric) const override {
        const T r = position[1], s2 = power2(sinTheta(position[2])), c = cosTheta(position[2]);
        if (n_ != 0. && poleSign(position[2]) != 0) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T w = n_ + a_ * c, sigma = r * r + w * w;
        const T delta = r * (r - 2.) + a2_ + r_Q2_ - n2_;
        if (sigma == 0. || delta == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        // Symmetric Misner strings. Expand g_tphi to retain the spin term at large r.
        const T chi = a_ * s2 - 2. * n_ * c, h = (2. * (r + n_ * w) - r_Q2_) / sigma;
        metric.clear();
        metric(0, 0) = (a2_ * s2 - delta) / sigma;
        metric(0, 3) = metric(3, 0) = -2. * n_ * c - chi * h;
        metric(1, 1) = sigma / delta;
        metric(2, 2) = sigma;
        metric(3, 3) = (r * r + a2_ + n2_) * s2 - chi * metric(0, 3);
        return StatusCode::SUCCESS;
    }
    T dotProduct4D(const boost::numeric::ublas::bounded_vector<T, 8> &position, T x0, T x1, T x2, T x3, T y0, T y1, T y2,
                   T y3) const override {
        boost::numeric::ublas::bounded_matrix<T, 4, 4> g;
        if (metricTensor(position, g) != StatusCode::SUCCESS) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        return g(0, 0) * x0 * y0 + g(0, 3) * (x0 * y3 + x3 * y0) + g(1, 1) * x1 * y1 + g(2, 2) * x2 * y2 + g(3, 3) * x3 * y3;
    }
    int lagrangianToHamiltonian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        boost::numeric::ublas::bounded_matrix<T, 4, 4> g;
        if (int status = metricTensor(y, g); status != StatusCode::SUCCESS) {
            return status;
        }
        if (y[4] == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        // Keep 1 + p_t accurate when both the potential and 1 - dlambda/dt are small.
        const T ut = 1. / y[4], w = n_ + a_ * cosTheta(y[2]);
        const T h = (2. * (y[1] + n_ * w) - r_Q2_) / g(2, 2);
        y[4] = (y[4] - 1. + h + g(0, 3) * y[7]) * ut;
        y[5] *= g(1, 1) * ut;
        y[6] *= g(2, 2) * ut;
        y[7] = (g(0, 3) + g(3, 3) * y[7]) * ut;
        return StatusCode::SUCCESS;
    }
    int hamiltonianToLagrangian(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        boost::numeric::ublas::bounded_matrix<T, 4, 4> g;
        if (int status = metricTensor(y, g); status != StatusCode::SUCCESS) {
            return status;
        }
        const T delta = g(2, 2) / g(1, 1), det = delta * power2(sinTheta(y[2]));
        const T E = 1. - y[4], L = y[7], numerator = g(3, 3) * E + g(0, 3) * L;
        if (poleSign(y[2]) != 0 || det == 0. || numerator == 0.) {
            return StatusCode::DIVISION_BY_ZERO;
        }
        y[4] = det / numerator;
        y[5] *= y[4] / g(1, 1);
        y[6] *= y[4] / g(2, 2);
        y[7] = -(g(0, 3) * E + g(0, 0) * L) / numerator;
        return StatusCode::SUCCESS;
    }
    int fastTrace(const T r_observer, const T theta_observer, const T sin_theta_observer, const T cos_theta_observer,
                  const T r_object, const T theta_object, const T phi_object,
                  [[maybe_unused]] const boost::numeric::ublas::bounded_vector<T, 8> &object, T &alpha, T &beta,
                  boost::numeric::ublas::bounded_vector<T, 8> &photon_object,
                  [[maybe_unused]] boost::numeric::ublas::bounded_vector<T, 8> &photon_observer, T &photon_emission_time,
                  T absolute_accuracy, T relative_accuracy, const InfraContext &infra_context) const override {
        return StatusCode::FAILURE;
    }
    T energy(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time, DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            return 1. - y[4];
        }
        const bool coordinate_time = time == TimeSystem::T;
        const T pt = dotProduct4D(y, 1., 0., 0., 0., coordinate_time ? T{1.} : y[4], y[5], y[6], y[7]);
        return coordinate_time ? -pt / y[4] : -pt;
    }
    T angularMomentum(const boost::numeric::ublas::bounded_vector<T, 8> &y, TimeSystem time,
                      DynamicalSystem dynamics) const override {
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            return y[7];
        }
        const bool coordinate_time = time == TimeSystem::T;
        const T L = dotProduct4D(y, 0., 0., 0., 1., coordinate_time ? T{1.} : y[4], y[5], y[6], y[7]);
        return coordinate_time ? L / y[4] : L;
    }
    T carterConstant(const boost::numeric::ublas::bounded_vector<T, 8> &y, const T mu2, TimeSystem time,
                     DynamicalSystem dynamics) const override {
        const T c = cosTheta(y[2]), s = sinTheta(y[2]), nc = n_ * c, w = n_ + a_ * c;
        const T E = energy(y, time, dynamics), L = angularMomentum(y, time, dynamics);
        if (poleSign(y[2]) != 0 && (n_ != 0. || L != 0.)) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        T ptheta = y[6], projected_l;
        if (dynamics == DynamicalSystem::HAMILTONIAN) {
            projected_l = poleSign(y[2]) != 0 ? T{0.} : (L + 2. * nc * E) / s;
        } else {
            const T rate = time == TimeSystem::T ? y[4] : T{1.};
            const T vt = time == TimeSystem::T ? T{1.} : y[4];
            ptheta *= (power2(y[1]) + w * w) / rate;
            // Evaluate (L + 2 n cos(theta) E) / sin(theta) without cancellation near the axis.
            projected_l = s * (((power2(y[1]) + a2_ + n2_) * y[7] - a_ * vt) / rate + a_ * E);
        }
        // Q = K - (L - a E)^2, expanded to preserve small Q near the equator.
        return ptheta * ptheta + mu2 * w * w + c * c * (power2(projected_l) - a2_ * E * E) + 4. * nc * E * (L + (nc - a_) * E);
    }
    int normalizeTimelikeGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y) const override {
        using std::isfinite, std::sqrt;
        const T rate2 = -dotProduct4D(y, 1., y[5], y[6], y[7], 1., y[5], y[6], y[7]);
        if (!isfinite(rate2) || rate2 <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = sqrt(rate2);
        return StatusCode::SUCCESS;
    }
    int normalizeNullGeodesic(boost::numeric::ublas::bounded_vector<T, 8> &y, T frequency = 1.) const override {
        using std::isfinite, std::sqrt;
        if (!isfinite(frequency) || frequency <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        boost::numeric::ublas::bounded_matrix<T, 4, 4> g;
        if (int status = metricTensor(y, g); status != StatusCode::SUCCESS) {
            return status;
        }
        // Solve A k^2 + 2 B k + C = 0 without reversing the supplied spatial direction.
        const T A = g(1, 1) * power2(y[5]) + g(2, 2) * power2(y[6]) + g(3, 3) * power2(y[7]);
        const T B = g(0, 3) * y[7], C = g(0, 0), discriminant = B * B - A * C;
        if (discriminant < 0. || (A == 0. && B == 0.)) {
            return StatusCode::DOMAIN_ERROR;
        }
        const T root = sqrt(discriminant);
        const T k = A == 0. ? -C / (2. * B) : (B > 0. ? -C / (B + root) : (root - B) / A);
        if (!isfinite(k) || k <= 0.) {
            return StatusCode::DOMAIN_ERROR;
        }
        y[4] = frequency;
        y[5] *= k;
        y[6] *= k;
        y[7] *= k;
        return StatusCode::SUCCESS;
    }
    int getIntegrationSystem(std::function<void(const boost::numeric::ublas::bounded_vector<T, 8> &,
                                                boost::numeric::ublas::bounded_vector<T, 8> &, T)> &system,
                             TimeSystem time, DynamicalSystem dynamics,
                             MotionMode motion = MotionMode::GEODESIC) const override {
        system = nullptr;
        if (motion != MotionMode::GEODESIC) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        system = [*this, time, dynamics](const boost::numeric::ublas::bounded_vector<T, 8> &y,
                                         boost::numeric::ublas::bounded_vector<T, 8> &dy, T) {
            boost::numeric::ublas::bounded_matrix<T, 4, 4> g;
            if (poleSign(y[2]) != 0 || metricTensor(y, g) != StatusCode::SUCCESS) {
                throw std::domain_error("KerrNewmanTaubNUT: singular geodesic coordinates");
            }
            const T r = y[1], s = sinTheta(y[2]), c = cosTheta(y[2]), s2 = s * s;
            const T w = n_ + a_ * c, chi = a_ * s2 - 2. * n_ * c, A = r * r + a2_ + n2_;
            const T sigma = g(2, 2), delta = sigma / g(1, 1), det = delta * s2;
            const T h = (2. * (r + n_ * w) - r_Q2_) / sigma;
            const T sigma_r = 2. * r, chi_theta = 2. * s * w, sigma_theta = -a_ * chi_theta;
            const T gtt_r = (2. - h * sigma_r) / sigma, gtt_theta = (-2. * a_ * n_ * s - h * sigma_theta) / sigma;
            const T gtp_r = -chi * gtt_r, gtp_theta = 2. * n_ * s - chi_theta * h - chi * gtt_theta;
            const T gpp_r = 2. * r * s2 - chi * gtp_r;
            const T gpp_theta = 2. * A * s * c - chi_theta * g(0, 3) - chi * gtp_theta;
            const T grr_r = (sigma_r - 2. * (r - 1.) * g(1, 1)) / delta, grr_theta = sigma_theta / delta;

            // Use affine velocities for Hamilton's equations. In the t Lagrangian system
            // the same quadratic forms are evaluated with v^t = 1.
            const bool hamiltonian = dynamics == DynamicalSystem::HAMILTONIAN, use_t = time == TimeSystem::T;
            T vt = use_t ? T{1.} : y[4], vr = y[5], vtheta = y[6], vphi = y[7];
            if (hamiltonian) {
                const T E = 1. - y[4], L = y[7];
                vt = (g(3, 3) * E + g(0, 3) * L) / det;
                vr /= g(1, 1);
                vtheta /= sigma;
                vphi = -(g(0, 3) * E + g(0, 0) * L) / det;
                if (use_t && vt == 0.) {
                    throw std::domain_error("KerrNewmanTaubNUT: zero coordinate time derivative");
                }
            }
            const T scale = hamiltonian && use_t ? 1. / vt : T{1.};
            dy[0] = hamiltonian ? (use_t ? scale : vt) : y[4];
            dy[1] = vr * scale;
            dy[2] = vtheta * scale;
            dy[3] = vphi * scale;

            // dp_i/dlambda = (partial_i g_mu_nu) v^mu v^nu / 2.
            const T force_r =
                0.5 * (gtt_r * vt * vt + grr_r * vr * vr + sigma_r * vtheta * vtheta + gpp_r * vphi * vphi) + gtp_r * vt * vphi;
            const T force_theta =
                0.5 * (gtt_theta * vt * vt + grr_theta * vr * vr + sigma_theta * vtheta * vtheta + gpp_theta * vphi * vphi) +
                gtp_theta * vt * vphi;
            if (hamiltonian) {
                dy[4] = 0.;
                dy[5] = force_r * scale;
                dy[6] = force_theta * scale;
                dy[7] = 0.;
                return;
            }

            // Differentiate p_t and p_phi at fixed E and L, then change the independent variable if needed.
            const T dgtp = gtp_r * vr + gtp_theta * vtheta;
            const T bt = (gtt_r * vr + gtt_theta * vtheta) * vt + dgtp * vphi;
            const T bp = dgtp * vt + (gpp_r * vr + gpp_theta * vtheta) * vphi;
            const T at = (g(3, 3) * bt - g(0, 3) * bp) / det;
            const T aphi = (g(0, 0) * bp - g(0, 3) * bt) / det;
            const T correction = use_t ? at : T{0.};
            dy[4] = use_t ? -y[4] * at : at;
            dy[5] = (force_r - (grr_r * vr + grr_theta * vtheta) * vr) / g(1, 1) - correction * vr;
            dy[6] = (force_theta - (sigma_r * vr + sigma_theta * vtheta) * vtheta) / sigma - correction * vtheta;
            dy[7] = aphi - correction * vphi;
        };
        return StatusCode::SUCCESS;
    }
};
} // namespace sbody
