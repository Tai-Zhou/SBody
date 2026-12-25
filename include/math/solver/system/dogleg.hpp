/**
 * @file dogleg.hpp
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
#include <cmath>
#include <numeric>

#include <boost/numeric/ublas/vector_expression.hpp>

#include "infra/status.hpp"
#include "math/solver/system/nonlinear_system.hpp"

namespace sbody {
template <typename T, std::size_t N, typename Parameter>
class DoglegSolver : public NonlinearSystemSolver<T, N, Parameter> {
  protected:
    T trust_radius_;
    T epsilon_coefficient_;
    T f_norm_square_;
    bool directional_;
    boost::numeric::ublas::bounded_vector<T, N> x_trial_;
    boost::numeric::ublas::bounded_vector<T, N> f_trial_;
    boost::numeric::ublas::bounded_vector<T, N> gradient_;
    boost::numeric::ublas::bounded_vector<T, N> cauchy_;
    boost::numeric::ublas::bounded_matrix<T, N, N> jacobian_;
    boost::numeric::ublas::bounded_matrix<T, N, N> B_;
    boost::numeric::ublas::permutation_matrix<std::size_t> permutation_{N};

  public:
    using NonlinearSystemSolver<T, N, Parameter>::NonlinearSystemSolver;

    int set(const boost::numeric::ublas::bounded_vector<T, N> &x, T trust_radius = 0.) {
        namespace ublas = boost::numeric::ublas;
        this->x_ = x;
        const int status = this->analytic_columns_.any() ? this->eval(this->x_, this->f_, jacobian_) : this->scaleX();
        if (status != StatusCode::SUCCESS) {
            return status;
        }
        const T x_norm = ublas::norm_2(this->x_);
        const T radius_scale = std::max(T{1.}, x_norm);
        f_norm_square_ = ublas::norm_2_square(this->f_);
        if (trust_radius <= T{0.}) {
            trust_radius_ = x_norm >= radius_scale * boost::math::tools::root_epsilon<T>() ? x_norm : radius_scale;
        } else {
            trust_radius_ = trust_radius;
        }
        epsilon_coefficient_ = boost::math::tools::root_epsilon<T>();
        directional_ = false;
        return StatusCode::SUCCESS;
    }
    int iterate() override {
        namespace ublas = boost::numeric::ublas;
        using std::isfinite, std::sqrt;
        if (trust_radius_ < std::max(T{1.}, ublas::norm_2(this->x_)) * boost::math::tools::epsilon<T>() * 100.) {
            return StatusCode::TRUST_REGION_TOO_SMALL;
        }
        int status;
        if (directional_) {
            status = this->twoSidedDirectionalJacobian(this->x_, this->dx_, this->f_, epsilon_coefficient_, jacobian_);
        } else {
            status = this->twoSidedJacobian(this->x_, this->f_, epsilon_coefficient_, jacobian_);
        }
        if (status != StatusCode::SUCCESS) {
            return status;
        }
        gradient_ = ublas::prod(ublas::trans(jacobian_), this->f_);
        B_ = ublas::prod(ublas::trans(jacobian_), jacobian_);
        std::iota(permutation_.begin(), permutation_.end(), 0);
        // Trial evaluations must leave the accepted analytic columns intact on rejection.
        auto work = jacobian_;
        if (ublas::lu_factorize(work, permutation_) != StatusCode::SUCCESS) {
            return StatusCode::SINGULAR_MATRIX;
        }
        this->dx_ = -this->f_;
        ublas::lu_substitute(work, permutation_, this->dx_);
        T dx_norm = ublas::norm_2(this->dx_);
        if (dx_norm > trust_radius_) {
            const T curvature = ublas::inner_prod(gradient_, ublas::prod(B_, gradient_));
            if (!isfinite(curvature) || curvature <= T{0.}) {
                return StatusCode::NUMERIC_ERROR;
            }
            cauchy_ = -(ublas::norm_2_square(gradient_) / curvature) * gradient_;
            const T cauchy_norm = ublas::norm_2(cauchy_);
            if (cauchy_norm > trust_radius_) {
                this->dx_ = cauchy_ * trust_radius_ / cauchy_norm;
                dx_norm = trust_radius_;
            } else {
                this->dx_ -= cauchy_;
                const T a = ublas::norm_2_square(this->dx_);
                const T b = ublas::inner_prod(this->dx_, cauchy_);
                const T c = (trust_radius_ - cauchy_norm) * (trust_radius_ + cauchy_norm);
                const T t = c / (sqrt(b * b + a * c) + b);
                this->dx_ = cauchy_ + t * this->dx_;
                dx_norm = ublas::norm_2(this->dx_);
            }
        }
        x_trial_ = this->x_ + this->dx_;
        bool scaled = false;
        if (this->analytic_columns_.any()) {
            status = this->eval(x_trial_, f_trial_, work);
        } else {
            status = this->scaleX(x_trial_, f_trial_, scaled);
        }
        if (status == StatusCode::DOMAIN_ERROR) {
            // Limit the retry by the failed step and restore callback caches at the accepted point.
            trust_radius_ = T{0.25} * std::min(trust_radius_, dx_norm);
            status = this->eval(this->x_, f_trial_);
            return status == StatusCode::SUCCESS ? StatusCode::CONTINUE : status;
        }
        if (status != StatusCode::SUCCESS) {
            return status;
        }
        if (scaled) {
            this->dx_ = x_trial_ - this->x_;
            dx_norm = ublas::norm_2(this->dx_);
        }
        const T f_trial_norm_square = ublas::norm_2_square(f_trial_);
        const T actual_reduction = f_norm_square_ - f_trial_norm_square;
        const T predicted_reduction = T{-2.} * ublas::inner_prod(gradient_, this->dx_) -
                                      ublas::inner_prod(ublas::trans(this->dx_), ublas::prod(B_, this->dx_));
        const T rho = (isfinite(actual_reduction) && isfinite(predicted_reduction) && predicted_reduction > T{0.})
                          ? actual_reduction / predicted_reduction
                          : T{0.};
        if (trustRegionStep(rho, dx_norm, trust_radius_)) {
            // x_trial_ is better than x_
            this->x_ = x_trial_;
            this->f_ = f_trial_;
            if (this->analytic_columns_.any()) {
                jacobian_ = work;
            }
            f_norm_square_ = f_trial_norm_square;
            return StatusCode::SUCCESS;
        }
        if (!directional_) {
            directional_ = true;
        }
        return StatusCode::CONTINUE;
    }
    T trustRadius() const { return trust_radius_; }
};
} // namespace sbody
