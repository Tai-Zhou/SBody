/**
 * @file nonlinear_system.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2022-07-25
 *
 * @copyright Copyright (c) 2022
 *
 */

#pragma once

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <boost/array.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/ellint_rc.hpp>
#include <boost/math/special_functions/ellint_rf.hpp>
#include <boost/math/special_functions/ellint_rj.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/vector_expression.hpp>

#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/scalar.hpp"

namespace sbody {
template <typename T, std::size_t N>
int coordinateOrthogonalization(const boost::numeric::ublas::bounded_vector<T, N> &x,
                                boost::numeric::ublas::bounded_matrix<T, N, N> &coordinate, std::bitset<N> fixed_columns = {}) {
    static_assert(N > 0, "The dimension must be positive.");
    namespace ublas = boost::numeric::ublas;
    std::vector<ublas::matrix_column<ublas::bounded_matrix<T, N, N>>> coordinate_columns;
    coordinate_columns.reserve(N);
    auto direction = x;
    for (std::size_t i = 0; i < N; ++i) {
        if (fixed_columns[i]) {
            direction[i] = 0.;
        } else {
            coordinate_columns.emplace_back(coordinate, i);
        }
    }
    const T x_norm = ublas::norm_2(direction);
    if (x_norm == 0.) {
        return StatusCode::STEP_SIZE_TOO_SMALL;
    }
    coordinate_columns[0] = direction / x_norm;
    if (coordinate_columns.size() == 1) {
        return StatusCode::SUCCESS;
    }
    std::size_t column_idx = 1;
    for (std::size_t coordinate_idx = 0; coordinate_idx < N; ++coordinate_idx) {
        if (fixed_columns[coordinate_idx]) {
            continue;
        }
        coordinate_columns[column_idx] = ublas::zero_vector<T>(N);
        coordinate_columns[column_idx][coordinate_idx] = 1.;
        for (std::size_t i = 0; i < column_idx; ++i) {
            T dot_product = ublas::inner_prod(coordinate_columns[i], coordinate_columns[column_idx]);
            coordinate_columns[column_idx] -= coordinate_columns[i] * dot_product;
        }
        T base_norm = ublas::norm_2(coordinate_columns[column_idx]);
        if (base_norm > boost::math::tools::root_epsilon<T>()) {
            coordinate_columns[column_idx] /= base_norm;
            if (++column_idx >= coordinate_columns.size()) {
                return StatusCode::SUCCESS;
            }
        }
    }
    return StatusCode::FAILURE;
}

template <typename T>
bool trustRegionStep(T rho, T step_norm, T &trust_region_radius) {
    using std::isfinite;
    if (!isfinite(rho)) {
        trust_region_radius *= 0.25;
        return false;
    }
    if (rho < 0.25) {
        trust_region_radius *= 0.25;
    } else if (rho > 0.75 && step_norm > 0.99 * trust_region_radius) {
        trust_region_radius *= 2.;
    }
    return rho > 0.1;
}

template <typename T, std::size_t N, typename Parameter>
class NonlinearSystemSolver {
  protected:
    boost::numeric::ublas::bounded_vector<T, N> x_;
    boost::numeric::ublas::bounded_vector<T, N> f_;
    boost::numeric::ublas::bounded_vector<T, N> dx_;
    std::bitset<N> analytic_columns_{};
    int (*function_)(const boost::numeric::ublas::bounded_vector<T, N> &, boost::numeric::ublas::bounded_vector<T, N> &,
                     Parameter &);
    Parameter &function_parameters_;

  public:
    NonlinearSystemSolver(int (*function)(const boost::numeric::ublas::bounded_vector<T, N> &,
                                          boost::numeric::ublas::bounded_vector<T, N> &, Parameter &),
                          Parameter &params)
        : function_(function), function_parameters_(params) {}
    virtual int iterate() = 0;
    int solve(T absolute_accuracy, std::size_t max_iteration) {
        while (true) {
            if (boost::numeric::ublas::norm_1(f_) <= absolute_accuracy) {
                return StatusCode::SUCCESS;
            }
            if (max_iteration-- <= 0) {
                return StatusCode::MAX_ITERATIONS_EXCEEDED;
            }
            try {
                if (int status = iterate(); status > 0) {
                    return status;
                }
            } catch (...) {
                return StatusCode::NUMERIC_ERROR;
            }
            if (!std::ranges::all_of(x_, boost::math::isfinite<T>)) {
                return StatusCode::NUMERIC_ERROR;
            }
        }
        return StatusCode::MAX_ITERATIONS_EXCEEDED;
    }
    // int solve(T absolute_accuracy, T relative_accuracy, std::size_t max_iteration) {
    //     while (true) {
    //         if (boost::numeric::ublas::norm_1(f_) <= absolute_accuracy) {
    //             int status = StatusCode::SUCCESS;
    //             for (std::size_t i = 0; i < N; ++i) {
    //                 if (abs(dx_(i)) > abs(x_(i)) * relative_accuracy + absolute_accuracy) {
    //                     status = StatusCode::CONTINUE;
    //                     break;
    //                 }
    //             }
    //             if (status == StatusCode::SUCCESS) {
    //                 return StatusCode::SUCCESS;
    //             }
    //         }
    //         if (max_iteration-- <= 0) {
    //             return StatusCode::MAX_ITERATIONS_EXCEEDED;
    //         }
    //         try {
    //             if (int status = iterate(); status != StatusCode::SUCCESS) {
    //                 return status;
    //             }
    //         } catch (...) {
    //             return StatusCode::NUMERIC_ERROR;
    //         }
    //         if (std::ranges::any_of(x_, [](T value) { return !isfinite(value); })) {
    //             return StatusCode::NUMERIC_ERROR;
    //         }
    //     }
    // }
    const boost::numeric::ublas::bounded_vector<T, N> &root() { return x_; }
    const boost::numeric::ublas::bounded_vector<T, N> &value() { return f_; }
    const boost::numeric::ublas::bounded_vector<T, N> &lastStep() { return dx_; }
    const Parameter &parameter() { return function_parameters_; }
    int eval() { return eval(x_, f_); }
    virtual int eval(const boost::numeric::ublas::bounded_vector<T, N> &x, boost::numeric::ublas::bounded_vector<T, N> &f) {
        auto status = function_(x, f, function_parameters_);
        if (status != StatusCode::SUCCESS) {
            return status;
        } else if (!std::ranges::all_of(f, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        return StatusCode::SUCCESS;
    }
    int scaleX(std::size_t max_iteration = 256) {
        bool scaled = false;
        return scaleX(x_, f_, scaled, max_iteration);
    }
    int scaleX(bool &scaled, std::size_t max_iteration = 256) { return scaleX(x_, f_, scaled, max_iteration); }
    int scaleX(boost::numeric::ublas::bounded_vector<T, N> &x, boost::numeric::ublas::bounded_vector<T, N> &f,
               std::size_t max_iteration = 256) {
        bool scaled = false;
        return scaleX(x, f, scaled, max_iteration);
    }
    int scaleX(boost::numeric::ublas::bounded_vector<T, N> &x, boost::numeric::ublas::bounded_vector<T, N> &f, bool &scaled,
               std::size_t max_iteration = 256) {
        using std::isfinite;
        int status = eval(x, f);
        if (status != StatusCode::SCALING_REQUIRED) {
            return status;
        }
        scaled = true;
        while (max_iteration-- > 0 && status == StatusCode::SCALING_REQUIRED) {
            if (isfinite(f[0])) {
                x *= f[0];
            } else {
                return StatusCode::NUMERIC_ERROR;
            }
            status = eval(x, f);
        }
        return status == StatusCode::SCALING_REQUIRED ? StatusCode::MAX_ITERATIONS_EXCEEDED : status;
    }
    int twoSidedJacobian(const boost::numeric::ublas::bounded_vector<T, N> &x,
                         const boost::numeric::ublas::bounded_vector<T, N> &f, T relative_epsilon,
                         boost::numeric::ublas::bounded_matrix<T, N, N> &jacobian, std::bitset<N> skip_columns = {}) {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::copysign;
        int status = StatusCode::SUCCESS;
        ublas::bounded_vector<T, N> x1(x), f_trial_plus, f_trial_minus;
        skip_columns |= analytic_columns_;
        for (std::size_t j = 0; j < N; ++j) {
            if (skip_columns[j]) {
                continue;
            }
            const T x_j = x[j];
            // auto jacobian_column_j = ublas::matrix_column(jacobian, j);
            T dx, dx0 = abs(x_j) >= 1. ? relative_epsilon * x_j : copysign(relative_epsilon, x_j),
                  dx_limit = abs(x_j) * boost::math::tools::epsilon<T>();
            for (dx = dx0; abs(dx) > dx_limit; dx *= 0.5) {
                x1[j] = x_j + dx;
                if (status = eval(x1, f_trial_plus); status == StatusCode::SUCCESS) {
                    break;
                }
            }
            if (status != StatusCode::SUCCESS) {
                for (dx = dx0; abs(dx) > dx_limit; dx *= 0.5) {
                    x1[j] = x_j - dx;
                    if (status = eval(x1, f_trial_minus); status == StatusCode::SUCCESS) {
                        break;
                    }
                }
                if (status != StatusCode::SUCCESS) {
                    return StatusCode::FAILURE;
                }
                ublas::matrix_column(jacobian, j) = (f - f_trial_minus) / dx;
            } else {
                x1[j] = x_j - dx;
                if (status = eval(x1, f_trial_minus); status != StatusCode::SUCCESS) {
                    ublas::matrix_column(jacobian, j) = (f_trial_plus - f) / dx;
                } else {
                    ublas::matrix_column(jacobian, j) = 0.5 * (f_trial_plus - f_trial_minus) / dx;
                }
            }
            x1[j] = x_j;
        }
        return StatusCode::SUCCESS;
    }
    int twoSidedDirectionalJacobian(const boost::numeric::ublas::bounded_vector<T, N> &x,
                                    const boost::numeric::ublas::bounded_vector<T, N> &direction,
                                    const boost::numeric::ublas::bounded_vector<T, N> &f, T relative_epsilon,
                                    boost::numeric::ublas::bounded_matrix<T, N, N> &jacobian) {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::copysign;
        int status = StatusCode::SUCCESS;
        ublas::bounded_vector<T, N> x1, f_trial_plus, f_trial_minus;
        if (analytic_columns_.all()) {
            return StatusCode::SUCCESS;
        }
        auto coordinate = ublas::bounded_matrix<T, N, N>();
        if (status = coordinateOrthogonalization(direction, coordinate, analytic_columns_); status != StatusCode::SUCCESS) {
            if (status == StatusCode::STEP_SIZE_TOO_SMALL) {
                return twoSidedJacobian(x, f, relative_epsilon, jacobian);
            }
            return status;
        }
        // Retain the analytic columns in the original basis.
        for (std::size_t j = 0; j < N; ++j) {
            if (!analytic_columns_[j]) {
                ublas::column(jacobian, j) = ublas::zero_vector<T>(N);
            }
        }
        T x_norm = ublas::norm_2(x), dx_limit = x_norm * boost::math::tools::epsilon<T>();
        for (std::size_t j = 0; j < N; ++j) {
            if (analytic_columns_[j]) {
                continue;
            }
            auto coordinate_column_j = ublas::matrix_column(coordinate, j);
            T dot_product = ublas::inner_prod(x, coordinate_column_j);
            T dx, dx0 = relative_epsilon * copysign(std::max(T{1.}, x_norm), dot_product);
            for (dx = dx0; abs(dx) > dx_limit; dx *= 0.5) {
                x1 = x + dx * coordinate_column_j;
                if (status = eval(x1, f_trial_plus); status == StatusCode::SUCCESS) {
                    break;
                }
            }
            if (status != StatusCode::SUCCESS) {
                for (dx = dx0; abs(dx) > dx_limit; dx *= 0.5) {
                    x1 = x - dx * coordinate_column_j;
                    if (status = eval(x1, f_trial_minus); status == StatusCode::SUCCESS) {
                        break;
                    }
                }
                if (status != StatusCode::SUCCESS) {
                    return StatusCode::FAILURE;
                }
                jacobian += ublas::outer_prod((f - f_trial_minus) / dx, coordinate_column_j);
            } else {
                x1 = x - dx * coordinate_column_j;
                if (status = eval(x1, f_trial_minus); status != StatusCode::SUCCESS) {
                    jacobian += ublas::outer_prod((f_trial_plus - f) / dx, coordinate_column_j);
                } else {
                    jacobian += ublas::outer_prod((f_trial_plus - f_trial_minus) / (2. * dx), coordinate_column_j);
                }
            }
        }
        return StatusCode::SUCCESS;
    }
    int hessian(const boost::numeric::ublas::bounded_vector<T, N> &x, const boost::numeric::ublas::bounded_vector<T, N> &f,
                T relative_epsilon, boost::numeric::ublas::bounded_vector<T, N> &gradient,
                boost::numeric::ublas::bounded_matrix<T, N, N> &hessian) {
        namespace ublas = boost::numeric::ublas;
        using std::abs, std::copysign;
        ublas::bounded_vector<T, N> x1;
        ublas::bounded_vector<T, N> f_trial;
        const T f_norm_square = ublas::norm_2_square(f);
        ublas::bounded_vector<T, N> dx;
        // f_{0, 0} = f0
        // f_{-1,0} = f0 - g0 * dx0 + 0.5 * G00 * dx0^2
        // f_{1, 0} = f0 + g0 * dx0 + 0.5 * G00 * dx0^2
        // f_{0,-1} = f0 - g1 * dx1 + 0.5 * G11 * dx1^2
        // f_{0, 1} = f0 + g1 * dx1 + 0.5 * G11 * dx1^2
        // f_{-1,-1}= f0 - g0 * dx0 - g1 * dx1 + 0.5 * G00 * dx0^2 + 0.5 * G11 * dx1^2 + G01 * dx0 * dx1
        // f_{1, 1} = f0 + g0 * dx0 + g1 * dx1 + 0.5 * G00 * dx0^2 + 0.5 * G11 * dx1^2 + G01 * dx0 * dx1
        // f_{-1,1} = f0 - g0 * dx0 + g1 * dx1 + 0.5 * G00 * dx0^2 + 0.5 * G11 * dx1^2 - G01 * dx0 * dx1
        // f_{1,-1} = f0 + g0 * dx0 - g1 * dx1 + 0.5 * G00 * dx0^2 + 0.5 * G11 * dx1^2 - G01 * dx0 * dx1

        x1 = x; // copy x into x1
        for (std::size_t i = 0; i < N; ++i) {
            T x_i = x[i];
            dx[i] = abs(x_i) >= 1. ? relative_epsilon * x_i : copysign(relative_epsilon, x_i);
            x1[i] = x_i + dx[i];
            if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                return f_stat;
            }
            T f_trial_norm = ublas::norm_2_square(f_trial);
            x1[i] = x_i - dx[i];
            if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                return f_stat;
            }
            x1[i] = x_i;
            gradient[i] = (f_trial_norm - ublas::norm_2_square(f_trial)) / (4. * dx[i]);
            hessian(i, i) = 0.5 * (f_trial_norm + ublas::norm_2_square(f_trial) - 2. * f_norm_square) / power2(dx[i]);
        }
        for (std::size_t i = 1; i < N; ++i) {
            x1 = x;
            T x_i = x[i];
            for (std::size_t j = 0; j < i; ++j) {
                T df = 0., x_j = x[j];
                x1[i] = x_i + dx[i];
                x1[j] = x_j + dx[j];
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df += ublas::norm_2_square(f_trial);
                x1[j] = x_j - dx[j];
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df -= ublas::norm_2_square(f_trial);
                x1[i] = x_i - dx[i];
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df += ublas::norm_2_square(f_trial);
                x1[j] = x_j + dx[j];
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                x1[j] = x_j;
                df -= ublas::norm_2_square(f_trial);
                df /= 4. * dx[i] * dx[j];
                hessian(i, j) = hessian(j, i) = 0.5 * df;
            }
        }
        return StatusCode::SUCCESS;
    }
};

/// Base for systems that supply selected Jacobian columns alongside the residual.
template <typename T, std::size_t N, typename Parameter>
class NonlinearSystemAnalyticSolver : public NonlinearSystemSolver<T, N, Parameter> {
  public:
    using Vector = boost::numeric::ublas::bounded_vector<T, N>;
    using Matrix = boost::numeric::ublas::bounded_matrix<T, N, N>;
    using Function = int (*)(const Vector &, Vector &, Matrix *, Parameter &);

  private:
    Function analytic_function_;

  public:
    NonlinearSystemAnalyticSolver(Function function, Parameter &params, std::bitset<N> analytic_columns)
        : NonlinearSystemSolver<T, N, Parameter>(nullptr, params), analytic_function_(function) {
        this->analytic_columns_ = analytic_columns;
    }

    using NonlinearSystemSolver<T, N, Parameter>::eval;

    /// Finite differences, including the Hessian of half the squared residual norm, only need residuals.
    int eval(const Vector &x, Vector &f) override {
        if (int status = analytic_function_(x, f, nullptr, this->function_parameters_); status != StatusCode::SUCCESS) {
            return status;
        }
        return std::ranges::all_of(f, boost::math::isfinite<T>) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR;
    }

    /// Evaluate the center once. Bit j marks a complete column supplied by the callback.
    int eval(const Vector &x, Vector &f, Matrix &jacobian) {
        if (this->analytic_columns_.none()) {
            return eval(x, f);
        }
        for (std::size_t j = 0; j < N; ++j) {
            if (this->analytic_columns_[j]) {
                for (std::size_t i = 0; i < N; ++i) {
                    jacobian(i, j) = std::numeric_limits<T>::quiet_NaN();
                }
            }
        }
        if (int status = analytic_function_(x, f, &jacobian, this->function_parameters_); status != StatusCode::SUCCESS) {
            return status;
        }
        if (!std::ranges::all_of(f, boost::math::isfinite<T>)) {
            return StatusCode::NUMERIC_ERROR;
        }
        for (std::size_t j = 0; j < N; ++j) {
            if (this->analytic_columns_[j] &&
                !std::ranges::all_of(boost::numeric::ublas::column(jacobian, j), boost::math::isfinite<T>)) {
                return StatusCode::NUMERIC_ERROR;
            }
        }
        return StatusCode::SUCCESS;
    }
};

template <typename T, std::size_t N, typename Parameter>
class DirectionMultiFunctionSolver : public NonlinearSystemSolver<T, N, Parameter> {
  protected:
    std::size_t directional_num_;
    T f_norm_square_;
    T min_delta_angle_;
    T central_angle_;
    T step_length_;
    T reverse_step_length_;
    boost::numeric::ublas::bounded_vector<T, N> x_trial_;
    boost::numeric::ublas::bounded_vector<T, N> x_next_;
    boost::numeric::ublas::bounded_vector<T, N> f_trial_;
    boost::numeric::ublas::bounded_vector<T, N> f_next_;

  public:
    DirectionMultiFunctionSolver(int (*function)(const boost::numeric::ublas::bounded_vector<T, N> &,
                                                 boost::numeric::ublas::bounded_vector<T, N> &, Parameter &),
                                 Parameter &params)
        : NonlinearSystemSolver<T, N, Parameter>(function, params) {
        static_assert(N == 2, "N == 2 is required.");
    }
    int set(const boost::numeric::ublas::bounded_vector<T, N> &x) {
        namespace ublas = boost::numeric::ublas;
        this->x_ = x;
        directional_num_ = 1;
        min_delta_angle_ = boost::math::constants::two_thirds_pi<T>();
        central_angle_ = 0.;
        if (int status = this->scaleX(this->x_, this->f_); status != StatusCode::SUCCESS) {
            return status;
        }
        f_norm_square_ = ublas::norm_2_square(this->f_);
        const T x_norm = ublas::norm_2(this->x_);
        const T radius_scale = std::max(T{1.}, x_norm);
        step_length_ = x_norm >= radius_scale * boost::math::tools::root_epsilon<T>() ? x_norm : radius_scale;
        reverse_step_length_ = step_length_ * 0.5;
        return StatusCode::SUCCESS;
    }
    int iterate() override {
        namespace ublas = boost::numeric::ublas;
        using std::cos, std::sin;
        T min_norm_square = boost::math::tools::max_value<T>(), next_angle = central_angle_;
        const auto accept = [this, &min_norm_square, &next_angle]() {
            this->dx_ = x_trial_ - this->x_;
            this->x_ = x_trial_;
            this->f_ = f_trial_;
            directional_num_ = 1;
            f_norm_square_ = min_norm_square;
            central_angle_ = modBy2Pi(next_angle);
            return StatusCode::SUCCESS;
        };
        this->dx_[0] = cos(central_angle_);
        this->dx_[1] = sin(central_angle_);
        x_trial_ = this->x_ + step_length_ * this->dx_;
        if (int status = this->scaleX(x_trial_, f_trial_); status == StatusCode::SUCCESS) {
            if (min_norm_square = ublas::norm_2_square(f_trial_); min_norm_square < f_norm_square_) {
                reverse_step_length_ = step_length_ * 0.5;
                step_length_ *= 1.5;
                return accept();
            }
        }
        x_trial_ = this->x_ - reverse_step_length_ * this->dx_;
        if (int status = this->scaleX(x_trial_, f_trial_); status == StatusCode::SUCCESS) {
            if (const T norm_square = ublas::norm_2_square(f_trial_); norm_square < min_norm_square) {
                next_angle = central_angle_ + boost::math::constants::pi<T>();
                if (min_norm_square = norm_square; min_norm_square < f_norm_square_) {
                    step_length_ = reverse_step_length_;
                    reverse_step_length_ *= 0.5;
                    return accept();
                }
            }
        }
        T delta_angle = min_delta_angle_;
        for (std::size_t i = 0; i < directional_num_; ++i) {
            for (const int sign : {1, -1}) {
                const T direction = central_angle_ + sign * delta_angle;
                this->dx_[0] = cos(direction);
                this->dx_[1] = sin(direction);
                x_trial_ = this->x_ + step_length_ * this->dx_;
                if (int status = this->scaleX(x_trial_, f_trial_); status == StatusCode::SUCCESS) {
                    if (const T norm_square = ublas::norm_2_square(f_trial_); norm_square < min_norm_square) {
                        next_angle = direction;
                        if (min_norm_square = norm_square; min_norm_square < f_norm_square_) {
                            reverse_step_length_ = step_length_ * 0.5;
                            min_delta_angle_ = delta_angle;
                            return accept();
                        }
                    }
                }
            }
            if (delta_angle *= 2.; delta_angle >= boost::math::constants::pi<T>()) {
                break;
            }
        }
        if (step_length_ *= 0.5;
            step_length_ < std::max(T{1.}, ublas::norm_2(this->x_)) * boost::math::tools::epsilon<T>() * 100.) {
            return StatusCode::STEP_SIZE_TOO_SMALL;
        }
        reverse_step_length_ *= 0.5;
        directional_num_ += 2;
        min_delta_angle_ *= 0.5;
        central_angle_ = modBy2Pi(next_angle);
        return StatusCode::CONTINUE;
    }
};
} // namespace sbody
