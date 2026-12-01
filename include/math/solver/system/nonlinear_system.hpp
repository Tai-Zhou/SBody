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
#include <boost/math/policies/policy.hpp>
#include <boost/numeric/ublas/vector_expression.hpp>
#include <cmath>
#include <cstddef>
#include <vector>

#include <boost/array.hpp>
#include <boost/math/special_functions/ellint_rc.hpp>
#include <boost/math/special_functions/ellint_rf.hpp>
#include <boost/math/special_functions/ellint_rj.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/scalar.hpp"

namespace sbody {
template <typename T, std::size_t N>
int coordinateOrthogonalization(const boost::numeric::ublas::bounded_vector<T, N> &x,
                                boost::numeric::ublas::bounded_matrix<T, N, N> &coordinate) {
    static_assert(N > 0, "The dimension must be positive.");
    namespace ublas = boost::numeric::ublas;
    std::vector<ublas::matrix_column<ublas::bounded_matrix<T, N, N>>> coordinate_columns;
    coordinate_columns.reserve(N);
    const T x_norm = ublas::norm_2(x);
    if (x_norm == 0.) {
        return StatusCode::STEP_SIZE_TOO_SMALL;
    }
    for (std::size_t i = 0; i < N; ++i) {
        coordinate_columns.emplace_back(ublas::matrix_column<ublas::bounded_matrix<T, N, N>>(coordinate, i));
    }
    coordinate_columns[0] = x / x_norm;
    if constexpr (N == 1) {
        return StatusCode::SUCCESS;
    }
    std::size_t column_idx = 1;
    for (std::size_t coordinate_idx = 0; coordinate_idx < N; ++coordinate_idx) {
        coordinate_columns[column_idx] = ublas::zero_vector<T>(N);
        coordinate_columns[column_idx][coordinate_idx] = 1.;
        for (std::size_t i = 0; i < column_idx; ++i) {
            T dot_product = ublas::inner_prod(coordinate_columns[i], coordinate_columns[column_idx]);
            coordinate_columns[column_idx] -= coordinate_columns[i] * dot_product;
        }
        T base_norm = ublas::norm_2(coordinate_columns[column_idx]);
        if (base_norm > boost::math::tools::root_epsilon<T>()) {
            coordinate_columns[column_idx] /= base_norm;
            if (++column_idx >= N) {
                return StatusCode::SUCCESS;
            }
        }
    }
    return StatusCode::FAILURE;
}

template <typename T>
bool trustRegionStep(T rho, T step_norm, T &trust_region_radius) {
    if (!std::isfinite(rho)) {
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
            if (std::ranges::any_of(x_, [](T value) { return !std::isfinite(value); })) {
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
    //                 if (std::abs(dx_(i)) > std::abs(x_(i)) * relative_accuracy + absolute_accuracy) {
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
    //         if (std::ranges::any_of(x_, [](T value) { return !std::isfinite(value); })) {
    //             return StatusCode::NUMERIC_ERROR;
    //         }
    //     }
    // }
    const boost::numeric::ublas::bounded_vector<T, N> &root() { return x_; }
    const boost::numeric::ublas::bounded_vector<T, N> &value() { return f_; }
    const boost::numeric::ublas::bounded_vector<T, N> &lastStep() { return dx_; }
    int eval() { return eval(x_, f_); }
    int eval(const boost::numeric::ublas::bounded_vector<T, N> &x, boost::numeric::ublas::bounded_vector<T, N> &f) {
        auto status = function_(x, f, function_parameters_);
        if (status != StatusCode::SUCCESS) {
            return status;
        } else if (std::ranges::any_of(f, [](T value) { return !std::isfinite(value); })) {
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
        int status = eval(x, f);
        if (status != StatusCode::SCALING_REQUIRED) {
            return status;
        }
        scaled = true;
        while (max_iteration-- > 0 && status == StatusCode::SCALING_REQUIRED) {
            if (std::isfinite(f(0))) {
                x *= f(0);
            } else {
                return StatusCode::NUMERIC_ERROR;
            }
            status = eval(x, f);
        }
        return status == StatusCode::SCALING_REQUIRED ? StatusCode::MAX_ITERATIONS_EXCEEDED : status;
    }
    int twoSidedJacobian(const boost::numeric::ublas::bounded_vector<T, N> &x,
                         const boost::numeric::ublas::bounded_vector<T, N> &f, T relative_epsilon,
                         boost::numeric::ublas::bounded_matrix<T, N, N> &jacobian) {
        namespace ublas = boost::numeric::ublas;
        int status = StatusCode::SUCCESS;
        ublas::bounded_vector<T, N> x1(x), f_trial_plus, f_trial_minus;
        for (std::size_t j = 0; j < N; ++j) {
            const T x_j = x(j);
            // auto jacobian_column_j = ublas::matrix_column(jacobian, j);
            T dx, dx0 = std::abs(x_j) >= 1. ? relative_epsilon * x_j : std::copysign(relative_epsilon, x_j),
                  dx_limit = std::abs(x_j) * boost::math::tools::epsilon<T>();
            for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
                x1(j) = x_j + dx;
                if (status = eval(x1, f_trial_plus); status == StatusCode::SUCCESS)
                    break;
            }
            if (status != StatusCode::SUCCESS) {
                for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
                    x1(j) = x_j - dx;
                    if (status = eval(x1, f_trial_minus); status == StatusCode::SUCCESS)
                        break;
                }
                if (status != StatusCode::SUCCESS)
                    return StatusCode::FAILURE;
                ublas::matrix_column(jacobian, j) = (f - f_trial_minus) / dx;
            } else {
                x1(j) = x_j - dx;
                if (status = eval(x1, f_trial_minus); status != StatusCode::SUCCESS)
                    ublas::matrix_column(jacobian, j) = (f_trial_plus - f) / dx;
                else
                    ublas::matrix_column(jacobian, j) = 0.5 * (f_trial_plus - f_trial_minus) / dx;
            }
            x1(j) = x_j;
        }
        return StatusCode::SUCCESS;
    }
    int fourPointJacobian(const boost::numeric::ublas::bounded_vector<T, N> &x,
                          const boost::numeric::ublas::bounded_vector<T, N> &f, T relative_epsilon,
                          boost::numeric::ublas::bounded_matrix<T, N, N> &jacobian) {
        return StatusCode::NOT_IMPLEMENTED;
        namespace ublas = boost::numeric::ublas;
        int status = StatusCode::SUCCESS;
        ublas::bounded_vector<T, N> x1(x), f_trial_plus, f_trial_minus;
        for (std::size_t j = 0; j < N; ++j) {
            const T x_j = x(j);
            // auto jacobian_column_j = ublas::matrix_column(jacobian, j);
            T dx, dx0 = std::abs(x_j) >= 1. ? relative_epsilon * x_j : std::copysign(relative_epsilon, x_j),
                  dx_limit = std::abs(x_j) * boost::math::tools::epsilon<T>();
            for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
                x1(j) = x_j + dx;
                if (status = eval(x1, f_trial_plus); status == StatusCode::SUCCESS)
                    break;
            }
            if (status != StatusCode::SUCCESS) {
                for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
                    x1(j) = x_j - dx;
                    if (status = eval(x1, f_trial_minus); status == StatusCode::SUCCESS)
                        break;
                }
                if (status != StatusCode::SUCCESS)
                    return StatusCode::FAILURE;
                ublas::matrix_column(jacobian, j) = (f - f_trial_minus) / dx;
            } else {
                x1(j) = x_j - dx;
                if (status = eval(x1, f_trial_minus); status != StatusCode::SUCCESS)
                    ublas::matrix_column(jacobian, j) = (f_trial_plus - f) / dx;
                else
                    ublas::matrix_column(jacobian, j) = 0.5 * (f_trial_plus - f_trial_minus) / dx;
            }
            x1(j) = x_j;
        }
        return StatusCode::SUCCESS;
    }
    int twoSidedDirectionalJacobian(const boost::numeric::ublas::bounded_vector<T, N> &x,
                                    const boost::numeric::ublas::bounded_vector<T, N> &direction,
                                    const boost::numeric::ublas::bounded_vector<T, N> &f, T relative_epsilon,
                                    boost::numeric::ublas::bounded_matrix<T, N, N> &jacobian) {
        namespace ublas = boost::numeric::ublas;
        int status = StatusCode::SUCCESS;
        ublas::bounded_vector<T, N> x1, f_trial_plus, f_trial_minus;
        auto coordinate = ublas::bounded_matrix<T, N, N>();
        if (status = coordinateOrthogonalization(direction, coordinate); status != StatusCode::SUCCESS) {
            if (status == StatusCode::STEP_SIZE_TOO_SMALL) {
                return twoSidedJacobian(x, f, relative_epsilon, jacobian);
            }
            return status;
        }
        jacobian.clear();
        T x_norm = ublas::norm_2(x), dx_limit = x_norm * boost::math::tools::epsilon<T>();
        for (std::size_t j = 0; j < N; ++j) {
            auto coordinate_column_j = ublas::matrix_column(coordinate, j);
            T dot_product = ublas::inner_prod(x, coordinate_column_j);
            T dx, dx0 = relative_epsilon * std::copysign(std::max(T{1.}, x_norm), dot_product);
            for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
                x1 = x + dx * coordinate_column_j;
                if (status = eval(x1, f_trial_plus); status == StatusCode::SUCCESS)
                    break;
            }
            if (status != StatusCode::SUCCESS) {
                for (dx = dx0; std::abs(dx) > dx_limit; dx *= 0.5) {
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
                T relative_epsilon, boost::numeric::ublas::bounded_vector<T, N> &jacobian,
                boost::numeric::ublas::bounded_matrix<T, N, N> &hessian) { // TODO: Check!
        namespace ublas = boost::numeric::ublas;
        ublas::bounded_vector<T, N> x1;
        ublas::bounded_vector<T, N> f_trial;
        const T f_norm = ublas::norm_2(f);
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
            T x_i = x(i);
            dx(i) = std::abs(x_i) >= 1. ? relative_epsilon * x_i : relative_epsilon * x_i;
            x1(i) = x_i + dx(i);
            if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS)
                return f_stat;
            T f_trial_norm = ublas::norm_2(f_trial);
            x1(i) = x_i - dx(i);
            if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS)
                return f_stat;
            x1(i) = x_i;
            jacobian(i) = (f_trial_norm - ublas::norm_2(f_trial)) / (2. * dx(i));
            hessian(i, i) = (f_trial_norm + ublas::norm_2(f_trial) - 2. * f_norm) / power2(dx(i));
        }
        for (std::size_t i = 1; i < N; ++i) {
            x1 = x;
            T x_i = x(i);
            for (std::size_t j = 0; j < i; ++j) {
                T df = 0., x_j = x(j);
                x1(i) = x_i + dx(i);
                x1(j) = x_j + dx(j);
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df += ublas::norm_2(f_trial);
                x1(j) = x_j - dx(j);
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df -= ublas::norm_2(f_trial);
                x1(i) = x_i - dx(i);
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS) {
                    return f_stat;
                }
                df += ublas::norm_2(f_trial);
                x1(j) = x_j + dx(j);
                if (int f_stat = eval(x1, f_trial); f_stat != StatusCode::SUCCESS)
                    return f_stat;
                df -= ublas::norm_2(f_trial);
                df /= 4. * dx[i] * dx[j];
                hessian(i, j) = hessian(j, i) = df;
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
        this->dx_(0) = std::cos(central_angle_);
        this->dx_(1) = std::sin(central_angle_);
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
                this->dx_(0) = std::cos(direction);
                this->dx_(1) = std::sin(direction);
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
