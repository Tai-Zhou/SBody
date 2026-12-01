/**
 * @file config.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-15
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "metric/metrics.hpp"

namespace sbody {
template <typename T>
struct RuntimeConfig {
    T mass_ = 4.15e6;
    std::string metric_name_ = "Schwarzschild";
    MetricType metric_;
    MetricParameters<T> metric_params_;
    T observer_inclination_ = 0.0;
    T observer_rotation_ = 0.0;
    double t_final_ = 3600.;
    int t_step_number_ = 10000;
    int t_calculation_ = 3600; // Wall-clock limit in seconds.
    int ray_ = 1;
    T absolute_accuracy_ = 1e-15;
    T relative_accuracy_ = 1e-15;
    std::string output_dir_ = "data";
    std::string output_format_ = "NumPy";
    std::vector<T> kepler_ = {4.999960135538237, 0.884649, 134.567, 66.263, 228.171, 180.};
    bool progress_bar_ = false;
    bool validate() {
        try {
            metric_ = getMetricType(metric_name_);
        } catch (const std::invalid_argument &e) {
            return false;
        }
        return true;
    }
};
} // namespace sbody
