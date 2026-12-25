/**
 * @file particle_motion.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-16
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <boost/math/constants/constants.hpp>
#include <chrono>
#include <format>
#include <functional>
#include <future>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "config/config.hpp"
#include "file/file.hpp"
#include "infra/infra_context.hpp"
#include "infra/log.hpp"
#include "infra/progress.hpp"
#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "metric/metrics.hpp"
#include "object/object.hpp"
#include "object/particle.hpp"
#include "units.hpp"
#include "view/camera.hpp"
#include "view/view.hpp"

namespace sbody {
template <typename T>
int particleMotion(RuntimeConfig &config, const std::atomic_flag &interrupt_requested) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds{config.t_calculation_};
    std::optional<ProgressBar> progress_bar;
    InfraContext infra_context;
    try {
        infra_context.output_format_ = getFileFormat(config.output_format_);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return StatusCode::INVALID_ARGUMENT;
    }
    if (std::chrono::steady_clock::now() >= deadline) {
        return StatusCode::COMPUTATION_TIMEOUT;
    }
    infra_context.output_dir_ = config.output_dir_;

    Unit<T> unit(config.mass_);
    std::size_t t_step_number = config.t_step_number_;
    std::size_t Hamiltonian = 0;
    std::size_t PN = 1;
    std::size_t ray = 1;
    int rest_mass = 1;
    bool display_progress = config.progress_bar_;
    T inc = config.observer_inclination_ * boost::math::constants::degree<T>(),
      eps = config.observer_rotation_ * boost::math::constants::degree<T>();
    T a = config.kepler_[0] * unit.mpc, e = config.kepler_[1],
      inclination = config.kepler_[2] * boost::math::constants::degree<T>(),
      periapsis = config.kepler_[3] * boost::math::constants::degree<T>(),
      ascending_node = config.kepler_[4] * boost::math::constants::degree<T>(),
      true_anomaly = config.kepler_[5] * boost::math::constants::degree<T>(); // true_anomaly is ignored in this case.
    T input_parameter[10];
    std::unique_ptr<View<T>> view_ptr;
    std::unique_ptr<Camera<T>> camera_ptr;
    T t_final = config.t_final_ * unit.s;
    T t = 8.3564958220072 * unit.yr, t1 = 0., t_step = t_final / t_step_number;
    const auto &input_params = config.metric_params_;
    const MetricParameters<T> metric_params{
        .PN_ = input_params.PN_,
        .PN1_ = static_cast<T>(input_params.PN1_),
        .charge_ = static_cast<T>(input_params.charge_),
        .spin_ = static_cast<T>(input_params.spin_),
        .NUT_ = static_cast<T>(input_params.NUT_),
    };
    std::unique_ptr<Metric<T>> main_metric = createMetric(config.metric_, metric_params);
    if (config.metric_ == MetricType::POST_NEWTONIAN) {
        ray = 0;
    }
    std::string str_format =
        std::format(" ({},{})[{},{}]", formatScalar(config.metric_params_.spin_, 6),
                    formatScalar(config.metric_params_.NUT_, 6), formatScalar(inc, 6), formatScalar(eps, 6));
    std::future<int> shadow_result;
    std::future<int> lens_result;
    if (display_progress) {
        infra_context.progress_bar_ = &progress_bar.emplace(std::to_underlying(config.metric_), std::string("?") + str_format);
    }
    if (ray & 5) {
        try {
            view_ptr = std::make_unique<View<T>>(*main_metric, 8180. * unit.pc, inc, eps);
        } catch (...) {
            return StatusCode::NOT_IMPLEMENTED;
        }
        if (ray & 4) {
            shadow_result =
                std::async(std::launch::async, &View<T>::shadow, view_ptr.get(), "shadow", std::cref(infra_context));
        }
    }
    if (ray & 10) {
        camera_ptr = std::make_unique<Camera<T>>(*main_metric, 1000, 5e-2, 1.e3, inc, eps);
        if (ray & 8) {
            lens_result = std::async(std::launch::async, &Camera<T>::lens, camera_ptr.get(), std::ref(infra_context));
        }
    }
    TimeSystem star_time = TimeSystem::T;
    Particle<T> star_0(*main_metric, star_time, DynamicalSystem::LAGRANGIAN, config.absolute_accuracy_,
                       config.relative_accuracy_, false);
    int status = 0;
    if (status = star_0.initializeSchwarzschildKeplerianApocenter(a, e, inclination, periapsis, ascending_node, inc, eps);
        status != StatusCode::SUCCESS) {
        return status;
    }
    boost::numeric::ublas::bounded_vector<T, 8> position;
    boost::numeric::ublas::bounded_vector<T, 5> view_info;
    T h = 0.;
    double step_percent = 100. / t_step_number;
    auto object_pointer_collector = std::vector<Object<T> *>{&star_0};
    if (status = star_0.integratorApply(t, 0., h, 0.); status != StatusCode::SUCCESS) {
        infra_context.logger_.warning("star_0.IntegratorApply() = {}", status);
        return status;
    }
    if (interrupt_requested.test(std::memory_order_relaxed)) {
        return INTERRUPTED_EXIT_CODE;
    }
    File record(infra_context.output_format_, infra_context.output_dir_ / "mcmc test", {17});
    h = 0.;
    for (std::size_t i = 1; i <= t_step_number && !interrupt_requested.test(std::memory_order_relaxed) &&
                            std::chrono::steady_clock::now() < deadline;
         ++i) {
        t1 += t_step;
        if (status = star_0.integratorApply(t, t1, h, 0.); status > 0) {
            infra_context.logger_.error("main status = {}", status);
            record.discard();
            return status;
        }
        star_0.position(position);
        if (Hamiltonian) {
            main_metric->hamiltonianToLagrangian(position);
        }
        if ((ray & 1) && view_ptr->trace(position, star_time, view_info, config.absolute_accuracy_, config.relative_accuracy_,
                                         true, false, infra_context) == StatusCode::SUCCESS) {
            view_info[2] = T{1.} / view_info[2];
            view_info[3] /= unit.s;
        } else {
            std::fill(view_info.begin(), view_info.end(), std::numeric_limits<T>::quiet_NaN());
        }
        if (ray & 2) {
            camera_ptr->trace(object_pointer_collector, infra_context);
        }
        sphericalToCartesian(position);
        record.save(position);
        record.save(t / unit.s);
        record.save(star_0.energy());
        record.save(star_0.angularMomentum());
        record.save(star_0.carterConstant());
        record.save(view_info);
        if (display_progress) {
            infra_context.progress_bar_->setProgress(0, i * step_percent);
        }
    }
    if (interrupt_requested.test(std::memory_order_relaxed)) {
        record.discard();
        return INTERRUPTED_EXIT_CODE;
    }
    if (std::chrono::steady_clock::now() >= deadline) {
        record.discard();
        return StatusCode::COMPUTATION_TIMEOUT;
    }
    if (display_progress) {
        infra_context.progress_bar_->setComplete(0, std::string("!") + str_format);
    }
    if (ray & 2) {
        if (const int camera_status = camera_ptr->save("camera"); camera_status != StatusCode::SUCCESS) {
            record.discard();
            return camera_status;
        }
    }
    if (shadow_result.valid()) {
        if (const int shadow_status = shadow_result.get(); shadow_status != StatusCode::SUCCESS) {
            record.discard();
            return shadow_status;
        }
    }
    if (lens_result.valid()) {
        if (const int lens_status = lens_result.get(); lens_status != StatusCode::SUCCESS) {
            record.discard();
            return lens_status;
        }
    }
    if (interrupt_requested.test(std::memory_order_relaxed)) {
        record.discard();
        return INTERRUPTED_EXIT_CODE;
    }
    return record.close();
}
} // namespace sbody
