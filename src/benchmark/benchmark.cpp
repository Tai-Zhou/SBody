/**
 * @file benchmark.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-15
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "benchmark.hpp"

#include <chrono>
#include <format>
#include <memory>

#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/precision.hpp"
#include "metric/kerr.hpp"
#include "object/particle.hpp"
#include "units.hpp"
#include "view/view.hpp"

using namespace std;

namespace sbody {
int serialBenchmark(const atomic_flag &interrupt_requested) {
    if (interrupt_requested.test(memory_order_relaxed)) {
        return INTERRUPTED_EXIT_CODE;
    }
    auto t_start = chrono::steady_clock::now();
    Unit unit(4.261e6);
    size_t T_STEP_NUMBER = 10000;
    real_t t = 0., t1 = 0., t_step = 3600. * unit.s / T_STEP_NUMBER;
    auto main_metric = make_unique<Kerr<real_t>>(0.3);
    // unique_ptr<Metric> main_metric = make_unique<Schwarzschild>();
    auto view_ptr =
        make_unique<View<real_t>>(*main_metric, 8180. * unit.pc, boost::math::constants::half_pi<real_t>() - 0.01, 0.);
    Particle<real_t> star_0(*main_metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, 1e-12, 1e-12, false);
    if (int status = star_0.initializeKeplerian(4., 0.1, 0.2, 0., 0., 0., 0.25 * boost::math::constants::pi<real_t>());
        status != StatusCode::SUCCESS) {
        return status;
    }
    boost::numeric::ublas::bounded_vector<real_t, 8> position;
    boost::numeric::ublas::bounded_vector<real_t, 5> view_info;
    real_t h = 1.;
    double step_percent = 100. / T_STEP_NUMBER;
    ProgressBar bars(2, "Benchmarking...");
    InfraContext infra_context;
    for (size_t i = 1; i <= T_STEP_NUMBER && !interrupt_requested.test(memory_order_relaxed); ++i) {
        t1 += t_step;
        if (int status = star_0.integratorApply(t, t1, h, 0.); status > 0) {
            infra_context.logger_.error("Benchmark error, main status = {}", status);
            return status;
        }
        star_0.position(position);
        star_0.energy();
        star_0.angularMomentum();
        star_0.carterConstant();
        if (int status = view_ptr->trace(position, TimeSystem::T, view_info, 1e-12, 1e-12, false, true, infra_context);
            status != StatusCode::SUCCESS) {
            return status;
        }
        sphericalToCartesian(position);
        bars[0].set_progress(i * step_percent);
        bars[0].set_option(indicators::option::PrefixText{format(
            "Anticipated score is: {}? ",
            i * 200000000000ul /
                (T_STEP_NUMBER * chrono::duration_cast<chrono::microseconds>(chrono::steady_clock::now() - t_start).count()))});
    }
    if (interrupt_requested.test(memory_order_relaxed)) {
        return INTERRUPTED_EXIT_CODE;
    }
    bars.setComplete(
        0, format("Final score is: {}! ",
                  200000000000ul / chrono::duration_cast<chrono::microseconds>(chrono::steady_clock::now() - t_start).count()));
    return StatusCode::SUCCESS;
}
int parallelBenchmark(size_t thread_num, const atomic_flag &interrupt_requested) {
    if (interrupt_requested.test(memory_order_relaxed)) {
        return INTERRUPTED_EXIT_CODE;
    }
    cout << thread_num << endl;
    return interrupt_requested.test(memory_order_relaxed) ? INTERRUPTED_EXIT_CODE : StatusCode::NOT_IMPLEMENTED;
}
} // namespace sbody
