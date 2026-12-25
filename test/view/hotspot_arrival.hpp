/**
 * @file
 * @brief Reference methods for matching hotspot emission times to target arrival times.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <utility>
#include <vector>

#include "object/particle.hpp"
#include "view/view.hpp"

namespace sbody::test {
enum class ArrivalMethod { NEWTON, NEWTON_INTERPOLATION, BISECTION };

template <typename T>
struct ArrivalSample {
    T time_, arrival_, alpha_, beta_, dt_darrival_;
};

template <typename T>
struct ArrivalRun {
    std::vector<ArrivalSample<T>> samples_;
    std::size_t traces_ = 0;
    int status_ = StatusCode::SUCCESS;
};

// Match increasing reception times in seconds for a distant static observer.
// Each trial starts from a saved orbit state. An overshoot never advances the next epoch's lower bound.
template <typename T>
ArrivalRun<T> traceArrivalTimes(const Particle<T> &initial, const View<T> &view, T second, std::span<const double> targets,
                                ArrivalMethod method, T tolerance, const InfraContext &context) {
    using std::abs, std::isfinite;
    using State = boost::numeric::ublas::bounded_vector<T, 8>;
    using Record = boost::numeric::ublas::bounded_vector<T, 5>;
    // Enough halvings for a sub-microsecond bracket over the entire Paper I time span.
    constexpr int MAX_TRIALS = 64;
    constexpr T CUTOFF_RADIUS = 3.; // Same radial cutoff as calculateHotspotOrbit.
    // Do not bridge a resolved image jump even when the time bracket is small (0.05 microarcseconds at Sgr A*).
    constexpr T MAX_SCREEN_SPAN = 0.01;
    const bool interpolate = method == ArrivalMethod::NEWTON_INTERPOLATION;
    // Use the production ray tolerances for all methods to isolate observation-time matching.
    constexpr T TRACE_ACCURACY = 1.e-11;
    ArrivalRun<T> run;
    std::optional<Particle<T>> orbit(initial);
    T t = 0., h = 1.;
    State position;
    Record record;
    orbit->position(position);
    if (position[1] < CUTOFF_RADIUS) {
        run.status_ = StatusCode::FALL_INTO_BLACK_HOLE;
        return run;
    }
    ++run.traces_;
    run.status_ = view.trace(position, TimeSystem::T, record, TRACE_ACCURACY, TRACE_ACCURACY, false, false, context);
    if (run.status_ != StatusCode::SUCCESS) {
        return run;
    }
    const T origin = record[3] / second;
    ArrivalSample<T> lower{0., 0., record[0], record[1], record[2] / position[4]};
    // The tolerance bounds the coordinate-time span for interpolation, otherwise the arrival residual.
    for (const T target : targets) {
        if (!isfinite(target) || target < lower.arrival_ || !(tolerance > 0.)) {
            run.status_ = StatusCode::INVALID_ARGUMENT;
            return run;
        }
        if (target == lower.arrival_) {
            run.samples_.push_back(lower);
            continue;
        }
        std::optional<ArrivalSample<T>> right;
        T upper = std::numeric_limits<T>::infinity();
        const T interval = target - lower.arrival_;
        auto current = lower;
        bool matched = false;
        for (int iteration = 0; iteration < MAX_TRIALS; ++iteration) {
            T next;
            if (method != ArrivalMethod::BISECTION) {
                // g = d(tau_emit)/d(tau_obs), position[4] = d(tau_emit)/dt_emit, d(tau_obs)/dt_obs ~ 1.
                T step = (target - current.arrival_) * current.dt_darrival_;
                // Aim just beyond a nearby root to obtain two actual samples for interpolation.
                if (interpolate && abs(step) < tolerance / 2) {
                    step = std::copysign(tolerance / 2, step);
                }
                next = current.time_ + step;
            } else {
                // Independent reference: advance by a fixed interval until bracketed.
                next = isfinite(upper) ? std::midpoint(lower.time_, upper) : lower.time_ + interval;
            }
            if (!(next > lower.time_ && next < upper)) {
                if (!isfinite(upper)) {
                    run.status_ = StatusCode::NUMERIC_ERROR;
                    return run;
                }
                next = std::midpoint(lower.time_, upper);
            }
            auto trial = *orbit;
            T trial_time = t, trial_step = h;
            const int status = trial.integratorApply(trial_time, next * second, trial_step, 0.);
            if (status != StatusCode::SUCCESS || trial.position(1) < CUTOFF_RADIUS) {
                // A prediction can overshoot the last observable point. Retry from the saved orbit.
                right.reset();
                upper = next;
                current = lower;
                continue;
            }
            trial.position(position);
            ++run.traces_;
            run.status_ = view.trace(position, TimeSystem::T, record, TRACE_ACCURACY, TRACE_ACCURACY, false, false, context);
            if (run.status_ != StatusCode::SUCCESS) {
                return run;
            }
            const T time = trial_time / second;
            current = {time, time + origin - record[3] / second, record[0], record[1], record[2] / position[4]};
            if (!isfinite(current.arrival_) || !(current.dt_darrival_ > 0.) || !isfinite(current.dt_darrival_)) {
                run.status_ = StatusCode::NUMERIC_ERROR;
                return run;
            }
            const T residual = current.arrival_ - target;
            const bool matched_time = residual == 0. || (!interpolate && abs(residual) <= tolerance);
            if (residual <= 0.) {
                lower = current;
                orbit.emplace(std::move(trial));
                t = trial_time;
                h = trial_step;
            } else {
                upper = time;
                right = current;
            }
            if (matched_time) {
                run.samples_.push_back(current);
                matched = true;
                break;
            }
            if (interpolate && right && upper - lower.time_ <= tolerance &&
                std::hypot(right->alpha_ - lower.alpha_, right->beta_ - lower.beta_) <= MAX_SCREEN_SPAN) {
                const T weight = (target - lower.arrival_) / (right->arrival_ - lower.arrival_);
                if (!(weight >= 0. && weight <= 1.)) {
                    run.status_ = StatusCode::NUMERIC_ERROR;
                    return run;
                }
                run.samples_.push_back(
                    {std::lerp(lower.time_, upper, weight), target, std::lerp(lower.alpha_, right->alpha_, weight),
                     std::lerp(lower.beta_, right->beta_, weight), std::lerp(lower.dt_darrival_, right->dt_darrival_, weight)});
                matched = true;
                break;
            }
        }
        if (!matched) {
            run.status_ = StatusCode::MAX_ITERATIONS_EXCEEDED;
            return run;
        }
    }
    return run;
}
} // namespace sbody::test
