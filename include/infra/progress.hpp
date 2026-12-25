/**
 * @file
 * @brief Progress bars for individual and concurrent calculations.
 */

#pragma once

#include <cstddef>
#include <deque>
#include <mutex>
#include <string>
#include <utility>

#include <indicators/block_progress_bar.hpp>
#include <indicators/cursor_control.hpp>
#include <indicators/dynamic_progress.hpp>

namespace sbody {
/// Manage progress bars for concurrent calculations.
class ProgressBar : public indicators::DynamicProgress<indicators::BlockProgressBar> {
  private:
    using indicators::DynamicProgress<indicators::BlockProgressBar>::push_back;

    // Appending a bar must preserve the references held by DynamicProgress.
    std::deque<indicators::BlockProgressBar> owned_bars_;
    std::mutex bars_mutex_;

  public:
    ProgressBar(int color, std::string prefix_text);
    ~ProgressBar();

    template <typename... Options>
    // NOLINTNEXTLINE(readability-identifier-naming)
    std::size_t emplace_back(Options&&... options) {
        const std::lock_guard lock(bars_mutex_);
        auto& bar = owned_bars_.emplace_back(std::forward<Options>(options)...);
        try {
            return push_back(bar);
        } catch (...) {
            owned_bars_.pop_back();
            throw;
        }
    }

    void tick(int index);
    /**
     * @brief Update a progress bar.
     *
     * @param index Index of the bar in the container.
     * @param progress Completion percentage.
     */
    void setProgress(int index, double progress);
    /**
     * @brief Set a specific progress bar as completed.
     *
     * @param index index of the progress bar in the container
     * @param prefix prefix shown in the completed progress bar
     */
    void setComplete(int index, std::string prefix);
};

} // namespace sbody
