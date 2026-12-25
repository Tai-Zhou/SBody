/**
 * @file
 * @brief Radial boundaries and emission properties of accretion disks.
 */

#pragma once

#include "metric/metric.hpp"
#include "object/object.hpp"

namespace sbody {
template <typename T>
class Disk : public Object<T> {
  protected:
    const T inner_radius_;
    const T outer_radius_;

  public:
    Disk(const Metric<T> &metric, T inner_radius, T outer_radius)
        : Object(metric), inner_radius_(inner_radius), outer_radius_(outer_radius) {}
    T angularVelocity(T radius) const = 0;
    T temperature(T radius) const = 0;
    T intensity(T radius) const = 0;
};
} // namespace sbody
