/**
 * @file
 * @brief Interface for photon intersections and energy measurements at an object.
 */

#pragma once

#include <boost/numeric/ublas/matrix.hpp>

#include "metric/metric.hpp"

template <typename T, std::size_t N>
using bounded_vector = boost::numeric::ublas::bounded_vector<T, N>;
template <typename T, std::size_t M, std::size_t N>
using bounded_matrix = boost::numeric::ublas::bounded_matrix<T, M, N>;

namespace sbody {
/// Represent an object that can interact with traced photons.
template <typename T>
class Object {
  protected:
    const Metric<T> &metric_;

  public:
    /// Bind the object to a metric that must outlive it.
    Object(const Metric<T> &metric) : metric_(metric) {}
    /**
     * @brief Test a photon trajectory segment for intersection with the object.
     *
     * @param current Photon state at the end of the step.
     * @param last Photon state at the beginning of the step.
     * @return True if the segment intersects the object.
     */
    virtual bool hit(const bounded_vector<T, 8> &current, const bounded_vector<T, 8> &last) const = 0;

    /**
     * @brief Measure a photon in the object's rest frame.
     *
     * @param photon Eight-component photon state at the object.
     * @param photon_time Time variable used by the photon state.
     * @return Photon energy measured by the object.
     */
    virtual T photonEnergy(const boost::numeric::ublas::bounded_vector<T, 8> &photon, TimeSystem photon_time) const = 0;
};
} // namespace sbody
