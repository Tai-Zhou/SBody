/**
 * @file
 * @brief Metric names, model parameters and construction of spacetime models.
 */

#pragma once

#include <memory>
#include <string>

#include <boost/math/tools/precision.hpp>

#include "metric/kerr.hpp"
#include "metric/kerr_newman.hpp"
#include "metric/kerr_newman_taub_nut.hpp"
#include "metric/kerr_taub_nut.hpp"
#include "metric/metric.hpp"
#include "metric/post_newtonian.hpp"
#include "metric/reissner_nordstrom.hpp"
#include "metric/schwarzschild.hpp"

namespace sbody {
enum class MetricType {
    POST_NEWTONIAN,
    SCHWARZSCHILD,
    REISSNER_NORDSTROM,
    KERR,
    KERR_NEWMAN,
    KERR_TAUB_NUT,
    KERR_NEWMAN_TAUB_NUT,
};
/// @throws std::invalid_argument If the metric name is unknown after ignoring case and hyphens.
inline MetricType getMetricType(const std::string &name) {
    std::string lower_name;
    std::remove_copy(name.begin(), name.end(), std::back_inserter(lower_name), '-');
    std::transform(lower_name.begin(), lower_name.end(), lower_name.begin(), ::tolower);
    if (lower_name == "postnewtonian") {
        return MetricType::POST_NEWTONIAN;
    } else if (lower_name == "schwarzschild") {
        return MetricType::SCHWARZSCHILD;
    } else if (lower_name == "reissnernordstrom") {
        return MetricType::REISSNER_NORDSTROM;
    } else if (lower_name == "kerr") {
        return MetricType::KERR;
    } else if (lower_name == "kerrnewman") {
        return MetricType::KERR_NEWMAN;
    } else if (lower_name == "kerrtaubnut") {
        return MetricType::KERR_TAUB_NUT;
    } else if (lower_name == "kerrnewmantaubnut") {
        return MetricType::KERR_NEWMAN_TAUB_NUT;
    }
    // else if (lower_name == "hayward")
    //     return MetricType::Hayward;
    throw std::invalid_argument("Invalid metric name: " + name);
}
template <typename T>
struct MetricParameters {
    int PN_ = 1;
    T PN1_ = 1.;
    T charge_ = 0.;
    T spin_ = 0.;
    T NUT_ = 0.;
};
/// @throws std::invalid_argument If the metric type is unsupported.
template <typename T>
std::unique_ptr<Metric<T>> createMetric(const MetricType type, const MetricParameters<T> &params) {
    using std::abs;
    switch (type) {
    case MetricType::POST_NEWTONIAN:
        if (params.PN_ == 1) {
            return std::make_unique<PN1<T>>(params.PN1_);
        }
        return std::make_unique<PostNewtonian<T>>(params.PN_);
    case MetricType::SCHWARZSCHILD:
        return std::make_unique<Schwarzschild<T>>();
    case MetricType::REISSNER_NORDSTROM:
        return std::make_unique<ReissnerNordstrom<T>>(params.charge_);
    case MetricType::KERR:
        if (abs(params.spin_) < boost::math::tools::forth_root_epsilon<T>()) {
            return std::make_unique<Schwarzschild<T>>();
        }
        return std::make_unique<Kerr<T>>(params.spin_);
    case MetricType::KERR_NEWMAN:
        return std::make_unique<KerrNewman<T>>(params.spin_, params.charge_);
    case MetricType::KERR_TAUB_NUT:
        return std::make_unique<KerrTaubNUT<T>>(params.spin_, params.NUT_);
    case MetricType::KERR_NEWMAN_TAUB_NUT:
        return std::make_unique<KerrNewmanTaubNUT<T>>(params.spin_, params.charge_, params.NUT_);
    default:
        throw std::invalid_argument("Invalid metric type");
    }
}
} // namespace sbody
