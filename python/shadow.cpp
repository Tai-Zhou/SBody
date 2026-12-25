/**
 * @file shadow.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-04-02
 *
 * @copyright Copyright (c) 2026
 */

#include <cassert>
#include <cmath>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl_bind.h>

#include "math/scalar.hpp"

namespace py = pybind11;
using namespace sbody;
using namespace std;

constexpr double SHADOW_TRACE_ABS_ACC = 1e-12;

py::array_t<double> calculateShadowSilhouette(const py::array_t<double> black_hole_parameters, int metric) {
    return py::array_t<double>();
}

py::array_t<double> shadowChi2(const py::array_t<double> observed_shadow_silhouette,
                               const py::array_t<double> black_hole_parameters, int metric, double resolution) {
    int data_point_number = observed_shadow_silhouette.shape(0);
    auto observed_shadow_silhouette_reader = observed_shadow_silhouette.unchecked<2>();
    vector<double> corresponding_weight(data_point_number);
    resolution = 0.5 / resolution;
    for (int i = 1; i < data_point_number; ++i) {
        double half_distance =
            resolution * sqrt(power2(observed_shadow_silhouette_reader(i, 0) - observed_shadow_silhouette_reader(i - 1, 0)) +
                              power2(observed_shadow_silhouette_reader(i, 1) - observed_shadow_silhouette_reader(i - 1, 1)));
        corresponding_weight[i] += half_distance;
        corresponding_weight[i - 1] += half_distance;
    }
    double half_distance =
        resolution *
        sqrt(power2(observed_shadow_silhouette_reader(data_point_number - 1, 0) - observed_shadow_silhouette_reader(0, 0)) +
             power2(observed_shadow_silhouette_reader(data_point_number - 1, 1) - observed_shadow_silhouette_reader(0, 1)));
    corresponding_weight[data_point_number - 1] += half_distance;
    corresponding_weight[0] += half_distance;
    auto result = py::array_t<double>(data_point_number);
    auto result_writer = result.mutable_unchecked();
    auto calculated_shadow_silhouette = calculateShadowSilhouette(black_hole_parameters, metric);
    auto calculated_shadow_silhouette_reader = calculated_shadow_silhouette.unchecked<2>();
    for (int i = 0; i < data_point_number; ++i) {
        result_writer(i) = corresponding_weight[i] *
                           sqrt(power2(calculated_shadow_silhouette_reader(i, 0) - observed_shadow_silhouette_reader(i, 0)) +
                                power2(calculated_shadow_silhouette_reader(i, 1) - observed_shadow_silhouette_reader(i, 1)));
    }
    return result;
}
