/**
 * @file trace.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-11-13
 *
 * @copyright Copyright (c) 2026
 *
 */

#include <pybind11/cast.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/precision.hpp"
#include "metric/metrics.hpp"
#include "view/view.hpp"

namespace py = pybind11;
namespace ublas = boost::numeric::ublas;
using namespace sbody;

constexpr real_t TRACE_ABS_ACC = 1e-12;
constexpr real_t TRACE_REL_ACC = 1e-12;
constexpr int TIME_OUT_SECONDS = 5;
constexpr LogLevel TRACE_LOG_LEVEL = LogLevel::ERROR;
constexpr FILE *TRACE_STD_OUT = nullptr;
constexpr FILE *TRACE_STD_ERR = nullptr;

py::array_t<double> fastTrace(const real_t r_observer, const real_t theta_observer, const real_t sin_theta_observer,
                              const real_t cos_theta_observer, const real_t r_target, const real_t theta_target,
                              const real_t phi_target) {
    InfraContext infra_context(TRACE_LOG_LEVEL, TRACE_STD_OUT, TRACE_STD_ERR);
    ublas::bounded_vector<real_t, 8> photon;
    real_t alpha = 0., beta = 0., photon_time;
    if (int status = Schwarzschild<real_t>().fastTrace(r_observer, theta_observer, sin_theta_observer, cos_theta_observer,
                                                       r_target, theta_target, phi_target, alpha, beta, photon, photon_time,
                                                       TRACE_ABS_ACC, TRACE_REL_ACC, infra_context);
        status != StatusCode::SUCCESS)
        return py::array_t<double>();
    std::vector<double> result(11);
    for (std::size_t index = 0; index < 8; ++index)
        result[index] = photon[index];
    result[8] = photon_time;
    result[9] = alpha;
    result[10] = beta;
    py::array::ShapeContainer result_shape(std::vector<std::size_t>{11});
    return py::array_t<double>(result_shape, result.data());
}

std::tuple<py::array_t<double>, py::array_t<double>, int>
tracePhotonPath(const real_t r_observer, const real_t theta_observer, const real_t iota,
                const py::array_t<double, py::array::c_style> target_photon, const real_t propagation_time,
                const real_t absolute_accuracy, const real_t relative_accuracy) {
    if (target_photon.ndim() != 1 || target_photon.size() != 8)
        return {py::array_t<double>(), py::array_t<double>(), StatusCode::INVALID_ARGUMENT};

    ublas::bounded_vector<real_t, 8> photon;
    for (std::size_t index = 0; index < 8; ++index)
        photon[index] = target_photon.at(index);

    Schwarzschild<real_t> metric;
    View<real_t> view(metric, r_observer, theta_observer, iota);
    std::vector<PhotonPathPoint<real_t>> points;
    if (int status = view.photonPath(photon, propagation_time, absolute_accuracy, relative_accuracy, points);
        status != StatusCode::SUCCESS)
        return {py::array_t<double>(), py::array_t<double>(), status};

    const std::size_t point_count = points.size();
    std::vector<double> coordinate_data(point_count * 4UL);
    std::vector<double> state_data(point_count * 8UL);
    for (std::size_t point_index = 0; point_index < point_count; ++point_index) {
        coordinate_data[4UL * point_index] = points[point_index].coordinate_time;
        for (std::size_t coordinate_index = 0; coordinate_index < 3; ++coordinate_index)
            coordinate_data[4UL * point_index + coordinate_index + 1] = points[point_index].photon[coordinate_index + 1];
        for (std::size_t state_index = 0; state_index < 8; ++state_index)
            state_data[8UL * point_index + state_index] = points[point_index].photon[state_index];
    }
    py::array::ShapeContainer coordinate_shape({static_cast<py::ssize_t>(point_count), 4});
    py::array::ShapeContainer state_shape({static_cast<py::ssize_t>(point_count), 8});
    py::array_t<double> coordinates(coordinate_shape, coordinate_data.data());
    py::array_t<double> photon_states(state_shape, state_data.data());
    return {coordinates, photon_states, StatusCode::SUCCESS};
}

std::tuple<double, int> photonDopplerFactor(const py::array_t<double, py::array::c_style> object_position,
                                            const py::array_t<double, py::array::c_style> photon_position) {
    if (object_position.ndim() != 1 || object_position.size() != 8 || photon_position.ndim() != 1 ||
        photon_position.size() != 8)
        return {std::numeric_limits<double>::quiet_NaN(), StatusCode::INVALID_ARGUMENT};

    ublas::bounded_vector<real_t, 8> object;
    ublas::bounded_vector<real_t, 8> photon;
    for (std::size_t index = 0; index < 8; ++index) {
        object[index] = object_position.at(index);
        photon[index] = photon_position.at(index);
    }
    const double doppler_factor = Schwarzschild<real_t>().dopplerFactor(object, photon, TimeSystem::T, TimeSystem::T);
    return {doppler_factor, std::isfinite(doppler_factor) ? StatusCode::SUCCESS : StatusCode::NUMERIC_ERROR};
}

void bindTraceModule(py::module_ &m) {
    m.def("fast_trace", &fastTrace, py::arg("r_observer"), py::arg("theta_observer"), py::arg("sin_theta_observer"),
          py::arg("cos_theta_observer"), py::arg("r_target"), py::arg("theta_target"), py::arg("phi_target"),
          R"pbdoc(Trace a photon between observer and target in Schwarzschild spacetime.)pbdoc");
    m.def(
        "trace_photon_path", &tracePhotonPath, py::arg("r_observer"), py::arg("theta_observer"), py::arg("iota"),
        py::arg("target_photon"), py::arg("propagation_time"), py::arg("absolute_accuracy"), py::arg("relative_accuracy"),
        R"pbdoc(Return photon coordinates and states at accepted adaptive integration steps in Schwarzschild spacetime.)pbdoc");
    m.def("photon_doppler_factor", &photonDopplerFactor, py::arg("object_position"), py::arg("photon_position"),
          R"pbdoc(Return the photon Doppler factor g = E_obs/E_emit and a status code.)pbdoc");
}
