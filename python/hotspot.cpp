/**
 * @file hotspot.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2022-07-25
 *
 * @copyright Copyright (c) 2022
 *
 */

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <filesystem>
#include <format>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <boost/algorithm/algorithm.hpp>
#include <pybind11/cast.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "file/file.hpp"
#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/interpolation.hpp"
#include "math/precision.hpp"
#include "math/solver/polynomial.hpp"
#include "metric/metrics.hpp"
#include "object/particle.hpp"
#include "units.hpp"
#include "view/flux.hpp"
#include "view/view.hpp"

namespace py = pybind11;
namespace ublas = boost::numeric::ublas;
using namespace sbody;

constexpr real_t HOTSPOT_TRACE_INNER_RADIUS = 3.0;
// [UNT-03] formulas/unt/unt.py
constexpr real_t M_SUN_RG_IN_PARSEC_MAS = 1.0 / (20896825544594.496 * mas_in_rad);
constexpr real_t SPEED_OF_LIGHT_IN_KM_PER_SECOND = 299792.458;

constexpr std::size_t HOTSPOT_RETURN_WIDTH = 17UL;

constexpr std::size_t OBS_TIME_IDX = 0;
constexpr std::size_t OBS_FLUX_IDX = 1;
constexpr std::size_t OBS_FLUX_SIGMA_IDX = 2;
constexpr std::size_t OBS_RA_IDX = 3;
constexpr std::size_t OBS_RA_SIGMA_IDX = 4;
constexpr std::size_t OBS_DEC_IDX = 5;
constexpr std::size_t OBS_DEC_SIGMA_IDX = 6;

constexpr real_t HOTSPOT_TRACE_ABS_ACC = 1e-12;
constexpr real_t HOTSPOT_TRACE_REL_ACC = 1e-12;
constexpr int TIME_OUT_SECONDS = 5;
constexpr LogLevel HOTSPOT_LOG_LEVEL = LogLevel::ERROR;
constexpr FILE *HOTSPOT_STD_OUT = nullptr;
constexpr FILE *HOTSPOT_STD_ERR = nullptr;

py::array_t<double> hotspotExit(const std::vector<real_t> &x, const InfraContext &infra_context) {
    for (size_t i = 0; i < x.size(); ++i)
        infra_context.logger_.info("x[{}]={}", i, x[i]);
    return py::array_t<double>();
}

std::unique_ptr<Metric<real_t>> getMetric(int metric, real_t spin) {
    if (metric == 1 || (metric == 2 && abs(spin) < boost::math::tools::forth_root_epsilon<real_t>()))
        return std::make_unique<Schwarzschild<real_t>>();
    else if (metric == 2)
        return std::make_unique<Kerr<real_t>>(spin);
    throw std::invalid_argument("Metric Error!");
}

std::array<std::vector<double>, 7> extractObservationalData(py::array_t<double, py::array::c_style> obs_data) {
    if (obs_data.ndim() != 2 || obs_data.shape(0) != 7) {
        throw std::invalid_argument("obs_data must have shape (7, data_num)");
    }

    const auto data_num = static_cast<std::size_t>(obs_data.shape(1));
    std::array<std::vector<real_t>, 7> result;
    const auto data = obs_data.unchecked<2>();

    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i].reserve(data_num);
        for (std::size_t sample = 0; sample < data_num; ++sample)
            result[i].push_back(data(i, sample));
    }
    return result;
}

std::vector<std::array<std::vector<double>, 7>>
extractObservationalDataList(std::vector<py::array_t<double, py::array::c_style>> &obs_data_list) {
    std::vector<std::array<std::vector<double>, 7>> result;
    for (auto obs_data : obs_data_list) {
        result.push_back(extractObservationalData(obs_data));
    }
    return result;
}

// [UNT-05] formulas/unt/unt.py
int initializeHotspotMotion(const Unit<real_t> &unit, Hotspot<real_t> &hotspot, const std::vector<real_t> &x,
                            const Metric<real_t> &metric, int mode) {
    const real_t R = x[2] * unit.pc;
    const real_t r = x[7] * R * mas_in_rad;
    const real_t inclination = x[5] * M_PI / 180.;
    const real_t rotation = x[6] * M_PI / 180.;
    if (mode == 0) { // circular
        return hotspot.initializeCircular(r, x[8] * M_PI / 180., x[9]);
    } else if (mode == 1) { // geodesic
        return hotspot.initializeGeodesic(r, x[8] * M_PI / 180., x[9] * M_PI / 180., x[10] * M_PI / 180., x[11], x[12],
                                          inclination, rotation);
    } else if (mode == 2) { // conical
        return hotspot.initializeConical(r, x[8] * M_PI / 180., x[9] * M_PI / 180., x[10], x[11], false);
    } else if (mode == 3) { // cylindrical
        return hotspot.initializeCylindrical(r, x[8] * M_PI / 180., x[9] * R * mas_in_rad, x[10], x[11], false);
    } else if (mode == 4) { // conical fixed energy
        return hotspot.initializeConical(r, x[8] * M_PI / 180., x[9] * M_PI / 180., x[10], x[11], true);
    } else if (mode == 5) { // cylindrical fixed energy
        return hotspot.initializeCylindrical(r, x[8] * M_PI / 180., x[9] * R * mas_in_rad, x[10], x[11], true);
        // [ORB-19] formulas/orb/orbit.py
    } else if (mode == 6) { // geodesic with v_r/v_phi replaced with energy and angular momentum
        if (metric.name() == "Schwarzschild") {
            real_t dtau_dt = (1. - 2. / r) / x[11];
            real_t dphi_dt = x[12] / power2(r) * dtau_dt;
            real_t dr_dt = -squareRoot((1. - 2. / r - power2(dtau_dt) - power2(r * dphi_dt)) * (1. - 2. / r));
            // initializeGeodesic expects the linear tangential velocity in the orbital plane.
            return hotspot.initializeGeodesic(r, x[8] * M_PI / 180., x[9] * M_PI / 180., x[10] * M_PI / 180., dr_dt,
                                              r * dphi_dt, inclination, rotation);
        } else {
            return hotspot.initializeKerrGeodesicWithEnergyAndAxialAngularMomentum(
                r, x[8] * M_PI / 180., x[9] * M_PI / 180., x[10] * M_PI / 180., x[11], x[12], inclination, rotation);
        }
        // [ORB-20] formulas/orb/orbit.py
    } else if (mode == 7) { // conical with conserved L_z (Schwarzschild only)
        if (metric.name() != "Schwarzschild")
            return StatusCode::NOT_IMPLEMENTED;
        const real_t theta = x[8] * M_PI / 180.;
        const real_t f = 1. - 2. / r, g33 = power2(r * std::sin(theta));
        const real_t numerator = f - power2(x[10]) / f;
        if (g33 == 0. || numerator <= 0.)
            return StatusCode::DOMAIN_ERROR;
        const real_t dtau_dt = std::sqrt(numerator / (1. + power2(x[11]) / g33));
        const real_t dphi_dt = x[11] * dtau_dt / g33;
        return hotspot.initializeConical(r, theta, x[9] * M_PI / 180., x[10], dphi_dt, false);
    }
    return StatusCode::INVALID_ARGUMENT;
}

Hotspot<real_t> initializeHotspot(const Unit<real_t> &unit, Metric<real_t> &metric, const std::vector<real_t> &x,
                                  int motion_mode, const InfraContext &infra_context) {
    // [ORB-18] formulas/orb/orbit.py
    const std::array<int, 8> offset = {10, 13, 12, 12, 12, 12, 13, 12};
    Hotspot<real_t> hotspot(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC,
                            x[offset[motion_mode]], x[offset[motion_mode] + 1], x[offset[motion_mode] + 2] * unit.s,
                            x[offset[motion_mode] + 3] * unit.s, false);
    if (motion_mode >= 0 && initializeHotspotMotion(unit, hotspot, x, metric, motion_mode) != StatusCode::SUCCESS) {
        infra_context.logger_.error("initializeHotspot error!");
        throw std::runtime_error("initializeHotspot error!");
    }
    return hotspot;
}

py::array_t<double> calculateHotspotFullOrbit(const std::vector<real_t> &x, int metric, int mode, bool gr_time_delay,
                                              real_t t1) {
    Unit unit(x[0]);
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    const real_t R = x[2] * unit.pc, inclination = x[5] * M_PI / 180., rotation = x[6] * M_PI / 180.;
    std::unique_ptr<Metric<real_t>> main_metric;
    try {
        main_metric = getMetric(metric, x[1]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return py::array_t<double>();
    }
    std::unique_ptr<View<real_t>> view_ptr = std::make_unique<View<real_t>>(*main_metric, R, inclination, rotation);
    Hotspot hotspot = initializeHotspot(unit, *main_metric, x, mode, infra_context);
    // (*main_metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC,
    // x.at(offset[mode]), x.at(offset[mode] + 1), x.at(offset[mode] + 2) * unit.s, x.at(offset[mode] + 3), false);
    real_t t = 0., tStep = 0., tRec = 0.25 * unit.s;
    std::size_t tStepNumber = t1 * 4;
    ublas::bounded_vector<real_t, 8> position;
    ublas::bounded_vector<real_t, 5> view_info;
    hotspot.position(position);
    real_t h = 1.;
    int status = 0;
    auto result = py::array_t<double>(tStepNumber * HOTSPOT_RETURN_WIDTH);
    double *result_ptr = result.mutable_data();
    for (size_t i = 0; i < tStepNumber; ++i) {
        tStep += tRec;
        if (status = hotspot.integratorApply(t, tStep, h); status != StatusCode::SUCCESS)
            infra_context.logger_.warning("[!] IntegratorApply status = {}", status);
        hotspot.position(position);
        if (gr_time_delay) {
            if (view_ptr->trace(position, TimeSystem::T, view_info, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC, false, true,
                                infra_context) != StatusCode::SUCCESS) {
                infra_context.logger_.error("Trace star this position Error!");
                result_ptr[0] = NAN;
                result_ptr += HOTSPOT_RETURN_WIDTH;
                continue;
            }
            view_info[3] /= unit.s;
            std::copy(view_info.begin(), view_info.end(), result_ptr + 10);
            // result_ptr[15] = Flux(hotspot.Luminosity(tStep), result_ptr[14], result_ptr[12]);
            // result_ptr[16] = FluxDensity(hotspot.SpectralDensity(tStep, result_ptr[12]), result_ptr[14]);
        }
        sphericalToCartesian(position);
        std::copy(position.begin(), position.end(), result_ptr);
        result_ptr[8] = t / unit.s;

        const real_t delta_epsilon = 1. - 2. / hypot(result_ptr[1], result_ptr[2], result_ptr[3]);
        result_ptr[9] = ((1. - result_ptr[7] / sqrt(delta_epsilon)) /
                             sqrt(delta_epsilon - hypotSquare(result_ptr[5], result_ptr[6], result_ptr[7])) -
                         1.) *
                        SPEED_OF_LIGHT_IN_KM_PER_SECOND;
        result_ptr[15] = hotspot.energy();
        result_ptr[16] = hotspot.angularMomentum();
        result_ptr += HOTSPOT_RETURN_WIDTH;
    }
    return result.reshape({tStepNumber, HOTSPOT_RETURN_WIDTH});
}

// [OBS-05] formulas/obs/obs.py
int calculateHotspotOrbitWithGRDelay(
    const Unit<real_t> &unit, View<real_t> &view, const Hotspot<real_t> &hotspot, const std::array<real_t, 9> &estimate_step,
    std::size_t &estimate_idx, const std::vector<real_t> &obs_time, std::size_t &idx, real_t this_obs_time, real_t &gr_offset,
    real_t t, real_t t0, real_t t_step, real_t t_rec, const ublas::bounded_vector<real_t, 8> &last_position,
    const ublas::bounded_vector<real_t, 8> &this_position, ublas::bounded_vector<real_t, 8> &cartesian_position,
    ublas::bounded_vector<real_t, 5> &last_view_info, ublas::bounded_vector<real_t, 5> &this_view_info,
    ublas::bounded_vector<real_t, 2> &last_hotspot_info, ublas::bounded_vector<real_t, 2> &this_hotspot_info,
    real_t &last_gr_obs_time, real_t &this_gr_obs_time, double *&result_ptr, bool calculate_magnification,
    const InfraContext &infra_context) {
    if (int status = view.trace(this_position, TimeSystem::T, this_view_info, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC,
                                calculate_magnification, false, infra_context);
        status != StatusCode::SUCCESS) {
        if (this_obs_time + gr_offset - 0.1 > obs_time.at(idx)) {
            return status;
        }
        if (estimate_idx + 2 < estimate_step.size())
            ++estimate_idx;
        return StatusCode::SUCCESS;
    }
    this_view_info[3] /= unit.s;
    this_gr_obs_time = t / unit.s + t0 - this_view_info[3];
    // if (calculate_magnification) {
    // 	this_view_info[5] = Flux(hotspot.Luminosity(tStep), this_view_info[4], this_view_info[2]);
    // 	this_view_info[6] = FluxDensity(hotspot.SpectralDensity(tStep, this_view_info[2]), this_view_info[4]);
    // }
    this_hotspot_info[0] = hotspot.energy();
    this_hotspot_info[1] = hotspot.angularMomentum();
    gr_offset = this_gr_obs_time - this_obs_time;
    if (abs(gr_offset) > 3600.) { // difference between Romer delay and full GR delay
        return StatusCode::FAILURE;
    }
    if (++estimate_idx >= estimate_step.size()) {
        estimate_idx = 0;
        if (std::min(std::abs(obs_time.at(idx) - last_gr_obs_time), std::abs(obs_time.at(idx) - this_gr_obs_time)) >
            10. * std::abs(this_gr_obs_time - last_gr_obs_time))
            return StatusCode::NUMERIC_ERROR;
        interpolateSphericalPositionToCartesian(static_cast<real_t>(obs_time.at(idx)), last_gr_obs_time, this_gr_obs_time,
                                                last_position, this_position, cartesian_position);
        std::copy(cartesian_position.begin(), cartesian_position.end(), result_ptr);
        result_ptr[8] = linearInterpolation(static_cast<real_t>(obs_time.at(idx)), last_gr_obs_time, this_gr_obs_time,
                                            t_step - t_rec, t_step) /
                        unit.s;
        const real_t delta_epsilon = 1. - 2. / hypot(result_ptr[1], result_ptr[2], result_ptr[3]);
        result_ptr[9] = ((1. - result_ptr[7] / sqrt(delta_epsilon)) /
                             sqrt(delta_epsilon - hypotSquare(result_ptr[5], result_ptr[6], result_ptr[7])) -
                         1.) *
                        SPEED_OF_LIGHT_IN_KM_PER_SECOND;
        linearInterpolation(static_cast<real_t>(obs_time.at(idx)), last_gr_obs_time, this_gr_obs_time, last_view_info,
                            this_view_info, result_ptr + 10);
        linearInterpolation(static_cast<real_t>(obs_time.at(idx)), last_gr_obs_time, this_gr_obs_time, last_hotspot_info,
                            this_hotspot_info, result_ptr + 15);
        result_ptr += HOTSPOT_RETURN_WIDTH;
        ++idx;
    }
    last_gr_obs_time = this_gr_obs_time;
    swap(last_view_info, this_view_info);
    swap(last_hotspot_info, this_hotspot_info);
    return StatusCode::SUCCESS;
}

// [OBS-05] formulas/obs/obs.py
int calculateHotspotOrbitWithRomerDelay(const Unit<real_t> &unit, View<real_t> &view, const Hotspot<real_t> &hotspot,
                                        const std::vector<real_t> &obs_time, std::size_t &idx, real_t last_obs_time,
                                        real_t this_obs_time, real_t t_step, real_t t_rec,
                                        ublas::bounded_vector<real_t, 8> &last_position,
                                        ublas::bounded_vector<real_t, 8> &this_position,
                                        ublas::bounded_vector<real_t, 8> &cartesian_position,
                                        ublas::bounded_vector<real_t, 5> &last_view_info, double *&result_ptr, bool ray_tracing,
                                        bool calculate_magnification, const InfraContext &infra_context) {
    interpolateSphericalPositionToCartesian(static_cast<real_t>(obs_time.at(idx)), last_obs_time, this_obs_time, last_position,
                                            this_position, cartesian_position);
    std::copy(cartesian_position.begin(), cartesian_position.end(), result_ptr);
    if (ray_tracing) {
        cartesianToSpherical(cartesian_position);
        if (int status = view.trace(cartesian_position, TimeSystem::T, last_view_info, HOTSPOT_TRACE_ABS_ACC,
                                    HOTSPOT_TRACE_REL_ACC, calculate_magnification, false, infra_context);
            status != StatusCode::SUCCESS) {
            infra_context.logger_.error("Trace star position Error!");
            return status;
        }
        last_view_info[3] /= unit.s;
        std::copy(last_view_info.begin(), last_view_info.end(), result_ptr + 10);
        // if (calculate_magnification) {
        // 	result_ptr[15] = Flux(hotspot.Luminosity(tStep), static_cast<real_t>(result_ptr[14]),
        // static_cast<real_t>(result_ptr[12])); 	result_ptr[16] = FluxDensity(hotspot.SpectralDensity(tStep,
        // result_ptr[12]), static_cast<real_t>(result_ptr[14]));
        // }
        result_ptr[15] = hotspot.energy();
        result_ptr[16] = hotspot.angularMomentum();
    }
    result_ptr[8] =
        linearInterpolation(static_cast<real_t>(obs_time.at(idx)), last_obs_time, this_obs_time, t_step - t_rec, t_step) /
        unit.s;
    const real_t delta_epsilon = 1. - 2. / hypot(result_ptr[1], result_ptr[2], result_ptr[3]);
    result_ptr[9] = ((1. - result_ptr[7] / sqrt(delta_epsilon)) /
                         sqrt(delta_epsilon - hypotSquare(result_ptr[5], result_ptr[6], result_ptr[7])) -
                     1.) *
                    SPEED_OF_LIGHT_IN_KM_PER_SECOND;
    result_ptr += HOTSPOT_RETURN_WIDTH;
    ++idx;
    return StatusCode::SUCCESS;
}

std::tuple<py::array_t<double>, int> calculateHotspotOrbit(const std::vector<real_t> &x, int metric, int mode, bool ray_tracing,
                                                           bool gr_time_delay, const std::vector<real_t> &obs_time,
                                                           bool calculate_magnification, const InfraContext &infra_context) {
    Unit unit(x[0]);
#ifdef SBODY_RELEASE
    auto t_start = std::chrono::steady_clock::now();
#endif
    const std::array<real_t, 9> estimate_step = {120., 60., 30., 10., 3., 1., 0.5, 0.1, 0.};
    std::size_t estimate_idx = 0;
    real_t this_gr_obs_time, last_gr_obs_time, gr_offset = 0.;
    real_t R = x[2] * unit.pc, inclination = x[5] * M_PI / 180., rotation = x[6] * M_PI / 180.;
    std::unique_ptr<Metric<real_t>> main_metric;
    std::unique_ptr<View<real_t>> view_ptr;
    try {
        main_metric = getMetric(metric, x[1]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
    }
    view_ptr = std::make_unique<View<real_t>>(*main_metric, R, inclination, rotation);
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, x, mode, infra_context);
    real_t t = 0., t_step = 0., t_rec = 0.1 * unit.s, t0, last_obs_time = 0., this_obs_time;
    ublas::bounded_vector<real_t, 8> last_position, this_position, cartesian_position;
    ublas::bounded_vector<real_t, 5> last_view_info, this_view_info;
    ublas::bounded_vector<real_t, 2> last_hotspot_info, this_hotspot_info;
    const real_t sin_inc = sin(inclination), cos_inc = cos(inclination);
    hotspot.position(last_position);
    if (last_position[1] < HOTSPOT_TRACE_INNER_RADIUS) {
        infra_context.logger_.error("[!] R < {}, stop!", HOTSPOT_TRACE_INNER_RADIUS);
        return {py::array_t<double>(), StatusCode::FALL_INTO_BLACK_HOLE};
    }
    real_t x0 = last_position[1] * abs(sin(last_position[2])) * cos(last_position[3]),
           z0 = last_position[1] * cosTheta(last_position[2]);
    if (gr_time_delay) {
        if (int status = view_ptr->trace(last_position, TimeSystem::T, last_view_info, HOTSPOT_TRACE_ABS_ACC,
                                         HOTSPOT_TRACE_REL_ACC, calculate_magnification, false, infra_context);
            status != StatusCode::SUCCESS) {
            // PrintlnError("Initially trace star Error!");
            auto numpy = File(FileFormat::NUMPY,
                              std::format("log/hotspot/metric_{}/mode_{}/trace/{}", metric, mode,
                                          std::chrono::duration_cast<std::chrono::milliseconds>(
                                              std::chrono::system_clock::now().time_since_epoch())
                                              .count()),
                              {6});
            if (metric == 2)
                numpy.save(x[1]);
            else
                numpy.save(0.0);
            numpy.save(inclination);
            for (size_t i = 0; i < 4; ++i)
                numpy.save(last_position[i]);
            return {hotspotExit(x, infra_context), status};
        }
        t0 = last_view_info[3] / unit.s;
    }
    real_t vz0 = x0 * sin_inc + z0 * cos_inc;
    real_t h = 1.;
    int status = 0;
    std::size_t idx = 0, size = obs_time.size();
    auto result = py::array_t<double>(size * HOTSPOT_RETURN_WIDTH);
    double *result_ptr = result.mutable_data();
    while (true) {
#ifdef SBODY_RELEASE
        if (auto now = std::chrono::steady_clock::now(); now - t_start > std::chrono::seconds(TIME_OUT_SECONDS)) {
            // py::print("CalculateHSOrbit() timeout!");
            // auto numpy = NumPy(std::format("log/hotspot/metric_{}/mode_{}/timeout/{}", metric, mode,
            // chrono::duration_cast<chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count()),
            // {static_cast<size_t>(x.size())}); for (int j = 0; j < x.size(); ++j) 	numpy.Save(x.at(j));
            return {hotspotExit(x, infra_context), StatusCode::COMPUTATION_TIMEOUT};
        }
#endif
        t_step += t_rec;
        if (status = hotspot.integratorApply(t, t_step, h); status != StatusCode::SUCCESS) {
            return {py::array_t<double>(), status};
        }
#ifndef SBODY_RELEASE
        hotspot.normalize();
#endif
        hotspot.position(this_position);
        if (this_position[1] < HOTSPOT_TRACE_INNER_RADIUS) {
            return {py::array_t<double>(), StatusCode::FALL_INTO_BLACK_HOLE};
        }
        this_obs_time = (t + vz0 -
                         this_position[1] * (sinTheta(this_position[2]) * cos(this_position[3]) * sin_inc +
                                             cosTheta(this_position[2]) * cos_inc)) /
                        unit.s;
        if (gr_time_delay) {
            if (this_obs_time + gr_offset + estimate_step[estimate_idx] > obs_time.at(idx)) {
                if (status = calculateHotspotOrbitWithGRDelay(
                        unit, *view_ptr, hotspot, estimate_step, estimate_idx, obs_time, idx, this_obs_time, gr_offset, t, t0,
                        t_step, t_rec, last_position, this_position, cartesian_position, last_view_info, this_view_info,
                        last_hotspot_info, this_hotspot_info, last_gr_obs_time, this_gr_obs_time, result_ptr,
                        calculate_magnification, infra_context);
                    status != StatusCode::SUCCESS)
                    return {hotspotExit(x, infra_context), status};
                if (idx >= size)
                    break;
            }
        } else if (this_obs_time > obs_time.at(idx)) {
            if (status = calculateHotspotOrbitWithRomerDelay(unit, *view_ptr, hotspot, obs_time, idx, last_obs_time,
                                                             this_obs_time, t_step, t_rec, last_position, this_position,
                                                             cartesian_position, last_view_info, result_ptr, ray_tracing,
                                                             calculate_magnification, infra_context);
                status != StatusCode::SUCCESS)
                return {hotspotExit(x, infra_context), status};
            if (idx >= size)
                break;
        }
        last_obs_time = this_obs_time;
        swap(last_position, this_position);
    }
    return {result.reshape({size, HOTSPOT_RETURN_WIDTH}), 0};
}

py::array_t<double> calculateHotspotEnergyAngularMomentumAndMinimumRadius(const std::vector<real_t> x, int metric) {
    Unit unit(x[0]);
    std::unique_ptr<Metric<real_t>> main_metric;
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    auto result = py::array_t<double>(3);
    double *result_ptr = result.mutable_data();
    result_ptr[0] = result_ptr[1] = NAN;
    result_ptr[2] = 0.0;
    try {
        main_metric = getMetric(metric, x[1]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return py::array_t<double>();
    }
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, x, 1, infra_context);
    result_ptr[0] = hotspot.energy();
    if (metric == 1) {
        result_ptr[1] = power2(hotspot.position(1)) *
                        sqrt(power2(hotspot.position(6)) + power2(std::sin(hotspot.position(2)) * hotspot.position(7)));
        real_t cubic_roots[3];
        real_t coeff = 1. / (power2(result_ptr[0]) - 1.);
        real_t L2_coeff = power2(result_ptr[1]) * coeff;
        int num_of_roots = polySolveCubic(2. * coeff, -L2_coeff, 2. * L2_coeff, cubic_roots);
        for (int i = 0; i < num_of_roots; ++i)
            if (cubic_roots[i] > 0.) {
                result_ptr[2] = cubic_roots[i];
                break;
            }
    } else
        result_ptr[1] = hotspot.angularMomentum();
    return result;
}

// [STA-03] formulas/sta/sta.py
double hotspotFluxChi2(std::vector<real_t> &x, int metric, std::vector<real_t> &intrinsic_time,
                       std::vector<real_t> &obs_magnification, std::vector<real_t> &obs_doppler_factor,
                       std::vector<real_t> &obs_flux, std::vector<real_t> &flux_sigma) {
    Unit unit(x.at(0));
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    std::unique_ptr<Metric<real_t>> main_metric;
    try {
        main_metric = getMetric(metric, x.at(1));
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return std::numeric_limits<double>::infinity();
    }
    Hotspot<real_t> hotspot(*main_metric, TimeSystem::TAU, DynamicalSystem::LAGRANGIAN, HOTSPOT_TRACE_ABS_ACC,
                            HOTSPOT_TRACE_REL_ACC, x.at(0), x.at(1), x.at(2) * unit.s, x.at(3) * unit.s, false);
    double chi2 = 0.;
    for (size_t i = 0; i < obs_flux.size(); ++i)
        chi2 += power2(
            (fluxDensity(hotspot.spectralDensity(intrinsic_time.at(i), obs_doppler_factor.at(i)), obs_magnification.at(i)) -
             obs_flux.at(i)) /
            flux_sigma.at(i));
    return chi2;
}

// [STA-02] formulas/sta/sta.py
std::tuple<py::array_t<double>, int> hotspotDistinctChi2(const std::vector<real_t> &x, int metric, int mode, bool ray_tracing,
                                                         bool light_bending, bool gr_time_delay, bool calculate_motion_chi2,
                                                         bool calculate_flux_chi2,
                                                         const std::array<std::vector<real_t>, 7> &obs_data,
                                                         const InfraContext &infra_context) {
    auto [results, status] = calculateHotspotOrbit(x, metric, mode, ray_tracing, gr_time_delay, obs_data[OBS_TIME_IDX],
                                                   calculate_flux_chi2, infra_context);
    if (results.size() == 0)
        return {py::array_t<double>(), status};
    const std::size_t size = obs_data[OBS_TIME_IDX].size();
    auto result = py::array_t<double>(size);
    double *result_ptr = result.mutable_data();
    memset(result_ptr, 0, size * sizeof(double));
    if (calculate_flux_chi2)
        for (size_t i = 0; i < size; ++i)
            result_ptr[i] += power2((obs_data[OBS_FLUX_IDX].at(i) - results.at(i, 16)) / obs_data[OBS_FLUX_SIGMA_IDX].at(i));
    if (!calculate_motion_chi2)
        return {result, StatusCode::SUCCESS};
    if (light_bending)
        for (size_t i = 0; i < size; ++i) {
            result_ptr[i] +=
                power2((obs_data[OBS_RA_IDX].at(i) + results.at(i, 10) * x.at(0) * M_SUN_RG_IN_PARSEC_MAS / x.at(2) - x.at(3)) /
                       obs_data[OBS_RA_SIGMA_IDX].at(i));
            result_ptr[i] += power2(
                (obs_data[OBS_DEC_IDX].at(i) - results.at(i, 11) * x.at(0) * M_SUN_RG_IN_PARSEC_MAS / x.at(2) - x.at(4)) /
                obs_data[OBS_DEC_SIGMA_IDX].at(i));
        }
    else {
        const real_t inclination = x.at(5) * M_PI / 180., rotation = x.at(6) * M_PI / 180.;
        const real_t sin_inc = std::sin(inclination), cos_inc = std::cos(inclination);
        const real_t sin_rot = std::sin(rotation), cos_rot = std::cos(rotation);
        for (size_t i = 0; i < size; ++i) {
            const real_t inc_ra = sin_inc * results.at(i, 3) - cos_inc * results.at(i, 1);
            const real_t rot_ra = cos_rot * inc_ra - sin_rot * results.at(i, 2);
            const real_t rot_dec = sin_rot * inc_ra + cos_rot * results.at(i, 2);
            result_ptr[i] +=
                power2((obs_data[OBS_RA_IDX].at(i) + rot_ra * x.at(0) * M_SUN_RG_IN_PARSEC_MAS / x.at(2) - x.at(3)) /
                       obs_data[OBS_RA_SIGMA_IDX].at(i));
            result_ptr[i] +=
                power2((obs_data[OBS_DEC_IDX].at(i) + rot_dec * x.at(0) * M_SUN_RG_IN_PARSEC_MAS / x.at(2) - x.at(4)) /
                       obs_data[OBS_DEC_SIGMA_IDX].at(i));
        }
    }
    return {result, StatusCode::SUCCESS};
}

// [STA-01] formulas/sta/sta.py
std::tuple<double, int> hotspotChi2(const std::vector<real_t> &x, int metric, int mode, bool ray_tracing, bool light_bending,
                                    bool gr_time_delay, double black_hole_sigma, bool calculate_motion_chi2,
                                    bool calculate_flux_chi2, const std::array<std::vector<real_t>, 7> &obs_data,
                                    const InfraContext &infra_context) {
    auto [result, status] = hotspotDistinctChi2(x, metric, mode, ray_tracing, light_bending, gr_time_delay,
                                                calculate_motion_chi2, calculate_flux_chi2, obs_data, infra_context);
    if (result.size() == 0)
        return {std::numeric_limits<double>::infinity(), status};
    double chi2 = 0.0;
    for (std::size_t i = 0; i < result.size(); ++i)
        chi2 += result.at(i);
    if (black_hole_sigma > 0.)
        chi2 += (power2(x.at(3)) + power2(x.at(4))) / power2(black_hole_sigma);
    if (isnan(chi2))
        return {std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
    return {chi2, StatusCode::SUCCESS};
}

int hotspotOrbitTest(const py::array_t<double, py::array::c_style> x, int metric, int mode) {
    Unit unit(x.at(0));
    std::vector<real_t> x_vec(x.data(), x.data() + x.size());
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    std::unique_ptr<Metric<real_t>> main_metric;
    std::unique_ptr<View<real_t>> view_ptr;
    try {
        main_metric = getMetric(metric, x.at(1));
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return StatusCode::FAILURE;
    }
    int status = StatusCode::SUCCESS;
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, x_vec, mode, infra_context);
    real_t t = 0., t_step = 0., t_rec = 10. * unit.s;
    real_t h = 1.0;
    for (int i = 0; i < 100; ++i) {
        t_step += t_rec;
        if (status = hotspot.integratorApply(t, t_step, h); status != StatusCode::SUCCESS) {
            infra_context.logger_.error("[!] IntegratorApply status = {}", status);
            return StatusCode::FAILURE;
        }
        if (hotspot.position(1) < HOTSPOT_TRACE_INNER_RADIUS)
            break;
#ifndef SBODY_RELEASE
        hotspot.normalize();
#endif
        infra_context.logger_.info("r: {}, Energy: {}, Angular Momentum: {}", hotspot.position(1), hotspot.energy(),
                                   hotspot.angularMomentum());
    }
    return StatusCode::SUCCESS;
}

class HotspotEvent {
  protected:
    const int metric_;
    const int motion_mode_;
    const bool ray_tracing_;
    const bool light_bending_;
    const bool gr_time_delay_;
    const bool black_hole_constraint_;
    const std::size_t fix_switch_;
    const std::vector<real_t> fix_value_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    const std::size_t value_dim_;
    std::vector<real_t> embed_x_;
    const std::array<std::vector<real_t>, 7> obs_data_;
    const std::size_t data_num_;
    // const std::vector<real_t> obs_time_;
    // const std::vector<real_t> flux_;
    // const std::vector<real_t> flux_sigma_;
    // const std::vector<real_t> ra_;
    // const std::vector<real_t> ra_sigma_;
    // const std::vector<real_t> dec_;
    // const std::vector<real_t> dec_sigma_;
    const double black_hole_sigma_;
    const InfraContext infra_context_;

  public:
    HotspotEvent(int metric, int mode, std::size_t gr_switch, std::size_t fix_switch,
                 py::array_t<double, py::array::c_style> fix_value, py::array_t<double, py::array::c_style> lower_bound,
                 py::array_t<double, py::array::c_style> upper_bound, py::array_t<double, py::array::c_style> obs_data,
                 double black_hole_sigma)
        : metric_(metric), motion_mode_(mode), ray_tracing_(gr_switch > 0), light_bending_((gr_switch & 2) > 0),
          gr_time_delay_((gr_switch & 4) > 0), black_hole_constraint_((gr_switch & 16) > 0), fix_switch_(fix_switch),
          fix_value_(fix_value.data(), fix_value.data() + fix_value.size()),
          lower_bound_(lower_bound.data(), lower_bound.data() + lower_bound.size()),
          upper_bound_(upper_bound.data(), upper_bound.data() + upper_bound.size()), value_dim_(fix_value_.size()),
          embed_x_(value_dim_), obs_data_(extractObservationalData(obs_data)), data_num_(obs_data_[0].size()),
          black_hole_sigma_(black_hole_sigma), infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        assert((1UL << value_dim_) > fix_switch_);
        assert(value_dim_ == lower_bound_.size());
        assert(value_dim_ == upper_bound_.size());
        for (size_t i = 0; i < value_dim_; ++i) {
            if ((fix_switch_ & (1UL << i)) == 0)
                continue;
            assert(fix_value_[i] >= lower_bound_[i]);
            assert(fix_value_[i] < upper_bound_[i]);
            embed_x_[i] = fix_value_[i];
        }
        for (size_t i = 1; i < 7; ++i)
            assert(data_num_ == obs_data_[i].size());
    };

    bool embedCheck(const py::array_t<double, py::array::c_style> x) {
        auto x_uncheck = x.unchecked<1>();
        std::size_t x_idx = 0;
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                embed_x_[i] = x_uncheck(x_idx++);
                if (embed_x_[i] < lower_bound_[i] || embed_x_[i] >= upper_bound_[i])
                    return true;
            }
        return false;
    }

    py::array_t<double> calculateFullOrbit(const py::array_t<double, py::array::c_style> x, double t1) {
        if (embedCheck(x))
            return py::array_t<double>();
        return calculateHotspotFullOrbit(embed_x_, metric_, motion_mode_, gr_time_delay_, t1);
    }
    std::tuple<py::array_t<double>, int> calculateOrbit(const py::array_t<double, py::array::c_style> x,
                                                        bool calculate_magnification) {
        if (embedCheck(x))
            return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
        return calculateHotspotOrbit(embed_x_, metric_, motion_mode_, ray_tracing_, gr_time_delay_, obs_data_[0],
                                     calculate_magnification, infra_context_);
    }
    double motionChi2FromOrbitResult(const py::array_t<double, py::array::c_style> orbit_result) {
        if (orbit_result.size() == 0)
            return std::numeric_limits<double>::infinity();
        double chi2 = 0.0;
        if (light_bending_)
            for (size_t i = 0; i < data_num_; ++i) {
                chi2 += power2((obs_data_[OBS_RA_IDX].at(i) +
                                orbit_result.at(i, 10) * embed_x_.at(0) * M_SUN_RG_IN_PARSEC_MAS / embed_x_.at(2) -
                                embed_x_.at(3)) /
                               obs_data_[OBS_RA_SIGMA_IDX].at(i));
                chi2 += power2((obs_data_[OBS_DEC_IDX].at(i) -
                                orbit_result.at(i, 11) * embed_x_.at(0) * M_SUN_RG_IN_PARSEC_MAS / embed_x_.at(2) -
                                embed_x_.at(4)) /
                               obs_data_[OBS_DEC_SIGMA_IDX].at(i));
            }
        else {
            infra_context_.logger_.error("Inclination and rotation is ignored!");
            real_t inclination = embed_x_[5] * M_PI / 180., rotation = embed_x_[6] * M_PI / 180.;
            real_t sin_inc = std::sin(inclination), cos_inc = std::cos(inclination);
            real_t sin_rot = std::sin(rotation), cos_rot = std::cos(rotation);
            for (size_t i = 0; i < data_num_; ++i) {
                const real_t inc_ra = sin_inc * orbit_result.at(i, 3) - cos_inc * orbit_result.at(i, 1);
                const real_t rot_ra = cos_rot * inc_ra - sin_rot * orbit_result.at(i, 2);
                const real_t rot_dec = sin_rot * inc_ra + cos_rot * orbit_result.at(i, 2);
                chi2 += power2((obs_data_[OBS_RA_IDX].at(i) +
                                rot_ra * embed_x_.at(0) * M_SUN_RG_IN_PARSEC_MAS / embed_x_.at(2) - embed_x_.at(3)) /
                               obs_data_[OBS_RA_SIGMA_IDX].at(i));
                chi2 += power2((obs_data_[OBS_DEC_IDX].at(i) +
                                rot_dec * embed_x_.at(0) * M_SUN_RG_IN_PARSEC_MAS / embed_x_.at(2) - embed_x_.at(4)) /
                               obs_data_[OBS_DEC_SIGMA_IDX].at(i));
            }
        }
        return chi2;
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (embedCheck(x))
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        auto [chi2, status] = hotspotChi2(embed_x_, metric_, motion_mode_, ray_tracing_, light_bending_, gr_time_delay_,
                                          black_hole_constraint_ ? black_hole_sigma_ : 0.0, calculate_motion_chi2,
                                          calculate_flux_chi2, obs_data_, infra_context_);
        if (status != StatusCode::SUCCESS)
            return {std::numeric_limits<double>::infinity(), status};
        if (isnan(chi2))
            return {std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        return {chi2, StatusCode::SUCCESS};
    }
    std::tuple<double, int> motionLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, true, false);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
    std::tuple<double, int> fluxLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, false, true);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
    std::tuple<double, int> totalLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, true, true);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
};

std::vector<size_t> getEventDataNumList(const std::vector<std::array<std::vector<real_t>, 7>> &obs_data_list) {
    std::vector<size_t> data_num_list;
    for (const auto &obs_data : obs_data_list)
        data_num_list.push_back(obs_data[0].size());
    return data_num_list;
}

class HotspotCombinationEvent {
  protected:
    const int metric_;
    const int motion_mode_;
    const bool ray_tracing_;
    const bool light_bending_;
    const bool gr_time_delay_;
    const bool black_hole_constraint_;
    // const std::size_t gr_switch_;
    const std::size_t fix_switch_;
    const std::vector<real_t> fix_value_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    const std::size_t value_dim_;
    const std::size_t event_num_;
    std::vector<std::vector<real_t>> embed_x_list_;
    const std::size_t first_event_dim_;
    const std::size_t additional_dim_;
    const std::size_t combination_switch_;
    const std::vector<std::array<std::vector<real_t>, 7>> obs_data_list_;
    const std::vector<size_t> data_num_list_;
    const double black_hole_sigma_;
    const std::size_t conical_switch_;
    const InfraContext infra_context_;

  public:
    HotspotCombinationEvent(int metric, int mode, std::size_t gr_switch, std::size_t fix_switch,
                            py::array_t<double, py::array::c_style> fix_value,
                            py::array_t<double, py::array::c_style> lower_bound,
                            py::array_t<double, py::array::c_style> upper_bound, std::size_t combination_switch,
                            std::vector<py::array_t<double, py::array::c_style>> obs_data_list, double black_hole_sigma,
                            std::size_t conical_switch)
        : metric_(metric), motion_mode_(mode), ray_tracing_(gr_switch > 0), light_bending_((gr_switch & 2) > 0),
          gr_time_delay_((gr_switch & 4) > 0), black_hole_constraint_((gr_switch & 16) > 0), fix_switch_(fix_switch),
          fix_value_(fix_value.data(), fix_value.data() + fix_value.size()),
          lower_bound_(lower_bound.data(), lower_bound.data() + lower_bound.size()),
          upper_bound_(upper_bound.data(), upper_bound.data() + upper_bound.size()), value_dim_(fix_value_.size()),
          event_num_(obs_data_list.size()), embed_x_list_(event_num_, std::vector<real_t>(value_dim_)),
          first_event_dim_(value_dim_ - std::popcount(fix_switch)), additional_dim_(std::popcount(combination_switch)),
          combination_switch_(combination_switch), obs_data_list_(extractObservationalDataList(obs_data_list)),
          data_num_list_(getEventDataNumList(obs_data_list_)), black_hole_sigma_(black_hole_sigma),
          conical_switch_(conical_switch), infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        assert((1UL << value_dim_) > fix_switch_);
        assert(value_dim_ == lower_bound_.size());
        assert(value_dim_ == upper_bound_.size());
        for (size_t i = 0; i < value_dim_; ++i) {
            if ((fix_switch_ & (1UL << i)) == 0)
                continue;
            assert(fix_value_[i] >= lower_bound_[i]);
            assert(fix_value_[i] < upper_bound_[i]);
            for (size_t j = 0; j < event_num_; ++j)
                embed_x_list_[j][i] = fix_value_[i];
        }
        for (size_t i = 0; i < event_num_; ++i)
            for (size_t j = 1; j < 7; ++j)
                assert(data_num_list_[i] == obs_data_list_[i][j].size());
    };

    bool embedCheck(const py::array_t<double, py::array::c_style> x) {
        std::size_t x_idx = 0, embed_idx = first_event_dim_ - additional_dim_;
        auto x_uncheck = x.unchecked<1>();
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                embed_x_list_[0][i] = x_uncheck(x_idx);
                if (embed_x_list_[0][i] < lower_bound_[i] || embed_x_list_[0][i] >= upper_bound_[i])
                    return true;
                if (combination_switch_ & (1UL << x_idx)) {
                    for (size_t j = 1; j < event_num_; ++j)
                        embed_x_list_[j][i] = embed_x_list_[0][i];
                } else {
                    for (size_t j = 1; j < event_num_; ++j) {
                        embed_x_list_[j][i] = x_uncheck(additional_dim_ * j + embed_idx);
                        if (embed_x_list_[j][i] < lower_bound_[i] || embed_x_list_[j][i] >= upper_bound_[i])
                            return true;
                    }
                    ++embed_idx;
                }
                ++x_idx;
            }
        return conicalFlip();
    }

    bool conicalFlip() {
        if ((motion_mode_ != 2 && motion_mode_ != 4) || conical_switch_ == 0)
            return false;
        std::size_t conical_switch = conical_switch_;
        for (size_t i = 1; i < event_num_; ++i) {
            if (conical_switch & 1)
                embed_x_list_[i][8] = 180. - embed_x_list_[i][8];
            if (conical_switch >>= 1; conical_switch == 0)
                return false;
        }
        return true;
    }

    void printEmbed() {
        for (size_t i = 0; i < event_num_; ++i) {
            py::print("Event", i);
            for (size_t j = 0; j < value_dim_; ++j)
                py::print("  ", embed_x_list_[i][j]);
        }
    }

    py::array_t<double> calculateFullOrbit(const py::array_t<double, py::array::c_style> x, std::size_t event_idx, double t1) {
        if (embedCheck(x))
            return py::array_t<double>();
        return calculateHotspotFullOrbit(embed_x_list_[event_idx], metric_, motion_mode_, gr_time_delay_, t1);
    }

    std::tuple<py::array_t<double>, int> calculateOrbit(const py::array_t<double, py::array::c_style> x, std::size_t event_idx,
                                                        bool calculate_magnification) {
        if (embedCheck(x))
            return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
        return calculateHotspotOrbit(embed_x_list_[event_idx], metric_, motion_mode_, ray_tracing_, gr_time_delay_,
                                     obs_data_list_[event_idx][OBS_TIME_IDX], calculate_magnification, infra_context_);
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (embedCheck(x))
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        double chi2 = 0.0;
        for (size_t i = 0; i < event_num_; ++i) {
            auto [chi2_i, status] =
                hotspotChi2(embed_x_list_[i], metric_, motion_mode_, ray_tracing_, light_bending_, gr_time_delay_, 0.0,
                            calculate_motion_chi2, calculate_flux_chi2, obs_data_list_[i], infra_context_);
            if (status != StatusCode::SUCCESS)
                return {std::numeric_limits<double>::infinity(), status};
            chi2 += chi2_i;
        }
        if (calculate_motion_chi2 && black_hole_constraint_)
            chi2 += (power2(embed_x_list_[0].at(3)) + power2(embed_x_list_[0].at(4))) / power2(black_hole_sigma_);
        return {chi2, StatusCode::SUCCESS};
    }
    std::tuple<double, int> motionLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, true, false);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
    std::tuple<double, int> fluxLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, false, true);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
    std::tuple<double, int> totalLogProb(const py::array_t<double, py::array::c_style> x) {
        try {
            auto [chi2, status] = calculateChi2(x, true, true);
            return {-0.5 * chi2, status};
        } catch (const std::exception &e) {
            return {-std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
        }
    }
};

class HotspotBlackHoleCombinationEvent {
  protected:
    const int metric_;
    const int motion_mode_;
    const bool ray_tracing_;
    const bool light_bending_;
    const bool gr_time_delay_;
    const bool black_hole_constraint_;
    const std::size_t fix_switch_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    const std::size_t value_dim_;
    const std::size_t event_num_;
    std::vector<std::vector<real_t>> embed_x_list_;
    const std::vector<std::array<std::vector<real_t>, 7>> obs_data_list_;
    const std::vector<size_t> data_num_list_;
    const double black_hole_sigma_;
    const InfraContext infra_context_;

  public:
    HotspotBlackHoleCombinationEvent(int metric, int mode, std::size_t gr_switch, std::size_t fix_switch,
                                     std::vector<py::array_t<double, py::array::c_style>> event_fix_values,
                                     py::array_t<double, py::array::c_style> lower_bound,
                                     py::array_t<double, py::array::c_style> upper_bound,
                                     std::vector<py::array_t<double, py::array::c_style>> obs_data_list,
                                     double black_hole_sigma)
        : metric_(metric), motion_mode_(mode), ray_tracing_(gr_switch > 0), light_bending_((gr_switch & 2) > 0),
          gr_time_delay_((gr_switch & 4) > 0), black_hole_constraint_((gr_switch & 16) > 0), fix_switch_(fix_switch),
          lower_bound_(lower_bound.data(), lower_bound.data() + lower_bound.size()),
          upper_bound_(upper_bound.data(), upper_bound.data() + upper_bound.size()), value_dim_(lower_bound_.size()),
          event_num_(obs_data_list.size()), embed_x_list_(event_num_),
          obs_data_list_(extractObservationalDataList(obs_data_list)), data_num_list_(getEventDataNumList(obs_data_list_)),
          black_hole_sigma_(black_hole_sigma), infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        assert(event_num_ == event_fix_values.size());
        assert(value_dim_ == lower_bound_.size());
        assert(value_dim_ == upper_bound_.size());
        for (size_t j = 0; j < event_num_; ++j) {
            assert(value_dim_ == event_fix_values[j].size());
            embed_x_list_[j].resize(value_dim_);
            for (size_t i = 0; i < value_dim_; ++i) {
                if ((fix_switch_ & (1UL << i)) == 0) {
                    continue;
                }
                embed_x_list_[j][i] = event_fix_values[j].at(i);
                assert(embed_x_list_[j][i] >= lower_bound_[i]);
                assert(embed_x_list_[j][i] < upper_bound_[i]);
            }
        }
        for (size_t i = 0; i < event_num_; ++i)
            for (size_t j = 1; j < 7; ++j)
                assert(data_num_list_[i] == obs_data_list_[i][j].size());
    };

    bool embedCheck(const py::array_t<double, py::array::c_style> x) {
        auto x_uncheck = x.unchecked<1>();
        std::size_t x_idx = 0;
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                double val = x_uncheck(x_idx++);
                if (val < lower_bound_[i] || val >= upper_bound_[i]) {
                    return true;
                }
                for (size_t j = 0; j < event_num_; ++j)
                    embed_x_list_[j][i] = val;
            }
        return false;
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (embedCheck(x))
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        double chi2 = 0.0;
        for (size_t i = 0; i < event_num_; ++i) {
            auto [chi2_i, status] =
                hotspotChi2(embed_x_list_[i], metric_, motion_mode_, ray_tracing_, light_bending_, gr_time_delay_, 0.0,
                            calculate_motion_chi2, calculate_flux_chi2, obs_data_list_[i], infra_context_);
            if (status != StatusCode::SUCCESS)
                return {std::numeric_limits<double>::infinity(), status};
            chi2 += chi2_i;
        }
        if (calculate_motion_chi2 && black_hole_constraint_)
            chi2 += (power2(embed_x_list_[0].at(3)) + power2(embed_x_list_[0].at(4))) / power2(black_hole_sigma_);
        return {chi2, StatusCode::SUCCESS};
    }
    std::tuple<double, int> motionLogProb(const py::array_t<double, py::array::c_style> x) {
        auto [chi2, status] = calculateChi2(x, true, false);
        return {-0.5 * chi2, status};
    }
    std::tuple<double, int> fluxLogProb(const py::array_t<double, py::array::c_style> x) {
        auto [chi2, status] = calculateChi2(x, false, true);
        return {-0.5 * chi2, status};
    }
    std::tuple<double, int> totalLogProb(const py::array_t<double, py::array::c_style> x) {
        auto [chi2, status] = calculateChi2(x, true, true);
        return {-0.5 * chi2, status};
    }
};

void bindHotspotModule(py::module_ &m) {
    py::class_<HotspotEvent>(m, "HotspotEvent")
        .def(py::init<int, int, std::size_t, std::size_t, py::array_t<double, py::array::c_style>,
                      py::array_t<double, py::array::c_style>, py::array_t<double, py::array::c_style>,
                      py::array_t<double, py::array::c_style>, double>(),
             py::arg("metric"), py::arg("mode"), py::arg("gr_switch"), py::arg("fix_switch"), py::arg("fix_value"),
             py::arg("lower_bound"), py::arg("upper_bound"), py::arg("obs_data"), py::arg("black_hole_sigma"),
             R"pbdoc(Configure a hotspot event likelihood from parameter bounds and observations.)pbdoc")
        .def("calculate_full_orbit", &HotspotEvent::calculateFullOrbit, py::arg("x"), py::arg("t1"),
             R"pbdoc(Calculate the full orbit for parameters x up to time t1.)pbdoc")
        .def("calculate_orbit", &HotspotEvent::calculateOrbit, py::arg("x"), py::arg("calculate_magnification"),
             R"pbdoc(Calculate the orbit at this event's observation times.)pbdoc")
        .def("motion_log_prob", &HotspotEvent::motionLogProb, py::arg("x"),
             R"pbdoc(Return the motion log probability and status code.)pbdoc")
        // .def("motionChi2FromOrbitResult", &HotspotEvent::motionChi2FromOrbitResult, py::arg("orbit_result"))
        .def("flux_log_prob", &HotspotEvent::fluxLogProb, py::arg("x"),
             R"pbdoc(Return the flux log probability and status code.)pbdoc")
        .def("total_log_prob", &HotspotEvent::totalLogProb, py::arg("x"),
             R"pbdoc(Return the combined motion and flux log probability and status code.)pbdoc");

    py::class_<HotspotCombinationEvent>(m, "HotspotCombinationEvent")
        .def(py::init<int, int, std::size_t, std::size_t, py::array_t<double, py::array::c_style>,
                      py::array_t<double, py::array::c_style>, py::array_t<double, py::array::c_style>, std::size_t,
                      std::vector<py::array_t<double, py::array::c_style>>, double, std::size_t>(),
             py::arg("metric"), py::arg("mode"), py::arg("gr_switch"), py::arg("fix_switch"), py::arg("fix_value"),
             py::arg("lower_bound"), py::arg("upper_bound"), py::arg("combination_switch"), py::arg("obs_data_list"),
             py::arg("black_hole_sigma"), py::arg("conical_switch"),
             R"pbdoc(Configure a joint hotspot likelihood for events sharing parameters.)pbdoc")
        .def("embed_check", &HotspotCombinationEvent::embedCheck, py::arg("x"),
             R"pbdoc(Embed free parameters into the full parameter vector and check bounds.)pbdoc")
        .def("print_embed", &HotspotCombinationEvent::printEmbed, R"pbdoc(Print the embedded parameter vectors.)pbdoc")
        .def("calculate_full_orbit", &HotspotCombinationEvent::calculateFullOrbit, py::arg("x"), py::arg("event_idx"),
             py::arg("t1"), R"pbdoc(Calculate the selected event's full orbit up to time t1.)pbdoc")
        .def("calculate_orbit", &HotspotCombinationEvent::calculateOrbit, py::arg("x"), py::arg("event_idx"),
             py::arg("calculate_magnification"), R"pbdoc(Calculate the selected event's orbit at observation times.)pbdoc")
        .def("motion_log_prob", &HotspotCombinationEvent::motionLogProb, py::arg("x"),
             R"pbdoc(Return the motion log probability for all events.)pbdoc")
        .def("flux_log_prob", &HotspotCombinationEvent::fluxLogProb, py::arg("x"),
             R"pbdoc(Return the flux log probability for all events.)pbdoc")
        .def("total_log_prob", &HotspotCombinationEvent::totalLogProb, py::arg("x"),
             R"pbdoc(Return the combined motion and flux log probability for all events.)pbdoc");

    py::class_<HotspotBlackHoleCombinationEvent>(m, "HotspotBlackHoleCombinationEvent")
        .def(py::init<int, int, std::size_t, std::size_t, std::vector<py::array_t<double, py::array::c_style>>,
                      py::array_t<double, py::array::c_style>, py::array_t<double, py::array::c_style>,
                      std::vector<py::array_t<double, py::array::c_style>>, double>(),
             py::arg("metric"), py::arg("mode"), py::arg("gr_switch"), py::arg("fix_switch"), py::arg("event_fix_values"),
             py::arg("lower_bound"), py::arg("upper_bound"), py::arg("obs_data_list"), py::arg("black_hole_sigma"),
             R"pbdoc(Configure a joint hotspot likelihood with event-specific fixed parameter values.)pbdoc")
        .def("embed_check", &HotspotBlackHoleCombinationEvent::embedCheck, py::arg("x"),
             R"pbdoc(Embed event parameters and check parameter bounds.)pbdoc")
        .def("motion_log_prob", &HotspotBlackHoleCombinationEvent::motionLogProb, py::arg("x"),
             R"pbdoc(Return the motion log probability for all events.)pbdoc")
        .def("flux_log_prob", &HotspotBlackHoleCombinationEvent::fluxLogProb, py::arg("x"),
             R"pbdoc(Return the flux log probability for all events.)pbdoc")
        .def("total_log_prob", &HotspotBlackHoleCombinationEvent::totalLogProb, py::arg("x"),
             R"pbdoc(Return the combined motion and flux log probability and status code.)pbdoc");

    m.def("calculate_hotspot_full_orbit", &calculateHotspotFullOrbit, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("gr_time_delay"), py::arg("t1"),
          R"pbdoc(Return the sampled hotspot trajectory, redshift, and apparent position through time t1.)pbdoc");

    m.def("calculate_hotspot_orbit", &calculateHotspotOrbit, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("ray_tracing"), py::arg("gr_time_delay"), py::arg("obs_time"), py::arg("calculate_magnification"),
          py::arg("infra_context"), R"pbdoc(Calculate the hotspot orbit at the requested observation times.)pbdoc");

    m.def("hotspot_chi2", &hotspotChi2, py::arg("x"), py::arg("metric"), py::arg("mode"), py::arg("ray_tracing"),
          py::arg("light_bending"), py::arg("gr_time_delay"), py::arg("black_hole_sigma"), py::arg("calculate_motion_chi2"),
          py::arg("calculate_flux_chi2"), py::arg("obs_data"), py::arg("infra_context"),
          R"pbdoc(Return the hotspot chi-squared and status code.)pbdoc");

    m.def("hotspot_distinct_chi2", &hotspotDistinctChi2, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("ray_tracing"), py::arg("light_bending"), py::arg("gr_time_delay"), py::arg("calculate_motion_chi2"),
          py::arg("calculate_flux_chi2"), py::arg("obs_data"), py::arg("infra_context"),
          R"pbdoc(Return per-observation chi-squared contributions and status code.)pbdoc");

    m.def("hotspot_flux_chi2", &hotspotFluxChi2, py::arg("x"), py::arg("metric"), py::arg("intrinsic_time"),
          py::arg("obs_magnification"), py::arg("obs_doppler_factor"), py::arg("obs_flux"), py::arg("flux_sigma"),
          R"pbdoc(Return the flux-only chi-squared for the supplied observations.)pbdoc");

    m.def("calculate_hotspot_energy_angular_momentum_and_minimum_radius",
          &calculateHotspotEnergyAngularMomentumAndMinimumRadius, py::arg("x"), py::arg("metric"),
          R"pbdoc(Return the hotspot specific energy, angular momentum, and minimum orbital radius.)pbdoc");

    m.def("hotspot_orbit_test", &hotspotOrbitTest, py::arg("x"), py::arg("metric"), py::arg("mode"),
          R"pbdoc(Validate hotspot orbit initialization and return its status code.)pbdoc");
}
