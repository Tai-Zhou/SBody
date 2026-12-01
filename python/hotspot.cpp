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
#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#include <boost/algorithm/algorithm.hpp>
#include <boost/math/tools/toms748_solve.hpp>
#include <pybind11/cast.h>
#include <pybind11/native_enum.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "file/file.hpp"
#include "infra/infra_context.hpp"
#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "math/interpolation.hpp"
#include "math/precision.hpp"
#include "metric/metrics.hpp"
#include "object/particle.hpp"
#include "units.hpp"
#include "view/flux.hpp"
#include "view/view.hpp"

namespace py = pybind11;
namespace ublas = boost::numeric::ublas;
using namespace sbody;
using std::to_underlying;

constexpr real_t HOTSPOT_TRACE_INNER_RADIUS = 3.0;
// [UNT-03] formulas/unt/unt.py
constexpr real_t M_SUN_RG_IN_PARSEC_MAS = 1.0 / (20896825544594.496 * MAS_IN_RAD);
constexpr real_t SPEED_OF_LIGHT_IN_KM_PER_SECOND = 299792.458;

enum class HotspotDataIndex : std::size_t {
    PROPER_TIME,
    X,
    Y,
    Z,
    DTAU_DT,
    VELOCITY_X,
    VELOCITY_Y,
    VELOCITY_Z,
    COORDINATE_TIME,
    REDSHIFT_VELOCITY,
    APPARENT_ALPHA,
    APPARENT_BETA,
    DOPPLER_FACTOR,
    LOOKBACK_TIME,
    MAGNIFICATION,
    ENERGY,
    ANGULAR_MOMENTUM,
    COUNT,
};

constexpr std::size_t HOTSPOT_RETURN_WIDTH = to_underlying(HotspotDataIndex::COUNT);

enum class HotspotObservationIndex : std::size_t {
    TIME,
    FLUX,
    FLUX_SIGMA,
    RA,
    RA_SIGMA,
    DEC,
    DEC_SIGMA,
    COUNT,
};

constexpr std::size_t HOTSPOT_OBSERVATION_COUNT = to_underlying(HotspotObservationIndex::COUNT);
using HotspotObservationData = std::array<std::vector<real_t>, HOTSPOT_OBSERVATION_COUNT>;

// Identifiers used by the hotspot interface and stored fit results.
enum class HotspotMetric {
    SCHWARZSCHILD = 1,
    KERR = 2,
};

enum class HotspotMode {
    CIRCULAR = 0,
    GEODESIC = 1,
    CONICAL = 2,
    CYLINDRICAL = 3,
    CONICAL_FIXED_ENERGY = 4,
    CYLINDRICAL_FIXED_ENERGY = 5,
    GEODESIC_CONSERVED = 6,
    CONICAL_CONSERVED = 7,
};

enum class McmcSwitch : std::size_t {
    NONE = 0,
    REDSHIFT = 1UL << 0,
    LIGHT_BENDING = 1UL << 1,
    TIME_DELAY = 1UL << 2,
    FLUX = 1UL << 3,
    BLACK_HOLE_CONSTRAINT = 1UL << 4,
};

enum class ConicalFlip : std::size_t {
    NONE = 0,
    SECOND_EVENT = 1UL << 0,
    THIRD_EVENT = 1UL << 1,
    FOURTH_EVENT = 1UL << 2,
};

// The historical redshift bit also enables ray tracing in hotspot fits.
constexpr std::size_t HOTSPOT_RAY_TRACING_BITS =
    to_underlying(McmcSwitch::REDSHIFT) | to_underlying(McmcSwitch::LIGHT_BENDING) | to_underlying(McmcSwitch::TIME_DELAY);

constexpr bool hasMcmcSwitch(std::size_t switches, McmcSwitch flag) { return (switches & to_underlying(flag)) != 0; }

constexpr bool hotspotRayTracingEnabled(std::size_t switches) { return (switches & HOTSPOT_RAY_TRACING_BITS) != 0; }

constexpr std::size_t normalizeHotspotCombination(std::size_t combination, std::size_t fixed) { return combination & ~fixed; }

enum class HotspotParameter {
    MASS,
    SPIN,
    DISTANCE,
    RA_OFFSET,
    DEC_OFFSET,
    INCLINATION,
    ROTATION,
    RADIUS,
    PHASE,
    KEPLERIAN_RATIO,
    ORBITAL_INCLINATION,
    PERIAPSIS,
    ASCENDING_NODE,
    RADIAL_VELOCITY,
    TANGENTIAL_VELOCITY,
    POLAR_ANGLE,
    ANGULAR_VELOCITY,
    HEIGHT,
    VERTICAL_VELOCITY,
    ENERGY,
    ANGULAR_MOMENTUM,
    AXIAL_ANGULAR_MOMENTUM,
    SPECTRAL_INDEX,
    FLUX,
    FLARE_TIME,
    FLARE_WIDTH,
};

template <typename... OrbitParameters>
constexpr auto hotspotLayout(OrbitParameters... orbit) {
    using enum HotspotParameter;
    return std::array{MASS,   SPIN,     DISTANCE,       RA_OFFSET, DEC_OFFSET, INCLINATION, ROTATION,
                      RADIUS, orbit..., SPECTRAL_INDEX, FLUX,      FLARE_TIME, FLARE_WIDTH};
}

struct HotspotParameterLayout {
    std::span<const HotspotParameter> parameters_;
    const char *flag_type_name_;
};

HotspotParameterLayout getHotspotParameterLayout(HotspotMode mode) {
    using enum HotspotParameter;
    static constexpr auto CIRCULAR = hotspotLayout(PHASE, KEPLERIAN_RATIO);
    static constexpr auto GEODESIC =
        hotspotLayout(ORBITAL_INCLINATION, PERIAPSIS, ASCENDING_NODE, RADIAL_VELOCITY, TANGENTIAL_VELOCITY);
    static constexpr auto CONICAL = hotspotLayout(POLAR_ANGLE, PHASE, RADIAL_VELOCITY, ANGULAR_VELOCITY);
    static constexpr auto CYLINDRICAL = hotspotLayout(PHASE, HEIGHT, VERTICAL_VELOCITY, ANGULAR_VELOCITY);
    static constexpr auto GEODESIC_CONSERVED =
        hotspotLayout(ORBITAL_INCLINATION, PERIAPSIS, ASCENDING_NODE, ENERGY, ANGULAR_MOMENTUM);
    static constexpr auto CONICAL_CONSERVED = hotspotLayout(POLAR_ANGLE, PHASE, RADIAL_VELOCITY, AXIAL_ANGULAR_MOMENTUM);

    switch (mode) {
    case HotspotMode::CIRCULAR:
        return {CIRCULAR, "CircularParameter"};
    case HotspotMode::GEODESIC:
        return {GEODESIC, "GeodesicParameter"};
    case HotspotMode::CONICAL:
    case HotspotMode::CONICAL_FIXED_ENERGY:
        return {CONICAL, "ConicalParameter"};
    case HotspotMode::CYLINDRICAL:
    case HotspotMode::CYLINDRICAL_FIXED_ENERGY:
        return {CYLINDRICAL, "CylindricalParameter"};
    case HotspotMode::GEODESIC_CONSERVED:
        return {GEODESIC_CONSERVED, "GeodesicConservedParameter"};
    case HotspotMode::CONICAL_CONSERVED:
        return {CONICAL_CONSERVED, "ConicalConservedParameter"};
    }
    throw std::invalid_argument("Invalid hotspot mode");
}

std::size_t hotspotParameterIndex(std::span<const HotspotParameter> layout, HotspotParameter parameter) {
    const auto iter = std::ranges::find(layout, parameter);
    if (iter == layout.end())
        throw std::invalid_argument("Parameter is absent from this hotspot mode");
    return static_cast<std::size_t>(iter - layout.begin());
}

std::size_t checkedHotspotParameterMask(std::size_t mask, std::size_t parameter_count, const char *name) {
    if (mask >> parameter_count)
        throw std::invalid_argument(std::format("{} contains bits outside the hotspot parameter layout", name));
    return mask;
}

std::vector<real_t> copyHotspotParameterArray(const py::array_t<double, py::array::c_style> &values,
                                              std::size_t parameter_count, const char *name) {
    if (values.ndim() != 1 || static_cast<std::size_t>(values.size()) != parameter_count)
        throw std::invalid_argument(std::format("{} must have shape ({},)", name, parameter_count));
    return {values.data(), values.data() + values.size()};
}

void validateHotspotBounds(const std::vector<real_t> &lower, const std::vector<real_t> &upper) {
    for (std::size_t i = 0; i < lower.size(); ++i)
        if (!(lower[i] < upper[i]))
            throw std::invalid_argument(std::format("lower_bound[{}] must be less than upper_bound[{}]", i, i));
}

bool withinHotspotBounds(real_t value, real_t lower, real_t upper) {
    return std::isfinite(value) && lower <= value && value < upper;
}

std::vector<real_t> makeHotspotFixedParameters(const py::array_t<double, py::array::c_style> &values,
                                               const std::vector<real_t> &lower, const std::vector<real_t> &upper,
                                               std::size_t fix_switch) {
    auto fixed = copyHotspotParameterArray(values, lower.size(), "fix_value");
    for (std::size_t i = 0; i < fixed.size(); ++i) {
        if ((fix_switch & (1UL << i)) == 0)
            fixed[i] = 0.;
        else if (!withinHotspotBounds(fixed[i], lower[i], upper[i]))
            throw std::invalid_argument(std::format("fix_value[{}] must be finite and within its bounds", i));
    }
    return fixed;
}

class HotspotParameters {
    const std::vector<real_t> &values_;
    const std::span<const HotspotParameter> layout_;

  public:
    HotspotParameters(const std::vector<real_t> &values, HotspotMode mode)
        : values_(values), layout_(getHotspotParameterLayout(mode).parameters_) {}

    bool validForOrbit() const {
        return values_.size() == layout_.size() &&
               std::ranges::all_of(values_, [](real_t value) { return std::isfinite(value); }) &&
               (*this)[HotspotParameter::MASS] > 0. && (*this)[HotspotParameter::DISTANCE] > 0.;
    }

    real_t operator[](HotspotParameter parameter) const { return values_.at(hotspotParameterIndex(layout_, parameter)); }
};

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
    switch (static_cast<HotspotMetric>(metric)) {
    case HotspotMetric::SCHWARZSCHILD:
        return createMetric(MetricType::SCHWARZSCHILD, MetricParameters<real_t>{});
    case HotspotMetric::KERR:
        return createMetric(MetricType::KERR, MetricParameters<real_t>{.spin_ = spin});
    }
    throw std::invalid_argument("Metric Error!");
}

bool validHotspotObservationTimes(const std::vector<real_t> &times) {
    return !times.empty() && std::ranges::all_of(times, [](real_t time) { return std::isfinite(time) && time >= 0.; }) &&
           std::ranges::adjacent_find(times, std::greater_equal<>{}) == times.end();
}

bool validHotspotObservationChannel(const HotspotObservationData &obs_data, HotspotObservationIndex value_index,
                                    HotspotObservationIndex sigma_index) {
    const auto count = obs_data[to_underlying(HotspotObservationIndex::TIME)].size();
    const auto &values = obs_data[to_underlying(value_index)];
    const auto &errors = obs_data[to_underlying(sigma_index)];
    return values.size() == count && errors.size() == count &&
           std::ranges::all_of(values, [](real_t value) { return std::isfinite(value); }) &&
           std::ranges::all_of(errors, [](real_t error) { return std::isfinite(error) && error > 0.; });
}

bool validHotspotMotionObservations(const HotspotObservationData &obs_data) {
    using enum HotspotObservationIndex;
    return validHotspotObservationChannel(obs_data, RA, RA_SIGMA) && validHotspotObservationChannel(obs_data, DEC, DEC_SIGMA);
}

bool validHotspotFluxObservations(const HotspotObservationData &obs_data) {
    using enum HotspotObservationIndex;
    return validHotspotObservationChannel(obs_data, FLUX, FLUX_SIGMA);
}

struct HotspotObservationValidity {
    bool motion_;
    bool flux_;

    explicit HotspotObservationValidity(std::span<const HotspotObservationData> observations)
        : motion_(std::ranges::all_of(observations, validHotspotMotionObservations)),
          flux_(std::ranges::all_of(observations, validHotspotFluxObservations)) {}

    bool supports(bool calculate_motion_chi2, bool calculate_flux_chi2) const {
        return (!calculate_motion_chi2 || motion_) && (!calculate_flux_chi2 || flux_);
    }
};

bool validHotspotChi2Observations(const HotspotObservationData &obs_data, bool calculate_motion_chi2,
                                  bool calculate_flux_chi2) {
    return validHotspotObservationTimes(obs_data[to_underlying(HotspotObservationIndex::TIME)]) &&
           (!calculate_motion_chi2 || validHotspotMotionObservations(obs_data)) &&
           (!calculate_flux_chi2 || validHotspotFluxObservations(obs_data));
}

HotspotObservationData extractObservationalData(const py::array_t<double, py::array::c_style> &obs_data) {
    if (obs_data.ndim() != 2 || obs_data.shape(0) != static_cast<py::ssize_t>(HOTSPOT_OBSERVATION_COUNT)) {
        throw std::invalid_argument(std::format("obs_data must have shape ({}, data_num)", HOTSPOT_OBSERVATION_COUNT));
    }

    const auto data_num = static_cast<std::size_t>(obs_data.shape(1));
    if (data_num == 0)
        throw std::invalid_argument("obs_data must contain at least one observation");
    HotspotObservationData result;
    const auto data = obs_data.unchecked<2>();

    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i].reserve(data_num);
        for (std::size_t sample = 0; sample < data_num; ++sample)
            result[i].push_back(data(i, sample));
    }
    if (!validHotspotObservationTimes(result[to_underlying(HotspotObservationIndex::TIME)]))
        throw std::invalid_argument("Observation times must be finite, nonnegative, and strictly increasing");
    return result;
}

std::vector<HotspotObservationData>
extractObservationalDataList(const std::vector<py::array_t<double, py::array::c_style>> &obs_data_list) {
    if (obs_data_list.empty())
        throw std::invalid_argument("obs_data_list must contain at least one event");
    std::vector<HotspotObservationData> result;
    result.reserve(obs_data_list.size());
    for (const auto &obs_data : obs_data_list) {
        result.push_back(extractObservationalData(obs_data));
    }
    return result;
}

// [UNT-05] formulas/unt/unt.py
int initializeHotspotMotion(const Unit<real_t> &unit, Hotspot<real_t> &hotspot, const HotspotParameters &x,
                            const Metric<real_t> &metric, HotspotMode mode) {
    using enum HotspotParameter;
    const real_t R = x[DISTANCE] * unit.pc;
    const real_t r = x[RADIUS] * R * MAS_IN_RAD;
    const real_t inclination = x[INCLINATION] * DEG_IN_RAD;
    const real_t rotation = x[ROTATION] * DEG_IN_RAD;
    switch (mode) {
    case HotspotMode::CIRCULAR:
        return hotspot.initializeCircular(r, x[PHASE] * DEG_IN_RAD, x[KEPLERIAN_RATIO]);
    case HotspotMode::GEODESIC:
        return hotspot.initializeGeodesic(r, x[ORBITAL_INCLINATION] * DEG_IN_RAD, x[PERIAPSIS] * DEG_IN_RAD,
                                          x[ASCENDING_NODE] * DEG_IN_RAD, x[RADIAL_VELOCITY], x[TANGENTIAL_VELOCITY],
                                          inclination, rotation);
    case HotspotMode::CONICAL:
    case HotspotMode::CONICAL_FIXED_ENERGY:
        return hotspot.initializeConical(r, x[POLAR_ANGLE] * DEG_IN_RAD, x[PHASE] * DEG_IN_RAD, x[RADIAL_VELOCITY],
                                         x[ANGULAR_VELOCITY], mode == HotspotMode::CONICAL_FIXED_ENERGY);
    case HotspotMode::CYLINDRICAL:
    case HotspotMode::CYLINDRICAL_FIXED_ENERGY:
        return hotspot.initializeCylindrical(r, x[PHASE] * DEG_IN_RAD, x[HEIGHT] * R * MAS_IN_RAD, x[VERTICAL_VELOCITY],
                                             x[ANGULAR_VELOCITY], mode == HotspotMode::CYLINDRICAL_FIXED_ENERGY);
    // [ORB-19] formulas/orb/orbit.py
    case HotspotMode::GEODESIC_CONSERVED:
        if (metric.name() == "Schwarzschild") {
            real_t dtau_dt = (1. - 2. / r) / x[ENERGY];
            real_t dphi_dt = x[ANGULAR_MOMENTUM] / power2(r) * dtau_dt;
            real_t dr_dt = -squareRoot((1. - 2. / r - power2(dtau_dt) - power2(r * dphi_dt)) * (1. - 2. / r));
            // initializeGeodesic expects the linear tangential velocity in the orbital plane.
            return hotspot.initializeGeodesic(r, x[ORBITAL_INCLINATION] * DEG_IN_RAD, x[PERIAPSIS] * DEG_IN_RAD,
                                              x[ASCENDING_NODE] * DEG_IN_RAD, dr_dt, r * dphi_dt, inclination, rotation);
        }
        return hotspot.initializeKerrGeodesicWithEnergyAndAxialAngularMomentum(
            r, x[ORBITAL_INCLINATION] * DEG_IN_RAD, x[PERIAPSIS] * DEG_IN_RAD, x[ASCENDING_NODE] * DEG_IN_RAD, x[ENERGY],
            x[ANGULAR_MOMENTUM], inclination, rotation);
    // [ORB-20] formulas/orb/orbit.py
    case HotspotMode::CONICAL_CONSERVED: {
        if (metric.name() != "Schwarzschild")
            return StatusCode::NOT_IMPLEMENTED;
        const real_t theta = x[POLAR_ANGLE] * DEG_IN_RAD;
        const real_t f = 1. - 2. / r, g33 = power2(r * std::sin(theta));
        const real_t radial_velocity = x[RADIAL_VELOCITY];
        const real_t numerator = f - power2(radial_velocity) / f;
        if (g33 == 0. || numerator <= 0.)
            return StatusCode::DOMAIN_ERROR;
        const real_t axial_angular_momentum = x[AXIAL_ANGULAR_MOMENTUM];
        const real_t dtau_dt = std::sqrt(numerator / (1. + power2(axial_angular_momentum) / g33));
        const real_t dphi_dt = axial_angular_momentum * dtau_dt / g33;
        return hotspot.initializeConical(r, theta, x[PHASE] * DEG_IN_RAD, radial_velocity, dphi_dt, false);
    }
    }
    return StatusCode::INVALID_ARGUMENT;
}

Hotspot<real_t> initializeHotspot(const Unit<real_t> &unit, Metric<real_t> &metric, const HotspotParameters &x,
                                  HotspotMode mode, const InfraContext &infra_context) {
    using enum HotspotParameter;
    // [ORB-18] formulas/orb/orbit.py
    Hotspot<real_t> hotspot(metric, TimeSystem::T, DynamicalSystem::LAGRANGIAN, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC,
                            x[SPECTRAL_INDEX], x[FLUX], x[FLARE_TIME] * unit.s, x[FLARE_WIDTH] * unit.s, false);
    if (initializeHotspotMotion(unit, hotspot, x, metric, mode) != StatusCode::SUCCESS) {
        infra_context.logger_.error("initializeHotspot error!");
        throw std::runtime_error("initializeHotspot error!");
    }
    return hotspot;
}

py::array_t<double> calculateHotspotFullOrbit(const std::vector<real_t> &values, int metric, int mode, bool gr_time_delay,
                                              real_t t1) {
    using enum HotspotParameter;
    const auto motion_mode = static_cast<HotspotMode>(mode);
    const HotspotParameters x(values, motion_mode);
    const real_t rows = 4. * t1;
    if (!x.validForOrbit() || !std::isfinite(rows) || rows < 0. || rows > 1000000)
        return py::array_t<double>();
    Unit unit(x[MASS]);
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    const real_t R = x[DISTANCE] * unit.pc, inclination = x[INCLINATION] * DEG_IN_RAD, rotation = x[ROTATION] * DEG_IN_RAD;
    std::unique_ptr<Metric<real_t>> main_metric;
    try {
        main_metric = getMetric(metric, x[SPIN]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return py::array_t<double>();
    }
    std::unique_ptr<View<real_t>> view_ptr = std::make_unique<View<real_t>>(*main_metric, R, inclination, rotation);
    Hotspot hotspot = initializeHotspot(unit, *main_metric, x, motion_mode, infra_context);
    real_t t = 0., t_1 = 0., t_step = 0.25 * unit.s;
    const std::size_t tStepNumber = static_cast<std::size_t>(rows);
    ublas::bounded_vector<real_t, 8> position;
    ublas::bounded_vector<real_t, 5> view_info;
    real_t h = 1.;
    auto result = py::array_t<double>(tStepNumber * HOTSPOT_RETURN_WIDTH);
    double *result_ptr = result.mutable_data();
    for (size_t i = 0; i < tStepNumber; ++i) {
        t_1 += t_step;
        if (const int status = hotspot.integratorApply(t, t_1, h); status != StatusCode::SUCCESS)
            throw std::runtime_error(std::format("Hotspot orbit integration failed at step {} (status {})", i + 1, status));
        hotspot.position(position);
        if (gr_time_delay) {
            if (const int status = view_ptr->trace(position, TimeSystem::T, view_info, HOTSPOT_TRACE_ABS_ACC,
                                                   HOTSPOT_TRACE_REL_ACC, false, true, infra_context);
                status != StatusCode::SUCCESS)
                throw std::runtime_error(std::format("Hotspot ray tracing failed at step {} (status {})", i + 1, status));
            view_info[3] /= unit.s;
            std::copy(view_info.begin(), view_info.end(), result_ptr + to_underlying(HotspotDataIndex::APPARENT_ALPHA));
        } else {
            std::fill_n(result_ptr + to_underlying(HotspotDataIndex::APPARENT_ALPHA), view_info.size(),
                        std::numeric_limits<double>::quiet_NaN());
        }
        sphericalToCartesian(position);
        std::copy(position.begin(), position.end(), result_ptr);
        result_ptr[to_underlying(HotspotDataIndex::COORDINATE_TIME)] = t / unit.s;

        const double radius =
            hypot(result_ptr[to_underlying(HotspotDataIndex::X)], result_ptr[to_underlying(HotspotDataIndex::Y)],
                  result_ptr[to_underlying(HotspotDataIndex::Z)]);
        const double vx = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_X)];
        const double vy = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Y)];
        const double vz = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Z)];
        const real_t delta_epsilon = 1. - 2. / radius;
        result_ptr[to_underlying(HotspotDataIndex::REDSHIFT_VELOCITY)] =
            ((1. - vz / sqrt(delta_epsilon)) / sqrt(delta_epsilon - hypotSquare(vx, vy, vz)) - 1.) *
            SPEED_OF_LIGHT_IN_KM_PER_SECOND;
        result_ptr[to_underlying(HotspotDataIndex::ENERGY)] = hotspot.energy();
        result_ptr[to_underlying(HotspotDataIndex::ANGULAR_MOMENTUM)] = hotspot.angularMomentum();
        result_ptr += HOTSPOT_RETURN_WIDTH;
    }
    return result.reshape({tStepNumber, HOTSPOT_RETURN_WIDTH});
}

struct HotspotTraceSample {
    ublas::bounded_vector<real_t, 8> position_;
    ublas::bounded_vector<real_t, 5> view_info_;
    ublas::bounded_vector<real_t, 2> integrals_;
    real_t coordinate_time_ = 0.;
    real_t arrival_time_ = 0.;
};

// [OBS-05] formulas/obs/obs.py
int calculateHotspotOrbitWithGRDelay(const Unit<real_t> &unit, View<real_t> &view, const Hotspot<real_t> &hotspot,
                                     const std::array<real_t, 9> &estimate_step, std::size_t &estimate_idx,
                                     const std::vector<real_t> &obs_time, std::size_t &idx, real_t this_obs_time,
                                     real_t &gr_offset, real_t t, real_t t0,
                                     const ublas::bounded_vector<real_t, 8> &this_position, HotspotTraceSample &last_sample,
                                     double *&result_ptr, bool calculate_magnification, const InfraContext &infra_context) {
    HotspotTraceSample sample;
    if (int status = view.trace(this_position, TimeSystem::T, sample.view_info_, HOTSPOT_TRACE_ABS_ACC, HOTSPOT_TRACE_REL_ACC,
                                calculate_magnification, false, infra_context);
        status != StatusCode::SUCCESS) {
        if (this_obs_time + gr_offset - 0.1 > obs_time.at(idx)) {
            return status;
        }
        if (estimate_idx + 2 < estimate_step.size())
            ++estimate_idx;
        return StatusCode::SUCCESS;
    }
    sample.position_ = this_position;
    sample.view_info_[3] /= unit.s;
    sample.coordinate_time_ = t / unit.s;
    sample.arrival_time_ = sample.coordinate_time_ + t0 - sample.view_info_[3];
    sample.integrals_[0] = hotspot.energy();
    sample.integrals_[1] = hotspot.angularMomentum();
    if (!std::isfinite(sample.arrival_time_))
        return StatusCode::NUMERIC_ERROR;
    gr_offset = sample.arrival_time_ - this_obs_time;
    if (abs(gr_offset) > 3600.) { // difference between Romer delay and full GR delay
        return StatusCode::FAILURE;
    }
    if (++estimate_idx >= estimate_step.size()) {
        estimate_idx = 0;
        const real_t observed_time = obs_time.at(idx);
        const real_t interval = sample.arrival_time_ - last_sample.arrival_time_;
        if (!(interval > 0.) || std::min(std::abs(observed_time - last_sample.arrival_time_),
                                         std::abs(observed_time - sample.arrival_time_)) > 10. * interval)
            return StatusCode::NUMERIC_ERROR;
        ublas::bounded_vector<real_t, 8> cartesian_position;
        interpolateSphericalPositionToCartesian(observed_time, last_sample.arrival_time_, sample.arrival_time_,
                                                last_sample.position_, sample.position_, cartesian_position);
        std::copy(cartesian_position.begin(), cartesian_position.end(), result_ptr);
        result_ptr[to_underlying(HotspotDataIndex::COORDINATE_TIME)] =
            linearInterpolation(observed_time, last_sample.arrival_time_, sample.arrival_time_, last_sample.coordinate_time_,
                                sample.coordinate_time_);
        const double radius =
            hypot(result_ptr[to_underlying(HotspotDataIndex::X)], result_ptr[to_underlying(HotspotDataIndex::Y)],
                  result_ptr[to_underlying(HotspotDataIndex::Z)]);
        const double vx = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_X)];
        const double vy = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Y)];
        const double vz = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Z)];
        const real_t delta_epsilon = 1. - 2. / radius;
        result_ptr[to_underlying(HotspotDataIndex::REDSHIFT_VELOCITY)] =
            ((1. - vz / sqrt(delta_epsilon)) / sqrt(delta_epsilon - hypotSquare(vx, vy, vz)) - 1.) *
            SPEED_OF_LIGHT_IN_KM_PER_SECOND;
        linearInterpolation(observed_time, last_sample.arrival_time_, sample.arrival_time_, last_sample.view_info_,
                            sample.view_info_, result_ptr + to_underlying(HotspotDataIndex::APPARENT_ALPHA));
        linearInterpolation(observed_time, last_sample.arrival_time_, sample.arrival_time_, last_sample.integrals_,
                            sample.integrals_, result_ptr + to_underlying(HotspotDataIndex::ENERGY));
        result_ptr += HOTSPOT_RETURN_WIDTH;
        ++idx;
    }
    last_sample = sample;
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
        std::copy(last_view_info.begin(), last_view_info.end(), result_ptr + to_underlying(HotspotDataIndex::APPARENT_ALPHA));
    } else {
        std::fill_n(result_ptr + to_underlying(HotspotDataIndex::APPARENT_ALPHA), last_view_info.size(),
                    std::numeric_limits<double>::quiet_NaN());
    }
    result_ptr[to_underlying(HotspotDataIndex::ENERGY)] = hotspot.energy();
    result_ptr[to_underlying(HotspotDataIndex::ANGULAR_MOMENTUM)] = hotspot.angularMomentum();
    result_ptr[to_underlying(HotspotDataIndex::COORDINATE_TIME)] =
        linearInterpolation(static_cast<real_t>(obs_time.at(idx)), last_obs_time, this_obs_time, t_step - t_rec, t_step) /
        unit.s;
    const double radius = hypot(result_ptr[to_underlying(HotspotDataIndex::X)], result_ptr[to_underlying(HotspotDataIndex::Y)],
                                result_ptr[to_underlying(HotspotDataIndex::Z)]);
    const double vx = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_X)];
    const double vy = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Y)];
    const double vz = result_ptr[to_underlying(HotspotDataIndex::VELOCITY_Z)];
    const real_t delta_epsilon = 1. - 2. / radius;
    result_ptr[to_underlying(HotspotDataIndex::REDSHIFT_VELOCITY)] =
        ((1. - vz / sqrt(delta_epsilon)) / sqrt(delta_epsilon - hypotSquare(vx, vy, vz)) - 1.) *
        SPEED_OF_LIGHT_IN_KM_PER_SECOND;
    result_ptr += HOTSPOT_RETURN_WIDTH;
    ++idx;
    return StatusCode::SUCCESS;
}

// The caller validates the observation times.
std::tuple<py::array_t<double>, int> calculateHotspotOrbit(const std::vector<real_t> &values, int metric, int mode,
                                                           bool ray_tracing, bool gr_time_delay,
                                                           const std::vector<real_t> &obs_time, bool calculate_magnification,
                                                           const InfraContext &infra_context) {
    using enum HotspotParameter;
    const auto motion_mode = static_cast<HotspotMode>(mode);
    const HotspotParameters x(values, motion_mode);
    if (!x.validForOrbit())
        return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
    Unit unit(x[MASS]);
#ifdef SBODY_RELEASE
    auto t_start = std::chrono::steady_clock::now();
#endif
    const std::array<real_t, 9> estimate_step = {120., 60., 30., 10., 3., 1., 0.5, 0.1, 0.};
    std::size_t estimate_idx = 0;
    real_t gr_offset = 0.;
    real_t R = x[DISTANCE] * unit.pc, inclination = x[INCLINATION] * DEG_IN_RAD, rotation = x[ROTATION] * DEG_IN_RAD;
    std::unique_ptr<Metric<real_t>> main_metric;
    std::unique_ptr<View<real_t>> view_ptr;
    try {
        main_metric = getMetric(metric, x[SPIN]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
    }
    view_ptr = std::make_unique<View<real_t>>(*main_metric, R, inclination, rotation);
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, x, motion_mode, infra_context);
    real_t t = 0., t_step = 0., t_rec = 0.1 * unit.s, t0 = 0., last_obs_time = 0., this_obs_time;
    ublas::bounded_vector<real_t, 8> last_position, this_position, cartesian_position;
    ublas::bounded_vector<real_t, 5> romer_view_info;
    HotspotTraceSample last_gr_sample;
    const real_t sin_inc = sin(inclination), cos_inc = cos(inclination);
    hotspot.position(last_position);
    if (last_position[1] < HOTSPOT_TRACE_INNER_RADIUS) {
        infra_context.logger_.error("[!] R < {}, stop!", HOTSPOT_TRACE_INNER_RADIUS);
        return {py::array_t<double>(), StatusCode::FALL_INTO_BLACK_HOLE};
    }
    real_t x0 = last_position[1] * abs(sin(last_position[2])) * cos(last_position[3]),
           z0 = last_position[1] * cosTheta(last_position[2]);
    if (gr_time_delay) {
        if (int status = view_ptr->trace(last_position, TimeSystem::T, last_gr_sample.view_info_, HOTSPOT_TRACE_ABS_ACC,
                                         HOTSPOT_TRACE_REL_ACC, calculate_magnification, false, infra_context);
            status != StatusCode::SUCCESS) {
            // PrintlnError("Initially trace star Error!");
            try {
                auto numpy = File(FileFormat::NUMPY,
                                  std::format("log/hotspot/metric_{}/mode_{}/trace/{}", metric, mode,
                                              std::chrono::duration_cast<std::chrono::milliseconds>(
                                                  std::chrono::system_clock::now().time_since_epoch())
                                                  .count()),
                                  {6});
                if (static_cast<HotspotMetric>(metric) == HotspotMetric::KERR)
                    numpy.save(x[SPIN]);
                else
                    numpy.save(0.0);
                numpy.save(inclination);
                for (size_t i = 0; i < 4; ++i)
                    numpy.save(last_position[i]);
                // Closing reports I/O errors without replacing the original trace status.
                (void)numpy.close();
            } catch (const std::system_error &e) {
                infra_context.logger_.error("Could not save hotspot trace diagnostics: {}", e.what());
            }
            return {hotspotExit(values, infra_context), status};
        }
        last_gr_sample.position_ = last_position;
        last_gr_sample.view_info_[3] /= unit.s;
        last_gr_sample.integrals_[0] = hotspot.energy();
        last_gr_sample.integrals_[1] = hotspot.angularMomentum();
        t0 = last_gr_sample.view_info_[3];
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
            return {hotspotExit(values, infra_context), StatusCode::COMPUTATION_TIMEOUT};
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
                        this_position, last_gr_sample, result_ptr, calculate_magnification, infra_context);
                    status != StatusCode::SUCCESS)
                    return {hotspotExit(values, infra_context), status};
                if (idx >= size)
                    break;
            }
        } else if (this_obs_time > obs_time.at(idx)) {
            if (status = calculateHotspotOrbitWithRomerDelay(unit, *view_ptr, hotspot, obs_time, idx, last_obs_time,
                                                             this_obs_time, t_step, t_rec, last_position, this_position,
                                                             cartesian_position, romer_view_info, result_ptr, ray_tracing,
                                                             calculate_magnification, infra_context);
                status != StatusCode::SUCCESS)
                return {hotspotExit(values, infra_context), status};
            if (idx >= size)
                break;
        }
        last_obs_time = this_obs_time;
        swap(last_position, this_position);
    }
    return {result.reshape({size, HOTSPOT_RETURN_WIDTH}), 0};
}

std::tuple<py::array_t<double>, int> calculateHotspotOrbitChecked(const std::vector<real_t> &values, int metric, int mode,
                                                                  bool ray_tracing, bool gr_time_delay,
                                                                  const std::vector<real_t> &obs_time,
                                                                  bool calculate_magnification,
                                                                  const InfraContext &infra_context) {
    if (!validHotspotObservationTimes(obs_time))
        return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
    return calculateHotspotOrbit(values, metric, mode, ray_tracing, gr_time_delay, obs_time, calculate_magnification,
                                 infra_context);
}

real_t schwarzschildPericenter(real_t radius, real_t radial_velocity, real_t energy, real_t angular_momentum) {
    const real_t missing = std::numeric_limits<real_t>::quiet_NaN();
    if (radius <= 2. || !std::isfinite(energy) || !std::isfinite(angular_momentum))
        return missing;

    // R(u) = (dr/dtau)^2 for u = 1/r. A pericenter bounds the allowed interval at larger u.
    const real_t u0 = 1. / radius, energy2 = power2(energy), momentum2 = power2(angular_momentum);
    const real_t tolerance = 32. * std::numeric_limits<real_t>::epsilon();
    const real_t slope = 2. + 2. * momentum2 * u0 * (3. * u0 - 1.);
    if (std::abs(radial_velocity) <= tolerance * std::max(real_t{1.}, std::abs(energy)) &&
        slope <= tolerance * std::max(real_t{1.}, momentum2 * u0))
        return radius;
    if (momentum2 <= 12.)
        return missing;

    const real_t discriminant = std::sqrt(1. - 12. / momentum2);
    const real_t outer_extremum = 2. / (momentum2 * (1. + discriminant));
    const real_t inner_extremum = (1. + discriminant) / 6.;
    if (u0 >= inner_extremum)
        return missing;
    const auto radial = [energy2, momentum2](real_t u) { return std::fma(2. * u - 1., 1. + momentum2 * power2(u), energy2); };
    const real_t outer_value = radial(outer_extremum), inner_value = radial(inner_extremum);
    // At the barrier energy a noncircular orbit can only approach the double root asymptotically.
    if (outer_value <= 0. || inner_value >= -tolerance * std::max(real_t{1.}, energy2))
        return missing;

    boost::uintmax_t max_iterations = 64;
    const auto bracket = boost::math::tools::toms748_solve(radial, outer_extremum, inner_extremum, outer_value, inner_value,
                                                           boost::math::tools::eps_tolerance<real_t>(), max_iterations);
    const real_t turning_point = std::midpoint(bracket.first, bracket.second);
    return u0 <= turning_point + tolerance ? 1. / turning_point : missing;
}

py::array_t<double> calculateHotspotEnergyAngularMomentumAndMinimumRadius(const std::vector<real_t> &values, int metric) {
    const HotspotParameters x(values, HotspotMode::GEODESIC);
    if (!x.validForOrbit())
        return py::array_t<double>();
    Unit unit(x[HotspotParameter::MASS]);
    std::unique_ptr<Metric<real_t>> main_metric;
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    auto result = py::array_t<double>(3);
    double *result_ptr = result.mutable_data();
    result_ptr[0] = result_ptr[1] = NAN;
    result_ptr[2] = 0.0;
    try {
        main_metric = getMetric(metric, x[HotspotParameter::SPIN]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return py::array_t<double>();
    }
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, x, HotspotMode::GEODESIC, infra_context);
    const real_t energy = hotspot.energy();
    result_ptr[0] = energy;
    if (static_cast<HotspotMetric>(metric) == HotspotMetric::SCHWARZSCHILD) {
        const real_t radius = hotspot.position(1), dtau_dt = hotspot.position(4);
        const real_t angular_momentum =
            power2(radius) * std::hypot(hotspot.position(6), std::sin(hotspot.position(2)) * hotspot.position(7)) / dtau_dt;
        result_ptr[1] = angular_momentum;
        result_ptr[2] = schwarzschildPericenter(radius, hotspot.position(5) / dtau_dt, energy, angular_momentum);
    } else
        result_ptr[1] = hotspot.angularMomentum();
    return result;
}

// [STA-03] formulas/sta/sta.py
double hotspotFluxChi2(std::vector<real_t> &x, int metric, std::vector<real_t> &intrinsic_time,
                       std::vector<real_t> &obs_magnification, std::vector<real_t> &obs_doppler_factor,
                       std::vector<real_t> &obs_flux, std::vector<real_t> &flux_sigma) {
    const auto count = obs_flux.size();
    const auto finite = [](real_t value) { return std::isfinite(value); };
    if (x.size() != 4 || !std::ranges::all_of(x, finite) || x[0] <= 0. || x[3] <= 0. || count == 0 ||
        intrinsic_time.size() != count || obs_magnification.size() != count || obs_doppler_factor.size() != count ||
        flux_sigma.size() != count || !std::ranges::all_of(intrinsic_time, finite) ||
        !std::ranges::all_of(obs_magnification, finite) || !std::ranges::all_of(obs_flux, finite) ||
        !std::ranges::all_of(obs_doppler_factor, [](real_t value) { return std::isfinite(value) && value > 0.; }) ||
        !std::ranges::all_of(flux_sigma, [](real_t error) { return std::isfinite(error) && error > 0.; }))
        return std::numeric_limits<double>::infinity();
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
// The caller validates the times and the observation channels used by the likelihood.
std::tuple<py::array_t<double>, int> calculateHotspotDistinctChi2(const std::vector<real_t> &values, int metric, int mode,
                                                                  bool ray_tracing, bool light_bending, bool gr_time_delay,
                                                                  bool calculate_motion_chi2, bool calculate_flux_chi2,
                                                                  const HotspotObservationData &obs_data,
                                                                  const InfraContext &infra_context) {
    const auto &times = obs_data[to_underlying(HotspotObservationIndex::TIME)];
    auto [results, status] = calculateHotspotOrbit(values, metric, mode, ray_tracing || calculate_flux_chi2, gr_time_delay,
                                                   times, calculate_flux_chi2, infra_context);
    if (results.size() == 0)
        return {py::array_t<double>(), status};
    const std::size_t size = times.size();
    auto result = py::array_t<double>(size);
    double *result_ptr = result.mutable_data();
    memset(result_ptr, 0, size * sizeof(double));
    using enum HotspotParameter;
    const HotspotParameters x(values, static_cast<HotspotMode>(mode));
    // [STA-03] formulas/sta/sta.py
    if (calculate_flux_chi2) {
        const Unit unit(x[MASS]);
        const real_t spectral_index = x[SPECTRAL_INDEX], luminosity = x[FLUX];
        const real_t peak_time = x[FLARE_TIME] * unit.s, width = x[FLARE_WIDTH] * unit.s;
        const auto &flux = obs_data[to_underlying(HotspotObservationIndex::FLUX)];
        const auto &flux_sigma = obs_data[to_underlying(HotspotObservationIndex::FLUX_SIGMA)];
        for (size_t i = 0; i < size; ++i) {
            const real_t proper_time = results.at(i, to_underlying(HotspotDataIndex::PROPER_TIME));
            const real_t g = results.at(i, to_underlying(HotspotDataIndex::DOPPLER_FACTOR));
            const real_t magnification = results.at(i, to_underlying(HotspotDataIndex::MAGNIFICATION));
            const real_t spectral_density =
                Hotspot<real_t>::spectralDensityAtProperTime(proper_time, g, spectral_index, luminosity, peak_time, width);
            result_ptr[i] = power2((flux.at(i) - fluxDensity(spectral_density, magnification)) / flux_sigma.at(i));
        }
    }
    if (!calculate_motion_chi2)
        return {result, StatusCode::SUCCESS};
    const real_t mass = x[MASS], distance = x[DISTANCE];
    const real_t ra_offset = x[RA_OFFSET], dec_offset = x[DEC_OFFSET];
    const auto &ra = obs_data[to_underlying(HotspotObservationIndex::RA)];
    const auto &ra_sigma = obs_data[to_underlying(HotspotObservationIndex::RA_SIGMA)];
    const auto &dec = obs_data[to_underlying(HotspotObservationIndex::DEC)];
    const auto &dec_sigma = obs_data[to_underlying(HotspotObservationIndex::DEC_SIGMA)];
    if (light_bending)
        for (size_t i = 0; i < size; ++i) {
            const double alpha = results.at(i, to_underlying(HotspotDataIndex::APPARENT_ALPHA));
            const double beta = results.at(i, to_underlying(HotspotDataIndex::APPARENT_BETA));
            result_ptr[i] += power2((ra.at(i) + alpha * mass * M_SUN_RG_IN_PARSEC_MAS / distance - ra_offset) / ra_sigma.at(i));
            result_ptr[i] +=
                power2((dec.at(i) - beta * mass * M_SUN_RG_IN_PARSEC_MAS / distance - dec_offset) / dec_sigma.at(i));
        }
    else {
        const real_t inclination = x[INCLINATION] * DEG_IN_RAD, rotation = x[ROTATION] * DEG_IN_RAD;
        const real_t sin_inc = std::sin(inclination), cos_inc = std::cos(inclination);
        const real_t sin_rot = std::sin(rotation), cos_rot = std::cos(rotation);
        for (size_t i = 0; i < size; ++i) {
            const double orbit_x = results.at(i, to_underlying(HotspotDataIndex::X));
            const double orbit_y = results.at(i, to_underlying(HotspotDataIndex::Y));
            const double orbit_z = results.at(i, to_underlying(HotspotDataIndex::Z));
            const real_t inc_dec = sin_inc * orbit_z - cos_inc * orbit_x;
            const real_t rot_ra = -cos_rot * orbit_y + sin_rot * inc_dec;
            const real_t rot_dec = sin_rot * orbit_y + cos_rot * inc_dec;
            result_ptr[i] +=
                power2((ra.at(i) - rot_ra * mass * M_SUN_RG_IN_PARSEC_MAS / distance - ra_offset) / ra_sigma.at(i));
            result_ptr[i] +=
                power2((dec.at(i) - rot_dec * mass * M_SUN_RG_IN_PARSEC_MAS / distance - dec_offset) / dec_sigma.at(i));
        }
    }
    return {result, StatusCode::SUCCESS};
}

// [STA-01] formulas/sta/sta.py
// The caller validates the observations and the black-hole prior width.
std::tuple<double, int> calculateHotspotChi2(const std::vector<real_t> &x, int metric, int mode, bool ray_tracing,
                                             bool light_bending, bool gr_time_delay, double black_hole_sigma,
                                             bool calculate_motion_chi2, bool calculate_flux_chi2,
                                             const HotspotObservationData &obs_data, const InfraContext &infra_context) {
    auto [result, status] = calculateHotspotDistinctChi2(x, metric, mode, ray_tracing, light_bending, gr_time_delay,
                                                         calculate_motion_chi2, calculate_flux_chi2, obs_data, infra_context);
    if (result.size() == 0)
        return {std::numeric_limits<double>::infinity(), status};
    double chi2 = 0.0;
    for (std::size_t i = 0; i < result.size(); ++i)
        chi2 += result.at(i);
    if (black_hole_sigma > 0.) {
        const HotspotParameters parameters(x, static_cast<HotspotMode>(mode));
        chi2 += (power2(parameters[HotspotParameter::RA_OFFSET]) + power2(parameters[HotspotParameter::DEC_OFFSET])) /
                power2(black_hole_sigma);
    }
    if (isnan(chi2))
        return {std::numeric_limits<double>::infinity(), StatusCode::FAILURE};
    return {chi2, StatusCode::SUCCESS};
}

std::tuple<py::array_t<double>, int> calculateHotspotDistinctChi2Checked(const std::vector<real_t> &values, int metric,
                                                                         int mode, bool ray_tracing, bool light_bending,
                                                                         bool gr_time_delay, bool calculate_motion_chi2,
                                                                         bool calculate_flux_chi2,
                                                                         const HotspotObservationData &obs_data,
                                                                         const InfraContext &infra_context) {
    if (!validHotspotChi2Observations(obs_data, calculate_motion_chi2, calculate_flux_chi2))
        return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
    return calculateHotspotDistinctChi2(values, metric, mode, ray_tracing, light_bending, gr_time_delay, calculate_motion_chi2,
                                        calculate_flux_chi2, obs_data, infra_context);
}

std::tuple<double, int> calculateHotspotChi2Checked(const std::vector<real_t> &x, int metric, int mode, bool ray_tracing,
                                                    bool light_bending, bool gr_time_delay, double black_hole_sigma,
                                                    bool calculate_motion_chi2, bool calculate_flux_chi2,
                                                    const HotspotObservationData &obs_data, const InfraContext &infra_context) {
    if (!std::isfinite(black_hole_sigma) || black_hole_sigma < 0. ||
        !validHotspotChi2Observations(obs_data, calculate_motion_chi2, calculate_flux_chi2))
        return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
    return calculateHotspotChi2(x, metric, mode, ray_tracing, light_bending, gr_time_delay, black_hole_sigma,
                                calculate_motion_chi2, calculate_flux_chi2, obs_data, infra_context);
}

int hotspotOrbitTest(const py::array_t<double, py::array::c_style> x, int metric, int mode) {
    using enum HotspotParameter;
    const auto motion_mode = static_cast<HotspotMode>(mode);
    if (x.ndim() != 1 || x.size() == 0)
        return StatusCode::INVALID_ARGUMENT;
    const std::vector<real_t> x_vec(x.data(), x.data() + x.size());
    const HotspotParameters parameters(x_vec, motion_mode);
    if (!parameters.validForOrbit())
        return StatusCode::INVALID_ARGUMENT;
    Unit unit(parameters[MASS]);
    InfraContext infra_context(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR);
    std::unique_ptr<Metric<real_t>> main_metric;
    std::unique_ptr<View<real_t>> view_ptr;
    try {
        main_metric = getMetric(metric, parameters[SPIN]);
    } catch (const std::invalid_argument &e) {
        infra_context.logger_.error("{}", e.what());
        return StatusCode::FAILURE;
    }
    int status = StatusCode::SUCCESS;
    Hotspot<real_t> hotspot = initializeHotspot(unit, *main_metric, parameters, motion_mode, infra_context);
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
    const std::size_t value_dim_;
    const std::size_t fix_switch_;
    const std::size_t expected_x_size_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    std::vector<real_t> embed_x_;
    const HotspotObservationData obs_data_;
    const HotspotObservationValidity observation_validity_;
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
        : metric_(metric), motion_mode_(mode), ray_tracing_(hotspotRayTracingEnabled(gr_switch)),
          light_bending_(hasMcmcSwitch(gr_switch, McmcSwitch::LIGHT_BENDING)),
          gr_time_delay_(hasMcmcSwitch(gr_switch, McmcSwitch::TIME_DELAY)),
          black_hole_constraint_(hasMcmcSwitch(gr_switch, McmcSwitch::BLACK_HOLE_CONSTRAINT)),
          value_dim_(getHotspotParameterLayout(static_cast<HotspotMode>(mode)).parameters_.size()),
          fix_switch_(checkedHotspotParameterMask(fix_switch, value_dim_, "fix_switch")),
          expected_x_size_(value_dim_ - std::popcount(fix_switch_)),
          lower_bound_(copyHotspotParameterArray(lower_bound, value_dim_, "lower_bound")),
          upper_bound_(copyHotspotParameterArray(upper_bound, value_dim_, "upper_bound")),
          obs_data_(extractObservationalData(obs_data)), observation_validity_(std::span(&obs_data_, 1)),
          data_num_(obs_data_[to_underlying(HotspotObservationIndex::TIME)].size()), black_hole_sigma_(black_hole_sigma),
          infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        validateHotspotBounds(lower_bound_, upper_bound_);
        embed_x_ = makeHotspotFixedParameters(fix_value, lower_bound_, upper_bound_, fix_switch_);
        if (black_hole_constraint_ && (!std::isfinite(black_hole_sigma_) || black_hole_sigma_ < 0.))
            throw std::invalid_argument("black_hole_sigma must be finite and nonnegative");
    };

    StatusCode embedCheck(const py::array_t<double, py::array::c_style> x) {
        if (x.ndim() != 1 || static_cast<std::size_t>(x.size()) != expected_x_size_)
            return StatusCode::INVALID_ARGUMENT;
        auto x_uncheck = x.unchecked<1>();
        std::size_t x_idx = 0;
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                embed_x_[i] = x_uncheck(x_idx++);
                if (!withinHotspotBounds(embed_x_[i], lower_bound_[i], upper_bound_[i]))
                    return StatusCode::INVALID_ARGUMENT;
            }
        return StatusCode::SUCCESS;
    }

    py::array_t<double> calculateFullOrbit(const py::array_t<double, py::array::c_style> x, double t1) {
        if (embedCheck(x) != StatusCode::SUCCESS)
            return py::array_t<double>();
        return calculateHotspotFullOrbit(embed_x_, metric_, motion_mode_, gr_time_delay_, t1);
    }
    std::tuple<py::array_t<double>, int> calculateOrbit(const py::array_t<double, py::array::c_style> x,
                                                        bool calculate_magnification) {
        if (embedCheck(x) != StatusCode::SUCCESS)
            return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
        return calculateHotspotOrbit(embed_x_, metric_, motion_mode_, ray_tracing_, gr_time_delay_,
                                     obs_data_[to_underlying(HotspotObservationIndex::TIME)], calculate_magnification,
                                     infra_context_);
    }
    double motionChi2FromOrbitResult(const py::array_t<double, py::array::c_style> orbit_result) {
        if (orbit_result.size() == 0)
            return std::numeric_limits<double>::infinity();
        using enum HotspotParameter;
        const HotspotParameters x(embed_x_, static_cast<HotspotMode>(motion_mode_));
        const real_t mass = x[MASS], distance = x[DISTANCE];
        const real_t ra_offset = x[RA_OFFSET], dec_offset = x[DEC_OFFSET];
        double chi2 = 0.0;
        const auto &ra = obs_data_[to_underlying(HotspotObservationIndex::RA)];
        const auto &ra_sigma = obs_data_[to_underlying(HotspotObservationIndex::RA_SIGMA)];
        const auto &dec = obs_data_[to_underlying(HotspotObservationIndex::DEC)];
        const auto &dec_sigma = obs_data_[to_underlying(HotspotObservationIndex::DEC_SIGMA)];
        if (light_bending_)
            for (size_t i = 0; i < data_num_; ++i) {
                const double alpha = orbit_result.at(i, to_underlying(HotspotDataIndex::APPARENT_ALPHA));
                const double beta = orbit_result.at(i, to_underlying(HotspotDataIndex::APPARENT_BETA));
                chi2 += power2((ra.at(i) + alpha * mass * M_SUN_RG_IN_PARSEC_MAS / distance - ra_offset) / ra_sigma.at(i));
                chi2 += power2((dec.at(i) - beta * mass * M_SUN_RG_IN_PARSEC_MAS / distance - dec_offset) / dec_sigma.at(i));
            }
        else {
            infra_context_.logger_.error("Inclination and rotation is ignored!");
            real_t inclination = x[INCLINATION] * DEG_IN_RAD, rotation = x[ROTATION] * DEG_IN_RAD;
            real_t sin_inc = std::sin(inclination), cos_inc = std::cos(inclination);
            real_t sin_rot = std::sin(rotation), cos_rot = std::cos(rotation);
            for (size_t i = 0; i < data_num_; ++i) {
                const double orbit_x = orbit_result.at(i, to_underlying(HotspotDataIndex::X));
                const double orbit_y = orbit_result.at(i, to_underlying(HotspotDataIndex::Y));
                const double orbit_z = orbit_result.at(i, to_underlying(HotspotDataIndex::Z));
                const real_t inc_ra = sin_inc * orbit_z - cos_inc * orbit_x;
                const real_t rot_ra = cos_rot * inc_ra - sin_rot * orbit_y;
                const real_t rot_dec = sin_rot * inc_ra + cos_rot * orbit_y;
                chi2 += power2((ra.at(i) + rot_ra * mass * M_SUN_RG_IN_PARSEC_MAS / distance - ra_offset) / ra_sigma.at(i));
                chi2 += power2((dec.at(i) + rot_dec * mass * M_SUN_RG_IN_PARSEC_MAS / distance - dec_offset) / dec_sigma.at(i));
            }
        }
        return chi2;
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (!observation_validity_.supports(calculate_motion_chi2, calculate_flux_chi2) || embedCheck(x) != StatusCode::SUCCESS)
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        auto [chi2, status] = calculateHotspotChi2(embed_x_, metric_, motion_mode_, ray_tracing_, light_bending_,
                                                   gr_time_delay_, black_hole_constraint_ ? black_hole_sigma_ : 0.0,
                                                   calculate_motion_chi2, calculate_flux_chi2, obs_data_, infra_context_);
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

class HotspotCombinationEvent {
  protected:
    const int metric_;
    const int motion_mode_;
    const bool ray_tracing_;
    const bool light_bending_;
    const bool gr_time_delay_;
    const bool black_hole_constraint_;
    // const std::size_t gr_switch_;
    const std::size_t value_dim_;
    const std::size_t fix_switch_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    const std::vector<HotspotObservationData> obs_data_list_;
    const std::size_t event_num_;
    const HotspotObservationValidity observation_validity_;
    std::vector<std::vector<real_t>> embed_x_list_;
    const std::size_t first_event_dim_;
    const std::size_t combination_switch_;
    const std::size_t additional_dim_;
    const std::size_t expected_x_size_;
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
        : metric_(metric), motion_mode_(mode), ray_tracing_(hotspotRayTracingEnabled(gr_switch)),
          light_bending_(hasMcmcSwitch(gr_switch, McmcSwitch::LIGHT_BENDING)),
          gr_time_delay_(hasMcmcSwitch(gr_switch, McmcSwitch::TIME_DELAY)),
          black_hole_constraint_(hasMcmcSwitch(gr_switch, McmcSwitch::BLACK_HOLE_CONSTRAINT)),
          value_dim_(getHotspotParameterLayout(static_cast<HotspotMode>(mode)).parameters_.size()),
          fix_switch_(checkedHotspotParameterMask(fix_switch, value_dim_, "fix_switch")),
          lower_bound_(copyHotspotParameterArray(lower_bound, value_dim_, "lower_bound")),
          upper_bound_(copyHotspotParameterArray(upper_bound, value_dim_, "upper_bound")),
          obs_data_list_(extractObservationalDataList(obs_data_list)), event_num_(obs_data_list_.size()),
          observation_validity_(obs_data_list_), first_event_dim_(value_dim_ - std::popcount(fix_switch_)),
          combination_switch_(normalizeHotspotCombination(
              checkedHotspotParameterMask(combination_switch, value_dim_, "combination_switch"), fix_switch_)),
          additional_dim_(first_event_dim_ - std::popcount(combination_switch_)),
          expected_x_size_(first_event_dim_ + additional_dim_ * (event_num_ - 1)), black_hole_sigma_(black_hole_sigma),
          conical_switch_([this, mode, conical_switch] {
              if (conical_switch == to_underlying(ConicalFlip::NONE))
                  return conical_switch;
              const auto hotspot_mode = static_cast<HotspotMode>(mode);
              if (hotspot_mode != HotspotMode::CONICAL && hotspot_mode != HotspotMode::CONICAL_FIXED_ENERGY)
                  throw std::invalid_argument("Conical flips are supported only in modes 2 and 4");
              if (static_cast<std::size_t>(std::bit_width(conical_switch)) >= event_num_)
                  throw std::invalid_argument("Conical flips reference an event outside the selection");
              const auto polar_angle_index =
                  hotspotParameterIndex(getHotspotParameterLayout(hotspot_mode).parameters_, HotspotParameter::POLAR_ANGLE);
              return (fix_switch_ & (1UL << polar_angle_index)) ? to_underlying(ConicalFlip::NONE) : conical_switch;
          }()),
          infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        validateHotspotBounds(lower_bound_, upper_bound_);
        embed_x_list_.assign(event_num_, makeHotspotFixedParameters(fix_value, lower_bound_, upper_bound_, fix_switch_));
        if (conical_switch_ != conical_switch)
            conicalFlip(conical_switch);
        if (black_hole_constraint_ && (!std::isfinite(black_hole_sigma_) || black_hole_sigma_ <= 0.))
            throw std::invalid_argument("black_hole_sigma must be finite and positive for a joint constraint");
    };

    StatusCode embedCheck(const py::array_t<double, py::array::c_style> x) {
        std::size_t x_idx = 0, embed_idx = first_event_dim_ - additional_dim_;
        if (x.ndim() != 1 || static_cast<std::size_t>(x.size()) != expected_x_size_)
            return StatusCode::INVALID_ARGUMENT;
        auto x_uncheck = x.unchecked<1>();
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                embed_x_list_[0][i] = x_uncheck(x_idx);
                if (!withinHotspotBounds(embed_x_list_[0][i], lower_bound_[i], upper_bound_[i]))
                    return StatusCode::INVALID_ARGUMENT;
                if (combination_switch_ & (1UL << i)) {
                    for (size_t j = 1; j < event_num_; ++j)
                        embed_x_list_[j][i] = embed_x_list_[0][i];
                } else {
                    for (size_t j = 1; j < event_num_; ++j) {
                        embed_x_list_[j][i] = x_uncheck(additional_dim_ * j + embed_idx);
                        if (!withinHotspotBounds(embed_x_list_[j][i], lower_bound_[i], upper_bound_[i]))
                            return StatusCode::INVALID_ARGUMENT;
                    }
                    ++embed_idx;
                }
                ++x_idx;
            }
        conicalFlip(conical_switch_);
        return StatusCode::SUCCESS;
    }

    void conicalFlip(std::size_t conical_switch) {
        if (conical_switch == to_underlying(ConicalFlip::NONE))
            return;
        const auto mode = static_cast<HotspotMode>(motion_mode_);
        const auto polar_angle_index =
            hotspotParameterIndex(getHotspotParameterLayout(mode).parameters_, HotspotParameter::POLAR_ANGLE);
        for (size_t i = 1; conical_switch != 0; ++i, conical_switch >>= 1) {
            if (conical_switch & 1) {
                real_t &polar_angle = embed_x_list_[i].at(polar_angle_index);
                polar_angle = 180. - polar_angle;
            }
        }
    }

    void printEmbed() {
        for (size_t i = 0; i < event_num_; ++i) {
            py::print("Event", i);
            for (size_t j = 0; j < value_dim_; ++j)
                py::print("  ", embed_x_list_[i][j]);
        }
    }

    py::array_t<double> calculateFullOrbit(const py::array_t<double, py::array::c_style> x, std::size_t event_idx, double t1) {
        if (event_idx >= event_num_ || embedCheck(x) != StatusCode::SUCCESS)
            return py::array_t<double>();
        return calculateHotspotFullOrbit(embed_x_list_[event_idx], metric_, motion_mode_, gr_time_delay_, t1);
    }

    std::tuple<py::array_t<double>, int> calculateOrbit(const py::array_t<double, py::array::c_style> x, std::size_t event_idx,
                                                        bool calculate_magnification) {
        if (event_idx >= event_num_ || embedCheck(x) != StatusCode::SUCCESS)
            return {py::array_t<double>(), StatusCode::INVALID_ARGUMENT};
        return calculateHotspotOrbit(embed_x_list_[event_idx], metric_, motion_mode_, ray_tracing_, gr_time_delay_,
                                     obs_data_list_[event_idx][to_underlying(HotspotObservationIndex::TIME)],
                                     calculate_magnification, infra_context_);
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (!observation_validity_.supports(calculate_motion_chi2, calculate_flux_chi2) || embedCheck(x) != StatusCode::SUCCESS)
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        double chi2 = 0.0;
        for (size_t i = 0; i < event_num_; ++i) {
            auto [chi2_i, status] =
                calculateHotspotChi2(embed_x_list_[i], metric_, motion_mode_, ray_tracing_, light_bending_, gr_time_delay_, 0.0,
                                     calculate_motion_chi2, calculate_flux_chi2, obs_data_list_[i], infra_context_);
            if (status != StatusCode::SUCCESS)
                return {std::numeric_limits<double>::infinity(), status};
            chi2 += chi2_i;
        }
        if (calculate_motion_chi2 && black_hole_constraint_) {
            const HotspotParameters x(embed_x_list_[0], static_cast<HotspotMode>(motion_mode_));
            chi2 +=
                (power2(x[HotspotParameter::RA_OFFSET]) + power2(x[HotspotParameter::DEC_OFFSET])) / power2(black_hole_sigma_);
        }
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
    const std::size_t value_dim_;
    const std::size_t fix_switch_;
    const std::size_t expected_x_size_;
    const std::vector<real_t> lower_bound_;
    const std::vector<real_t> upper_bound_;
    const std::vector<HotspotObservationData> obs_data_list_;
    const std::size_t event_num_;
    const HotspotObservationValidity observation_validity_;
    std::vector<std::vector<real_t>> embed_x_list_;
    const double black_hole_sigma_;
    const InfraContext infra_context_;

  public:
    HotspotBlackHoleCombinationEvent(int metric, int mode, std::size_t gr_switch, std::size_t fix_switch,
                                     std::vector<py::array_t<double, py::array::c_style>> event_fix_values,
                                     py::array_t<double, py::array::c_style> lower_bound,
                                     py::array_t<double, py::array::c_style> upper_bound,
                                     std::vector<py::array_t<double, py::array::c_style>> obs_data_list,
                                     double black_hole_sigma)
        : metric_(metric), motion_mode_(mode), ray_tracing_(hotspotRayTracingEnabled(gr_switch)),
          light_bending_(hasMcmcSwitch(gr_switch, McmcSwitch::LIGHT_BENDING)),
          gr_time_delay_(hasMcmcSwitch(gr_switch, McmcSwitch::TIME_DELAY)),
          black_hole_constraint_(hasMcmcSwitch(gr_switch, McmcSwitch::BLACK_HOLE_CONSTRAINT)),
          value_dim_(getHotspotParameterLayout(static_cast<HotspotMode>(mode)).parameters_.size()),
          fix_switch_(checkedHotspotParameterMask(fix_switch, value_dim_, "fix_switch")),
          expected_x_size_(value_dim_ - std::popcount(fix_switch_)),
          lower_bound_(copyHotspotParameterArray(lower_bound, value_dim_, "lower_bound")),
          upper_bound_(copyHotspotParameterArray(upper_bound, value_dim_, "upper_bound")),
          obs_data_list_(extractObservationalDataList(obs_data_list)), event_num_(obs_data_list_.size()),
          observation_validity_(obs_data_list_), black_hole_sigma_(black_hole_sigma),
          infra_context_(HOTSPOT_LOG_LEVEL, HOTSPOT_STD_OUT, HOTSPOT_STD_ERR) {
        if (event_fix_values.size() != event_num_)
            throw std::invalid_argument("event_fix_values must provide one array per event");
        validateHotspotBounds(lower_bound_, upper_bound_);
        embed_x_list_.reserve(event_num_);
        for (const auto &values : event_fix_values)
            embed_x_list_.push_back(makeHotspotFixedParameters(values, lower_bound_, upper_bound_, fix_switch_));
        if (black_hole_constraint_ && (!std::isfinite(black_hole_sigma_) || black_hole_sigma_ <= 0.))
            throw std::invalid_argument("black_hole_sigma must be finite and positive for a joint constraint");
    };

    StatusCode embedCheck(const py::array_t<double, py::array::c_style> x) {
        if (x.ndim() != 1 || static_cast<std::size_t>(x.size()) != expected_x_size_)
            return StatusCode::INVALID_ARGUMENT;
        auto x_uncheck = x.unchecked<1>();
        std::size_t x_idx = 0;
        for (size_t i = 0; i < value_dim_; ++i)
            if ((fix_switch_ & (1UL << i)) == 0) {
                double val = x_uncheck(x_idx++);
                if (!withinHotspotBounds(val, lower_bound_[i], upper_bound_[i])) {
                    return StatusCode::INVALID_ARGUMENT;
                }
                for (size_t j = 0; j < event_num_; ++j)
                    embed_x_list_[j][i] = val;
            }
        return StatusCode::SUCCESS;
    }
    std::tuple<double, int> calculateChi2(const py::array_t<double, py::array::c_style> x, bool calculate_motion_chi2,
                                          bool calculate_flux_chi2) {
        if (!observation_validity_.supports(calculate_motion_chi2, calculate_flux_chi2) || embedCheck(x) != StatusCode::SUCCESS)
            return {std::numeric_limits<double>::infinity(), StatusCode::INVALID_ARGUMENT};
        double chi2 = 0.0;
        for (size_t i = 0; i < event_num_; ++i) {
            auto [chi2_i, status] =
                calculateHotspotChi2(embed_x_list_[i], metric_, motion_mode_, ray_tracing_, light_bending_, gr_time_delay_, 0.0,
                                     calculate_motion_chi2, calculate_flux_chi2, obs_data_list_[i], infra_context_);
            if (status != StatusCode::SUCCESS)
                return {std::numeric_limits<double>::infinity(), status};
            chi2 += chi2_i;
        }
        if (calculate_motion_chi2 && black_hole_constraint_) {
            const HotspotParameters x(embed_x_list_[0], static_cast<HotspotMode>(motion_mode_));
            chi2 +=
                (power2(x[HotspotParameter::RA_OFFSET]) + power2(x[HotspotParameter::DEC_OFFSET])) / power2(black_hole_sigma_);
        }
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

void bindHotspotFlagType(const py::module_ &enum_module, py::module_ &m, const char *name, const py::dict &members,
                         const char *doc) {
    auto type = enum_module.attr("IntFlag")(name, members, py::arg("module") = m.attr("__name__"),
                                            py::arg("boundary") = enum_module.attr("STRICT"));
    type.attr("__doc__") = doc;
    m.attr(name) = type;
}

void bindHotspotParameterTypes(py::module_ &m, const py::module_ &enum_module) {
    py::dict parameter_types;
    for (auto member : m.attr("HotspotMode")) {
        const auto mode = py::cast<HotspotMode>(member);
        const auto [parameters, name] = getHotspotParameterLayout(mode);
        if (!py::hasattr(m, name)) {
            py::dict flags;
            flags["NONE"] = 0;
            for (std::size_t i = 0; i < parameters.size(); ++i)
                flags[py::cast(parameters[i]).attr("name")] = py::int_(std::size_t{1} << i);
            bindHotspotFlagType(enum_module, m, name, flags, "Mask of positions in the full hotspot parameter vector.");
        }
        parameter_types[member] = m.attr(name);
    }

    m.def(
        "hotspot_parameter_type", [parameter_types](HotspotMode mode) -> py::object { return parameter_types[py::cast(mode)]; },
        py::arg("mode"), "Return the parameter flag type for a hotspot mode.");
    m.def(
        "hotspot_parameter_index",
        [](HotspotMode mode, HotspotParameter parameter) {
            return hotspotParameterIndex(getHotspotParameterLayout(mode).parameters_, parameter);
        },
        py::arg("mode"), py::arg("parameter"), "Return the position in the full hotspot parameter vector.");
}

void bindHotspotModule(py::module_ &m) {
    py::native_enum<HotspotMetric>(m, "HotspotMetric", "enum.IntEnum", "Metric choices for the hotspot bindings.")
        .value("SCHWARZSCHILD", HotspotMetric::SCHWARZSCHILD)
        .value("KERR", HotspotMetric::KERR)
        .finalize();

    py::native_enum<HotspotMode>(m, "HotspotMode", "enum.IntEnum", "Orbital models for the hotspot bindings.")
        .value("CIRCULAR", HotspotMode::CIRCULAR)
        .value("GEODESIC", HotspotMode::GEODESIC)
        .value("CONICAL", HotspotMode::CONICAL)
        .value("CYLINDRICAL", HotspotMode::CYLINDRICAL)
        .value("CONICAL_FIXED_ENERGY", HotspotMode::CONICAL_FIXED_ENERGY)
        .value("CYLINDRICAL_FIXED_ENERGY", HotspotMode::CYLINDRICAL_FIXED_ENERGY)
        .value("GEODESIC_CONSERVED", HotspotMode::GEODESIC_CONSERVED)
        .value("CONICAL_CONSERVED", HotspotMode::CONICAL_CONSERVED)
        .finalize();

    py::native_enum<HotspotParameter>(m, "HotspotParameter", "enum.Enum",
                                      "Parameter names used to look up positions for a hotspot mode.")
        .value("MASS", HotspotParameter::MASS)
        .value("SPIN", HotspotParameter::SPIN)
        .value("DISTANCE", HotspotParameter::DISTANCE)
        .value("RA_OFFSET", HotspotParameter::RA_OFFSET)
        .value("DEC_OFFSET", HotspotParameter::DEC_OFFSET)
        .value("INCLINATION", HotspotParameter::INCLINATION)
        .value("ROTATION", HotspotParameter::ROTATION)
        .value("RADIUS", HotspotParameter::RADIUS)
        .value("PHASE", HotspotParameter::PHASE)
        .value("KEPLERIAN_RATIO", HotspotParameter::KEPLERIAN_RATIO)
        .value("ORBITAL_INCLINATION", HotspotParameter::ORBITAL_INCLINATION)
        .value("PERIAPSIS", HotspotParameter::PERIAPSIS)
        .value("ASCENDING_NODE", HotspotParameter::ASCENDING_NODE)
        .value("RADIAL_VELOCITY", HotspotParameter::RADIAL_VELOCITY)
        .value("TANGENTIAL_VELOCITY", HotspotParameter::TANGENTIAL_VELOCITY)
        .value("POLAR_ANGLE", HotspotParameter::POLAR_ANGLE)
        .value("ANGULAR_VELOCITY", HotspotParameter::ANGULAR_VELOCITY)
        .value("HEIGHT", HotspotParameter::HEIGHT)
        .value("VERTICAL_VELOCITY", HotspotParameter::VERTICAL_VELOCITY)
        .value("ENERGY", HotspotParameter::ENERGY)
        .value("ANGULAR_MOMENTUM", HotspotParameter::ANGULAR_MOMENTUM)
        .value("AXIAL_ANGULAR_MOMENTUM", HotspotParameter::AXIAL_ANGULAR_MOMENTUM)
        .value("SPECTRAL_INDEX", HotspotParameter::SPECTRAL_INDEX)
        .value("FLUX", HotspotParameter::FLUX)
        .value("FLARE_TIME", HotspotParameter::FLARE_TIME)
        .value("FLARE_WIDTH", HotspotParameter::FLARE_WIDTH)
        .finalize();

    const auto enum_module = py::module_::import("enum");
    bindHotspotFlagType(enum_module, m, "McmcSwitch",
                        py::dict(py::arg("NONE") = to_underlying(McmcSwitch::NONE),
                                 py::arg("REDSHIFT") = to_underlying(McmcSwitch::REDSHIFT),
                                 py::arg("LIGHT_BENDING") = to_underlying(McmcSwitch::LIGHT_BENDING),
                                 py::arg("TIME_DELAY") = to_underlying(McmcSwitch::TIME_DELAY),
                                 py::arg("FLUX") = to_underlying(McmcSwitch::FLUX),
                                 py::arg("BLACK_HOLE_CONSTRAINT") = to_underlying(McmcSwitch::BLACK_HOLE_CONSTRAINT)),
                        "Physical effect bits for hotspot fits.");
    bindHotspotFlagType(enum_module, m, "ConicalFlip",
                        py::dict(py::arg("NONE") = to_underlying(ConicalFlip::NONE),
                                 py::arg("SECOND_EVENT") = to_underlying(ConicalFlip::SECOND_EVENT),
                                 py::arg("THIRD_EVENT") = to_underlying(ConicalFlip::THIRD_EVENT),
                                 py::arg("FOURTH_EVENT") = to_underlying(ConicalFlip::FOURTH_EVENT)),
                        "Polar angle flips relative to the first event.");
    bindHotspotParameterTypes(m, enum_module);
    m.def("hotspot_ray_tracing_enabled", &hotspotRayTracingEnabled, py::arg("switches"),
          "Return whether a hotspot effect mask enables ray tracing.");
    m.def("normalize_hotspot_combination", &normalizeHotspotCombination, py::arg("combination"), py::arg("fixed"),
          "Clear fixed bits from a shared-parameter mask.");

    py::native_enum<HotspotDataIndex>(m, "HotspotDataIndex", "enum.IntEnum", "Column indices of a hotspot orbit array.")
        .value("PROPER_TIME", HotspotDataIndex::PROPER_TIME)
        .value("X", HotspotDataIndex::X)
        .value("Y", HotspotDataIndex::Y)
        .value("Z", HotspotDataIndex::Z)
        .value("DTAU_DT", HotspotDataIndex::DTAU_DT)
        .value("VELOCITY_X", HotspotDataIndex::VELOCITY_X)
        .value("VELOCITY_Y", HotspotDataIndex::VELOCITY_Y)
        .value("VELOCITY_Z", HotspotDataIndex::VELOCITY_Z)
        .value("COORDINATE_TIME", HotspotDataIndex::COORDINATE_TIME)
        .value("REDSHIFT_VELOCITY", HotspotDataIndex::REDSHIFT_VELOCITY)
        .value("APPARENT_ALPHA", HotspotDataIndex::APPARENT_ALPHA)
        .value("APPARENT_BETA", HotspotDataIndex::APPARENT_BETA)
        .value("DOPPLER_FACTOR", HotspotDataIndex::DOPPLER_FACTOR)
        .value("LOOKBACK_TIME", HotspotDataIndex::LOOKBACK_TIME)
        .value("MAGNIFICATION", HotspotDataIndex::MAGNIFICATION)
        .value("ENERGY", HotspotDataIndex::ENERGY)
        .value("ANGULAR_MOMENTUM", HotspotDataIndex::ANGULAR_MOMENTUM)
        .value("COUNT", HotspotDataIndex::COUNT)
        .finalize();

    py::native_enum<HotspotObservationIndex>(m, "HotspotObservationIndex", "enum.IntEnum",
                                             "Row indices of a hotspot observation array.")
        .value("TIME", HotspotObservationIndex::TIME)
        .value("FLUX", HotspotObservationIndex::FLUX)
        .value("FLUX_SIGMA", HotspotObservationIndex::FLUX_SIGMA)
        .value("RA", HotspotObservationIndex::RA)
        .value("RA_SIGMA", HotspotObservationIndex::RA_SIGMA)
        .value("DEC", HotspotObservationIndex::DEC)
        .value("DEC_SIGMA", HotspotObservationIndex::DEC_SIGMA)
        .value("COUNT", HotspotObservationIndex::COUNT)
        .finalize();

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
             R"pbdoc(Embed free parameters and return StatusCode.SUCCESS or StatusCode.INVALID_ARGUMENT.)pbdoc")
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
             R"pbdoc(Embed event parameters and return StatusCode.SUCCESS or StatusCode.INVALID_ARGUMENT.)pbdoc")
        .def("motion_log_prob", &HotspotBlackHoleCombinationEvent::motionLogProb, py::arg("x"),
             R"pbdoc(Return the motion log probability for all events.)pbdoc")
        .def("flux_log_prob", &HotspotBlackHoleCombinationEvent::fluxLogProb, py::arg("x"),
             R"pbdoc(Return the flux log probability for all events.)pbdoc")
        .def("total_log_prob", &HotspotBlackHoleCombinationEvent::totalLogProb, py::arg("x"),
             R"pbdoc(Return the combined motion and flux log probability and status code.)pbdoc");

    m.def("calculate_hotspot_full_orbit", &calculateHotspotFullOrbit, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("gr_time_delay"), py::arg("t1"),
          R"pbdoc(Return the sampled hotspot trajectory through time t1.

REDSHIFT_VELOCITY is the approximate redshift velocity in km/s.
DOPPLER_FACTOR is g = E_obs/E_emit when ray tracing is enabled.
Unavailable ray-tracing quantities are NaN. Integration or tracing failures raise RuntimeError.)pbdoc");

    m.def("calculate_hotspot_orbit", &calculateHotspotOrbitChecked, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("ray_tracing"), py::arg("gr_time_delay"), py::arg("obs_time"), py::arg("calculate_magnification"),
          py::arg("infra_context"),
          R"pbdoc(Calculate the hotspot orbit at the requested observation times.

REDSHIFT_VELOCITY is the approximate redshift velocity in km/s.
DOPPLER_FACTOR is g = E_obs/E_emit when ray tracing is enabled.
Unavailable ray-tracing quantities are NaN.)pbdoc");

    m.def("hotspot_chi2", &calculateHotspotChi2Checked, py::arg("x"), py::arg("metric"), py::arg("mode"),
          py::arg("ray_tracing"), py::arg("light_bending"), py::arg("gr_time_delay"), py::arg("black_hole_sigma"),
          py::arg("calculate_motion_chi2"), py::arg("calculate_flux_chi2"), py::arg("obs_data"), py::arg("infra_context"),
          R"pbdoc(Return the hotspot chi-squared and status code.)pbdoc");

    m.def("hotspot_distinct_chi2", &calculateHotspotDistinctChi2Checked, py::arg("x"), py::arg("metric"), py::arg("mode"),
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
