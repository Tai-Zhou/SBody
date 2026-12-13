/**
 * @file disk.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-11-13
 *
 * @copyright Copyright (c) 2026
 *
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <stdexcept>

#include <boost/math/constants/constants.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "infra/status.hpp"
#include "math/geometry.hpp"
#include "metric/schwarzschild.hpp"

namespace py = pybind11;
namespace ublas = boost::numeric::ublas;
using namespace std;

namespace {

constexpr std::size_t MAX_INTEGRATION_STEPS = 200'000;
constexpr std::size_t CROSSING_BISECTION_STEPS = 80;

double equatorialCoordinate(const ublas::bounded_vector<double, 8> &state) { return state[1] * sbody::cosTheta(state[2]); }

template <typename Stepper>
bool findEquatorialCrossing(Stepper &stepper, double lower_time, double lower_coordinate, double upper_time,
                            const ublas::bounded_vector<double, 8> &upper_state, double &crossing_time,
                            ublas::bounded_vector<double, 8> &crossing_state) {
    if (lower_coordinate == 0.0) {
        crossing_time = lower_time;
        stepper.calc_state(crossing_time, crossing_state);
        return true;
    }
    if (upper_time == lower_time) {
        crossing_time = upper_time;
        crossing_state = upper_state;
        return true;
    }

    for (std::size_t iteration = 0; iteration < CROSSING_BISECTION_STEPS; ++iteration) {
        const double middle_time = 0.5 * (lower_time + upper_time);
        stepper.calc_state(middle_time, crossing_state);
        if (middle_time == lower_time || middle_time == upper_time) {
            break;
        }
        const double middle_coordinate = equatorialCoordinate(crossing_state);
        if (!std::isfinite(middle_coordinate)) {
            return false;
        }
        if (lower_coordinate * middle_coordinate <= 0.0) {
            upper_time = middle_time;
        } else {
            lower_time = middle_time;
            lower_coordinate = middle_coordinate;
        }
    }

    crossing_time = 0.5 * (lower_time + upper_time);
    stepper.calc_state(crossing_time, crossing_state);
    return std::isfinite(crossing_time);
}

py::dict schwarzschildDiskLensMap(double observer_radius, double observer_theta, double observer_iota, double half_width,
                                  double half_height, std::size_t width, std::size_t height, double inner_radius,
                                  double outer_radius, std::size_t maximum_crossings, double absolute_accuracy,
                                  double relative_accuracy) {
    if (!std::isfinite(observer_radius) || observer_radius <= 2.0) {
        throw std::invalid_argument("observer_radius must be finite and greater than 2M");
    }
    if (!std::isfinite(observer_theta) || !std::isfinite(observer_iota)) {
        throw std::invalid_argument("observer angles must be finite");
    }
    if (!std::isfinite(half_width) || half_width <= 0.0 || !std::isfinite(half_height) || half_height <= 0.0) {
        throw std::invalid_argument("field half-extents must be finite and positive");
    }
    if (width <= 0 || height <= 0) {
        throw std::invalid_argument("image dimensions must be positive");
    }
    if (!std::isfinite(inner_radius) || !std::isfinite(outer_radius) || inner_radius <= 2.0 || inner_radius >= outer_radius) {
        throw std::invalid_argument("disk radii must satisfy 2M < inner_radius < outer_radius");
    }
    if (maximum_crossings <= 0 || maximum_crossings > 255) {
        throw std::invalid_argument("maximum_crossings must be between 1 and 255");
    }
    if (!std::isfinite(absolute_accuracy) || absolute_accuracy <= 0.0 || !std::isfinite(relative_accuracy) ||
        relative_accuracy <= 0.0) {
        throw std::invalid_argument("integration accuracies must be finite and positive");
    }

    const std::size_t pixel_count = width * height;
    const std::size_t crossing_count = pixel_count * maximum_crossings;
    py::array_t<std::uint8_t> counts({height, width});
    py::array_t<bool> captured({height, width});
    py::array_t<std::uint8_t> termination_code({height, width});
    py::array_t<float> radii({height, width, maximum_crossings});
    py::array_t<float> azimuths({height, width, maximum_crossings});
    py::array_t<float> doppler_factors({height, width, maximum_crossings});
    py::array_t<float> travel_times({height, width, maximum_crossings});
    std::fill_n(counts.mutable_data(), pixel_count, std::uint8_t{0});
    std::fill_n(captured.mutable_data(), pixel_count, false);
    std::fill_n(termination_code.mutable_data(), pixel_count, std::uint8_t{0});
    std::fill_n(radii.mutable_data(), crossing_count, 0.0F);
    std::fill_n(azimuths.mutable_data(), crossing_count, 0.0F);
    std::fill_n(doppler_factors.mutable_data(), crossing_count, 0.0F);
    std::fill_n(travel_times.mutable_data(), crossing_count, 0.0F);

    sbody::Schwarzschild<double> metric;
    std::function<void(const ublas::bounded_vector<double, 8> &, ublas::bounded_vector<double, 8> &, double)>
        integration_system;
    if (int status = metric.getIntegrationSystem(integration_system, sbody::TimeSystem::T, sbody::DynamicalSystem::HAMILTONIAN);
        status != sbody::StatusCode::SUCCESS) {
        throw std::runtime_error("failed to obtain the Schwarzschild Hamiltonian system");
    }

    const double sin_theta = std::sin(observer_theta);
    const double observer_radius_squared = observer_radius * observer_radius;
    const double minimum_time = -2'000.0 * observer_radius;
    const double two_pi = boost::math::constants::two_pi<double>();

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (std::size_t pixel = 0; pixel < width * height; ++pixel) {
        const std::size_t row = pixel / width;
        const std::size_t column = pixel % width;
        const double alpha = (2.0 * (column + 0.5) / width - 1.0) * half_width;
        const double beta = (1.0 - 2.0 * (row + 0.5) / height) * half_height;

        ublas::bounded_vector<double, 8> photon;
        double photon_time = 0.0;
        if (metric.initializePhoton(photon, photon_time, alpha, beta, observer_radius, observer_radius_squared, observer_theta,
                                    sin_theta) != sbody::StatusCode::SUCCESS) {
            termination_code.mutable_data()[pixel] = 5;
            continue;
        }
        if (metric.lagrangianToHamiltonian(photon) != sbody::StatusCode::SUCCESS) {
            termination_code.mutable_data()[pixel] = 5;
            continue;
        }

        auto stepper = boost::numeric::odeint::make_dense_output(
            absolute_accuracy, relative_accuracy,
            boost::numeric::odeint::runge_kutta_dopri5<ublas::bounded_vector<double, 8>>());
        const double initial_time = photon_time;
        stepper.initialize(photon, initial_time, -0.1 * observer_radius);

        ublas::bounded_vector<double, 8> previous_state = photon;
        double previous_time = initial_time;
        double previous_coordinate = equatorialCoordinate(previous_state);
        std::uint8_t image_count = 0;
        std::uint8_t pixel_termination_code = 3;

        for (std::size_t step = 0;
             step < MAX_INTEGRATION_STEPS && stepper.current_time() > minimum_time && image_count < maximum_crossings; ++step) {
            try {
                stepper.do_step(std::cref(integration_system));
            } catch (const std::exception &) {
                pixel_termination_code = 4;
                break;
            }

            const ublas::bounded_vector<double, 8> &current_state = stepper.current_state();
            const double current_time = stepper.current_time();
            const double current_radius = current_state[1];
            if (!std::isfinite(current_time) || !std::isfinite(current_radius)) {
                pixel_termination_code = 4;
                break;
            }
            if (current_radius < 2.1) {
                captured.mutable_data()[pixel] = true;
                pixel_termination_code = 1;
                break;
            }

            const double current_coordinate = equatorialCoordinate(current_state);
            if (previous_coordinate == 0.0 || previous_coordinate * current_coordinate < 0.0) {
                double crossing_time = 0.0;
                ublas::bounded_vector<double, 8> crossing_state;
                if (!findEquatorialCrossing(stepper, previous_time, previous_coordinate, current_time, current_state,
                                            crossing_time, crossing_state)) {
                    pixel_termination_code = 4;
                    break;
                }

                const double radius = crossing_state[1];
                if (radius >= inner_radius && radius <= outer_radius) {
                    ublas::bounded_vector<double, 8> photon_on_disk = crossing_state;
                    if (metric.hamiltonianToLagrangian(photon_on_disk) == sbody::StatusCode::SUCCESS) {
                        ublas::bounded_vector<double, 8> disk_material;
                        disk_material[0] = 0.0;
                        disk_material[1] = radius;
                        disk_material[2] = boost::math::constants::half_pi<double>();
                        disk_material[3] = photon_on_disk[3];
                        disk_material[4] = std::sqrt(1.0 - 3.0 / radius);
                        disk_material[5] = 0.0;
                        disk_material[6] = 0.0;
                        disk_material[7] = std::sqrt(1.0 / (radius * radius * radius));
                        const double emitted_energy =
                            metric.photonEnergy(disk_material, photon_on_disk, sbody::TimeSystem::T, sbody::TimeSystem::T);
                        const double observer_lapse = std::sqrt(1.0 - 2.0 / observer_radius);
                        const double doppler_factor = observer_lapse / emitted_energy;
                        const double travel_time = initial_time - crossing_time;
                        if (std::isfinite(doppler_factor) && doppler_factor > 0.0 && std::isfinite(travel_time) &&
                            travel_time > 0.0) {
                            const std::size_t output_index = pixel * maximum_crossings + image_count;
                            radii.mutable_data()[output_index] = static_cast<float>(radius);
                            azimuths.mutable_data()[output_index] =
                                static_cast<float>(std::remainder(photon_on_disk[3], two_pi));
                            doppler_factors.mutable_data()[output_index] = static_cast<float>(doppler_factor);
                            travel_times.mutable_data()[output_index] = static_cast<float>(travel_time);
                            ++image_count;
                        }
                    }
                }
            }

            if (current_state[5] < 0.0 && current_radius > outer_radius) {
                pixel_termination_code = 2;
                break;
            }
            previous_state = current_state;
            previous_time = current_time;
            previous_coordinate = current_coordinate;
        }
        if (pixel_termination_code == 3) {
            captured.mutable_data()[pixel] = true;
            pixel_termination_code = 6;
        }
        counts.mutable_data()[pixel] = image_count;
        termination_code.mutable_data()[pixel] = pixel_termination_code;
    }

    py::dict result;
    result["captured"] = std::move(captured);
    result["termination_code"] = std::move(termination_code);
    result["intersection_count"] = std::move(counts);
    result["radius"] = std::move(radii);
    result["phi"] = std::move(azimuths);
    result["doppler_factor"] = std::move(doppler_factors);
    result["travel_time"] = std::move(travel_times);
    result["observer_radius"] = observer_radius;
    result["observer_theta"] = observer_theta;
    result["observer_iota"] = observer_iota;
    result["half_width"] = half_width;
    result["half_height"] = half_height;
    result["inner_radius"] = inner_radius;
    result["outer_radius"] = outer_radius;
    return result;
}

} // namespace

void bindDiskModule(py::module_ &m) {
    m.def("schwarzschild_disk_lens_map", &schwarzschildDiskLensMap, py::arg("observer_radius"), py::arg("observer_theta"),
          py::arg("observer_iota"), py::arg("half_width"), py::arg("half_height"), py::arg("width"), py::arg("height"),
          py::arg("inner_radius"), py::arg("outer_radius"), py::arg("maximum_crossings") = 8,
          py::arg("absolute_accuracy") = 1e-10, py::arg("relative_accuracy") = 1e-10,
          R"pbdoc(
        Trace a rectangular Schwarzschild screen and record every equatorial
        disk crossing, ordered along each backward photon path.
        )pbdoc");
}
