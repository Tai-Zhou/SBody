/**
 * @file
 * @brief Initialization of the sbopy module and registration of shared Python interfaces.
 */

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "infra/infra_context.hpp"
#include "infra/log.hpp"
#include "infra/status.hpp"
#include "math/precision.hpp"
#include "math/special_functions.hpp"

namespace py = pybind11;
using namespace sbody;

constexpr LogLevel SBOPY_LOG_LEVEL = LogLevel::OFF;
constexpr FILE *SBOPY_STD_OUT = nullptr;
constexpr FILE *SBOPY_STD_ERR = nullptr;

void bindDiskModule(py::module_ &m);
void bindHotspotModule(py::module_ &m);
void bindStarModule(py::module_ &m);
void bindTraceModule(py::module_ &m);

std::vector<real_t> convertFromNumpyDoubleArray(py::array_t<double> array) {
    std::vector<real_t> result(array.size());
    for (std::size_t i = 0; i < array.size(); ++i) {
        result[i] = array.at(i);
    }
    return result;
}

std::vector<uint8_t> convertFromNumpyBoolArray(py::array_t<bool> array) {
    std::vector<uint8_t> result(array.size());
    for (std::size_t i = 0; i < array.size(); ++i) {
        result[i] = array.at(i) ? 1 : 0;
    }
    return result;
}

class EmceeTestClass {
  protected:
    double mean_x_;
    double mean_y_;
    double std_x_;
    double std_y_;

  public:
    EmceeTestClass(py::array_t<double> mean, py::array_t<double> std)
        : mean_x_(mean.at(0)), mean_y_(mean.at(1)), std_x_(std.at(0)), std_y_(std.at(1)) {};
    double logProb(py::array_t<double> theta) const {
        return -0.5 * (power2((theta.at(0) - mean_x_) / std_x_) + power2((theta.at(1) - mean_y_) / std_y_));
    }
};

class NumpyTestClass {
  protected:
    std::vector<real_t> data_;

  public:
    NumpyTestClass(py::array_t<double> data, std::array<std::vector<double>, 2> vec_data) {
        data_ = convertFromNumpyDoubleArray(data);
        for (auto &sub_vec : vec_data) {
            for (auto i : sub_vec) {
                std::cout << i << " ";
            }
            std::cout << std::endl;
        }
    };
    void print() {
        for (auto i : data_) {
            std::cout << i << " ";
        }
        std::cout << std::endl;
    }
};

PYBIND11_MODULE(sbopy, m) {
    m.doc() = R"pbdoc(
        Python bindings for SBody scientific calculations.

        The module exposes orbital, photon-tracing, disk, and special-function
        interfaces implemented by the SBody C++ library.
    )pbdoc";

    m.attr("__version__") = SBODY_VERSION;
#ifdef SBODY_RELEASE
    m.attr("__build_type__") = "Release";
#else
    m.attr("__build_type__") = "NonRelease";
#endif

    py::enum_<StatusCode>(m, "StatusCode")
        .value("SUCCESS", StatusCode::SUCCESS)
        .value("CONTINUE", StatusCode::CONTINUE)
        .value("FAILURE", StatusCode::FAILURE)
        .value("INVALID_ARGUMENT", StatusCode::INVALID_ARGUMENT)
        .value("DOMAIN_ERROR", StatusCode::DOMAIN_ERROR)
        .value("DIVISION_BY_ZERO", StatusCode::DIVISION_BY_ZERO)
        .value("MAX_ITERATIONS_EXCEEDED", StatusCode::MAX_ITERATIONS_EXCEEDED)
        .value("SINGULAR_MATRIX", StatusCode::SINGULAR_MATRIX)
        .value("NUMERIC_ERROR", StatusCode::NUMERIC_ERROR)
        .value("TRUST_REGION_TOO_SMALL", StatusCode::TRUST_REGION_TOO_SMALL)
        .value("SCALING_REQUIRED", StatusCode::SCALING_REQUIRED)
        .value("STEP_SIZE_TOO_SMALL", StatusCode::STEP_SIZE_TOO_SMALL)
        .value("NO_INTERSECTION_WITH_TARGET_SURFACE", StatusCode::NO_INTERSECTION_WITH_TARGET_SURFACE)
        .value("FALL_INTO_BLACK_HOLE", StatusCode::FALL_INTO_BLACK_HOLE)
        .value("INPUT_OUTPUT_ERROR", StatusCode::INPUT_OUTPUT_ERROR)
        .value("NOT_IMPLEMENTED", StatusCode::NOT_IMPLEMENTED)
        .value("COMPUTATION_TIMEOUT", StatusCode::COMPUTATION_TIMEOUT);

    py::enum_<LogLevel>(m, "LogLevel")
        .value("TRACE", LogLevel::TRACE)
        .value("DEBUG", LogLevel::DEBUG)
        .value("INFO", LogLevel::INFO)
        .value("WARNING", LogLevel::WARNING)
        .value("ERROR", LogLevel::ERROR)
        .value("OFF", LogLevel::OFF);

    py::class_<InfraContext>(m, "InfraContext").def(py::init<LogLevel>(), py::arg("log_level") = SBOPY_LOG_LEVEL);

    py::class_<EmceeTestClass>(m, "EmceeTestClass")
        .def(py::init<py::array_t<double>, py::array_t<double>>(), py::arg("mean"), py::arg("std"))
        .def("log_prob", &EmceeTestClass::logProb, py::arg("theta"),
             R"pbdoc(Calculate the Gaussian log probability for a two-dimensional parameter vector.)pbdoc");

    py::class_<NumpyTestClass>(m, "NumpyTestClass")
        .def(py::init<py::array_t<double>, std::array<std::vector<double>, 2>>(), py::arg("data"), py::arg("vec_data"))
        .def("print", &NumpyTestClass::print, R"pbdoc(Print the stored NumPy data.)pbdoc");

    // bindDiskModule(m);
    bindHotspotModule(m);
    bindStarModule(m);
    bindTraceModule(m);

    m.def("elliptic_integral", &ellipticIntegral<double>, py::arg("p5"), py::arg("y"), py::arg("x"), py::arg("a5"),
          py::arg("b5"), py::arg("a1"), py::arg("b1"), py::arg("a2"), py::arg("b2"), py::arg("a3"), py::arg("b3"),
          py::arg("a4"), py::arg("b4"), py::arg("regularize"),
          R"pbdoc(Evaluate the elliptic integral with four linear factors.

Supply the factors in the desired order. For nonnegative radial intervals with positive intercepts,
prefer b3/a3 <= b2/a2 <= b1/a1 <= b4/a4. Regularization requires W2 > 0 and nonzero factor 1
at both endpoints. For p5 = -4, keep factor 4 nonzero at both endpoints.
For p5 = 0, pass (a5, b5) = (1, 0) by convention. For negative powers, a5 and b5 cannot both be zero.
Require x >= y. Regularization also requires y >= 0, p5 in (-2, -4), a5 = 0 and b5 != 0.
Invalid inputs return NaN. A valid interval with x = y returns zero.
For positive factors at zero, regularization subtracts F(0) for p5 = -2 or F(0) + u F'(0)
for p5 = -4 from F(u) = 1/sqrt(U(u)). The regularized interval may start at zero.)pbdoc");

    m.def("elliptic_integral_2_complex", &ellipticIntegral2Complex<double>, py::arg("p5"), py::arg("y"), py::arg("x"),
          py::arg("a5"), py::arg("b5"), py::arg("f"), py::arg("g"), py::arg("h"), py::arg("a1"), py::arg("b1"), py::arg("a4"),
          py::arg("b4"), py::arg("regularize"),
          R"pbdoc(Evaluate the elliptic integral with two complex roots.

Supply the factors in the desired order. For nonnegative radial intervals with positive intercepts,
prefer b1/a1 <= b4/a4. For p5 = -4, keep factor 4 nonzero at both endpoints.
For p5 = 0, pass (a5, b5) = (1, 0) by convention. For negative powers, a5 and b5 cannot both be zero.
Require x >= y. Regularization also requires y >= 0, p5 in (-2, -4), a5 = 0 and b5 != 0.
Invalid inputs return NaN. A valid interval with x = y returns zero.
For positive factors at zero, regularization subtracts F(0) for p5 = -2 or F(0) + u F'(0)
for p5 = -4 from F(u) = 1/sqrt(U(u)). The regularized interval may start at zero.)pbdoc");

    m.def("elliptic_integral_4_complex", &ellipticIntegral4Complex<double>, py::arg("p5"), py::arg("y"), py::arg("x"),
          py::arg("a5"), py::arg("b5"), py::arg("f1"), py::arg("g1"), py::arg("h1"), py::arg("f2"), py::arg("g2"),
          py::arg("h2"), py::arg("regularize"),
          R"pbdoc(Evaluate the elliptic integral with four complex roots.

For p5 = 0, pass (a5, b5) = (1, 0) by convention. For negative powers, a5 and b5 cannot both be zero.
Require x >= y. Regularization also requires y >= 0, p5 in (-2, -4), a5 = 0 and b5 != 0.
Invalid inputs return NaN. A valid interval with x = y returns zero.
For positive factors at zero, regularization subtracts F(0) for p5 = -2 or F(0) + u F'(0)
for p5 = -4 from F(u) = 1/sqrt(U(u)). The regularized interval may start at zero.)pbdoc");
}
