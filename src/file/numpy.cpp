/**
 * @file numpy.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "file/numpy.hpp"

#include <bit>
#include <format>
#include <ios>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sbody {
std::string NumPy::formatShape(std::size_t row_number, const std::vector<std::size_t> &dimension) {
    std::string shape = std::to_string(row_number);
    for (std::size_t size : dimension) {
        shape += ", ";
        shape += std::to_string(size);
    }
    if (dimension.empty()) {
        shape += ',';
    }
    shape += "), }";
    return shape;
}

std::size_t NumPy::checkedRowSize(const std::vector<std::size_t> &dimension) {
    std::size_t row_size = 1;
    for (std::size_t size : dimension) {
        if (size == 0) {
            throw std::invalid_argument("NumPy file dimensions must be greater than zero");
        } else if (size > MAX_ELEMENT_COUNT / row_size) {
            throw std::length_error("NumPy row exceeds the maximum number of elements");
        }
        row_size *= size;
    }
    if (formatShape(MAX_ELEMENT_COUNT / row_size, dimension).size() > SHAPE_CAPACITY) {
        throw std::length_error("NumPy array shape exceeds the reserved header capacity");
    }
    return row_size;
}

NumPy::NumPy(std::filesystem::path &&file_path, std::vector<std::size_t> &&dimension)
    : Writer(std::move(file_path), "npy", std::ios::binary), dimension_(std::move(dimension)),
      row_size_(checkedRowSize(dimension_)), max_file_size_(MAX_ELEMENT_COUNT - MAX_ELEMENT_COUNT % row_size_), file_size_(0) {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
    static_assert(std::endian::native == std::endian::little || std::endian::native == std::endian::big);
    const char byte_order = std::endian::native == std::endian::little ? '<' : '>';
    const std::string header =
        std::format("{{'descr': '{}f8', 'fortran_order': False, 'shape': ({}\n", byte_order, std::string(SHAPE_CAPACITY, ' '));
    write("\x93NUMPY\x01\x00\x76\x00", 10);
    write(header.data(), header.size());
}
void NumPy::finalize() {
    if (std::size_t remainder = file_size_ % row_size_; remainder != 0) {
        throw std::ios_base::failure(std::format("incomplete NumPy row: expected {} elements, got {}", row_size_, remainder));
    }
    const std::string shape = formatShape(file_size_ / row_size_, dimension_);
    seekP(SHAPE_OFFSET);
    write(shape.data(), shape.size());
}
void NumPy::save(const double data[], std::size_t length) {
    constexpr std::size_t MAX_WRITE_LENGTH = std::numeric_limits<std::size_t>::max() / sizeof(double);
    if (length > max_file_size_ - file_size_ || length > MAX_WRITE_LENGTH) {
        throw std::length_error("NumPy write exceeds the maximum supported size");
    }
    write(reinterpret_cast<const char *>(data), sizeof(double) * length);
    file_size_ += length;
}
void NumPy::save(double datum) { save(&datum, 1); }
} // namespace sbody
