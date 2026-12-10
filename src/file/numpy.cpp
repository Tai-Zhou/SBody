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

using namespace std;

namespace sbody {
string NumPy::formatShape(size_t row_number, const vector<size_t> &dimension) {
    string shape = to_string(row_number);
    for (size_t size : dimension) {
        shape += ", ";
        shape += to_string(size);
    }
    if (dimension.empty()) {
        shape += ',';
    }
    shape += "), }";
    return shape;
}

size_t NumPy::checkedRowSize(const vector<size_t> &dimension) {
    size_t row_size = 1;
    for (size_t size : dimension) {
        if (size == 0) {
            throw invalid_argument("NumPy file dimensions must be greater than zero");
        } else if (size > MAX_ELEMENT_COUNT / row_size) {
            throw length_error("NumPy row exceeds the maximum number of elements");
        }
        row_size *= size;
    }
    if (formatShape(MAX_ELEMENT_COUNT / row_size, dimension).size() > SHAPE_CAPACITY) {
        throw length_error("NumPy array shape exceeds the reserved header capacity");
    }
    return row_size;
}

NumPy::NumPy(filesystem::path &&file_path, vector<size_t> &&dimension)
    : Writer(move(file_path), "npy", ios::binary), dimension_(move(dimension)), row_size_(checkedRowSize(dimension_)),
      max_file_size_(MAX_ELEMENT_COUNT - MAX_ELEMENT_COUNT % row_size_), file_size_(0) {
    static_assert(sizeof(double) == 8 && numeric_limits<double>::is_iec559);
    static_assert(endian::native == endian::little || endian::native == endian::big);
    const char byte_order = endian::native == endian::little ? '<' : '>';
    const string header =
        format("{{'descr': '{}f8', 'fortran_order': False, 'shape': ({}\n", byte_order, string(SHAPE_CAPACITY, ' '));
    write("\x93NUMPY\x01\x00\x76\x00", 10);
    write(header.data(), header.size());
}
void NumPy::finalize() {
    if (size_t remainder = file_size_ % row_size_; remainder != 0) {
        throw ios_base::failure(format("incomplete NumPy row: expected {} elements, got {}", row_size_, remainder));
    }
    const string shape = formatShape(file_size_ / row_size_, dimension_);
    seekP(SHAPE_OFFSET);
    write(shape.data(), shape.size());
}
void NumPy::save(const double data[], size_t length) {
    constexpr size_t MAX_WRITE_LENGTH = numeric_limits<size_t>::max() / sizeof(double);
    if (length > max_file_size_ - file_size_ || length > MAX_WRITE_LENGTH) {
        throw length_error("NumPy write exceeds the maximum supported size");
    }
    write(reinterpret_cast<const char *>(data), sizeof(double) * length);
    file_size_ += length;
}
void NumPy::save(double datum) { save(&datum, 1); }
} // namespace sbody
