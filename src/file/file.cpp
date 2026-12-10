/**
 * @file file.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "file/file.hpp"

#include <algorithm>
#include <cctype>
#include <iterator>
#include <stdexcept>
#include <utility>

#include "file/csv.hpp"
#include "file/numpy.hpp"

using namespace std;

namespace sbody {

FileFormat getFileFormat(const std::string &name) {
    std::string lower_name;
    std::transform(name.begin(), name.end(), std::back_inserter(lower_name),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (lower_name == "numpy") {
        return FileFormat::NUMPY;
    } else if (lower_name == "csv") {
        return FileFormat::CSV;
    } else if (lower_name == "none") {
        return FileFormat::NONE;
    }
    throw std::invalid_argument("Invalid file format: " + name);
}

File::File(FileFormat format, std::filesystem::path file_path, std::vector<std::size_t> feature_shape) {
    switch (format) {
    case FileFormat::NUMPY:
        writer_ = std::make_unique<NumPy>(std::move(file_path), std::move(feature_shape));
        return;
    case FileFormat::CSV:
        writer_ = std::make_unique<CSV>(std::move(file_path), feature_shape);
        return;
    case FileFormat::NONE:
        writer_ = std::make_unique<NullWriter>();
        return;
    }
    throw std::invalid_argument("Invalid file format");
}

int File::close() { return writer_->close(); }
void File::discard() noexcept { writer_->discard(); }
void File::save(const std::vector<double> &data) { save(data.data(), data.size()); }
void File::save(const double data[], std::size_t length) { writer_->save(data, length); }
void File::save(double datum) { writer_->save(datum); }
} // namespace sbody
