/**
 * @file file.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <array>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include <boost/numeric/ublas/vector.hpp>

#include "file/writer.hpp"

namespace sbody {
enum class FileFormat {
    NUMPY,
    CSV,
    NONE,
};

/**
 * @brief Get the File Format enum
 *
 * @param name
 * @return FileFormat
 */
FileFormat getFileFormat(const std::string &name);

class File {
  private:
    std::unique_ptr<Writer> writer_;

  public:
    /// Use one File at a time for each output path.
    File(FileFormat format, std::filesystem::path file_path, std::vector<std::size_t> feature_shape);
    /// Discard unpublished output and report a missing close on normal scope exit.
    ~File() noexcept = default;
    /// Close and publish the file. Repeated calls return the original status.
    int close();
    /// Discard unpublished output without reporting a missing close.
    void discard() noexcept;

    template <std::size_t N>
    void save(const std::array<double, N> &data) {
        save(data.data(), N);
    }
    template <std::size_t N>
    void save(const boost::numeric::ublas::bounded_vector<double, N> &data) {
        static_assert(N > 0, "N must be greater than 0");
        save(data.data().begin(), data.size());
    }
    void save(const std::vector<double> &data);
    void save(const double data[], std::size_t length);
    void save(double datum);
};
} // namespace sbody
