/**
 * @file
 * @brief Output format selection and the common interface for saving simulation data.
 */

#pragma once

#include <array>
#include <concepts>
#include <filesystem>
#include <initializer_list>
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
 * @brief Parse a file format name.
 *
 * @param name Case-insensitive format name.
 * @throws std::invalid_argument If the name is not NumPy, CSV or None.
 * @return The corresponding output format.
 */
FileFormat getFileFormat(const std::string &name);

class File {
  private:
    std::unique_ptr<Writer> writer_;

  public:
    /// Use one File at a time for each output path.
    /// @throws std::invalid_argument If the format, filename or feature shape is invalid for the writer.
    /// @throws std::length_error If the NumPy shape exceeds the row or header capacity.
    /// @throws std::filesystem::filesystem_error If the output path or directory cannot be prepared.
    /// @throws std::ios_base::failure If opening or initializing the temporary file fails.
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
    template <typename T, std::size_t N>
        requires requires(const T &value) { static_cast<double>(value); }
    void save(const boost::numeric::ublas::bounded_vector<T, N> &data) {
        static_assert(N > 0, "N must be greater than 0");
        if constexpr (std::same_as<T, double>) {
            save(data.data().begin(), data.size());
        } else {
            std::array<double, N> output;
            for (std::size_t index = 0; index < data.size(); ++index) {
                output[index] = static_cast<double>(data[index]);
            }
            save(output.data(), data.size());
        }
    }
    void save(const std::vector<double> &data);
    template <typename T>
        requires requires(const T &value) { static_cast<double>(value); }
    void save(const std::vector<T> &data) {
        save(std::vector<double>(data.begin(), data.end()));
    }
    template <typename T>
        requires requires(const T &value) { static_cast<double>(value); }
    void save(std::initializer_list<T> data) {
        if constexpr (std::same_as<T, double>) {
            save(data.begin(), data.size());
        } else {
            save(std::vector<double>(data.begin(), data.end()));
        }
    }
    void save(const double data[], std::size_t length);
    void save(double datum);
    template <typename T>
        requires requires(const T &value) { static_cast<double>(value); }
    void save(const T &value) {
        save(static_cast<double>(value));
    }
};
} // namespace sbody
