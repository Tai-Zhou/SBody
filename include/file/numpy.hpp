/**
 * @file
 * @brief NumPy array output with a fixed shape per sample.
 */

#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "file/writer.hpp"

namespace sbody {
/// Write fixed-shape rows to a NumPy array.
class NumPy : public Writer {
  private:
    static constexpr std::size_t MAX_ELEMENT_COUNT = std::size_t{1} << 30;
    static constexpr std::size_t HEADER_SIZE = 128;
    static constexpr std::size_t SHAPE_OFFSET = 61;
    static constexpr std::size_t SHAPE_CAPACITY = HEADER_SIZE - SHAPE_OFFSET - 1;

    /// Dimension of the NumPy file.
    const std::vector<std::size_t> dimension_;
    /// Number of elements in a row.
    const std::size_t row_size_;
    /// Maximum number of elements in complete rows.
    const std::size_t max_file_size_;
    /// Number of elements written.
    std::size_t file_size_;

    static std::string formatShape(std::size_t row_number, const std::vector<std::size_t> &dimension);
    static std::size_t checkedRowSize(const std::vector<std::size_t> &dimension);
    void finalize() override;

  public:
    /**
     * @brief Construct a new NumPy object
     *
     * @param file_path Output path.
     * @param dimension Shape of a single row.
     * @throws std::invalid_argument If the filename is invalid or any dimension is zero.
     * @throws std::length_error If the row or shape exceeds the element or header capacity.
     * @throws std::filesystem::filesystem_error If the output path or directory cannot be prepared.
     * @throws std::ios_base::failure If opening the temporary file or writing the header fails.
     */
    NumPy(std::filesystem::path &&file_path, std::vector<std::size_t> &&dimension);
    void save(const double data[], std::size_t length) override;
    void save(double datum) override;
};
} // namespace sbody
