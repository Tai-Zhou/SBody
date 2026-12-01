/**
 * @file numpy.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "file/writer.hpp"

namespace sbody {
/**
 * @brief
 *
 */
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
     * @param file_path
     * @param dimension
     */
    NumPy(std::filesystem::path &&file_path, std::vector<std::size_t> &&dimension);
    void save(const double data[], std::size_t length) override;
    void save(double datum) override;
};
} // namespace sbody
