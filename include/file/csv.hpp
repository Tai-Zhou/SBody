/**
 * @file
 * @brief Delimited text output for fixed-width rows of numeric data.
 */

#pragma once

#include <cstddef>
#include <filesystem>
#include <vector>

#include "file/writer.hpp"

namespace sbody {
/**
 * @brief
 *
 */
class CSV : public Writer {
  private:
    /// Separator of the file.
    char separator_;
    const std::size_t column_count_;
    std::size_t column_index_ = 0;

    void finalize() override;

  public:
    /**
     * @brief Construct a new CSV object.
     *
     * @param file_path
     * @param feature_shape A single positive dimension giving the number of columns.
     * @param separator Separator of the file. If `separator == '\t'`, the file would be a Tab-Separated Values (TSV).
     */
    CSV(std::filesystem::path&& file_path, const std::vector<std::size_t>& feature_shape, char separator = ',');
    void save(const double data[], std::size_t length) override;
    void save(const double datum) override;
};
} // namespace sbody
