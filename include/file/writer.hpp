/**
 * @file
 * @brief Output stream lifetime, temporary files and publication of completed results.
 */

#pragma once

#include <filesystem>
#include <fstream>

#include "infra/status.hpp"

namespace sbody {
/// Manage the lifetime and publication of an output stream.
class Writer {
  private:
    /// Path to the unpublished temporary file.
    std::filesystem::path path_;
    /// File buffer to the file
    std::ofstream file_buffer_;
    /// CONTINUE indicates that output is still open.
    StatusCode close_status_ = StatusCode::CONTINUE;

    void requireWritable() const;

  protected:
    /// Construct a writer with no backing file.
    Writer() = default;

    /**
     * @brief Construct a new Writer object
     *
     * @param file_path Output file path
     * @param extension File extension for the output format
     * @param mode Additional stream open mode
     * @throws std::invalid_argument If the filename is empty, `.` or `..`.
     * @throws std::filesystem::filesystem_error If the path cannot be resolved or its directory created.
     * @throws std::ios_base::failure If the temporary file cannot be opened.
     */
    Writer(std::filesystem::path &&file_path, const char *extension, std::ios::openmode mode);
    void seekP(std::streamoff offset, std::ios_base::seekdir dir = std::ios::beg);
    void put(char c);
    void write(const char *s, std::size_t n);
    /// Finish format-specific writes before closing the stream.
    virtual void finalize() {}

  public:
    /// Destroy the file object
    virtual ~Writer();
    /// Finish writing, close the stream and publish the file, returning an I/O status.
    int close();
    /// Discard unpublished output and release the stream.
    void discard() noexcept;
    /**
     * @brief Save the data.
     *
     * @param data Data to be saved
     * @param length Length of the data
     * @throws std::logic_error If a file-backed writer receives data after close or discard.
     * @throws std::length_error If the write exceeds the NumPy size limit.
     * @throws std::ios_base::failure If the stream write fails.
     */
    virtual void save(const double data[], std::size_t length) = 0;
    /**
     * @brief Save the data.
     *
     * @param datum Data to be saved
     * @throws std::logic_error If a file-backed writer receives data after close or discard.
     * @throws std::length_error If the write exceeds the NumPy size limit.
     * @throws std::ios_base::failure If the stream write fails.
     */
    virtual void save(const double datum) = 0;
};

class NullWriter final : public Writer {
  public:
    void save(const double[], std::size_t) override {}
    void save(double) override {}
};
} // namespace sbody
