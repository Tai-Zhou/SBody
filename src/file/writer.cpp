/**
 * @file writer.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "file/writer.hpp"

#include <cstdio>
#include <exception>
#include <format>
#include <fstream>
#include <print>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace sbody {
Writer::Writer(std::filesystem::path &&file_path, const char *extension, std::ios::openmode mode) {
    const auto filename = file_path.filename();
    if (filename.empty() || filename == "." || filename == "..") {
        throw std::invalid_argument(std::format("File: invalid output file name in '{}'", file_path.string()));
    }
    file_path = std::filesystem::absolute(file_path.replace_extension(extension));
    std::filesystem::create_directories(file_path.parent_path());
    file_path += ".tmp";
    file_buffer_.open(file_path, mode | std::ios::out | std::ios::trunc);
    if (!file_buffer_.is_open()) {
        throw std::ios_base::failure(std::format("File: failed to open temporary file '{}'", file_path.string()));
    }
    path_ = std::move(file_path);
    file_buffer_.exceptions(std::ios::failbit | std::ios::badbit);
}

Writer::~Writer() {
    if (close_status_ == StatusCode::CONTINUE && !path_.empty() && std::uncaught_exceptions() == 0) {
        try {
            std::println(stderr, "File: destroyed without close(); discarding '{}'", path_.string());
        } catch (...) {
            // Reporting is best effort in the destructor.
        }
    }
    discard();
}

void Writer::discard() noexcept {
    if (close_status_ != StatusCode::CONTINUE) {
        return;
    }
    close_status_ = StatusCode::FAILURE;
    if (path_.empty()) {
        return;
    }
    if (file_buffer_.is_open()) {
        try {
            file_buffer_.close();
        } catch (...) {
            // Attempt to remove the temporary file even if closing fails.
        }
    }
    try {
        std::filesystem::remove(path_);
    } catch (...) {
    }
}

int Writer::close() {
    if (close_status_ != StatusCode::CONTINUE) {
        return close_status_;
    }
    if (path_.empty()) {
        close_status_ = StatusCode::SUCCESS;
        return close_status_;
    }
    try {
        if (file_buffer_.fail()) {
            throw std::ios_base::failure("output stream has a previous error");
        }
        finalize();
        file_buffer_.close();
        auto destination = path_;
        destination.replace_extension();
        std::filesystem::rename(path_, destination);
        close_status_ = StatusCode::SUCCESS;
    } catch (const std::system_error& e) {
        try {
            std::println(stderr, "File: failed to publish output '{}': {}", path_.string(), e.what());
        } catch (...) {
            // Reporting must not replace the close status.
        }
        discard();
        close_status_ = StatusCode::INPUT_OUTPUT_ERROR;
    } catch (...) {
        discard();
        throw;
    }
    return close_status_;
}

void Writer::requireWritable() const {
    if (close_status_ != StatusCode::CONTINUE) {
        throw std::logic_error("File: cannot write after close or discard");
    }
}

void Writer::seekP(std::streamoff offset, std::ios_base::seekdir dir) {
    requireWritable();
    file_buffer_.seekp(offset, dir);
}
void Writer::put(char c) {
    requireWritable();
    file_buffer_.put(c);
}
void Writer::write(const char *s, std::size_t n) {
    requireWritable();
    if (!std::in_range<std::streamsize>(n)) {
        throw std::length_error("Writer: byte count exceeds the stream size limit");
    }
    file_buffer_.write(s, static_cast<std::streamsize>(n));
}
} // namespace sbody
