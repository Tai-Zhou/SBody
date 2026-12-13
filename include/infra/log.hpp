/**
 * @file log.hpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2022-07-25
 *
 * @copyright Copyright (c) 2022
 *
 */

#pragma once

#include <concepts>
#include <cstdio>
#include <format>
#include <ios>
#include <print>
#include <string>
#include <utility>

// #include "Utility.hpp"

namespace sbody {
// A negative decimal count selects the default floating-point format.
template <typename T>
std::string formatScalar(const T &value, int decimals = -1) {
    if constexpr (std::floating_point<T>) {
        return decimals < 0 ? std::format("{}", value) : std::format("{:.{}f}", value, decimals);
    } else {
        return decimals < 0 ? value.str() : value.str(decimals, std::ios_base::fixed);
    }
}

enum class LogLevel {
    TRACE = -2,
    DEBUG = -1,
    INFO = 0,
    WARNING = 1,
    ERROR = 2,
    OFF = 3,
};

class Logger {
  protected:
    LogLevel log_level_;
    FILE *std_out_;
    FILE *std_err_;

  public:
    Logger(LogLevel log_level, FILE *std_out, FILE *std_err) : log_level_(log_level), std_out_(std_out), std_err_(std_err) {}
    template <typename... T>
    void print(std::format_string<T...> format, T &&...args) const {
        std::print(std_out_, format, std::forward<T>(args)...);
    }
    template <typename... T>
    void println(std::format_string<T...> format, T &&...args) const {
        std::println(std_out_, format, std::forward<T>(args)...);
    }
    template <typename... T>
    void trace(std::format_string<T...> format, T &&...args) const {
        if (log_level_ > LogLevel::TRACE || std_out_ == nullptr) {
            return;
        }
        const std::string message = std::format(format, std::forward<T>(args)...);
        std::println(std_err_, "\033[100m[TRACE]\033[0m {}", message);
    }
    template <typename... T>
    void debug(std::format_string<T...> format, T &&...args) const {
        if (log_level_ > LogLevel::DEBUG || std_out_ == nullptr) {
            return;
        }
        const std::string message = std::format(format, std::forward<T>(args)...);
        std::println(std_err_, "\033[102m[DEBUG]\033[0m {}", message);
    }
    template <typename... T>
    void info(std::format_string<T...> format, T &&...args) const {
        if (log_level_ > LogLevel::INFO || std_out_ == nullptr) {
            return;
        }
        const std::string message = std::format(format, std::forward<T>(args)...);
        std::println(std_err_, "\033[104m[INFO]\033[0m {}", message);
    }
    template <typename... T>
    void warning(std::format_string<T...> format, T &&...args) const {
        if (log_level_ > LogLevel::WARNING || std_err_ == nullptr) {
            return;
        }
        const std::string message = std::format(format, std::forward<T>(args)...);
        std::println(std_err_, "\033[103m[WARN]\033[0m {}", message);
    }
    template <typename... T>
    void error(std::format_string<T...> format, T &&...args) const {
        if (log_level_ > LogLevel::ERROR || std_err_ == nullptr) {
            return;
        }
        const std::string message = std::format(format, std::forward<T>(args)...);
        std::println(std_err_, "\033[101m[ERROR]\033[0m {}", message);
    }
};
} // namespace sbody
