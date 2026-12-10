/**
 * @file csv.cpp
 * @author Tai Zhou
 * @brief
 * @version 0.1
 * @date 2026-03-04
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "file/csv.hpp"

#include <format>
#include <ios>
#include <stdexcept>
#include <string>
#include <utility>

using namespace std;

namespace sbody {
CSV::CSV(filesystem::path &&file_path, const vector<size_t> &feature_shape, char separator)
    : Writer(
          [&] {
              if (feature_shape.size() != 1 || feature_shape.front() == 0) {
                  throw invalid_argument("CSV feature shape must contain one positive column count");
              }
              return move(file_path);
          }(),
          "csv", ios::out),
      separator_(separator), column_count_(feature_shape.front()) {}

void CSV::save(const double data[], size_t length) {
    for (size_t i = 0; i < length; ++i) {
        save(data[i]);
    }
}
void CSV::save(const double datum) {
    const string datum_s = format("{}", datum);
    if (column_index_ != 0) {
        put(separator_);
    }
    write(datum_s.data(), datum_s.size());
    if (++column_index_ == column_count_) {
        put('\n');
        column_index_ = 0;
    }
}

void CSV::finalize() {
    if (column_index_ != 0) {
        throw ios_base::failure(format("incomplete CSV row: expected {} columns, got {}", column_count_, column_index_));
    }
}
} // namespace sbody
