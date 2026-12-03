// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <cstdlib>
#include <iostream>

namespace delphipp::test {

inline void require(bool cond, const char* expr, const char* file, int line) {
  if (!cond) {
    std::cerr << file << ':' << line << ": Check failed: " << expr << '\n';
    std::abort();
  }
}

}  // namespace delphipp::test

#define DELPHIPP_CHECK(expr) \
  ::delphipp::test::require(static_cast<bool>(expr), #expr, __FILE__, __LINE__)
