// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Shared DELPHI RAWD blocklet header & hardware marker (0x5A5A / 0xA5A5)
// locator, matching the DELANA blocklet framing conventions across
// simana_v94d/src/car/{hadana,vdana,idana,odana,hpcana,emfana,mubana,
// mufana,musana,richall,stcana,satana}.car.

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace delphipp::detail {

struct RawBlockletSlice {
  std::span<const std::int32_t> payload{};
  bool has_hardware_marker = false;
  std::uint32_t header_id = 0;    // words[1]: crate / module / detector ID
  std::uint32_t format_word = 0;  // words[2]: 0x5A5A / 0xA5A5 / format / FEB ID
  std::uint32_t status_word = 0;  // words[3]: status / sub-WC / error word
};

[[nodiscard]] inline bool is_hardware_blocklet_marker(std::int32_t word) noexcept {
  const auto u = static_cast<std::uint32_t>(word);
  const std::uint32_t lo = u & 0xFFFFu;
  const std::uint32_t hi = (u >> 16) & 0xFFFFu;
  return lo == 0x5A5Au || lo == 0xA5A5u || hi == 0x5A5Au || hi == 0xA5A5u;
}

// Locate payload span inside a DELPHI RAWD blocklet or compact raw word stream:
// 1. 4-word RAWD header with 0x5A5A / 0xA5A5 marker in words[2] (low or high 16 bits).
// 2. Embedded sub-blocklet header where words[i] carries 0x5A5A / 0xA5A5 (words[i-2] = WC).
// 3. Standard / synthetic 4-word RAWD header (words[0] in [4, words.size()]).
// 4. Compact headerless hit word stream (returns full `words` span).
[[nodiscard]] inline RawBlockletSlice locate_blocklet_payload(
    std::span<const std::int32_t> words) noexcept {
  RawBlockletSlice out{};
  if (words.size() < 4) {
    return out;
  }

  auto make_marked_slice = [&](std::size_t base) noexcept -> RawBlockletSlice {
    const std::int32_t wc_i = words[base];
    if (wc_i < 4) {
      return {};
    }
    const auto wc = static_cast<std::size_t>(wc_i);
    if (wc == 4) {
      return RawBlockletSlice{
          .payload = {},
          .has_hardware_marker = true,
          .header_id = static_cast<std::uint32_t>(words[base + 1]),
          .format_word = static_cast<std::uint32_t>(words[base + 2]),
          .status_word = static_cast<std::uint32_t>(words[base + 3]),
      };
    }
    const std::size_t bound = std::min(words.size(), base + wc);
    const std::size_t avail = (bound > base + 4) ? (bound - (base + 4)) : 0u;
    std::size_t nraw = avail;
    if (base + wc <= words.size() && wc >= 5) {
      const std::int32_t tail = words[base + wc - 1];
      // DELPHI blocklets terminate with a trailing word count == wc (or 0 sentinel).
      if (tail == wc_i || tail == 0) {
        nraw = wc - 5;
      }
    }
    return RawBlockletSlice{
        .payload = words.subspan(base + 4, std::min(avail, nraw)),
        .has_hardware_marker = true,
        .header_id = static_cast<std::uint32_t>(words[base + 1]),
        .format_word = static_cast<std::uint32_t>(words[base + 2]),
        .status_word = static_cast<std::uint32_t>(words[base + 3]),
    };
  };

  // 1. Direct 4-word header with 0x5A5A / 0xA5A5 marker in words[2].
  if (is_hardware_blocklet_marker(words[2])) {
    return make_marked_slice(0);
  }

  // 2. Sub-blocklet offset scan for 0x5A5A / 0xA5A5 (matching had.cpp / ECDECD).
  const bool outer_zero_header =
      words[0] >= 4 && static_cast<std::size_t>(words[0]) <= words.size() && words[2] == 0;
  for (std::size_t i = 3; i < words.size(); ++i) {
    if (outer_zero_header && (i == 4 || i == 5)) {
      continue;
    }
    if (is_hardware_blocklet_marker(words[i])) {
      const std::size_t base = i - 2;
      if (words[base] >= 5) {
        const auto sub_wc = static_cast<std::size_t>(words[base]);
        if (base + sub_wc <= words.size()) {
          return make_marked_slice(base);
        }
      }
    }
  }

  // 3. Standard / synthetic 4-word RAWD header (words[0] = total length in [4, size]).
  if (words[0] >= 4 && static_cast<std::size_t>(words[0]) <= words.size()) {
    const auto wc = static_cast<std::size_t>(words[0]);
    std::size_t nraw = wc - 4;
    // If words[2] is a genuine non-zero format/FEB header and the final word
    // matches the DELPHI trailing word count IQ(LRAW+WC) == WC, exclude it.
    if (words[2] != 0 && wc >= 5 && words[wc - 1] == words[0]) {
      nraw = wc - 5;
    }
    return RawBlockletSlice{
        .payload = words.subspan(4, nraw),
        .has_hardware_marker = (words[2] != 0),
        .header_id = static_cast<std::uint32_t>(words[1]),
        .format_word = static_cast<std::uint32_t>(words[2]),
        .status_word = static_cast<std::uint32_t>(words[3]),
    };
  }

  // 4. Compact headerless raw payload stream.
  return RawBlockletSlice{
      .payload = words,
      .has_hardware_marker = false,
      .header_id = 0,
      .format_word = 0,
      .status_word = 0,
  };
}

}  // namespace delphipp::detail
