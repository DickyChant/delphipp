// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Pure C++20 CERNLIB ZEBRA FZ Exchange writer and sim raw-bank merger:
//   - merge_sim_raw_events(tracker_ev, calo_ev): merges tracker + calorimeter/
//     muon/RICH raw partition chains and legacy raw banks into one relocated
//     TOP -> RAW -> 18 PMB -> RAWD (+ STWR/EDRA/STRA) ParsedFzEvent.
//   - write_cernlib_fz_stream(out, events, phys_words): serializes ParsedFzEvent
//     records into a big-endian CERNLIB ZEBRA FZ Exchange stream (3840-word
//     physical blocks, 4-word 0x0123CDEF steering headers, 12345.0f logical
//     record pilots, IUHEAD(6)=run, IUHEAD(9)=event, and relocation segment
//     tables + ZEBRA bank links).

#pragma once

#include <cstddef>
#include <ostream>
#include <span>

#include "delphipp/io/fz_zebra_parser.hpp"

namespace delphipp::sim {

inline constexpr std::size_t kDefaultCernlibFzPhysWords = 3840;

// Merge tracker raw banks (from `digitize_trackers`) and calorimeter/muon/RICH
// raw banks (from `digitize_calo_muon_rich`) into a single relocated
// `TOP -> RAW -> 18 PMB -> RAWD` (+ `STWR`/`EDRA`/`STRA`) ParsedFzEvent.
[[nodiscard]] io::ParsedFzEvent merge_sim_raw_events(
    const io::ParsedFzEvent& tracker_ev,
    const io::ParsedFzEvent& calo_ev);

// Write `events` as big-endian CERNLIB ZEBRA FZ Exchange logical records
// (check word 12345.0f = 0x4640E400u, IUHEAD(6)=run, IUHEAD(9)=event,
// relocation table, and ZEBRA bank material) into `out`.
// Returns the number of bytes written.
std::size_t write_cernlib_fz_stream(
    std::ostream& out,
    std::span<const io::ParsedFzEvent> events,
    std::size_t phys_words = kDefaultCernlibFzPhysWords);

}  // namespace delphipp::sim
