// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Optional native CERN ROOT TTree writer for DELPHI++ Short-DST events.
// Enabled at CMake configure time with -DDELPHIPP_WITH_ROOT=ON; otherwise
// compiles to a clean runtime stub pointing callers to CMake / uproot export.

#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "delphipp/dst/energy_flow.hpp"
#include "delphipp/dst/short_dst.hpp"
#include "delphipp/reco/v0_finder.hpp"

namespace delphipp::dst {

struct RootEventExtras {
  float thrust = 0.5f;
  float y_cut_3to2 = 0.0f;
  float p_event_btag = 1.0f;
  bool t1_accept = false;
  bool t2_accept = false;
  bool t3_accept = false;
  bool t4_accept = false;
  std::int32_t raw_blocklets = 0;
  std::int32_t zebra_banks = 0;
  std::vector<Jet> jets;
  std::vector<reco::tracking::V0Candidate> v0_candidates;
};

class RootTreeWriter {
 public:
  RootTreeWriter();
  ~RootTreeWriter();

  RootTreeWriter(const RootTreeWriter&) = delete;
  RootTreeWriter& operator=(const RootTreeWriter&) = delete;
  RootTreeWriter(RootTreeWriter&&) noexcept;
  RootTreeWriter& operator=(RootTreeWriter&&) noexcept;

  [[nodiscard]] static constexpr bool is_available() noexcept {
#ifdef DELPHIPP_WITH_ROOT
    return true;
#else
    return false;
#endif
  }

  bool open(const std::string& path, std::string* error_out = nullptr);
  bool write_event(const DstEvent& ev, const RootEventExtras& extras = {});
  bool close(std::string* error_out = nullptr);

  [[nodiscard]] bool is_open() const noexcept;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace delphipp::dst
