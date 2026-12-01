// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

#include "delphipp/reco/emf.hpp"
#include "delphipp/reco/hpc.hpp"
#include "delphipp/reco/id.hpp"
#include "delphipp/reco/mub.hpp"
#include "delphipp/reco/muf.hpp"
#include "delphipp/reco/mus.hpp"
#include "delphipp/reco/od.hpp"
#include "delphipp/reco/rich.hpp"
#include "delphipp/reco/sat.hpp"
#include "delphipp/reco/stc.hpp"
#include "delphipp/reco/vd.hpp"

namespace {

void check_cond(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "test_fastbus_bitfields FAILED at line " << line << ": " << expr << '\n';
    std::abort();
  }
}

#define CHECK(expr) check_cond(static_cast<bool>(expr), #expr, __LINE__)

std::vector<std::int32_t> make_compact_blocklet(std::int32_t det_id,
                                                const std::vector<std::int32_t>& hits) {
  std::vector<std::int32_t> out;
  out.reserve(4 + hits.size());
  out.push_back(static_cast<std::int32_t>(4 + hits.size()));
  out.push_back(static_cast<std::int32_t>(static_cast<std::uint32_t>(det_id) << 8));
  out.push_back(0);
  out.push_back(0);
  out.insert(out.end(), hits.begin(), hits.end());
  return out;
}

std::vector<std::int32_t> make_marked_blocklet(std::int32_t det_id,
                                               std::int32_t marker_word,
                                               const std::vector<std::int32_t>& hits,
                                               bool trailing_wc) {
  std::vector<std::int32_t> out;
  const std::int32_t total = static_cast<std::int32_t>((trailing_wc ? 5 : 4) + hits.size());
  out.reserve(static_cast<std::size_t>(total));
  out.push_back(total);
  out.push_back(static_cast<std::int32_t>(static_cast<std::uint32_t>(det_id) << 8));
  out.push_back(marker_word);
  out.push_back(1);  // status/sub-header word
  out.insert(out.end(), hits.begin(), hits.end());
  if (trailing_wc) {
    out.push_back(total);
  }
  return out;
}

std::vector<std::int32_t> make_nested_subblocklet(std::int32_t det_id,
                                                  std::int32_t marker_word,
                                                  const std::vector<std::int32_t>& hits) {
  const auto sub = make_marked_blocklet(det_id, marker_word, hits, true);
  std::vector<std::int32_t> outer;
  outer.reserve(4 + sub.size());
  outer.push_back(static_cast<std::int32_t>(4 + sub.size()));
  outer.push_back(static_cast<std::int32_t>(static_cast<std::uint32_t>(det_id) << 8));
  outer.push_back(0);
  outer.push_back(0);
  outer.insert(outer.end(), sub.begin(), sub.end());
  return outer;
}

}  // namespace

int main() {
  using namespace delphipp::reco;

  // 1. VD: compact header, 0x5A5A marked with trailing WC, nested 0xA5A5 sub-blocklet
  {
    const auto w1 = static_cast<std::int32_t>((1u << 25) | (1u << 23) | (4u << 18) | (120u << 8) | 64u);
    const auto w2 = static_cast<std::int32_t>((0u << 25) | (2u << 23) | (23u << 18) | (512u << 8) | 128u);
    for (const auto& blk : {
             make_compact_blocklet(vd::kDetectorId, {w1, w2}),
             make_marked_blocklet(vd::kDetectorId, 0x5A5A, {w1, w2}, true),
             make_marked_blocklet(vd::kDetectorId, static_cast<std::int32_t>(0xA5A50001u), {w1, w2}, false),
             make_nested_subblocklet(vd::kDetectorId, 0xA5A5, {w1, w2}),
         }) {
      const auto hits = vd::unpack_raw_blocklet(blk);
      CHECK(hits.size() == 2);
      CHECK(hits[0].layer == 2 && hits[0].module == 5 && hits[0].strip == 120 && hits[0].is_z_side);
      CHECK(std::fabs(hits[0].pulse_height - 64.0f) < 1e-4f);
      CHECK(hits[1].layer == 3 && hits[1].module == 24 && hits[1].strip == 512 && !hits[1].is_z_side);
    }
    CHECK(vd::unpack_raw_blocklet(std::vector<std::int32_t>{4, vd::kDetectorId << 8, 0, 0}).empty());
    CHECK(vd::unpack_raw_blocklet(std::vector<std::int32_t>{5, vd::kDetectorId << 8, 0x5A5A, 0, 5}).empty());
  }

  // 2. ID: compact + 0x5A5A marked + LTD MK marker word (bit 23) skipped
  {
    const auto w1 = static_cast<std::int32_t>((1u << 20) | (5u << 15) | (11u << 10) | 150u);
    const auto w2 = static_cast<std::int32_t>((0u << 20) | (23u << 15) | (0u << 10) | 50u);
    const auto ltd_mk = static_cast<std::int32_t>((1u << 23) | 42u);

    const auto c_hits = id::unpack_raw_blocklet(make_compact_blocklet(id::kDetectorId, {w1, w2}));
    CHECK(c_hits.size() == 2);
    CHECK(c_hits[0].sector == 6 && c_hits[0].wire == 12 && c_hits[0].lr_sign == -1);
    CHECK(std::fabs(c_hits[0].drift_time_ns - 300.0f) < 1e-4f);
    CHECK(c_hits[1].sector == 24 && c_hits[1].wire == 1 && c_hits[1].lr_sign == +1);

    const auto m_hits = id::unpack_raw_blocklet(
        make_marked_blocklet(id::kDetectorId, 0x5A5A, {w1, w2, ltd_mk}, true));
    CHECK(m_hits.size() == 2);
    const auto n_hits = id::unpack_raw_blocklet(
        make_nested_subblocklet(id::kDetectorId, 0xA5A5, {w1, w2, ltd_mk}));
    CHECK(n_hits.size() == 2);
  }

  // 3. OD: compact + 0x5A5A / 0xA5A5 marked + headerless compact stream
  {
    const auto w1 = static_cast<std::int32_t>((7u << 19) | (3u << 16) | (24u << 8) | 16u);
    for (const auto& blk : {
             make_compact_blocklet(od::kDetectorId, {w1}),
             make_marked_blocklet(od::kDetectorId, 0x5A5A, {w1}, true),
             make_nested_subblocklet(od::kDetectorId, 0xA5A5, {w1}),
             std::vector<std::int32_t>{w1, w1, w1, w1},
         }) {
      const auto hits = od::unpack_raw_blocklet(blk);
      CHECK(!hits.empty());
      CHECK(hits[0].plank == 8 && hits[0].layer == 4 && hits[0].has_z_timing);
      CHECK(std::fabs(hits[0].t_end_a_ns - 8.0f) < 1e-4f);
      CHECK(std::fabs(hits[0].t_end_c_ns - 12.0f) < 1e-4f);
      CHECK(std::isfinite(hits[0].r_phi_cm));
    }
  }

  // 4. HPC: compact + 0x5A5A marked + NaN config safety
  {
    const auto w1 = static_cast<std::int32_t>((30u << 21) | (4u << 17) | (100u << 8) | 40u);
    for (const auto& blk : {
             make_compact_blocklet(hpc::kDetectorId, {w1}),
             make_marked_blocklet(hpc::kDetectorId, 0x5A5A, {w1}, true),
             make_nested_subblocklet(hpc::kDetectorId, static_cast<std::int32_t>(0x5A5A0000u), {w1}),
         }) {
      const auto hits = hpc::unpack_raw_blocklet(blk);
      CHECK(hits.size() == 1);
      CHECK(hits[0].module == 31 && hits[0].layer == 5);
      CHECK(std::fabs(hits[0].energy_gev - 1.0f) < 1e-4f);
      CHECK(hits[0].z_cm >= -250.0f && hits[0].z_cm <= 250.0f);
    }
    hpc::HpcConfig bad_cfg{};
    bad_cfg.drift_velocity_cm_per_us = std::numeric_limits<float>::quiet_NaN();
    const auto safe_hits = hpc::unpack_raw_blocklet(make_compact_blocklet(hpc::kDetectorId, {w1}), bad_cfg);
    CHECK(safe_hits.size() == 1 && std::isfinite(safe_hits[0].z_cm));
  }

  // 5. EMF: compact + 0x5A5A marked + bit-31 OFB/"1515" check word skipped
  {
    const auto w1 = static_cast<std::int32_t>((1u << 24) | (42u << 18) | (22u << 12) | 134u);
    const auto check_word = static_cast<std::int32_t>((1u << 31) | 200u);
    const auto c_hits = emf::unpack_raw_blocklet(make_compact_blocklet(emf::kDetectorId, {w1}));
    CHECK(c_hits.size() == 1);
    CHECK(c_hits[0].endcap == 2 && c_hits[0].ix == -10 && c_hits[0].iy == 10);
    CHECK(std::fabs(c_hits[0].energy_gev - 1.0f) < 1e-4f);

    const auto m_hits = emf::unpack_raw_blocklet(
        make_marked_blocklet(emf::kDetectorId, 0xA5A5, {w1, check_word}, true));
    CHECK(m_hits.size() == 1);
    CHECK(m_hits[0].endcap == 2 && m_hits[0].ix == -10 && m_hits[0].iy == 10);
  }

  // 6. MUB: compact + 0x5A5A marked (including sector=3 where bit 23 is set!)
  {
    const auto w1 = static_cast<std::int32_t>((2u << 22) | (3u << 19) | (1u << 16) | 40u);
    for (const auto& blk : {
             make_compact_blocklet(mub::kDetectorId, {w1}),
             make_marked_blocklet(mub::kDetectorId, 0x5A5A, {w1}, true),
             make_nested_subblocklet(mub::kDetectorId, 0xA5A5, {w1}),
         }) {
      const auto hits = mub::unpack_raw_blocklet(blk);
      CHECK(hits.size() == 1);
      CHECK(hits[0].sector == 3 && hits[0].layer == 4 && hits[0].pos == 2);
      CHECK(std::fabs(hits[0].time_ns - 320.0f) < 1e-4f);
      CHECK(std::isfinite(hits[0].phi_rad));
    }
  }

  // 7. MUF: compact + 0x5A5A marked + LTD marker word skipped
  {
    const auto w1 = static_cast<std::int32_t>((1u << 19) | (10u << 14) | (5u << 10) | 75u);
    const auto ltd_mk = static_cast<std::int32_t>((1u << 23) | 25u);
    const auto c_trips = muf::unpack_raw_blocklet(make_compact_blocklet(muf::kDetectorId, {w1}));
    CHECK(c_trips.size() == 1);
    CHECK(c_trips[0].quadrant == 6 && c_trips[0].chamber == 11 && c_trips[0].layer == 2);
    CHECK(std::fabs(c_trips[0].ta_ns - 150.0f) < 1e-4f);

    const auto m_trips = muf::unpack_raw_blocklet(
        make_marked_blocklet(muf::kDetectorId, 0x5A5A, {w1, ltd_mk}, true));
    CHECK(m_trips.size() == 1);
    CHECK(m_trips[0].quadrant == 6 && m_trips[0].chamber == 11 && m_trips[0].layer == 2);
  }

  // 8. MUS: compact + 0xA5A5 marked + EDDECO 0xFFFF empty-byte sentinel skipped
  {
    const auto w1 = static_cast<std::int32_t>((3u << 16) | (2u << 14) | (15u << 8) | 80u);
    const auto sentinel = static_cast<std::int32_t>(0x0000FFFFu);
    for (const auto& blk : {
             make_compact_blocklet(mus::kDetectorId, {w1, sentinel}),
             make_marked_blocklet(mus::kDetectorId, 0xA5A5, {w1, sentinel}, true),
             make_nested_subblocklet(mus::kDetectorId, 0x5A5A, {w1, sentinel}),
         }) {
      const auto hits = mus::unpack_raw_blocklet(blk);
      CHECK(hits.size() == 1);
      CHECK(hits[0].det == 4 && hits[0].layer == 3 && hits[0].element == 16);
      CHECK(std::fabs(hits[0].amplitude - 80.0f) < 1e-4f);
    }
  }

  // 9. RICH (BRICH & FRICH): compact + 0x5A5A / 0xA5A5 marked
  {
    const auto wb = static_cast<std::int32_t>((148u << 16) | (7u << 10) | 300u);
    const auto wf = static_cast<std::int32_t>((1u << 15) | (12u << 10) | 200u);
    const auto br_hits = rich::unpack_raw_blocklet(
        make_marked_blocklet(rich::kDetectorIdBrich, 0x5A5A, {wb}, true),
        rich::kDetectorIdBrich);
    CHECK(br_hits.size() == 1);
    CHECK(br_hits[0].detector_id == rich::kDetectorIdBrich);
    CHECK(br_hits[0].sector == 8);
    CHECK(std::fabs(br_hits[0].theta_c_rad - 0.320f) < 1e-4f);
    CHECK(std::fabs(br_hits[0].z_cm - 20.0f) < 1e-4f);

    const auto fr_hits = rich::unpack_raw_blocklet(
        make_nested_subblocklet(rich::kDetectorIdFrich, 0xA5A5, {wf}),
        rich::kDetectorIdFrich);
    CHECK(fr_hits.size() == 1);
    CHECK(fr_hits[0].detector_id == rich::kDetectorIdFrich);
    CHECK(fr_hits[0].sector == 13);
    CHECK(std::fabs(fr_hits[0].theta_c_rad - 0.220f) < 1e-4f);
    CHECK(std::fabs(fr_hits[0].z_cm - (-185.0f)) < 1e-4f);
  }

  // 10. STC: compact + 0x5A5A / 0xA5A5 marked
  {
    const auto w1 = static_cast<std::int32_t>((1u << 20) | (9u << 16) | (4u << 12) | 200u);
    for (const auto& blk : {
             make_compact_blocklet(stc::kDetectorId, {w1}),
             make_marked_blocklet(stc::kDetectorId, 0x5A5A, {w1}, true),
             make_nested_subblocklet(stc::kDetectorId, 0xA5A5, {w1}),
         }) {
      const auto towers = stc::unpack_raw_blocklet(blk);
      CHECK(towers.size() == 1);
      CHECK(towers[0].arm == 2 && towers[0].sector == 10 && towers[0].ring == 5);
      CHECK(std::fabs(towers[0].energy_gev - 10.0f) < 1e-4f);
      CHECK(std::fabs(towers[0].z_cm - (-stc::kNominalZCm)) < 1e-4f);
    }
  }

  // 11. SAT: compact + 0x5A5A / 0xA5A5 marked
  {
    const auto w1 = static_cast<std::int32_t>((0u << 20) | (17u << 15) | (5u << 12) | 400u);
    for (const auto& blk : {
             make_compact_blocklet(sat::kDetectorIdSat, {w1}),
             make_marked_blocklet(sat::kDetectorIdSat, 0xA5A5, {w1}, true),
             make_nested_subblocklet(sat::kDetectorIdSat, 0x5A5A, {w1}),
         }) {
      const auto hits = sat::unpack_raw_blocklet(blk);
      CHECK(hits.size() == 1);
      CHECK(hits[0].arm == 1 && hits[0].sector == 18 && hits[0].ring == 6);
      CHECK(std::fabs(hits[0].energy_gev - 20.0f) < 1e-4f);
      CHECK(std::fabs(hits[0].z_cm - 232.0f) < 1e-4f);
    }
  }

  // 12. Exhaustive bounds check on all-1s bitpattern across all 11 detectors
  {
    const auto ones = static_cast<std::int32_t>(0x7FFFu | (0xFFu << 16));
    const auto vd_h = vd::unpack_raw_blocklet(make_compact_blocklet(vd::kDetectorId, {ones}));
    CHECK(vd_h.size() == 1 && vd_h[0].layer >= 1 && vd_h[0].layer <= 3 &&
          vd_h[0].module >= 1 && vd_h[0].module <= 24);
    const auto id_h = id::unpack_raw_blocklet(make_compact_blocklet(id::kDetectorId, {ones}));
    CHECK(id_h.size() == 1 && id_h[0].sector >= 1 && id_h[0].sector <= 24 &&
          id_h[0].wire >= 1 && id_h[0].wire <= 24);
    const auto od_h = od::unpack_raw_blocklet(make_compact_blocklet(od::kDetectorId, {ones}));
    CHECK(od_h.size() == 1 && od_h[0].plank >= 1 && od_h[0].plank <= 24 &&
          od_h[0].layer >= 1 && od_h[0].layer <= 5);
    const auto hpc_h = hpc::unpack_raw_blocklet(make_compact_blocklet(hpc::kDetectorId, {ones}));
    CHECK(hpc_h.size() == 1 && hpc_h[0].module >= 1 && hpc_h[0].module <= 144 &&
          hpc_h[0].layer >= 1 && hpc_h[0].layer <= 9);
    const auto emf_h = emf::unpack_raw_blocklet(make_compact_blocklet(emf::kDetectorId, {ones}));
    CHECK(emf_h.size() == 1 && emf_h[0].ix >= -32 && emf_h[0].ix <= 31 &&
          emf_h[0].iy >= -32 && emf_h[0].iy <= 31);
    const auto mub_h = mub::unpack_raw_blocklet(make_compact_blocklet(mub::kDetectorId, {ones}));
    CHECK(mub_h.size() == 1 && mub_h[0].sector >= 1 && mub_h[0].sector <= 48 &&
          mub_h[0].layer >= 1 && mub_h[0].layer <= 7 && mub_h[0].pos >= 1 && mub_h[0].pos <= 3);
    const auto muf_h = muf::unpack_raw_blocklet(make_compact_blocklet(muf::kDetectorId, {ones}));
    CHECK(muf_h.size() == 1 && muf_h[0].quadrant >= 1 && muf_h[0].quadrant <= 16 &&
          muf_h[0].chamber >= 1 && muf_h[0].chamber <= 22 &&
          (muf_h[0].layer == 1 || muf_h[0].layer == 2));
    const auto mus_h = mus::unpack_raw_blocklet(make_compact_blocklet(mus::kDetectorId, {ones}));
    CHECK(mus_h.size() == 1 && mus_h[0].det >= 1 && mus_h[0].det <= 16 &&
          mus_h[0].layer >= 1 && mus_h[0].layer <= 4 &&
          mus_h[0].element >= 1 && mus_h[0].element <= 64);
    const auto rich_h = rich::unpack_raw_blocklet(make_compact_blocklet(rich::kDetectorIdBrich, {ones}));
    CHECK(rich_h.size() == 1 && rich_h[0].sector >= 1 && rich_h[0].sector <= 24 &&
          rich_h[0].theta_c_rad >= 0.02f && rich_h[0].theta_c_rad <= 0.66f);
    const auto stc_h = stc::unpack_raw_blocklet(make_compact_blocklet(stc::kDetectorId, {ones}));
    CHECK(stc_h.size() == 1 && (stc_h[0].arm == 1 || stc_h[0].arm == 2) &&
          stc_h[0].ring >= 1 && stc_h[0].ring <= 10 &&
          stc_h[0].sector >= 1 && stc_h[0].sector <= 16);
    const auto sat_h = sat::unpack_raw_blocklet(make_compact_blocklet(sat::kDetectorIdSat, {ones}));
    CHECK(sat_h.size() == 1 && (sat_h[0].arm == 1 || sat_h[0].arm == 2) &&
          sat_h[0].ring >= 1 && sat_h[0].ring <= 8 &&
          sat_h[0].sector >= 1 && sat_h[0].sector <= 24);
  }

  std::cout << "test_fastbus_bitfields: PASS\n";
  return 0;
}
