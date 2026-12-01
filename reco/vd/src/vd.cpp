// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/reco/vd.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <tuple>

#include "delphipp/raw_blocklet_header.hpp"

namespace delphipp::reco::vd {

// Port of DELPHI VD raw-data blocklet decoding (simana_v94d/src/car/vdana.car:
// SUBROUTINE EVDECD, EVDCRD, EVDCD4, EVDCD5).
// Hardware 4-word RAWD header: words[0]=NDATA, words[1]=NSIMUL/NDETEC flags,
// words[2]=IDFEB (or 0x5A5A/0xA5A5 marker / 0 synthetic), words[3]=Sirocco
// descriptor (NWS[0..14], IZ[16], IDMOD[17..21], ILAY[22..23], IFIPER[24..31]).
std::vector<VdStripHit> unpack_raw_blocklet(std::span<const std::int32_t> words) {
  std::vector<VdStripHit> hits;
  const auto slice = delphipp::detail::locate_blocklet_payload(words);
  for (const std::int32_t word : slice.payload) {
    const auto u = static_cast<std::uint32_t>(word);
    const std::uint32_t adc = u & 0xFFu;
    if (adc == 0u) {
      continue;
    }
    const std::int32_t layer =
        std::clamp(static_cast<std::int32_t>((u >> 23) & 0x3u) % 3 + 1, 1, 3);
    const std::int32_t module =
        std::clamp(static_cast<std::int32_t>((u >> 18) & 0x1Fu) % 24 + 1, 1, 24);
    const std::int32_t strip =
        std::clamp(static_cast<std::int32_t>((u >> 8) & 0x3FFu), 0, 1023);
    hits.push_back(VdStripHit{
        .layer = layer,
        .module = module,
        .strip = strip,
        .pulse_height = static_cast<float>(adc),
        .noise = 2.0f,
        .is_z_side = ((u >> 25) & 1u) != 0u,
    });
  }
  return hits;
}

std::vector<VdCluster> find_clusters(std::span<const VdStripHit> strips,
                                     const VdConfig& cfg) {
  std::vector<VdStripHit> active;
  active.reserve(strips.size());
  for (const auto& s : strips) {
    if (s.noise > 0.0f && (s.pulse_height / s.noise) >= cfg.neighbor_sn_cut) {
      active.push_back(s);
    }
  }

  std::sort(active.begin(), active.end(), [](const VdStripHit& a, const VdStripHit& b) {
    return std::tie(a.layer, a.module, a.is_z_side, a.strip) <
           std::tie(b.layer, b.module, b.is_z_side, b.strip);
  });

  std::vector<VdCluster> clusters;
  std::size_t i = 0;
  while (i < active.size()) {
    std::size_t j = i + 1;
    while (j < active.size() &&
           active[j].layer == active[i].layer &&
           active[j].module == active[i].module &&
           active[j].is_z_side == active[i].is_z_side &&
           active[j].strip == active[j - 1].strip + 1) {
      ++j;
    }

    double sum_q = 0.0;
    double sum_qs = 0.0;
    double sum_n2 = 0.0;
    float max_sn = 0.0f;
    for (std::size_t k = i; k < j; ++k) {
      const float sn = active[k].pulse_height / active[k].noise;
      max_sn = std::max(max_sn, sn);
      sum_q += static_cast<double>(active[k].pulse_height);
      sum_qs += static_cast<double>(active[k].pulse_height) *
                static_cast<double>(active[k].strip);
      sum_n2 += static_cast<double>(active[k].noise) *
                static_cast<double>(active[k].noise);
    }

    if (max_sn >= cfg.seed_sn_cut && sum_q > 0.0) {
      const float centroid = static_cast<float>(sum_qs / sum_q);
      clusters.push_back(VdCluster{
          .layer = active[i].layer,
          .module = active[i].module,
          .is_z_side = active[i].is_z_side,
          .centroid_strip = centroid,
          .local_coord_cm = centroid * cfg.strip_pitch_cm,
          .total_charge = static_cast<float>(sum_q),
          .sn_ratio = static_cast<float>(sum_q / std::sqrt(sum_n2)),
          .width = static_cast<std::int32_t>(j - i),
      });
    }
    i = j;
  }

  return clusters;
}

std::vector<TanagraId> write_ter_banks(TanagraStore& store,
                                       std::span<const VdCluster> clusters) {
  std::vector<TanagraId> ids;
  ids.reserve(clusters.size());
  for (const auto& c : clusters) {
    const float r = (c.layer >= 1 && c.layer <= 3)
                        ? kLayerRadiiCm[static_cast<std::size_t>(c.layer - 1)]
                        : kLayerRadiiCm[0];
    ids.push_back(store.add_ter(TerBank{
        .detector_id = kDetectorId,
        .submod_id = c.layer * 100 + c.module,
        .descriptor = c.is_z_side ? 126 : 125,
        .fwords = {r, c.local_coord_cm, c.total_charge, c.sn_ratio},
    }));
  }
  return ids;
}

}  // namespace delphipp::reco::vd
