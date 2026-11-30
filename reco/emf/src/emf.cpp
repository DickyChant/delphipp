// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/reco/emf.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <queue>

#include "delphipp/raw_blocklet_header.hpp"

namespace delphipp::reco::emf {

// Port of DELPHI FEMC (EMF) raw blocklet decoding (simana_v94d/src/car/emfana.car:
// SUBROUTINE EEINP, EESTEE, EETDLI).
// Endcap blocklet header: NWBL/NEND word counts, IBLID (IDET=26[8..15], IDE[16..19]),
// ISTW status/marker word; bit 31 flags hardware check words ("1515"/OFB).
std::vector<EmfBlockHit> unpack_raw_blocklet(std::span<const std::int32_t> words,
                                             const EmfConfig& cfg) {
  std::vector<EmfBlockHit> blocks;
  const auto slice = delphipp::detail::locate_blocklet_payload(words);
  const float ph_scale =
      (std::isfinite(cfg.ph_per_gev_mc) && cfg.ph_per_gev_mc > 1.0f) ? cfg.ph_per_gev_mc : 1340.0f;
  const float min_e = std::isfinite(cfg.min_block_energy_gev) ? cfg.min_block_energy_gev : 0.05f;
  const float max_e = std::isfinite(cfg.max_cluster_energy_gev) ? cfg.max_cluster_energy_gev : 150.0f;

  for (const std::int32_t word : slice.payload) {
    const auto u = static_cast<std::uint32_t>(word);
    // Skip EEINP hardware OFB/"1515" check words (bit 31 set).
    if (slice.has_hardware_marker && ((u >> 31) & 1u) != 0u) {
      continue;
    }
    const std::uint32_t adc = u & 0xFFFu;
    if (adc == 0u) {
      continue;
    }
    const float energy_gev = static_cast<float>(adc) * 10.0f / ph_scale;
    if (energy_gev < min_e || energy_gev > max_e) {
      continue;
    }
    const std::int32_t ix =
        std::clamp(static_cast<std::int32_t>((u >> 12) & 0x3Fu) - 32, -32, 31);
    const std::int32_t iy =
        std::clamp(static_cast<std::int32_t>((u >> 18) & 0x3Fu) - 32, -32, 31);
    const std::int32_t endcap = ((u >> 24) & 1u) ? 2 : 1;
    blocks.push_back(EmfBlockHit{
        .endcap = endcap,
        .ix = ix,
        .iy = iy,
        .energy_gev = energy_gev,
        .x_cm = static_cast<float>(ix) * kBlockPitchCm,
        .y_cm = static_cast<float>(iy) * kBlockPitchCm,
        .z_cm = (endcap == 1) ? kNominalZCm : -kNominalZCm,
    });
  }
  return blocks;
}

std::vector<EmfCluster> find_clusters(std::span<const EmfBlockHit> blocks,
                                      const EmfConfig& cfg) {
  std::vector<std::size_t> active;
  active.reserve(blocks.size());
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    if (blocks[i].energy_gev >= cfg.min_block_energy_gev) {
      active.push_back(i);
    }
  }

  std::vector<bool> visited(active.size(), false);
  std::vector<EmfCluster> clusters;

  for (std::size_t i = 0; i < active.size(); ++i) {
    if (visited[i]) {
      continue;
    }
    visited[i] = true;
    std::queue<std::size_t> q;
    q.push(i);

    std::vector<std::size_t> comp;
    while (!q.empty()) {
      const std::size_t cur = q.front();
      q.pop();
      comp.push_back(active[cur]);
      const auto& bc = blocks[active[cur]];

      for (std::size_t j = 0; j < active.size(); ++j) {
        if (visited[j]) {
          continue;
        }
        const auto& bn = blocks[active[j]];
        if (bn.endcap == bc.endcap &&
            std::abs(bn.ix - bc.ix) <= 1 &&
            std::abs(bn.iy - bc.iy) <= 1) {
          visited[j] = true;
          q.push(j);
        }
      }
    }

    double sum_e = 0.0;
    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_z = 0.0;
    for (const std::size_t idx : comp) {
      const auto& b = blocks[idx];
      const double e = static_cast<double>(b.energy_gev);
      sum_e += e;
      sum_x += e * static_cast<double>(b.x_cm);
      sum_y += e * static_cast<double>(b.y_cm);
      sum_z += e * static_cast<double>(b.z_cm);
    }

    if (sum_e < static_cast<double>(cfg.min_cluster_energy_gev) ||
        sum_e > static_cast<double>(cfg.max_cluster_energy_gev)) {
      continue;
    }

    const double mean_x = sum_x / sum_e;
    const double mean_y = sum_y / sum_e;
    const double mean_z = sum_z / sum_e;

    double var_x = 0.0;
    double var_y = 0.0;
    for (const std::size_t idx : comp) {
      const auto& b = blocks[idx];
      const double w = static_cast<double>(b.energy_gev) / sum_e;
      const double dx = static_cast<double>(b.x_cm) - mean_x;
      const double dy = static_cast<double>(b.y_cm) - mean_y;
      var_x += w * dx * dx;
      var_y += w * dy * dy;
    }

    // Floor dispersion at single-block uniform variance (pitch / sqrt(12))
    const float min_sigma = kBlockPitchCm / std::sqrt(12.0f);
    clusters.push_back(EmfCluster{
        .endcap = blocks[comp[0]].endcap,
        .energy_gev = static_cast<float>(sum_e),
        .x_cm = static_cast<float>(mean_x),
        .y_cm = static_cast<float>(mean_y),
        .z_cm = static_cast<float>(mean_z),
        .sigma_x_cm = std::max(min_sigma, static_cast<float>(std::sqrt(var_x))),
        .sigma_y_cm = std::max(min_sigma, static_cast<float>(std::sqrt(var_y))),
        .num_blocks = static_cast<std::int32_t>(comp.size()),
    });
  }

  // Deterministic descending energy ordering
  std::sort(clusters.begin(), clusters.end(),
            [](const EmfCluster& a, const EmfCluster& b) {
              return a.energy_gev > b.energy_gev;
            });
  return clusters;
}

std::vector<TanagraId> write_ter_banks(TanagraStore& store,
                                       std::span<const EmfCluster> clusters) {
  std::vector<TanagraId> ids;
  ids.reserve(clusters.size());
  for (const auto& c : clusters) {
    ids.push_back(store.add_ter(TerBank{
        .detector_id = kDetectorId,
        .submod_id = c.endcap,
        .descriptor = 124,  // Cartesian (x, y, z) + energy
        .fwords = {c.x_cm, c.y_cm, c.z_cm, c.energy_gev,
                   c.sigma_x_cm, c.sigma_y_cm},
    }));
  }
  return ids;
}

}  // namespace delphipp::reco::emf
