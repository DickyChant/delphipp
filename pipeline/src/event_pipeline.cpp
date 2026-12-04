// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/pipeline/event_pipeline.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <optional>
#include <span>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "delphipp/helix.hpp"
#include "delphipp/io/raw_blocklet.hpp"
#include "delphipp/reco/ambiguity_solver.hpp"
#include "delphipp/reco/calibration/calo_muon_fixers.hpp"
#include "delphipp/reco/emf.hpp"
#include "delphipp/reco/fwd_chambers.hpp"
#include "delphipp/reco/had.hpp"
#include "delphipp/reco/hof.hpp"
#include "delphipp/reco/hpc.hpp"
#include "delphipp/reco/id.hpp"
#include "delphipp/reco/kalman_fitter.hpp"
#include "delphipp/reco/mub.hpp"
#include "delphipp/reco/muf.hpp"
#include "delphipp/reco/mus.hpp"
#include "delphipp/reco/od.hpp"
#include "delphipp/reco/pid/electron_id.hpp"
#include "delphipp/reco/pid/hadron_id.hpp"
#include "delphipp/reco/pid/muon_id.hpp"
#include "delphipp/reco/rich.hpp"
#include "delphipp/reco/sat.hpp"
#include "delphipp/reco/stc.hpp"
#include "delphipp/reco/stw.hpp"
#include "delphipp/reco/tof.hpp"
#include "delphipp/reco/tpc.hpp"
#include "delphipp/reco/vd.hpp"
#include "delphipp/reco/vertex_fitter.hpp"
#include "delphipp/zebra_store.hpp"

namespace delphipp::pipeline {

namespace {

constexpr float kPi = std::numbers::pi_v<float>;
constexpr float kTwoPi = 2.0f * kPi;

float wrap_dphi(float a, float b) noexcept {
  if (!std::isfinite(a) || !std::isfinite(b)) {
    return 0.0f;
  }
  float d = a - b;
  while (d > kPi) d -= kTwoPi;
  while (d < -kPi) d += kTwoPi;
  return d;
}

float norm_phi(float phi) noexcept {
  if (!std::isfinite(phi)) {
    return 0.0f;
  }
  while (phi < 0.0f) phi += kTwoPi;
  while (phi >= kTwoPi) phi -= kTwoPi;
  return phi;
}

struct RawTrackHit {
  reco::tracking::CylinderMeasurement meas{};
  std::int32_t ter_id = -1;
  float dedx_sample = 0.0f;
  bool is_vd = false;
  bool is_tpc = false;
};

struct RawCaloCluster {
  Vec3 xyz_cm{};
  float phi_rad = 0.0f;
  float theta_rad = 1.5707963f;
  float energy_gev = 0.0f;
  bool is_ecal = true;
  bool is_hpc = false;
  std::int32_t owner_track_id = -1;
  float match_score = 0.0f;
  std::array<float, 9> hpc_layer_energy_gev{};
};

struct RawMuonHit {
  float phi_rad = 0.0f;
  float z_cm = 0.0f;
  reco::pid::MuonDetector detector = reco::pid::MuonDetector::None;
  std::int32_t layer = 1;
};

struct RawRichMeasurement {
  std::int32_t detector_id = reco::rich::kDetectorIdBrich;
  float phi_rad = 0.0f;
  float theta_c_rad = 0.0f;
  std::int32_t num_photons = 0;
};

reco::muf::MufCalibration make_default_muf_calib() noexcept {
  reco::muf::MufCalibration cal{};
  cal.vanode_cm_per_ns = 25.0f;
  cal.wire_pitch_cm = 18.0f;
  for (std::size_t q = 0; q < reco::muf::kNumQuadrants; ++q) {
    const float angle = static_cast<float>(q % 4) * (0.5f * kPi);
    cal.qgeom[q][2] = 60.0f * std::cos(angle);
    cal.qgeom[q][3] = 60.0f * std::sin(angle);
    cal.svdrif[q] = {0.005f, 0.005f};
    cal.sx0par[q] = {0.5f, 0.5f};
  }
  return cal;
}

reco::mus::MusGeometry make_default_mus_geom() noexcept {
  reco::mus::MusGeometry geom{};
  for (std::size_t d = 0; d < reco::mus::kNumDetectors; ++d) {
    const float phi = (static_cast<float>(d % 8) + 0.5f) * (kTwoPi / 8.0f);
    const float z_off = (d < 8) ? 180.0f : -180.0f;
    for (std::size_t l = 0; l < reco::mus::kNumLayers; ++l) {
      geom.origin_ts1[d][l] = {-100.0f, -100.0f, 0.0f};
      geom.pitch_ts1[d][l] = {5.0f, 5.0f};
    }
    for (std::size_t p = 0; p < 2; ++p) {
      geom.local_to_delphi[d][p] = {
          470.0f * std::cos(phi), 470.0f * std::sin(phi), z_off,
          1.0f, 0.0f, 0.0f,
          0.0f, 1.0f, 0.0f,
          0.0f, 0.0f, 1.0f,
      };
    }
  }
  return geom;
}

PerigeeTrack track_from_p3_charge(float px,
                                  float py,
                                  float pz,
                                  std::int32_t charge,
                                  float bz,
                                  float eps = 0.0f,
                                  float z0 = 0.0f) {
  const float pt = std::hypot(px, py);
  const float p = std::hypot(pt, pz);
  const float theta =
      (p > 1e-6f) ? std::acos(std::clamp(pz / p, -1.0f, 1.0f)) : 1.5707963f;
  const float phi0 = std::atan2(py, px);
  const float signed_q = (charge == 0) ? 1.0f : static_cast<float>(charge);
  const float inv_r = (pt > 1e-5f) ? (signed_q * bz / pt) : 0.0f;
  return PerigeeTrack{
      .eps = eps,
      .z0 = z0,
      .theta = theta,
      .phi0 = phi0,
      .inv_r = inv_r,
  };
}

struct PartitionSpec {
  std::int32_t raw_link_idx;  // 1-based LQ(LRAW - il), per delsim36.car:23986
  const char* pmb_bank;
  const char* short_name;
  std::int32_t detector_id;
};

constexpr std::array<PartitionSpec, 18> kDelsimPartitions = {{
    {5,  "RCP ", "CP",   0},
    {6,  "RVD ", "VD",   3},
    {7,  "RID ", "ID",   4},
    {8,  "RTPC", "TPC",  5},
    {9,  "RRIB", "RIB",  17},
    {10, "ROD ", "OD",   8},
    {11, "RHPC", "HPC",  9},
    {12, "RTOF", "TOF",  11},
    {13, "RHAC", "HAC",  13},
    {14, "RMUB", "MUB",  14},
    {15, "RFCA", "FCA",  20},
    {16, "RRIF", "RIF",  17},
    {17, "RSAT", "SAT",  16},
    {18, "RFCB", "FCB",  25},
    {19, "REMF", "EMF",  15},
    {20, "RHOF", "HOF",  29},
    {21, "RMUF", "MUF",  26},
    {22, "RLUM", "LUM",  21},
}};

constexpr std::array<const char*, 18> kLegacyRawBankIds = {
    "EGRA", "EQRA", "EDRA", "EMRA", "EFRA", "RAW ",
    "VDRA", "IDRA", "TPRA", "ODRA", "HPRA", "HARA",
    "FCRA", "RIRA", "SARA", "STRA", "TORA", "MURA",
};

}  // namespace

std::string detector_name(std::int32_t detector_id) {
  switch (detector_id) {
    case 3:  return "VD";
    case 4:  return "ID";
    case 5:  return "TPC";
    case 8:  return "OD";
    case 9:  return "HPC";
    case 11: return "TOF";
    case 13: return "HAC";
    case 14: return "MUB";
    case 15: return "EMF";
    case 16: return "SAT";
    case 17: return "RICH";
    case 20: return "FCA";
    case 21: return "STC";
    case 25: return "FCB";
    case 26: return "MUF";
    case 29: return "HOF";
    case 30: return "MUS";
    case 31: return "STW";
    default: return "DET" + std::to_string(detector_id);
  }
}

EventReconstructionPipeline::EventReconstructionPipeline(
    const MagneticField& bfield, float abst0_val) noexcept
    : bfield_(bfield), abst0_val_(abst0_val) {}

EventRecoOutput EventReconstructionPipeline::reconstruct_event(
    const io::ParsedFzEvent& ev,
    std::int32_t fallback_run,
    std::int32_t fallback_evt) const {
  EventRecoOutput out;
  out.run = (ev.run_number != 0) ? ev.run_number : fallback_run;
  out.event = ev.has_header_event_number
                  ? ev.event_number
                  : ((ev.event_number > 0) ? ev.event_number : fallback_evt);
  out.top_bank = ev.top_bank;
  out.zebra_banks = ev.banks.size();

  const auto b0 = bfield_.evaluate({0.0f, 0.0f, 0.0f});

  std::size_t zstore_words = 1024;
  for (const auto& b : ev.banks) {
    zstore_words += static_cast<std::size_t>(
        std::max<std::int32_t>(b.nl, 0) + std::max<std::int32_t>(b.nd, 0) + 32);
  }
  zstore_words = std::max<std::size_t>(zstore_words, 65536);
  OwnedZebraStore zstore(zstore_words);
  auto zview = zstore.view();
  const auto bank_heads = ev.populate_zebra_store(zview);

  std::vector<dst::NeutralInput> neutrals;
  std::vector<RawTrackHit> raw_track_hits;
  std::vector<RawCaloCluster> raw_calo_clusters;
  std::vector<RawMuonHit> raw_muon_hits;
  std::vector<RawRichMeasurement> raw_rich_hits;
  bool is_bhabha = false;
  std::unordered_set<std::int32_t> processed_rawd_links;

  reco::trigger::TriggerDetectorInput trig_in{};
  std::vector<float> tof_phis;
  std::vector<float> hpc_phis;
  std::vector<float> mub_phis;
  bool fca_fw = false;
  bool fca_bw = false;
  bool fcb_fw = false;
  bool fcb_bw = false;
  bool sat_arm1 = false;
  bool sat_arm2 = false;

  reco::hof::HofCalibration hof_calib{};
  reco::hof::HofStats hof_stats{};
  hof_stats.begin_event();
  const std::int32_t eqra_head = bank_heads.contains("EQRA") ? bank_heads.at("EQRA") : 0;

  reco::tpc::TpcCalibration tpc_calib{};
  if (abst0_val_ > 0.0f) {
    tpc_calib.abst0_bins = abst0_val_;
  }
  const auto muf_calib = make_default_muf_calib();
  const auto mus_geom = make_default_mus_geom();

  auto push_calo_xyz = [&](const Vec3& xyz,
                           float energy_gev,
                           bool is_ecal,
                           bool is_hpc = false,
                           const std::array<float, 9>& hpc_layers = {}) {
    if (!std::isfinite(xyz[0]) || !std::isfinite(xyz[1]) || !std::isfinite(xyz[2]) ||
        !std::isfinite(energy_gev) || energy_gev <= 0.0f) {
      return;
    }
    const float r = std::sqrt(xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2]);
    if (!std::isfinite(r) || r <= 1e-3f) {
      return;
    }
    raw_calo_clusters.push_back(RawCaloCluster{
        .xyz_cm = xyz,
        .phi_rad = norm_phi(std::atan2(xyz[1], xyz[0])),
        .theta_rad = std::acos(std::clamp(xyz[2] / r, -1.0f, 1.0f)),
        .energy_gev = energy_gev,
        .is_ecal = is_ecal,
        .is_hpc = is_hpc,
        .owner_track_id = -1,
        .match_score = 0.0f,
        .hpc_layer_energy_gev = hpc_layers,
    });
  };

  auto decode_partition_blocklet = [&](const std::string& pname,
                                       std::span<const std::int32_t> data) {
    if (pname == "VD") {
      const auto strips = reco::vd::unpack_raw_blocklet(data);
      const auto clusters = reco::vd::find_clusters(strips);
      const auto ter_ids = reco::vd::write_ter_banks(out.tanagra, clusters);
      for (std::size_t k = 0; k < clusters.size(); ++k) {
        const auto& c = clusters[k];
        const float r_cm = (c.layer >= 1 && c.layer <= 3)
                               ? reco::vd::kLayerRadiiCm[static_cast<std::size_t>(c.layer - 1)]
                               : reco::vd::kLayerRadiiCm[0];
        const float mod_phi = (static_cast<float>(c.module - 1) + 0.5f) * (kTwoPi / 24.0f);
        const float phi_rad = c.is_z_side ? mod_phi : norm_phi(mod_phi + c.local_coord_cm / r_cm);
        raw_track_hits.push_back(RawTrackHit{
            .meas = {
                .r_cm = r_cm,
                .phi_rad = phi_rad,
                .z_cm = c.is_z_side ? c.local_coord_cm : 0.0f,
                .sigma_rphi_cm = 0.002f,
                .sigma_z_cm = 0.005f,
                .has_z = c.is_z_side,
                .material_x0 = 0.004f,
            },
            .ter_id = static_cast<std::int32_t>(ter_ids[k]),
            .is_vd = true,
        });
      }
    } else if (pname == "ID") {
      const auto hits = reco::id::unpack_raw_blocklet(data);
      trig_in.id_hits += static_cast<std::int32_t>(hits.size());
      const auto segs = reco::id::reconstruct_segments(hits);
      const auto ter_ids = reco::id::write_ter_banks(out.tanagra, segs);
      for (std::size_t k = 0; k < segs.size(); ++k) {
        const auto& s = segs[k];
        raw_track_hits.push_back(RawTrackHit{
            .meas = {
                .r_cm = s.r_ref_cm,
                .phi_rad = norm_phi(s.phi_rad),
                .z_cm = 0.0f,
                .sigma_rphi_cm = 0.015f,
                .sigma_z_cm = 2.0f,
                .has_z = false,
                .material_x0 = 0.01f,
            },
            .ter_id = static_cast<std::int32_t>(ter_ids[k]),
        });
      }
    } else if (pname == "TPC") {
      const auto pad_hits = reco::tpc::unpack_raw_blocklet(data, tpc_calib);
      const auto pts = reco::tpc::reconstruct_space_points(pad_hits, tpc_calib);
      const auto ter_ids = reco::tpc::write_ter_banks(out.tanagra, pts);
      for (std::size_t k = 0; k < pts.size(); ++k) {
        const auto& p = pts[k];
        if (p.r_cm <= 1.0f) continue;
        raw_track_hits.push_back(RawTrackHit{
            .meas = {
                .r_cm = p.r_cm,
                .phi_rad = norm_phi(p.r_phi_cm / p.r_cm),
                .z_cm = p.z_cm,
                .sigma_rphi_cm = 0.025f,
                .sigma_z_cm = 0.09f,
                .has_z = true,
                .material_x0 = 0.003f,
            },
            .ter_id = static_cast<std::int32_t>(ter_ids[k]),
            .dedx_sample = p.charge * 0.025f,
            .is_tpc = true,
        });
      }
    } else if (pname == "OD") {
      const auto tubes = reco::od::unpack_raw_blocklet(data);
      trig_in.od_hits += static_cast<std::int32_t>(tubes.size());
      const auto elems = reco::od::reconstruct_planks(tubes);
      const auto ter_ids = reco::od::write_ter_banks(out.tanagra, elems);
      for (std::size_t k = 0; k < elems.size(); ++k) {
        const auto& e = elems[k];
        if (e.r_cm <= 1.0f) continue;
        raw_track_hits.push_back(RawTrackHit{
            .meas = {
                .r_cm = e.r_cm,
                .phi_rad = norm_phi(e.r_phi_cm / e.r_cm),
                .z_cm = e.z_cm,
                .sigma_rphi_cm = 0.015f,
                .sigma_z_cm = 3.5f,
                .has_z = true,
                .material_x0 = 0.015f,
            },
            .ter_id = static_cast<std::int32_t>(ter_ids[k]),
        });
      }
    } else if (pname == "FCA" || pname == "FCB") {
      const std::int32_t fdet = (pname == "FCB") ? reco::fwd::kDetectorIdFcb
                                               : reco::fwd::kDetectorIdFca;
      const auto wires = reco::fwd::unpack_raw_blocklet(data, fdet);
      for (std::int32_t endcap = 1; endcap <= 2; ++endcap) {
        std::vector<reco::fwd::ForwardWireHit> sub;
        for (const auto& w : wires) {
          if (w.endcap == endcap) sub.push_back(w);
        }
        if (const auto seg = reco::fwd::fit_segment(sub); seg.has_value()) {
          if (endcap == 1) {
            if (pname == "FCB") fcb_fw = true;
            else fca_fw = true;
          } else {
            if (pname == "FCB") fcb_bw = true;
            else fca_bw = true;
          }
          const auto ter_ids = reco::fwd::write_ter_banks(out.tanagra, std::span{&(*seg), 1}, fdet);
          const float r_xy = std::hypot(seg->x_cm, seg->y_cm);
          if (r_xy > 10.0f && r_xy < 260.0f) {
            raw_track_hits.push_back(RawTrackHit{
                .meas = {
                    .r_cm = r_xy,
                    .phi_rad = norm_phi(std::atan2(seg->y_cm, seg->x_cm)),
                    .z_cm = seg->z_cm,
                    .sigma_rphi_cm = 0.05f,
                    .sigma_z_cm = 0.5f,
                    .has_z = true,
                    .material_x0 = 0.02f,
                },
                .ter_id = static_cast<std::int32_t>(ter_ids.front()),
            });
          }
        }
      }
    } else if (pname == "HPC") {
      const auto hits = reco::hpc::unpack_raw_blocklet(data);
      const auto showers = reco::hpc::reconstruct_showers(hits);
      reco::hpc::write_ter_banks(out.tanagra, showers);
      for (const auto& s : showers) {
        if (std::isfinite(s.energy_gev) && s.energy_gev > 0.0f) {
          ++trig_in.hpc_clusters;
          if (s.energy_gev >= 2.0f) {
            ++trig_in.hpc_high_clusters;
          }
          trig_in.hpc_energy_gev += s.energy_gev;
          hpc_phis.push_back(norm_phi(s.phi_rad));
        }
        push_calo_xyz({s.r_cm * std::cos(s.phi_rad), s.r_cm * std::sin(s.phi_rad), s.z_cm},
                      s.energy_gev, true, true, s.layer_energy_gev);
      }
    } else if (pname == "EMF") {
      const auto blocks = reco::emf::unpack_raw_blocklet(data);
      const auto clusters = reco::emf::find_clusters(blocks);
      reco::emf::write_ter_banks(out.tanagra, clusters);
      for (const auto& c : clusters) {
        if (std::isfinite(c.energy_gev) && c.energy_gev > 0.0f) {
          if (c.z_cm >= 0.0f) {
            trig_in.emf_energy_fw_gev += c.energy_gev;
          } else {
            trig_in.emf_energy_bw_gev += c.energy_gev;
          }
        }
        push_calo_xyz({c.x_cm, c.y_cm, c.z_cm}, c.energy_gev, true);
      }
    } else if (pname == "HAC") {
      auto towers = reco::had::unpack_raw_blocklet(data);
      const reco::calibration::HcalFixConfig hcal_cfg{
          .run_number = out.run,
          .run_table_scale = reco::calibration::hcal_run_table_scale(out.run),
      };
      for (auto& t : towers) {
        const reco::calibration::HcalTowerCalibration tcal{
            .itheta = t.itheta,
            .iphi = t.iphi,
            .ilayer = t.ilayer,
        };
        const auto corr = reco::calibration::correct_hcal_tower_energy(
            t.energy_gev, hcal_cfg, tcal);
        t.energy_gev = (corr.has_value() && std::isfinite(*corr)) ? *corr : 0.0f;
      }
      const auto clusters = reco::had::find_clusters(towers, 0.25f);
      reco::had::write_ter_banks(out.tanagra, clusters);
      for (const auto& cl : clusters) {
        if (std::isfinite(cl.energy_gev) && cl.energy_gev > 0.0f) {
          ++trig_in.hcal_clusters;
          trig_in.hcal_energy_gev += cl.energy_gev;
        }
        const float st = std::sin(cl.theta_rad);
        push_calo_xyz({cl.r_cm * st * std::cos(cl.phi_rad),
                       cl.r_cm * st * std::sin(cl.phi_rad),
                       cl.r_cm * std::cos(cl.theta_rad)},
                      cl.energy_gev, false);
      }
    } else if (pname == "STC") {
      const auto towers = reco::stc::unpack_raw_blocklet(data);
      const auto clusters = reco::stc::find_clusters(towers);
      reco::stc::write_ter_banks(out.tanagra, clusters);
      is_bhabha = is_bhabha || reco::stc::is_bhabha_candidate(clusters);
      for (const auto& c : clusters) {
        push_calo_xyz({c.r_cm * std::cos(c.phi_rad), c.r_cm * std::sin(c.phi_rad), c.z_cm},
                      c.energy_gev, true);
      }
    } else if (pname == "SAT" || pname == "LUM") {
      const std::int32_t sdet = (pname == "LUM") ? reco::sat::kDetectorIdVsat
                                               : reco::sat::kDetectorIdSat;
      const auto hits = reco::sat::unpack_raw_blocklet(data);
      const auto clusters = reco::sat::reconstruct_clusters(hits);
      reco::sat::write_ter_banks(out.tanagra, clusters, sdet);
      for (const auto& c : clusters) {
        if (std::isfinite(c.energy_gev) && c.energy_gev > 0.0f) {
          if (c.arm == 1) sat_arm1 = true;
          if (c.arm == 2) sat_arm2 = true;
        }
        push_calo_xyz({c.r_cm * std::cos(c.phi_rad), c.r_cm * std::sin(c.phi_rad), c.z_cm},
                      c.energy_gev, true);
      }
    } else if (pname == "STW") {
      const auto hits = reco::stw::unpack_raw_blocklet(data);
      const auto elems = reco::stw::reconstruct_elements(hits);
      const auto ter_ids = reco::stw::write_ter_banks(out.tanagra, elems);
      for (std::size_t k = 0; k < elems.size(); ++k) {
        const auto& e = elems[k];
        raw_track_hits.push_back(RawTrackHit{
            .meas = {
                .r_cm = e.r_ref_cm,
                .phi_rad = norm_phi(e.phi_rad),
                .z_cm = 0.0f,
                .sigma_rphi_cm = 0.015f,
                .sigma_z_cm = 2.0f,
                .has_z = false,
                .material_x0 = 0.008f,
            },
            .ter_id = static_cast<std::int32_t>(ter_ids[k]),
        });
      }
    } else if (pname == "TOF") {
      const auto tof_hits = reco::tof::unpack_raw_blocklet(data);
      if (!tof_hits.empty()) {
        trig_in.tof_hits += static_cast<std::int32_t>(tof_hits.size());
        for (const auto& h : tof_hits) {
          if (h.r_cm > 1e-3f) {
            tof_phis.push_back(norm_phi(h.r_phi_cm / h.r_cm));
          }
        }
        reco::tof::create_td_banks(out.tanagra, tof_hits);
      }
    } else if (pname == "MUB") {
      const auto hits = reco::mub::unpack_raw_blocklet(data);
      trig_in.mub_hits += static_cast<std::int32_t>(hits.size());
      reco::mub::write_ter_banks(out.tanagra, hits);
      for (const auto& h : hits) {
        const float phi = norm_phi(h.phi_rad);
        mub_phis.push_back(phi);
        raw_muon_hits.push_back(RawMuonHit{
            .phi_rad = phi,
            .z_cm = h.z_cm,
            .detector = reco::pid::MuonDetector::Mub,
            .layer = h.layer,
        });
      }
    } else if (pname == "MUF") {
      const auto trips = reco::muf::unpack_raw_blocklet(data);
      const auto space_hits = reco::muf::reconstruct_hits(trips, muf_calib);
      trig_in.muf_hits += static_cast<std::int32_t>(space_hits.size());
      reco::muf::write_ter_banks(out.tanagra, space_hits);
      for (const auto& h : space_hits) {
        const float z_cm = (h.quadrant <= 8) ? 450.0f : -450.0f;
        const float phi_rad = norm_phi(std::atan2(h.drift_dist_cm, h.x_wire_cm));
        raw_muon_hits.push_back(RawMuonHit{
            .phi_rad = phi_rad,
            .z_cm = z_cm,
            .detector = reco::pid::MuonDetector::Muf,
            .layer = (h.layer > 0) ? h.layer : 1,
        });
      }
    } else if (pname == "MUS") {
      const auto raw_hits = reco::mus::unpack_raw_blocklet(data);
      const auto clusters = reco::mus::find_clusters(raw_hits);
      const auto sp = reco::mus::combine_clusters(clusters, mus_geom);
      const auto tes = reco::mus::build_te(sp, mus_geom);
      reco::mus::write_ter_banks(out.tanagra, tes);
      for (const auto& b : tes) {
        if (b.r > 1.0f) {
          raw_muon_hits.push_back(RawMuonHit{
              .phi_rad = norm_phi(b.r_phi / b.r),
              .z_cm = b.z,
              .detector = reco::pid::MuonDetector::Mus,
              .layer = 1,
          });
        }
      }
    } else if (pname == "RIB" || pname == "RIF") {
      const std::int32_t rdet = (pname == "RIF") ? reco::rich::kDetectorIdFrich
                                               : reco::rich::kDetectorIdBrich;
      const auto photons = reco::rich::unpack_raw_blocklet(data, rdet);
      for (const auto& ph : photons) {
        raw_rich_hits.push_back(RawRichMeasurement{
            .detector_id = rdet,
            .phi_rad = norm_phi(ph.phi_rad),
            .theta_c_rad = ph.theta_c_rad,
            .num_photons = 1,
        });
      }
    }
  };

  auto process_rawd_chain = [&](const char* part_name,
                                std::int32_t default_det_id,
                                std::int32_t first_rawd) {
    if (first_rawd <= 0 || processed_rawd_links.contains(first_rawd)) {
      return;
    }
    const auto blocklets = io::read_raw_blocklet_chain(zview, first_rawd);
    for (const auto& bl : blocklets) {
      processed_rawd_links.insert(bl.bank_link);
    }
    if (blocklets.empty()) {
      return;
    }

    out.raw_blocklets += blocklets.size();
    out.detector_blocklet_counts[part_name] += blocklets.size();

    const std::string pname(part_name);
    if (pname == "HOF") {
      const auto hof_res = reco::hof::unpack_td(
          zview, first_rawd, eqra_head, hof_calib, hof_stats);
      out.hof_hits += hof_res.counter_hits;
      if (!hof_res.hits.empty()) {
        std::vector<float> flat;
        flat.reserve(hof_res.hits.size() * 8);
        for (const auto& h : hof_res.hits) {
          flat.insert(flat.end(), h.words.begin(), h.words.end());
          if (h.words[1] > 0.0f) {
            ++trig_in.hof_hits_fw;
          } else {
            ++trig_in.hof_hits_bw;
          }
          raw_muon_hits.push_back(RawMuonHit{
              .phi_rad = norm_phi(h.words[2] * 0.25f),
              .z_cm = (h.words[1] > 0.0f) ? 350.0f : -350.0f,
              .detector = reco::pid::MuonDetector::None,
              .layer = 1,
          });
        }
        out.tanagra.add_tdr(TdrBank{
            .detector_id = reco::hof::kDetectorId,
            .submod_id = 1,
            .descriptor = 290,
            .num_points = static_cast<std::int32_t>(hof_res.hits.size()),
            .words_per_point = 8,
            .data = std::move(flat),
        });
      }
    }

    for (const auto& bl : blocklets) {
      const std::int32_t det_id =
          (default_det_id > 0) ? default_det_id : bl.detector_id;
      const auto tdr_id = out.tanagra.add_tdr(TdrBank{
          .detector_id = det_id,
          .submod_id = bl.subdet_id,
          .descriptor = bl.flags,
          .num_points = 1,
          .words_per_point = static_cast<std::int32_t>(
              std::min<std::size_t>(bl.data.size(), 4)),
          .data = {
              static_cast<float>(bl.num_words),
              static_cast<float>(det_id),
              static_cast<float>(bl.subdet_id),
              abst0_val_,
          },
      });
      out.tanagra.add_ter(TerBank{
          .detector_id = det_id,
          .submod_id = bl.subdet_id,
          .descriptor = bl.flags,
          .iwords = {bl.num_words, det_id, bl.subdet_id},
          .fwords = {abst0_val_},
          .td_refs = {tdr_id},
      });
      decode_partition_blocklet(pname, bl.data);
    }
  };

  // 1. Traverse DELSIM TOP -> RAW -> 18 Partition Master Banks (LQ(LRAW-il)) -> RAWD (LQ(LPMB-5))
  std::int32_t lraw_root = 0;
  if (auto it = bank_heads.find("TOP "); it != bank_heads.end()) {
    const std::int32_t ltop = it->second;
    if (zview.bank_nl(ltop) >= 1) {
      lraw_root = zview.bank_link(ltop, 1);
    }
  }
  if (lraw_root <= 0) {
    if (auto it = bank_heads.find("RAW "); it != bank_heads.end()) {
      lraw_root = it->second;
    }
  }

  for (const auto& part : kDelsimPartitions) {
    std::int32_t lpmb = 0;
    if (lraw_root > 0 && zview.bank_nl(lraw_root) >= part.raw_link_idx) {
      lpmb = zview.bank_link(lraw_root, part.raw_link_idx);
    } else if (lraw_root <= 0) {
      if (auto it = bank_heads.find(part.pmb_bank); it != bank_heads.end()) {
        lpmb = it->second;
      }
    }
    while (lpmb > 0) {
      if (zview.bank_nl(lpmb) >= 5) {
        const auto pmb_id = zview.bank_idh(lpmb);
        if (pmb_id == "RMUS") {
          process_rawd_chain("MUS", reco::mus::kDetectorId, zview.bank_link(lpmb, 5));
        } else if (pmb_id == "RSTC") {
          process_rawd_chain("STC", reco::stc::kDetectorId, zview.bank_link(lpmb, 5));
        } else {
          process_rawd_chain(
              part.short_name, part.detector_id, zview.bank_link(lpmb, 5));
        }
      }
      lpmb = zview.bank_next(lpmb);
    }
  }

  // 2. Fallback: unpack HOF EGRA & legacy raw blocklet banks (flat *RA banks or unlinked RAWD)
  if (auto it = bank_heads.find("EGRA"); it != bank_heads.end()) {
    process_rawd_chain("HOF", reco::hof::kDetectorId, it->second);
  }
  auto part_from_legacy = [](std::string_view raw_id, std::int32_t det_id) -> std::string {
    if (raw_id == "EDRA") return "MUS";
    if (raw_id == "VDRA") return "VD";
    if (raw_id == "IDRA") return "ID";
    if (raw_id == "TPRA") return "TPC";
    if (raw_id == "ODRA") return "OD";
    if (raw_id == "HPRA") return "HPC";
    if (raw_id == "HARA") return "HAC";
    if (raw_id == "EMRA") return "EMF";
    if (raw_id == "FCRA") return "FCA";
    if (raw_id == "RIRA") return "RIB";
    if (raw_id == "SARA") return "SAT";
    if (raw_id == "STRA") return "STC";
    if (raw_id == "STWR") return "STW";
    if (raw_id == "TORA") return "TOF";
    if (raw_id == "MURA") return "MUB";
    return detector_name(det_id);
  };
  for (const char* raw_id : kLegacyRawBankIds) {
    if (std::string(raw_id) == "RAW ") {
      continue;
    }
    if (auto it = bank_heads.find(raw_id); it != bank_heads.end()) {
      const auto blocklets = io::read_raw_blocklet_chain(zview, it->second);
      for (const auto& bl : blocklets) {
        if (processed_rawd_links.contains(bl.bank_link)) {
          continue;
        }
        processed_rawd_links.insert(bl.bank_link);
        std::string dname = part_from_legacy(raw_id, bl.detector_id);
        if (std::string(raw_id) == "EGRA" &&
            bl.detector_id == reco::hof::kModuleSim) {
          dname = "HOF";
        }
        ++out.raw_blocklets;
        ++out.detector_blocklet_counts[dname];
        const auto tdr_id = out.tanagra.add_tdr(TdrBank{
            .detector_id = bl.detector_id,
            .submod_id = bl.subdet_id,
            .descriptor = bl.flags,
            .num_points = 1,
            .words_per_point = static_cast<std::int32_t>(
                std::min<std::size_t>(bl.data.size(), 4)),
            .data = {
                static_cast<float>(bl.num_words),
                static_cast<float>(bl.detector_id),
                static_cast<float>(bl.subdet_id),
                abst0_val_,
            },
        });
        out.tanagra.add_ter(TerBank{
            .detector_id = bl.detector_id,
            .submod_id = bl.subdet_id,
            .descriptor = bl.flags,
            .iwords = {bl.num_words, bl.detector_id, bl.subdet_id},
            .fwords = {abst0_val_},
            .td_refs = {tdr_id},
        });
        decode_partition_blocklet(dname, bl.data);
      }
    }
  }
  if (lraw_root <= 0) {
    if (auto it = bank_heads.find("RAWD"); it != bank_heads.end()) {
      for (const auto& b : ev.banks) {
        if (b.idh != "RAWD" || b.orig_addr <= 0) {
          continue;
        }
        // If a RAWD bank was not reached via RAW -> PMB, recover its partition from RAWD payload/ID
        process_rawd_chain("RAWD", 0, it->second);
        break;
      }
    }
  }

  // 3. Extract PV beamspot & PA particle candidates (pxdst33.car layout)
  reco::tracking::BeamspotConstraint beamspot{};
  struct ChargedCandidate {
    dst::TrackPidInput pid_input;
    reco::tracking::CandidateTrack solver_cand;
    reco::pid::ElectronIdInput electron_in{};
    reco::pid::MuonIdInput muon_in{};
    reco::pid::HadronIdInput hadron_in{};
    std::int32_t n_vd_hits = 0;
    float best_hpc_e = 0.0f;
  };
  std::vector<ChargedCandidate> charged_candidates;
  std::int32_t next_syn_id = -1;

  auto ingest_pa = [&](std::size_t nd,
                       std::int32_t nmod,
                       std::int32_t iword0,
                       auto&& get_fword,
                       bool from_dtop_tree) {
    if (nd < 20 || nmod < 1 || nmod > 32) {
      return;
    }
    const std::size_t ip1 = static_cast<std::size_t>(4 + nmod);
    if (ip1 + 10 >= nd) {
      return;
    }
    const float px = get_fword(ip1 + 2);
    const float py = get_fword(ip1 + 3);
    const float pz = get_fword(ip1 + 4);
    const float energy = get_fword(ip1 + 5);
    const float ch_code_f = get_fword(ip1 + 7);
    const float rp = (ip1 + 10 < nd) ? get_fword(ip1 + 10) : 0.0f;
    const float dz = (ip1 + 19 < nd) ? get_fword(ip1 + 19) : 0.0f;

    if (!std::isfinite(px) || !std::isfinite(py) || !std::isfinite(pz) ||
        !std::isfinite(energy) || energy < 0.0f || energy > 200.0f) {
      return;
    }

    const int ch_code = static_cast<int>(std::lround(ch_code_f));
    if (ch_code == 1 || ch_code == 2) {
      const float pt = std::hypot(px, py);
      const float pmag = std::hypot(pt, pz);
      if (pt < 1e-3f || pmag > 500.0f) {
        return;
      }
      const std::int32_t q = (ch_code == 1) ? +1 : -1;
      const auto trk = track_from_p3_charge(
          px, py, pz, q, b0.bz,
          std::isfinite(rp) ? rp : 0.0f,
          std::isfinite(dz) ? dz : 0.0f);
      const std::int32_t tk_id =
          (!from_dtop_tree && iword0 > 0) ? iword0 : next_syn_id--;
      const double cand_score = static_cast<double>(energy) + 1.0;

      charged_candidates.push_back(ChargedCandidate{
          .pid_input =
              dst::TrackPidInput{
                  .track = trk,
                  .charge = q,
              },
          .solver_cand =
              reco::tracking::CandidateTrack{
                  .id = static_cast<std::int32_t>(charged_candidates.size()),
                  .te_ids = {tk_id},
                  .score = cand_score,
              },
      });
    } else {
      const float p_mag = std::sqrt(px * px + py * py + pz * pz);
      if (p_mag > 1e-4f && energy > 0.0f) {
        const float scale = 200.0f / p_mag;
        neutrals.push_back(dst::NeutralInput{
            .xyz_cm = {px * scale, py * scale, pz * scale},
            .energy_gev = energy,
            .is_ecal = true,
        });
      }
    }
  };

  bool used_dtop_tree = false;
  bool has_beamspot = false;
  if (auto it = bank_heads.find("DTOP"); it != bank_heads.end()) {
    const std::int32_t ldtop = it->second;
    if (zview.bank_nl(ldtop) >= 2 && zview.bank_link(ldtop, 2) > 0) {
      used_dtop_tree = true;
      std::int32_t lpv = zview.bank_link(ldtop, 2);
      std::size_t guard_pv = 0;
      while (lpv > 0 && guard_pv++ < 10'000) {
        // pxdst33.car:3277: skip simulated PV banks (JBIT(IQ(LPV), 4) != 0)
        if ((zview.bank_status(lpv) & 8) == 0) {
          if (!has_beamspot && zview.bank_nd(lpv) >= 7) {
            const float vx = zview.bank_fdata(lpv, 5);
            const float vy = zview.bank_fdata(lpv, 6);
            const float vz = zview.bank_fdata(lpv, 7);
            if (std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz) &&
                std::fabs(vx) < 10.0f && std::fabs(vy) < 10.0f &&
                std::fabs(vz) < 50.0f) {
              beamspot.xyz_cm = {vx, vy, vz};
              has_beamspot = true;
            }
          }
          if (zview.bank_nl(lpv) >= 1) {
            std::int32_t lpa = zview.bank_link(lpv, 1);
            std::size_t guard_pa = 0;
            while (lpa > 0 && guard_pa++ < 10'000) {
              const std::int32_t nd_i = zview.bank_nd(lpa);
              if (nd_i >= 20) {
                const std::size_t nd = static_cast<std::size_t>(nd_i);
                const std::int32_t iword0 = zview.bank_idata(lpa, 1);
                const std::int32_t nmod = zview.bank_idata(lpa, 4);
                ingest_pa(
                    nd, nmod, iword0,
                    [&](std::size_t idx) {
                      return zview.bank_fdata(lpa, static_cast<std::int32_t>(idx) + 1);
                    },
                    true);
              }
              lpa = zview.bank_next(lpa);
            }
          }
        }
        lpv = zview.bank_next(lpv);
      }
    }
  }

  std::vector<const io::ParsedZebraBank*> pa_banks;
  if (!used_dtop_tree) {
    if (const auto* pv = ev.find_first("PV  ");
        pv != nullptr && pv->fwords.size() >= 7) {
      const float vx = pv->fwords[4];
      const float vy = pv->fwords[5];
      const float vz = pv->fwords[6];
      if (std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz) &&
          std::fabs(vx) < 10.0f && std::fabs(vy) < 10.0f &&
          std::fabs(vz) < 50.0f) {
        beamspot.xyz_cm = {vx, vy, vz};
      }
    } else if (const auto* sp = ev.find_first("SP  ");
               sp != nullptr && sp->fwords.size() >= 4) {
      const float vx = sp->fwords[1];
      const float vy = sp->fwords[2];
      const float vz = sp->fwords[3];
      if (std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz) &&
          std::fabs(vx) < 10.0f && std::fabs(vy) < 10.0f &&
          std::fabs(vz) < 50.0f) {
        beamspot.xyz_cm = {vx, vy, vz};
      }
    }

    pa_banks = ev.find_all("PA  ");
    for (const auto* pa : pa_banks) {
      ingest_pa(
          pa->fwords.size(),
          (pa->iwords.size() >= 4) ? pa->iwords[3] : 0,
          pa->iwords.empty() ? 0 : pa->iwords[0],
          [&](std::size_t idx) { return pa->fwords[idx]; },
          false);
    }
  }

  // Fallback for DELSIM MC truth SIM_ records: decode ST truth banks when no PA banks exist
  const auto st_banks = ev.find_all("ST  ");
  if (!used_dtop_tree && pa_banks.empty() && !st_banks.empty()) {
    for (std::size_t i = 0; i < st_banks.size(); ++i) {
      const auto* st = st_banks[i];
      if (st->fwords.size() < 8) {
        continue;
      }
      const float px = st->fwords[1];
      const float py = st->fwords[2];
      const float pz = st->fwords[3];
      const float energy = st->fwords[4];
      const float charge_f = st->fwords[6];
      const float mass = st->fwords[7];
      if (!std::isfinite(px) || !std::isfinite(py) || !std::isfinite(pz) ||
          !std::isfinite(energy) || energy <= 0.01f || energy > 200.0f) {
        continue;
      }
      const int q = static_cast<int>(std::lround(charge_f));
      if (q == 1 || q == -1) {
        if (std::hypot(px, py) < 1e-3f) {
          continue;
        }
        const auto trk = track_from_p3_charge(px, py, pz, q, b0.bz);
        charged_candidates.push_back(ChargedCandidate{
            .pid_input = dst::TrackPidInput{.track = trk, .charge = q},
            .solver_cand = reco::tracking::CandidateTrack{
                .id = static_cast<std::int32_t>(charged_candidates.size()),
                .te_ids = {next_syn_id--},
                .score = static_cast<double>(energy) + 1.0,
            },
        });
      } else {
        const float p_mag = std::sqrt(px * px + py * py + pz * pz);
        if (p_mag > 1e-4f) {
          const float scale = 200.0f / p_mag;
          neutrals.push_back(dst::NeutralInput{
              .xyz_cm = {px * scale, py * scale, pz * scale},
              .energy_gev = energy,
              .is_ecal = (mass < 0.05f),
          });
        }
      }
    }
  }

  // 3b. Standalone pure-raw pattern recognition, Kalman refit & PID when no PA/ST exist
  if (!used_dtop_tree && pa_banks.empty() && st_banks.empty()) {
    std::sort(raw_track_hits.begin(), raw_track_hits.end(),
              [](const RawTrackHit& a, const RawTrackHit& b) {
                return a.meas.r_cm < b.meas.r_cm;
              });

    struct TrackCluster {
      float mean_phi = 0.0f;
      std::vector<const RawTrackHit*> hits;
    };
    std::vector<TrackCluster> clusters;
    for (const auto& h : raw_track_hits) {
      bool placed = false;
      for (auto& cl : clusters) {
        if (cl.hits.size() < 16u &&
            std::fabs(wrap_dphi(h.meas.phi_rad, cl.mean_phi)) < 0.28f) {
          const float w = static_cast<float>(cl.hits.size());
          cl.mean_phi = norm_phi(
              cl.mean_phi + wrap_dphi(h.meas.phi_rad, cl.mean_phi) / (w + 1.0f));
          cl.hits.push_back(&h);
          placed = true;
          break;
        }
      }
      if (!placed && clusters.size() < 32u) {
        clusters.push_back(TrackCluster{.mean_phi = h.meas.phi_rad, .hits = {&h}});
      }
    }

    for (const auto& cl : clusters) {
      if (cl.hits.size() < 2u) {
        continue;
      }
      const auto* h_in = cl.hits.front();
      const auto* h_out = cl.hits.back();
      const float dr = h_out->meas.r_cm - h_in->meas.r_cm;
      if (dr < 5.0f) {
        continue;
      }
      const float dphi_bend = wrap_dphi(h_out->meas.phi_rad, h_in->meas.phi_rad);
      float inv_r_seed = std::clamp(2.0f * dphi_bend / dr, -0.008f, 0.008f);
      if (std::fabs(inv_r_seed) < 1e-4f) {
        inv_r_seed = 0.0005f;
      }
      const float phi_seed = norm_phi(
          h_in->meas.phi_rad - 0.5f * inv_r_seed * h_in->meas.r_cm);

      double sum_th = 0.0;
      std::size_t n_th = 0;
      std::vector<reco::tracking::CylinderMeasurement> meas;
      std::vector<std::int32_t> te_ids;
      std::vector<float> dedx_samples;
      std::int32_t vd_hits = 0;
      std::int32_t tpc_hits = 0;
      meas.reserve(cl.hits.size());
      te_ids.reserve(cl.hits.size());
      for (const auto* hp : cl.hits) {
        meas.push_back(hp->meas);
        te_ids.push_back(hp->ter_id > 0 ? hp->ter_id : next_syn_id--);
        if (hp->is_vd) {
          ++vd_hits;
        }
        if (hp->is_tpc) {
          ++tpc_hits;
        }
        if (hp->dedx_sample > 0.0f) {
          dedx_samples.push_back(hp->dedx_sample);
        }
        if (hp->meas.has_z && hp->meas.r_cm > 1.0f) {
          sum_th += std::atan2(static_cast<double>(hp->meas.r_cm),
                               static_cast<double>(hp->meas.z_cm));
          ++n_th;
        }
      }
      const float th_seed = (n_th > 0)
                                ? std::clamp(static_cast<float>(sum_th / static_cast<double>(n_th)),
                                             0.15f, kPi - 0.15f)
                                : (0.5f * kPi);

      const PerigeeTrack seed{
          .eps = 0.0f,
          .z0 = 0.0f,
          .theta = th_seed,
          .phi0 = phi_seed,
          .inv_r = inv_r_seed,
      };
      const auto fit = reco::tracking::kalman_refit(seed, b0.bz, meas);
      ++out.kalman_refits;

      PerigeeTrack chosen = fit.track;
      const float pt_fit = chosen.pt_gev(b0.bz);
      const float p_fit = chosen.p_gev(b0.bz);
      if (!std::isfinite(chosen.eps) || !std::isfinite(chosen.z0) ||
          !std::isfinite(chosen.theta) || !std::isfinite(chosen.phi0) ||
          !std::isfinite(chosen.inv_r) || !std::isfinite(pt_fit) ||
          !std::isfinite(p_fit) || pt_fit < 0.2f || pt_fit > 60.0f ||
          p_fit > 80.0f || chosen.theta < 0.05f || chosen.theta > kPi - 0.05f) {
        chosen = seed;
      }

      const std::int32_t q = (chosen.inv_r >= 0.0f) ? +1 : -1;
      const float trk_phi = norm_phi(chosen.phi0);

      bool has_mu = false;
      reco::pid::MuonDetector mu_det = reco::pid::MuonDetector::None;
      std::int32_t mu_layers = 0;
      std::uint32_t mu_hit_pattern = 0u;
      std::vector<float> mu_res_cm;
      std::vector<float> mu_err_cm;
      for (const auto& mh : raw_muon_hits) {
        const float dphi = wrap_dphi(mh.phi_rad, trk_phi);
        if (std::fabs(dphi) < 0.30f) {
          has_mu = true;
          if (mh.detector != reco::pid::MuonDetector::None) {
            if (mu_det == reco::pid::MuonDetector::None ||
                mh.detector == reco::pid::MuonDetector::Mub) {
              mu_det = mh.detector;
            }
            ++mu_layers;
            const int lay_bit = std::clamp(mh.layer, 1, 7) - 1;
            mu_hit_pattern |= (1u << static_cast<unsigned>(lay_bit));
            mu_res_cm.push_back(dphi * 445.0f);
            mu_err_cm.push_back(60.0f);
          }
        }
      }
      const auto mu_chi2 = reco::pid::compute_muon_hit_chi2(
          mu_res_cm, mu_err_cm, 1.0f, 1);

      bool has_rich = false;
      reco::rich::Species rich_sp = reco::rich::Species::Pion;
      std::optional<reco::rich::RichRingMeasurement> rich_liq;
      std::optional<reco::rich::RichRingMeasurement> rich_gas;
      float rich_el_lik = -1.0f;
      float rich_pi_lik = -1.0f;
      {
        double sum_tc_liq = 0.0;
        std::int32_t n_ph_liq = 0;
        double sum_tc_gas = 0.0;
        std::int32_t n_ph_gas = 0;
        for (const auto& rh : raw_rich_hits) {
          if (std::fabs(wrap_dphi(rh.phi_rad, trk_phi)) < 0.25f) {
            if (rh.detector_id == reco::rich::kDetectorIdFrich) {
              sum_tc_gas += static_cast<double>(rh.theta_c_rad);
              ++n_ph_gas;
            } else {
              sum_tc_liq += static_cast<double>(rh.theta_c_rad);
              ++n_ph_liq;
            }
          }
        }
        const float p_mag = std::min(chosen.p_gev(b0.bz), 45.0f);
        if (n_ph_liq > 0) {
          rich_liq = reco::rich::RichRingMeasurement{
              .momentum_gev = p_mag,
              .refractive_index = reco::rich::kRefractiveIndexLiquid,
              .measured_theta_rad = static_cast<float>(sum_tc_liq / static_cast<double>(n_ph_liq)),
              .sigma_theta_rad = 0.01f,
              .num_photons = n_ph_liq,
          };
          const auto lr = reco::rich::evaluate_hypotheses(*rich_liq);
          reco::rich::write_ter_bank(
              out.tanagra, *rich_liq, lr, reco::rich::kDetectorIdBrich);
          has_rich = true;
          rich_sp = lr.best_species;
          const double ce = std::clamp(
              static_cast<double>(lr.chi2[static_cast<std::size_t>(reco::rich::Species::Electron)]),
              0.0, 100.0);
          const double cpi = std::clamp(
              static_cast<double>(lr.chi2[static_cast<std::size_t>(reco::rich::Species::Pion)]),
              0.0, 100.0);
          rich_el_lik = static_cast<float>(std::exp(-0.5 * ce));
          rich_pi_lik = static_cast<float>(std::exp(-0.5 * cpi));
        }
        if (n_ph_gas > 0) {
          rich_gas = reco::rich::RichRingMeasurement{
              .momentum_gev = p_mag,
              .refractive_index = reco::rich::kRefractiveIndexGasFwd,
              .measured_theta_rad = static_cast<float>(sum_tc_gas / static_cast<double>(n_ph_gas)),
              .sigma_theta_rad = 0.01f,
              .num_photons = n_ph_gas,
          };
          const auto lr = reco::rich::evaluate_hypotheses(*rich_gas);
          if (!has_rich) {
            reco::rich::write_ter_bank(
                out.tanagra, *rich_gas, lr, reco::rich::kDetectorIdFrich);
            has_rich = true;
            rich_sp = lr.best_species;
            const double ce = std::clamp(
                static_cast<double>(lr.chi2[static_cast<std::size_t>(reco::rich::Species::Electron)]),
                0.0, 100.0);
            const double cpi = std::clamp(
                static_cast<double>(lr.chi2[static_cast<std::size_t>(reco::rich::Species::Pion)]),
                0.0, 100.0);
            rich_el_lik = static_cast<float>(std::exp(-0.5 * ce));
            rich_pi_lik = static_cast<float>(std::exp(-0.5 * cpi));
          }
        }
      }

      const float dedx = !dedx_samples.empty()
                             ? reco::tpc::truncated_mean_dedx(dedx_samples)
                             : 1.0f;

      charged_candidates.push_back(ChargedCandidate{
          .pid_input = dst::TrackPidInput{
              .track = chosen,
              .charge = q,
              .ecal_energy_gev = 0.0f,
              .hcal_energy_gev = 0.0f,
              .tpc_dedx = dedx,
              .has_muon_hit = has_mu,
              .rich_species = rich_sp,
              .has_rich = has_rich,
          },
          .solver_cand = reco::tracking::CandidateTrack{
              .id = static_cast<std::int32_t>(charged_candidates.size()),
              .te_ids = std::move(te_ids),
              .score = static_cast<double>(cl.hits.size()),
          },
          .electron_in = reco::pid::ElectronIdInput{
              .momentum_gev = chosen.p_gev(b0.bz),
              .charge = q,
              .theta_rad = chosen.theta,
              .ecal_energy_gev = 0.0f,
              .hcal_energy_gev = 0.0f,
              .tpc_dedx = dedx,
              .tpc_num_wires = tpc_hits,
              .rich_electron_likelihood = rich_el_lik,
              .rich_pion_likelihood = rich_pi_lik,
          },
          .muon_in = reco::pid::MuonIdInput{
              .momentum_gev = chosen.p_gev(b0.bz),
              .theta_rad = chosen.theta,
              .detector = mu_det,
              .num_layers = mu_layers,
              .hit_pattern = mu_hit_pattern,
              .chi2_total_pdf = mu_chi2.chi2_total_pdf,
              .chi2_extrap_pdf = mu_chi2.chi2_extrap_pdf,
              .hcal_total_energy_gev = 0.0f,
              .apply_hcal_mip_veto = true,
          },
          .hadron_in = reco::pid::HadronIdInput{
              .momentum_gev = chosen.p_gev(b0.bz),
              .tpc_dedx = dedx,
              .tpc_num_wires = tpc_hits,
              .rich_liquid = rich_liq,
              .rich_gas = rich_gas,
              .rich_chi2_override = std::nullopt,
          },
          .n_vd_hits = vd_hits,
      });
    }
  }

  // 4. Global ambiguity resolution & TKR banking
  out.tracks_before_ambiguity = charged_candidates.size();
  std::vector<dst::TrackPidInput> accepted_tracks;
  std::vector<ChargedCandidate> accepted_candidates;

  if (!charged_candidates.empty()) {
    std::vector<reco::tracking::CandidateTrack> solver_in;
    solver_in.reserve(charged_candidates.size());
    for (const auto& c : charged_candidates) {
      solver_in.push_back(c.solver_cand);
    }
    const auto solved = reco::tracking::solve_ambiguities(solver_in);
    std::unordered_set<std::int32_t> keep(
        solved.accepted_track_ids.begin(), solved.accepted_track_ids.end());

    for (const auto& c : charged_candidates) {
      if (!keep.contains(c.solver_cand.id)) {
        continue;
      }
      accepted_tracks.push_back(c.pid_input);
      accepted_candidates.push_back(c);
      const auto& trk = c.pid_input.track;
      out.tanagra.add_tkr(TkrBank{
          .charge = c.pid_input.charge,
          .perigee_params = {trk.eps, trk.z0, trk.theta, trk.phi0, trk.inv_r},
          .te_refs = {},
      });
    }
  }
  out.tracks_after_ambiguity = accepted_tracks.size();

  // 4b. Explicit exclusive calorimeter cluster ownership (raw tracking mode)
  // Assign each compatible HPC/EMF/HAC cluster to at most one best-matching
  // accepted track by spatial + energy match score; genuinely unmatched clusters
  // feed neutral Short-DST particles with full energy conservation.
  std::vector<std::size_t> neutral_cluster_indices;
  if (!used_dtop_tree && pa_banks.empty() && st_banks.empty() &&
      !raw_calo_clusters.empty()) {
    std::vector<bool> cand_eligible(accepted_candidates.size(), false);
    std::vector<float> cand_pmag(accepted_candidates.size(), 0.0f);
    for (std::size_t ti = 0; ti < accepted_candidates.size(); ++ti) {
      const float p = accepted_candidates[ti].pid_input.track.p_gev(b0.bz);
      if (std::isfinite(p) && p > 0.0f && p <= 500.0f) {
        cand_eligible[ti] = true;
        cand_pmag[ti] = p;
      }
    }

    for (auto& cc : raw_calo_clusters) {
      const float r_xy = std::hypot(cc.xyz_cm[0], cc.xyz_cm[1]);
      std::size_t best_ti = accepted_candidates.size();
      float best_score = -1.0f;
      float best_spatial_cost = 0.0f;
      std::optional<ExtrapolatedPoint> best_extrap;

      for (std::size_t ti = 0; ti < accepted_candidates.size(); ++ti) {
        if (!cand_eligible[ti]) {
          continue;
        }
        const auto& trk = accepted_candidates[ti].pid_input.track;
        const float trk_phi = norm_phi(trk.phi0);
        if (std::fabs(wrap_dphi(cc.phi_rad, trk_phi)) >= 0.25f ||
            std::fabs(cc.theta_rad - trk.theta) >= 0.35f) {
          continue;
        }

        std::optional<ExtrapolatedPoint> extrap;
        if (std::fabs(cc.xyz_cm[2]) < 260.0f && r_xy > 10.0f) {
          extrap = propagate_to_cylinder(trk, r_xy);
        } else if (std::fabs(cc.xyz_cm[2]) >= 10.0f &&
                   std::fabs(std::cos(trk.theta)) > 0.05f) {
          extrap = propagate_to_z(trk, cc.xyz_cm[2]);
        }

        float dphi = std::fabs(wrap_dphi(trk_phi, cc.phi_rad));
        float dtheta = std::fabs(trk.theta - cc.theta_rad);
        const bool valid_extrap =
            extrap.has_value() && std::isfinite(extrap->xyz[0]) &&
            std::isfinite(extrap->xyz[1]) && std::isfinite(extrap->xyz[2]);
        if (valid_extrap) {
          dphi = std::fabs(wrap_dphi(
              std::atan2(extrap->xyz[1], extrap->xyz[0]), cc.phi_rad));
          const float er = std::hypot(extrap->xyz[0], extrap->xyz[1]);
          const float eth = std::atan2(er, extrap->xyz[2]);
          if (std::isfinite(eth)) {
            dtheta = std::fabs(eth - cc.theta_rad);
          }
        }

        const float spatial_cost =
            (dphi / 0.05f) * (dphi / 0.05f) + (dtheta / 0.08f) * (dtheta / 0.08f);
        float energy_cost = 0.0f;
        const float p_mag = cand_pmag[ti];
        if (p_mag > 0.1f) {
          if (cc.is_ecal && cc.energy_gev > p_mag) {
            const float ex =
                (cc.energy_gev - p_mag) / std::max(0.35f * p_mag, 0.5f);
            energy_cost = 0.5f * ex * ex;
          } else if (!cc.is_ecal && cc.energy_gev > 1.2f * p_mag) {
            const float ex =
                (cc.energy_gev - 1.2f * p_mag) / std::max(0.5f * p_mag, 0.5f);
            energy_cost = 0.5f * ex * ex;
          }
        }
        const float score = 1.0f / (1.0f + spatial_cost + energy_cost);

        if (score > best_score ||
            (score == best_score && best_ti < accepted_candidates.size() &&
             spatial_cost < best_spatial_cost)) {
          best_score = score;
          best_spatial_cost = spatial_cost;
          best_ti = ti;
          best_extrap = valid_extrap ? extrap : std::nullopt;
        }
      }

      if (best_ti < accepted_candidates.size()) {
        auto& cand = accepted_candidates[best_ti];
        auto& trk_in = accepted_tracks[best_ti];
        cc.owner_track_id = cand.solver_cand.id;
        cc.match_score = best_score;

        if (cc.is_ecal) {
          cand.pid_input.ecal_energy_gev += cc.energy_gev;
          cand.electron_in.ecal_energy_gev += cc.energy_gev;
          trk_in.ecal_energy_gev += cc.energy_gev;
          if (cc.is_hpc) {
            for (std::size_t lay = 0; lay < 9; ++lay) {
              cand.electron_in.hpc_layer_energy_gev[lay] +=
                  cc.hpc_layer_energy_gev[lay];
            }
            if (cc.energy_gev > cand.best_hpc_e) {
              cand.best_hpc_e = cc.energy_gev;
              cand.electron_in.hpc_z_cm = cc.xyz_cm[2];
              if (best_extrap.has_value()) {
                cand.electron_in.delta_z_cm =
                    best_extrap->xyz[2] - cc.xyz_cm[2];
                cand.electron_in.delta_phi_pos_rad = wrap_dphi(
                    std::atan2(best_extrap->xyz[1], best_extrap->xyz[0]),
                    cc.phi_rad);
                // Raw HPC clusters provide (R, phi, z) position without an
                // independent shower-direction angle, so align delta_phi_dir
                // with the extrapolated position residual rather than tangent dir.
                cand.electron_in.delta_phi_dir_rad =
                    cand.electron_in.delta_phi_pos_rad;
              } else {
                cand.electron_in.delta_phi_dir_rad = wrap_dphi(
                    norm_phi(cand.pid_input.track.phi0), cc.phi_rad);
              }
            }
          }
        } else {
          cand.pid_input.hcal_energy_gev += cc.energy_gev;
          cand.electron_in.hcal_energy_gev += cc.energy_gev;
          cand.muon_in.hcal_total_energy_gev += cc.energy_gev;
          trk_in.hcal_energy_gev += cc.energy_gev;
        }
      }
    }

    for (std::size_t ci = 0; ci < raw_calo_clusters.size(); ++ci) {
      const auto& cc = raw_calo_clusters[ci];
      if (cc.owner_track_id < 0) {
        neutrals.push_back(dst::NeutralInput{
            .xyz_cm = cc.xyz_cm,
            .energy_gev = cc.energy_gev,
            .is_ecal = cc.is_ecal,
        });
        neutral_cluster_indices.push_back(ci);
      }
    }
  }

  // 5. Single final PID -> mass -> 4-vector pass feeding Short-DST & all derived observables
  auto resolve_charged_pid = [](const ChargedCandidate& cand,
                                float pmag) noexcept -> dst::ParticleTag {
    auto mu_in = cand.muon_in;
    mu_in.momentum_gev = pmag;
    mu_in.theta_rad = cand.pid_input.track.theta;
    mu_in.hcal_total_energy_gev = cand.pid_input.hcal_energy_gev;
    const auto mu_res = reco::pid::identify_muon(mu_in);

    auto el_in = cand.electron_in;
    el_in.momentum_gev = pmag;
    el_in.charge = cand.pid_input.charge;
    el_in.theta_rad = cand.pid_input.track.theta;
    el_in.ecal_energy_gev = cand.pid_input.ecal_energy_gev;
    el_in.hcal_energy_gev = cand.pid_input.hcal_energy_gev;
    const auto el_res = reco::pid::identify_electron(el_in);

    auto had_in = cand.hadron_in;
    had_in.momentum_gev = pmag;
    const auto had_res = reco::pid::identify_hadron(had_in);

    const bool is_mu =
        (mu_res.tag >= reco::pid::MuonTag::Loose) ||
        (mu_res.tag >= reco::pid::MuonTag::VeryLoose &&
         mu_res.passes_hcal_mip_veto && pmag > 2.0f) ||
        (cand.pid_input.has_muon_hit && pmag > 2.0f &&
         mu_res.passes_hcal_mip_veto &&
         mu_in.detector == reco::pid::MuonDetector::None);

    if (is_mu) {
      return dst::ParticleTag::Muon;
    }
    if (el_res.tag >= reco::pid::ElectronTag::Loose ||
        (pmag > 1.0f && (cand.pid_input.ecal_energy_gev / pmag) > 0.75f &&
         cand.pid_input.hcal_energy_gev < 1.0f &&
         el_res.tag != reco::pid::ElectronTag::None)) {
      return dst::ParticleTag::Electron;
    }
    if (had_res.proton_tag >= 1 ||
        had_res.best_species == reco::rich::Species::Proton) {
      return dst::ParticleTag::Proton;
    }
    if (had_res.kaon_tag >= 1 ||
        had_res.best_species == reco::rich::Species::Kaon) {
      return dst::ParticleTag::Kaon;
    }
    if (cand.pid_input.has_rich &&
        had_res.best_species == reco::rich::Species::Electron) {
      return dst::ParticleTag::Electron;
    }
    if (cand.pid_input.has_rich &&
        had_res.best_species == reco::rich::Species::Muon) {
      return dst::ParticleTag::Muon;
    }
    return dst::ParticleTag::Pion;
  };

  for (std::size_t ti = 0; ti < accepted_candidates.size(); ++ti) {
    const float pmag = accepted_candidates[ti].pid_input.track.p_gev(b0.bz);
    if (std::isfinite(pmag) && pmag > 0.0f && pmag <= 500.0f) {
      accepted_tracks[ti].final_pid =
          resolve_charged_pid(accepted_candidates[ti], pmag);
    }
  }

  out.dst_event = dst::build_short_dst(
      out.run, out.event, b0.bz, accepted_tracks, neutrals, beamspot, is_bhabha);

  if (!raw_calo_clusters.empty() &&
      !used_dtop_tree && pa_banks.empty() && st_banks.empty()) {
    std::unordered_map<std::int32_t, std::int32_t> cand_to_dst_id;
    std::size_t dst_charged_cursor = 0;
    for (const auto& ptcl : out.dst_event.particles) {
      if (ptcl.charge == 0) {
        continue;
      }
      while (dst_charged_cursor < accepted_candidates.size()) {
        const float cp =
            accepted_candidates[dst_charged_cursor].pid_input.track.p_gev(b0.bz);
        if (std::isfinite(cp) && cp <= 500.0f) {
          cand_to_dst_id[accepted_candidates[dst_charged_cursor].solver_cand.id] =
              ptcl.id;
          ++dst_charged_cursor;
          break;
        }
        ++dst_charged_cursor;
      }
    }

    std::unordered_map<std::size_t, std::int32_t> neutral_cluster_to_dst_id;
    std::size_t dst_neutral_cursor = 0;
    for (const auto& ptcl : out.dst_event.particles) {
      if (ptcl.charge != 0) {
        continue;
      }
      if (dst_neutral_cursor < neutral_cluster_indices.size()) {
        neutral_cluster_to_dst_id[neutral_cluster_indices[dst_neutral_cursor++]] =
            ptcl.id;
      }
    }

    out.calo_cluster_provenance.reserve(raw_calo_clusters.size());
    for (std::size_t ci = 0; ci < raw_calo_clusters.size(); ++ci) {
      const auto& cc = raw_calo_clusters[ci];
      std::int32_t dst_id = -1;
      if (cc.owner_track_id >= 0) {
        if (auto it = cand_to_dst_id.find(cc.owner_track_id);
            it != cand_to_dst_id.end()) {
          dst_id = it->second;
        }
      } else {
        if (auto it = neutral_cluster_to_dst_id.find(ci);
            it != neutral_cluster_to_dst_id.end()) {
          dst_id = it->second;
        }
      }
      out.calo_cluster_provenance.push_back(CaloClusterProvenance{
          .cluster_index = ci,
          .energy_gev = cc.energy_gev,
          .is_ecal = cc.is_ecal,
          .is_hpc = cc.is_hpc,
          .owner_track_id = cc.owner_track_id,
          .dst_particle_id = dst_id,
          .match_score = cc.match_score,
      });
    }
  }

  // 6. V0 / secondary decay vertex reconstruction
  if (accepted_tracks.size() >= 2) {
    std::vector<PerigeeTrack> v0_tracks;
    std::vector<std::int32_t> v0_charges;
    v0_tracks.reserve(accepted_tracks.size());
    v0_charges.reserve(accepted_tracks.size());
    for (const auto& t : accepted_tracks) {
      if (std::isfinite(t.track.eps) && std::isfinite(t.track.z0) &&
          std::isfinite(t.track.theta) && std::isfinite(t.track.phi0) &&
          std::isfinite(t.track.inv_r)) {
        v0_tracks.push_back(t.track);
        v0_charges.push_back(t.charge);
      }
    }
    const Vec3 pv_safe{
        std::isfinite(out.dst_event.primary_vertex.xyz_cm[0])
            ? out.dst_event.primary_vertex.xyz_cm[0]
            : 0.0f,
        std::isfinite(out.dst_event.primary_vertex.xyz_cm[1])
            ? out.dst_event.primary_vertex.xyz_cm[1]
            : 0.0f,
        std::isfinite(out.dst_event.primary_vertex.xyz_cm[2])
            ? out.dst_event.primary_vertex.xyz_cm[2]
            : 0.0f,
    };
    if (v0_tracks.size() >= 2 && std::isfinite(b0.bz)) {
      const auto raw_v0s = reco::tracking::find_v0_candidates(
          v0_tracks, v0_charges, b0.bz, pv_safe);
      for (const auto& v0 : raw_v0s) {
        if (std::isfinite(v0.decay_xyz_cm[0]) &&
            std::isfinite(v0.decay_xyz_cm[1]) &&
            std::isfinite(v0.decay_xyz_cm[2]) &&
            std::isfinite(v0.decay_length_cm) &&
            std::isfinite(v0.dca_cm) &&
            std::isfinite(v0.mass_kshort_gev) &&
            std::isfinite(v0.mass_lambda_gev) &&
            std::isfinite(v0.mass_antilambda_gev) &&
            std::isfinite(v0.mass_ee_gev)) {
          out.v0_candidates.push_back(v0);
        }
      }
    }
  }

  // 7. Durham jet clustering & event-shape computation
  out.jets = dst::cluster_durham_jets(out.dst_event.particles);
  std::erase_if(out.jets, [](const dst::Jet& j) {
    return !std::isfinite(j.px) || !std::isfinite(j.py) ||
           !std::isfinite(j.pz) || !std::isfinite(j.energy);
  });
  out.event_shape = dst::compute_event_shape(out.dst_event.particles);
  if (!std::isfinite(out.event_shape.thrust)) {
    out.event_shape.thrust = 0.5f;
  }
  for (float& ax : out.event_shape.thrust_axis) {
    if (!std::isfinite(ax)) {
      out.event_shape.thrust_axis = {0.0f, 0.0f, 1.0f};
      break;
    }
  }
  if (!std::isfinite(out.event_shape.visible_mass_gev)) {
    out.event_shape.visible_mass_gev = 0.0f;
  }
  if (!std::isfinite(out.event_shape.missing_pt_gev)) {
    out.event_shape.missing_pt_gev = 0.0f;
  }
  if (!std::isfinite(out.event_shape.y_cut_3to2)) {
    out.event_shape.y_cut_3to2 = 0.0f;
  }

  // 8. 3D lifetime b-tagging wrt primary vertex & leading/closest jet axis
  if (!accepted_candidates.empty()) {
    std::vector<reco::pid::BTagTrackInput> btag_in;
    btag_in.reserve(accepted_candidates.size());

    const Vec3 fallback_jet =
        !out.jets.empty()
            ? Vec3{out.jets.front().px, out.jets.front().py, out.jets.front().pz}
            : out.event_shape.thrust_axis;

    for (const auto& c : accepted_candidates) {
      const auto& trk = c.pid_input.track;
      if (!std::isfinite(trk.eps) || !std::isfinite(trk.z0) ||
          !std::isfinite(trk.theta) || !std::isfinite(trk.phi0) ||
          !std::isfinite(trk.inv_r)) {
        continue;
      }
      const float st = std::sin(trk.theta);
      const Vec3 trk_dir{
          st * std::cos(trk.phi0),
          st * std::sin(trk.phi0),
          std::cos(trk.theta),
      };
      Vec3 jet_axis = fallback_jet;
      double best_dot = -2.0;
      for (const auto& j : out.jets) {
        const double jmag = std::sqrt(static_cast<double>(j.px) * j.px +
                                      static_cast<double>(j.py) * j.py +
                                      static_cast<double>(j.pz) * j.pz);
        if (jmag <= 1e-6) {
          continue;
        }
        const double dot = (static_cast<double>(j.px) * trk_dir[0] +
                            static_cast<double>(j.py) * trk_dir[1] +
                            static_cast<double>(j.pz) * trk_dir[2]) /
                           jmag;
        if (dot > best_dot) {
          best_dot = dot;
          jet_axis = Vec3{j.px, j.py, j.pz};
        }
      }
      btag_in.push_back(reco::pid::BTagTrackInput{
          .track = trk,
          .sigma_rphi_cm = 0.0035f,
          .sigma_z_cm = 0.0070f,
          .n_vd_rphi = (c.n_vd_hits > 0) ? std::min(c.n_vd_hits, 3) : 3,
          .n_vd_z = 2,
          .jet_axis = jet_axis,
      });
    }

    reco::pid::BTagConfig bcfg{};
    if (std::isfinite(b0.bz) && std::fabs(b0.bz) > 1e-6f) {
      bcfg.bz_gev_per_cm = b0.bz;
    }
    out.btag_result = reco::pid::evaluate_event_btag(
        btag_in, out.dst_event.primary_vertex, out.event_shape.thrust_axis, bcfg);

    auto sanitize_prob = [](float& p) {
      if (!std::isfinite(p)) {
        p = 1.0f;
      }
    };
    sanitize_prob(out.btag_result.p_event_btag);
    sanitize_prob(out.btag_result.p_event_negative);
    sanitize_prob(out.btag_result.p_event_all);
    sanitize_prob(out.btag_result.p_hemisphere_btag[0]);
    sanitize_prob(out.btag_result.p_hemisphere_btag[1]);
    sanitize_prob(out.btag_result.p_hemisphere_negative[0]);
    sanitize_prob(out.btag_result.p_hemisphere_negative[1]);
    for (auto& bt : out.btag_result.tracks) {
      auto zero_if_nan = [](float& v) {
        if (!std::isfinite(v)) {
          v = 0.0f;
        }
      };
      zero_if_nan(bt.ip_rphi_cm);
      zero_if_nan(bt.ip_z_cm);
      zero_if_nan(bt.ip_3d_cm);
      zero_if_nan(bt.sigma_rphi_cm);
      zero_if_nan(bt.sigma_z_cm);
      zero_if_nan(bt.sigma_3d_cm);
      zero_if_nan(bt.significance_rphi);
      zero_if_nan(bt.significance_z);
      zero_if_nan(bt.significance_3d);
      zero_if_nan(bt.dist_to_jet_cm);
      sanitize_prob(bt.prob_rphi);
      sanitize_prob(bt.prob_z);
      sanitize_prob(bt.prob_3d);
    }
  }

  // 9. T1-T4 trigger decision
  {
    auto has_back_to_back = [](const std::vector<float>& phis) noexcept -> bool {
      for (std::size_t i = 0; i < phis.size(); ++i) {
        for (std::size_t j = i + 1; j < phis.size(); ++j) {
          if (std::fabs(wrap_dphi(phis[i], phis[j])) > 2.5f) {
            return true;
          }
        }
      }
      return false;
    };

    trig_in.tof_back_to_back = has_back_to_back(tof_phis);
    trig_in.hpc_back_to_back = has_back_to_back(hpc_phis);
    trig_in.mub_back_to_back = has_back_to_back(mub_phis);
    trig_in.fca_fcb_fw = fca_fw && fcb_fw;
    trig_in.fca_fcb_bw = fca_bw && fcb_bw;
    trig_in.emf_low_fw = (trig_in.emf_energy_fw_gev >= 1.5f);
    trig_in.emf_low_bw = (trig_in.emf_energy_bw_gev >= 1.5f);
    trig_in.emf_high_fw = (trig_in.emf_energy_fw_gev >= 10.0f);
    trig_in.emf_high_bw = (trig_in.emf_energy_bw_gev >= 10.0f);
    trig_in.sat_bhabha_coincidence = is_bhabha || (sat_arm1 && sat_arm2);

    std::int32_t n_charged = 0;
    float max_p = 0.0f;
    std::vector<float> trk_phis;
    for (const auto& ptcl : out.dst_event.particles) {
      if (ptcl.charge != 0) {
        ++n_charged;
        const float pmag = std::sqrt(ptcl.px * ptcl.px +
                                     ptcl.py * ptcl.py +
                                     ptcl.pz * ptcl.pz);
        if (std::isfinite(pmag)) {
          max_p = std::max(max_p, pmag);
        }
        if (std::isfinite(ptcl.px) && std::isfinite(ptcl.py)) {
          trk_phis.push_back(norm_phi(std::atan2(ptcl.py, ptcl.px)));
        }
      }
    }
    trig_in.charged_multiplicity = n_charged;
    trig_in.visible_energy_gev = std::isfinite(out.dst_event.visible_energy_gev)
                                     ? out.dst_event.visible_energy_gev
                                     : 0.0f;
    trig_in.max_track_p_gev = max_p;
    if (out.detector_blocklet_counts.contains("TPC")) {
      trig_in.tpc_tracks = n_charged;
      trig_in.tpc_back_to_back = has_back_to_back(trk_phis);
    }

    auto finite_or_zero = [](float& v) {
      if (!std::isfinite(v) || v < 0.0f) {
        v = 0.0f;
      }
    };
    finite_or_zero(trig_in.hpc_energy_gev);
    finite_or_zero(trig_in.emf_energy_fw_gev);
    finite_or_zero(trig_in.emf_energy_bw_gev);
    finite_or_zero(trig_in.hcal_energy_gev);
    finite_or_zero(trig_in.visible_energy_gev);
    finite_or_zero(trig_in.max_track_p_gev);

    out.trigger_decision = reco::trigger::evaluate_trigger(trig_in);
  }

  return out;
}

}  // namespace delphipp::pipeline
