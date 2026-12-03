// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#include "delphipp/dst/dst_writer.hpp"
#include "delphipp/dst/energy_flow.hpp"
#include "delphipp/dst/short_dst.hpp"
#include "delphipp/helix.hpp"
#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/magnetic_field.hpp"
#include "delphipp/pipeline/event_pipeline.hpp"
#include "delphipp/reco/had.hpp"
#include "delphipp/reco/hpc.hpp"
#include "delphipp/reco/id.hpp"
#include "delphipp/reco/od.hpp"
#include "delphipp/reco/pid/electron_id.hpp"
#include "delphipp/reco/pid/hadron_id.hpp"
#include "delphipp/reco/tpc.hpp"
#include "delphipp/reco/vd.hpp"
#include "delphipp/sim/fz_event_writer.hpp"

namespace {

constexpr float kPi = std::numbers::pi_v<float>;
constexpr float kTwoPi = 2.0f * kPi;

void check_cond(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "test_pid_calo_ownership FAILED at line " << line << ": "
              << expr << '\n';
    std::abort();
  }
}

#define CHECK(expr) check_cond((expr), #expr, __LINE__)

float norm_phi(float phi) noexcept {
  while (phi < 0.0f) phi += kTwoPi;
  while (phi >= kTwoPi) phi -= kTwoPi;
  return phi;
}

float wrap_dphi(float a, float b) noexcept {
  float d = a - b;
  while (d > kPi) d -= kTwoPi;
  while (d < -kPi) d += kTwoPi;
  return d;
}

std::int32_t ascii_to_word(const char s[4]) noexcept {
  return static_cast<std::int32_t>(
      (static_cast<std::uint32_t>(static_cast<unsigned char>(s[0])) << 24) |
      (static_cast<std::uint32_t>(static_cast<unsigned char>(s[1])) << 16) |
      (static_cast<std::uint32_t>(static_cast<unsigned char>(s[2])) << 8) |
      static_cast<std::uint32_t>(static_cast<unsigned char>(s[3])));
}

delphipp::io::ParsedZebraBank make_bank(const char idh[4],
                                        std::int32_t orig_addr,
                                        std::int32_t nl,
                                        std::int32_t ns,
                                        const std::vector<std::int32_t>& links,
                                        const std::vector<std::int32_t>& words,
                                        std::int32_t next_link = 0,
                                        std::int32_t up_link = 0) {
  delphipp::io::ParsedZebraBank b;
  b.idh = idh;
  b.idh_raw = ascii_to_word(idh);
  b.orig_addr = orig_addr;
  b.nl = nl;
  b.ns = ns;
  b.nd = static_cast<std::int32_t>(words.size());
  b.next_link = next_link;
  b.up_link = up_link;
  b.links = links;
  b.iwords = words;
  b.fwords.reserve(words.size());
  for (const auto w : words) {
    b.fwords.push_back(std::bit_cast<float>(static_cast<std::uint32_t>(w)));
  }
  return b;
}

std::vector<std::int32_t> wrap_blocklet(std::int32_t det_id,
                                        const std::vector<std::int32_t>& payload) {
  std::vector<std::int32_t> out;
  out.reserve(4u + payload.size());
  out.push_back(static_cast<std::int32_t>(4u + payload.size()));
  out.push_back(static_cast<std::int32_t>(static_cast<std::uint32_t>(det_id) << 8));
  out.push_back(0);
  out.push_back(0);
  out.insert(out.end(), payload.begin(), payload.end());
  return out;
}

std::vector<std::int32_t> wrap_hac_blocklet(const std::vector<std::int32_t>& payload) {
  std::vector<std::int32_t> out;
  out.reserve(5u + payload.size());
  out.push_back(static_cast<std::int32_t>(5u + payload.size()));
  out.push_back(static_cast<std::int32_t>(
      static_cast<std::uint32_t>(delphipp::reco::had::kDetectorId) << 8));
  out.push_back(0x5A5A);
  out.push_back(0);
  out.insert(out.end(), payload.begin(), payload.end());
  out.push_back(0);
  return out;
}

void encode_vd_rphi_hit(float r_cm,
                        float phi_rad,
                        std::int32_t layer_0,
                        std::int32_t mod_0,
                        std::vector<std::int32_t>& out) {
  const float mod_phi = (static_cast<float>(mod_0) + 0.5f) * (kTwoPi / 24.0f);
  const float dphi = norm_phi(phi_rad - mod_phi);
  const auto strip = static_cast<std::uint32_t>(
      std::clamp<long long>(std::llround(dphi * r_cm / 0.0050f), 0LL, 1023LL));
  const std::uint32_t w = (0u << 25) |
                          (static_cast<std::uint32_t>(layer_0) << 23) |
                          (static_cast<std::uint32_t>(mod_0) << 18) |
                          (strip << 8) | 60u;
  out.push_back(static_cast<std::int32_t>(w));
}

void encode_id_hit(float r_cm,
                   float phi_rad,
                   std::int32_t wire_0,
                   std::int32_t sec_0,
                   std::vector<std::int32_t>& out) {
  const float sec_phi = (static_cast<float>(sec_0) + 0.5f) * (kTwoPi / 24.0f);
  const float dphi = wrap_dphi(phi_rad, sec_phi);
  const std::uint32_t lr_bit = (dphi < 0.0f) ? 1u : 0u;
  const float drift_cm = std::fabs(dphi) * r_cm;
  const auto tdc = static_cast<std::uint32_t>(
      std::clamp<long long>(std::llround((drift_cm / 0.0040f) / 2.0f), 1LL, 1023LL));
  const std::uint32_t w = (lr_bit << 20) |
                          (static_cast<std::uint32_t>(sec_0) << 15) |
                          (static_cast<std::uint32_t>(wire_0) << 10) | tdc;
  out.push_back(static_cast<std::int32_t>(w));
}

void encode_tpc_hit(std::int32_t sec_0,
                    std::int32_t row_0,
                    float z_cm,
                    std::uint32_t charge_adc,
                    float abst0_bins,
                    std::vector<std::int32_t>& out) {
  const std::uint32_t endplate = (z_cm < 0.0f) ? 1u : 0u;
  const delphipp::reco::tpc::TpcCalibration calib{.abst0_bins = abst0_bins};
  const float drift_dist = std::max(0.0f, calib.endplate_z_cm - std::fabs(z_cm));
  const float drift_us = drift_dist / calib.drift_velocity_cm_per_us;
  const auto time_bin = static_cast<std::uint32_t>(std::clamp<long long>(
      std::llround(abst0_bins + drift_us / calib.time_bin_us), 2LL, 511LL));
  const std::uint32_t w = (endplate << 28) |
                          (static_cast<std::uint32_t>(sec_0) << 24) |
                          (static_cast<std::uint32_t>(row_0) << 20) |
                          (time_bin << 8) | std::clamp<std::uint32_t>(charge_adc, 1u, 255u);
  out.push_back(static_cast<std::int32_t>(w));
}

void encode_od_plank(std::int32_t plank_0,
                     float z_cm,
                     std::vector<std::int32_t>& out) {
  constexpr double kTMidNs = 64.0;
  const double dt_ns = static_cast<double>(z_cm) / 20.0;
  const auto tdc_a = static_cast<std::uint32_t>(
      std::clamp<long long>(std::llround((kTMidNs - dt_ns) / 0.5), 1LL, 255LL));
  const auto tdc_c = static_cast<std::uint32_t>(
      std::clamp<long long>(std::llround((kTMidNs + dt_ns) / 0.5), 1LL, 255LL));
  for (std::uint32_t lay = 0; lay < 3u; ++lay) {
    const std::uint32_t w = (static_cast<std::uint32_t>(plank_0) << 19) |
                            (lay << 16) | (tdc_c << 8) | tdc_a;
    out.push_back(static_cast<std::int32_t>(w));
  }
}

void encode_hpc_shower(std::int32_t z_ring,
                       std::int32_t phi_idx,
                       float z_cm,
                       float energy_gev,
                       float theta_rad,
                       std::vector<std::int32_t>& out) {
  const float base_z = -210.0f + (static_cast<float>(z_ring) + 0.5f) * 84.0f;
  const auto time_bin = static_cast<std::uint32_t>(
      std::clamp<long long>(std::llround((z_cm - base_z) / 0.0432f), 0LL, 511LL));
  const std::int32_t mod_0 = z_ring * 24 + phi_idx;
  const auto profile =
      delphipp::reco::pid::expected_hpc_em_profile(energy_gev, theta_rad, z_cm);
  for (std::size_t lay = 0; lay < 9; ++lay) {
    std::int32_t adc_rem =
        static_cast<std::int32_t>(std::lround(profile[lay] / 0.025f));
    while (adc_rem > 0) {
      const std::int32_t chunk = std::min<std::int32_t>(adc_rem, 255);
      const std::uint32_t w = (static_cast<std::uint32_t>(mod_0) << 21) |
                              (static_cast<std::uint32_t>(lay) << 17) |
                              (time_bin << 8) | static_cast<std::uint32_t>(chunk);
      out.push_back(static_cast<std::int32_t>(w));
      adc_rem -= chunk;
    }
  }
}

void encode_hac_cluster(std::int32_t itheta,
                        std::int32_t iphi,
                        float energy_gev,
                        std::vector<std::int32_t>& out) {
  const std::int32_t adc_tot =
      static_cast<std::int32_t>(std::lround(energy_gev / 0.17f));
  std::int32_t rem = std::max(adc_tot, 2);
  while (rem > 0) {
    const std::int32_t chunk = std::min<std::int32_t>(rem, 255);
    const std::uint32_t w = (0u << 24) |
                            (static_cast<std::uint32_t>(iphi) << 16) |
                            (static_cast<std::uint32_t>(itheta) << 8) |
                            static_cast<std::uint32_t>(chunk);
    out.push_back(static_cast<std::int32_t>(w));
    rem -= chunk;
  }
}

struct HepmcParticleRow {
  std::int32_t id = 0;
  std::int32_t pdg = 0;
  double px = 0.0;
  double py = 0.0;
  double pz = 0.0;
  double energy = 0.0;
  double mass = 0.0;
};

std::vector<HepmcParticleRow> parse_hepmc_particles(const std::string& hepmc) {
  std::vector<HepmcParticleRow> rows;
  std::istringstream iss(hepmc);
  std::string line;
  while (std::getline(iss, line)) {
    if (line.size() > 2 && line[0] == 'P' && line[1] == ' ') {
      std::istringstream ls(line);
      char tag = 0;
      int parent_vtx = 0;
      int status = 0;
      HepmcParticleRow r{};
      ls >> tag >> r.id >> parent_vtx >> r.pdg >> r.px >> r.py >> r.pz >> r.energy >>
          r.mass >> status;
      CHECK(!ls.fail());
      rows.push_back(r);
    }
  }
  return rows;
}

delphipp::io::ParsedFzEvent build_top_event(
    std::int32_t run,
    std::int32_t event,
    const std::vector<std::pair<std::size_t, std::pair<const char*, std::vector<std::int32_t>>>>&
        partitions) {
  delphipp::io::ParsedFzEvent ev;
  ev.run_number = run;
  ev.event_number = event;
  ev.has_header_event_number = true;
  ev.top_bank = "TOP ";

  constexpr std::int32_t kRawAddr = 500;
  constexpr std::int32_t kTopAddr = 600;
  std::vector<std::int32_t> raw_links(22, 0);

  std::int32_t addr = 100;
  for (const auto& [slot, spec] : partitions) {
    const std::int32_t rawd_addr = addr;
    const std::int32_t pmb_addr = addr + 10;
    addr += 20;
    ev.banks.push_back(
        make_bank("RAWD", rawd_addr, 0, 0, {}, spec.second, 0, pmb_addr));
    ev.banks.push_back(make_bank(
        spec.first, pmb_addr, 5, 5, {0, 0, 0, 0, rawd_addr}, {15, 0}, 0, kRawAddr));
    raw_links[slot - 1u] = pmb_addr;
  }

  ev.banks.push_back(
      make_bank("RAW ", kRawAddr, 22, 22, raw_links, {15, 0}, 0, kTopAddr));
  ev.banks.push_back(
      make_bank("TOP ", kTopAddr, 7, 7, {kRawAddr, 0, 0, 0, 0, 0, 0}, {1}));
  return ev;
}

}  // namespace

int main() {
  using namespace delphipp;

  MagneticField bfield;
  bfield.load_delphi_map();
  const float bz = bfield.evaluate({0.0f, 0.0f, 0.0f}).bz;
  constexpr float kAbst0 = 1.10208f;
  pipeline::EventReconstructionPipeline pipe(bfield, kAbst0);

  // =========================================================================
  // Fixture 1 (Issue #14): Reader-backed FZ event where PID refinement changes
  // charged hypothesis (Pion -> Proton via TPC dE/dx, and Pion -> Electron via
  // HPC profile + dE/dx even with E/p < 0.75), plus an unmatched HAC cluster.
  // =========================================================================
  {
    // Track 1: positive proton at p ~ 0.90 GeV/c, theta = 1.45, crossing TPC
    // row 5 (r = 60 cm) at sector 0 center phi = 0.5236 rad, with TPC dE/dx =
    // 1.70 MIP (charge = 68). Naive classify_charged sees no muon/ECAL/RICH ->
    // Pion (m = 0.13957), while identify_hadron refines it to Proton (m = 0.938272).
    const float p_prot = 0.90f;
    const float th_prot = 1.45f;
    const float pt_prot = p_prot * std::sin(th_prot);
    const float inv_r_prot = +bz / pt_prot;
    const float phi0_prot = 0.5236f - 0.5f * inv_r_prot * 60.0f;
    const PerigeeTrack trk_prot{
        .eps = 0.0f,
        .z0 = 0.0f,
        .theta = th_prot,
        .phi0 = phi0_prot,
        .inv_r = inv_r_prot,
    };

    std::vector<std::int32_t> vd_words;
    for (int l = 0; l < 3; ++l) {
      const float r = reco::vd::kLayerRadiiCm[static_cast<std::size_t>(l)];
      const auto pt = propagate_to_cylinder(trk_prot, r);
      CHECK(pt.has_value());
      encode_vd_rphi_hit(r, std::atan2(pt->xyz[1], pt->xyz[0]), l, 1, vd_words);
    }
    std::vector<std::int32_t> id_words;
    for (int w = 0; w < 4; ++w) {
      const float r = 11.8f + static_cast<float>(w) * (10.5f / 23.0f);
      const auto pt = propagate_to_cylinder(trk_prot, r);
      CHECK(pt.has_value());
      encode_id_hit(r, std::atan2(pt->xyz[1], pt->xyz[0]), w, 1, id_words);
    }
    std::vector<std::int32_t> tpc_words;
    for (int sample = 0; sample < 8; ++sample) {
      const auto pt = propagate_to_cylinder(trk_prot, 60.0f);
      CHECK(pt.has_value());
      // charge = 68 -> dedx_sample = 1.70 MIP (consistent with 0.90 GeV proton)
      encode_tpc_hit(0, 5, pt->xyz[2], 68u, kAbst0, tpc_words);
    }

    // Track 2: negative electron at p = 10.0 GeV/c, theta chosen to match OD
    // z = 15.0 cm (exact 0.5 ns TDC bin difference) at r_od = 199.25 cm, aimed
    // at HPC module phi_idx = 14 (center = 14.5 * 2*pi/24 = 3.796 rad) with
    // asymmetric radiative E_hpc = 7.3 GeV (E/p = 0.73 < 0.75).
    // Naive classify_charged sees E/p <= 0.75 -> Pion, while identify_electron
    // refines it to Electron using 9-layer HPC EM shower profile + spatial match.
    const float p_ele = 10.0f;
    const float th_ele = std::atan2(199.25f, 15.0f);
    const float pt_ele = p_ele * std::sin(th_ele);
    const float inv_r_ele = -bz / pt_ele;
    const float phi_hpc_ele = 14.5f * (kTwoPi / 24.0f);
    const float phi0_ele = phi_hpc_ele - 0.5f * inv_r_ele * 199.25f;
    const PerigeeTrack trk_ele{
        .eps = 0.0f,
        .z0 = 0.0f,
        .theta = th_ele,
        .phi0 = phi0_ele,
        .inv_r = inv_r_ele,
    };
    for (int l = 0; l < 3; ++l) {
      const float r = reco::vd::kLayerRadiiCm[static_cast<std::size_t>(l)];
      const auto pt = propagate_to_cylinder(trk_ele, r);
      CHECK(pt.has_value());
      encode_vd_rphi_hit(r, std::atan2(pt->xyz[1], pt->xyz[0]), l, 13, vd_words);
    }
    for (int w = 0; w < 6; ++w) {
      const float r = 11.8f + static_cast<float>(w) * (10.5f / 23.0f);
      const auto pt = propagate_to_cylinder(trk_ele, r);
      CHECK(pt.has_value());
      encode_id_hit(r, std::atan2(pt->xyz[1], pt->xyz[0]), w, 14, id_words);
    }
    std::vector<std::int32_t> od_words;
    encode_od_plank(14, 15.0f, od_words);

    std::vector<std::int32_t> hpc_words;
    const float z_hpc_ele = 15.0f * (225.0f / 199.25f);
    encode_hpc_shower(2, 14, z_hpc_ele, 7.4f, th_ele, hpc_words);

    // Unmatched neutral HAC cluster far from both tracks (iphi = 48 -> phi ~ pi)
    // wait: Track 2 is at phi ~ 3.796; put HAC at iphi = 25 -> phi ~ 1.67 rad
    std::vector<std::int32_t> hac_words;
    encode_hac_cluster(28, 25, 8.5f, hac_words);

    const auto raw_ev = build_top_event(
        -47014, 14,
        {
            {6, {"RVD ", wrap_blocklet(reco::vd::kDetectorId, vd_words)}},
            {7, {"RID ", wrap_blocklet(reco::id::kDetectorId, id_words)}},
            {8, {"RTPC", wrap_blocklet(reco::tpc::kDetectorId, tpc_words)}},
            {10, {"ROD ", wrap_blocklet(reco::od::kDetectorId, od_words)}},
            {11, {"RHPC", wrap_blocklet(reco::hpc::kDetectorId, hpc_words)}},
            {13, {"RHAC", wrap_hac_blocklet(hac_words)}},
        });

    // Serialize through CERNLIB FZ writer and read back via parse_fz_stream
    std::stringstream ss(std::ios::in | std::ios::out | std::ios::binary);
    const std::vector<io::ParsedFzEvent> stream_evs = {raw_ev};
    const std::size_t nbytes = sim::write_cernlib_fz_stream(ss, stream_evs);
    CHECK(nbytes > 0u);
    ss.seekg(0);
    const auto parsed = io::parse_fz_stream(ss);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.events.size() == 1u);

    const auto out = pipe.reconstruct_event(parsed.events[0]);
    CHECK(out.dst_event.particles.size() == 3u);

    bool found_proton = false;
    bool found_electron = false;
    bool found_neutral_had = false;
    double sum_particle_e = 0.0;
    double sum_px = 0.0, sum_py = 0.0, sum_pz = 0.0;

    for (const auto& ptcl : out.dst_event.particles) {
      const double p2 = static_cast<double>(ptcl.px) * ptcl.px +
                        static_cast<double>(ptcl.py) * ptcl.py +
                        static_cast<double>(ptcl.pz) * ptcl.pz;
      const double pmag = std::sqrt(p2);
      const double e = static_cast<double>(ptcl.energy);
      sum_particle_e += e;
      sum_px += static_cast<double>(ptcl.px);
      sum_py += static_cast<double>(ptcl.py);
      sum_pz += static_cast<double>(ptcl.pz);

      if (ptcl.charge > 0) {
        CHECK(ptcl.pid == dst::ParticleTag::Proton);
        found_proton = true;
        const double m_p = static_cast<double>(dst::particle_mass_gev(dst::ParticleTag::Proton));
        const double e_expected = std::hypot(pmag, m_p);
        const double e_naive_pion =
            std::hypot(pmag, static_cast<double>(dst::particle_mass_gev(dst::ParticleTag::Pion)));
        CHECK(std::fabs(e - e_expected) < 1e-4);
        CHECK(std::fabs(e - e_naive_pion) > 0.25);  // strictly updated from naive pion mass
        CHECK(std::fabs((e * e - p2) - m_p * m_p) < 1e-3);
      } else if (ptcl.charge < 0) {
        if (ptcl.pid != dst::ParticleTag::Electron) {
          std::cerr << "Electron diagnostic: pid=" << static_cast<int>(ptcl.pid)
                    << " pmag=" << pmag << " ecal=" << ptcl.ecal_energy_gev
                    << " hcal=" << ptcl.hcal_energy_gev
                    << " dedx=" << ptcl.tpc_dedx << '\n';
          for (std::size_t ti = 1; ti <= out.tanagra.tkr_count(); ++ti) {
            const auto* tk = out.tanagra.get_tkr(static_cast<TanagraId>(ti));
            if (tk != nullptr) {
              std::cerr << "  TKR[" << ti << "] q=" << tk->charge
                        << " eps=" << tk->perigee_params[0]
                        << " z0=" << tk->perigee_params[1]
                        << " th=" << tk->perigee_params[2]
                        << " phi0=" << tk->perigee_params[3]
                        << " inv_r=" << tk->perigee_params[4] << '\n';
              if (tk->charge < 0) {
                const PerigeeTrack trk{
                    .eps = tk->perigee_params[0],
                    .z0 = tk->perigee_params[1],
                    .theta = tk->perigee_params[2],
                    .phi0 = tk->perigee_params[3],
                    .inv_r = tk->perigee_params[4],
                };
                for (const auto hid : out.tanagra.list_ter(reco::hpc::kDetectorId)) {
                  const auto* hter = out.tanagra.get_ter(hid);
                  if (hter != nullptr && hter->fwords.size() >= 4) {
                    const float hr = hter->fwords[0];
                    const float hphi = hter->fwords[1] / hr;
                    const float hz = hter->fwords[2];
                    const auto ex = propagate_to_cylinder(trk, hr);
                    if (ex.has_value()) {
                      const float dz = ex->xyz[2] - hz;
                      const float dphi_pos = wrap_dphi(std::atan2(ex->xyz[1], ex->xyz[0]), hphi);
                      const float dphi_dir = wrap_dphi(std::atan2(ex->dir[1], ex->dir[0]), hphi);
                      const auto el_dbg = reco::pid::identify_electron(reco::pid::ElectronIdInput{
                          .momentum_gev = static_cast<float>(pmag),
                          .charge = tk->charge,
                          .theta_rad = trk.theta,
                          .ecal_energy_gev = ptcl.ecal_energy_gev,
                          .hcal_energy_gev = ptcl.hcal_energy_gev,
                          .hpc_layer_energy_gev = reco::pid::expected_hpc_em_profile(
                              ptcl.ecal_energy_gev, trk.theta, hz),
                          .hpc_z_cm = hz,
                          .delta_z_cm = dz,
                          .delta_phi_pos_rad = dphi_pos,
                          .delta_phi_dir_rad = dphi_dir,
                          .tpc_dedx = ptcl.tpc_dedx,
                          .tpc_num_wires = 0,
                      });
                      std::cerr << "  HPC hr=" << hr << " hphi=" << hphi << " hz=" << hz
                                << " dz=" << dz << " dphi_pos=" << dphi_pos
                                << " dphi_dir=" << dphi_dir
                                << " match=" << el_dbg.passes_track_match
                                << " peop=" << el_dbg.prob_e_over_p
                                << " pfit=" << el_dbg.prob_shower_fit
                                << " phpc=" << el_dbg.prob_hpc
                                << " tag=" << static_cast<int>(el_dbg.tag) << '\n';
                    }
                  }
                }
              }
            }
          }
        }
        CHECK(ptcl.pid == dst::ParticleTag::Electron);
        found_electron = true;
        const double m_e = static_cast<double>(dst::particle_mass_gev(dst::ParticleTag::Electron));
        const double e_expected = std::hypot(pmag, m_e);
        CHECK(std::fabs(e - e_expected) < 1e-4);
      } else {
        CHECK(ptcl.pid == dst::ParticleTag::NeutralHadron);
        found_neutral_had = true;
        // Massless calorimeter-cluster convention: |p| == E
        CHECK(std::fabs(e - pmag) < 1e-4);
      }
    }
    CHECK(found_proton);
    CHECK(found_electron);
    CHECK(found_neutral_had);

    // visible_energy_gev and event_shape.visible_mass_gev match finalized 4-vectors
    CHECK(std::fabs(static_cast<double>(out.dst_event.visible_energy_gev) - sum_particle_e) <
          1e-3);
    const double expected_vis_mass = std::sqrt(std::max(
        0.0, sum_particle_e * sum_particle_e -
                 (sum_px * sum_px + sum_py * sum_py + sum_pz * sum_pz)));
    CHECK(std::fabs(static_cast<double>(out.event_shape.visible_mass_gev) -
                    expected_vis_mass) < 1e-2);
    double jet_e_sum = 0.0;
    for (const auto& j : out.jets) {
      jet_e_sum += static_cast<double>(j.energy);
    }
    CHECK(std::fabs(jet_e_sum - sum_particle_e) < 1e-3);

    // HepMC3 export consistency: PDG sign, 4-vector, and non-zero charged rest masses
    std::ostringstream hm_ss;
    dst::write_hepmc3_header(hm_ss);
    dst::write_hepmc3_event(hm_ss, out.dst_event);
    dst::write_hepmc3_footer(hm_ss);
    const auto hm_rows = parse_hepmc_particles(hm_ss.str());
    CHECK(hm_rows.size() == 3u);

    bool hm_proton = false;
    bool hm_electron = false;
    bool hm_nhad = false;
    for (const auto& r : hm_rows) {
      if (r.pdg == 2212) {
        hm_proton = true;
        CHECK(std::fabs(r.mass - 0.938272) < 1e-5);
        const double p2 = r.px * r.px + r.py * r.py + r.pz * r.pz;
        CHECK(std::fabs((r.energy * r.energy - p2) - r.mass * r.mass) < 2e-3);
      } else if (r.pdg == 11) {
        hm_electron = true;
        CHECK(std::fabs(r.mass - 0.000511) < 1e-6);
        const double p2 = r.px * r.px + r.py * r.py + r.pz * r.pz;
        CHECK(std::fabs(r.energy - std::hypot(std::sqrt(p2), r.mass)) < 2e-3);
      } else if (r.pdg == 130) {
        hm_nhad = true;
        CHECK(std::fabs(r.mass) < 1e-6);
        const double pmag = std::sqrt(r.px * r.px + r.py * r.py + r.pz * r.pz);
        CHECK(std::fabs(r.energy - pmag) < 2e-3);
      }
    }
    CHECK(hm_proton && hm_electron && hm_nhad);
  }

  // =========================================================================
  // Fixture 2 (Issue #19): Two nearby tracks + ONE compatible HPC shower
  // + ONE genuinely unmatched HAC shower.
  // Verify exclusive cluster ownership, no double-counting, provenance,
  // and exact cluster energy conservation.
  // =========================================================================
  {
    const float th = std::atan2(199.25f, 15.0f);

    // Track A: p = 2.5 GeV/c, q = +1, crossing TPC row 5 (r = 60 cm) at sector 0
    // center phi = 0.5236 rad and bending to phi ~ 0.6446 rad at HPC (r = 228 cm,
    // module center 0.6545 rad, delta_phi_pos ~ -0.010 rad < 0.03 rad).
    const float inv_r_a = +bz / (2.5f * std::sin(th));
    const float phi_a = 0.5236f - 0.5f * inv_r_a * 60.0f;
    const PerigeeTrack trk_a{
        .eps = 0.0f,
        .z0 = 0.0f,
        .theta = th,
        .phi0 = phi_a,
        .inv_r = inv_r_a,
    };
    // Track B: phi0 = 0.850 (VD mod 2 + ID sec 3 + OD plank 3), q = -1, p = 15 GeV
    // Separated from Track A by > 0.32 rad (> 0.28 TrackCluster window), yet
    // BOTH Track A and Track B lie within < 0.25 rad of the HPC shower at phi = 0.6545!
    const float phi_b = 0.850f;
    const PerigeeTrack trk_b{
        .eps = 0.0f,
        .z0 = 0.0f,
        .theta = th,
        .phi0 = phi_b,
        .inv_r = -bz / (15.0f * std::sin(th)),
    };

    std::vector<std::int32_t> vd_words;
    for (int l = 0; l < 3; ++l) {
      const float r = reco::vd::kLayerRadiiCm[static_cast<std::size_t>(l)];
      const auto pa = propagate_to_cylinder(trk_a, r);
      const auto pb = propagate_to_cylinder(trk_b, r);
      CHECK(pa.has_value() && pb.has_value());
      encode_vd_rphi_hit(r, std::atan2(pa->xyz[1], pa->xyz[0]), l, 1, vd_words);
      encode_vd_rphi_hit(r, std::atan2(pb->xyz[1], pb->xyz[0]), l, 2, vd_words);
    }

    std::vector<std::int32_t> tpc_words;
    for (int sample = 0; sample < 8; ++sample) {
      const auto pa = propagate_to_cylinder(trk_a, 60.0f);
      CHECK(pa.has_value());
      encode_tpc_hit(0, 5, pa->xyz[2], 52u, kAbst0, tpc_words);
    }

    std::vector<std::int32_t> id_words;
    for (int w = 0; w < 6; ++w) {
      const float r = 11.8f + static_cast<float>(w) * (10.5f / 23.0f);
      const auto pb = propagate_to_cylinder(trk_b, r);
      CHECK(pb.has_value());
      encode_id_hit(r, std::atan2(pb->xyz[1], pb->xyz[0]), w, 3, id_words);
    }

    std::vector<std::int32_t> od_words;
    encode_od_plank(3, 15.0f, od_words);

    // ONE compatible HPC shower in module (z_ring=2, phi_idx=2 -> phi = 0.6545 rad):
    // Track A extrapolates directly into this module (dphi_pos < 0.015), while
    // Track B is at phi ~ 0.850 (compatible within 0.25 rad, but farther at dphi_pos ~ 0.17).
    std::vector<std::int32_t> hpc_words;
    encode_hpc_shower(2, 2, 15.0f * (225.0f / 199.25f), 2.4f, th, hpc_words);

    // ONE genuinely unmatched HAC shower far away (iphi = 48 -> phi ~ pi)
    std::vector<std::int32_t> hac_words;
    encode_hac_cluster(30, 48, 6.0f, hac_words);

    const auto calo_ev = build_top_event(
        -47014, 19,
        {
            {6, {"RVD ", wrap_blocklet(reco::vd::kDetectorId, vd_words)}},
            {7, {"RID ", wrap_blocklet(reco::id::kDetectorId, id_words)}},
            {8, {"RTPC", wrap_blocklet(reco::tpc::kDetectorId, tpc_words)}},
            {10, {"ROD ", wrap_blocklet(reco::od::kDetectorId, od_words)}},
            {11, {"RHPC", wrap_blocklet(reco::hpc::kDetectorId, hpc_words)}},
            {13, {"RHAC", wrap_hac_blocklet(hac_words)}},
        });

    std::stringstream ss(std::ios::in | std::ios::out | std::ios::binary);
    const std::vector<io::ParsedFzEvent> stream_evs = {calo_ev};
    CHECK(sim::write_cernlib_fz_stream(ss, stream_evs) > 0u);
    ss.seekg(0);
    const auto parsed = io::parse_fz_stream(ss);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.events.size() == 1u);

    const auto out = pipe.reconstruct_event(parsed.events[0]);
    CHECK(out.tracks_after_ambiguity == 2u);
    // Exactly 2 charged + 1 unmatched neutral HAC particle (no duplicate neutral!)
    CHECK(out.dst_event.particles.size() == 3u);
    CHECK(out.calo_cluster_provenance.size() == 2u);

    std::size_t charged_with_ecal = 0u;
    std::size_t charged_without_ecal = 0u;
    std::size_t neutral_count = 0u;
    std::int32_t owner_dst_id = -1;
    std::int32_t neutral_dst_id = -1;
    double dst_ecal_sum = 0.0;
    double dst_hcal_sum = 0.0;

    for (const auto& ptcl : out.dst_event.particles) {
      dst_ecal_sum += static_cast<double>(ptcl.ecal_energy_gev);
      dst_hcal_sum += static_cast<double>(ptcl.hcal_energy_gev);
      if (ptcl.charge != 0) {
        if (ptcl.ecal_energy_gev > 1.0f) {
          ++charged_with_ecal;
          owner_dst_id = ptcl.id;
          // Track A (charge +1, closer to phi = 0.6545) must claim the shower
          CHECK(ptcl.charge == +1);
          CHECK(ptcl.pid == dst::ParticleTag::Electron);
        } else {
          ++charged_without_ecal;
          CHECK(ptcl.ecal_energy_gev == 0.0f);
          CHECK(ptcl.charge == -1);
          CHECK(ptcl.pid == dst::ParticleTag::Pion);
        }
      } else {
        ++neutral_count;
        neutral_dst_id = ptcl.id;
        CHECK(ptcl.pid == dst::ParticleTag::NeutralHadron);
        CHECK(ptcl.ecal_energy_gev == 0.0f);
        CHECK(ptcl.hcal_energy_gev > 4.0f);
      }
    }

    CHECK(charged_with_ecal == 1u);
    CHECK(charged_without_ecal == 1u);
    CHECK(neutral_count == 1u);
    CHECK(owner_dst_id > 0);
    CHECK(neutral_dst_id > 0);

    // Verify provenance & exact energy conservation across clusters
    double cluster_ecal_sum = 0.0;
    double cluster_hcal_sum = 0.0;
    std::unordered_set<std::size_t> seen_clusters;
    for (const auto& prov : out.calo_cluster_provenance) {
      CHECK(seen_clusters.insert(prov.cluster_index).second);
      if (prov.is_ecal) {
        cluster_ecal_sum += static_cast<double>(prov.energy_gev);
        CHECK(prov.owner_track_id >= 0);
        CHECK(prov.dst_particle_id == owner_dst_id);
        CHECK(prov.match_score > 0.0f);
      } else {
        cluster_hcal_sum += static_cast<double>(prov.energy_gev);
        CHECK(prov.owner_track_id == -1);
        CHECK(prov.dst_particle_id == neutral_dst_id);
        CHECK(prov.match_score == 0.0f);
      }
    }
    CHECK(std::fabs(dst_ecal_sum - cluster_ecal_sum) < 1e-4);
    CHECK(std::fabs(dst_hcal_sum - cluster_hcal_sum) < 1e-4);
  }

  std::cout << "test_pid_calo_ownership: PASS\n";
  return 0;
}
