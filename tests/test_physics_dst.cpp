// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numbers>
#include <vector>

#include "delphipp/dst/dst_fix.hpp"
#include "delphipp/dst/energy_flow.hpp"
#include "delphipp/dst/event_assoc.hpp"
#include "delphipp/dst/root_writer.hpp"
#include "delphipp/dst/short_dst.hpp"
#include "delphipp/helix.hpp"
#include "delphipp/magnetic_field.hpp"
#include "delphipp/reco/stw.hpp"
#include "delphipp/reco/v0_finder.hpp"
#include "test_check.hpp"

namespace {

struct FourVec {
  double e = 0.0;
  double px = 0.0;
  double py = 0.0;
  double pz = 0.0;
};

FourVec boost_to_lab(const FourVec& p_rest,
                     const std::array<double, 3>& beta,
                     double gamma) noexcept {
  const double beta2 = beta[0] * beta[0] + beta[1] * beta[1] + beta[2] * beta[2];
  const double bp = beta[0] * p_rest.px + beta[1] * p_rest.py + beta[2] * p_rest.pz;
  const double factor = (beta2 > 1e-18 ? ((gamma - 1.0) / beta2) * bp : 0.0) + gamma * p_rest.e;
  return FourVec{
      .e = gamma * (p_rest.e + bp),
      .px = p_rest.px + factor * beta[0],
      .py = p_rest.py + factor * beta[1],
      .pz = p_rest.pz + factor * beta[2],
  };
}

delphipp::PerigeeTrack helix_from_vertex(const std::array<double, 3>& vtx_cm,
                                         const FourVec& p_lab,
                                         int charge,
                                         double bz_gev_per_cm,
                                         double& out_s_xy_cm) noexcept {
  const double pt = std::hypot(p_lab.px, p_lab.py);
  const double k = static_cast<double>(charge) * bz_gev_per_cm / pt;
  const double phi_v = std::atan2(p_lab.py, p_lab.px);
  const double theta = std::atan2(pt, p_lab.pz);

  // Perigee circle center from exact helix evaluation at s_xy:
  //   x(s) = -rho_c * sin(phi0) + (1/k)*sin(phi(s))
  //   y(s) = +rho_c * cos(phi0) - (1/k)*cos(phi(s))
  // where rho_c = eps + 1/k has the same sign as k for closest approach to (0, 0).
  const double xc = vtx_cm[0] - std::sin(phi_v) / k;
  const double yc = vtx_cm[1] + std::cos(phi_v) / k;
  const double rho_c = std::copysign(std::hypot(xc, yc), k);
  const double eps = rho_c - 1.0 / k;
  const double phi0 = std::atan2(-xc / rho_c, yc / rho_c);

  const double dphi = std::remainder(phi_v - phi0, 2.0 * std::numbers::pi);
  out_s_xy_cm = dphi / k;
  const double z0 = vtx_cm[2] - out_s_xy_cm / std::tan(theta);

  return delphipp::PerigeeTrack{
      .eps = static_cast<float>(eps),
      .z0 = static_cast<float>(z0),
      .theta = static_cast<float>(theta),
      .phi0 = static_cast<float>(phi0),
      .inv_r = static_cast<float>(k),
  };
}

}  // namespace

int main() {
  using namespace delphipp;

  // 1. Standalone ID Straw Tube (STW) detector raw unpacker -> element reconstruction -> TER
  {
    const std::vector<std::int32_t> raw_words = {
        7, 0, 0, 0,
        static_cast<std::int32_t>((0u << 16) | (20u << 8) | 12u),
        static_cast<std::int32_t>((2u << 16) | (20u << 8) | 18u),
        static_cast<std::int32_t>((4u << 16) | (20u << 8) | 24u),
    };
    const auto hits = reco::stw::unpack_raw_blocklet(raw_words);
    assert(hits.size() == 3);
    assert(hits[0].sector == 2);
    const auto elems = reco::stw::reconstruct_elements(hits);
    assert(elems.size() == 1);
    assert(elems[0].num_layers == 3);
    TanagraStore store;
    const auto ids = reco::stw::write_ter_banks(store, elems);
    assert(ids.size() == 1);
    assert(store.ter_count() == 1);
  }

  // 2. V0 / secondary vertex finder on exact displaced K_S^0 -> pi+ pi- (L = 10 cm)
  {
    MagneticField bf;
    bf.load_delphi_map();
    const float bz = bf.evaluate({0.0f, 0.0f, 0.0f}).bz;
    DELPHIPP_CHECK(std::fabs(bz / kFieldConvGeVPerCmT - 1.2f) < 1e-4f);

    constexpr double kMassKShort = 0.497611;
    constexpr double kMassPi = 0.139570;
    constexpr double kDecayLenCm = 10.0;

    // K_S^0 lab momentum from primary vertex (0, 0, 0) to displaced decay vertex
    const std::array<double, 3> p_ks{2.0, 0.6, 0.5};
    const double p_ks_mag = std::sqrt(p_ks[0] * p_ks[0] + p_ks[1] * p_ks[1] + p_ks[2] * p_ks[2]);
    const double e_ks = std::hypot(p_ks_mag, kMassKShort);
    const std::array<double, 3> beta{p_ks[0] / e_ks, p_ks[1] / e_ks, p_ks[2] / e_ks};
    const double gamma = e_ks / kMassKShort;
    const std::array<double, 3> v_decay{
        kDecayLenCm * p_ks[0] / p_ks_mag,
        kDecayLenCm * p_ks[1] / p_ks_mag,
        kDecayLenCm * p_ks[2] / p_ks_mag,
    };

    // Exact 2-body kinematics in K_S^0 rest frame -> Lorentz boost to lab frame
    const double e_star = 0.5 * kMassKShort;
    const double p_star = std::sqrt(e_star * e_star - kMassPi * kMassPi);
    const std::array<double, 3> raw_dir{-std::sin(0.3), std::cos(0.3), 0.35};
    const double dir_norm = std::sqrt(raw_dir[0] * raw_dir[0] +
                                      raw_dir[1] * raw_dir[1] +
                                      raw_dir[2] * raw_dir[2]);
    const std::array<double, 3> n_star{
        raw_dir[0] / dir_norm, raw_dir[1] / dir_norm, raw_dir[2] / dir_norm};

    const FourVec p_pos_rest{
        e_star, +p_star * n_star[0], +p_star * n_star[1], +p_star * n_star[2]};
    const FourVec p_neg_rest{
        e_star, -p_star * n_star[0], -p_star * n_star[1], -p_star * n_star[2]};

    const FourVec p_pos_lab = boost_to_lab(p_pos_rest, beta, gamma);
    const FourVec p_neg_lab = boost_to_lab(p_neg_rest, beta, gamma);

    double s_pos_cm = 0.0;
    double s_neg_cm = 0.0;
    const PerigeeTrack t_pos = helix_from_vertex(v_decay, p_pos_lab, +1, bz, s_pos_cm);
    const PerigeeTrack t_neg = helix_from_vertex(v_decay, p_neg_lab, -1, bz, s_neg_cm);
    DELPHIPP_CHECK(s_pos_cm > 0.0 && s_neg_cm > 0.0);

    // Verify both exact helices pass through the common displaced decay vertex
    const auto pt_pos = propagate_arc(t_pos, static_cast<float>(s_pos_cm));
    const auto pt_neg = propagate_arc(t_neg, static_cast<float>(s_neg_cm));
    for (int i = 0; i < 3; ++i) {
      DELPHIPP_CHECK(std::fabs(pt_pos.xyz[i] - static_cast<float>(v_decay[i])) < 1e-4f);
      DELPHIPP_CHECK(std::fabs(pt_neg.xyz[i] - static_cast<float>(v_decay[i])) < 1e-4f);
    }

    const std::vector<PerigeeTrack> tracks = {t_pos, t_neg};
    const std::vector<std::int32_t> charges = {+1, -1};
    const auto v0s = reco::tracking::find_v0_candidates(tracks, charges, bz);
    DELPHIPP_CHECK(v0s.size() == 1);
    DELPHIPP_CHECK(v0s[0].dca_cm < 0.25f);
    DELPHIPP_CHECK(v0s[0].decay_length_cm > 8.0f && v0s[0].decay_length_cm < 12.0f);
    const float vtx_err_cm = std::sqrt(
        std::pow(v0s[0].decay_xyz_cm[0] - static_cast<float>(v_decay[0]), 2.0f) +
        std::pow(v0s[0].decay_xyz_cm[1] - static_cast<float>(v_decay[1]), 2.0f) +
        std::pow(v0s[0].decay_xyz_cm[2] - static_cast<float>(v_decay[2]), 2.0f));
    DELPHIPP_CHECK(vtx_err_cm < 0.1f);
    DELPHIPP_CHECK(std::fabs(v0s[0].mass_kshort_gev - 0.497611f) < 0.03f);
    DELPHIPP_CHECK(v0s[0].best_hypothesis == reco::tracking::V0Hypothesis::KShort);
  }

  // 3. Durham jet clustering & event shape (thrust, visible mass, y_32) on Z -> q qbar
  {
    std::vector<dst::DstParticle> ev_particles = {
        {.id = 1, .charge = +1, .px = 20.0f, .py = 1.0f, .pz = 0.5f, .energy = 20.03f},
        {.id = 2, .charge = 0,  .px = 25.0f, .py = -0.8f, .pz = -0.4f, .energy = 25.02f},
        {.id = 3, .charge = -1, .px = -22.0f, .py = -0.6f, .pz = 0.2f, .energy = 22.01f},
        {.id = 4, .charge = 0,  .px = -23.0f, .py = 0.4f, .pz = -0.3f, .energy = 23.01f},
    };
    const auto jets = dst::cluster_durham_jets(ev_particles, 0.01f, 2);
    assert(jets.size() == 2);
    const auto shape = dst::compute_event_shape(ev_particles);
    assert(shape.thrust > 0.95f);
    assert(shape.visible_mass_gev > 89.0f && shape.visible_mass_gev < 92.0f);
    assert(shape.missing_pt_gev < 0.5f);

    // 4. MC truth-to-reco association
    const auto matches = dst::associate_particles(ev_particles, ev_particles);
    assert(matches.size() == 4);
    for (const auto& m : matches) {
      assert(m.reco_idx == m.truth_idx);
      assert(m.delta_r < 1e-4f);
    }

    // 5. Post-DELANA DSTFIX / ECORR scaling & noise pruning
    dst::DstEvent dst_ev;
    dst_ev.particles = ev_particles;
    dst_ev.particles.push_back(
        dst::DstParticle{.id = 5, .charge = 0, .px = 0.02f, .py = 0.0f, .pz = 0.0f,
                         .energy = 0.02f, .pid = dst::ParticleTag::Photon});
    dst::apply_dst_fixes(dst_ev, dst::DstFixConfig{.ecal_scale = 1.05f, .tpc_z_shift_cm = 0.0232f,
                                                   .min_neutral_energy_gev = 0.10f});
    assert(dst_ev.particles.size() == 4);  // noise cluster pruned
    assert(std::fabs(dst_ev.particles[0].impact_z_cm - 0.0232f) < 1e-5f);
    assert(std::fabs(dst_ev.particles[1].energy - 25.02f * 1.05f) < 1e-2f);
    assert(dst_ev.visible_energy_gev > 90.0f);

    // 6. Optional native ROOT writer contract check
    dst::RootTreeWriter rw;
    DELPHIPP_CHECK(!rw.is_open());
    if (!dst::RootTreeWriter::is_available()) {
      std::string err;
      DELPHIPP_CHECK(!rw.open("should_not_create.root", &err));
      DELPHIPP_CHECK(err.find("DELPHIPP_WITH_ROOT") != std::string::npos);
    }
  }

  std::cout << "test_physics_dst: PASS\n";
  return 0;
}
