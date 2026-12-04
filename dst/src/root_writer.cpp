// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/dst/root_writer.hpp"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include "delphipp/dst/dst_writer.hpp"

#ifdef DELPHIPP_WITH_ROOT
#include <TFile.h>
#include <TTree.h>
#endif

namespace delphipp::dst {

#ifdef DELPHIPP_WITH_ROOT

namespace {

float finite_or(float v, float fallback) noexcept {
  return std::isfinite(v) ? v : fallback;
}

}  // namespace

struct RootTreeWriter::Impl {
  std::unique_ptr<TFile> file;
  TTree* tree = nullptr;  // owned by `file` while open
  bool open_ok = false;

  // Event scalars
  std::int32_t run = 0;
  std::int32_t event = 0;
  float ecm_gev = 91.2f;
  float pv_x = 0.0f;
  float pv_y = 0.0f;
  float pv_z = 0.0f;
  float visible_energy_gev = 0.0f;
  float btag_significance_sum = 0.0f;
  std::int32_t is_bhabha = 0;
  std::int32_t n_particles = 0;
  std::int32_t n_jets = 0;
  std::int32_t n_v0 = 0;
  float thrust = 0.5f;
  float y_cut_3to2 = 0.0f;
  float p_event_btag = 1.0f;
  std::int32_t t1_accept = 0;
  std::int32_t t2_accept = 0;
  std::int32_t t3_accept = 0;
  std::int32_t t4_accept = 0;
  std::int32_t raw_blocklets = 0;
  std::int32_t zebra_banks = 0;

  // Jagged per-particle branches
  std::vector<std::int32_t> part_id;
  std::vector<std::int32_t> part_charge;
  std::vector<std::int32_t> part_pdg;
  std::vector<float> part_px;
  std::vector<float> part_py;
  std::vector<float> part_pz;
  std::vector<float> part_e;
  std::vector<float> part_m;
  std::vector<float> part_impact_rphi_cm;
  std::vector<float> part_impact_z_cm;
  std::vector<float> part_ecal_gev;
  std::vector<float> part_hcal_gev;
  std::vector<float> part_tpc_dedx;
  std::vector<std::int32_t> part_muon_tag;

  // Jagged jet branches
  std::vector<float> jet_px;
  std::vector<float> jet_py;
  std::vector<float> jet_pz;
  std::vector<float> jet_e;
  std::vector<std::int32_t> jet_n_constituents;

  // Jagged V0 branches
  std::vector<float> v0_mass_ks;
  std::vector<float> v0_mass_lambda;
  std::vector<float> v0_dca_cm;
  std::vector<float> v0_decay_length_cm;
  std::vector<std::int32_t> v0_hypothesis;

  void bind_branches() {
    tree->Branch("run", &run);
    tree->Branch("event", &event);
    tree->Branch("ecm_gev", &ecm_gev);
    tree->Branch("pv_x", &pv_x);
    tree->Branch("pv_y", &pv_y);
    tree->Branch("pv_z", &pv_z);
    tree->Branch("visible_energy_gev", &visible_energy_gev);
    tree->Branch("btag_significance_sum", &btag_significance_sum);
    tree->Branch("is_bhabha", &is_bhabha);
    tree->Branch("n_particles", &n_particles);
    tree->Branch("n_jets", &n_jets);
    tree->Branch("n_v0", &n_v0);
    tree->Branch("thrust", &thrust);
    tree->Branch("y_cut_3to2", &y_cut_3to2);
    tree->Branch("p_event_btag", &p_event_btag);
    tree->Branch("t1_accept", &t1_accept);
    tree->Branch("t2_accept", &t2_accept);
    tree->Branch("t3_accept", &t3_accept);
    tree->Branch("t4_accept", &t4_accept);
    tree->Branch("raw_blocklets", &raw_blocklets);
    tree->Branch("zebra_banks", &zebra_banks);

    tree->Branch("part_id", &part_id);
    tree->Branch("part_charge", &part_charge);
    tree->Branch("part_pdg", &part_pdg);
    tree->Branch("part_px", &part_px);
    tree->Branch("part_py", &part_py);
    tree->Branch("part_pz", &part_pz);
    tree->Branch("part_e", &part_e);
    tree->Branch("part_m", &part_m);
    tree->Branch("part_impact_rphi_cm", &part_impact_rphi_cm);
    tree->Branch("part_impact_z_cm", &part_impact_z_cm);
    tree->Branch("part_ecal_gev", &part_ecal_gev);
    tree->Branch("part_hcal_gev", &part_hcal_gev);
    tree->Branch("part_tpc_dedx", &part_tpc_dedx);
    tree->Branch("part_muon_tag", &part_muon_tag);

    tree->Branch("jet_px", &jet_px);
    tree->Branch("jet_py", &jet_py);
    tree->Branch("jet_pz", &jet_pz);
    tree->Branch("jet_e", &jet_e);
    tree->Branch("jet_n_constituents", &jet_n_constituents);

    tree->Branch("v0_mass_ks", &v0_mass_ks);
    tree->Branch("v0_mass_lambda", &v0_mass_lambda);
    tree->Branch("v0_dca_cm", &v0_dca_cm);
    tree->Branch("v0_decay_length_cm", &v0_decay_length_cm);
    tree->Branch("v0_hypothesis", &v0_hypothesis);
  }
};

RootTreeWriter::RootTreeWriter() : impl_(std::make_unique<Impl>()) {}

RootTreeWriter::~RootTreeWriter() {
  if (impl_ && impl_->open_ok) {
    (void)close(nullptr);
  }
}

RootTreeWriter::RootTreeWriter(RootTreeWriter&&) noexcept = default;
RootTreeWriter& RootTreeWriter::operator=(RootTreeWriter&&) noexcept = default;

bool RootTreeWriter::open(const std::string& path, std::string* error_out) {
  if (path.empty()) {
    if (error_out != nullptr) *error_out = "Empty ROOT output path";
    return false;
  }
  if (impl_->open_ok) {
    if (error_out != nullptr) *error_out = "ROOT output file already open";
    return false;
  }
  std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "RECREATE"));
  if (!f || f->IsZombie()) {
    if (error_out != nullptr) {
      *error_out = "Failed to create ROOT output file: " + path;
    }
    return false;
  }
  auto* t = new TTree("events", "DELPHI++ Reconstructed Events");
  t->SetDirectory(f.get());
  impl_->file = std::move(f);
  impl_->tree = t;
  impl_->bind_branches();
  impl_->open_ok = true;
  return true;
}

bool RootTreeWriter::write_event(const DstEvent& ev,
                                 const RootEventExtras& extras) {
  if (!impl_->open_ok || impl_->tree == nullptr || impl_->file == nullptr) {
    return false;
  }

  impl_->run = ev.run;
  impl_->event = ev.event;
  impl_->ecm_gev = finite_or(ev.ecm_gev, 91.2f);
  impl_->pv_x = finite_or(ev.primary_vertex.xyz_cm[0], 0.0f);
  impl_->pv_y = finite_or(ev.primary_vertex.xyz_cm[1], 0.0f);
  impl_->pv_z = finite_or(ev.primary_vertex.xyz_cm[2], 0.0f);
  impl_->visible_energy_gev = finite_or(ev.visible_energy_gev, 0.0f);
  impl_->btag_significance_sum = finite_or(ev.btag_significance_sum, 0.0f);
  impl_->is_bhabha = ev.is_bhabha ? 1 : 0;
  impl_->n_particles = static_cast<std::int32_t>(ev.particles.size());
  impl_->n_jets = static_cast<std::int32_t>(extras.jets.size());
  impl_->n_v0 = static_cast<std::int32_t>(extras.v0_candidates.size());
  impl_->thrust = finite_or(extras.thrust, 0.5f);
  impl_->y_cut_3to2 = finite_or(extras.y_cut_3to2, 0.0f);
  impl_->p_event_btag = finite_or(extras.p_event_btag, 1.0f);
  impl_->t1_accept = extras.t1_accept ? 1 : 0;
  impl_->t2_accept = extras.t2_accept ? 1 : 0;
  impl_->t3_accept = extras.t3_accept ? 1 : 0;
  impl_->t4_accept = extras.t4_accept ? 1 : 0;
  impl_->raw_blocklets = extras.raw_blocklets;
  impl_->zebra_banks = extras.zebra_banks;

  impl_->part_id.clear();
  impl_->part_charge.clear();
  impl_->part_pdg.clear();
  impl_->part_px.clear();
  impl_->part_py.clear();
  impl_->part_pz.clear();
  impl_->part_e.clear();
  impl_->part_m.clear();
  impl_->part_impact_rphi_cm.clear();
  impl_->part_impact_z_cm.clear();
  impl_->part_ecal_gev.clear();
  impl_->part_hcal_gev.clear();
  impl_->part_tpc_dedx.clear();
  impl_->part_muon_tag.clear();
  for (const auto& p : ev.particles) {
    impl_->part_id.push_back(p.id);
    impl_->part_charge.push_back(p.charge);
    impl_->part_pdg.push_back(signed_pdg_code(p));
    impl_->part_px.push_back(finite_or(p.px, 0.0f));
    impl_->part_py.push_back(finite_or(p.py, 0.0f));
    impl_->part_pz.push_back(finite_or(p.pz, 0.0f));
    impl_->part_e.push_back(finite_or(p.energy, 0.0f));
    impl_->part_m.push_back(static_cast<float>(consistent_mass_gev(p)));
    impl_->part_impact_rphi_cm.push_back(finite_or(p.impact_rphi_cm, 0.0f));
    impl_->part_impact_z_cm.push_back(finite_or(p.impact_z_cm, 0.0f));
    impl_->part_ecal_gev.push_back(finite_or(p.ecal_energy_gev, 0.0f));
    impl_->part_hcal_gev.push_back(finite_or(p.hcal_energy_gev, 0.0f));
    impl_->part_tpc_dedx.push_back(finite_or(p.tpc_dedx, 0.0f));
    impl_->part_muon_tag.push_back(p.muon_tag ? 1 : 0);
  }

  impl_->jet_px.clear();
  impl_->jet_py.clear();
  impl_->jet_pz.clear();
  impl_->jet_e.clear();
  impl_->jet_n_constituents.clear();
  for (const auto& j : extras.jets) {
    impl_->jet_px.push_back(finite_or(j.px, 0.0f));
    impl_->jet_py.push_back(finite_or(j.py, 0.0f));
    impl_->jet_pz.push_back(finite_or(j.pz, 0.0f));
    impl_->jet_e.push_back(finite_or(j.energy, 0.0f));
    impl_->jet_n_constituents.push_back(
        static_cast<std::int32_t>(j.constituent_indices.size()));
  }

  impl_->v0_mass_ks.clear();
  impl_->v0_mass_lambda.clear();
  impl_->v0_dca_cm.clear();
  impl_->v0_decay_length_cm.clear();
  impl_->v0_hypothesis.clear();
  for (const auto& v0 : extras.v0_candidates) {
    impl_->v0_mass_ks.push_back(finite_or(v0.mass_kshort_gev, 0.0f));
    impl_->v0_mass_lambda.push_back(finite_or(v0.mass_lambda_gev, 0.0f));
    impl_->v0_dca_cm.push_back(finite_or(v0.dca_cm, 0.0f));
    impl_->v0_decay_length_cm.push_back(finite_or(v0.decay_length_cm, 0.0f));
    impl_->v0_hypothesis.push_back(static_cast<std::int32_t>(v0.best_hypothesis));
  }

  return impl_->tree->Fill() >= 0;
}

bool RootTreeWriter::close(std::string* error_out) {
  if (!impl_->open_ok) {
    return true;
  }
  bool ok = true;
  if (impl_->file && !impl_->file->IsZombie()) {
    impl_->file->cd();
    if (impl_->tree != nullptr) {
      if (impl_->tree->Write(nullptr, TObject::kOverwrite) <= 0 &&
          impl_->tree->GetEntries() > 0) {
        ok = false;
      }
    }
    impl_->file->Close();
  } else {
    ok = false;
  }
  impl_->tree = nullptr;
  impl_->file.reset();
  impl_->open_ok = false;
  if (!ok && error_out != nullptr) {
    *error_out = "Failed writing or closing ROOT output file";
  }
  return ok;
}

bool RootTreeWriter::is_open() const noexcept {
  return impl_ && impl_->open_ok;
}

#else

struct RootTreeWriter::Impl {};

RootTreeWriter::RootTreeWriter() = default;
RootTreeWriter::~RootTreeWriter() = default;
RootTreeWriter::RootTreeWriter(RootTreeWriter&&) noexcept = default;
RootTreeWriter& RootTreeWriter::operator=(RootTreeWriter&&) noexcept = default;

bool RootTreeWriter::open(const std::string& path, std::string* error_out) {
  (void)path;
  if (error_out != nullptr) {
    *error_out =
        "Native ROOT output requires building DELPHI++ with -DDELPHIPP_WITH_ROOT=ON; "
        "alternatively use tools/export_to_root.py with --csv/--summary";
  }
  return false;
}

bool RootTreeWriter::write_event(const DstEvent& ev,
                                 const RootEventExtras& extras) {
  (void)ev;
  (void)extras;
  return false;
}

bool RootTreeWriter::close(std::string* error_out) {
  (void)error_out;
  return true;
}

bool RootTreeWriter::is_open() const noexcept {
  return false;
}

#endif

}  // namespace delphipp::dst
