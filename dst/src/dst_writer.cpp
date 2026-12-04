// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/dst/dst_writer.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>

namespace delphipp::dst {

std::int32_t signed_pdg_code(const DstParticle& p) noexcept {
  if (p.charge < 0 &&
      (p.pid == ParticleTag::Electron || p.pid == ParticleTag::Muon)) {
    return static_cast<std::int32_t>(p.pid);
  }
  if (p.charge > 0 &&
      (p.pid == ParticleTag::Electron || p.pid == ParticleTag::Muon)) {
    return -static_cast<std::int32_t>(p.pid);
  }
  return (p.charge < 0) ? -static_cast<std::int32_t>(p.pid)
                        : static_cast<std::int32_t>(p.pid);
}

// Determine the mass field [GeV] consistent with the particle's signed PDG code
// and four-vector (px, py, pz, E):
//   - Charged particles with a known ParticleTag use exact PDG rest mass
//     particle_mass_gev(p.pid), matching E = hypot(|p|, m) without float32
//     E^2 - |p|^2 cancellation at high momentum.
//   - Photons use exact mass 0.0.
//   - Neutral hadrons from calorimeter clustering use the massless cluster
//     four-vector convention (|p| = E_cluster, m = 0.0); if a caller supplies
//     a massive neutral four-vector with E^2 - |p|^2 > 1e-4 * E^2, its
//     invariant mass sqrt(max(0, E^2 - |p|^2)) is preserved.
double consistent_mass_gev(const DstParticle& p) noexcept {
  if (p.charge != 0 && p.pid != ParticleTag::Unknown) {
    return static_cast<double>(particle_mass_gev(p.pid));
  }
  if (p.charge == 0 && p.pid == ParticleTag::Photon) {
    return 0.0;
  }
  const double e = static_cast<double>(p.energy);
  const double p2 = static_cast<double>(p.px) * p.px +
                    static_cast<double>(p.py) * p.py +
                    static_cast<double>(p.pz) * p.pz;
  const double m2 = e * e - p2;
  if (p.charge == 0 && m2 <= 1e-4 * e * e) {
    return 0.0;
  }
  return std::sqrt(std::max(0.0, m2));
}

void write_csv_header(std::ostream& out) {
  out << "run,event,particle_id,charge,pid,px,py,pz,energy,"
         "impact_rphi_cm,impact_z_cm,ecal_gev,hcal_gev,tpc_dedx,muon_tag\n";
}

void write_csv_event(std::ostream& out, const DstEvent& ev) {
  out << std::setprecision(6);
  for (const auto& p : ev.particles) {
    out << ev.run << ',' << ev.event << ',' << p.id << ',' << p.charge << ','
        << static_cast<std::int32_t>(p.pid) << ',' << p.px << ',' << p.py << ','
        << p.pz << ',' << p.energy << ',' << p.impact_rphi_cm << ','
        << p.impact_z_cm << ',' << p.ecal_energy_gev << ',' << p.hcal_energy_gev
        << ',' << p.tpc_dedx << ',' << (p.muon_tag ? 1 : 0) << '\n';
  }
}

void write_ndjson_event(std::ostream& out, const DstEvent& ev) {
  out << ev.to_json() << '\n';
}

void write_hepmc3_header(std::ostream& out) {
  out << "HepMC::Version 3.02.06\n";
  out << "HepMC::Asciiv3-START_EVENT_LISTING\n";
}

void write_hepmc3_event(std::ostream& out, const DstEvent& ev) {
  out << std::setprecision(6);
  // E event_number num_vertices num_particles
  out << "E " << ev.event << " 1 " << ev.particles.size() << '\n';
  out << "U GEV CM\n";
  // V -1 0 [x, y, z, t]
  out << "V -1 0 [" << ev.primary_vertex.xyz_cm[0] << ','
      << ev.primary_vertex.xyz_cm[1] << ','
      << ev.primary_vertex.xyz_cm[2] << ",0]\n";
  for (const auto& p : ev.particles) {
    // P id parent_vtx pid px py pz E m status
    const std::int32_t pdg = signed_pdg_code(p);
    const double mass_gev = consistent_mass_gev(p);
    out << "P " << p.id << " -1 " << pdg << ' ' << p.px << ' ' << p.py << ' '
        << p.pz << ' ' << p.energy << ' ' << mass_gev << " 1\n";
  }
}

void write_hepmc3_footer(std::ostream& out) {
  out << "HepMC::Asciiv3-END_EVENT_LISTING\n";
}

}  // namespace delphipp::dst
