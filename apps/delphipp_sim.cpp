// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Standalone pure-C++20 DELPHI LEP1 Z0 event simulator & digitizer CLI.
// Generates realistic e+e- -> Z0 (sqrt(s) = 91.25 GeV) qqbar, mumu, and ee
// events, steps particles through the DELPHI UFIELD magnetic map, digitizes
// all 18 tracker/calorimeter/muon/RICH partitions + STWR/EDRA/STRA, writes
// standard big-endian CERNLIB ZEBRA FZ Exchange files (--out), and optionally
// runs EventReconstructionPipeline to emit a reconstruction summary JSON
// (--reco-summary).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <numbers>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include "delphipp/dst/short_dst.hpp"
#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/magnetic_field.hpp"
#include "delphipp/pipeline/event_pipeline.hpp"
#include "delphipp/sim/calo_pid_sim.hpp"
#include "delphipp/sim/fz_event_writer.hpp"
#include "delphipp/sim/sim_core.hpp"
#include "delphipp/sim/tracker_sim.hpp"

namespace {

constexpr double kSqrtS = 91.25;
constexpr double kBeamEnergyGev = 0.5 * kSqrtS;
constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kTwoPi = 2.0 * kPi;

enum class ProcessKind {
  Qqbar,
  Mumu,
  Ee,
};

struct CliOptions {
  std::size_t events = 5;
  ProcessKind process = ProcessKind::Qqbar;
  std::string process_name = "qqbar";
  std::int32_t run_number = -47014;
  std::uint64_t seed = 42ULL;
  std::string out_fz_path;
  std::string reco_summary_path;
  bool verbose = false;
  bool show_help = false;
};

void print_usage(std::ostream& os) {
  os << "Usage: delphipp_sim [options]\n"
     << "  --events <N>           Number of Z0 events to simulate (default: 5)\n"
     << "  --process <type>       Physics process: qqbar | mumu | ee (default: qqbar)\n"
     << "  --run <run>            Run number for IUHEAD(6) (default: -47014)\n"
     << "  --seed <seed>          64-bit RNG seed (default: 42)\n"
     << "  --out <file.fz>        Output CERNLIB ZEBRA FZ Exchange file (optional)\n"
     << "  --reco-summary <json>  Run EventReconstructionPipeline on TOP events and write JSON (optional)\n"
     << "  --verbose, -v          Print per-event simulation and reconstruction details\n"
     << "  --help, -h             Show this help message\n";
}

bool parse_cli(int argc, char** argv, CliOptions& opt) {
  try {
    for (int i = 1; i < argc; ++i) {
      const std::string_view arg(argv[i]);
      if (arg == "--help" || arg == "-h") {
        opt.show_help = true;
        return true;
      } else if (arg == "--events" && i + 1 < argc) {
        const long long val = std::stoll(argv[++i]);
        if (val <= 0) {
          std::cerr << "delphipp_sim: --events must be > 0\n";
          return false;
        }
        opt.events = static_cast<std::size_t>(val);
      } else if (arg == "--process" && i + 1 < argc) {
        const std::string proc(argv[++i]);
        opt.process_name = proc;
        if (proc == "qqbar") {
          opt.process = ProcessKind::Qqbar;
        } else if (proc == "mumu") {
          opt.process = ProcessKind::Mumu;
        } else if (proc == "ee") {
          opt.process = ProcessKind::Ee;
        } else {
          std::cerr << "delphipp_sim: unknown --process '" << proc
                    << "' (expected qqbar, mumu, or ee)\n";
          return false;
        }
      } else if (arg == "--run" && i + 1 < argc) {
        opt.run_number = static_cast<std::int32_t>(std::stol(argv[++i]));
      } else if (arg == "--seed" && i + 1 < argc) {
        opt.seed = static_cast<std::uint64_t>(std::stoull(argv[++i]));
      } else if (arg == "--out" && i + 1 < argc) {
        opt.out_fz_path = argv[++i];
      } else if (arg == "--reco-summary" && i + 1 < argc) {
        opt.reco_summary_path = argv[++i];
      } else if (arg == "--verbose" || arg == "-v") {
        opt.verbose = true;
      } else {
        std::cerr << "delphipp_sim: unknown or incomplete option: " << arg << '\n';
        return false;
      }
    }
  } catch (const std::exception& ex) {
    std::cerr << "delphipp_sim: invalid numeric CLI argument (" << ex.what() << ")\n";
    return false;
  }
  return true;
}

struct Vec3d {
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
};

Vec3d normalize_vec(const Vec3d& v) noexcept {
  const double n = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
  if (n <= 1e-12) {
    return {0.0, 0.0, 1.0};
  }
  return {v.x / n, v.y / n, v.z / n};
}

Vec3d cross_vec(const Vec3d& a, const Vec3d& b) noexcept {
  return {
      a.y * b.z - a.z * b.y,
      a.z * b.x - a.x * b.z,
      a.x * b.y - a.y * b.x,
  };
}

// Sample cos(theta) from Born (1 + cos^2(theta)) inside [-max_abs_cos, +max_abs_cos].
double sample_born_cos_theta(std::mt19937_64& rng, double max_abs_cos) noexcept {
  std::uniform_real_distribution<double> u_cos(-max_abs_cos, max_abs_cos);
  std::uniform_real_distribution<double> u_acc(0.0, 2.0);
  for (int iter = 0; iter < 128; ++iter) {
    const double c = u_cos(rng);
    if (u_acc(rng) <= (1.0 + c * c)) {
      return c;
    }
  }
  return 0.0;
}

float particle_mass_gev(std::int32_t pdg) noexcept {
  const std::int32_t ap = (pdg < 0) ? -pdg : pdg;
  switch (ap) {
    case 11:   return 0.000511f;
    case 13:   return 0.105658f;
    case 22:   return 0.0f;
    case 211:  return 0.139570f;
    case 321:  return 0.493677f;
    case 130:  return 0.497611f;
    case 2112: return 0.939565f;
    case 2212: return 0.938272f;
    default:   return 0.139570f;
  }
}

delphipp::sim::SimParticle make_sim_particle(std::int32_t pdg,
                                             std::int32_t charge,
                                             const Vec3d& p3,
                                             const delphipp::Vec3& vtx) noexcept {
  const float mass = particle_mass_gev(pdg);
  const double p_mag = std::sqrt(p3.x * p3.x + p3.y * p3.y + p3.z * p3.z);
  const double e = std::hypot(p_mag, static_cast<double>(mass));
  return delphipp::sim::SimParticle{
      .pdg = pdg,
      .charge = charge,
      .px = static_cast<float>(p3.x),
      .py = static_cast<float>(p3.y),
      .pz = static_cast<float>(p3.z),
      .energy = static_cast<float>(e),
      .mass = mass,
      .vertex_cm = vtx,
  };
}

void append_quark_jet(const Vec3d& axis,
                      double jet_energy_gev,
                      const delphipp::Vec3& vtx,
                      std::size_t jet_idx,
                      std::mt19937_64& rng,
                      std::vector<delphipp::sim::SimParticle>& out) {
  std::uniform_int_distribution<std::size_t> n_dist(6u, 9u);
  const std::size_t n_part = n_dist(rng);

  const Vec3d ref = (std::fabs(axis.z) < 0.9) ? Vec3d{0.0, 0.0, 1.0}
                                              : Vec3d{1.0, 0.0, 0.0};
  const Vec3d e1 = normalize_vec(cross_vec(axis, ref));
  const Vec3d e2 = normalize_vec(cross_vec(axis, e1));

  std::uniform_real_distribution<double> z_raw_dist(0.5, 1.8);
  std::normal_distribution<double> kt_dist(0.0, 0.35);
  std::uniform_real_distribution<double> u01(0.0, 1.0);

  std::vector<double> z_weights(n_part, 1.0);
  std::vector<double> kx(n_part, 0.0);
  std::vector<double> ky(n_part, 0.0);
  double z_sum = 0.0;
  double kx_sum = 0.0;
  double ky_sum = 0.0;

  for (std::size_t i = 0; i < n_part; ++i) {
    z_weights[i] = z_raw_dist(rng);
    z_sum += z_weights[i];
    kx[i] = kt_dist(rng);
    ky[i] = kt_dist(rng);
    kx_sum += kx[i];
    ky_sum += ky[i];
  }

  const double kx_mean = kx_sum / static_cast<double>(n_part);
  const double ky_mean = ky_sum / static_cast<double>(n_part);
  const double inv_z_sum = (z_sum > 1e-12) ? (1.0 / z_sum) : (1.0 / static_cast<double>(n_part));

  std::int32_t net_charge = 0;
  const bool force_muon = (jet_idx == 0) && (u01(rng) < 0.35);

  for (std::size_t i = 0; i < n_part; ++i) {
    const double p_long = jet_energy_gev * (z_weights[i] * inv_z_sum);
    const double kt1 = kx[i] - kx_mean;
    const double kt2 = ky[i] - ky_mean;
    const Vec3d p3{
        p_long * axis.x + kt1 * e1.x + kt2 * e2.x,
        p_long * axis.y + kt1 * e1.y + kt2 * e2.y,
        p_long * axis.z + kt1 * e1.z + kt2 * e2.z,
    };

    std::int32_t pdg = 211;
    std::int32_t charge = 1;
    if (i == 0) {
      // Leading charged hadron
      charge = (jet_idx % 2 == 0) ? 1 : -1;
      pdg = (charge > 0) ? 211 : -211;
    } else if (i == 1 && force_muon) {
      // Occasional semileptonic muon
      charge = (net_charge >= 0) ? -1 : 1;
      pdg = (charge > 0) ? -13 : 13;
    } else if (i == 2) {
      // Prompt / pi0 photon for ECAL (HPC / EMF)
      pdg = 22;
      charge = 0;
    } else {
      const double r = u01(rng);
      if (r < 0.50) {
        charge = (net_charge > 0) ? -1 : ((net_charge < 0) ? 1 : ((u01(rng) < 0.5) ? 1 : -1));
        pdg = (charge > 0) ? 211 : -211;
      } else if (r < 0.62) {
        charge = (net_charge > 0) ? -1 : 1;
        pdg = (charge > 0) ? 321 : -321;
      } else if (r < 0.67) {
        charge = (net_charge > 0) ? -1 : 1;
        pdg = (charge > 0) ? -11 : 11;
      } else if (r < 0.88) {
        pdg = 22;
        charge = 0;
      } else {
        pdg = (u01(rng) < 0.5) ? 130 : 2112;
        charge = 0;
      }
    }
    net_charge += charge;
    out.push_back(make_sim_particle(pdg, charge, p3, vtx));
  }
}

delphipp::sim::SimEvent generate_z0_event(ProcessKind proc,
                                          std::int32_t run,
                                          std::int32_t event_no,
                                          const delphipp::Vec3& pv,
                                          std::mt19937_64& rng) {
  delphipp::sim::SimEvent ev;
  ev.run = run;
  ev.event = event_no;
  ev.primary_vertex_cm = pv;

  std::uniform_real_distribution<double> phi_dist(0.0, kTwoPi);
  const double phi = phi_dist(rng);

  if (proc == ProcessKind::Qqbar) {
    const double cos_th = sample_born_cos_theta(rng, 0.82);
    const double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    const Vec3d q_axis{sin_th * std::cos(phi), sin_th * std::sin(phi), cos_th};
    const Vec3d qbar_axis{-q_axis.x, -q_axis.y, -q_axis.z};
    append_quark_jet(q_axis, kBeamEnergyGev, pv, 0u, rng, ev.particles);
    append_quark_jet(qbar_axis, kBeamEnergyGev, pv, 1u, rng, ev.particles);
  } else if (proc == ProcessKind::Mumu) {
    const double cos_th = sample_born_cos_theta(rng, 0.88);
    const double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    const double m_mu = static_cast<double>(particle_mass_gev(13));
    const double p_mag = std::sqrt(std::max(0.0, kBeamEnergyGev * kBeamEnergyGev - m_mu * m_mu));
    const Vec3d p_pos{
        p_mag * sin_th * std::cos(phi),
        p_mag * sin_th * std::sin(phi),
        p_mag * cos_th,
    };
    const Vec3d p_neg{-p_pos.x, -p_pos.y, -p_pos.z};
    ev.particles.push_back(make_sim_particle(-13, +1, p_pos, pv));
    ev.particles.push_back(make_sim_particle(13, -1, p_neg, pv));
  } else {
    // e+e- -> e+e-: mix wide-angle Z-pole and forward t-channel Bhabha events
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double cos_th = 0.0;
    if (u01(rng) < 0.45) {
      std::uniform_real_distribution<double> th_bhabha(0.06, 0.18);
      const double th = th_bhabha(rng);
      cos_th = (u01(rng) < 0.5) ? std::cos(th) : -std::cos(th);
    } else {
      cos_th = sample_born_cos_theta(rng, 0.80);
    }
    const double sin_th = std::sqrt(std::max(0.0, 1.0 - cos_th * cos_th));
    const double m_e = static_cast<double>(particle_mass_gev(11));
    const double p_mag = std::sqrt(std::max(0.0, kBeamEnergyGev * kBeamEnergyGev - m_e * m_e));
    const Vec3d p_pos{
        p_mag * sin_th * std::cos(phi),
        p_mag * sin_th * std::sin(phi),
        p_mag * cos_th,
    };
    const Vec3d p_neg{-p_pos.x, -p_pos.y, -p_pos.z};
    ev.particles.push_back(make_sim_particle(-11, +1, p_pos, pv));
    ev.particles.push_back(make_sim_particle(11, -1, p_neg, pv));
  }

  return ev;
}

std::string json_escape(std::string_view s) {
  std::string out;
  out.reserve(s.size());
  for (const char c : s) {
    if (c == '\\' || c == '"') {
      out.push_back('\\');
    }
    out.push_back(c);
  }
  return out;
}

}  // namespace

int main(int argc, char** argv) {
  CliOptions opt;
  if (!parse_cli(argc, argv, opt)) {
    print_usage(std::cerr);
    return 2;
  }
  if (opt.show_help) {
    print_usage(std::cout);
    return 0;
  }

  delphipp::MagneticField bfield;
  bfield.load_delphi_map();
  delphipp::sim::PrimaryVertexSmearer pv_smearer(opt.seed);
  std::mt19937_64 gen_rng(opt.seed ^ 0xD1B54A32D192ED03ULL);

  std::vector<delphipp::io::ParsedFzEvent> fz_stream_events;
  std::vector<delphipp::io::ParsedFzEvent> top_events;
  fz_stream_events.reserve(opt.events * 2u);
  top_events.reserve(opt.events);

  if (opt.verbose) {
    std::cout << "=== DELPHI++ Standalone Simulation (delphipp_sim) ===\n"
              << "  Process : " << opt.process_name << " (sqrt(s) = " << kSqrtS << " GeV)\n"
              << "  Events  : " << opt.events << ", run=" << opt.run_number
              << ", seed=" << opt.seed << '\n';
  }

  for (std::size_t idx = 0; idx < opt.events; ++idx) {
    const std::int32_t evt_no = static_cast<std::int32_t>(idx + 1u);
    const delphipp::Vec3 pv = pv_smearer.sample();
    const auto sim_ev =
        generate_z0_event(opt.process, opt.run_number, evt_no, pv, gen_rng);

    std::vector<delphipp::sim::SimShowerParticle> shower_parts;
    shower_parts.reserve(sim_ev.particles.size());
    double sum_e = 0.0;
    for (const auto& p : sim_ev.particles) {
      sum_e += static_cast<double>(p.energy);
      shower_parts.push_back(delphipp::sim::SimShowerParticle{
          .pdg = p.pdg,
          .charge = p.charge,
          .px = p.px,
          .py = p.py,
          .pz = p.pz,
          .energy = p.energy,
      });
    }

    const std::uint64_t ev_seed =
        opt.seed ^ (static_cast<std::uint64_t>(idx + 1u) * 0x9E3779B97F4A7C15ULL);
    const auto truth_ev = delphipp::sim::build_sim_truth_record(sim_ev);
    const auto tracker_ev = delphipp::sim::digitize_trackers(sim_ev, bfield, ev_seed);
    const auto calo_ev = delphipp::sim::digitize_calo_muon_rich(
        sim_ev.run, sim_ev.event, shower_parts, ev_seed ^ 0x5A5A5A5A5A5A5A5AULL);
    const auto merged_raw = delphipp::sim::merge_sim_raw_events(tracker_ev, calo_ev);

    if (opt.verbose) {
      std::cout << "  Event #" << evt_no
                << ": particles=" << sim_ev.particles.size()
                << ", E_truth=" << sum_e << " GeV"
                << ", sim_banks=" << truth_ev.banks.size()
                << ", raw_banks=" << merged_raw.banks.size() << '\n';
    }

    fz_stream_events.push_back(truth_ev);
    fz_stream_events.push_back(merged_raw);
    top_events.push_back(merged_raw);
  }

  if (!opt.out_fz_path.empty()) {
    std::ofstream ofs(opt.out_fz_path, std::ios::binary);
    if (!ofs) {
      std::cerr << "delphipp_sim: cannot open --out file: " << opt.out_fz_path << '\n';
      return 1;
    }
    const std::size_t bytes =
        delphipp::sim::write_cernlib_fz_stream(ofs, fz_stream_events);
    if (!ofs) {
      std::cerr << "delphipp_sim: failed writing FZ stream to: "
                << opt.out_fz_path << '\n';
      return 1;
    }
    if (opt.verbose) {
      std::cout << "  Wrote CERNLIB FZ stream: " << opt.out_fz_path
                << " (" << bytes << " bytes, " << fz_stream_events.size()
                << " logical records)\n";
    }
  }

  if (!opt.reco_summary_path.empty()) {
    delphipp::pipeline::EventReconstructionPipeline pipe(bfield, 1.10208f);
    std::ofstream sofs(opt.reco_summary_path);
    if (!sofs) {
      std::cerr << "delphipp_sim: cannot open --reco-summary file: "
                << opt.reco_summary_path << '\n';
      return 1;
    }

    sofs << "{\n"
         << "  \"process\": \"" << json_escape(opt.process_name) << "\",\n"
         << "  \"run\": " << opt.run_number << ",\n"
         << "  \"seed\": " << opt.seed << ",\n"
         << "  \"events_count\": " << top_events.size() << ",\n"
         << "  \"events\": [\n";

    for (std::size_t i = 0; i < top_events.size(); ++i) {
      const auto r = pipe.reconstruct_event(
          top_events[i], opt.run_number, static_cast<std::int32_t>(i + 1u));
      std::string trimmed_top = r.top_bank;
      while (!trimmed_top.empty() && trimmed_top.back() == ' ') {
        trimmed_top.pop_back();
      }
      const float vis_e = std::isfinite(r.dst_event.visible_energy_gev)
                              ? r.dst_event.visible_energy_gev
                              : 0.0f;

      if (opt.verbose) {
        std::cout << "  Reco TOP #" << (i + 1u)
                  << ": raw_blocklets=" << r.raw_blocklets
                  << ", kalman_refits=" << r.kalman_refits
                  << ", tracks=" << r.tracks_after_ambiguity
                  << "/" << r.tracks_before_ambiguity
                  << ", dst_particles=" << r.dst_event.particles.size()
                  << ", E_vis=" << vis_e << " GeV\n";
      }

      sofs << "    {\"index\": " << (i + 1u)
           << ", \"run\": " << r.run
           << ", \"event\": " << r.event
           << ", \"top_bank\": \"" << json_escape(trimmed_top) << "\""
           << ", \"zebra_banks\": " << r.zebra_banks
           << ", \"raw_blocklets\": " << r.raw_blocklets
           << ", \"hof_hits\": " << r.hof_hits
           << ", \"kalman_refits\": " << r.kalman_refits
           << ", \"tracks_before_ambiguity\": " << r.tracks_before_ambiguity
           << ", \"tracks_after_ambiguity\": " << r.tracks_after_ambiguity
           << ", \"tdr\": " << r.tanagra.tdr_count()
           << ", \"ter\": " << r.tanagra.ter_count()
           << ", \"tkr\": " << r.tanagra.tkr_count()
           << ", \"dst_particles\": " << r.dst_event.particles.size()
           << ", \"visible_energy_gev\": " << vis_e
           << ", \"is_bhabha\": " << (r.dst_event.is_bhabha ? "true" : "false")
           << ", \"detectors\": {";
      bool first_det = true;
      for (const auto& [dname, cnt] : r.detector_blocklet_counts) {
        if (!first_det) {
          sofs << ", ";
        }
        first_det = false;
        sofs << "\"" << json_escape(dname) << "\": " << cnt;
      }
      sofs << "}}";
      if (i + 1u < top_events.size()) {
        sofs << ',';
      }
      sofs << '\n';
    }
    sofs << "  ]\n}\n";
  }

  return 0;
}
