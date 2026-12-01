// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <vector>

#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/io/raw_blocklet.hpp"
#include "delphipp/magnetic_field.hpp"
#include "delphipp/pipeline/event_pipeline.hpp"
#include "delphipp/sim/calo_pid_sim.hpp"
#include "delphipp/sim/fz_event_writer.hpp"
#include "delphipp/sim/sim_core.hpp"
#include "delphipp/sim/tracker_sim.hpp"
#include "delphipp/zebra_store.hpp"

namespace {

void check_cond(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "test_sim_cli_roundtrip FAILED at line " << line << ": "
              << expr << '\n';
    std::abort();
  }
}

#define CHECK(expr) check_cond((expr), #expr, __LINE__)

delphipp::sim::SimParticle make_p(std::int32_t pdg,
                                   std::int32_t charge,
                                   float p_mag,
                                   float theta,
                                   float phi,
                                   float mass,
                                   const delphipp::Vec3& vtx) noexcept {
  const float st = std::sin(theta);
  const float px = p_mag * st * std::cos(phi);
  const float py = p_mag * st * std::sin(phi);
  const float pz = p_mag * std::cos(theta);
  return delphipp::sim::SimParticle{
      .pdg = pdg,
      .charge = charge,
      .px = px,
      .py = py,
      .pz = pz,
      .energy = std::hypot(p_mag, mass),
      .mass = mass,
      .vertex_cm = vtx,
  };
}

std::vector<delphipp::sim::SimShowerParticle> to_shower_particles(
    const delphipp::sim::SimEvent& ev) {
  std::vector<delphipp::sim::SimShowerParticle> out;
  out.reserve(ev.particles.size());
  for (const auto& p : ev.particles) {
    out.push_back(delphipp::sim::SimShowerParticle{
        .pdg = p.pdg,
        .charge = p.charge,
        .px = p.px,
        .py = p.py,
        .pz = p.pz,
        .energy = p.energy,
    });
  }
  return out;
}

}  // namespace

int main() {
  using namespace delphipp;

  MagneticField bfield;
  bfield.load_delphi_map();
  sim::PrimaryVertexSmearer vtx_smear(2026ULL);

  const Vec3 pv1 = vtx_smear.sample();
  const sim::SimEvent ev1{
      .run = -47014,
      .event = 1,
      .primary_vertex_cm = pv1,
      .particles = {
          make_p(211, +1, 8.0f, 1.35f, 0.52f, 0.13957f, pv1),
          make_p(-211, -1, 9.0f, 1.75f, 3.66f, 0.13957f, pv1),
          make_p(-13, +1, 3.0f / std::sin(0.35f), 0.35f, 2.10f, 0.10566f, pv1),
          make_p(13, -1, 20.0f, 0.80f, 5.00f, 0.10566f, pv1),
          make_p(22, 0, 14.0f, 1.40f, 1.20f, 0.0f, pv1),
          make_p(22, 0, 18.0f, 0.28f, 4.20f, 0.0f, pv1),
          make_p(2112, 0, 15.0f, 1.45f, 2.80f, 0.93957f, pv1),
      },
  };

  const Vec3 pv2 = vtx_smear.sample();
  const sim::SimEvent ev2{
      .run = -47014,
      .event = 2,
      .primary_vertex_cm = pv2,
      .particles = {
          make_p(211, +1, 10.0f, 1.20f, 0.90f, 0.13957f, pv2),
          make_p(-211, -1, 11.0f, 1.94f, 4.04f, 0.13957f, pv2),
          make_p(13, -1, 22.0f, 0.78f, 2.40f, 0.10566f, pv2),
          make_p(22, 0, 16.0f, 1.30f, 1.10f, 0.0f, pv2),
          make_p(22, 0, 14.0f, 0.32f, 5.10f, 0.0f, pv2),
          make_p(130, 0, 12.0f, 1.70f, 4.20f, 0.49761f, pv2),
      },
  };

  const std::vector<sim::SimEvent> sim_events = {ev1, ev2};
  std::vector<io::ParsedFzEvent> merged_events;
  std::vector<io::ParsedFzEvent> full_fadsim_events;
  merged_events.reserve(sim_events.size());
  full_fadsim_events.reserve(sim_events.size() * 2u);

  for (std::size_t i = 0; i < sim_events.size(); ++i) {
    const auto& sev = sim_events[i];
    const std::uint64_t seed_i = 9001ULL + static_cast<std::uint64_t>(i) * 101ULL;
    const auto tracker_ev = sim::digitize_trackers(sev, bfield, seed_i);
    const auto calo_ev = sim::digitize_calo_muon_rich(
        sev.run, sev.event, to_shower_particles(sev), seed_i ^ 0x55AA55AAULL);
    auto merged = sim::merge_sim_raw_events(tracker_ev, calo_ev);
    CHECK(merged.top_bank == "TOP ");
    CHECK(merged.run_number == -47014);
    CHECK(merged.event_number == sev.event);
    CHECK(merged.find_first("RAW ") != nullptr);
    CHECK(merged.find_first("STWR") != nullptr);
    merged_events.push_back(merged);

    full_fadsim_events.push_back(sim::build_sim_truth_record(sev));
    full_fadsim_events.push_back(std::move(merged));
  }

  // 1. Write 2 merged TOP events to CERNLIB FZ Exchange stream and parse back
  std::stringstream fz_stream(std::ios::in | std::ios::out | std::ios::binary);
  const std::size_t bytes_written =
      sim::write_cernlib_fz_stream(fz_stream, merged_events);
  CHECK(bytes_written > 0u);
  CHECK(bytes_written % (sim::kDefaultCernlibFzPhysWords * 4u) == 0u);

  fz_stream.seekg(0);
  const auto parsed = io::parse_fz_stream(fz_stream);
  CHECK(parsed.detected_zebra_fz);
  CHECK(parsed.is_big_endian);
  CHECK(parsed.physical_record_words == sim::kDefaultCernlibFzPhysWords);
  CHECK(parsed.events.size() == 2u);
  CHECK(parsed.total_banks > 0u);

  for (std::size_t i = 0; i < parsed.events.size(); ++i) {
    CHECK(parsed.events[i].run_number == -47014);
    CHECK(parsed.events[i].event_number == static_cast<std::int32_t>(i + 1u));
    CHECK(parsed.events[i].top_bank == "TOP ");
    CHECK(parsed.events[i].banks.size() == merged_events[i].banks.size());

    // Verify relocated ZEBRA link tree inside OwnedZebraStore
    OwnedZebraStore zstore(65536);
    auto zv = zstore.view();
    const auto heads = parsed.events[i].populate_zebra_store(zv);
    CHECK(heads.contains("TOP "));
    const std::int32_t lraw = zv.bank_link(heads.at("TOP "), 1);
    CHECK(lraw > 0);
    CHECK(zv.bank_idh(lraw) == "RAW ");

    const std::vector<std::int32_t> expected_slots =
        (i == 0u)
            ? std::vector<std::int32_t>{6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 19, 20, 21}
            : std::vector<std::int32_t>{6, 7, 8, 9, 10, 11, 12, 13, 14, 19, 20, 21};
    for (const std::int32_t slot : expected_slots) {
      const std::int32_t lpmb = zv.bank_link(lraw, slot);
      CHECK(lpmb > 0);
      const std::int32_t lrawd = zv.bank_link(lpmb, 5);
      CHECK(lrawd > 0);
      const auto chain = io::read_raw_blocklet_chain(zv, lrawd);
      CHECK(!chain.empty());
    }
  }

  // 2. Run EventReconstructionPipeline on both round-tripped events
  pipeline::EventReconstructionPipeline pipe(bfield, 1.10208f);
  for (std::size_t i = 0; i < parsed.events.size(); ++i) {
    const auto reco_out = pipe.reconstruct_event(parsed.events[i]);
    CHECK(reco_out.run == -47014);
    CHECK(reco_out.event == static_cast<std::int32_t>(i + 1u));
    CHECK(reco_out.top_bank == "TOP ");
    CHECK(reco_out.raw_blocklets > 0u);
    CHECK(reco_out.kalman_refits >= 1u);
    CHECK(reco_out.tracks_after_ambiguity >= 1u);
    CHECK(reco_out.tanagra.tkr_count() >= 1u);
    CHECK(std::isfinite(reco_out.dst_event.visible_energy_gev));
    CHECK(reco_out.dst_event.visible_energy_gev > 10.0f);

    if (i == 0u) {
      for (const char* det :
           {"VD", "ID", "TPC", "OD", "FCA", "FCB", "HPC", "EMF", "HAC", "MUB", "MUF", "MUS", "RIB"}) {
        CHECK(reco_out.detector_blocklet_counts.contains(det));
        CHECK(reco_out.detector_blocklet_counts.at(det) >= 1u);
      }
    }
  }

  // 3. Also verify SIM_ + TOP interleaved fadsim-style stream round-trip
  {
    std::stringstream fadsim_ss(std::ios::in | std::ios::out | std::ios::binary);
    const std::size_t fadsim_bytes =
        sim::write_cernlib_fz_stream(fadsim_ss, full_fadsim_events);
    CHECK(fadsim_bytes > 0u);
    fadsim_ss.seekg(0);
    const auto fadsim_parsed = io::parse_fz_stream(fadsim_ss);
    CHECK(fadsim_parsed.detected_zebra_fz);
    CHECK(fadsim_parsed.events.size() == 4u);
    CHECK(fadsim_parsed.events[0].top_bank == "SIM_");
    CHECK(fadsim_parsed.events[1].top_bank == "TOP ");
    CHECK(fadsim_parsed.events[2].top_bank == "SIM_");
    CHECK(fadsim_parsed.events[3].top_bank == "TOP ");
  }

  std::cout << "test_sim_cli_roundtrip: PASS\n";
  return 0;
}
