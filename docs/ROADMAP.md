<!--
SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
SPDX-License-Identifier: GPL-3.0-or-later
-->
# DELPHI++ Full Reconstruction & Simulation Roadmap

**North-Star Goal:** Standalone, pure-C++20 DELPHI simulation and event reconstruction (**DELSIM + DELANA + Full/Short DST**, targeting 1994D reprocessing parity) with zero Fortran or CERNLIB runtime dependencies, validated against frozen `simana_v94d` reference outputs on runs `47014` and `54738` and closed-loop Pythia8/DELPHI++ E2E runs.

> [!NOTE]
> CERNLIB is used in CI **strictly as an external verification oracle** (`tools/fortran_fz_dump.f`, `tools/fortran_rawd_fixture.f`). The DELPHI++ core libraries and CLIs (`delphipp_sim`, `delphipp_reco`) remain pure C++20 with zero Fortran/CERNLIB runtime dependencies; modern ROOT / EDM4hep export is planned as an optional build target (`-DDELPHIPP_WITH_ROOT=ON`, off by default) alongside standalone `uproot` conversion.

See [README.md](../README.md) for the live module-by-module replacement matrix (published at https://dickychant.github.io/delphipp/).

## Milestone Gates

| Milestone | Scope | Status |
|---|---|---|
| **v0.1 — Phase 0 Scaffold** | CMake/C++20, CI (GCC + Clang + Docker), static inventory (`164` `.car` files), `bank_diff.py` harness | Done |
| **v0.2 — Vertical Slice** | `ZebraStoreView`, `TanagraStore`, `dtrans`, `MagneticField`, `PerigeeTrack` helix, ASCII `ConditionDatabase`, `FzExchange` framing, `HOF`/`MUS`/`MUF`/`MUB`/`TOF` core reco, `delphipp_reco` CLI + CI `bank_diff` gate | Done |
| **v0.3 — Real Binary I/O & Tracking Core** | Binary `FOR050–056` KAPACK reader (`db/`), ZEBRA FZ Exchange scanner & bank-tree parser (`io/`), global track ambiguity solver (`reco/tracking/`) | Done |
| **v0.4 — Calorimeters & Luminosity** | Pure-C++20 algorithms for `EMF`, `HAD`, `HPC`, `STC`, `SAT`/`LUM` | Done (core C++20) |
| **v0.5 — Tracking Detectors, RICH & Vertex** | Pure-C++20 algorithms for `VD`, `ID`, `TPC` (94D `ABST0` & truncated `dE/dx`), `OD`, `FCA`/`FCB`, `RICH`, Kalman refit, primary vertex fitter | Done (core C++20) |
| **v0.6 — Unified Pipeline, Short DST & E2E** | `pipeline/` (`EventReconstructionPipeline`), `dst/` (`ShortDST`, `CSV`/`NDJSON`/`HepMC3`), `fortran_fz_dump.f` + `compare_fortran_cpp.py`, Doxygen Awesome + GitHub Pages, 10-event Pythia8/DELSIM E2E | Done |
| **v0.7 — Relocation Tree, 18-Partition `RAWD` & `SIM_` Truth** | Exact ZEBRA FZ relocation-table link reconstruction (`TOP -> RAW -> 18 PMBs -> RAWD`), `HAC`/`TOF`/`TPC`/`HOF` raw unpackers, and DELSIM `SP`/`ST` truth decoding in `pipeline/` | Done |
| **v0.8 — All Raw Unpackers & Binary DDB** | Decode full physical hits for all 18 detectors (`VD`, `ID`, `STW`, `OD`, `FCA`/`FCB`, `HPC`, `EMF`, `STC`, `SAT`/`LUM`, `MUB`/`MUF`/`MUS`, `RICH`) and wire live `ConditionDatabase::load_kapack` + `--ddb-kapack` | Done (core + pipeline) |
| **v0.9 — Secondary Vertexing, Jets & DST Fixes** | Standalone `STW` (`stwana.car`), `V0` finder (`recv022`/`rec2nd`), Durham jets & thrust (`eflowxx`/`vecsub72`), MC `evasso`, and `DSTFIX`/`ECORR` (`dstfix31`/`ecorrxx`) | Done (core + tests) |
| **v1.0 Wave A — Pure-C++20 Simulation (`delphipp::sim` & `delphipp::sim::calo_pid`)** | RK4 Lorentz stepping (`delsim36`/`geant315`), tracker digitization (`VD`/`ID`/`STW`/`TPC`/`OD`/`FCA`/`FCB`), calorimeter/timing/muon/RICH digitization, `SIM_` truth builder, and `delphipp_sim` CLI | Done (closed-loop verified) |
| **v1.0 Wave B — PID, Trigger, Calibration & Pipeline Integration** | `delphipp::reco::pid` (`elepha32`, `muflag`, `pxhaid`, `pxrich`, `dedxid`, `aabtagxx`), `delphipp::reco::trigger` (`trigger`, `fcabtrig`), `delphipp::reco::calibration` (`vdalign`, `vdbeam`, `vdcalyd`, `glbali`, `tpcfix`, `idbfix`, `odbfix`, `odtiming`, `fcafix`, `fcbfix`, `fcbt0`, `hacfix36`, `haccorxx`, `mucfix`, `ricfix`), and full `pipeline` integration | Done (integrated + unit tested) |
| **v1.0 Wave C — Hardware FASTBUS/LTD Framing & 94D Validation** | `core/raw_blocklet_header.hpp` 4-word RAWD + `0x5A5A`/`0xA5A5`/LTD marker support across all subdetectors | Done (framing + bitfield unit tests) |
| **v1.0 Wave D — Audit Hardening (`#11–#22`)** | Bidirectional CERNLIB `RAWD` 32-bit word parity (DELSIM `.fadsim` -> C++ & `delphipp_sim` -> CERNLIB `FZIN`), strict vs recovery FZ parsing & bounded streaming, helix cylinder sign fix, final-PID-before-kinematics + exclusive calo ownership, 1 reco event per `(run, event)`, fail-fast CLI & RFC-8259 JSON, provenance conditions, active `-UNDEBUG` CTests + exact $K_S^0$ fixture | Done (PRs `#21`, `#23–#28`) |
| **v1.1 — Real 1994D Reference Parity & `ZIP` Unpacking** | Pinned 1994D reference dumps (`47014`/`54738` + pinned 94D MC), `ZIP` Short-DST unpacking (`phdstxx`/`readst31`), and stage-specific `TKR`/`PV`/`PID`/`PA` tolerance CI gates | Planned |
| **v1.2 — Full `delana43` Reconstruction Fidelity** | Hardware raw-byte validation across all 18 detectors, multi-pass `tkfb`/`tkff`/`tksb`/`tksf` tracking + material layers, photon conversions (`gamfit`/`gamgamnw`), $\pi^0$ (`emmass`/`fgmass`), full RICH rings (`richall`), topological HCAL (`hctanaxx`), and full `FOR050–056` DDB-driven calibration wiring | Planned |
| **v1.3 — Simulation Fidelity (`delphipp_sim`)** | HepMC3 generator input reader (Pythia8/Sherpa/Herwig), full `ddapp600` geometry & Geant-like material interactions, and DDB efficiency/dead-channel maps (`vdeffi`) | Planned |
| **v1.4 — Modern ROOT / EDM4hep Output & Optional DST Writers** | Optional native ROOT (`TTree`/`RNTuple`/`EDM4hep`) export via `-DDELPHIPP_WITH_ROOT=ON`, `uproot` Python exporter, and optional binary ZEBRA `DTOP`/`LONGDST` writers | Planned |

## What Remains for Full Rewrite Parity

### Tier 1 — Real 1994D Physics & Reconstruction Parity (`v1.1`, Highest Priority)
Currently CI verifies **exact 32-bit `RAWD` word parity** between CERNLIB `FZIN` and DELPHI++ in both directions plus record/count cross-checks on `v94c` DELSIM output. Downstream reconstruction parity against frozen 1994D DELANA remains to be gated:
- [ ] **Pin 1994D reference runs & MC:** Freeze reference inputs (`47014`, `54738`, and pinned 1994D MC) plus container image digest/release version instead of mutable `jingyucms/delphi-sim:latest` (`v94c`).
- [ ] **Bank-by-bank DELANA tolerance gate:** Compare C++ vs Fortran DELANA `TKR` helix parameters, `PV` vertices, PID tags, `PA` 4-vectors, and Durham jets via stage-specific policies in [tolerance_policy_94d.json](../tests/tolerance_policy_94d.json).
- [ ] **`ZIP`-compressed Short-DST unpacking:** Port `phdstxx`/`readst31` decompression so `ZIP` records (such as `simana.sdst`) unpack into full `DTOP -> PV -> PA` banks instead of opaque containers.

### Tier 2 — Full-Fidelity Reconstruction vs Legacy `delana43` (`v1.2`)
All 18 subdetectors, tracking, PID, b-tag, trigger, V0, and calibration packages exist as standalone C++20 libraries, with several stages simplified relative to the full `~810k`-line Fortran codebase:
- [ ] **Hardware raw-byte decoder validation:** Verify FASTBUS/LTD unpacking (`VD`, `ID`, `OD`, `FCA`/`FCB`, `HPC`, `EMF`, `MUB`/`MUF`/`MUS`, `RICH`, `STC`/`SAT`) directly against real DELSIM/1994D raw bytes to match legacy `TE` multiplicities and coordinates.
- [ ] **Multi-pass tracking & material transport:** Upgrade raw pattern recognition to full barrel/forward passes (`tkfb`/`tkff`/`tksb`/`tksf`, `tkreas`, `tkrefitp`), VD re-association (`vdtkuse`/`fitvdz`), and full material covariance propagation (`vdcmat`/`vdmat`).
- [ ] **Specialized reconstruction packages:** Implement full photon conversion reconstruction (`gamfit`/`gamgamnw`), HPC/EMF $\pi^0$/shower splitting (`emmass`/`fgmass`), full RICH ray-tracing/ring finding (`richall`/`ringscan`/`ribmean`), and topological HCAL clustering (`hctanaxx`).
- [ ] **Full live DDB calibration wiring:** Wire all remaining `reco::calibration` fixers (`vdalign`, `vdbeam`, `glbali`, `tpcfix`, `idbfix`, `odbfix`, `fcafix`, `fcbfix`, `mucfix`, `ricfix`) into `EventReconstructionPipeline` driven by live `FOR050–056` binary KAPACK condition records beyond TPC `ABST0`.

### Tier 3 — Simulation Fidelity (`delphipp_sim` vs `delsim36`/`geant315`, `v1.3`)
- [ ] **HepMC3 input reader for `delphipp_sim`:** Accept external MC truth events from Pythia8, Sherpa, or Herwig alongside the built-in toy $e^+e^- \to q\bar{q}/\mu^+\mu^-/e^+e^-$ generator.
- [ ] **Detailed geometry & material physics:** Upgrade simplified cylinder/plane layers and parameterized showers to full `ddapp600` geometry, radiative/material effects (bremsstrahlung, conversions, hadronic interactions, $\delta$-rays), and DDB-driven channel efficiency/dead maps (`vdeffi`).

### Tier 4 — Modern HEP Outputs (ROOT / EDM4hep) & Optional Legacy Writers (`v1.4`)
Because DELPHI++ already parses full event trees (`ShortDST`, `TanagraStore`, `SIM_` truth, calorimeter provenance, jets, V0s) and CI already runs in CVMFS/container environments, nothing blocks writing modern **ROOT** analysis formats directly while keeping the core build dependency-free:
- [ ] **Optional native C++ ROOT exporter (`-DDELPHIPP_WITH_ROOT=ON`, default `OFF`):** Find `ROOT` (`Tree`, `ROOTNTuple`, `RIO`) optionally in CMake and add `--root-out <file.root>` to `delphipp_reco` and `delphipp_sim` (writing standard `TTree` / `RNTuple` branches for run/event metadata, tracks, Short-DST particles, truth `SIM_` links, jets, V0s, b-tag, and triggers — replacing legacy `hntuple`/`qc_ntuple` ntuples with direct `ROOT` and/or `EDM4hep` schemas).
- [ ] **Dependency-free `uproot` / Parquet converter:** Add a lightweight Python tool (`tools/export_to_root.py`) converting DELPHI++ NDJSON/CSV/HepMC3 outputs to `.root` via `uproot`/`awkward` on systems without a C++ ROOT installation.
- [ ] **Optional legacy ZEBRA DST writers:** Add binary `DTOP` (Short-DST) and `LONGDST` (`longdst`/`moddst`) writers only if downstream legacy Fortran tools need to ingest DELPHI++-reconstructed DSTs.

## Static Codebase Scale (`simana_v94d`)

- **`.car` files:** `164` (`810,903` non-comment Fortran lines, `10,418` routines, `2,735` COMMON blocks)
- Full per-package inventory & dependency graph: [docs/inventory/SUMMARY.md](inventory/SUMMARY.md)
- **Intentionally Retired Legacy Dependencies:** CERNLIB runtime libraries (`kernlib`, `hbook`, `fatmen`, `kupack`, `khpack600`, `ux26`/`uxxx`), Patchy cradles (`*cra*.car`), `qc_ntuple`/`hntuple`, and legacy Fortran MC generators (`jetset`, `pythi561`, `koralz40`, `eurodec`, `photos`) are replaced by standard C++20, Pythia8/HepMC3, CSV/NDJSON, optional ROOT/`uproot`, and `ConditionDatabase::load_kapack`.
