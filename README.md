<!--
SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
SPDX-License-Identifier: GPL-3.0-or-later
-->
# DELPHI++ (`delphipp`)

Pure-C++20 standalone rewrite of the **DELPHI** simulation and reconstruction software (`simana_v94d`, targeting 1994D LEP1 parity), with **zero Fortran or CERNLIB runtime dependencies**.

- **API Documentation (GitHub Pages):** https://dickychant.github.io/delphipp/
- **Full Reconstruction Roadmap:** [docs/ROADMAP.md](docs/ROADMAP.md)
- **Static Fortran Inventory Summary:** [docs/inventory/SUMMARY.md](docs/inventory/SUMMARY.md)

## Architecture Overview

```text
Pythia8 / HepMC3 / SimEvent
  │
  ▼
sim/ (delphipp::sim + delphipp::sim::calo_pid + delphipp_sim CLI)
  ├── RK4 Lorentz-force stepping (delsim36 / geant315) + Highland MS + Bethe-Bloch dE/dx
  └── Tracker, Calorimeter, Timing, Muon, & RICH digitization -> TOP/RAW/RAWD + SIM_/SP/ST
  │
  ▼  (or external DELSIM / DELANA ZEBRA FZ: .fadsim / .sdst / .fz)
io/fz_zebra_parser   (BE/LE Exchange physical blocks, steering/fast blocks, bank materializer)
  │
  ▼
core/ZebraStoreView  +  db/ConditionDatabase (94D .asc + binary FOR050-056 KAPACK B-tree)
core/MagneticField   (real 41-barrel + 39-endcap UFIDAT solenoid map)
core/raw_blocklet_header (DELPHI 4-word RAWD & 0x5A5A/0xA5A5 FASTBUS/LTD blocklet framing)
  │
  ▼
pipeline/EventReconstructionPipeline
  ├── Raw blocklets & subdetector unpacking (18 detectors -> TanagraStore TDR/TER)
  ├── Calibration & alignment fixers (reco/calibration: vdalign/glbali/tpcfix/hacfix36/mucfix/ricfix)
  ├── Global tracking: ambiguity solver (fxsolv) -> Kalman refit (Highland MS) -> TKR
  ├── Primary & V0 vertexing (pxfvtx, recv022) + T1-T4 trigger (reco/trigger)
  └── Particle ID & b-tagging (reco/pid: elepha32, muflag, pxhaid, pxrich, dedxid, aabtagxx)
  │
  ▼
dst/ShortDST  ──►  CSV  |  NDJSON  |  HepMC3 Asciiv3  |  bank_diff.py JSON
                                                            ▲
                                                            │  (CI E2E cross-check)
tools/fortran_fz_dump.f (CERNLIB FZIN reference in DELPHI container)
```

## Module Replacement Roadmap (`simana_v94d` -> C++20)

Static analysis of `simana_v94d` (`164` `.car` files, `810,903` non-comment lines, `10,418` routines, `2,735` COMMON blocks) defines the exact replacement surface below. Status is tracked across three explicit gates:

1. **Core C++20 Port**: Pure-C++20 algorithms, data structures, and unit tests implemented.
2. **Wired in `pipeline/`**: Connected to `EventReconstructionPipeline` and `delphipp_reco` on real ZEBRA FZ files.
3. **Fortran reference validation**: The legacy simulation CI compares `TOP → RAW → PMB → leaf` bank IDs and input payloads against CERNLIB FZIN word for word, with no float conversion or tolerance. Record and reconstruction summaries are separate, lower-resolution checks. This does not establish bitwise parity of reconstructed banks or of full 94D data; per-stage comparisons against pinned 94D references for runs `47014` and `54738` remain a separate goal.

### Core Infrastructure, I/O, and Condition Database

| Subsystem | Fortran Source | Non-comment Lines | DELPHI++ Module | Core C++20 Port | Wired in `pipeline/` | Fortran Parity |
|---|---|---:|---|---|---|---|
| ZEBRA / UX Store | `ux26.car` | ~10k | `core/` (`ZebraStoreView`, `OwnedZebraStore`) | Done | Yes | FZ structural match |
| TANAGRA Bank Store | `tanagra322.car` | ~10k | `core/` (`TanagraStore`: `TDR`/`TER`/`TKR`) | Done | Yes | Schema ready |
| Geometry Transforms | `ddapp600.car` | ~13k | `core/` (`dtrans`) | Done | Yes | Unit tested |
| Magnetic Field | `ufield.car` | ~1.5k | `core/` (`MagneticField`, `UFIDAT` map) | Done | Yes | Grid verified |
| Helix Extrapolation | `exx.car` | ~8k | `core/` (`PerigeeTrack` cylinder/z-plane) | Done | Yes | Unit tested |
| Condition DB & KAPACK | `cargo600.car`, `kapack600.car` | ~30k | `db/` (`ConditionDatabase`, `KapackReader`) | Done | Yes (`ABST0` + `--ddb-kapack`/`load_kapack`) | Binary B-tree & ASCII parity |
| ZEBRA FZ Exchange I/O | `zebra` (`FZ`) | — | `io/` (`FzExchange*`, `fz_zebra_parser`, `raw_blocklet`) + `core/raw_blocklet_header.hpp` | Done | Yes | E2E `FZIN` cross-check |

### Subdetector Reconstruction Modules (All 18 Detectors + RICH)

| Detector | Fortran Package | Non-comment Lines | DELPHI++ Header | Core C++20 Port | Wired in `pipeline/` | Fortran Parity |
|---|---|---:|---|---|---|---|
| **HOF** (Forward Hodoscope) | `hofana.car` | 471 | `reco/hof/hof.hpp` | Done (`unpack_td`) | Yes (`RHOF`/`EGRA`->`TDR`) | Pending full real-data `bank_diff` |
| **MUS** (Surround Muon Chambers) | `musana.car` | 1,233 | `reco/mus/mus.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + `0xFFFF` sentinel) | Yes (`EDRA`/`MUS`->`TER`) | Pending chamber hit `bank_diff` |
| **MUF** (Forward Muon Chambers) | `mufana.car` | 1,315 | `reco/muf/muf.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + LTD marker) | Yes (`RMUF`->`TER`) | Pending chamber hit `bank_diff` |
| **MUB** (Barrel Muon Chambers) | `mubana.car` | 2,783 | `reco/mub/mub.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + `EMLTIM`) | Yes (`RMUB`->`TER`) | Pending chamber hit `bank_diff` |
| **TOF** (Time of Flight) | `tofana.car` | 4,259 | `reco/tof/tof.hpp` | Done (`unpack_raw_blocklet`) | Yes (`RTOF`->`TDR`) | Pending timing `bank_diff` |
| **EMF** (Forward EM Calorimeter) | `emfana.car` | 5,181 | `reco/emf/emf.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + bit-31 OFB guard) | Yes (`REMF`->`TER`) | Pending shower `bank_diff` |
| **HAD** (Hadron Calorimeter) | `hadana.car` | 5,878 | `reco/had/had.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`RHAC`->`TER`) | Pending tower `bank_diff` |
| **STW** (ID Straw Tube Detector) | `stwana.car` | 6,561 | `reco/stw/stw.hpp` | Done (`unpack_raw_blocklet`) | Yes (`STW`/`STWR`->`TER` + seeding) | Pending real-data straw `bank_diff` |
| **LUM** / **SAT** (VSAT / SAT) | `lumana.car`, `satana.car` | 12,764 | `reco/sat/sat.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`RSAT`/`RLUM`->`TER`) | Pending luminosity `bank_diff` |
| **FCA** (Forward Chamber A) | `fcaana.car` | 8,880 | `reco/fwd/fwd_chambers.hpp` | Done (`unpack_raw_blocklet`) | Yes (`RFCA`->`TER`) | Pending wire-plane `bank_diff` |
| **STC** (Small Angle Tile Calo) | `stcana.car` | 11,582 | `reco/stc/stc.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`STC`->`TER` + Bhabha) | Pending cluster `bank_diff` |
| **VD** (Vertex Detector) | `vdana.car` | 11,720 | `reco/vd/vd.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + Sirocco header) | Yes (`RVD `->`TER` + seeding) | Pending alignment DB parity |
| **TPC** (Time Projection Chamber) | `tpcana.car` | 13,368 | `reco/tpc/tpc.hpp` | Done (`94D ABST0`, `dE/dx`, `unpack_raw_blocklet`) | Yes (`RTPC`->`TER` + seeding) | Pending pad/wire `bank_diff` |
| **OD** (Outer Detector) | `odana.car` | 16,834 | `reco/od/od.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`ROD `->`TER` + seeding) | Pending plank `bank_diff` |
| **ID** (Inner Detector) | `idana.car` | 17,494 | `reco/id/id.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5` + LTD `MK` filter) | Yes (`RID `->`TER` + seeding) | Pending jet-cell `bank_diff` |
| **FCB** (Forward Chamber B) | `fcbana.car` | 18,866 | `reco/fwd/fwd_chambers.hpp` | Done (`unpack_raw_blocklet`) | Yes (`RFCB`->`TER`) | Pending wire-plane `bank_diff` |
| **HPC** (Barrel EM Calorimeter) | `hpcana.car` | 23,187 | `reco/hpc/hpc.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`RHPC`->`TER` + Ecal) | Pending 9-layer `bank_diff` |
| **RICH** (Barrel & Forward RICH) | `richall.car` | ~30k | `reco/rich/rich.hpp` | Done (`unpack_raw_blocklet`, `0x5A5A`/`0xA5A5`) | Yes (`RRIB`/`RRIF`->`TER` + PID) | Pending ring likelihood parity |

### Global Tracking, Particle ID, Calibration, Trigger, DST, and Simulation (Post-Wave-A+B)

| Subsystem | Fortran Source | DELPHI++ Module | Core C++20 Port | Wired in `pipeline/` | Fortran Parity |
|---|---|---|---|---|---|
| Track Ambiguity Solver | `fxsolv.c`, `fxambi.car` | `reco/tracking/ambiguity_solver.hpp` | Done | Yes (raw + DST) | Deterministic node budget |
| Kalman Track Refit | `tkfb.car`, `tkff.car`, `tkrefitp.car` | `reco/tracking/kalman_fitter.hpp` | Done | Yes (pure-raw seeding -> refit) | Pending multi-surface refit parity |
| Primary & Secondary (`V0`) Vertexing | `pxfvtx.car`, `recv022.car`, `rec2nd.car` | `reco/tracking/vertex_fitter.hpp`, `v0_finder.hpp` | Done | Yes (PV in DST; V0 library) | Pending real-data vertex `bank_diff` |
| Combined Particle ID & B-Tagging | `elepha32.car`, `muflag.car`, `pxhaid.car`, `pxrich.car`, `dedxid.car`, `aabtagxx.car` | `delphipp::reco::pid` (`electron_id.hpp`, `muon_id.hpp`, `hadron_id.hpp`, `btag.hpp`) | Done | Integrated into `pipeline/` & `ShortDST` | Pending 94D PID tag parity |
| T1–T4 Trigger Simulation & Decoding | `trigger.car`, `fcabtrig.car` | `delphipp::reco::trigger` (`trigger.hpp`) | Done | Integrated into `pipeline/` | Pending trigger rate parity |
| Offline Calibration & Alignment Fixers | `vdalign.car`, `vdbeam.car`, `vdcalyd.car`, `glbali.car`, `tpcfix.car`, `idbfix.car`, `odbfix.car`, `odtiming.car`, `fcafix.car`, `fcbfix.car`, `fcbt0.car`, `hacfix36.car`, `haccorxx.car`, `mucfix.car`, `ricfix.car` | `delphipp::reco::calibration` (`vd_alignment.hpp`, `global_alignment.hpp`, `calo_muon_fixers.hpp`) | Done | Integrated into `pipeline/` | Pending live `FOR050-056` tune |
| Energy Flow, Durham Jets & Event Shapes | `eflowxx.car`, `vecsub72.car` | `dst/energy_flow.hpp` | Done (`cluster_durham_jets`, thrust, `y_32`) | Yes | Pending jet `bank_diff` |
| MC Truth Association & `DSTFIX`/`ECORR` | `evasso.car`, `dstfix31.car`, `ecorrxx.car` | `dst/event_assoc.hpp`, `dst/dst_fix.hpp` | Done (`associate_particles`, `apply_dst_fixes`) | Yes | Pending DST fix parity |
| Short/Long DST Export | `pxdst33.car`, `phdstxx.car`, `shortdst.car` | `dst/` (`short_dst.hpp`, `dst_writer.hpp`) | Done (`CSV`, `NDJSON`, `HepMC3`) | Yes (raw + `PA`/`ST` -> DST) | E2E `BANK_STAT` + `RAW_STAT` gated |
| Core & Tracker Simulation | `delsim36.car`, `geant315.car`, `vdsim.car`, `idsim.car`, `tpcsim.car`, `odsim.car`, `fcasim.car`, `fcbsim.car` | `delphipp::sim` (`sim/sim_core.hpp`, `sim/tracker_sim.hpp`) + `delphipp_sim` CLI | Done | Closed-loop `sim -> pipeline -> ShortDST` | Closed-loop verified |
| Calo, Timing, Muon & RICH Simulation | `hpcsim.car`, `emfsim.car`, `hacsim.car`, `stcsim.car`, `lumsim.car`, `tofsim.car`, `hofsim.car`, `mubsim.car`, `mufsim.car`, `mussim.car`, `richsim.car` | `delphipp::sim::calo_pid` (`sim/calo_pid/include/delphipp/sim/calo_pid_sim.hpp`) | Done | Closed-loop `sim -> pipeline -> ShortDST` | Closed-loop verified |

### What Is Still Not Converted / What Is Intentionally Replaced (Among the 164 `.car` Files)
- **Legacy CERNLIB Infrastructure & Monte Carlo Generators (`kernlib.car`, `hbook.car`, `fatmen.car`, `kupack.car`, `khpack600.car`, `jetset*`, `pythi561.car`, `koralz40.car`, `eurodec.car`, `photos.car`)**: Intentionally replaced by modern C++20 STL containers/algorithms, Pythia8, CSV/NDJSON/HepMC3 outputs, and direct filesystem access.
- **Patchy Cradles & Production Tape/Steering Jobs (`*cra*.car`, `moddst.car`, legacy batch scripts)**: Intentionally replaced by CMake targets, `ConditionDatabase::load_kapack`, `delphipp::reco::calibration`, `delphipp_reco`, and `delphipp_sim`.
- **Full 1994D Per-Event Bank Tolerance Tuning (Runs `47014` & `54738`)**: All 18 subdetectors support both compact/DELSIM and `0x5A5A`/`0xA5A5`-marked DELPHI 4-word RAWD blocklets, and all Wave A+B modules (`sim`, `sim::calo_pid`, `pid`, `trigger`, `calibration`) are implemented in pure C++20. Full 1994D run `47014`/`54738` per-event bank tolerance tuning against frozen Fortran DELANA reference dumps (and remaining hardware crate/slot calibration LUT refinements via `tools/bank_diff.py`) remains an ongoing validation check.

## Repository Layout

```text
delphipp/
├── core/        # C++20 ZEBRA store, TanagraStore, MagneticField, Helix, dtrans, raw_blocklet_header
├── db/          # Condition database (ASCII .asc + binary FOR050-056 KAPACK B-tree)
├── io/          # ZEBRA FZ Exchange reader/writer, scanner, bank-tree parser, raw blocklets
├── reco/        # 18 subdetectors + tracking (ambiguity, Kalman, PV/V0) + pid + trigger + calibration
├── sim/         # Pure-C++20 DELSIM/GEANT3 stepper, tracker digitization, & calo_pid digitization
├── dst/         # Short-DST builder, Durham jets, MC assoc, DST fixes + CSV/NDJSON/HepMC3 writers
├── pipeline/    # Unified EventReconstructionPipeline orchestrating reco, calibration, trigger & PID
├── apps/        # delphipp_reco, delphipp_fz_inspect (and delphipp_sim CLI)
├── tools/       # analyze_simana.py, bank_diff.py, fortran_fz_dump.f, compare_fortran_cpp.py
├── tests/       # C++20 unit and integration tests (CTest)
├── docs/        # ROADMAP.md, Doxyfile (doxygen-awesome-css), static inventory
└── docker/      # Reproducible Linux toolchain
```

## Quick Start (Linux / Container)

```bash
# Build C++20 libraries, apps, & run full CTest suite
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build build
ctest --test-dir build --output-on-failure

# Run standalone reconstruction on real DELSIM/DELANA .fadsim or .sdst FZ files
./build/apps/delphipp_reco \
  --input simana.sdst \
  --verbose \
  --out reco_banks.json \
  --summary-json reco_summary.json \
  --csv-out dst_particles.csv \
  --hepmc-out events.hepmc3
```

## License

Licensed under **GPL-3.0-or-later** (see [LICENSES/GPL-3.0-or-later.txt](LICENSES/GPL-3.0-or-later.txt)), consistent with `simana_v94d`.
