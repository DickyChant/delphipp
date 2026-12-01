<!--
SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
SPDX-License-Identifier: GPL-3.0-or-later
-->
# DELPHI++ Full Reconstruction & Simulation Roadmap

**North-Star Goal:** Standalone, pure-C++20 DELPHI simulation and event reconstruction (**DELSIM + DELANA + Full/Short DST**, targeting 1994D reprocessing parity) with zero Fortran or CERNLIB runtime dependencies, validated against frozen `simana_v94d` reference outputs on runs `47014` and `54738` and closed-loop Pythia8/DELPHI++ E2E runs.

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
| **v1.0 Wave C — Hardware FASTBUS/LTD Framing & 94D Validation** | `core/raw_blocklet_header.hpp` 4-word RAWD + `0x5A5A`/`0xA5A5`/LTD marker support across all subdetectors; ongoing per-event bank tolerance tuning against frozen 1994D DELANA dumps (`47014`/`54738`) | Framing done; 94D bank tolerance tuning ongoing |

## Static Codebase Scale (`simana_v94d`)

- **`.car` files:** `164` (`810,903` non-comment Fortran lines, `10,418` routines, `2,735` COMMON blocks)
- Full per-package inventory & dependency graph: [docs/inventory/SUMMARY.md](inventory/SUMMARY.md)
- **Intentionally Replaced Legacy Dependencies:** CERNLIB (`kernlib`, `hbook`, `fatmen`, `kupack`, `khpack600`), Patchy cradles (`*cra*.car`), and legacy Fortran MC generators (`jetset`, `pythi561`, `koralz40`, `eurodec`, `photos`) are replaced by standard C++20, Pythia8, CSV/NDJSON/HepMC3, and `ConditionDatabase::load_kapack`.
