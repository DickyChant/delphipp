#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export DELPHI++ CSV particle tables and/or summary JSON to a ROOT TTree.

Requires ``uproot``, ``awkward``, and ``numpy`` when writing ``.root`` files.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

_PDG_MASS_GEV = {
    11: 0.000510999,
    13: 0.1056583755,
    211: 0.13957039,
    321: 0.493677,
    2212: 0.938272088,
}


def signed_pdg_code(pid: int, charge: int) -> int:
    """Return signed PDG code matching delphipp::dst::signed_pdg_code."""
    if charge < 0 and pid in (11, 13):
        return pid
    if charge > 0 and pid in (11, 13):
        return -pid
    return -pid if charge < 0 else pid


def consistent_mass_gev(pid: int, charge: int, px: float, py: float, pz: float, energy: float) -> float:
    """Return rest mass [GeV] matching delphipp::dst::consistent_mass_gev."""
    if charge != 0 and pid in _PDG_MASS_GEV:
        return _PDG_MASS_GEV[pid]
    if charge == 0 and pid == 22:
        return 0.0
    p2 = px * px + py * py + pz * pz
    m2 = energy * energy - p2
    if charge == 0 and m2 <= 1e-4 * energy * energy:
        return 0.0
    return math.sqrt(max(0.0, m2))


def _load_csv_particles(csv_path: Path) -> tuple[list[tuple[int, int]], dict[tuple[int, int], list[dict[str, Any]]]]:
    if not csv_path.is_file():
        raise FileNotFoundError(f"CSV file not found: {csv_path}")
    ordered_keys: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    by_event: dict[tuple[int, int], list[dict[str, Any]]] = defaultdict(list)

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        required = {
            "run",
            "event",
            "particle_id",
            "charge",
            "pid",
            "px",
            "py",
            "pz",
            "energy",
        }
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"CSV header missing required DELPHI++ columns: {csv_path}")
        for row in reader:
            run = int(row["run"])
            evt = int(row["event"])
            key = (run, evt)
            if key not in seen:
                seen.add(key)
                ordered_keys.append(key)
            charge = int(row["charge"])
            pid = int(row["pid"])
            px = float(row["px"])
            py = float(row["py"])
            pz = float(row["pz"])
            en = float(row["energy"])
            by_event[key].append(
                {
                    "id": int(row["particle_id"]),
                    "charge": charge,
                    "pdg": signed_pdg_code(pid, charge),
                    "px": px,
                    "py": py,
                    "pz": pz,
                    "energy": en,
                    "mass": consistent_mass_gev(pid, charge, px, py, pz, en),
                    "impact_rphi_cm": float(row.get("impact_rphi_cm", 0.0) or 0.0),
                    "impact_z_cm": float(row.get("impact_z_cm", 0.0) or 0.0),
                    "ecal_gev": float(row.get("ecal_gev", 0.0) or 0.0),
                    "hcal_gev": float(row.get("hcal_gev", 0.0) or 0.0),
                    "tpc_dedx": float(row.get("tpc_dedx", 0.0) or 0.0),
                    "muon_tag": int(row.get("muon_tag", 0) or 0),
                }
            )
    return ordered_keys, by_event


def _load_summary_events(summary_path: Path) -> list[dict[str, Any]]:
    if not summary_path.is_file():
        raise FileNotFoundError(f"Summary JSON file not found: {summary_path}")
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or not isinstance(data.get("events"), list):
        raise ValueError(f"Summary JSON does not contain an 'events' array: {summary_path}")
    return data["events"]


def build_event_columns(
    csv_path: Path | None = None,
    summary_path: Path | None = None,
) -> dict[str, list[Any]]:
    """Build scalar + jagged column lists ready to write into a ROOT TTree."""
    if csv_path is None and summary_path is None:
        raise ValueError("Provide at least one of csv_path or summary_path")

    csv_keys: list[tuple[int, int]] = []
    csv_parts: dict[tuple[int, int], list[dict[str, Any]]] = {}
    if csv_path is not None:
        csv_keys, csv_parts = _load_csv_particles(csv_path)

    summary_events: list[dict[str, Any]] | None = None
    if summary_path is not None:
        summary_events = _load_summary_events(summary_path)

    cols: dict[str, list[Any]] = {
        "run": [],
        "event": [],
        "n_particles": [],
        "visible_energy_gev": [],
        "zebra_banks": [],
        "raw_blocklets": [],
        "kalman_refits": [],
        "n_jets": [],
        "n_v0": [],
        "thrust": [],
        "y_cut_3to2": [],
        "p_event_btag": [],
        "t4_accept": [],
        "abst0": [],
    }
    if csv_path is not None:
        for bname in (
            "part_id",
            "part_charge",
            "part_pdg",
            "part_px",
            "part_py",
            "part_pz",
            "part_e",
            "part_m",
            "part_impact_rphi_cm",
            "part_impact_z_cm",
            "part_ecal_gev",
            "part_hcal_gev",
            "part_tpc_dedx",
            "part_muon_tag",
        ):
            cols[bname] = []

    def append_particles(plist: list[dict[str, Any]]) -> None:
        cols["part_id"].append([p["id"] for p in plist])
        cols["part_charge"].append([p["charge"] for p in plist])
        cols["part_pdg"].append([p["pdg"] for p in plist])
        cols["part_px"].append([p["px"] for p in plist])
        cols["part_py"].append([p["py"] for p in plist])
        cols["part_pz"].append([p["pz"] for p in plist])
        cols["part_e"].append([p["energy"] for p in plist])
        cols["part_m"].append([p["mass"] for p in plist])
        cols["part_impact_rphi_cm"].append([p["impact_rphi_cm"] for p in plist])
        cols["part_impact_z_cm"].append([p["impact_z_cm"] for p in plist])
        cols["part_ecal_gev"].append([p["ecal_gev"] for p in plist])
        cols["part_hcal_gev"].append([p["hcal_gev"] for p in plist])
        cols["part_tpc_dedx"].append([p["tpc_dedx"] for p in plist])
        cols["part_muon_tag"].append([p["muon_tag"] for p in plist])

    if summary_events is not None:
        if not summary_events:
            raise ValueError("Summary JSON contains 0 events; refusing empty ROOT tree")
        seen_summary_keys: set[tuple[int, int]] = set()
        for ev in summary_events:
            run = int(ev["run"])
            evt = int(ev["event"])
            key = (run, evt)
            seen_summary_keys.add(key)
            plist = csv_parts.get(key, [])
            cond = ev.get("conditions") if isinstance(ev.get("conditions"), dict) else {}
            cols["run"].append(run)
            cols["event"].append(evt)
            cols["n_particles"].append(len(plist) if csv_path is not None else int(ev.get("dst_particles", 0)))
            cols["visible_energy_gev"].append(float(ev.get("visible_energy_gev", sum(p["energy"] for p in plist))))
            cols["zebra_banks"].append(int(ev.get("zebra_banks", 0)))
            cols["raw_blocklets"].append(int(ev.get("raw_blocklets", 0)))
            cols["kalman_refits"].append(int(ev.get("kalman_refits", 0)))
            cols["n_jets"].append(int(ev.get("jets", 0)))
            cols["n_v0"].append(int(ev.get("v0_candidates", 0)))
            cols["thrust"].append(float(ev.get("thrust", 0.5)))
            cols["y_cut_3to2"].append(float(ev.get("y_cut_3to2", 0.0)))
            cols["p_event_btag"].append(float(ev.get("p_event_btag", 1.0)))
            cols["t4_accept"].append(1 if ev.get("t4_accept", False) else 0)
            cols["abst0"].append(float(cond.get("abst0", 0.0)))
            if csv_path is not None:
                append_particles(plist)
        if csv_path is not None:
            orphan_keys = [k for k in csv_keys if k not in seen_summary_keys]
            if orphan_keys:
                raise ValueError(f"CSV contains events absent from summary JSON: {orphan_keys[:3]}")
    else:
        if not csv_keys:
            raise ValueError("CSV contains 0 particle rows; refusing empty ROOT tree")
        for key in csv_keys:
            plist = csv_parts[key]
            cols["run"].append(key[0])
            cols["event"].append(key[1])
            cols["n_particles"].append(len(plist))
            cols["visible_energy_gev"].append(sum(p["energy"] for p in plist))
            cols["zebra_banks"].append(0)
            cols["raw_blocklets"].append(0)
            cols["kalman_refits"].append(0)
            cols["n_jets"].append(0)
            cols["n_v0"].append(0)
            cols["thrust"].append(0.5)
            cols["y_cut_3to2"].append(0.0)
            cols["p_event_btag"].append(1.0)
            cols["t4_accept"].append(0)
            cols["abst0"].append(0.0)
            append_particles(plist)

    return cols


def export_to_root(
    out_path: Path,
    csv_path: Path | None = None,
    summary_path: Path | None = None,
    tree_name: str = "events",
) -> int:
    """Convert DELPHI++ CSV/summary outputs into a ROOT TTree via uproot."""
    cols = build_event_columns(csv_path=csv_path, summary_path=summary_path)
    try:
        import awkward as ak
        import numpy as np
        import uproot
    except ImportError as exc:
        raise RuntimeError(
            "export_to_root.py requires 'uproot', 'awkward', and 'numpy' "
            "(pip install uproot awkward numpy)"
        ) from exc

    int_scalars = {
        "run",
        "event",
        "n_particles",
        "zebra_banks",
        "raw_blocklets",
        "kalman_refits",
        "n_jets",
        "n_v0",
        "t4_accept",
    }
    int_jagged = {"part_id", "part_charge", "part_pdg", "part_muon_tag"}

    tree_data: dict[str, Any] = {}
    for name, values in cols.items():
        if name.startswith("part_"):
            dtype = np.int32 if name in int_jagged else np.float32
            tree_data[name] = ak.values_astype(ak.from_iter(values), dtype)
        elif name in int_scalars:
            tree_data[name] = np.asarray(values, dtype=np.int32)
        else:
            tree_data[name] = np.asarray(values, dtype=np.float32)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with uproot.recreate(out_path) as f:
        f[tree_name] = tree_data
    return len(cols["run"])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Output .root file path")
    parser.add_argument("--csv", type=Path, default=None, help="Input delphipp_reco CSV table")
    parser.add_argument("--summary", type=Path, default=None, help="Input delphipp_reco --summary-json file")
    parser.add_argument("--tree", default="events", help="Output TTree name (default: events)")
    args = parser.parse_args(argv)

    if args.csv is None and args.summary is None:
        parser.error("Provide at least one of --csv or --summary")

    n_events = export_to_root(
        out_path=args.out,
        csv_path=args.csv,
        summary_path=args.summary,
        tree_name=args.tree,
    )
    print(f"Wrote {n_events} event(s) to {args.out} (tree '{args.tree}')")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
