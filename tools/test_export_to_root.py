#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""Unit and uproot round-trip tests for tools/export_to_root.py."""

from __future__ import annotations

import importlib.util
import json
import math
import os
import tempfile
import unittest
from pathlib import Path

try:
    from tools.export_to_root import build_event_columns, export_to_root
except ImportError:
    from export_to_root import build_event_columns, export_to_root

HAS_UPROOT = all(
    importlib.util.find_spec(mod) is not None
    for mod in ("uproot", "awkward", "numpy")
)


class ExportToRootTests(unittest.TestCase):
    def _write_sample_inputs(self, tdir: Path) -> tuple[Path, Path]:
        csv_path = tdir / "dst.csv"
        csv_path.write_text(
            "run,event,particle_id,charge,pid,px,py,pz,energy,impact_rphi_cm,impact_z_cm,ecal_gev,hcal_gev,tpc_dedx,muon_tag\n"
            "-47014,1,1,1,11,3.0,4.0,0.0,5.000000026,0.001,0.002,5.0,0.0,1.45,0\n"
            "-47014,1,2,-1,2212,-1.0,0.0,0.0,1.3719937,-0.002,-0.001,0.2,1.1,1.30,0\n"
            "-47014,2,1,0,22,0.0,0.0,2.5,2.5,0.0,0.0,2.5,0.0,0.0,0\n",
            encoding="utf-8",
        )
        summary_path = tdir / "summary.json"
        summary_path.write_text(
            json.dumps(
                {
                    "events_count": 2,
                    "events": [
                        {
                            "run": -47014,
                            "event": 1,
                            "zebra_banks": 24,
                            "raw_blocklets": 10,
                            "kalman_refits": 2,
                            "jets": 2,
                            "v0_candidates": 0,
                            "dst_particles": 2,
                            "visible_energy_gev": 6.37199,
                            "thrust": 0.94,
                            "y_cut_3to2": 0.012,
                            "p_event_btag": 0.25,
                            "t4_accept": True,
                            "conditions": {"abst0": 1.147},
                        },
                        {
                            "run": -47014,
                            "event": 2,
                            "zebra_banks": 12,
                            "raw_blocklets": 4,
                            "kalman_refits": 0,
                            "jets": 1,
                            "v0_candidates": 0,
                            "dst_particles": 1,
                            "visible_energy_gev": 2.5,
                            "thrust": 1.0,
                            "y_cut_3to2": 0.0,
                            "p_event_btag": 1.0,
                            "t4_accept": False,
                            "conditions": {"abst0": 1.147},
                        },
                    ],
                }
            ),
            encoding="utf-8",
        )
        return csv_path, summary_path

    def test_build_columns_csv_and_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            csv_path, summary_path = self._write_sample_inputs(tdir)
            cols = build_event_columns(csv_path=csv_path, summary_path=summary_path)
            self.assertEqual(cols["run"], [-47014, -47014])
            self.assertEqual(cols["event"], [1, 2])
            self.assertEqual(cols["n_particles"], [2, 1])
            self.assertEqual(cols["t4_accept"], [1, 0])
            # Positron (+1, pid=11) -> signed PDG -11; anti-proton (-1, pid=2212) -> -2212; photon -> 22
            self.assertEqual(cols["part_pdg"], [[-11, -2212], [22]])
            self.assertAlmostEqual(cols["part_m"][0][1], 0.938272088, places=5)
            self.assertEqual(cols["part_m"][1][0], 0.0)
            self.assertAlmostEqual(cols["abst0"][0], 1.147, places=4)

    def test_rejects_empty_and_mismatched_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            empty_csv = tdir / "empty.csv"
            empty_csv.write_text(
                "run,event,particle_id,charge,pid,px,py,pz,energy\n",
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                build_event_columns(csv_path=empty_csv)

            empty_summary = tdir / "empty_sum.json"
            empty_summary.write_text('{"events": []}', encoding="utf-8")
            with self.assertRaises(ValueError):
                build_event_columns(summary_path=empty_summary)

    def test_uproot_write_and_readback(self) -> None:
        if not HAS_UPROOT:
            if os.environ.get("CI"):
                self.fail("uproot/awkward/numpy must be installed in CI")
            self.skipTest("uproot/awkward/numpy not installed")
        import uproot

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            csv_path, summary_path = self._write_sample_inputs(tdir)
            root_path = tdir / "delphipp_events.root"
            n = export_to_root(root_path, csv_path=csv_path, summary_path=summary_path)
            self.assertEqual(n, 2)
            self.assertTrue(root_path.is_file())

            with uproot.open(root_path) as rf:
                tree = rf["events"]
                self.assertEqual(tree.num_entries, 2)
                arr = tree.arrays(library="ak")
                self.assertEqual(arr["run"].to_list(), [-47014, -47014])
                self.assertEqual(arr["event"].to_list(), [1, 2])
                self.assertEqual(arr["part_pdg"].to_list(), [[-11, -2212], [22]])
                self.assertTrue(math.isclose(arr["part_m"][0][1], 0.9382721, rel_tol=1e-5))
                self.assertAlmostEqual(float(arr["thrust"][0]), 0.94, places=4)


if __name__ == "__main__":
    unittest.main()
