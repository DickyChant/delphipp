#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""Subprocess CLI test suite for delphipp_reco (Issues #12, #17, #18)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Iterable


def _discover_binaries() -> tuple[Path | None, Path | None]:
    repo_root = Path(__file__).resolve().parents[1]
    env_reco = os.environ.get("DELPHIPP_RECO_BIN")
    env_sim = os.environ.get("DELPHIPP_SIM_BIN")
    reco = Path(env_reco) if env_reco else None
    sim = Path(env_sim) if env_sim else None
    if reco is None or sim is None:
        for build_dir in sorted(repo_root.glob("build*")):
            cand_reco = build_dir / "apps" / ("delphipp_reco.exe" if os.name == "nt" else "delphipp_reco")
            cand_sim = build_dir / "apps" / ("delphipp_sim.exe" if os.name == "nt" else "delphipp_sim")
            if reco is None and cand_reco.is_file():
                reco = cand_reco
            if sim is None and cand_sim.is_file():
                sim = cand_sim
    return reco, sim


RECO_BIN, SIM_BIN = _discover_binaries()
EXPLICIT_BINS_REQUIRED = False


def _ascii_word(tag: str) -> int:
    padded = (tag + "    ")[:4].encode("ascii")
    return struct.unpack(">i", padded)[0]


def _pack_fz_bank(
    idh: str,
    orig_addr: int,
    nl: int = 0,
    ns: int = 0,
    links: Iterable[int] = (),
    iwords: Iterable[int] = (),
    next_link: int = 0,
    up_link: int = 0,
    idn: int = 1,
    status: int = 0,
) -> dict:
    return {
        "idh": idh,
        "orig_addr": orig_addr,
        "nl": nl,
        "ns": ns,
        "links": list(links),
        "iwords": list(iwords),
        "next_link": next_link,
        "up_link": up_link,
        "idn": idn,
        "status": status,
    }


def _build_cernlib_fz_stream(records: list[dict], phys_words: int = 900) -> bytes:
    """Build a valid big-endian CERNLIB ZEBRA FZ Exchange stream."""
    sync_words = (0x0123CDEF, 0x80708070, 0x4321ABCD, 0x80618061)
    check_word = 0x4640E400  # 12345.0f
    pilot_version = 37700
    steering_words = 8
    reloc_base = 1000

    logical_words: list[int] = []
    lr_starts: list[int] = []

    for rec in records:
        banks = rec["banks"]
        run_no = int(rec["run"])
        evt_no = int(rec["event"])
        top_hint = rec.get("top_bank", "")

        addr_map: dict[int, int] = {}
        bank_orig_l: list[int] = []
        cur_off = 0
        for b in banks:
            nl = max(0, int(b["nl"]))
            nd = len(b["iwords"])
            new_l = reloc_base + cur_off + nl
            bank_orig_l.append(new_l)
            if b["orig_addr"] > 0:
                addr_map[b["orig_addr"]] = new_l
            cur_off += nl + 9 + nd

        def remap(old_addr: int) -> int:
            return addr_map.get(old_addr, 0) if old_addr > 0 else 0

        mat: list[int] = []
        for b in banks:
            nl = max(0, int(b["nl"]))
            ns = max(0, min(nl, int(b["ns"])))
            iwords = b["iwords"]
            nd = len(iwords)
            links = b["links"]
            for j in range(nl, 0, -1):
                old_lv = links[j - 1] if j - 1 < len(links) else 0
                mat.append(remap(old_lv) & 0xFFFFFFFF)
            mat.append(remap(b["next_link"]) & 0xFFFFFFFF)
            mat.append(remap(b["up_link"]) & 0xFFFFFFFF)
            mat.append(0)
            mat.append(int(b["idn"]) & 0xFFFFFFFF)
            mat.append(_ascii_word(b["idh"]) & 0xFFFFFFFF)
            mat.append(nl & 0xFFFFFFFF)
            mat.append(ns & 0xFFFFFFFF)
            mat.append(nd & 0xFFFFFFFF)
            mat.append(int(b["status"]) & 0xFFFFFFFF)
            for w in iwords:
                mat.append(int(w) & 0xFFFFFFFF)

        iuhead = [0] * 11
        iuhead[3] = 16
        iuhead[4] = 4
        iuhead[5] = run_no
        iuhead[8] = evt_no
        if "uh_date" in rec:
            iuhead[9] = int(rec["uh_date"])
            iuhead[10] = int(rec.get("uh_time", 0))

        lentry = bank_orig_l[0] if bank_orig_l else 0
        if top_hint:
            for idx, b in enumerate(banks):
                if b["idh"] == top_hint:
                    lentry = bank_orig_l[idx]
                    break

        nwuhio = 1 + len(iuhead)
        nwbk = len(mat)
        nwtab = 2 if nwbk > 0 else 0
        nwlr = 10 + nwuhio + nwtab + nwbk

        lr_starts.append(len(logical_words))
        logical_words.extend(
            [
                nwlr,
                2,  # EventNormal
                check_word,
                pilot_version,
                0,
                0,
                0,
                0,
                nwtab,
                nwbk,
                lentry,
                nwuhio,
                2,
            ]
        )
        logical_words.extend(w & 0xFFFFFFFF for w in iuhead)
        if nwtab == 2:
            logical_words.extend([reloc_base, reloc_base + nwbk])
        logical_words.extend(mat)

    lr_starts.append(len(logical_words))
    logical_words.extend([4, 5])  # EndOfFile

    payload_cap = phys_words - steering_words
    out = bytearray()
    offset = 0
    lr_cursor = 0
    blk_idx = 0
    while offset < len(logical_words):
        while lr_cursor < len(lr_starts) and lr_starts[lr_cursor] < offset:
            lr_cursor += 1
        pilot_off = 0
        if lr_cursor < len(lr_starts) and lr_starts[lr_cursor] < offset + payload_cap:
            pilot_off = steering_words + (lr_starts[lr_cursor] - offset)

        blk = list(sync_words) + [phys_words, blk_idx, 0, pilot_off]
        chunk = logical_words[offset : offset + payload_cap]
        blk.extend(chunk)
        blk.extend([0] * (phys_words - len(blk)))
        out.extend(struct.pack(f">{phys_words}I", *blk))
        offset += len(chunk)
        blk_idx += 1
    return bytes(out)


def _make_tpc_raw_event_banks(
    run: int,
    event: int,
    head_date: int | None = None,
    head_time: int | None = None,
) -> list[dict]:
    """Create minimal TOP -> RAW -> RTPC -> RAWD (+ optional HEAD) bank tree."""
    # Single TPC pad hit in endplate 0, sector 0, row 5, time_bin 150, charge 60
    tpc_word = (0 << 28) | (0 << 24) | (5 << 20) | (150 << 8) | 60
    raw_blocklet = [5, (5 << 8), 0, 0, tpc_word]
    b_tpc = _pack_fz_bank("RAWD", 140, nl=0, ns=0, iwords=raw_blocklet, up_link=150)
    p_tpc = _pack_fz_bank("RTPC", 150, nl=5, ns=5, links=[0, 0, 0, 0, 140], iwords=[15, 0], up_link=500)
    raw_links = [0] * 22
    raw_links[8 - 1] = 150
    b_raw = _pack_fz_bank("RAW ", 500, nl=22, ns=22, links=raw_links, iwords=[15, 0], up_link=600)
    b_top = _pack_fz_bank("TOP ", 600, nl=7, ns=7, links=[500, 0, 0, 0, 0, 0, 0], iwords=[1])
    banks = [b_tpc, p_tpc, b_raw, b_top]
    if head_date is not None and head_time is not None:
        banks.append(_pack_fz_bank("HEAD", 700, nl=0, ns=0, iwords=[1, head_date, head_time, run, event]))
    return banks


def _make_sim_truth_banks(run: int, event: int) -> list[dict]:
    """Create minimal SIM_ -> SP -> ST truth bank tree."""
    f2i = lambda f: struct.unpack(">i", struct.pack(">f", f))[0]
    sp_words = [0, f2i(0.01), f2i(-0.02), f2i(0.5), 0, 0]
    st_words = [
        f2i(211.0),
        f2i(3.0),
        f2i(4.0),
        f2i(5.0),
        f2i(math.hypot(5.0, math.hypot(3.0, 4.0))),
        f2i(math.hypot(3.0, 4.0, 5.0)),
        f2i(1.0),
        f2i(0.13957),
        0,
        0,
        0,
        0,
        0,
    ]
    b_sim = _pack_fz_bank("SIM_", 100, nl=2, ns=2, links=[200, 0], iwords=[run, event])
    b_sp = _pack_fz_bank("SP  ", 200, nl=2, ns=1, links=[300, 0], iwords=sp_words, up_link=100)
    b_st = _pack_fz_bank("ST  ", 300, nl=5, ns=1, links=[0, 200, 0, 0, 0], iwords=st_words, up_link=200)
    return [b_sim, b_sp, b_st]


def _pack_kapack_key(key: str, max_pack: int = 4) -> list[int]:
    """Encode key using KAPACK base-100 packing (matches cargo_decoder.cpp)."""
    mp = max(1, min(max_pack, 4))
    words: list[int] = []
    i = 0
    while i < len(key):
        acc = 0
        for _ in range(mp):
            acc *= 100
            if i < len(key):
                u = ord(key[i])
                i += 1
                acc += (u - 31) if (32 <= u <= 126) else 0
        words.append(acc)
    return words


def _build_minimal_kapack(abst0_94: float, abst0_95: float) -> bytes:
    """Build a valid 2-block KAPACK v2 binary with two ABST0 intervals."""
    block_words = 128
    num_blocks = 2
    words = [0] * (block_words * num_blocks)

    def add_entry(pos: int, key: str, valid_d: int, valid_t: int, ent_d: int, ent_t: int, val: float) -> int:
        pk = _pack_kapack_key(key, 4)
        key_len = 1 + len(pk)
        payload = [valid_d, valid_t, ent_d, ent_t] + [0] * 13 + [struct.unpack("<I", struct.pack("<f", val))[0]]
        entry_len = 1 + key_len + len(payload)
        words[pos - 1] = entry_len
        words[pos] = key_len
        p = pos + 1
        for kw in pk:
            words[p] = kw
            p += 1
        for pw in payload:
            words[p] = pw
            p += 1
        return pos + entry_len

    pos = 25
    pos = add_entry(pos, "CALB:GLOB$TPC*.GLOB$ENP0:SLOW", 940101, 1, 990101, 120000, abst0_94)
    pos = add_entry(pos, "CALB:GLOB$TPC*.GLOB$ENP0:SLOW", 950101, 1, 990101, 120000, abst0_95)

    words[0] = 1
    words[1] = 1
    words[3] = 1
    words[4] = 1
    words[5] = 25
    words[6] = pos
    words[12] = 2
    words[13] = num_blocks
    words[14] = block_words
    words[15] = 4
    words[23] = 0x01E648F1
    words[block_words] = 2
    return struct.pack(f"<{len(words)}I", *(w & 0xFFFFFFFF for w in words))


class DelphippRecoCliTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if RECO_BIN is None or SIM_BIN is None:
            if EXPLICIT_BINS_REQUIRED:
                raise RuntimeError(f"Required binaries missing: reco={RECO_BIN}, sim={SIM_BIN}")
            raise unittest.SkipTest("C++ binaries not built (run via ctest)")
        if not RECO_BIN.is_file() or not SIM_BIN.is_file():
            raise RuntimeError(f"Binary path does not exist: reco={RECO_BIN}, sim={SIM_BIN}")

    def _run_reco(self, args: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [str(RECO_BIN), *args],
            capture_output=True,
            text=True,
            check=False,
        )

    def _run_sim(self, args: list[str]) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [str(SIM_BIN), *args],
            capture_output=True,
            text=True,
            check=False,
        )

    def test_interleaved_sim_and_top_export_and_max_events(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            fz_path = tdir / "interleaved.fz"
            sim_res = self._run_sim(
                ["--events", "3", "--process", "qqbar", "--seed", "42", "--out", str(fz_path)]
            )
            self.assertEqual(sim_res.returncode, 0, sim_res.stderr)

            # Full export: 3 reconstructed TOP events (NOT 6 SIM_+TOP rows)
            sum_full = tdir / "summary_full.json"
            out_full = tdir / "out_full.json"
            csv_full = tdir / "dst_full.csv"
            hm_full = tdir / "events_full.hepmc3"
            res = self._run_reco(
                [
                    "--input", str(fz_path),
                    "--summary-json", str(sum_full),
                    "--out", str(out_full),
                    "--csv-out", str(csv_full),
                    "--hepmc-out", str(hm_full),
                ]
            )
            self.assertEqual(res.returncode, 0, res.stderr)

            summary = json.loads(sum_full.read_text(encoding="utf-8"))
            self.assertEqual(summary["events_count"], 3)
            self.assertEqual(summary["truth_records_count"], 3)
            self.assertFalse(summary["include_truth_records"])
            self.assertEqual(len(summary["events"]), 3)
            keys = [(e["run"], e["event"]) for e in summary["events"]]
            self.assertEqual(keys, [(-47014, 1), (-47014, 2), (-47014, 3)])
            for ev in summary["events"]:
                self.assertEqual(ev["top_bank"], "TOP")
                self.assertFalse(ev["is_truth_record"])
                self.assertGreater(ev["raw_blocklets"], 0)
                self.assertTrue(ev["associated_truth"]["present"])
                self.assertEqual(ev["associated_truth"]["top_bank"], "SIM_")
                self.assertGreater(ev["associated_truth"]["st_particles"], 0)

            out_data = json.loads(out_full.read_text(encoding="utf-8"))
            self.assertIsInstance(out_data, list)
            self.assertEqual(len(out_data), 3)
            self.assertEqual(
                [(item["events"][0]["run"], item["events"][0]["event"]) for item in out_data],
                keys,
            )

            with csv_full.open(encoding="utf-8", newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertGreater(len(rows), 0)
            csv_keys = sorted({(int(r["run"]), int(r["event"])) for r in rows})
            self.assertEqual(csv_keys, sorted(keys))

            hepmc_text = hm_full.read_text(encoding="utf-8")
            self.assertIn("HepMC::Asciiv3-START_EVENT_LISTING", hepmc_text)
            self.assertIn("HepMC::Asciiv3-END_EVENT_LISTING", hepmc_text)
            e_lines = [ln for ln in hepmc_text.splitlines() if ln.startswith("E ")]
            self.assertEqual(len(e_lines), 3)
            self.assertEqual([int(ln.split()[1]) for ln in e_lines], [1, 2, 3])

            # --max-events 1 must export reconstructed event 1 (TOP, raw_blocklets > 0), NOT SIM_
            sum_one = tdir / "summary_one.json"
            out_one = tdir / "out_one.json"
            csv_one = tdir / "dst_one.csv"
            hm_one = tdir / "events_one.hepmc3"
            res_one = self._run_reco(
                [
                    "--input", str(fz_path),
                    "--max-events", "1",
                    "--summary-json", str(sum_one),
                    "--out", str(out_one),
                    "--csv-out", str(csv_one),
                    "--hepmc-out", str(hm_one),
                ]
            )
            self.assertEqual(res_one.returncode, 0, res_one.stderr)
            s1 = json.loads(sum_one.read_text(encoding="utf-8"))
            self.assertEqual(s1["events_count"], 1)
            self.assertEqual(s1["events"][0]["top_bank"], "TOP")
            self.assertEqual(s1["events"][0]["event"], 1)
            self.assertGreater(s1["events"][0]["raw_blocklets"], 0)
            o1 = json.loads(out_one.read_text(encoding="utf-8"))
            self.assertEqual(len(o1["events"]), 1)
            self.assertEqual(o1["events"][0]["event"], 1)
            with csv_one.open(encoding="utf-8", newline="") as f:
                c1_rows = list(csv.DictReader(f))
            self.assertEqual({int(r["event"]) for r in c1_rows}, {1})
            hm1_e = [ln for ln in hm_one.read_text(encoding="utf-8").splitlines() if ln.startswith("E ")]
            self.assertEqual(len(hm1_e), 1)
            self.assertEqual(int(hm1_e[0].split()[1]), 1)

            # Opt-in --include-truth-records exports both SIM_ (labeled truth) and TOP
            sum_truth = tdir / "summary_with_truth.json"
            res_truth = self._run_reco(
                [
                    "--input", str(fz_path),
                    "--include-truth-records",
                    "--summary-json", str(sum_truth),
                ]
            )
            self.assertEqual(res_truth.returncode, 0, res_truth.stderr)
            st = json.loads(sum_truth.read_text(encoding="utf-8"))
            self.assertTrue(st["include_truth_records"])
            self.assertEqual(st["events_count"], 6)
            self.assertEqual(
                [e["record_kind"] for e in st["events"]],
                ["truth_sim", "reconstructed"] * 3,
            )

    def test_top_only_duplicate_and_truth_only_streams(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)

            # 1. TOP-only stream with duplicate (run, event)
            top_dup_fz = tdir / "top_dup.fz"
            top_dup_fz.write_bytes(
                _build_cernlib_fz_stream(
                    [
                        {"run": -47014, "event": 1, "top_bank": "TOP ", "banks": _make_tpc_raw_event_banks(-47014, 1)},
                        {"run": -47014, "event": 1, "top_bank": "TOP ", "banks": _make_tpc_raw_event_banks(-47014, 1)},
                        {"run": -47014, "event": 2, "top_bank": "TOP ", "banks": _make_tpc_raw_event_banks(-47014, 2)},
                    ]
                )
            )
            sum_top = tdir / "sum_top.json"
            res_top = self._run_reco(["--input", str(top_dup_fz), "--summary-json", str(sum_top)])
            self.assertEqual(res_top.returncode, 0, res_top.stderr)
            sj = json.loads(sum_top.read_text(encoding="utf-8"))
            self.assertEqual(sj["events_count"], 2)
            self.assertEqual(sj["duplicate_physics_events_skipped"], 1)
            self.assertEqual([(e["run"], e["event"]) for e in sj["events"]], [(-47014, 1), (-47014, 2)])
            self.assertTrue(all(e["raw_blocklets"] > 0 for e in sj["events"]))

            sum_top1 = tdir / "sum_top1.json"
            res_top1 = self._run_reco(["--input", str(top_dup_fz), "--max-events", "1", "--summary-json", str(sum_top1)])
            self.assertEqual(res_top1.returncode, 0, res_top1.stderr)
            self.assertEqual(json.loads(sum_top1.read_text(encoding="utf-8"))["events_count"], 1)

            # 2. Truth-only SIM_ stream: 0 physics events in default mode, exits 0 cleanly
            sim_only_fz = tdir / "sim_only.fz"
            sim_only_fz.write_bytes(
                _build_cernlib_fz_stream(
                    [
                        {"run": -47014, "event": 1, "top_bank": "SIM_", "banks": _make_sim_truth_banks(-47014, 1)},
                        {"run": -47014, "event": 2, "top_bank": "SIM_", "banks": _make_sim_truth_banks(-47014, 2)},
                    ]
                )
            )
            sum_sim = tdir / "sum_sim.json"
            out_sim = tdir / "out_sim.json"
            csv_sim = tdir / "csv_sim.csv"
            hm_sim = tdir / "hm_sim.hepmc3"
            res_sim_def = self._run_reco(
                [
                    "--input", str(sim_only_fz),
                    "--summary-json", str(sum_sim),
                    "--out", str(out_sim),
                    "--csv-out", str(csv_sim),
                    "--hepmc-out", str(hm_sim),
                ]
            )
            self.assertEqual(res_sim_def.returncode, 0, res_sim_def.stderr)
            s_sim = json.loads(sum_sim.read_text(encoding="utf-8"))
            self.assertEqual(s_sim["events_count"], 0)
            self.assertEqual(s_sim["truth_records_count"], 2)
            self.assertEqual(json.loads(out_sim.read_text(encoding="utf-8")), [])
            self.assertEqual(len(csv_sim.read_text(encoding="utf-8").splitlines()), 1)
            self.assertEqual(
                [ln for ln in hm_sim.read_text(encoding="utf-8").splitlines() if ln.startswith("E ")],
                [],
            )

            # Opt-in --include-truth-records exports those 2 truth records
            sum_sim_opt = tdir / "sum_sim_opt.json"
            res_sim_opt = self._run_reco(
                ["--input", str(sim_only_fz), "--include-truth-records", "--summary-json", str(sum_sim_opt)]
            )
            self.assertEqual(res_sim_opt.returncode, 0, res_sim_opt.stderr)
            so = json.loads(sum_sim_opt.read_text(encoding="utf-8"))
            self.assertEqual(so["events_count"], 2)
            self.assertTrue(all(e["is_truth_record"] for e in so["events"]))

    def test_invalid_cli_args_and_unwritable_outputs_fail(self) -> None:
        bad_invocations = [
            ["--unknown-flag"],
            ["unexpected_positional"],
            ["--input"],
            ["--out"],
            ["--summary-json"],
            ["--csv-out"],
            ["--hepmc-out"],
            ["--root-out"],
            ["--ddb"],
            ["--ddb-asc"],
            ["--ddb-kapack"],
            ["--run"],
            ["--event"],
            ["--max-events"],
            ["--abst0"],
            ["--run", "abc"],
            ["--run", "47014xyz"],
            ["--event", "-1"],
            ["--event", "1.5"],
            ["--max-events", "0"],
            ["--max-events", "-3"],
            ["--max-events", "2abc"],
            ["--abst0", "0"],
            ["--abst0", "-1.1"],
            ["--abst0", "nan"],
            ["--abst0", "1.1abc"],
        ]
        for args in bad_invocations:
            with self.subTest(args=args):
                res = self._run_reco(args)
                self.assertNotEqual(res.returncode, 0, f"Expected failure for {args}")
                self.assertTrue(res.stderr.strip(), f"Expected stderr for {args}")

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            fz_path = tdir / "valid.fz"
            fz_path.write_bytes(
                _build_cernlib_fz_stream(
                    [{"run": 47014, "event": 1, "top_bank": "TOP ", "banks": _make_tpc_raw_event_banks(47014, 1)}]
                )
            )
            missing_dir = tdir / "does_not_exist"
            for flag, fname in [
                ("--out", "a.json"),
                ("--summary-json", "b.json"),
                ("--csv-out", "c.csv"),
                ("--hepmc-out", "d.hepmc3"),
            ]:
                bad_target = str(missing_dir / fname)
                with self.subTest(mode="synthetic", flag=flag):
                    r_syn = self._run_reco([flag, bad_target])
                    self.assertNotEqual(r_syn.returncode, 0)
                with self.subTest(mode="fz", flag=flag):
                    r_fz = self._run_reco(["--input", str(fz_path), flag, bad_target])
                    self.assertNotEqual(r_fz.returncode, 0)

            # --root-out without DELPHIPP_WITH_ROOT fails cleanly and writes no partial file
            root_target = tdir / "out.root"
            r_root = self._run_reco(["--root-out", str(root_target)])
            if r_root.returncode != 0:
                self.assertIn("DELPHIPP_WITH_ROOT", r_root.stderr)
                self.assertFalse(root_target.exists())

    def test_json_escaping_for_special_filenames(self) -> None:
        if os.name == "nt":
            self.skipTest('POSIX filename test with " and \\ characters')
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            special_name = 'evil"quote\\backslash.fz'
            fz_path = tdir / special_name
            fz_path.write_bytes(
                _build_cernlib_fz_stream(
                    [{"run": 47014, "event": 1, "top_bank": "TOP ", "banks": _make_tpc_raw_event_banks(47014, 1)}]
                )
            )
            sum_path = tdir / "escaped_summary.json"
            res = self._run_reco(["--input", str(fz_path), "--summary-json", str(sum_path)])
            self.assertEqual(res.returncode, 0, res.stderr)
            parsed = json.loads(sum_path.read_text(encoding="utf-8"))
            self.assertEqual(parsed["input"], str(fz_path))

    def test_two_interval_conditions_and_loader_checks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Two events in same run 47014 with HEAD timestamps spanning 1994 and 1995 intervals
            fz_path = tdir / "two_intervals.fz"
            fz_path.write_bytes(
                _build_cernlib_fz_stream(
                    [
                        {
                            "run": 47014,
                            "event": 1,
                            "top_bank": "TOP ",
                            "banks": _make_tpc_raw_event_banks(47014, 1, head_date=940526, head_time=120000),
                        },
                        {
                            "run": 47014,
                            "event": 2,
                            "top_bank": "TOP ",
                            "banks": _make_tpc_raw_event_banks(47014, 2, head_date=950201, head_time=100000),
                        },
                    ]
                )
            )

            asc_path = tdir / "calib_two.asc"
            asc_path.write_text(
                "*DBRECORD\n"
                "CALB   GLOB$TPC*.GLOB$ENP0.W\n"
                "  940101,000001,990101,120000\n"
                "*DBFIELD SLOW\n"
                " 3,SLOW,14., 1.10208\n"
                "*DBRECORD\n"
                "CALB   GLOB$TPC*.GLOB$ENP0.W\n"
                "  950101,000001,990101,120000\n"
                "*DBFIELD SLOW\n"
                " 3,SLOW,14., 1.45600\n",
                encoding="utf-8",
            )

            sum_path = tdir / "cond_summary.json"
            out_path = tdir / "cond_banks.json"
            res = self._run_reco(
                [
                    "--input", str(fz_path),
                    "--ddb", str(asc_path),
                    "--strict-conditions",
                    "--summary-json", str(sum_path),
                    "--out", str(out_path),
                ]
            )
            self.assertEqual(res.returncode, 0, res.stderr)
            s = json.loads(sum_path.read_text(encoding="utf-8"))
            self.assertEqual(s["events_count"], 2)
            c0 = s["events"][0]["conditions"]
            c1 = s["events"][1]["conditions"]
            self.assertAlmostEqual(c0["abst0"], 1.10208, places=4)
            self.assertEqual(c0["query_date"], 940526)
            self.assertEqual(c0["provenance"], "HEAD_bank")
            self.assertFalse(c0["fallback"])
            self.assertEqual(c0["valid_from_date"], 940101)

            self.assertAlmostEqual(c1["abst0"], 1.45600, places=4)
            self.assertEqual(c1["query_date"], 950201)
            self.assertEqual(c1["provenance"], "HEAD_bank")
            self.assertFalse(c1["fallback"])
            self.assertEqual(c1["valid_from_date"], 950101)

            # Verify resolved ABST0 propagated to per-event TER banks in --out
            banks_out = json.loads(out_path.read_text(encoding="utf-8"))
            ter0 = [b for b in banks_out[0]["events"][0]["banks"] if b["idh"] == "TER"]
            ter1 = [b for b in banks_out[1]["events"][0]["banks"] if b["idh"] == "TER"]
            self.assertTrue(ter0 and ter1)
            self.assertAlmostEqual(ter0[0]["fwords"]["1"], 1.10208, places=4)
            self.assertAlmostEqual(ter1[0]["fwords"]["1"], 1.45600, places=4)

            # Binary KAPACK via --ddb-kapack also resolves two intervals cleanly
            kap_path = tdir / "calib_two.kap"
            kap_path.write_bytes(_build_minimal_kapack(1.11111, 1.55555))
            sum_kap = tdir / "cond_kap.json"
            res_kap = self._run_reco(
                [
                    "--input", str(fz_path),
                    "--ddb-kapack", str(kap_path),
                    "--strict-conditions",
                    "--summary-json", str(sum_kap),
                ]
            )
            self.assertEqual(res_kap.returncode, 0, res_kap.stderr)
            sk = json.loads(sum_kap.read_text(encoding="utf-8"))
            self.assertAlmostEqual(sk["events"][0]["conditions"]["abst0"], 1.11111, places=4)
            self.assertAlmostEqual(sk["events"][1]["conditions"]["abst0"], 1.55555, places=4)

            # Real FZ with --strict-conditions and no --ddb fails (no fake pre-seeded DB)
            res_no_db = self._run_reco(["--input", str(fz_path), "--strict-conditions"])
            self.assertNotEqual(res_no_db.returncode, 0)

            # Partial DB (only 950101) fails in strict mode on 940526 event (no pre-seeded 940101)
            only95_asc = tdir / "only95.asc"
            only95_asc.write_text(
                "*DBRECORD\n"
                "CALB   GLOB$TPC*.GLOB$ENP0.W\n"
                "  950101,000001,990101,120000\n"
                "*DBFIELD SLOW\n"
                " 3,SLOW,14., 1.45600\n",
                encoding="utf-8",
            )
            res_partial = self._run_reco(
                ["--input", str(fz_path), "--ddb-asc", str(only95_asc), "--strict-conditions"]
            )
            self.assertNotEqual(res_partial.returncode, 0)

            # Explicit missing / 0-record --ddb / --ddb-asc / --ddb-kapack ALWAYS fails
            empty_asc = tdir / "empty.asc"
            empty_asc.write_text("! comment only, zero DB records\n", encoding="utf-8")
            bad_kap = tdir / "empty.kap"
            bad_kap.write_bytes(b"NOT_KAPACK")
            for flag, path in [
                ("--ddb", str(tdir / "missing.asc")),
                ("--ddb-asc", str(empty_asc)),
                ("--ddb", str(empty_asc)),
                ("--ddb-kapack", str(bad_kap)),
                ("--ddb-kapack", str(tdir / "missing.kap")),
            ]:
                with self.subTest(flag=flag, path=path):
                    r_bad = self._run_reco(["--input", str(fz_path), flag, path])
                    self.assertNotEqual(r_bad.returncode, 0)


def main() -> int:
    global RECO_BIN, SIM_BIN, EXPLICIT_BINS_REQUIRED
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--reco", type=Path, default=None)
    parser.add_argument("--sim", type=Path, default=None)
    known, remaining = parser.parse_known_args()
    if known.reco is not None:
        RECO_BIN = known.reco
        EXPLICIT_BINS_REQUIRED = True
    if known.sim is not None:
        SIM_BIN = known.sim
        EXPLICIT_BINS_REQUIRED = True
    suite_argv = [sys.argv[0], *remaining]
    res = unittest.main(module=__name__, argv=suite_argv, exit=False)
    return 0 if res.result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
