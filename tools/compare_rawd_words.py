#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""Compare CERNLIB FZIN and DELPHI++ RAWD payloads as exact 32-bit words."""

import argparse
import itertools
import re
from pathlib import Path

HEX_WORD = re.compile(r"[0-9a-fA-F]{8}")
DECIMAL = re.compile(r"-?[0-9]+")


def parse_words(text: str, source: str):
    events = {}
    current = None
    for idx, line in enumerate(text.splitlines(), 1):
        fields = line.split()
        if not fields or not fields[0].startswith("RAWD_"):
            continue
        marker, *data = fields
        try:
            if marker == "RAWD_EVENT" and len(data) == 2 and all(
                DECIMAL.fullmatch(x) for x in data
            ):
                current = tuple(map(int, data))
                if current in events:
                    raise ValueError(f"duplicate run/event {current}")
                events[current] = {}
            elif marker == "RAWD_BANK" and current is not None and len(data) >= 5:
                if not all(DECIMAL.fullmatch(x) for x in data[:4]):
                    raise ValueError("invalid RAWD address or word count")
                slot, pmb, rawd, nd = map(int, data[:4])
                address = (slot, pmb, rawd)
                bank_id = data[4]
                if not HEX_WORD.fullmatch(bank_id):
                    raise ValueError(f"invalid raw leaf bank ID at {address}")
                words = data[5:]
                if not 5 <= slot <= 22 or pmb < 1 or rawd < 1:
                    raise ValueError(f"invalid RAWD address {address}")
                if nd < 2 or len(words) != nd or not all(
                    HEX_WORD.fullmatch(word) for word in words
                ):
                    raise ValueError(f"invalid RAWD payload at {address} (nd={nd})")
                if address in events[current]:
                    raise ValueError(f"duplicate RAWD address {address}")
                events[current][address] = (bytes.fromhex(bank_id), tuple(int(word, 16) for word in words))
            else:
                raise ValueError("invalid or out-of-order RAWD marker")
        except ValueError as error:
            raise ValueError(f"{source}:{idx}: {error}") from error
    if not events or not any(events.values()):
        raise ValueError(f"{source}: no TOP records with RAWD payloads compared")
    return events


def compare_words(reference: str, candidate: str) -> str:
    ref = parse_words(reference, "CERNLIB")
    cpp = parse_words(candidate, "DELPHI++")
    if ref.keys() != cpp.keys():
        raise ValueError(
            f"TOP record coverage differs: missing={sorted(ref.keys() - cpp.keys())}, "
            f"extra={sorted(cpp.keys() - ref.keys())}"
        )

    n_banks = n_words = 0
    for event, ref_banks in ref.items():
        cpp_banks = cpp[event]
        if ref_banks.keys() != cpp_banks.keys():
            raise ValueError(
                f"run/event {event}: RAWD address coverage differs: "
                f"missing={sorted(ref_banks.keys() - cpp_banks.keys())}, "
                f"extra={sorted(cpp_banks.keys() - ref_banks.keys())}"
            )
        for address, (bank_id, words) in ref_banks.items():
            other_id, other = cpp_banks[address]
            if bank_id != other_id:
                raise ValueError(
                    f"run/event {event}, (slot, PMB, leaf) {address}: "
                    f"bank ID differs: CERNLIB={bank_id!r}, DELPHI++={other_id!r}"
                )
            for offset, (a, b) in enumerate(itertools.zip_longest(words, other), 1):
                if a != b:
                    prefix = f"run/event {event}, (slot, PMB, RAWD) {address}, word {offset}"
                    if a is None or b is None:
                        raise ValueError(f"{prefix}: word count {len(words)} != {len(other)}")
                    raise ValueError(
                        f"{prefix}: CERNLIB=0x{a:08x}, DELPHI++=0x{b:08x}, XOR=0x{a^b:08x}"
                    )
            n_banks += 1
            n_words += len(words)
    return f"PASS: {len(ref)} TOP records, {n_banks} raw leaf banks, {n_words} exact 32-bit words."


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    try:
        print(compare_words(args.reference.read_text(), args.candidate.read_text()))
    except (OSError, ValueError) as error:
        print(f"FAIL: {error}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
