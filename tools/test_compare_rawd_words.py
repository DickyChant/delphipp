#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
# SPDX-License-Identifier: GPL-3.0-or-later

import unittest

from tools.compare_rawd_words import compare_words

SAMPLE = """CERNLIB diagnostic output
RAWD_EVENT 1 -47014 1 1
RAWD_BANK 6 1 1 3 52415744 80000000 ffffffff 7fa12345
RAWD_BANK 6 1 2 2 48504144 01234567 89abcdef
RAWD_EVENT 2 -47014 2 1
"""


class CompareRawdWordsTest(unittest.TestCase):
    def test_identical_word_patterns(self):
        other = SAMPLE.replace("ffffffff", "FFFFFFFF")
        self.assertIn("2 TOP records, 2 raw leaf banks, 5 exact", compare_words(SAMPLE, other))

    def test_one_bit_mutation_fails(self):
        other = SAMPLE.replace("7fa12345", "7fa12344")
        with self.assertRaisesRegex(ValueError, r"word 3: .*XOR=0x00000001"):
            compare_words(SAMPLE, other)

    def test_wrong_detector_bank_id_fails(self):
        with self.assertRaisesRegex(ValueError, "bank ID differs"):
            compare_words(SAMPLE, SAMPLE.replace("48504144", "52415744"))

    def test_nonempty_coverage_required(self):
        with self.assertRaisesRegex(ValueError, "no TOP records with RAWD payloads"):
            compare_words("RAWD_EVENT 1 -47014 1 1", "RAWD_EVENT 1 -47014 1 1")

    def test_missing_empty_top_record_fails(self):
        with self.assertRaisesRegex(ValueError, "TOP record coverage differs"):
            compare_words(SAMPLE, SAMPLE.replace("RAWD_EVENT 2 -47014 2 1\n", ""))

    def test_missing_bank_fails(self):
        with self.assertRaisesRegex(ValueError, "RAWD address coverage differs"):
            compare_words(SAMPLE, SAMPLE.replace("RAWD_BANK 6 1 2 2 48504144 01234567 89abcdef\n", ""))

    def test_truncated_word_line_fails(self):
        with self.assertRaisesRegex(ValueError, "invalid RAWD payload"):
            compare_words(SAMPLE, SAMPLE.replace(" 89abcdef", ""))

    def test_duplicate_event_and_bank_fail(self):
        with self.assertRaisesRegex(ValueError, "duplicate main run/event"):
            compare_words(SAMPLE, SAMPLE + "RAWD_EVENT 3 -47014 1 1\n")
        repeated = "RAWD_BANK 6 1 1 3 52415744 80000000 ffffffff 7fa12345\n"
        with self.assertRaisesRegex(ValueError, "duplicate RAWD address"):
            compare_words(SAMPLE, SAMPLE.replace(repeated, repeated * 2))

    def test_status_records_share_run_event_without_colliding(self):
        other = ("RAWD_EVENT 1 -47014 0 16\n"
                 "RAWD_EVENT 2 -47014 0 16\n"
                 "RAWD_EVENT 3 -47014 0 26\n"
                 + SAMPLE.replace("RAWD_EVENT 1", "RAWD_EVENT 4")
                         .replace("RAWD_EVENT 2", "RAWD_EVENT 5"))
        self.assertIn("16: 2, 26: 1", compare_words(other, other))
        with self.assertRaisesRegex(ValueError, "TOP record coverage differs"):
            compare_words(other, other.replace("0 26", "0 56"))

    def test_expected_main_keys_and_nonempty_payload(self):
        ready = SAMPLE.replace("RAWD_EVENT 2 -47014 2 1\n", "")
        self.assertIn("PASS", compare_words(ready, ready, expected_main=1))
        with self.assertRaisesRegex(ValueError, "generated main-event keys differ"):
            compare_words(ready, ready, expected_main=2)
        with self.assertRaisesRegex(ValueError, "have no raw payloads"):
            compare_words(SAMPLE, SAMPLE, expected_main=2)
