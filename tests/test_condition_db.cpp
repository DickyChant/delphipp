// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>

#include "delphipp/db/condition_db.hpp"

namespace {

void check_cond(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "test_condition_db FAILED at line " << line << ": "
              << expr << '\n';
    std::abort();
  }
}

}  // namespace

#define CHECK(expr) check_cond((expr), #expr, __LINE__)

int main() {
  using namespace delphipp::db;

  ConditionDatabase db;

  // Base full record before 1994 (drift velocity word 1 = 6.72, ABST0 word 14 = 1.147)
  db.add_record(ConditionRecord{
      .table = "CALB",
      .path = "GLOB$TPC*.GLOB$ENP0",
      .is_word_update = false,
      .valid_from = {931101, 0},
      .entered_on = {940601, 120000},
      .field = "SLOW",
      .words = {{1, 6.72f}, {14, 1.147f}},
  });

  // Exact format of simana_v94d/ddb/tpct0_94c.asc
  std::istringstream asc(R"(
*DBRECORD
CALB   GLOB$TPC*.GLOB$ENP0.W
  940101,000001,990101,120000
*DBFIELD SLOW
!94C reprocessing: absolute T0 1.147 - 0.04492 time bins (TPC z +-232 um)
 3,SLOW,14., 1.10208
*DBRECORD
CALB   GLOB$TPC*.GLOB$ENP0.W
  950101,000001,990101,120000
*DBFIELD SLOW
!94C reprocessing: restore absolute T0 for 1995
 3,SLOW,14., 1.147
*DBRECORD
CALB   GLOB$TPC*.GLOB$ENP0.W
  940101,000001,260101,120000
*DBFIELD SLOW
!Post-2000 entry should be excluded by DELANA default cutoff (2000-01-01)
 3,SLOW,14., 9.999
)");

  const std::size_t parsed = db.load_ascii(asc);
  CHECK(parsed == 3);

  // Before 1994: ABST0 = 1.147
  const auto pre94 = db.resolve_field("CALB", "GLOB$TPC*.GLOB$ENP0", "SLOW", {931115, 120000});
  CHECK(std::fabs(pre94.at(1) - 6.72f) < 1e-5f);
  CHECK(std::fabs(pre94.at(14) - 1.147f) < 1e-5f);

  // During 1994 (run 47014, May 1994): drift velocity untouched, ABST0 = 1.10208
  const auto in94 = db.resolve_field("CALB", "GLOB$TPC*.GLOB$ENP0", "SLOW", {940526, 120000});
  CHECK(std::fabs(in94.at(1) - 6.72f) < 1e-5f);
  CHECK(std::fabs(in94.at(14) - 1.10208f) < 1e-5f);

  const auto in94_det = db.resolve_word_detailed("CALB", "GLOB$TPC*.GLOB$ENP0", "SLOW", 14, {940526, 120000});
  CHECK(in94_det.has_value());
  CHECK(std::fabs(in94_det->value - 1.10208f) < 1e-5f);
  CHECK(in94_det->valid_from.yymmdd == 940101);
  CHECK(in94_det->entered_on.yymmdd == 990101);
  CHECK(in94_det->is_word_update);
  CHECK(in94_det->matched_records == 2);

  // In 1995: ABST0 restored to 1.147
  const auto in95 = db.resolve_word("CALB", "GLOB$TPC*.GLOB$ENP0", "SLOW", 14, {950201, 0});
  CHECK(in95.has_value());
  CHECK(std::fabs(*in95 - 1.147f) < 1e-5f);

  // Malformed or empty ASCII streams yield 0 records
  ConditionDatabase empty_db;
  std::istringstream bad_asc("*DBRECORD\nCALB GLOB$TPC*.GLOB$ENP0.W\nBADDATE,0\n*DBFIELD SLOW\n 3,SLOW,14., 1.1\n");
  CHECK(empty_db.load_ascii(bad_asc) == 0);
  std::istringstream garbage("not a condition database at all\n");
  CHECK(empty_db.load_ascii(garbage) == 0);

  std::cout << "test_condition_db: PASS\n";
  return 0;
}
