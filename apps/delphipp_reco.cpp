// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// DELPHI++ pure-C++20 reconstruction driver.
// Supports both:
//   1. Self-contained synthetic Z -> mu+ mu- event mode (when --input is omitted).
//   2. Real CERNLIB ZEBRA FZ Exchange file mode (--input <file.fadsim|.sdst|.fz>):
//      runs EventReconstructionPipeline across reconstructed physics events
//      (associating SIM_ MC truth records by (run, event) rather than exporting
//      truth records as reconstructed events) and exports bank_diff JSON (--out),
//      structured summary JSON (--summary-json), CSV (--csv-out), and HepMC3
//      (--hepmc-out).

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "delphipp/db/condition_db.hpp"
#include "delphipp/dst/dst_writer.hpp"
#include "delphipp/dst/root_writer.hpp"
#include "delphipp/dst/short_dst.hpp"
#include "delphipp/helix.hpp"
#include "delphipp/io/fz_exchange.hpp"
#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/magnetic_field.hpp"
#include "delphipp/pipeline/event_pipeline.hpp"
#include "delphipp/reco/mub.hpp"
#include "delphipp/reco/tof.hpp"
#include "delphipp/reco/tpc.hpp"
#include "delphipp/tanagra_store.hpp"

namespace {

enum class DdbFormat {
  Auto,
  Ascii,
  Kapack,
};

struct DdbSourceSpec {
  DdbFormat format = DdbFormat::Auto;
  std::string path;
};

struct CliOptions {
  std::string input_fz_path;
  std::vector<DdbSourceSpec> ddb_sources;
  std::string out_json_path;
  std::string summary_json_path;
  std::string csv_out_path;
  std::string hepmc_out_path;
  std::string root_out_path;
  std::int32_t run_number = 47014;
  std::int32_t event_number = 1;
  std::size_t max_events = 0;
  std::optional<float> abst0_override;
  bool include_truth_records = false;
  bool strict_conditions = false;
  bool verbose = false;
  bool show_help = false;
};

void print_usage(std::ostream& os) {
  os << "Usage: delphipp_reco [options]\n"
     << "  --input <file.fz>          Input CERNLIB ZEBRA FZ file (omit for synthetic mode)\n"
     << "  --ddb <file>               Condition DB file (ASCII .asc or binary KAPACK auto-detected)\n"
     << "  --ddb-asc <file.asc>       Condition DB ASCII update file (*DBRECORD format)\n"
     << "  --ddb-kapack <file>        Condition DB binary CERNLIB KAPACK v2 file\n"
     << "  --out <file.json>          Output bank_diff JSON file\n"
     << "  --summary-json <file.json> Output structured reconstruction summary JSON\n"
     << "  --csv-out <file.csv>       Output Short-DST particle CSV table (alias: --csv)\n"
     << "  --hepmc-out <file.hepmc3>  Output HepMC3 Asciiv3 file (alias: --hepmc)\n"
     << "  --root-out <file.root>     Output native ROOT TTree (alias: --root; requires -DDELPHIPP_WITH_ROOT=ON)\n"
     << "  --run <int>                Fallback/synthetic run number (default: 47014)\n"
     << "  --event <int>=0            Fallback/synthetic event number (default: 1)\n"
     << "  --max-events <N>           Maximum reconstructed physics events to export (N > 0)\n"
     << "  --abst0 <float>            Explicit TPC ABST0 override in time bins (> 0)\n"
     << "  --include-truth-records    Include standalone SIM_ MC truth records in exports\n"
     << "  --strict-conditions        Fail if condition DB lookup falls back for any event\n"
     << "  --verbose, -v              Print verbose reconstruction and conditions details\n"
     << "  --help, -h                 Show this help message\n";
}

bool parse_strict_int32(std::string_view s, std::int32_t& out) noexcept {
  if (s.empty() || std::isspace(static_cast<unsigned char>(s.front()))) {
    return false;
  }
  const std::string buf(s);
  char* end = nullptr;
  errno = 0;
  const long long v = std::strtoll(buf.c_str(), &end, 10);
  if (errno == ERANGE || end != buf.c_str() + buf.size() ||
      v < std::numeric_limits<std::int32_t>::min() ||
      v > std::numeric_limits<std::int32_t>::max()) {
    return false;
  }
  out = static_cast<std::int32_t>(v);
  return true;
}

bool parse_strict_positive_size(std::string_view s, std::size_t& out) noexcept {
  if (s.empty() || std::isspace(static_cast<unsigned char>(s.front())) ||
      s.front() == '-') {
    return false;
  }
  const std::string buf(s);
  char* end = nullptr;
  errno = 0;
  const unsigned long long v = std::strtoull(buf.c_str(), &end, 10);
  if (errno == ERANGE || end != buf.c_str() + buf.size() || v == 0ULL ||
      v > static_cast<unsigned long long>(std::numeric_limits<std::size_t>::max())) {
    return false;
  }
  out = static_cast<std::size_t>(v);
  return true;
}

bool parse_strict_positive_float(std::string_view s, float& out) noexcept {
  if (s.empty() || std::isspace(static_cast<unsigned char>(s.front()))) {
    return false;
  }
  const std::string buf(s);
  char* end = nullptr;
  errno = 0;
  const float v = std::strtof(buf.c_str(), &end);
  if (errno == ERANGE || end != buf.c_str() + buf.size() ||
      !std::isfinite(v) || v <= 0.0f) {
    return false;
  }
  out = v;
  return true;
}

bool parse_cli(int argc, char** argv, CliOptions& opt) {
  auto require_value = [&](int& idx, std::string_view flag, std::string_view& val_out) -> bool {
    if (idx + 1 >= argc) {
      std::cerr << "delphipp_reco: option '" << flag << "' requires a value\n";
      return false;
    }
    val_out = argv[++idx];
    if (val_out.empty()) {
      std::cerr << "delphipp_reco: option '" << flag << "' requires a non-empty value\n";
      return false;
    }
    return true;
  };

  for (int i = 1; i < argc; ++i) {
    const std::string_view arg(argv[i]);
    std::string_view val;
    if (arg == "--help" || arg == "-h") {
      opt.show_help = true;
    } else if (arg == "--input") {
      if (!require_value(i, arg, val)) return false;
      opt.input_fz_path = std::string(val);
    } else if (arg == "--ddb") {
      if (!require_value(i, arg, val)) return false;
      opt.ddb_sources.push_back({DdbFormat::Auto, std::string(val)});
    } else if (arg == "--ddb-kapack") {
      if (!require_value(i, arg, val)) return false;
      opt.ddb_sources.push_back({DdbFormat::Kapack, std::string(val)});
    } else if (arg == "--ddb-asc") {
      if (!require_value(i, arg, val)) return false;
      opt.ddb_sources.push_back({DdbFormat::Ascii, std::string(val)});
    } else if (arg == "--out") {
      if (!require_value(i, arg, val)) return false;
      opt.out_json_path = std::string(val);
    } else if (arg == "--summary-json") {
      if (!require_value(i, arg, val)) return false;
      opt.summary_json_path = std::string(val);
    } else if (arg == "--csv-out" || arg == "--csv") {
      if (!require_value(i, arg, val)) return false;
      opt.csv_out_path = std::string(val);
    } else if (arg == "--hepmc-out" || arg == "--hepmc") {
      if (!require_value(i, arg, val)) return false;
      opt.hepmc_out_path = std::string(val);
    } else if (arg == "--root-out" || arg == "--root") {
      if (!require_value(i, arg, val)) return false;
      opt.root_out_path = std::string(val);
    } else if (arg == "--run") {
      if (!require_value(i, arg, val)) return false;
      if (!parse_strict_int32(val, opt.run_number)) {
        std::cerr << "delphipp_reco: invalid integer for --run: '" << val << "'\n";
        return false;
      }
    } else if (arg == "--event") {
      if (!require_value(i, arg, val)) return false;
      std::int32_t evt_val = 0;
      if (!parse_strict_int32(val, evt_val) || evt_val < 0) {
        std::cerr << "delphipp_reco: invalid non-negative integer for --event: '" << val << "'\n";
        return false;
      }
      opt.event_number = evt_val;
    } else if (arg == "--max-events") {
      if (!require_value(i, arg, val)) return false;
      if (!parse_strict_positive_size(val, opt.max_events)) {
        std::cerr << "delphipp_reco: invalid positive integer for --max-events: '" << val << "'\n";
        return false;
      }
    } else if (arg == "--abst0") {
      if (!require_value(i, arg, val)) return false;
      float abst0_val = 0.0f;
      if (!parse_strict_positive_float(val, abst0_val)) {
        std::cerr << "delphipp_reco: invalid positive float for --abst0: '" << val << "'\n";
        return false;
      }
      opt.abst0_override = abst0_val;
    } else if (arg == "--include-truth-records") {
      opt.include_truth_records = true;
    } else if (arg == "--strict-conditions") {
      opt.strict_conditions = true;
    } else if (arg == "--verbose" || arg == "-v") {
      opt.verbose = true;
    } else {
      std::cerr << "delphipp_reco: unknown argument: " << arg << '\n';
      return false;
    }
  }
  return true;
}

// Full RFC-8259 Section 7 JSON string escaping.
std::string json_escape(std::string_view s) {
  static constexpr char kHex[] = "0123456789abcdef";
  std::string out;
  out.reserve(s.size() + 8u);
  for (const char ch : s) {
    const unsigned char uc = static_cast<unsigned char>(ch);
    switch (uc) {
      case '"':  out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\b': out += "\\b"; break;
      case '\f': out += "\\f"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (uc < 0x20u) {
          out += "\\u00";
          out.push_back(kHex[(uc >> 4) & 0x0Fu]);
          out.push_back(kHex[uc & 0x0Fu]);
        } else {
          out.push_back(ch);
        }
        break;
    }
  }
  return out;
}

float finite_or(float v, float fallback) noexcept {
  return std::isfinite(v) ? v : fallback;
}

std::string trim_right_spaces(std::string s) {
  while (!s.empty() && s.back() == ' ') {
    s.pop_back();
  }
  return s;
}

bool open_output_file(const std::string& path,
                      std::string_view label,
                      std::ofstream& ofs) {
  if (path.empty()) {
    return true;
  }
  ofs.open(path);
  if (!ofs.is_open() || !ofs.good()) {
    std::cerr << "delphipp_reco: cannot open " << label
              << " output file: " << path << '\n';
    return false;
  }
  return true;
}

bool finalize_output_file(std::ofstream& ofs,
                          const std::string& path,
                          std::string_view label) {
  if (path.empty()) {
    return true;
  }
  ofs.flush();
  if (!ofs.good()) {
    std::cerr << "delphipp_reco: failed writing/flushing " << label
              << " output file: " << path << '\n';
    return false;
  }
  ofs.close();
  if (!ofs) {
    std::cerr << "delphipp_reco: failed closing " << label
              << " output file: " << path << '\n';
    return false;
  }
  return true;
}

bool open_root_writer(const std::string& path,
                      delphipp::dst::RootTreeWriter& writer) {
  if (path.empty()) {
    return true;
  }
  std::string err;
  if (!writer.open(path, &err)) {
    std::cerr << "delphipp_reco: " << err << '\n';
    return false;
  }
  return true;
}

bool finalize_root_writer(const std::string& path,
                          delphipp::dst::RootTreeWriter& writer) {
  if (path.empty()) {
    return true;
  }
  std::string err;
  if (!writer.close(&err)) {
    std::cerr << "delphipp_reco: " << err << '\n';
    return false;
  }
  return true;
}

struct ConditionDbState {
  delphipp::db::ConditionDatabase db;
  bool is_synthetic_demo_db = false;
  bool explicit_ddb_requested = false;
  std::vector<std::string> loaded_sources;
};

std::uint32_t read_le32_bytes(const unsigned char* p) noexcept {
  return static_cast<std::uint32_t>(p[0]) |
         (static_cast<std::uint32_t>(p[1]) << 8) |
         (static_cast<std::uint32_t>(p[2]) << 16) |
         (static_cast<std::uint32_t>(p[3]) << 24);
}

bool looks_like_kapack_v2(std::istream& in) {
  const auto orig_pos = in.tellg();
  std::array<unsigned char, 64> hdr{};
  in.clear();
  in.seekg(0, std::ios::beg);
  const bool ok = static_cast<bool>(
      in.read(reinterpret_cast<char*>(hdr.data()), static_cast<std::streamsize>(hdr.size())));
  in.clear();
  in.seekg(orig_pos);
  if (!ok) {
    return false;
  }
  const std::uint32_t block_num = read_le32_bytes(hdr.data() + 0);
  const std::uint32_t version = read_le32_bytes(hdr.data() + 12 * 4);
  const std::uint32_t num_blocks = read_le32_bytes(hdr.data() + 13 * 4);
  const std::uint32_t block_words = read_le32_bytes(hdr.data() + 14 * 4);
  return block_num == 1u && version == 2u && num_blocks >= 1u && block_words >= 24u;
}

bool load_condition_database(const CliOptions& opt, ConditionDbState& state) {
  if (!opt.ddb_sources.empty()) {
    state.explicit_ddb_requested = true;
    for (const auto& src : opt.ddb_sources) {
      std::ifstream ifs(src.path, std::ios::binary);
      if (!ifs) {
        std::cerr << "delphipp_reco: cannot open condition DB file: "
                  << src.path << '\n';
        return false;
      }
      DdbFormat fmt = src.format;
      if (fmt == DdbFormat::Auto) {
        fmt = looks_like_kapack_v2(ifs) ? DdbFormat::Kapack : DdbFormat::Ascii;
      }
      std::size_t loaded = 0;
      try {
        if (fmt == DdbFormat::Kapack) {
          loaded = state.db.load_kapack(ifs);
        } else {
          loaded = state.db.load_ascii(ifs);
        }
      } catch (const std::exception& ex) {
        std::cerr << "delphipp_reco: failed reading condition DB file '"
                  << src.path << "': " << ex.what() << '\n';
        return false;
      }
      if (loaded == 0) {
        std::cerr << "delphipp_reco: condition DB file loaded 0 records: "
                  << src.path << '\n';
        return false;
      }
      state.loaded_sources.push_back(
          src.path + " (" + (fmt == DdbFormat::Kapack ? "kapack" : "ascii") +
          ", " + std::to_string(loaded) + " records)");
    }
    return true;
  }

  if (opt.input_fz_path.empty()) {
    // Synthetic demo mode seeds an explicit in-memory 94D demo snapshot.
    state.is_synthetic_demo_db = true;
    state.db.add_record(delphipp::db::ConditionRecord{
        .table = "CALB",
        .path = "GLOB$TPC*.GLOB$ENP0",
        .is_word_update = false,
        .valid_from = {931101, 0},
        .entered_on = {940601, 120000},
        .field = "SLOW",
        .words = {{1, 6.72f}, {14, delphipp::reco::tpc::kAbst0_Sim}},
    });
    std::istringstream asc(
        "*DBRECORD\nCALB GLOB$TPC*.GLOB$ENP0.W\n 940101,000001,990101,120000\n"
        "*DBFIELD SLOW\n 3,SLOW,14., 1.10208\n"
        "*DBRECORD\nCALB GLOB$TPC*.GLOB$ENP0.W\n 950101,000001,990101,120000\n"
        "*DBFIELD SLOW\n 3,SLOW,14., 1.147\n");
    state.db.load_ascii(asc);
    state.loaded_sources.push_back("builtin:synthetic_94d_demo");
    return true;
  }

  // Real FZ mode without explicit --ddb*: keep ConditionDatabase empty rather than
  // seeding synthetic demo records. Strict mode rejects missing DB unless --abst0 is set.
  if (opt.strict_conditions && !opt.abst0_override.has_value()) {
    std::cerr << "delphipp_reco: --strict-conditions requires --ddb/--ddb-asc/--ddb-kapack "
                 "or --abst0 when reconstructing FZ files\n";
    return false;
  }
  return true;
}

bool normalize_delphi_date_time(std::int32_t raw_date,
                                std::int32_t raw_time,
                                delphipp::db::DbTimestamp& ts_out) noexcept {
  if (raw_date >= 19800101 && raw_date <= 20791231) {
    raw_date %= 1000000;
  }
  if (raw_date < 101 || raw_date > 991231) {
    return false;
  }
  const std::int32_t mm = (raw_date / 100) % 100;
  const std::int32_t dd = raw_date % 100;
  if (mm < 1 || mm > 12 || dd < 1 || dd > 31) {
    return false;
  }
  if (raw_time < 0 || raw_time > 240000) {
    return false;
  }
  const std::int32_t hh = raw_time / 10000;
  const std::int32_t mi = (raw_time / 100) % 100;
  const std::int32_t ss = raw_time % 100;
  if (hh > 24 || mi >= 60 || ss >= 60) {
    return false;
  }
  ts_out = delphipp::db::DbTimestamp{raw_date, raw_time};
  return true;
}

// Run-to-validity-timestamp fallback mapping for DELPHI LEP1/LEP2 eras when
// neither HEAD nor IUHEAD carries a valid (YYMMDD, HHMMSS) stamp:
//   |run| < 45000          -> 1993-11-15 12:00:00 (pre-94 nominal ABST0 = 1.147)
//   45000 <= |run| < 52000 -> 1994-05-26 12:00:00 (May 1994, e.g. run 47014, ABST0 = 1.10208)
//   52000 <= |run| < 56000 -> 1994-11-01 12:00:00 (Nov 1994, e.g. run 54738, ABST0 = 1.10208)
//   56000 <= |run| < 66000 -> 1995-05-15 12:00:00 (1995 restored ABST0 = 1.147)
//   |run| >= 66000         -> 1996-07-01 12:00:00 (LEP2 era)
delphipp::db::DbTimestamp run_to_default_timestamp(std::int32_t run_number) noexcept {
  const std::int64_t arun = std::abs(static_cast<std::int64_t>(run_number));
  if (arun == 0) {
    return {940526, 120000};
  }
  if (arun < 45000) {
    return {931115, 120000};
  }
  if (arun < 52000) {
    return {940526, 120000};
  }
  if (arun < 56000) {
    return {941101, 120000};
  }
  if (arun < 66000) {
    return {950515, 120000};
  }
  return {960701, 120000};
}

struct ConditionLookupResult {
  float abst0 = 0.0f;
  delphipp::db::DbTimestamp query_ts{};
  std::string provenance;
  std::string source;
  std::string snapshot;
  std::string matched_path;
  delphipp::db::DbTimestamp valid_from{};
  delphipp::db::DbTimestamp entered_on{};
  bool has_matched_record = false;
  bool fallback = false;
};

std::string format_ts_tag(delphipp::db::DbTimestamp ts) {
  std::ostringstream os;
  os << ts.yymmdd << '/' << ts.hhmmss;
  return os.str();
}

ConditionLookupResult resolve_event_conditions(
    const CliOptions& opt,
    const ConditionDbState& cond_state,
    const delphipp::io::ParsedFzEvent* ev_ptr,
    std::int32_t run_number,
    bool is_synthetic) {
  ConditionLookupResult res;

  bool got_ts = false;
  if (ev_ptr != nullptr) {
    if (const auto* head = ev_ptr->find_first("HEAD");
        head != nullptr && head->iwords.size() >= 3) {
      if (normalize_delphi_date_time(head->iwords[1], head->iwords[2], res.query_ts)) {
        res.provenance = "HEAD_bank";
        got_ts = true;
      }
    }
    if (!got_ts && ev_ptr->user_header.size() >= 11) {
      if (normalize_delphi_date_time(ev_ptr->user_header[9],
                                     ev_ptr->user_header[10],
                                     res.query_ts)) {
        res.provenance = "IUHEAD_pilot";
        got_ts = true;
      }
    }
    if (!got_ts && ev_ptr->user_header.size() == 10) {
      if (normalize_delphi_date_time(ev_ptr->user_header[9], 0, res.query_ts)) {
        res.provenance = "IUHEAD_pilot";
        got_ts = true;
      }
    }
    if (!got_ts) {
      res.query_ts = run_to_default_timestamp(run_number);
      res.provenance = "run_mapped_default";
    }
  } else {
    res.query_ts = run_to_default_timestamp(run_number);
    res.provenance = "synthetic_run_mapped";
  }

  if (opt.abst0_override.has_value()) {
    res.abst0 = *opt.abst0_override;
    res.source = "cli_override";
    res.snapshot = "cli:--abst0";
    res.fallback = false;
    return res;
  }

  constexpr std::array<std::string_view, 2> kTpcPaths = {
      "GLOB$TPC*.GLOB$ENP0",
      "GLOB$TPC*.GLOB$ENP1",
  };
  for (const auto path : kTpcPaths) {
    const auto det = cond_state.db.resolve_word_detailed(
        "CALB", path, "SLOW", 14, res.query_ts);
    if (det.has_value() && std::isfinite(det->value) && det->value > 0.0f) {
      res.abst0 = det->value;
      res.valid_from = det->valid_from;
      res.entered_on = det->entered_on;
      res.matched_path = std::string(path);
      res.has_matched_record = true;
      res.fallback = false;
      res.source = cond_state.is_synthetic_demo_db ? "synthetic_94d_demo_db" : "condition_db";
      res.snapshot = "CALB:" + res.matched_path + ":SLOW[14]@valid_from=" +
                     format_ts_tag(res.valid_from) + ",entered_on=" +
                     format_ts_tag(res.entered_on);
      return res;
    }
  }

  res.fallback = true;
  if (is_synthetic) {
    res.abst0 = delphipp::reco::tpc::kAbst0_94D;
    res.source = "synthetic_default_fallback";
    res.snapshot = "none(synthetic_fallback=1.10208)";
  } else if (run_number < 0) {
    res.abst0 = delphipp::reco::tpc::kAbst0_Sim;
    res.source = "default_mc_sim_fallback";
    res.snapshot = "none(mc_sim_default=1.147)";
  } else if ((res.query_ts.yymmdd / 10000) == 94) {
    res.abst0 = delphipp::reco::tpc::kAbst0_94D;
    res.source = "default_realdata_94d_fallback";
    res.snapshot = "none(realdata_94d_default=1.10208)";
  } else {
    res.abst0 = delphipp::reco::tpc::kAbst0_Sim;
    res.source = "default_realdata_nominal_fallback";
    res.snapshot = "none(realdata_nominal_default=1.147)";
  }
  return res;
}

void write_conditions_json(std::ostream& os, const ConditionLookupResult& c) {
  os << "{\"abst0\": " << finite_or(c.abst0, 0.0f)
     << ", \"query_date\": " << c.query_ts.yymmdd
     << ", \"query_time\": " << c.query_ts.hhmmss
     << ", \"provenance\": \"" << json_escape(c.provenance) << "\""
     << ", \"source\": \"" << json_escape(c.source) << "\""
     << ", \"snapshot\": \"" << json_escape(c.snapshot) << "\""
     << ", \"fallback\": " << (c.fallback ? "true" : "false");
  if (c.has_matched_record) {
    os << ", \"matched_path\": \"" << json_escape(c.matched_path) << "\""
       << ", \"valid_from_date\": " << c.valid_from.yymmdd
       << ", \"valid_from_time\": " << c.valid_from.hhmmss
       << ", \"entered_on_date\": " << c.entered_on.yymmdd
       << ", \"entered_on_time\": " << c.entered_on.hhmmss;
  }
  os << "}";
}

void write_conditions_db_header_json(std::ostream& os,
                                     const CliOptions& opt,
                                     const ConditionDbState& cond_state) {
  os << "  \"conditions_db\": {\"loaded_records\": " << cond_state.db.record_count()
     << ", \"explicit_ddb\": " << (cond_state.explicit_ddb_requested ? "true" : "false")
     << ", \"synthetic_demo_db\": " << (cond_state.is_synthetic_demo_db ? "true" : "false")
     << ", \"entry_cutoff_yymmdd\": 0, \"entry_cutoff_hhmmss\": 0"
     << ", \"abst0_override\": ";
  if (opt.abst0_override.has_value()) {
    os << *opt.abst0_override;
  } else {
    os << "null";
  }
  os << ", \"sources\": [";
  for (std::size_t i = 0; i < cond_state.loaded_sources.size(); ++i) {
    if (i > 0) os << ", ";
    os << "\"" << json_escape(cond_state.loaded_sources[i]) << "\"";
  }
  os << "]},\n";
}

struct TruthMetadata {
  std::int32_t run = 0;
  std::int32_t event = 0;
  std::string top_bank = "SIM_";
  std::size_t zebra_banks = 0;
  std::size_t st_particles = 0;
  float truth_energy_gev = 0.0f;
  bool has_primary_vertex = false;
  std::array<float, 3> primary_vertex_cm{};
};

bool is_sim_truth_record(const delphipp::io::ParsedFzEvent& ev) {
  const std::string top = trim_right_spaces(ev.top_bank);
  if (top == "SIM_") {
    return true;
  }
  if (top.empty() && ev.find_first("SIM_") != nullptr &&
      ev.find_first("TOP ") == nullptr && ev.find_first("DTOP") == nullptr &&
      ev.find_first("MINI") == nullptr && ev.find_first("HEAD") == nullptr) {
    return true;
  }
  return false;
}

std::pair<std::int32_t, std::int32_t> resolve_raw_run_event(
    const delphipp::io::ParsedFzEvent& ev,
    std::int32_t fallback_run,
    std::int32_t fallback_evt,
    bool& used_fallback_evt) {
  used_fallback_evt = false;
  const auto* head = ev.find_first("HEAD");
  const auto* sim = ev.find_first("SIM_");

  std::int32_t run = ev.run_number;
  if (run == 0 && head != nullptr && head->iwords.size() >= 5 && head->iwords[3] != 0) {
    run = head->iwords[3];
  }
  if (run == 0 && sim != nullptr && sim->iwords.size() >= 2 && sim->iwords[0] != 0) {
    run = sim->iwords[0];
  }
  if (run == 0) {
    run = fallback_run;
  }

  std::int32_t evt = 0;
  if (ev.has_header_event_number) {
    evt = ev.event_number;
  } else if (head != nullptr && head->iwords.size() >= 5 && head->iwords[4] >= 0) {
    evt = head->iwords[4];
  } else if (sim != nullptr && sim->iwords.size() >= 2 && sim->iwords[1] >= 0) {
    evt = sim->iwords[1];
  } else if (ev.event_number > 0) {
    evt = ev.event_number;
  } else {
    evt = fallback_evt;
    used_fallback_evt = true;
  }
  return {run, evt};
}

TruthMetadata extract_truth_metadata(const delphipp::io::ParsedFzEvent& ev,
                                     std::int32_t run,
                                     std::int32_t evt) {
  TruthMetadata meta;
  meta.run = run;
  meta.event = evt;
  meta.top_bank = trim_right_spaces(ev.top_bank);
  if (meta.top_bank.empty()) {
    meta.top_bank = "SIM_";
  }
  meta.zebra_banks = ev.banks.size();

  if (const auto* sp = ev.find_first("SP  "); sp != nullptr && sp->fwords.size() >= 4) {
    const float vx = sp->fwords[1];
    const float vy = sp->fwords[2];
    const float vz = sp->fwords[3];
    if (std::isfinite(vx) && std::isfinite(vy) && std::isfinite(vz)) {
      meta.has_primary_vertex = true;
      meta.primary_vertex_cm = {vx, vy, vz};
    }
  }

  const auto st_banks = ev.find_all("ST  ");
  meta.st_particles = st_banks.size();
  double e_sum = 0.0;
  for (const auto* st : st_banks) {
    if (st != nullptr && st->fwords.size() >= 5 && std::isfinite(st->fwords[4]) &&
        st->fwords[4] > 0.0f) {
      e_sum += static_cast<double>(st->fwords[4]);
    }
  }
  meta.truth_energy_gev = finite_or(static_cast<float>(e_sum), 0.0f);
  return meta;
}

int run_synthetic_event(const CliOptions& opt,
                        const ConditionDbState& cond_state,
                        const delphipp::MagneticField& bfield) {
  const auto cond = resolve_event_conditions(
      opt, cond_state, nullptr, opt.run_number, true);
  if (opt.strict_conditions && cond.fallback) {
    std::cerr << "delphipp_reco: strict conditions failed for synthetic run="
              << opt.run_number << " (query_date=" << cond.query_ts.yymmdd
              << ", query_time=" << cond.query_ts.hhmmss << ")\n";
    return 1;
  }

  std::ofstream out_ofs;
  std::ofstream summary_ofs;
  std::ofstream csv_ofs;
  std::ofstream hm_ofs;
  delphipp::dst::RootTreeWriter root_writer;
  if (!open_output_file(opt.out_json_path, "--out", out_ofs) ||
      !open_output_file(opt.summary_json_path, "--summary-json", summary_ofs) ||
      !open_output_file(opt.csv_out_path, "--csv-out", csv_ofs) ||
      !open_output_file(opt.hepmc_out_path, "--hepmc-out", hm_ofs) ||
      !open_root_writer(opt.root_out_path, root_writer)) {
    return 1;
  }

  const float abst0_val = cond.abst0;
  const auto b0 = bfield.evaluate({0.0f, 0.0f, 0.0f});
  const float p_mu = 45.6f;
  const float inv_r = b0.bz / p_mu;
  delphipp::PerigeeTrack mu_track{
      .eps = 0.0f,
      .z0 = 0.0f,
      .theta = 1.45f,
      .phi0 = 0.35f,
      .inv_r = inv_r,
  };

  const auto at_tof =
      delphipp::propagate_to_cylinder(mu_track, delphipp::reco::tof::kTofRadiusCm);
  const auto at_mub = delphipp::propagate_to_cylinder(mu_track, 445.0f);

  delphipp::TanagraStore store;
  if (at_tof.has_value()) {
    const float r = std::hypot(at_tof->xyz[0], at_tof->xyz[1]);
    const float phi = std::atan2(at_tof->xyz[1], at_tof->xyz[0]);
    std::vector<delphipp::reco::tof::TofCounterHit> tof_hits = {
        {.counter_num = 12,
         .r_cm = r,
         .r_phi_cm = r * phi,
         .z_cm = at_tof->xyz[2],
         .pm_ext = 15.2f,
         .pm_int = 14.8f},
    };
    delphipp::reco::tof::create_td_banks(store, tof_hits);
  }

  delphipp::reco::mub::MubChamberCalib mub_ch{};
  mub_ch.tzero_ns = {100.0f, 100.0f, 100.0f};
  mub_ch.delay_poly = {0.0f, 0.5f, 0.0f, 0.0f, 0.0f};
  const auto mub_hit =
      delphipp::reco::mub::reconstruct_triplet(1, {207.3f, 500.0f, 500.0f}, mub_ch);
  if (mub_hit.has_value()) {
    const auto td_mub = store.add_tdr(delphipp::TdrBank{
        .detector_id = delphipp::reco::mub::kDetectorId,
        .submod_id = 1,
        .descriptor = 121,
        .num_points = 1,
        .words_per_point = 4,
        .data = {mub_hit->z_local_cm, mub_hit->drift_cm,
                 mub_hit->anode_time_ns, mub_hit->time_sum_ns},
    });
    if (at_mub.has_value()) {
      store.add_ter(delphipp::TerBank{
          .detector_id = delphipp::reco::mub::kDetectorId,
          .submod_id = 1,
          .descriptor = 125,
          .fwords = {at_mub->xyz[0], at_mub->xyz[1], at_mub->xyz[2], abst0_val},
          .td_refs = {td_mub},
      });
    }
  }

  std::stringstream fz_stream(std::ios::in | std::ios::out | std::ios::binary);
  {
    delphipp::io::FzExchangeWriter writer(fz_stream, 64);
    writer.write_record(delphipp::io::FzLogicalRecord{
        .type = delphipp::io::FzRecordType::EventNormal,
        .user_header = {opt.run_number, opt.event_number},
        .payload = {static_cast<std::int32_t>(store.tdr_count()),
                    static_cast<std::int32_t>(store.ter_count())},
    });
    writer.finish();
  }
  fz_stream.seekg(0);
  delphipp::io::FzExchangeReader reader(fz_stream);
  const auto fz_rec = reader.next_record();
  if (!fz_rec.has_value() || fz_rec->user_header[0] != opt.run_number) {
    std::cerr << "delphipp_reco: FZ round-trip verification failed\n";
    return 1;
  }

  std::vector<delphipp::dst::TrackPidInput> tracks = {
      {.track = mu_track, .charge = +1, .ecal_energy_gev = 0.3f, .hcal_energy_gev = 2.1f, .has_muon_hit = true},
  };
  const auto dst_ev = delphipp::dst::build_short_dst(
      opt.run_number, opt.event_number, b0.bz, tracks, {});

  if (csv_ofs.is_open()) {
    delphipp::dst::write_csv_header(csv_ofs);
    delphipp::dst::write_csv_event(csv_ofs, dst_ev);
  }
  if (hm_ofs.is_open()) {
    delphipp::dst::write_hepmc3_header(hm_ofs);
    delphipp::dst::write_hepmc3_event(hm_ofs, dst_ev);
    delphipp::dst::write_hepmc3_footer(hm_ofs);
  }
  if (root_writer.is_open()) {
    if (!root_writer.write_event(dst_ev)) {
      std::cerr << "delphipp_reco: failed writing ROOT event\n";
      return 1;
    }
  }

  if (summary_ofs.is_open()) {
    summary_ofs << "{\n"
                << "  \"input\": \"<synthetic>\",\n"
                << "  \"mode\": \"synthetic\",\n"
                << "  \"detected_zebra_fz\": false,\n"
                << "  \"include_truth_records\": " << (opt.include_truth_records ? "true" : "false") << ",\n"
                << "  \"strict_conditions\": " << (opt.strict_conditions ? "true" : "false") << ",\n"
                << "  \"truth_records_count\": 0,\n"
                << "  \"duplicate_physics_events_skipped\": 0,\n";
    write_conditions_db_header_json(summary_ofs, opt, cond_state);
    summary_ofs << "  \"events_count\": 1,\n"
                << "  \"events\": [\n"
                << "    {\"index\": 1"
                << ", \"run\": " << opt.run_number
                << ", \"event\": " << opt.event_number
                << ", \"top_bank\": \"SYNTH\""
                << ", \"record_kind\": \"synthetic\""
                << ", \"is_truth_record\": false"
                << ", \"tdr\": " << store.tdr_count()
                << ", \"ter\": " << store.ter_count()
                << ", \"dst_particles\": " << dst_ev.particles.size()
                << ", \"visible_energy_gev\": " << finite_or(dst_ev.visible_energy_gev, 0.0f)
                << ", \"conditions\": ";
    write_conditions_json(summary_ofs, cond);
    summary_ofs << "}\n  ]\n}\n";
  }

  const std::string json = store.to_bank_diff_json(opt.run_number, opt.event_number);
  if (opt.verbose) {
    const auto b_yoke = bfield.evaluate({350.0f, 0.0f, 100.0f});
    std::cout << "=== DELPHI++ Reco Summary (run=" << opt.run_number
              << ", event=" << opt.event_number << ") ===\n"
              << "  CondDB TPC ABST0       : " << abst0_val << " time bins"
              << " (date=" << cond.query_ts.yymmdd << ", time=" << cond.query_ts.hhmmss
              << ", prov=" << cond.provenance << ", src=" << cond.source
              << ", snapshot=" << cond.snapshot
              << ", fallback=" << (cond.fallback ? "true" : "false") << ")\n"
              << "  UFIELD center Bz       : " << b0.bz_tesla() << " T\n"
              << "  UFIELD yoke(350,0,100) : Bz=" << b_yoke.bz_tesla() << " T\n"
              << "  TanagraStore banks     : " << store.tdr_count() << " TDR, "
              << store.ter_count() << " TER\n"
              << "  FZ Exchange round-trip : OK (header run=" << fz_rec->user_header[0]
              << ", evt=" << fz_rec->user_header[1] << ")\n"
              << "  Bank JSON              : " << json << '\n';
  }
  if (out_ofs.is_open()) {
    out_ofs << json << '\n';
  } else if (!opt.verbose) {
    std::cout << json << '\n';
  }

  if (!finalize_output_file(out_ofs, opt.out_json_path, "--out") ||
      !finalize_output_file(summary_ofs, opt.summary_json_path, "--summary-json") ||
      !finalize_output_file(csv_ofs, opt.csv_out_path, "--csv-out") ||
      !finalize_output_file(hm_ofs, opt.hepmc_out_path, "--hepmc-out") ||
      !finalize_root_writer(opt.root_out_path, root_writer)) {
    return 1;
  }
  return 0;
}

int run_fz_file_reco(const CliOptions& opt,
                     const ConditionDbState& cond_state,
                     const delphipp::MagneticField& bfield) {
  std::ifstream ifs(opt.input_fz_path, std::ios::binary);
  if (!ifs) {
    std::cerr << "delphipp_reco: cannot open input file: " << opt.input_fz_path << '\n';
    return 1;
  }

  // Parse full event list so SIM_ truth records interleaved before/after TOP
  // do not prematurely exhaust --max-events before reconstructed events are seen.
  const auto parsed = delphipp::io::parse_fz_stream(ifs, 0);
  if (!parsed.detected_zebra_fz) {
    std::cerr << "delphipp_reco: file is not a valid CERNLIB ZEBRA FZ stream: "
              << opt.input_fz_path << '\n';
    return 1;
  }
  if (parsed.events.empty()) {
    std::cerr << "delphipp_reco: no events decoded from FZ stream: "
              << opt.input_fz_path << '\n';
    return 1;
  }

  std::map<std::pair<std::int32_t, std::int32_t>, TruthMetadata> truth_by_key;
  std::size_t truth_records_count = 0;
  {
    std::int32_t fallback_truth_evt = 1;
    for (const auto& ev : parsed.events) {
      if (!is_sim_truth_record(ev)) {
        continue;
      }
      ++truth_records_count;
      bool used_fb = false;
      const auto [trun, tevt] =
          resolve_raw_run_event(ev, opt.run_number, fallback_truth_evt, used_fb);
      if (used_fb) {
        ++fallback_truth_evt;
      }
      truth_by_key.try_emplace({trun, tevt}, extract_truth_metadata(ev, trun, tevt));
    }
  }

  struct SelectedEvent {
    const delphipp::io::ParsedFzEvent* ev = nullptr;
    std::int32_t run = 0;
    std::int32_t event = 0;
    bool is_truth = false;
    ConditionLookupResult cond;
  };

  std::vector<SelectedEvent> selected;
  std::set<std::pair<std::int32_t, std::int32_t>> seen_reco_keys;
  std::size_t duplicate_physics_events_skipped = 0;
  std::int32_t fallback_reco_evt = 1;

  for (const auto& ev : parsed.events) {
    const bool is_truth = is_sim_truth_record(ev);
    if (is_truth && !opt.include_truth_records) {
      continue;
    }
    bool used_fb = false;
    const auto [ev_run, ev_num] =
        resolve_raw_run_event(ev, opt.run_number, fallback_reco_evt, used_fb);
    if (used_fb) {
      ++fallback_reco_evt;
    }
    if (!opt.include_truth_records && trim_right_spaces(ev.top_bank) != "ZIP") {
      if (!seen_reco_keys.insert({ev_run, ev_num}).second) {
        ++duplicate_physics_events_skipped;
        continue;
      }
    }
    if (opt.max_events > 0 && selected.size() >= opt.max_events) {
      break;
    }

    auto cond = resolve_event_conditions(opt, cond_state, &ev, ev_run, false);
    if (opt.strict_conditions && cond.fallback) {
      std::cerr << "delphipp_reco: strict conditions failed for run=" << ev_run
                << ", event=" << ev_num
                << " (query_date=" << cond.query_ts.yymmdd
                << ", query_time=" << cond.query_ts.hhmmss
                << ", provenance=" << cond.provenance << ")\n";
      return 1;
    }

    selected.push_back(SelectedEvent{
        .ev = &ev,
        .run = ev_run,
        .event = ev_num,
        .is_truth = is_truth,
        .cond = std::move(cond),
    });
  }

  // Open all requested outputs upfront so unwritable paths fail fast.
  std::ofstream out_ofs;
  std::ofstream summary_ofs;
  std::ofstream csv_ofs;
  std::ofstream hm_ofs;
  delphipp::dst::RootTreeWriter root_writer;
  if (!open_output_file(opt.out_json_path, "--out", out_ofs) ||
      !open_output_file(opt.summary_json_path, "--summary-json", summary_ofs) ||
      !open_output_file(opt.csv_out_path, "--csv-out", csv_ofs) ||
      !open_output_file(opt.hepmc_out_path, "--hepmc-out", hm_ofs) ||
      !open_root_writer(opt.root_out_path, root_writer)) {
    return 1;
  }

  if (csv_ofs.is_open()) {
    delphipp::dst::write_csv_header(csv_ofs);
  }
  if (hm_ofs.is_open()) {
    delphipp::dst::write_hepmc3_header(hm_ofs);
  }

  const auto b0 = bfield.evaluate({0.0f, 0.0f, 0.0f});
  if (opt.verbose) {
    std::cout << "=== DELPHI++ Real FZ Reconstruction ===\n"
              << "  Input file        : " << opt.input_fz_path
              << " (" << parsed.file_bytes << " bytes)\n"
              << "  Endianness        : " << (parsed.is_big_endian ? "big" : "little")
              << ", phys_words=" << parsed.physical_record_words
              << ", steering=" << parsed.steering_blocks
              << ", fast=" << parsed.fast_blocks << '\n'
              << "  Decoded records   : " << parsed.events.size()
              << " (truth SIM_=" << truth_records_count
              << ", selected_export=" << selected.size()
              << ", dup_skipped=" << duplicate_physics_events_skipped
              << "), total ZEBRA banks=" << parsed.total_banks << '\n'
              << "  CondDB records    : " << cond_state.db.record_count()
              << ", include_truth=" << (opt.include_truth_records ? "true" : "false")
              << ", strict_conditions=" << (opt.strict_conditions ? "true" : "false")
              << ", UFIELD Bz(0)=" << b0.bz_tesla() << " T\n";
    if (selected.empty() && truth_records_count > 0 && !opt.include_truth_records) {
      std::cout << "  Note              : Stream contains only SIM_ MC truth records; "
                   "exporting 0 reconstructed physics events (pass --include-truth-records to inspect).\n";
    }
  }

  struct ExportedEntry {
    delphipp::pipeline::EventRecoOutput reco;
    bool is_truth = false;
    ConditionLookupResult cond;
    std::optional<TruthMetadata> associated_truth;
  };

  std::vector<std::string> event_jsons;
  std::vector<ExportedEntry> exported;
  event_jsons.reserve(selected.size());
  exported.reserve(selected.size());

  for (std::size_t idx = 0; idx < selected.size(); ++idx) {
    const auto& sel = selected[idx];
    delphipp::pipeline::EventReconstructionPipeline pipeline(bfield, sel.cond.abst0);
    auto res = pipeline.reconstruct_event(*sel.ev, sel.run, sel.event);
    res.run = sel.run;
    res.event = sel.event;
    res.dst_event.run = sel.run;
    res.dst_event.event = sel.event;

    if (csv_ofs.is_open()) {
      delphipp::dst::write_csv_event(csv_ofs, res.dst_event);
    }
    if (hm_ofs.is_open()) {
      delphipp::dst::write_hepmc3_event(hm_ofs, res.dst_event);
    }
    if (root_writer.is_open()) {
      delphipp::dst::RootEventExtras extras{
          .thrust = res.event_shape.thrust,
          .y_cut_3to2 = res.event_shape.y_cut_3to2,
          .p_event_btag = res.btag_result.p_event_btag,
          .t1_accept = res.trigger_decision.t1.t1_accept,
          .t2_accept = res.trigger_decision.t2.t2_accept,
          .t3_accept = res.trigger_decision.t3_accept,
          .t4_accept = res.trigger_decision.t4_accept,
          .raw_blocklets = static_cast<std::int32_t>(res.raw_blocklets),
          .zebra_banks = static_cast<std::int32_t>(res.zebra_banks),
          .jets = res.jets,
          .v0_candidates = res.v0_candidates,
      };
      if (!root_writer.write_event(res.dst_event, extras)) {
        std::cerr << "delphipp_reco: failed writing ROOT event\n";
        return 1;
      }
    }

    event_jsons.push_back(res.tanagra.to_bank_diff_json(res.run, res.event));

    std::optional<TruthMetadata> assoc_truth;
    if (!sel.is_truth) {
      if (const auto tit = truth_by_key.find({res.run, res.event});
          tit != truth_by_key.end()) {
        assoc_truth = tit->second;
      }
    }

    if (opt.verbose) {
      const float vis_e = finite_or(res.dst_event.visible_energy_gev, 0.0f);
      const float thrust = finite_or(res.event_shape.thrust, 0.5f);
      const float y32 = finite_or(res.event_shape.y_cut_3to2, 0.0f);
      const float p_btag = finite_or(res.btag_result.p_event_btag, 1.0f);
      const std::string top_lbl = trim_right_spaces(res.top_bank);
      std::cout << "  Event #" << (idx + 1)
                << " [" << (sel.is_truth ? "TRUTH " : "RECO ")
                << (top_lbl.empty() ? "?" : top_lbl) << "]"
                << " (run=" << res.run << ", evt=" << res.event
                << "): banks=" << res.zebra_banks
                << ", raw_blocklets=" << res.raw_blocklets
                << ", hof_hits=" << res.hof_hits
                << ", kalman_refits=" << res.kalman_refits
                << ", tracks=" << res.tracks_after_ambiguity
                << "/" << res.tracks_before_ambiguity
                << ", dst_particles=" << res.dst_event.particles.size()
                << ", v0_candidates=" << res.v0_candidates.size()
                << ", jets=" << res.jets.size()
                << ", thrust=" << thrust
                << ", y_cut_3to2=" << y32
                << ", p_event_btag=" << p_btag
                << ", t4_accept=" << (res.trigger_decision.t4_accept ? "true" : "false")
                << ", E_vis=" << vis_e << " GeV"
                << ", abst0=" << sel.cond.abst0
                << " (date=" << sel.cond.query_ts.yymmdd
                << ", time=" << sel.cond.query_ts.hhmmss
                << ", prov=" << sel.cond.provenance
                << ", src=" << sel.cond.source
                << ", fallback=" << (sel.cond.fallback ? "true" : "false") << ")";
      if (assoc_truth.has_value()) {
        std::cout << ", truth_st=" << assoc_truth->st_particles;
      }
      std::cout << '\n';
    }

    exported.push_back(ExportedEntry{
        .reco = std::move(res),
        .is_truth = sel.is_truth,
        .cond = sel.cond,
        .associated_truth = std::move(assoc_truth),
    });
  }

  if (hm_ofs.is_open()) {
    delphipp::dst::write_hepmc3_footer(hm_ofs);
  }

  if (summary_ofs.is_open()) {
    summary_ofs << "{\n"
                << "  \"input\": \"" << json_escape(opt.input_fz_path) << "\",\n"
                << "  \"mode\": \"fz_stream\",\n"
                << "  \"detected_zebra_fz\": " << (parsed.detected_zebra_fz ? "true" : "false") << ",\n"
                << "  \"endianness\": \"" << (parsed.is_big_endian ? "big" : "little") << "\",\n"
                << "  \"physical_record_words\": " << parsed.physical_record_words << ",\n"
                << "  \"include_truth_records\": " << (opt.include_truth_records ? "true" : "false") << ",\n"
                << "  \"strict_conditions\": " << (opt.strict_conditions ? "true" : "false") << ",\n"
                << "  \"truth_records_count\": " << truth_records_count << ",\n"
                << "  \"duplicate_physics_events_skipped\": " << duplicate_physics_events_skipped << ",\n";
    write_conditions_db_header_json(summary_ofs, opt, cond_state);
    summary_ofs << "  \"events_count\": " << exported.size() << ",\n"
                << "  \"events\": [\n";
    for (std::size_t i = 0; i < exported.size(); ++i) {
      const auto& item = exported[i];
      const auto& r = item.reco;
      const std::string trimmed_top = trim_right_spaces(r.top_bank);
      const float vis_e = finite_or(r.dst_event.visible_energy_gev, 0.0f);
      const float thrust = finite_or(r.event_shape.thrust, 0.5f);
      const float y32 = finite_or(r.event_shape.y_cut_3to2, 0.0f);
      const float p_btag = finite_or(r.btag_result.p_event_btag, 1.0f);
      summary_ofs << "    {\"index\": " << (i + 1)
                  << ", \"run\": " << r.run
                  << ", \"event\": " << r.event
                  << ", \"top_bank\": \"" << json_escape(trimmed_top) << "\""
                  << ", \"record_kind\": \"" << (item.is_truth ? "truth_sim" : "reconstructed") << "\""
                  << ", \"is_truth_record\": " << (item.is_truth ? "true" : "false")
                  << ", \"zebra_banks\": " << r.zebra_banks
                  << ", \"raw_blocklets\": " << r.raw_blocklets
                  << ", \"hof_hits\": " << r.hof_hits
                  << ", \"kalman_refits\": " << r.kalman_refits
                  << ", \"tdr\": " << r.tanagra.tdr_count()
                  << ", \"ter\": " << r.tanagra.ter_count()
                  << ", \"tkr\": " << r.tanagra.tkr_count()
                  << ", \"dst_particles\": " << r.dst_event.particles.size()
                  << ", \"visible_energy_gev\": " << vis_e
                  << ", \"v0_candidates\": " << r.v0_candidates.size()
                  << ", \"jets\": " << r.jets.size()
                  << ", \"thrust\": " << thrust
                  << ", \"y_cut_3to2\": " << y32
                  << ", \"p_event_btag\": " << p_btag
                  << ", \"t4_accept\": " << (r.trigger_decision.t4_accept ? "true" : "false")
                  << ", \"conditions\": ";
      write_conditions_json(summary_ofs, item.cond);
      if (item.associated_truth.has_value()) {
        const auto& tr = *item.associated_truth;
        summary_ofs << ", \"associated_truth\": {\"present\": true"
                    << ", \"top_bank\": \"" << json_escape(tr.top_bank) << "\""
                    << ", \"run\": " << tr.run
                    << ", \"event\": " << tr.event
                    << ", \"zebra_banks\": " << tr.zebra_banks
                    << ", \"st_particles\": " << tr.st_particles
                    << ", \"truth_energy_gev\": " << finite_or(tr.truth_energy_gev, 0.0f);
        if (tr.has_primary_vertex) {
          summary_ofs << ", \"primary_vertex_cm\": ["
                      << finite_or(tr.primary_vertex_cm[0], 0.0f) << ", "
                      << finite_or(tr.primary_vertex_cm[1], 0.0f) << ", "
                      << finite_or(tr.primary_vertex_cm[2], 0.0f) << "]";
        }
        summary_ofs << "}";
      }
      summary_ofs << ", \"detectors\": {";
      bool first_det = true;
      for (const auto& [dname, cnt] : r.detector_blocklet_counts) {
        if (!first_det) summary_ofs << ", ";
        first_det = false;
        summary_ofs << "\"" << json_escape(dname) << "\": " << cnt;
      }
      summary_ofs << "}}";
      if (i + 1 < exported.size()) summary_ofs << ',';
      summary_ofs << '\n';
    }
    summary_ofs << "  ]\n}\n";
  }

  std::string out_payload;
  if (event_jsons.empty()) {
    out_payload = "[]";
  } else if (event_jsons.size() == 1) {
    out_payload = event_jsons.front();
  } else {
    out_payload = "[\n";
    for (std::size_t i = 0; i < event_jsons.size(); ++i) {
      out_payload += "  " + event_jsons[i];
      if (i + 1 < event_jsons.size()) {
        out_payload += ',';
      }
      out_payload += '\n';
    }
    out_payload += "]";
  }

  if (out_ofs.is_open()) {
    out_ofs << out_payload << '\n';
  } else if (!opt.verbose) {
    std::cout << out_payload << '\n';
  }

  if (!finalize_output_file(out_ofs, opt.out_json_path, "--out") ||
      !finalize_output_file(summary_ofs, opt.summary_json_path, "--summary-json") ||
      !finalize_output_file(csv_ofs, opt.csv_out_path, "--csv-out") ||
      !finalize_output_file(hm_ofs, opt.hepmc_out_path, "--hepmc-out") ||
      !finalize_root_writer(opt.root_out_path, root_writer)) {
    return 1;
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  CliOptions opt;
  if (!parse_cli(argc, argv, opt)) {
    print_usage(std::cerr);
    return 2;
  }
  if (opt.show_help) {
    print_usage(std::cout);
    return 0;
  }

  ConditionDbState cond_state;
  if (!load_condition_database(opt, cond_state)) {
    return 1;
  }

  delphipp::MagneticField bfield;
  bfield.load_delphi_map();

  if (!opt.input_fz_path.empty()) {
    return run_fz_file_reco(opt, cond_state, bfield);
  }
  return run_synthetic_event(opt, cond_state, bfield);
}
