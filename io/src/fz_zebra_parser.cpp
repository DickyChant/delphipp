// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/io/fz_zebra_parser.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cstring>
#include <optional>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "delphipp/io/fz_exchange.hpp"

namespace delphipp::io {

namespace {

std::uint32_t rd_u32_be(const unsigned char* p) noexcept {
  return (static_cast<std::uint32_t>(p[0]) << 24) |
         (static_cast<std::uint32_t>(p[1]) << 16) |
         (static_cast<std::uint32_t>(p[2]) << 8) |
         (static_cast<std::uint32_t>(p[3]));
}

std::uint32_t rd_u32_le(const unsigned char* p) noexcept {
  return (static_cast<std::uint32_t>(p[0])) |
         (static_cast<std::uint32_t>(p[1]) << 8) |
         (static_cast<std::uint32_t>(p[2]) << 16) |
         (static_cast<std::uint32_t>(p[3]) << 24);
}

bool match_sync(const unsigned char* p, bool big_endian) noexcept {
  auto rd = big_endian ? rd_u32_be : rd_u32_le;
  for (std::size_t i = 0; i < 4; ++i) {
    if (rd(p + i * 4) != kFzSyncWords[i]) {
      return false;
    }
  }
  return true;
}

bool is_valid_hollerith_chars(const std::array<char, 4>& c) noexcept {
  if (c[0] < 'A' || c[0] > 'Z') {
    return false;
  }
  bool seen_space = false;
  int alnum = 0;
  for (int i = 0; i < 4; ++i) {
    const unsigned char uc = static_cast<unsigned char>(c[i]);
    const bool is_upper = (uc >= 'A' && uc <= 'Z');
    const bool is_digit = (uc >= '0' && uc <= '9');
    const bool is_sym = (uc == '_' || uc == '-' || uc == '+');
    if (uc == ' ') {
      seen_space = true;
    } else if (is_upper || is_digit || is_sym) {
      if (seen_space) {
        return false;  // Disallow internal spaces such as "A B "
      }
      if (is_upper || is_digit) {
        ++alnum;
      }
    } else {
      return false;
    }
  }
  return alnum >= 2;
}

const std::unordered_set<std::string>& known_bank_priority_set() {
  static const std::unordered_set<std::string> kKnown = {
      "HEAD", "DFIX", "LDTO", "PV  ", "PA  ", "TK  ", "TS  ", "TE  ",
      "TD  ", "EGRA", "EQRA", "EDRA", "EMRA", "EFRA", "MAIN", "EMNC",
      "MUID", "ELID", "HAID", "BTAG", "SIMU", "EVHD", "RUNH", "TX  ",
      "TV  ", "VD  ", "TPC ", "ID  ", "OD  ", "HPC ", "HAC ", "MUF ",
      "MUB ", "MUS ", "EMF ", "TOF ", "SAT ", "STC ", "RIC ", "FCA ",
      "FCB ", "RAW ", "DST ", "DTOP", "TOP ", "MINI", "RUN ", "RAWH",
      "RAWD", "TRG ", "TRGH", "TRD1", "TRD2", "SH  ", "SIM_", "SIMP",
      "RTRA", "SE  ", "SI  ", "SP  ", "ST  ", "SX  ", "RCP ", "RVD ",
      "RID ", "RTPC", "RRIB", "ROD ", "RHPC", "RTOF", "RHAC", "RMUB",
      "RFCA", "RRIF", "RSAT", "RFCB", "REMF", "RHOF", "RMUF", "RLUM",
      "TEVS", "TIOD", "CORR",
  };
  return kKnown;
}

// Decode a 32-bit word into canonical 4-char Hollerith bank ID string if valid.
std::optional<std::string> decode_hollerith_word(std::uint32_t w, bool big_endian) {
  std::array<char, 4> c_fwd{};
  std::array<char, 4> c_rev{};
  if (big_endian) {
    c_fwd = {static_cast<char>((w >> 24) & 0xFFu),
             static_cast<char>((w >> 16) & 0xFFu),
             static_cast<char>((w >> 8) & 0xFFu),
             static_cast<char>(w & 0xFFu)};
    c_rev = {c_fwd[3], c_fwd[2], c_fwd[1], c_fwd[0]};
  } else {
    c_fwd = {static_cast<char>(w & 0xFFu),
             static_cast<char>((w >> 8) & 0xFFu),
             static_cast<char>((w >> 16) & 0xFFu),
             static_cast<char>((w >> 24) & 0xFFu)};
    c_rev = {c_fwd[3], c_fwd[2], c_fwd[1], c_fwd[0]};
  }

  const bool fwd_ok = is_valid_hollerith_chars(c_fwd);
  const bool rev_ok = is_valid_hollerith_chars(c_rev);
  if (!fwd_ok && !rev_ok) {
    return std::nullopt;
  }
  const std::string s_fwd(c_fwd.begin(), c_fwd.end());
  const std::string s_rev(c_rev.begin(), c_rev.end());
  if (fwd_ok && rev_ok) {
    if (known_bank_priority_set().contains(s_rev) &&
        !known_bank_priority_set().contains(s_fwd)) {
      return s_rev;
    }
    return s_fwd;
  }
  return fwd_ok ? s_fwd : s_rev;
}

ParsedZebraBank make_bank_at(const std::vector<std::int32_t>& words,
                             std::size_t p,
                             const std::string& idh,
                             std::int32_t orig_addr = 0) {
  ParsedZebraBank b;
  b.idn = words[p];
  b.idh_raw = words[p + 1];
  b.idh = idh;
  b.nl = words[p + 2];
  b.ns = words[p + 3];
  b.nd = words[p + 4];
  b.status = words[p + 5];
  b.orig_addr = orig_addr;

  if (p >= 3) {
    b.next_link = words[p - 3];
    b.up_link = words[p - 2];
  }
  // Store LQ(L - (j + 1)) in links[j]: IQ(L - 5) == LQ(L + 3), so LQ(L - k) == words[p - 3 - k].
  if (b.nl > 0 && p >= static_cast<std::size_t>(b.nl + 3)) {
    b.links.reserve(static_cast<std::size_t>(b.nl));
    for (std::int32_t j = 1; j <= b.nl; ++j) {
      b.links.push_back(words[p - 3 - static_cast<std::size_t>(j)]);
    }
  }

  b.iwords.reserve(static_cast<std::size_t>(b.nd));
  b.fwords.reserve(static_cast<std::size_t>(b.nd));
  for (std::int32_t k = 0; k < b.nd; ++k) {
    const std::int32_t iw = words[p + 6 + static_cast<std::size_t>(k)];
    b.iwords.push_back(iw);
    b.fwords.push_back(std::bit_cast<float>(static_cast<std::uint32_t>(iw)));
  }
  return b;
}

void update_event_header_from_head(const ParsedZebraBank& head,
                                   ParsedFzEvent& ev) {
  // DELPHI HEAD bank layout:
  //   IHEAD(1): bank version/NWRDS, IHEAD(2): date (YYMMDD), IHEAD(3): time,
  //   IHEAD(4): NRUN (run number), IHEAD(5): IEVT (event number).
  if (head.iwords.size() >= 5 && head.iwords[3] > 0 && head.iwords[4] >= 0) {
    ev.run_number = head.iwords[3];
    ev.event_number = head.iwords[4];
  } else if (head.iwords.size() >= 2 && head.iwords[0] > 0 && head.iwords[1] >= 0) {
    ev.run_number = head.iwords[0];
    ev.event_number = head.iwords[1];
  }
}

struct RelocSegment {
  std::int32_t orig_lo = 0;
  std::size_t bk_begin = 0;
  std::size_t bk_end = 0;
};

std::vector<RelocSegment> decode_reloc_segments(
    const std::vector<std::int32_t>& words,
    std::size_t tab_off,
    std::size_t nwtab,
    std::size_t bk_off,
    std::size_t nwbk) {
  if (nwtab >= 2 && (nwtab % 2 == 0)) {
    std::int64_t sum_excl = 0;
    std::int64_t sum_incl = 0;
    bool pairs_ok = true;
    for (std::size_t i = 0; i < nwtab; i += 2) {
      const std::int32_t lo = words[tab_off + i];
      const std::int32_t hi = words[tab_off + i + 1];
      if (lo < 0 || hi < lo) {
        pairs_ok = false;
        break;
      }
      sum_excl += static_cast<std::int64_t>(hi) - lo;
      sum_incl += static_cast<std::int64_t>(hi) - lo + 1LL;
    }
    if (pairs_ok && (sum_excl == static_cast<std::int64_t>(nwbk) ||
                     sum_incl == static_cast<std::int64_t>(nwbk))) {
      const std::int64_t bias = (sum_excl == static_cast<std::int64_t>(nwbk)) ? 0LL : 1LL;
      std::vector<RelocSegment> segs;
      std::size_t cur = bk_off;
      for (std::size_t i = 0; i < nwtab; i += 2) {
        const std::int32_t lo = words[tab_off + i];
        const std::int32_t hi = words[tab_off + i + 1];
        const std::size_t len = static_cast<std::size_t>(
            static_cast<std::int64_t>(hi) - lo + bias);
        if (len > 0 && cur + len <= bk_off + nwbk) {
          segs.push_back(RelocSegment{.orig_lo = lo, .bk_begin = cur, .bk_end = cur + len});
        }
        cur += len;
      }
      if (!segs.empty()) {
        return segs;
      }
    }
  }
  return {RelocSegment{.orig_lo = 0, .bk_begin = bk_off, .bk_end = bk_off + nwbk}};
}

std::vector<ParsedZebraBank> scan_bank_material_segments(
    const std::vector<std::int32_t>& words,
    const std::vector<RelocSegment>& segs,
    bool big_endian,
    bool allow_unknown,
    FzParseResult& result) {
  std::vector<ParsedZebraBank> banks;
  for (const auto& seg : segs) {
    for (std::size_t p = seg.bk_begin; p + 6 <= seg.bk_end;) {
      const std::uint32_t idh_u = static_cast<std::uint32_t>(words[p + 1]);
      const std::int32_t nl = words[p + 2];
      const std::int32_t ns = words[p + 3];
      const std::int32_t nd = words[p + 4];

      if (nl >= 0 && nl <= 256 && ns >= 0 && ns <= nl && nd >= 0 &&
          p + 6 + static_cast<std::size_t>(nd) <= seg.bk_end) {
        if (const auto idh = decode_hollerith_word(idh_u, big_endian)) {
          if (known_bank_priority_set().contains(*idh) ||
              (allow_unknown && nl <= 64)) {
            std::int32_t orig_l = 0;
            if (seg.orig_lo > 0 && p >= seg.bk_begin + 3) {
              orig_l = seg.orig_lo + static_cast<std::int32_t>(p - seg.bk_begin) - 3;
            }
            banks.push_back(make_bank_at(words, p, *idh, orig_l));
            ++result.total_banks;
            ++result.bank_counts[*idh];
            p += 6 + static_cast<std::size_t>(nd);
            continue;
          }
        }
      }
      ++p;
    }
  }
  return banks;
}

std::vector<ParsedZebraBank> scan_bank_material_slice(
    const std::vector<std::int32_t>& words,
    std::size_t begin_idx,
    std::size_t end_idx,
    bool big_endian,
    bool allow_unknown,
    FzParseResult& result) {
  return scan_bank_material_segments(
      words,
      {RelocSegment{.orig_lo = 0, .bk_begin = begin_idx, .bk_end = end_idx}},
      big_endian,
      allow_unknown,
      result);
}

class FzBlockSource {
 public:
  FzBlockSource(std::istream& in,
                bool big_endian,
                std::size_t phys_words,
                bool eof_reached,
                FzParseResult& res)
      : in_(&in),
        big_endian_(big_endian),
        phys_words_(phys_words),
        eof_(eof_reached),
        res_(res),
        raw_buf_(phys_words * 4u) {}

  FzBlockSource(const std::vector<unsigned char>& buffered_bytes,
                std::size_t start_off,
                bool big_endian,
                std::size_t phys_words,
                FzParseResult& res)
      : big_endian_(big_endian),
        phys_words_(phys_words),
        res_(res),
        buffered_bytes_(&buffered_bytes),
        buffered_off_(start_off) {}

  bool append_next_block(std::vector<std::int32_t>& out_words) {
    if (eof_) {
      return false;
    }
    const std::size_t phys_bytes = phys_words_ * 4u;
    const unsigned char* blk_ptr = nullptr;
    std::size_t bytes_read = 0;

    if (buffered_bytes_ != nullptr) {
      if (buffered_off_ >= buffered_bytes_->size()) {
        eof_ = true;
        return false;
      }
      bytes_read = std::min(phys_bytes, buffered_bytes_->size() - buffered_off_);
      blk_ptr = buffered_bytes_->data() + buffered_off_;
      buffered_off_ += bytes_read;
      if (bytes_read < phys_bytes || buffered_off_ >= buffered_bytes_->size()) {
        eof_ = true;
      }
    } else {
      in_->read(reinterpret_cast<char*>(raw_buf_.data()),
                static_cast<std::streamsize>(phys_bytes));
      bytes_read = static_cast<std::size_t>(in_->gcount());
      res_.file_bytes += bytes_read;
      if (bytes_read < phys_bytes) {
        eof_ = true;
      }
      blk_ptr = raw_buf_.data();
    }

    if (bytes_read < 32u) {
      return false;
    }

    const std::size_t avail_words = std::min(phys_words_, bytes_read / 4u);
    std::size_t start_word = 0;
    if (avail_words >= kSteeringHeaderWords &&
        match_sync(blk_ptr, big_endian_)) {
      ++res_.steering_blocks;
      start_word = kSteeringHeaderWords;
    } else {
      ++res_.fast_blocks;
    }

    auto rd = big_endian_ ? rd_u32_be : rd_u32_le;
    out_words.reserve(out_words.size() + (avail_words - start_word));
    for (std::size_t w = start_word; w < avail_words; ++w) {
      out_words.push_back(static_cast<std::int32_t>(rd(blk_ptr + w * 4u)));
    }
    return true;
  }

 private:
  std::istream* in_ = nullptr;
  bool big_endian_ = true;
  std::size_t phys_words_ = 0;
  bool eof_ = false;
  FzParseResult& res_;
  std::vector<unsigned char> raw_buf_;
  const std::vector<unsigned char>* buffered_bytes_ = nullptr;
  std::size_t buffered_off_ = 0;
};

bool parse_cernlib_fz_logical_records(std::vector<std::int32_t>& words,
                                      FzBlockSource& block_source,
                                      bool big_endian,
                                      std::size_t max_events,
                                      FzParseResult& result) {
  constexpr std::uint32_t kCernlibCheckWord = 0x4640E400u;  // 12345.0f
  std::size_t verified_records = 0;
  std::int32_t seq_event = 1;
  std::size_t pos = 0;

  auto ensure_words = [&](std::size_t needed) -> bool {
    while (words.size() - pos < needed) {
      if (!block_source.append_next_block(words)) {
        return false;
      }
    }
    return true;
  };

  auto compact_consumed = [&]() {
    if (verified_records > 0 && pos >= 4096u) {
      words.erase(words.begin(),
                  words.begin() + static_cast<std::ptrdiff_t>(pos));
      pos = 0;
    }
  };

  while (ensure_words(12u)) {
    const std::int32_t nwlr = words[pos];
    const std::int32_t lrtyp = words[pos + 1];
    const std::uint32_t chk = static_cast<std::uint32_t>(words[pos + 2]);

    if ((lrtyp == 2 || lrtyp == 3) && chk == kCernlibCheckWord) {
      const std::int32_t nwtx = words[pos + 6];
      const std::int32_t nwseg = words[pos + 7];
      const std::int32_t nwtab = words[pos + 8];
      const std::int32_t nwbk = words[pos + 9];
      const std::int32_t lentry = words[pos + 10];
      const std::int32_t nwuhio = words[pos + 11];
      const std::int64_t expected_nwlr =
          10LL + nwuhio + nwseg + nwtx + nwtab + nwbk;

      if (nwlr >= 10 && nwtx >= 0 && nwseg >= 0 && nwtab >= 0 &&
          nwbk >= 0 && nwuhio >= 0 && nwlr == expected_nwlr) {
        const std::size_t total_rec_words = 2u + static_cast<std::size_t>(nwlr);
        if (ensure_words(total_rec_words)) {
          ++verified_records;
          if (lentry == 0 || nwbk == 0) {
            pos += total_rec_words;
            compact_consumed();
            continue;
          }

          const std::size_t uh_off = pos + 12u;
          const std::size_t uh_len = static_cast<std::size_t>(nwuhio);
          std::vector<std::int32_t> user_header;
          if (uh_len > 1u) {
            user_header.assign(
                words.begin() + static_cast<std::ptrdiff_t>(uh_off + 1u),
                words.begin() + static_cast<std::ptrdiff_t>(uh_off + uh_len));
          }

          const std::size_t tab_off = uh_off + uh_len +
                                      static_cast<std::size_t>(nwseg) +
                                      static_cast<std::size_t>(nwtx);
          const std::size_t bk_off = tab_off + static_cast<std::size_t>(nwtab);
          const auto segs = decode_reloc_segments(
              words, tab_off, static_cast<std::size_t>(nwtab),
              bk_off, static_cast<std::size_t>(nwbk));

          auto ev_banks = scan_bank_material_segments(
              words, segs, big_endian, /*allow_unknown=*/true, result);

          bool has_event_top = false;
          bool has_run_preamble = false;
          std::string top_bank;
          for (const auto& b : ev_banks) {
            if (b.idh == "DTOP" || b.idh == "MINI" || b.idh == "TOP " ||
                b.idh == "SIM_" || b.idh == "HEAD") {
              has_event_top = true;
              if (top_bank.empty()) {
                top_bank = b.idh;
              }
            } else if (b.idh == "RUN " || b.idh == "CORR" || b.idh == "RUNH") {
              has_run_preamble = true;
            }
          }
          if (top_bank.empty() && !ev_banks.empty()) {
            top_bank = ev_banks.front().idh;
          }

          if (has_run_preamble && !has_event_top) {
            for (auto& b : ev_banks) {
              result.preamble_banks.push_back(std::move(b));
            }
          } else if (!ev_banks.empty()) {
            if (max_events > 0 && result.events.size() >= max_events) {
              return true;
            }
            ParsedFzEvent ev;
            ev.user_header = user_header;
            ev.event_number = seq_event++;
            ev.top_bank = std::move(top_bank);
            if (user_header.size() >= 9) {
              ev.run_number = user_header[5];
              ev.event_number = user_header[8];
              ev.has_header_event_number = true;
            }
            for (const auto& b : ev_banks) {
              if (b.idh == "HEAD") {
                update_event_header_from_head(b, ev);
                ev.has_header_event_number = true;
                break;
              }
            }
            ev.banks = std::move(ev_banks);
            result.events.push_back(std::move(ev));
            pos += total_rec_words;
            if (max_events > 0 && result.events.size() >= max_events) {
              return true;
            }
            compact_consumed();
            continue;
          }

          pos += total_rec_words;
          compact_consumed();
          continue;
        }
      }
    }
    ++pos;
    compact_consumed();
  }

  return verified_records > 0;
}

void scan_banks_in_words(const std::vector<std::int32_t>& words,
                         bool big_endian,
                         std::size_t max_events,
                         FzParseResult& result) {
  // Unframed recovery scanning rejects unknown bank IDs (`allow_unknown = false`)
  // so ASCII pilot words (e.g., "CERN") cannot cause false jumps over real banks.
  std::vector<ParsedZebraBank> all_banks = scan_bank_material_slice(
      words, 0, words.size(), big_endian, /*allow_unknown=*/false, result);

  std::string delimiter;
  if (result.bank_counts.contains("DTOP")) {
    delimiter = "DTOP";
  } else if (result.bank_counts.contains("MINI")) {
    delimiter = "MINI";
  } else if (result.bank_counts.contains("TOP ")) {
    delimiter = "TOP ";
  } else if (result.bank_counts.contains("HEAD")) {
    delimiter = "HEAD";
  }

  if (delimiter.empty()) {
    if (!all_banks.empty()) {
      ParsedFzEvent fallback_ev;
      fallback_ev.event_number = 1;
      fallback_ev.banks = std::move(all_banks);
      result.events.push_back(std::move(fallback_ev));
    }
    return;
  }

  std::optional<ParsedFzEvent> cur_event;
  std::int32_t seq_event = 1;
  auto flush_cur = [&]() {
    if (cur_event.has_value()) {
      result.events.push_back(std::move(*cur_event));
      cur_event.reset();
    }
  };

  for (auto& bank : all_banks) {
    if (bank.idh == delimiter) {
      flush_cur();
      if (max_events > 0 && result.events.size() >= max_events) {
        return;
      }
      cur_event = ParsedFzEvent{};
      cur_event->event_number = seq_event++;
      if (delimiter == "HEAD") {
        update_event_header_from_head(bank, *cur_event);
      }
      cur_event->banks.push_back(std::move(bank));
    } else if (cur_event.has_value()) {
      cur_event->banks.push_back(std::move(bank));
    } else {
      result.preamble_banks.push_back(std::move(bank));
    }
  }

  flush_cur();
  if (max_events > 0 && result.events.size() > max_events) {
    result.events.resize(max_events);
  }
}

bool try_parse_fz_exchange_records(const std::vector<std::int32_t>& block0_words,
                                 FzBlockSource& block_source,
                                 bool big_endian,
                                 std::size_t max_events,
                                 FzParseResult& res) {
  if (block0_words.size() < 4 ||
      static_cast<std::uint32_t>(block0_words[1]) < 1u ||
      static_cast<std::uint32_t>(block0_words[1]) > 6u ||
      static_cast<std::uint32_t>(block0_words[2]) > 1024u ||
      static_cast<std::uint32_t>(block0_words[3]) > 16777216u ||
      static_cast<std::uint64_t>(static_cast<std::uint32_t>(block0_words[0])) !=
          2ULL + static_cast<std::uint32_t>(block0_words[2]) +
                 static_cast<std::uint32_t>(block0_words[3])) {
    return false;
  }

  std::vector<std::int32_t> cur_block = block0_words;
  std::size_t cur_idx = 0;
  auto read_word = [&]() -> std::optional<std::uint32_t> {
    while (cur_idx >= cur_block.size()) {
      cur_block.clear();
      cur_idx = 0;
      if (!block_source.append_next_block(cur_block)) {
        return std::nullopt;
      }
    }
    return static_cast<std::uint32_t>(cur_block[cur_idx++]);
  };

  while (true) {
    const auto len_opt = read_word();
    if (!len_opt.has_value()) {
      break;
    }
    const std::uint32_t total_len = *len_opt;
    if (total_len == 0u) {
      cur_idx = cur_block.size();  // Zero padding to end of current physical block
      continue;
    }

    const auto type_opt = read_word();
    const auto nuh_opt = read_word();
    const auto npay_opt = read_word();
    if (!type_opt || !nuh_opt || !npay_opt) {
      break;
    }

    const std::uint32_t rtype_u = *type_opt;
    const std::uint32_t nuh = *nuh_opt;
    const std::uint32_t npay = *npay_opt;
    if (rtype_u < 1u || rtype_u > 6u ||
        static_cast<std::uint64_t>(total_len) != 2ULL + nuh + npay) {
      break;
    }

    std::vector<std::int32_t> user_header;
    user_header.reserve(nuh);
    bool truncated = false;
    for (std::uint32_t i = 0; i < nuh; ++i) {
      const auto w = read_word();
      if (!w) {
        truncated = true;
        break;
      }
      user_header.push_back(static_cast<std::int32_t>(*w));
    }
    if (truncated) {
      break;
    }

    std::vector<std::int32_t> payload;
    payload.reserve(npay);
    for (std::uint32_t i = 0; i < npay; ++i) {
      const auto w = read_word();
      if (!w) {
        truncated = true;
        break;
      }
      payload.push_back(static_cast<std::int32_t>(*w));
    }
    if (truncated) {
      break;
    }

    const auto rtype = static_cast<FzRecordType>(rtype_u);
    if (rtype == FzRecordType::Padding) {
      continue;
    }
    if (rtype == FzRecordType::EndOfFile) {
      break;
    }
    if (rtype != FzRecordType::EventNormal &&
        rtype != FzRecordType::EventContinue) {
      continue;
    }

    // Check if payload encodes pack_zebra_bank: [idn, idh, nl, ns, nd, status, links..., data...]
    if (payload.size() >= 6) {
      const std::int32_t nl = payload[2];
      const std::int32_t ns = payload[3];
      const std::int32_t nd = payload[4];
      if (nl >= 0 && ns >= 0 && ns <= nl && nd >= 0 &&
          payload.size() == static_cast<std::size_t>(6 + nl + nd)) {
        if (const auto idh = decode_hollerith_word(
                static_cast<std::uint32_t>(payload[1]), true)) {
          ParsedZebraBank bank;
          bank.idn = payload[0];
          bank.idh_raw = payload[1];
          bank.idh = *idh;
          bank.nl = nl;
          bank.ns = ns;
          bank.nd = nd;
          bank.status = payload[5];
          std::size_t idx = 6;
          for (std::int32_t j = 0; j < nl; ++j) {
            bank.links.push_back(payload[idx++]);
          }
          for (std::int32_t k = 0; k < nd; ++k) {
            const std::int32_t iw = payload[idx++];
            bank.iwords.push_back(iw);
            bank.fwords.push_back(std::bit_cast<float>(static_cast<std::uint32_t>(iw)));
          }

          ParsedFzEvent ev;
          ev.user_header = std::move(user_header);
          if (ev.user_header.size() >= 2) {
            ev.run_number = ev.user_header[0];
            ev.event_number = ev.user_header[1];
          }
          if (*idh == "HEAD") {
            update_event_header_from_head(bank, ev);
          }
          ev.banks.push_back(std::move(bank));
          ++res.total_banks;
          ++res.bank_counts[*idh];
          res.events.push_back(std::move(ev));
          if (max_events > 0 && res.events.size() >= max_events) {
            break;
          }
          continue;
        }
      }
    }

    // Fallback: scan payload words directly for embedded ZEBRA banks
    res.used_recovery_scan = true;
    scan_banks_in_words(payload, big_endian, max_events, res);
    if (max_events > 0 && res.events.size() >= max_events) {
      break;
    }
  }

  if (!res.events.empty()) {
    res.parse_mode = res.used_recovery_scan ? FzParseMode::RecoveryHeuristicScan
                                            : FzParseMode::VerifiedLogicalRecords;
    return true;
  }
  return false;
}

void parse_from_block_source(std::vector<std::int32_t>& logical_words,
                             FzBlockSource& block_source,
                             bool big_endian,
                             std::size_t max_events,
                             FzParseResult& res) {
  // 1. Try structured DELPHI++ FzExchangeWriter format if block 0 matches its pilot.
  if (try_parse_fz_exchange_records(
          logical_words, block_source, big_endian, max_events, res)) {
    return;
  }

  // 2. Try exact CERNLIB ZEBRA FZ Exchange logical-record parsing (12345.0f pilot),
  //    reading physical records incrementally and stopping as soon as max_events is met.
  if (parse_cernlib_fz_logical_records(
          logical_words, block_source, big_endian, max_events, res)) {
    res.parse_mode = FzParseMode::VerifiedLogicalRecords;
    res.used_recovery_scan = false;
    return;
  }

  // 3. Fallback: unframed heuristic recovery scan on the unwrapped stream
  //    (requires buffering all blocks to choose a global event delimiter).
  res.used_recovery_scan = true;
  scan_banks_in_words(logical_words, big_endian, max_events, res);
  if (!res.events.empty() || !res.preamble_banks.empty()) {
    res.parse_mode = FzParseMode::RecoveryHeuristicScan;
  }
}

}  // namespace

const ParsedZebraBank* ParsedFzEvent::find_first(const std::string& idh) const noexcept {
  for (const auto& b : banks) {
    if (b.idh == idh) {
      return &b;
    }
  }
  return nullptr;
}

std::vector<const ParsedZebraBank*> ParsedFzEvent::find_all(const std::string& idh) const {
  std::vector<const ParsedZebraBank*> out;
  for (const auto& b : banks) {
    if (b.idh == idh) {
      out.push_back(&b);
    }
  }
  return out;
}

std::map<std::string, std::int32_t> ParsedFzEvent::populate_zebra_store(
    ZebraStoreView& store, std::int32_t start_lq_offset) const {
  std::map<std::string, std::int32_t> heads;
  std::map<std::string, std::int32_t> tails;
  std::unordered_map<std::int32_t, std::int32_t> orig_to_new;
  std::vector<std::pair<std::size_t, std::int32_t>> placed;
  placed.reserve(banks.size());
  std::int32_t cursor = std::max<std::int32_t>(32, start_lq_offset);

  for (std::size_t idx = 0; idx < banks.size(); ++idx) {
    const auto& b = banks[idx];
    const std::int32_t nl_alloc = std::max<std::int32_t>(b.nl, 0);
    const std::int32_t nd_alloc = std::max<std::int32_t>(b.nd, 0);
    const std::int32_t l = cursor + nl_alloc + 10;
    const std::int32_t needed_lq_end = l + 8 + nd_alloc + 4;
    if (static_cast<std::size_t>(needed_lq_end) >= store.size_words()) {
      break;
    }

    store.set_lq(l, 0);
    store.set_lq(l + 1, 0);
    store.set_lq(l + 2, 0);
    store.set_iq(l - 5, b.idn);
    std::int32_t idh_host = b.idh_raw;
    if (b.idh.size() == 4) {
      std::memcpy(&idh_host, b.idh.data(), 4);
    }
    store.set_iq(l - 4, idh_host);
    store.set_iq(l - 3, nl_alloc);
    store.set_iq(l - 2, std::min(b.ns, nl_alloc));
    store.set_iq(l - 1, nd_alloc);
    store.set_iq(l, b.status);

    for (std::int32_t j = 0; j < nl_alloc; ++j) {
      const std::int32_t lv = (static_cast<std::size_t>(j) < b.links.size()) ? b.links[j] : 0;
      store.set_lq(l - (j + 1), lv);
    }
    for (std::int32_t k = 0; k < nd_alloc; ++k) {
      store.set_iq(l + 1 + k, b.iwords[static_cast<std::size_t>(k)]);
    }

    if (b.orig_addr > 0) {
      orig_to_new[b.orig_addr] = l;
    }
    placed.emplace_back(idx, l);

    if (auto it = tails.find(b.idh); it != tails.end()) {
      if (orig_to_new.empty()) {
        store.set_lq(it->second, l);
      }
      it->second = l;
    } else {
      heads[b.idh] = l;
      tails[b.idh] = l;
    }
    cursor = needed_lq_end + 8;
  }

  if (!orig_to_new.empty()) {
    auto remap = [&](std::int32_t old_addr) -> std::int32_t {
      if (old_addr <= 0) {
        return 0;
      }
      const auto it = orig_to_new.find(old_addr);
      return (it != orig_to_new.end()) ? it->second : 0;
    };
    for (const auto& [idx, l] : placed) {
      const auto& b = banks[idx];
      store.set_lq(l, remap(b.next_link));
      store.set_lq(l + 1, remap(b.up_link));
      const std::int32_t nl_alloc = std::max<std::int32_t>(b.nl, 0);
      for (std::int32_t j = 0; j < nl_alloc; ++j) {
        const std::int32_t old_lv =
            (static_cast<std::size_t>(j) < b.links.size()) ? b.links[j] : 0;
        store.set_lq(l - (j + 1), remap(old_lv));
      }
    }
  }
  return heads;
}

FzParseResult parse_fz_stream(std::istream& in, std::size_t max_events) {
  FzParseResult res;
  std::array<unsigned char, 32> first_hdr{};
  in.read(reinterpret_cast<char*>(first_hdr.data()),
          static_cast<std::streamsize>(first_hdr.size()));
  const std::size_t first_read = static_cast<std::size_t>(in.gcount());
  if (first_read < 32u) {
    res.file_bytes = first_read;
    return res;
  }

  const bool match_be0 = match_sync(first_hdr.data(), true);
  const bool match_le0 = !match_be0 && match_sync(first_hdr.data(), false);
  if (match_be0 || match_le0) {
    const bool big_endian = match_be0;
    res.detected_zebra_fz = true;
    res.is_big_endian = big_endian;
    auto rd = big_endian ? rd_u32_be : rd_u32_le;

    const std::uint32_t raw_len = rd(first_hdr.data() + 16);
    const std::uint32_t phys_words_u = (raw_len & 0x00FFFFFFu);
    res.physical_record_words =
        (phys_words_u >= 16u && phys_words_u <= 65536u) ? phys_words_u : 900u;
    const std::size_t phys_words = static_cast<std::size_t>(res.physical_record_words);
    const std::size_t phys_bytes = phys_words * 4u;

    std::vector<unsigned char> block0(phys_bytes);
    std::copy(first_hdr.begin(), first_hdr.end(), block0.begin());
    const std::size_t rem_bytes = phys_bytes - 32u;
    in.read(reinterpret_cast<char*>(block0.data() + 32u),
            static_cast<std::streamsize>(rem_bytes));
    const std::size_t rem_read = static_cast<std::size_t>(in.gcount());
    const std::size_t block0_bytes = 32u + rem_read;
    res.file_bytes = block0_bytes;
    const bool eof_after_b0 = (rem_read < rem_bytes);

    ++res.steering_blocks;
    const std::size_t avail_words = std::min(phys_words, block0_bytes / 4u);
    std::vector<std::int32_t> logical_words;
    if (avail_words > kSteeringHeaderWords) {
      logical_words.reserve(avail_words - kSteeringHeaderWords);
      for (std::size_t w = kSteeringHeaderWords; w < avail_words; ++w) {
        logical_words.push_back(
            static_cast<std::int32_t>(rd(block0.data() + w * 4u)));
      }
    }

    FzBlockSource block_source(in, big_endian, phys_words, eof_after_b0, res);
    parse_from_block_source(
        logical_words, block_source, big_endian, max_events, res);
    return res;
  }

  // Fallback for streams with leading bytes before the first ZEBRA sync block
  std::vector<unsigned char> buf(first_hdr.begin(), first_hdr.end());
  buf.insert(buf.end(),
             std::istreambuf_iterator<char>(in),
             std::istreambuf_iterator<char>());
  res.file_bytes = buf.size();

  bool big_endian = true;
  std::size_t first_off = buf.size();
  for (std::size_t off = 4; off + 32 <= buf.size(); off += 4) {
    if (match_sync(buf.data() + off, true)) {
      big_endian = true;
      first_off = off;
      break;
    }
    if (match_sync(buf.data() + off, false)) {
      big_endian = false;
      first_off = off;
      break;
    }
  }
  if (first_off >= buf.size()) {
    return res;
  }

  res.detected_zebra_fz = true;
  res.is_big_endian = big_endian;
  auto rd = big_endian ? rd_u32_be : rd_u32_le;
  const std::uint32_t raw_len = rd(buf.data() + first_off + 16);
  const std::uint32_t phys_words_u = (raw_len & 0x00FFFFFFu);
  res.physical_record_words =
      (phys_words_u >= 16u && phys_words_u <= 65536u) ? phys_words_u : 900u;
  const std::size_t phys_words = static_cast<std::size_t>(res.physical_record_words);

  FzBlockSource block_source(buf, first_off, big_endian, phys_words, res);
  std::vector<std::int32_t> logical_words;
  block_source.append_next_block(logical_words);
  parse_from_block_source(
      logical_words, block_source, big_endian, max_events, res);
  return res;
}

}  // namespace delphipp::io
