// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>

#include "delphipp/io/fz_exchange.hpp"
#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/io/zebra_bank_io.hpp"
#include "delphipp/zebra_store.hpp"

namespace {

void check_cond(bool cond, const char* expr, int line) {
  if (!cond) {
    std::cerr << "test_fz_zebra_parser FAILED at line " << line << ": "
              << expr << '\n';
    std::abort();
  }
}

#define CHECK(expr) check_cond((expr), #expr, __LINE__)

class TrackingStreambuf final : public std::streambuf {
 public:
  explicit TrackingStreambuf(std::string data) : data_(std::move(data)) {}

  [[nodiscard]] std::size_t bytes_read() const noexcept { return max_pos_read_; }
  [[nodiscard]] std::size_t seek_calls() const noexcept { return seek_calls_; }

 protected:
  int_type underflow() override {
    if (pos_ >= data_.size()) {
      return traits_type::eof();
    }
    max_pos_read_ = std::max(max_pos_read_, pos_ + 1u);
    return traits_type::to_int_type(data_[pos_]);
  }

  int_type uflow() override {
    if (pos_ >= data_.size()) {
      return traits_type::eof();
    }
    const char ch = data_[pos_++];
    max_pos_read_ = std::max(max_pos_read_, pos_);
    return traits_type::to_int_type(ch);
  }

  std::streamsize xsgetn(char* s, std::streamsize count) override {
    if (count <= 0 || pos_ >= data_.size()) {
      return 0;
    }
    const std::size_t avail = data_.size() - pos_;
    const std::size_t take = std::min(avail, static_cast<std::size_t>(count));
    std::memcpy(s, data_.data() + pos_, take);
    pos_ += take;
    max_pos_read_ = std::max(max_pos_read_, pos_);
    return static_cast<std::streamsize>(take);
  }

  pos_type seekoff(off_type, std::ios_base::seekdir, std::ios_base::openmode) override {
    ++seek_calls_;
    return pos_type(off_type(-1));
  }

  pos_type seekpos(pos_type, std::ios_base::openmode) override {
    ++seek_calls_;
    return pos_type(off_type(-1));
  }

 private:
  std::string data_;
  std::size_t pos_ = 0;
  std::size_t max_pos_read_ = 0;
  std::size_t seek_calls_ = 0;
};

std::string words_to_be_bytes(const std::vector<std::uint32_t>& words) {
  std::string bytes(words.size() * 4u, '\0');
  for (std::size_t i = 0; i < words.size(); ++i) {
    const std::uint32_t v = words[i];
    bytes[i * 4u + 0u] = static_cast<char>((v >> 24) & 0xFFu);
    bytes[i * 4u + 1u] = static_cast<char>((v >> 16) & 0xFFu);
    bytes[i * 4u + 2u] = static_cast<char>((v >> 8) & 0xFFu);
    bytes[i * 4u + 3u] = static_cast<char>(v & 0xFFu);
  }
  return bytes;
}

std::int32_t ascii_to_word(const char s[4]) {
  return (static_cast<std::int32_t>(static_cast<unsigned char>(s[0])) << 24) |
         (static_cast<std::int32_t>(static_cast<unsigned char>(s[1])) << 16) |
         (static_cast<std::int32_t>(static_cast<unsigned char>(s[2])) << 8) |
         (static_cast<std::int32_t>(static_cast<unsigned char>(s[3])));
}

}  // namespace

int main() {
  using namespace delphipp;
  using namespace delphipp::io;

  // 1. Test pack_zebra_bank round-trip via FzExchangeWriter -> parse_fz_stream
  {
    OwnedZebraStore store(2048);
    auto v = store.view();
    const std::int32_t l = 100;
    v.set_iq(l - 5, 1);
    v.set_iq(l - 4, ascii_to_word("HEAD"));
    v.set_iq(l - 3, 2);
    v.set_iq(l - 2, 1);
    v.set_iq(l - 1, 5);
    v.set_iq(l, 0);
    v.set_lq(l - 1, 0);
    v.set_lq(l - 2, 0);
    v.set_iq(l + 1, 100);     // version
    v.set_iq(l + 2, 940526);  // date
    v.set_iq(l + 3, 120000);  // time
    v.set_iq(l + 4, 47014);   // NRUN
    v.set_iq(l + 5, 42);      // IEVT

    std::stringstream fz(std::ios::in | std::ios::out | std::ios::binary);
    {
      FzExchangeWriter w(fz, 64);
      w.write_record(pack_zebra_bank(v, l, {47014, 42}));
      w.finish();
    }
    fz.seekg(0);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.is_big_endian);
    CHECK(parsed.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 1);
    CHECK(parsed.events[0].run_number == 47014);
    CHECK(parsed.events[0].event_number == 42);
    CHECK(parsed.events[0].banks.size() == 1);
    CHECK(parsed.events[0].banks[0].idh == "HEAD");
  }

  // 2. Test raw CERNLIB ZEBRA FZ physical steering + fast block stream
  //    containing two events delimited by HEAD banks plus EGRA and PA banks.
  {
    const std::size_t phys_words = 32;
    std::vector<std::uint32_t> raw_words;

    auto emit_steering = [&](std::uint32_t blk_idx) {
      for (const auto sw : kFzSyncWords) {
        raw_words.push_back(sw);
      }
      raw_words.push_back(static_cast<std::uint32_t>(phys_words));
      raw_words.push_back(blk_idx);
      raw_words.push_back(0u);
      raw_words.push_back(8u);
    };

    emit_steering(0);
    // Pilot dummy header (4 words) before ZEBRA material
    raw_words.push_back(40u);
    raw_words.push_back(2u);
    raw_words.push_back(0u);
    raw_words.push_back(0u);

    auto append_bank = [&](const char idh[4], std::int32_t nl, std::int32_t ns,
                           const std::vector<std::int32_t>& data) {
      raw_words.push_back(1u);
      raw_words.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      raw_words.push_back(static_cast<std::uint32_t>(nl));
      raw_words.push_back(static_cast<std::uint32_t>(ns));
      raw_words.push_back(static_cast<std::uint32_t>(data.size()));
      raw_words.push_back(0u);
      for (std::int32_t d : data) {
        raw_words.push_back(static_cast<std::uint32_t>(d));
      }
    };

    // Event 1: HEAD + EGRA
    append_bank("HEAD", 0, 0, {1, 940526, 120000, 47014, 1});
    append_bank("EGRA", 0, 0, {0, (22 << 8) | (1 << 16), 0, 0, 1, 0, 0, 0});
    // Event 2: HEAD + PA
    append_bank("HEAD", 0, 0, {1, 940526, 120001, 47014, 2});
    // Minimal PA bank: 1 module (N+1=1 -> standard block starts at word 6)
    std::vector<std::int32_t> pa_data(32, 0);
    pa_data[0] = 101;
    pa_data[3] = 1;   // N+1 = 1
    pa_data[4] = 26;  // standard length
    pa_data[5 + 2] = std::bit_cast<std::int32_t>(12.5f);   // px
    pa_data[5 + 3] = std::bit_cast<std::int32_t>(-3.2f);   // py
    pa_data[5 + 4] = std::bit_cast<std::int32_t>(18.0f);   // pz
    pa_data[5 + 5] = std::bit_cast<std::int32_t>(22.15f);  // E
    pa_data[5 + 7] = std::bit_cast<std::int32_t>(1.0f);    // charge=+
    append_bank("PA  ", 0, 0, pa_data);

    // Pad out block 1 as fast block if > 32 words
    while (raw_words.size() < phys_words * 2) {
      raw_words.push_back(0u);
    }

    std::istringstream fz(words_to_be_bytes(raw_words), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.parse_mode == FzParseMode::RecoveryHeuristicScan);
    CHECK(parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 2);
    CHECK(parsed.events[0].run_number == 47014);
    CHECK(parsed.events[0].event_number == 1);
    CHECK(parsed.events[0].find_first("EGRA") != nullptr);
    CHECK(parsed.events[1].event_number == 2);
    CHECK(parsed.events[1].find_first("PA  ") != nullptr);

    OwnedZebraStore zs(4096);
    auto zs_view = zs.view();
    const auto heads = parsed.events[0].populate_zebra_store(zs_view);
    CHECK(heads.contains("HEAD"));
    CHECK(heads.contains("EGRA"));
    CHECK(zs_view.bank_nd(heads.at("EGRA")) == 8);
  }

  // 3. Test real DELPHI top-level delimiters: DTOP (SDST) and RUN + TOP (FADSIM)
  auto run_raw_bank_test = [&](auto build_fn) {
    const std::size_t phys_words = 64;
    std::vector<std::uint32_t> raw_words;
    for (const auto sw : kFzSyncWords) raw_words.push_back(sw);
    raw_words.push_back(static_cast<std::uint32_t>(phys_words));
    raw_words.push_back(0u);
    raw_words.push_back(0u);
    raw_words.push_back(8u);

    auto append_bank = [&](const char idh[4], std::int32_t nl, std::int32_t ns,
                           const std::vector<std::int32_t>& data) {
      raw_words.push_back(1u);
      raw_words.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      raw_words.push_back(static_cast<std::uint32_t>(nl));
      raw_words.push_back(static_cast<std::uint32_t>(ns));
      raw_words.push_back(static_cast<std::uint32_t>(data.size()));
      raw_words.push_back(0u);
      for (std::int32_t d : data) raw_words.push_back(static_cast<std::uint32_t>(d));
    };

    build_fn(append_bank);
    while (raw_words.size() < phys_words) raw_words.push_back(0u);

    std::istringstream fz(words_to_be_bytes(raw_words), std::ios::binary);
    return parse_fz_stream(fz);
  };

  {
    const auto parsed = run_raw_bank_test([](auto& append_bank) {
      append_bank("DTOP", 41, 41, {940526, 120000, 314, 0, 0});
      append_bank("PV  ", 2, 1, {0, 2, 0, 0, 0, 0, 0});
      append_bank("DTOP", 41, 41, {940526, 120001, 314, 0, 0});
      append_bank("PV  ", 2, 1, {0, 3, 0, 0, 0, 0, 0});
    });
    CHECK(parsed.parse_mode == FzParseMode::RecoveryHeuristicScan);
    CHECK(parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 2);
    CHECK(parsed.events[0].find_first("DTOP") != nullptr);
    CHECK(parsed.events[1].find_first("PV  ") != nullptr);
  }

  // Pilot header containing ASCII lab string 'CERN' + run number 47014 must not cause a false jump
  {
    const std::size_t phys_words = 128;
    std::vector<std::uint32_t> raw_words;
    for (const auto sw : kFzSyncWords) raw_words.push_back(sw);
    raw_words.push_back(static_cast<std::uint32_t>(phys_words));
    raw_words.push_back(0u);
    raw_words.push_back(0u);
    raw_words.push_back(8u);

    // Simulated pilot user header with ('CERN', nl=0, ns=0, nd=12, status=0)
    raw_words.push_back(1u);
    raw_words.push_back(static_cast<std::uint32_t>(ascii_to_word("CERN")));
    raw_words.push_back(0u);
    raw_words.push_back(0u);
    raw_words.push_back(12u);
    raw_words.push_back(0u);

    auto append_bank = [&](const char idh[4], std::int32_t nl, std::int32_t ns,
                           const std::vector<std::int32_t>& data) {
      raw_words.push_back(1u);
      raw_words.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      raw_words.push_back(static_cast<std::uint32_t>(nl));
      raw_words.push_back(static_cast<std::uint32_t>(ns));
      raw_words.push_back(static_cast<std::uint32_t>(data.size()));
      raw_words.push_back(0u);
      for (std::int32_t d : data) raw_words.push_back(static_cast<std::uint32_t>(d));
    };
    append_bank("DTOP", 41, 41, {940526, 120000, 314, 0, 0});
    append_bank("PV  ", 2, 1, {0, 2, 0, 0, 0, 0, 0});
    append_bank("DTOP", 41, 41, {940526, 120001, 314, 0, 0});
    append_bank("PV  ", 2, 1, {0, 3, 0, 0, 0, 0, 0});
    while (raw_words.size() < phys_words) raw_words.push_back(0u);

    std::istringstream fz(words_to_be_bytes(raw_words), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.parse_mode == FzParseMode::RecoveryHeuristicScan);
    CHECK(parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 2);
    CHECK(!parsed.bank_counts.contains("CERN"));
  }

  {
    const auto parsed = run_raw_bank_test([](auto& append_bank) {
      append_bank("RUN ", 3, 3, {47014, 1, 2});
      append_bank("TOP ", 7, 7, {1});
      append_bank("RAW ", 22, 22, {1, 2});
      append_bank("TOP ", 7, 7, {2});
      append_bank("RAW ", 22, 22, {3, 4});
    });
    CHECK(parsed.parse_mode == FzParseMode::RecoveryHeuristicScan);
    CHECK(parsed.used_recovery_scan);
    CHECK(parsed.preamble_banks.size() == 1);
    CHECK(parsed.preamble_banks[0].idh == "RUN ");
    CHECK(parsed.events.size() == 2);
    CHECK(parsed.events[0].find_first("RAW ") != nullptr);
    CHECK(parsed.events[1].find_first("RAW ") != nullptr);
  }

  // 4. Test exact CERNLIB FZ Exchange logical records (check word 12345.0f, NWBK, IUHEAD)
  {
    const std::size_t phys_words = 256;
    std::vector<std::uint32_t> words;
    for (const auto sw : kFzSyncWords) words.push_back(sw);
    words.push_back(static_cast<std::uint32_t>(phys_words));
    words.push_back(0u);
    words.push_back(8u);
    words.push_back(0u);

    auto append_bank_mat = [&](std::vector<std::uint32_t>& mat,
                               const char idh[4],
                               std::int32_t nl,
                               std::int32_t ns,
                               const std::vector<std::int32_t>& data) {
      mat.push_back(0u);
      mat.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      mat.push_back(static_cast<std::uint32_t>(nl));
      mat.push_back(static_cast<std::uint32_t>(ns));
      mat.push_back(static_cast<std::uint32_t>(data.size()));
      mat.push_back(0u);
      for (std::int32_t d : data) mat.push_back(static_cast<std::uint32_t>(d));
    };

    auto append_cernlib_lr = [&](std::int32_t lrtyp,
                                 std::int32_t lentry,
                                 const std::vector<std::int32_t>& uh,
                                 const std::vector<std::uint32_t>& bank_mat) {
      const std::int32_t nwuhio = uh.empty() ? 0 : static_cast<std::int32_t>(1 + uh.size());
      const std::int32_t nwbk = static_cast<std::int32_t>(bank_mat.size());
      const std::int32_t nwlr = 10 + nwuhio + nwbk;
      words.push_back(static_cast<std::uint32_t>(nwlr));
      words.push_back(static_cast<std::uint32_t>(lrtyp));
      words.push_back(std::bit_cast<std::uint32_t>(12345.0f));
      words.push_back(37700u);
      words.push_back(0u);
      words.push_back(0u);
      words.push_back(0u);
      words.push_back(0u);
      words.push_back(0u);
      words.push_back(static_cast<std::uint32_t>(nwbk));
      words.push_back(static_cast<std::uint32_t>(lentry));
      words.push_back(static_cast<std::uint32_t>(nwuhio));
      if (!uh.empty()) {
        words.push_back(2u);
        for (std::int32_t u : uh) words.push_back(static_cast<std::uint32_t>(u));
      }
      words.insert(words.end(), bank_mat.begin(), bank_mat.end());
    };

    // Pilot-only record (LENTRY=0, NWBK=0) must be skipped
    append_cernlib_lr(2, 0, {0, 0, 0, 1, 4, -47014, 0, 0, 0}, {});

    // RUN preamble record
    {
      std::vector<std::uint32_t> mat;
      append_bank_mat(mat, "RUN ", 3, 3, {-47014, 1, 2});
      append_cernlib_lr(2, 1, {0, 0, 0, 11, 4, -47014, 0, 0, 0}, mat);
    }

    // Two DTOP physics events with IUHEAD(6)=-47014, IUHEAD(9)=1,2
    for (std::int32_t evno = 1; evno <= 2; ++evno) {
      std::vector<std::uint32_t> mat;
      append_bank_mat(mat, "DTOP", 41, 41, {940526, 120000 + evno, 314, 0, 0});
      append_bank_mat(mat, "PV  ", 2, 1, {0, 1, 0, 0, 0, 0, 0});
      append_bank_mat(mat, "PA  ", 4, 0, std::vector<std::int32_t>(20, 0));
      append_cernlib_lr(2, 1, {0, 0, 0, 16, 4, -47014, 0, 0, evno}, mat);
    }

    // Trailing padding record (type 5)
    words.push_back(4u);
    words.push_back(5u);
    while (words.size() < phys_words) words.push_back(0u);

    std::istringstream fz(words_to_be_bytes(words), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed.used_recovery_scan);
    CHECK(parsed.preamble_banks.size() == 1);
    CHECK(parsed.preamble_banks[0].idh == "RUN ");
    CHECK(parsed.events.size() == 2);
    CHECK(parsed.events[0].run_number == -47014);
    CHECK(parsed.events[0].event_number == 1);
    CHECK(parsed.events[0].find_first("DTOP") != nullptr);
    CHECK(parsed.events[0].find_first("PV  ") != nullptr);
    CHECK(parsed.events[1].run_number == -47014);
    CHECK(parsed.events[1].event_number == 2);
  }

  // 5. Test CERNLIB ZEBRA relocation table tree: TOP -> RAW -> RTPC/RHAC -> RAWD
  {
    const std::size_t phys_words = 256;
    std::vector<std::uint32_t> words;
    for (const auto sw : kFzSyncWords) words.push_back(sw);
    words.push_back(static_cast<std::uint32_t>(phys_words));
    words.push_back(0u);
    words.push_back(8u);
    words.push_back(0u);

    // Construct contiguous bank material starting at orig_lo = 1000:
    //   RAWD (nl=0, ns=0, nd=2) at L_orig=1000
    //   RTPC (nl=5, ns=5, nd=2, link[5]=1000) at L_orig=1016
    //   RAW  (nl=22, ns=22, nd=2, link[8]=1016) at L_orig=1049
    //   TOP  (nl=7, ns=7, nd=1, link[1]=1049) at L_orig=1089
    std::vector<std::uint32_t> mat;
    auto push_bank = [&](const char idh[4],
                         std::int32_t nl,
                         std::int32_t ns,
                         const std::vector<std::pair<std::int32_t, std::int32_t>>& set_links,
                         const std::vector<std::int32_t>& data) -> std::int32_t {
      const std::size_t start_off = mat.size();
      const std::int32_t orig_l = 1000 + static_cast<std::int32_t>(start_off) + nl;
      std::vector<std::int32_t> links(static_cast<std::size_t>(nl), 0);
      for (const auto& [k, target] : set_links) {
        links[static_cast<std::size_t>(k - 1)] = target;
      }
      // In ZEBRA memory: LQ(L-NL)..LQ(L-1) followed by LQ(L)=next, LQ(L+1)=up, LQ(L+2)=orig
      for (std::int32_t j = nl; j >= 1; --j) {
        mat.push_back(static_cast<std::uint32_t>(links[static_cast<std::size_t>(j - 1)]));
      }
      mat.push_back(0u);  // next
      mat.push_back(0u);  // up
      mat.push_back(0u);  // orig
      mat.push_back(1u);  // idn
      mat.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      mat.push_back(static_cast<std::uint32_t>(nl));
      mat.push_back(static_cast<std::uint32_t>(ns));
      mat.push_back(static_cast<std::uint32_t>(data.size()));
      mat.push_back(0u);  // status
      for (std::int32_t d : data) mat.push_back(static_cast<std::uint32_t>(d));
      return orig_l;
    };

    const std::int32_t orig_rawd = push_bank("RAWD", 0, 0, {}, {6, 42});
    const std::int32_t orig_rtpc = push_bank("RTPC", 5, 5, {{5, orig_rawd}}, {15, 0});
    const std::int32_t orig_raw = push_bank("RAW ", 22, 22, {{8, orig_rtpc}}, {15, 0});
    const std::int32_t orig_top = push_bank("TOP ", 7, 7, {{1, orig_raw}}, {1});

    const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
    const std::int32_t nwuhio = 10;
    const std::int32_t nwtab = 2;
    const std::int32_t nwlr = 10 + nwuhio + nwtab + nwbk;
    words.push_back(static_cast<std::uint32_t>(nwlr));
    words.push_back(2u);
    words.push_back(std::bit_cast<std::uint32_t>(12345.0f));
    words.push_back(37700u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(static_cast<std::uint32_t>(nwtab));
    words.push_back(static_cast<std::uint32_t>(nwbk));
    words.push_back(static_cast<std::uint32_t>(orig_top));
    words.push_back(static_cast<std::uint32_t>(nwuhio));
    words.push_back(2u);  // IO char
    for (int i = 1; i <= 9; ++i) {
      words.push_back((i == 6) ? static_cast<std::uint32_t>(-47014)
                               : ((i == 9) ? 1u : 0u));
    }
    words.push_back(1000u);
    words.push_back(static_cast<std::uint32_t>(1000 + nwbk));  // exclusive segment pair
    words.insert(words.end(), mat.begin(), mat.end());
    while (words.size() < phys_words) words.push_back(0u);

    std::istringstream fz(words_to_be_bytes(words), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 1);
    OwnedZebraStore zs(4096);
    auto zv = zs.view();
    const auto heads = parsed.events[0].populate_zebra_store(zv);
    const std::int32_t ltop = heads.at("TOP ");
    const std::int32_t lraw = zv.bank_link(ltop, 1);
    CHECK(lraw > 0);
    CHECK(zv.bank_idh(lraw) == "RAW ");
    const std::int32_t lrtpc = zv.bank_link(lraw, 8);
    CHECK(lrtpc > 0);
    CHECK(zv.bank_idh(lrtpc) == "RTPC");
    const std::int32_t lrawd = zv.bank_link(lrtpc, 5);
    CHECK(lrawd > 0);
    CHECK(zv.bank_idh(lrawd) == "RAWD");
    CHECK(zv.bank_idata(lrawd, 2) == 42);
  }

  // 6. Test unknown/ancillary banks inside verified CERNLIB logical records + parse_mode
  {
    const std::size_t phys_words = 128;
    std::vector<std::uint32_t> words;
    for (const auto sw : kFzSyncWords) words.push_back(sw);
    words.push_back(static_cast<std::uint32_t>(phys_words));
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(8u);

    auto append_bank_mat = [&](std::vector<std::uint32_t>& mat,
                               const char idh[4],
                               std::int32_t nl,
                               std::int32_t ns,
                               const std::vector<std::int32_t>& data) {
      mat.push_back(0u);
      mat.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
      mat.push_back(static_cast<std::uint32_t>(nl));
      mat.push_back(static_cast<std::uint32_t>(ns));
      mat.push_back(static_cast<std::uint32_t>(data.size()));
      mat.push_back(0u);
      for (std::int32_t d : data) mat.push_back(static_cast<std::uint32_t>(d));
    };

    std::vector<std::uint32_t> mat;
    append_bank_mat(mat, "DTOP", 41, 41, {940526, 120000, 314, 0, 0});
    append_bank_mat(mat, "ANCI", 0, 0, {11, 22, 33});
    append_bank_mat(mat, "MYB0", 0, 0, {});
    append_bank_mat(mat, "PV  ", 2, 1, {0, 1, 0, 0, 0, 0, 0});

    const std::int32_t nwuhio = 10;
    const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
    const std::int32_t nwlr = 10 + nwuhio + nwbk;
    words.push_back(static_cast<std::uint32_t>(nwlr));
    words.push_back(2u);
    words.push_back(std::bit_cast<std::uint32_t>(12345.0f));
    words.push_back(37700u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(0u);
    words.push_back(static_cast<std::uint32_t>(nwbk));
    words.push_back(1u);
    words.push_back(static_cast<std::uint32_t>(nwuhio));
    words.push_back(2u);
    for (int i = 1; i <= 9; ++i) {
      words.push_back((i == 6) ? static_cast<std::uint32_t>(-47014)
                               : ((i == 9) ? 7u : 0u));
    }
    words.insert(words.end(), mat.begin(), mat.end());
    while (words.size() < phys_words) words.push_back(0u);

    std::istringstream fz(words_to_be_bytes(words), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed.used_recovery_scan);
    CHECK(parsed.events.size() == 1);
    CHECK(parsed.events[0].run_number == -47014);
    CHECK(parsed.events[0].event_number == 7);
    CHECK(parsed.events[0].find_first("DTOP") != nullptr);
    const auto* anci = parsed.events[0].find_first("ANCI");
    CHECK(anci != nullptr);
    CHECK(anci->iwords == (std::vector<std::int32_t>{11, 22, 33}));
    CHECK(parsed.events[0].find_first("MYB0") != nullptr);
    CHECK(parsed.events[0].find_first("PV  ") != nullptr);
  }

  // 7. Test CERNLIB logical record split across multiple physical blocks
  //    (steering block + fast continuation blocks) preserving relocation semantics.
  {
    const std::size_t phys_words = 32;
    std::vector<std::uint32_t> logical;

    auto build_reloc_event = [&](std::int32_t evno, std::int32_t rawd_count) {
      std::vector<std::uint32_t> mat;
      auto push_bank = [&](const char idh[4],
                           std::int32_t nl,
                           std::int32_t ns,
                           const std::vector<std::pair<std::int32_t, std::int32_t>>& set_links,
                           const std::vector<std::int32_t>& data) -> std::int32_t {
        const std::size_t start_off = mat.size();
        const std::int32_t orig_l = 1000 + static_cast<std::int32_t>(start_off) + nl;
        std::vector<std::int32_t> links(static_cast<std::size_t>(nl), 0);
        for (const auto& [k, target] : set_links) {
          links[static_cast<std::size_t>(k - 1)] = target;
        }
        for (std::int32_t j = nl; j >= 1; --j) {
          mat.push_back(static_cast<std::uint32_t>(links[static_cast<std::size_t>(j - 1)]));
        }
        mat.push_back(0u);
        mat.push_back(0u);
        mat.push_back(0u);
        mat.push_back(1u);
        mat.push_back(static_cast<std::uint32_t>(ascii_to_word(idh)));
        mat.push_back(static_cast<std::uint32_t>(nl));
        mat.push_back(static_cast<std::uint32_t>(ns));
        mat.push_back(static_cast<std::uint32_t>(data.size()));
        mat.push_back(0u);
        for (std::int32_t d : data) mat.push_back(static_cast<std::uint32_t>(d));
        return orig_l;
      };

      std::vector<std::int32_t> rawd_data;
      rawd_data.reserve(static_cast<std::size_t>(rawd_count));
      for (std::int32_t k = 0; k < rawd_count; ++k) {
        rawd_data.push_back(1000 + k);
      }
      const std::int32_t orig_rawd = push_bank("RAWD", 0, 0, {}, rawd_data);
      const std::int32_t orig_rtpc = push_bank("RTPC", 5, 5, {{5, orig_rawd}}, {15, 0});
      const std::int32_t orig_raw = push_bank("RAW ", 22, 22, {{8, orig_rtpc}}, {15, 0});
      const std::int32_t orig_top = push_bank("TOP ", 7, 7, {{1, orig_raw}}, {evno});

      const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
      const std::int32_t nwuhio = 10;
      const std::int32_t nwtab = 2;
      const std::int32_t nwlr = 10 + nwuhio + nwtab + nwbk;
      logical.push_back(static_cast<std::uint32_t>(nwlr));
      logical.push_back(2u);
      logical.push_back(std::bit_cast<std::uint32_t>(12345.0f));
      logical.push_back(37700u);
      logical.push_back(0u);
      logical.push_back(0u);
      logical.push_back(0u);
      logical.push_back(0u);
      logical.push_back(static_cast<std::uint32_t>(nwtab));
      logical.push_back(static_cast<std::uint32_t>(nwbk));
      logical.push_back(static_cast<std::uint32_t>(orig_top));
      logical.push_back(static_cast<std::uint32_t>(nwuhio));
      logical.push_back(2u);
      for (int i = 1; i <= 9; ++i) {
        logical.push_back((i == 6) ? static_cast<std::uint32_t>(-47014)
                                   : ((i == 9) ? static_cast<std::uint32_t>(evno) : 0u));
      }
      logical.push_back(1000u);
      logical.push_back(static_cast<std::uint32_t>(1000 + nwbk));
      logical.insert(logical.end(), mat.begin(), mat.end());
    };

    build_reloc_event(1, 40);
    build_reloc_event(2, 4);

    // Pack across physical blocks: block 0 steering, blocks 1..2 fast, block 3 steering, remaining fast
    std::vector<std::uint32_t> phys_stream;
    std::size_t cursor = 0;
    std::uint32_t blk_idx = 0;
    while (cursor < logical.size()) {
      const bool emit_steering_blk = (blk_idx == 0u || blk_idx == 3u);
      if (emit_steering_blk) {
        for (const auto sw : kFzSyncWords) phys_stream.push_back(sw);
        phys_stream.push_back(static_cast<std::uint32_t>(phys_words));
        phys_stream.push_back(blk_idx);
        phys_stream.push_back(0u);
        phys_stream.push_back(8u);
      }
      const std::size_t cap = emit_steering_blk ? (phys_words - 8u) : phys_words;
      const std::size_t take = std::min(cap, logical.size() - cursor);
      phys_stream.insert(phys_stream.end(),
                         logical.begin() + static_cast<std::ptrdiff_t>(cursor),
                         logical.begin() + static_cast<std::ptrdiff_t>(cursor + take));
      for (std::size_t pad = take; pad < cap; ++pad) {
        phys_stream.push_back(0u);
      }
      cursor += take;
      ++blk_idx;
    }

    std::istringstream fz(words_to_be_bytes(phys_stream), std::ios::binary);
    const auto parsed = parse_fz_stream(fz);
    CHECK(parsed.detected_zebra_fz);
    CHECK(parsed.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed.used_recovery_scan);
    CHECK(parsed.physical_record_words == 32u);
    CHECK(parsed.steering_blocks == 2u);
    CHECK(parsed.fast_blocks >= 3u);
    CHECK(parsed.events.size() == 2u);
    CHECK(parsed.events[0].run_number == -47014);
    CHECK(parsed.events[0].event_number == 1);
    CHECK(parsed.events[1].event_number == 2);

    OwnedZebraStore zs(4096);
    auto zv = zs.view();
    const auto heads = parsed.events[0].populate_zebra_store(zv);
    const std::int32_t ltop = heads.at("TOP ");
    const std::int32_t lraw = zv.bank_link(ltop, 1);
    CHECK(lraw > 0 && zv.bank_idh(lraw) == "RAW ");
    const std::int32_t lrtpc = zv.bank_link(lraw, 8);
    CHECK(lrtpc > 0 && zv.bank_idh(lrtpc) == "RTPC");
    const std::int32_t lrawd = zv.bank_link(lrtpc, 5);
    CHECK(lrawd > 0 && zv.bank_idh(lrawd) == "RAWD");
    CHECK(zv.bank_nd(lrawd) == 40);
    CHECK(zv.bank_idata(lrawd, 1) == 1000);
    CHECK(zv.bank_idata(lrawd, 40) == 1039);
  }

  // 8. Test bounded streaming with custom std::streambuf: max_events=1 must stop
  //    immediately without reading tail physical blocks.
  {
    const std::size_t phys_words = 64;
    const std::size_t phys_bytes = phys_words * 4u;

    auto make_cernlib_event_block = [&](std::uint32_t blk_idx,
                                        std::int32_t evno,
                                        bool emit_steering_hdr) {
      std::vector<std::uint32_t> blk;
      if (emit_steering_hdr) {
        for (const auto sw : kFzSyncWords) blk.push_back(sw);
        blk.push_back(static_cast<std::uint32_t>(phys_words));
        blk.push_back(blk_idx);
        blk.push_back(0u);
        blk.push_back(8u);
      }
      // Single DTOP bank event fitting cleanly inside one physical block
      std::vector<std::uint32_t> mat = {
          0u,
          static_cast<std::uint32_t>(ascii_to_word("DTOP")),
          41u,
          41u,
          5u,
          0u,
          940526u,
          static_cast<std::uint32_t>(120000 + evno),
          314u,
          0u,
          0u,
      };
      const std::int32_t nwuhio = 10;
      const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
      const std::int32_t nwlr = 10 + nwuhio + nwbk;
      blk.push_back(static_cast<std::uint32_t>(nwlr));
      blk.push_back(2u);
      blk.push_back(std::bit_cast<std::uint32_t>(12345.0f));
      blk.push_back(37700u);
      blk.push_back(0u);
      blk.push_back(0u);
      blk.push_back(0u);
      blk.push_back(0u);
      blk.push_back(0u);
      blk.push_back(static_cast<std::uint32_t>(nwbk));
      blk.push_back(1u);
      blk.push_back(static_cast<std::uint32_t>(nwuhio));
      blk.push_back(2u);
      for (int i = 1; i <= 9; ++i) {
        blk.push_back((i == 6) ? static_cast<std::uint32_t>(-47014)
                               : ((i == 9) ? static_cast<std::uint32_t>(evno) : 0u));
      }
      blk.insert(blk.end(), mat.begin(), mat.end());
      while (blk.size() < phys_words) blk.push_back(0u);
      return blk;
    };

    // 8a. 6 physical blocks (1536 bytes), 1 event per block; max_events=1 reads only block 0 (256 bytes)
    std::vector<std::uint32_t> words_8a;
    for (int ev = 1; ev <= 6; ++ev) {
      auto blk = make_cernlib_event_block(static_cast<std::uint32_t>(ev - 1), ev, true);
      words_8a.insert(words_8a.end(), blk.begin(), blk.end());
    }
    const std::string bytes_8a = words_to_be_bytes(words_8a);
    CHECK(bytes_8a.size() == 6u * phys_bytes);

    TrackingStreambuf sbuf_8a(bytes_8a);
    std::istream in_8a(&sbuf_8a);
    const auto parsed_8a = parse_fz_stream(in_8a, /*max_events=*/1);
    CHECK(parsed_8a.detected_zebra_fz);
    CHECK(parsed_8a.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed_8a.used_recovery_scan);
    CHECK(parsed_8a.events.size() == 1u);
    CHECK(parsed_8a.events[0].run_number == -47014);
    CHECK(parsed_8a.events[0].event_number == 1);
    CHECK(parsed_8a.steering_blocks == 1u);
    CHECK(parsed_8a.fast_blocks == 0u);
    CHECK(sbuf_8a.seek_calls() == 0u);
    CHECK(sbuf_8a.bytes_read() == phys_bytes);
    CHECK(parsed_8a.file_bytes == phys_bytes);

    // 8b. Multi-block Event 1 (steering + fast block = 512 bytes) followed by 4 tail blocks (1024 bytes)
    std::vector<std::uint32_t> words_8b;
    {
      for (const auto sw : kFzSyncWords) words_8b.push_back(sw);
      words_8b.push_back(static_cast<std::uint32_t>(phys_words));
      words_8b.push_back(0u);
      words_8b.push_back(0u);
      words_8b.push_back(8u);

      const std::int32_t nd_big = 70;
      const std::int32_t nwbk = 6 + nd_big;
      const std::int32_t nwuhio = 10;
      const std::int32_t nwlr = 10 + nwuhio + nwbk;
      std::vector<std::uint32_t> ev1_lr;
      ev1_lr.push_back(static_cast<std::uint32_t>(nwlr));
      ev1_lr.push_back(2u);
      ev1_lr.push_back(std::bit_cast<std::uint32_t>(12345.0f));
      ev1_lr.push_back(37700u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(static_cast<std::uint32_t>(nwbk));
      ev1_lr.push_back(1u);
      ev1_lr.push_back(static_cast<std::uint32_t>(nwuhio));
      ev1_lr.push_back(2u);
      for (int i = 1; i <= 9; ++i) {
        ev1_lr.push_back((i == 6) ? static_cast<std::uint32_t>(-47014)
                                  : ((i == 9) ? 1u : 0u));
      }
      ev1_lr.push_back(0u);
      ev1_lr.push_back(static_cast<std::uint32_t>(ascii_to_word("DTOP")));
      ev1_lr.push_back(0u);
      ev1_lr.push_back(0u);
      ev1_lr.push_back(static_cast<std::uint32_t>(nd_big));
      ev1_lr.push_back(0u);
      for (std::int32_t k = 0; k < nd_big; ++k) {
        ev1_lr.push_back(static_cast<std::uint32_t>(500 + k));
      }
      // 56 words in block 0, remaining words in fast block 1
      words_8b.insert(words_8b.end(), ev1_lr.begin(), ev1_lr.begin() + 56);
      words_8b.insert(words_8b.end(), ev1_lr.begin() + 56, ev1_lr.end());
      while (words_8b.size() < 2u * phys_words) words_8b.push_back(0u);
      for (int ev = 2; ev <= 5; ++ev) {
        auto tail_blk = make_cernlib_event_block(static_cast<std::uint32_t>(ev), ev, true);
        words_8b.insert(words_8b.end(), tail_blk.begin(), tail_blk.end());
      }
    }
    const std::string bytes_8b = words_to_be_bytes(words_8b);
    CHECK(bytes_8b.size() == 6u * phys_bytes);

    TrackingStreambuf sbuf_8b(bytes_8b);
    std::istream in_8b(&sbuf_8b);
    const auto parsed_8b = parse_fz_stream(in_8b, /*max_events=*/1);
    CHECK(parsed_8b.detected_zebra_fz);
    CHECK(parsed_8b.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(parsed_8b.events.size() == 1u);
    CHECK(parsed_8b.events[0].event_number == 1);
    CHECK(parsed_8b.events[0].find_first("DTOP") != nullptr);
    CHECK(parsed_8b.events[0].find_first("DTOP")->iwords.back() == 569);
    CHECK(parsed_8b.steering_blocks == 1u);
    CHECK(parsed_8b.fast_blocks == 1u);
    CHECK(sbuf_8b.seek_calls() == 0u);
    CHECK(sbuf_8b.bytes_read() == 2u * phys_bytes);
    CHECK(parsed_8b.file_bytes == 2u * phys_bytes);

    // 8c. FzExchangeWriter multi-block stream with max_events=1 reads only block 0
    std::stringstream fz_ex_ss(std::ios::in | std::ios::out | std::ios::binary);
    {
      OwnedZebraStore store(2048);
      auto v = store.view();
      const std::int32_t l = 100;
      v.set_iq(l - 5, 1);
      v.set_iq(l - 4, ascii_to_word("HEAD"));
      v.set_iq(l - 3, 2);
      v.set_iq(l - 2, 1);
      v.set_iq(l - 1, 20);
      v.set_iq(l, 0);
      v.set_lq(l - 1, 0);
      v.set_lq(l - 2, 0);
      v.set_iq(l + 1, 100);
      v.set_iq(l + 2, 940526);
      v.set_iq(l + 3, 120000);
      v.set_iq(l + 4, 47014);

      FzExchangeWriter w(fz_ex_ss, phys_words);
      for (std::int32_t ev = 1; ev <= 5; ++ev) {
        v.set_iq(l + 5, ev);
        w.write_record(pack_zebra_bank(v, l, {47014, ev}));
      }
      w.finish();
    }
    const std::string bytes_8c = fz_ex_ss.str();
    CHECK(bytes_8c.size() >= 3u * phys_bytes);

    TrackingStreambuf sbuf_8c(bytes_8c);
    std::istream in_8c(&sbuf_8c);
    const auto parsed_8c = parse_fz_stream(in_8c, /*max_events=*/1);
    CHECK(parsed_8c.detected_zebra_fz);
    CHECK(parsed_8c.parse_mode == FzParseMode::VerifiedLogicalRecords);
    CHECK(!parsed_8c.used_recovery_scan);
    CHECK(parsed_8c.events.size() == 1u);
    CHECK(parsed_8c.events[0].run_number == 47014);
    CHECK(parsed_8c.events[0].event_number == 1);
    CHECK(sbuf_8c.seek_calls() == 0u);
    CHECK(sbuf_8c.bytes_read() == phys_bytes);
    CHECK(sbuf_8c.bytes_read() < bytes_8c.size());
  }

  std::cout << "test_fz_zebra_parser: PASS\n";
  return 0;
}
