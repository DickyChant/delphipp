// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "delphipp/sim/fz_event_writer.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "delphipp/io/fz_exchange.hpp"

namespace delphipp::sim {

namespace {

constexpr std::uint32_t kCernlibCheckWord = 0x4640E400u;  // 12345.0f
constexpr std::uint32_t kCernlibPilotVersion = 37700u;
constexpr std::int32_t kRelocOrigBase = 1000;

std::int32_t ascii_to_word(std::string_view s) noexcept {
  std::array<unsigned char, 4> c{' ', ' ', ' ', ' '};
  const std::size_t n = std::min<std::size_t>(4u, s.size());
  for (std::size_t i = 0; i < n; ++i) {
    c[i] = static_cast<unsigned char>(s[i]);
  }
  return static_cast<std::int32_t>(
      (static_cast<std::uint32_t>(c[0]) << 24) |
      (static_cast<std::uint32_t>(c[1]) << 16) |
      (static_cast<std::uint32_t>(c[2]) << 8) |
      (static_cast<std::uint32_t>(c[3])));
}

io::ParsedZebraBank make_header_bank(std::string_view idh,
                                     std::int32_t orig_addr,
                                     std::int32_t nl,
                                     std::int32_t ns,
                                     std::int32_t up_link,
                                     std::vector<std::int32_t> links,
                                     std::vector<std::int32_t> iwords) {
  io::ParsedZebraBank b;
  b.idh = std::string(idh);
  b.idh_raw = ascii_to_word(idh);
  b.nl = nl;
  b.ns = ns;
  b.nd = static_cast<std::int32_t>(iwords.size());
  b.orig_addr = orig_addr;
  b.up_link = up_link;
  b.links = std::move(links);
  b.iwords = std::move(iwords);
  b.fwords.reserve(b.iwords.size());
  for (const std::int32_t w : b.iwords) {
    b.fwords.push_back(std::bit_cast<float>(static_cast<std::uint32_t>(w)));
  }
  return b;
}

std::int32_t remap_addr(const std::unordered_map<std::int32_t, std::int32_t>& map,
                        std::int32_t old_addr) noexcept {
  if (old_addr <= 0) {
    return 0;
  }
  const auto it = map.find(old_addr);
  return (it != map.end()) ? it->second : 0;
}

std::int32_t select_entry_addr(
    const io::ParsedFzEvent& ev,
    const std::vector<std::int32_t>& bank_orig_l) noexcept {
  if (ev.banks.empty() || bank_orig_l.empty()) {
    return 0;
  }
  if (!ev.top_bank.empty()) {
    for (std::size_t i = 0; i < ev.banks.size(); ++i) {
      if (ev.banks[i].idh == ev.top_bank) {
        return bank_orig_l[i];
      }
    }
  }
  for (const char* top_id : {"TOP ", "SIM_", "DTOP", "MINI", "HEAD"}) {
    for (std::size_t i = 0; i < ev.banks.size(); ++i) {
      if (ev.banks[i].idh == top_id) {
        return bank_orig_l[i];
      }
    }
  }
  return bank_orig_l.front();
}

}  // namespace

io::ParsedFzEvent merge_sim_raw_events(const io::ParsedFzEvent& tracker_ev,
                                       const io::ParsedFzEvent& calo_ev) {
  io::ParsedFzEvent merged;
  merged.run_number = (tracker_ev.run_number != 0) ? tracker_ev.run_number
                                                   : calo_ev.run_number;
  merged.event_number = (tracker_ev.event_number != 0) ? tracker_ev.event_number
                                                       : calo_ev.event_number;
  merged.has_header_event_number =
      tracker_ev.has_header_event_number || calo_ev.has_header_event_number;
  merged.top_bank = "TOP ";
  merged.user_header = !tracker_ev.user_header.empty()
                           ? tracker_ev.user_header
                           : calo_ev.user_header;

  constexpr std::int32_t kMergedRawAddr = 100;
  constexpr std::int32_t kMergedTopAddr = 110;
  std::int32_t next_addr = 120;

  std::vector<std::int32_t> merged_raw_links(22, 0);
  std::vector<std::int32_t> merged_raw_words = {15, 0};

  auto ingest_event = [&](const io::ParsedFzEvent& src) {
    const io::ParsedZebraBank* src_raw = src.find_first("RAW ");
    const io::ParsedZebraBank* src_top = src.find_first("TOP ");

    std::unordered_map<std::int32_t, std::int32_t> addr_map;
    if (src_raw != nullptr && src_raw->orig_addr > 0) {
      addr_map[src_raw->orig_addr] = kMergedRawAddr;
      if (src_raw->iwords.size() > merged_raw_words.size()) {
        merged_raw_words = src_raw->iwords;
      }
    }
    if (src_top != nullptr && src_top->orig_addr > 0) {
      addr_map[src_top->orig_addr] = kMergedTopAddr;
    }

    std::vector<std::pair<const io::ParsedZebraBank*, std::int32_t>> children;
    children.reserve(src.banks.size());
    for (const auto& b : src.banks) {
      if (b.idh == "TOP " || b.idh == "RAW ") {
        continue;
      }
      const std::int32_t new_addr = next_addr;
      next_addr += 10;
      if (b.orig_addr > 0) {
        addr_map[b.orig_addr] = new_addr;
      }
      children.emplace_back(&b, new_addr);
    }

    for (const auto& [bp, new_addr] : children) {
      io::ParsedZebraBank copy = *bp;
      copy.orig_addr = new_addr;
      copy.next_link = remap_addr(addr_map, bp->next_link);
      copy.up_link = remap_addr(addr_map, bp->up_link);
      for (std::int32_t& lv : copy.links) {
        lv = remap_addr(addr_map, lv);
      }
      merged.banks.push_back(std::move(copy));
    }

    if (src_raw != nullptr) {
      const std::size_t n_links = std::min<std::size_t>(22u, src_raw->links.size());
      for (std::size_t i = 0; i < n_links; ++i) {
        const std::int32_t remapped_pmb = remap_addr(addr_map, src_raw->links[i]);
        if (remapped_pmb <= 0) {
          continue;
        }
        if (merged_raw_links[i] == 0) {
          merged_raw_links[i] = remapped_pmb;
        } else {
          std::int32_t cur = merged_raw_links[i];
          std::size_t guard = 0;
          while (cur > 0 && guard++ < 1000u) {
            auto it = std::find_if(
                merged.banks.begin(), merged.banks.end(),
                [cur](const io::ParsedZebraBank& bk) { return bk.orig_addr == cur; });
            if (it == merged.banks.end()) {
              break;
            }
            if (it->next_link <= 0) {
              it->next_link = remapped_pmb;
              break;
            }
            cur = it->next_link;
          }
        }
      }
    }
  };

  ingest_event(tracker_ev);
  ingest_event(calo_ev);

  merged.banks.push_back(make_header_bank(
      "RAW ", kMergedRawAddr, 22, 22, kMergedTopAddr,
      std::move(merged_raw_links), std::move(merged_raw_words)));
  merged.banks.push_back(make_header_bank(
      "TOP ", kMergedTopAddr, 7, 7, 0,
      {kMergedRawAddr, 0, 0, 0, 0, 0, 0}, {1}));

  return merged;
}

std::size_t write_cernlib_fz_stream(std::ostream& out,
                                    std::span<const io::ParsedFzEvent> events,
                                    std::size_t phys_words) {
  if (phys_words <= io::kSteeringHeaderWords + 4u || phys_words > 65536u) {
    throw std::invalid_argument("Invalid CERNLIB FZ physical record size");
  }

  std::vector<std::uint32_t> logical_words;
  std::vector<std::size_t> lr_starts;

  for (const auto& ev : events) {
    std::vector<std::uint32_t> mat;
    std::vector<std::int32_t> bank_orig_l(ev.banks.size(), 0);
    std::unordered_map<std::int32_t, std::int32_t> addr_map;

    std::size_t cur_off = 0;
    for (std::size_t i = 0; i < ev.banks.size(); ++i) {
      const auto& b = ev.banks[i];
      const std::int32_t nl = std::max<std::int32_t>(b.nl, 0);
      const std::int32_t nd = std::max<std::int32_t>(
          b.nd, static_cast<std::int32_t>(b.iwords.size()));
      const std::int32_t new_l =
          kRelocOrigBase + static_cast<std::int32_t>(cur_off) + nl;
      bank_orig_l[i] = new_l;
      if (b.orig_addr > 0) {
        addr_map[b.orig_addr] = new_l;
      }
      cur_off += static_cast<std::size_t>(nl) + 9u + static_cast<std::size_t>(nd);
    }

    mat.reserve(cur_off);
    for (const auto& b : ev.banks) {
      const std::int32_t nl = std::max<std::int32_t>(b.nl, 0);
      const std::int32_t ns = std::clamp<std::int32_t>(b.ns, 0, nl);
      const std::int32_t nd = std::max<std::int32_t>(
          b.nd, static_cast<std::int32_t>(b.iwords.size()));

      auto remap = [&](std::int32_t old_addr) noexcept -> std::int32_t {
        if (old_addr <= 0) {
          return 0;
        }
        const auto it = addr_map.find(old_addr);
        return (it != addr_map.end()) ? it->second : 0;
      };

      // ZEBRA memory order: LQ(L-NL)..LQ(L-1), LQ(L)=next, LQ(L+1)=up, LQ(L+2)=origin
      for (std::int32_t j = nl; j >= 1; --j) {
        const std::size_t lidx = static_cast<std::size_t>(j - 1);
        const std::int32_t old_lv = (lidx < b.links.size()) ? b.links[lidx] : 0;
        mat.push_back(static_cast<std::uint32_t>(remap(old_lv)));
      }
      mat.push_back(static_cast<std::uint32_t>(remap(b.next_link)));
      mat.push_back(static_cast<std::uint32_t>(remap(b.up_link)));
      mat.push_back(0u);  // origin

      // ZEBRA bank header: IDN, IDH, NL, NS, ND, STATUS
      const std::int32_t idn_w = (b.idn != 0) ? b.idn : 1;
      const std::int32_t idh_w =
          (b.idh_raw != 0) ? b.idh_raw : ascii_to_word(b.idh);
      mat.push_back(static_cast<std::uint32_t>(idn_w));
      mat.push_back(static_cast<std::uint32_t>(idh_w));
      mat.push_back(static_cast<std::uint32_t>(nl));
      mat.push_back(static_cast<std::uint32_t>(ns));
      mat.push_back(static_cast<std::uint32_t>(nd));
      mat.push_back(static_cast<std::uint32_t>(b.status));

      for (std::int32_t k = 0; k < nd; ++k) {
        const std::size_t kidx = static_cast<std::size_t>(k);
        const std::int32_t iw =
            (kidx < b.iwords.size()) ? b.iwords[kidx] : 0;
        mat.push_back(static_cast<std::uint32_t>(iw));
      }
    }

    const std::size_t uh_count = std::max<std::size_t>(9u, ev.user_header.size());
    std::vector<std::int32_t> iuhead(uh_count, 0);
    for (std::size_t i = 0; i < ev.user_header.size(); ++i) {
      iuhead[i] = ev.user_header[i];
    }
    if (ev.user_header.size() < 9u) {
      iuhead[3] = 16;
      iuhead[4] = 4;
    }
    iuhead[5] = ev.run_number;    // IUHEAD(6)
    iuhead[8] = ev.event_number;  // IUHEAD(9)

    const std::int32_t nwuhio = static_cast<std::int32_t>(1u + iuhead.size());
    const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
    const std::int32_t nwtab = (nwbk > 0) ? 2 : 0;
    const std::int32_t lentry = select_entry_addr(ev, bank_orig_l);
    const std::int32_t nwlr = 10 + nwuhio + nwtab + nwbk;

    lr_starts.push_back(logical_words.size());
    logical_words.push_back(static_cast<std::uint32_t>(nwlr));
    logical_words.push_back(2u);  // EventNormal
    logical_words.push_back(kCernlibCheckWord);
    logical_words.push_back(kCernlibPilotVersion);
    logical_words.push_back(0u);
    logical_words.push_back(0u);
    logical_words.push_back(0u);  // nwtx
    logical_words.push_back(0u);  // nwseg
    logical_words.push_back(static_cast<std::uint32_t>(nwtab));
    logical_words.push_back(static_cast<std::uint32_t>(nwbk));
    logical_words.push_back(static_cast<std::uint32_t>(lentry));
    logical_words.push_back(static_cast<std::uint32_t>(nwuhio));

    logical_words.push_back(2u);  // I/O descriptor: integer user header
    for (const std::int32_t u : iuhead) {
      logical_words.push_back(static_cast<std::uint32_t>(u));
    }

    if (nwtab == 2) {
      logical_words.push_back(static_cast<std::uint32_t>(kRelocOrigBase));
      logical_words.push_back(static_cast<std::uint32_t>(kRelocOrigBase + nwbk));
    }
    logical_words.insert(logical_words.end(), mat.begin(), mat.end());
  }

  // Trailing EndOfFile marker record (type 5)
  lr_starts.push_back(logical_words.size());
  logical_words.push_back(4u);
  logical_words.push_back(static_cast<std::uint32_t>(io::FzRecordType::EndOfFile));

  const std::size_t payload_cap = phys_words - io::kSteeringHeaderWords;
  std::size_t offset = 0;
  std::size_t lr_cursor = 0;
  std::uint32_t blk_idx = 0;
  std::size_t bytes_written = 0;
  std::vector<std::byte> block_bytes(phys_words * 4u);

  while (offset < logical_words.size()) {
    while (lr_cursor < lr_starts.size() && lr_starts[lr_cursor] < offset) {
      ++lr_cursor;
    }
    std::uint32_t pilot_off = 0u;
    if (lr_cursor < lr_starts.size() &&
        lr_starts[lr_cursor] < offset + payload_cap) {
      pilot_off = static_cast<std::uint32_t>(
          io::kSteeringHeaderWords + (lr_starts[lr_cursor] - offset));
    }

    std::vector<std::uint32_t> blk;
    blk.reserve(phys_words);
    for (const std::uint32_t sw : io::kFzSyncWords) {
      blk.push_back(sw);
    }
    blk.push_back(static_cast<std::uint32_t>(phys_words));
    blk.push_back(blk_idx);
    blk.push_back(0u);
    blk.push_back(pilot_off);

    const std::size_t chunk =
        std::min(payload_cap, logical_words.size() - offset);
    blk.insert(blk.end(),
               logical_words.begin() + static_cast<std::ptrdiff_t>(offset),
               logical_words.begin() + static_cast<std::ptrdiff_t>(offset + chunk));
    while (blk.size() < phys_words) {
      blk.push_back(0u);
    }

    for (std::size_t i = 0; i < phys_words; ++i) {
      io::write_be32(
          blk[i],
          std::span<std::byte, 4>(block_bytes.data() + i * 4u, 4u));
    }
    out.write(reinterpret_cast<const char*>(block_bytes.data()),
              static_cast<std::streamsize>(block_bytes.size()));
    bytes_written += block_bytes.size();

    offset += chunk;
    ++blk_idx;
  }

  return bytes_written;
}

}  // namespace delphipp::sim
