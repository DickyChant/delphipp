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

  std::vector<std::uint32_t> block_words(phys_words, 0u);
  std::vector<std::byte> block_bytes(phys_words * 4u);
  std::uint32_t blk_idx = 0;
  std::size_t bytes_written = 0;

  auto flush_raw_block = [&]() {
    for (std::size_t i = 0; i < phys_words; ++i) {
      io::write_be32(
          block_words[i],
          std::span<std::byte, 4>(block_bytes.data() + i * 4u, 4u));
    }
    out.write(reinterpret_cast<const char*>(block_bytes.data()),
              static_cast<std::streamsize>(block_bytes.size()));
    bytes_written += block_bytes.size();
    ++blk_idx;
  };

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
      // ZEBRA bank material starts with 1 I/O control word at LQ(L - NL - 1).
      const std::int32_t new_l =
          kRelocOrigBase + static_cast<std::int32_t>(cur_off) + 1 + nl;
      bank_orig_l[i] = new_l;
      if (b.orig_addr > 0) {
        addr_map[b.orig_addr] = new_l;
      }
      cur_off += 1u + static_cast<std::size_t>(nl) + 9u +
                 static_cast<std::size_t>(nd);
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

      // ZEBRA LQ(L-NL-1) I/O control word: upper 16 bits = -B (1) or -I (2),
      // lower 16 bits = NOFF = NIO + NL + 12 (with NIO=0).
      const std::uint32_t io_type = (nl == 0) ? 1u : 2u;
      const std::uint32_t io_word =
          (io_type << 16) | static_cast<std::uint32_t>(nl + 12);
      mat.push_back(io_word);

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
      iuhead[3] = (ev.event_number > 0 && ev.top_bank == "TOP ") ? 1 : 16;
      iuhead[4] = 4;
    }
    iuhead[5] = ev.run_number;    // IUHEAD(6)
    iuhead[8] = ev.event_number;  // IUHEAD(9)

    const std::int32_t nwuhio = static_cast<std::int32_t>(1u + iuhead.size());
    const std::int32_t nwbk = static_cast<std::int32_t>(mat.size());
    const std::int32_t nwtab = (nwbk > 0) ? 2 : 0;
    const std::int32_t lentry = select_entry_addr(ev, bank_orig_l);
    const std::int32_t nwlr = 10 + nwuhio + nwtab + nwbk;

    std::vector<std::uint32_t> lr_words;
    lr_words.reserve(2u + static_cast<std::size_t>(nwlr));
    lr_words.push_back(static_cast<std::uint32_t>(nwlr));
    lr_words.push_back(2u);  // EventNormal
    lr_words.push_back(kCernlibCheckWord);
    lr_words.push_back(kCernlibPilotVersion);
    lr_words.push_back(0u);
    lr_words.push_back(0u);
    lr_words.push_back(0u);  // nwtx
    lr_words.push_back(0u);  // nwseg
    lr_words.push_back(static_cast<std::uint32_t>(nwtab));
    lr_words.push_back(static_cast<std::uint32_t>(nwbk));
    lr_words.push_back(static_cast<std::uint32_t>(lentry));
    lr_words.push_back(static_cast<std::uint32_t>(nwuhio));

    lr_words.push_back(2u);  // I/O descriptor: integer user header
    for (const std::int32_t u : iuhead) {
      lr_words.push_back(static_cast<std::uint32_t>(u));
    }

    if (nwtab == 2) {
      lr_words.push_back(static_cast<std::uint32_t>(kRelocOrigBase));
      lr_words.push_back(static_cast<std::uint32_t>(kRelocOrigBase + nwbk));
    }
    lr_words.insert(lr_words.end(), mat.begin(), mat.end());

    // CERNLIB ZEBRA FZ Exchange block framing:
    //   NT    = 8 + NWDS (steering header + logical record words)
    //   NFAST = (NT - 1) / NWPHR
    //   NALL  = NWPHR * (NFAST + 1)
    //   NWPAD = NALL - NT - 1 (padding record type 5 fills remainder of block)
    const std::size_t nt = io::kSteeringHeaderWords + lr_words.size();
    const std::size_t nfast = (nt - 1u) / phys_words;
    const std::size_t nall = phys_words * (nfast + 1u);
    const std::size_t rem = nall - nt;

    std::vector<std::uint32_t> padded;
    padded.reserve(lr_words.size() + rem);
    padded.insert(padded.end(), lr_words.begin(), lr_words.end());
    if (rem == 1u) {
      padded.push_back(0u);  // 1-word implied type-5 padding
    } else if (rem >= 2u) {
      padded.push_back(static_cast<std::uint32_t>(rem - 1u));
      padded.push_back(5u);  // ZEBRA FZ padding record
      padded.resize(padded.size() + (rem - 2u), 0u);
    }

    // Steering block (word 7 = NWTOLR = 8, word 8 = NFAST)
    std::fill(block_words.begin(), block_words.end(), 0u);
    for (std::size_t i = 0; i < io::kFzSyncWords.size(); ++i) {
      block_words[i] = io::kFzSyncWords[i];
    }
    block_words[4] = static_cast<std::uint32_t>(phys_words);
    block_words[5] = blk_idx;
    block_words[6] = static_cast<std::uint32_t>(io::kSteeringHeaderWords);
    block_words[7] = static_cast<std::uint32_t>(nfast);

    const std::size_t first_cap = phys_words - io::kSteeringHeaderWords;
    std::copy_n(padded.begin(), first_cap,
                block_words.begin() + io::kSteeringHeaderWords);
    flush_raw_block();

    // Fast blocks (pure data, no 8-word steering header)
    std::size_t pos = first_cap;
    for (std::size_t f = 0; f < nfast; ++f) {
      std::copy_n(padded.begin() + static_cast<std::ptrdiff_t>(pos),
                  phys_words, block_words.begin());
      flush_raw_block();
      pos += phys_words;
    }
  }

  return bytes_written;
}

}  // namespace delphipp::sim
