// SPDX-FileCopyrightText: 2026 DELPHI++ Contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <cstdint>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>

#include "delphipp/io/fz_zebra_parser.hpp"
#include "delphipp/zebra_store.hpp"

namespace {

void dump_rawd(const delphipp::io::ParsedFzEvent& event, std::size_t ordinal) {
  std::size_t capacity = 1024;
  for (const auto& b : event.banks) {
    capacity += static_cast<std::size_t>(b.nl) + b.iwords.size() + 40;
  }
  delphipp::OwnedZebraStore owner(capacity);
  auto store = owner.view();
  const auto heads = event.populate_zebra_store(store);
  const auto top = heads.at("TOP ");
  const auto raw = store.bank_nl(top) >= 1 ? store.bank_link(top, 1) : 0;
  const auto das_type = event.user_header.size() >= 9 ? event.user_header[3] : -1;
  std::cout << "RAWD_EVENT " << ordinal << ' ' << event.run_number << ' '
            << event.event_number << ' ' << das_type << '\n';
  if (raw <= 0) {
    return;
  }
  if (store.bank_idh(raw) != "RAW " || store.bank_nl(raw) < 22) {
    throw std::runtime_error("Expected TOP -> RAW with partition slots 5..22");
  }

  const auto context = [&](int slot, int pmb, int leaf, int address) {
    return "run " + std::to_string(event.run_number) +
           " event " + std::to_string(event.event_number) +
           " slot " + std::to_string(slot) +
           " PMB " + std::to_string(pmb) +
           " leaf " + std::to_string(leaf) +
           " LQ " + std::to_string(address);
  };
  for (int slot = 5; slot <= 22; ++slot) {
    std::unordered_set<std::int32_t> seen_pmb;
    int pmb_index = 0;
    for (auto pmb = store.bank_link(raw, slot); pmb > 0; pmb = store.bank_next(pmb)) {
      if (!seen_pmb.insert(pmb).second) {
        throw std::runtime_error("Cycle in PMB chain: " +
                                 context(slot, pmb_index + 1, 0, pmb));
      }
      ++pmb_index;
      if (store.bank_nl(pmb) < 5) {
        continue;
      }
      std::unordered_set<std::int32_t> seen_rawd;
      int rawd_index = 0;
      for (auto rawd = store.bank_link(pmb, 5); rawd > 0; rawd = store.bank_next(rawd)) {
        ++rawd_index;
        if (!seen_rawd.insert(rawd).second) {
          throw std::runtime_error("Cycle in raw leaf chain: " +
                                   context(slot, pmb_index, rawd_index, rawd));
        }
        // DELSIM's PMB link -5 can hold detector-specific bank IDs.
        // Compare IDs as well as payloads, without requiring "RAWD".
        const auto id = store.bank_idh(rawd);
        if (id.size() != 4 || id == "    " ||
            id.find_first_not_of(" ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789") !=
                std::string::npos) {
          throw std::runtime_error("Invalid raw leaf bank ID: " +
                                   context(slot, pmb_index, rawd_index, rawd));
        }
        const int count = store.bank_nd(rawd);
        if (count < 2) {
          continue;  // Same blocklet definition as CERNLIB reference dump.
        }
        std::cout << "RAWD_BANK " << slot << ' ' << pmb_index << ' ' << rawd_index
                  << ' ' << count << ' ';
        std::cout << std::hex << std::setfill('0');
        for (unsigned char ch : id) {
          std::cout << std::setw(2) << static_cast<unsigned int>(ch);
        }
        std::cout << std::dec;
        for (int word = 1; word <= count; ++word) {
          std::cout << ' ' << std::hex << std::setfill('0') << std::setw(8)
                    << static_cast<std::uint32_t>(store.bank_idata(rawd, word))
                    << std::dec;
        }
        std::cout << '\n';
      }
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "Usage: delphipp_fz_words <raw.fadsim>\n";
    return 2;
  }
  try {
    std::ifstream input(argv[1], std::ios::binary);
    if (!input) {
      throw std::runtime_error("Cannot open FZ input");
    }
    const auto result = delphipp::io::parse_fz_stream(input);
    if (!result.detected_zebra_fz) {
      throw std::runtime_error("Input is not a CERNLIB FZ stream");
    }
    std::size_t top_records = 0;
    for (const auto& event : result.events) {
      if (event.top_bank == "TOP ") {
        dump_rawd(event, ++top_records);
      }
    }
    if (top_records == 0 || !std::cout) {
      throw std::runtime_error("No TOP records or output write failed");
    }
  } catch (const std::exception& error) {
    std::cerr << "delphipp_fz_words: " << error.what() << '\n';
    return 1;
  }
}
