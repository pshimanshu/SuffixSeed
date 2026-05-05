#pragma once
#include "index/bwt.h"

#include <array>
#include <cstdint>
#include <vector>

namespace sidx {

// Run-length encoded BWT.
//
// run_starts[i] is the text position where run i begins (exclusive-prefix sum
// of run_lengths). Storing it avoids recomputation during occurrence queries.
//
// char_prefix[c][i] = total occurrences of character c in BWT[0..run_starts[i])
// i.e. summed over all complete runs before run i. Size is num_runs+1.
// Only allocated for characters that actually appear in the BWT.
struct RleBWT {
    std::vector<uint8_t>  run_chars;
    std::vector<uint64_t> run_lengths;
    std::vector<uint64_t> run_starts;
    std::array<std::vector<uint64_t>, 256> char_prefix;
    uint64_t primary_index{};
    uint64_t n{};

    size_t num_runs() const { return run_chars.size(); }

    // Bytes for the three core run arrays (excluding char_prefix overhead).
    size_t run_array_bytes() const {
        return run_chars.size() * sizeof(uint8_t) +
               run_lengths.size() * sizeof(uint64_t) +
               run_starts.size() * sizeof(uint64_t);
    }

    // Total bytes including char_prefix, primary_index, and n.
    size_t total_bytes() const {
        size_t b = run_array_bytes() + sizeof(primary_index) + sizeof(n);
        for (const auto& v : char_prefix) b += v.size() * sizeof(uint64_t);
        return b;
    }
};

// Compress BWT into run-length representation and build occurrence tables.
RleBWT build_rle_bwt(const BWT& bwt);

// Occurrence query: count of character c in BWT[0..pos) (pos exclusive).
// Returns 0 for pos == 0 or character not present.
uint64_t rle_occ(const RleBWT& rle, uint8_t c, uint64_t pos);

// Character at BWT position pos (0-indexed). Binary-searches run_starts.
uint8_t rle_bwt_char(const RleBWT& rle, uint64_t pos);

}  // namespace sidx
