#pragma once
#include "search/exact_search.h"
#include "search/seed_generator.h"

#include <cstdint>
#include <string>
#include <vector>

namespace search {

struct Candidate {
    uint64_t ref_pos;    // position in concatenated reference text
    uint64_t query_pos;  // seed offset in the read that generated this candidate
};

// Query index for each seed and collect (ref_pos, query_pos) candidates.
// Duplicates by ref_pos are removed; result is sorted by ref_pos.
std::vector<Candidate> collect_candidates(
    const RleExactIndex& idx,
    const std::vector<Seed>& seeds);

// Extract a window of length `window_len` from `text` centred at
// (ref_pos - query_pos), clamped to [0, text.size()).
// Returns the extracted string and the actual start position used.
std::pair<std::string, uint64_t> extract_window(
    const std::string& text,
    uint64_t ref_pos,
    uint64_t query_pos,
    uint64_t read_len,
    uint64_t window_len);

}  // namespace search
