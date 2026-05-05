#pragma once
#include <cstdint>
#include <string>

namespace align {

struct SWResult {
    int32_t  score;
    uint64_t ref_start;  // 0-based start in reference window
    uint64_t ref_end;    // exclusive end in reference window
    uint64_t query_end;  // exclusive end in query (always query.size() for global-query mode)
};

// Banded Smith-Waterman local alignment.
// Only cells within `band` diagonals of the main diagonal are computed.
// Scores: match=+2, mismatch=-1, gap=-2.
SWResult banded_sw(const std::string& ref, const std::string& query, uint32_t band);

}  // namespace align
