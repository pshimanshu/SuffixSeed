#include "align/smith_waterman.h"

#include <algorithm>
#include <limits>
#include <vector>

namespace align {

static constexpr int32_t MATCH    =  2;
static constexpr int32_t MISMATCH = -1;
static constexpr int32_t GAP      = -2;
static constexpr int32_t NEG_INF  = std::numeric_limits<int32_t>::min() / 2;

SWResult banded_sw(const std::string& ref, const std::string& query, uint32_t band) {
    const int64_t m = static_cast<int64_t>(ref.size());
    const int64_t n = static_cast<int64_t>(query.size());

    if (m == 0 || n == 0) return {0, 0, 0, 0};

    // dp[i][j]: score of aligning ref[0..i) vs query[0..j).
    // Only store band columns around the diagonal for each row.
    // Banded: |i - j| <= band.
    // We use a 2-row rolling array. Column range for row i: [max(0,i-band), min(n,i+band+1)).

    std::vector<std::vector<int32_t>> dp(m + 1, std::vector<int32_t>(n + 1, 0));

    int32_t  best_score = 0;
    uint64_t best_i = 0, best_j = 0;

    for (int64_t i = 1; i <= m; ++i) {
        int64_t j_lo = std::max(int64_t(1), i - static_cast<int64_t>(band));
        int64_t j_hi = std::min(n,          i + static_cast<int64_t>(band));
        for (int64_t j = j_lo; j <= j_hi; ++j) {
            int32_t diag = dp[i-1][j-1] + (ref[i-1] == query[j-1] ? MATCH : MISMATCH);
            int32_t del  = (j > j_lo) ? dp[i][j-1] + GAP : NEG_INF;
            int32_t ins  = (i - static_cast<int64_t>(band) < j) ? dp[i-1][j] + GAP : NEG_INF;
            int32_t val  = std::max({int32_t(0), diag, del, ins});
            dp[i][j] = val;
            if (val > best_score) {
                best_score = val;
                best_i = static_cast<uint64_t>(i);
                best_j = static_cast<uint64_t>(j);
            }
        }
    }

    return {best_score, 0, best_i, best_j};
}

}  // namespace align
