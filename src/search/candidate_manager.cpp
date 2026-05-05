#include "search/candidate_manager.h"

#include <algorithm>

namespace search {

std::vector<Candidate> collect_candidates(
    const RleExactIndex& idx,
    const std::vector<Seed>& seeds)
{
    std::vector<Candidate> cands;
    for (const auto& seed : seeds) {
        auto hits = idx.locate(seed.kmer);
        for (uint64_t ref_pos : hits)
            cands.push_back({ref_pos, seed.query_pos});
    }
    // Sort by ref_pos, then deduplicate by ref_pos (keep first query_pos).
    std::sort(cands.begin(), cands.end(),
              [](const Candidate& a, const Candidate& b) {
                  return a.ref_pos < b.ref_pos;
              });
    cands.erase(
        std::unique(cands.begin(), cands.end(),
                    [](const Candidate& a, const Candidate& b) {
                        return a.ref_pos == b.ref_pos;
                    }),
        cands.end());
    return cands;
}

std::pair<std::string, uint64_t> extract_window(
    const std::string& text,
    uint64_t ref_pos,
    uint64_t query_pos,
    uint64_t read_len,
    uint64_t window_len)
{
    // Align window so that the seed hit position lines up with query_pos.
    int64_t start = static_cast<int64_t>(ref_pos) - static_cast<int64_t>(query_pos);
    // Add padding on each side proportional to the window slack.
    int64_t slack = static_cast<int64_t>(window_len) - static_cast<int64_t>(read_len);
    if (slack > 0) start -= slack / 2;
    if (start < 0) start = 0;

    uint64_t ustart = static_cast<uint64_t>(start);
    if (ustart >= text.size()) return {"", ustart};

    uint64_t len = std::min(window_len, static_cast<uint64_t>(text.size()) - ustart);
    return {text.substr(ustart, len), ustart};
}

}  // namespace search
