#include "search/exact_search.h"
#include "index/rle_bwt.h"

namespace search {

// ---------------------------------------------------------------------------
// ExactIndex
// ---------------------------------------------------------------------------

ExactIndex::ExactIndex(const sidx::BWT& bwt, const sidx::SampledSA& ssa)
    : bwt_(bwt), sampled_sa_(ssa) {
    build_tables();
}

void ExactIndex::build_tables() {
    uint64_t n = bwt_.data.size();

    std::array<uint64_t, 256> cnt{};
    for (unsigned char c : bwt_.data) cnt[c]++;

    c_table_[0] = 0;
    for (int i = 1; i < 256; i++) c_table_[i] = c_table_[i - 1] + cnt[i - 1];

    for (int c = 0; c < 256; c++) {
        if (cnt[c] == 0) continue;
        auto& v = occ_table_[c];
        v.resize(n + 1, 0);
        for (uint64_t i = 0; i < n; i++)
            v[i + 1] = v[i] + (static_cast<unsigned char>(bwt_.data[i]) == c ? 1u : 0u);
    }
}

uint64_t ExactIndex::occ(uint8_t c, uint64_t i) const {
    const auto& v = occ_table_[c];
    return v.empty() ? 0u : v[i];
}

std::pair<int64_t, int64_t> ExactIndex::backward_search(const std::string& pattern) const {
    int64_t n = static_cast<int64_t>(bwt_.data.size());
    int64_t sp = 0, ep = n - 1;
    for (int64_t i = static_cast<int64_t>(pattern.size()) - 1; i >= 0; i--) {
        uint8_t c = static_cast<uint8_t>(pattern[i]);
        sp = static_cast<int64_t>(c_table_[c] + occ(c, static_cast<uint64_t>(sp)));
        ep = static_cast<int64_t>(c_table_[c] + occ(c, static_cast<uint64_t>(ep + 1))) - 1;
        if (sp > ep) return {1, 0};
    }
    return {sp, ep};
}

// LF(row) = C[BWT[row]] + Occ(BWT[row], row).
// SA[row] = SA[LF^k(row)] + k (cyclically mod n).
// Apply mod n so occurrences at position 0 don't return n.
uint64_t ExactIndex::locate_row(uint64_t row) const {
    uint64_t steps = 0;
    while (!sampled_sa_.is_sampled(row)) {
        uint8_t c = static_cast<uint8_t>(bwt_.data[row]);
        row = c_table_[c] + occ(c, row);
        ++steps;
    }
    return (sampled_sa_.get_sample(row) + steps) % sampled_sa_.n;
}

uint64_t ExactIndex::count(const std::string& pattern) const {
    if (pattern.empty()) return bwt_.data.size();
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return 0;
    return static_cast<uint64_t>(ep - sp + 1);
}

std::vector<uint64_t> ExactIndex::locate(const std::string& pattern) const {
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};
    std::vector<uint64_t> positions;
    positions.reserve(static_cast<size_t>(ep - sp + 1));
    for (int64_t i = sp; i <= ep; i++)
        positions.push_back(locate_row(static_cast<uint64_t>(i)));
    return positions;
}

bool ExactIndex::contains(const std::string& pattern) const {
    auto [sp, ep] = backward_search(pattern);
    return sp <= ep;
}

// ---------------------------------------------------------------------------
// RleExactIndex
// ---------------------------------------------------------------------------

RleExactIndex::RleExactIndex(const sidx::RleBWT& rle, const sidx::SampledSA& ssa)
    : rle_(rle), sampled_sa_(ssa) {
    build_c_table();
}

void RleExactIndex::build_c_table() {
    size_t r = rle_.run_chars.size();
    std::array<uint64_t, 256> cnt{};
    for (int c = 0; c < 256; ++c) {
        const auto& v = rle_.char_prefix[c];
        if (!v.empty()) cnt[c] = v[r];
    }
    c_table_[0] = 0;
    for (int i = 1; i < 256; ++i) c_table_[i] = c_table_[i - 1] + cnt[i - 1];
}

uint64_t RleExactIndex::occ(uint8_t c, uint64_t pos) const {
    return sidx::rle_occ(rle_, c, pos);
}

std::pair<int64_t, int64_t> RleExactIndex::backward_search(const std::string& pattern) const {
    int64_t n  = static_cast<int64_t>(rle_.n);
    int64_t sp = 0, ep = n - 1;
    for (int64_t i = static_cast<int64_t>(pattern.size()) - 1; i >= 0; --i) {
        uint8_t c = static_cast<uint8_t>(pattern[i]);
        sp        = static_cast<int64_t>(c_table_[c] + occ(c, static_cast<uint64_t>(sp)));
        ep        = static_cast<int64_t>(c_table_[c] + occ(c, static_cast<uint64_t>(ep + 1))) - 1;
        if (sp > ep) return {1, 0};
    }
    return {sp, ep};
}

uint64_t RleExactIndex::locate_row(uint64_t row) const {
    uint64_t steps = 0;
    while (!sampled_sa_.is_sampled(row)) {
        uint8_t c = sidx::rle_bwt_char(rle_, row);
        row = c_table_[c] + occ(c, row);
        ++steps;
    }
    return (sampled_sa_.get_sample(row) + steps) % sampled_sa_.n;
}

uint64_t RleExactIndex::count(const std::string& pattern) const {
    if (pattern.empty()) return rle_.n;
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return 0;
    return static_cast<uint64_t>(ep - sp + 1);
}

std::vector<uint64_t> RleExactIndex::locate(const std::string& pattern) const {
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};
    std::vector<uint64_t> positions;
    positions.reserve(static_cast<size_t>(ep - sp + 1));
    for (int64_t i = sp; i <= ep; ++i)
        positions.push_back(locate_row(static_cast<uint64_t>(i)));
    return positions;
}

bool RleExactIndex::contains(const std::string& pattern) const {
    auto [sp, ep] = backward_search(pattern);
    return sp <= ep;
}

}  // namespace search
