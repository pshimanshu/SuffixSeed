#pragma once
#include "index/bwt.h"
#include "index/rle_bwt.h"
#include "index/sampled_sa.h"

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace search {

class ExactIndex {
public:
    ExactIndex(const sidx::BWT& bwt, const sidx::SampledSA& ssa);

    uint64_t count(const std::string& pattern) const;
    std::vector<uint64_t> locate(const std::string& pattern) const;
    bool contains(const std::string& pattern) const;

    size_t text_len() const { return bwt_.data.size(); }

private:
    sidx::BWT       bwt_;
    sidx::SampledSA sampled_sa_;
    std::array<uint64_t, 256> c_table_{};
    std::array<std::vector<uint64_t>, 256> occ_table_;

    void     build_tables();
    uint64_t occ(uint8_t c, uint64_t i) const;
    std::pair<int64_t, int64_t> backward_search(const std::string& pattern) const;

    // Walk backward via LF-mapping until hitting a sampled row; return text position.
    uint64_t locate_row(uint64_t row) const;
};

// ---------------------------------------------------------------------------
// RLE-based exact index — same external API as ExactIndex, but occurrence
// queries are answered directly over the run-length encoded BWT.
// ---------------------------------------------------------------------------

class RleExactIndex {
public:
    RleExactIndex(const sidx::RleBWT& rle, const sidx::SampledSA& ssa);

    uint64_t count(const std::string& pattern) const;
    std::vector<uint64_t> locate(const std::string& pattern) const;
    bool contains(const std::string& pattern) const;

    size_t text_len()      const { return rle_.n; }
    size_t rle_size_bytes() const { return rle_.total_bytes(); }

private:
    sidx::RleBWT    rle_;
    sidx::SampledSA sampled_sa_;
    std::array<uint64_t, 256> c_table_{};

    void     build_c_table();
    uint64_t occ(uint8_t c, uint64_t pos) const;
    std::pair<int64_t, int64_t> backward_search(const std::string& pattern) const;
    uint64_t locate_row(uint64_t row) const;
};

}  // namespace search
