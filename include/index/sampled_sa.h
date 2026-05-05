#pragma once
#include <cstdint>
#include <vector>

namespace sidx {

// Sampled suffix array: stores SA[i] only for i divisible by sample_rate.
// locate() walks backward via LF-mapping until hitting a sampled row.
// Space: O(n/sample_rate) vs O(n) for the full SA.
struct SampledSA {
    uint32_t sample_rate{32};
    uint64_t n{};
    std::vector<uint64_t> samples;  // samples[k] = SA[k * sample_rate]

    bool     is_sampled(uint64_t row) const { return row % sample_rate == 0; }
    uint64_t get_sample(uint64_t row) const { return samples[row / sample_rate]; }
    size_t   bytes() const { return samples.size() * sizeof(uint64_t); }
};

SampledSA build_sampled_sa(const std::vector<uint64_t>& sa, uint32_t sample_rate = 32);

}  // namespace sidx
