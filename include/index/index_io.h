#pragma once
#include "index/bwt.h"
#include "index/sampled_sa.h"

#include <cstdint>
#include <string>
#include <vector>

namespace sidx {

// Binary format v3: magic(8) + n(8) + text(n) + sample_rate(4) + n_samples(8)
//                   + samples(n_samples*8) + BWT.data(n) + primary_index(8)
void write_index(const std::string& path, const std::string& text,
                 const std::vector<uint64_t>& sa, const BWT& bwt,
                 uint32_t sample_rate = 32);

struct IndexData {
    std::string text;
    SampledSA   sampled_sa;
    BWT         bwt;
};

IndexData read_index(const std::string& path);

}  // namespace sidx
