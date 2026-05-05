#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace sidx {

struct BWT {
    std::string data;
    uint64_t primary_index;  // row in the sorted rotation matrix where SA[i] == 0
};

BWT build_bwt(const std::string& text, const std::vector<uint64_t>& sa);

// Reconstruct the original text from the BWT. Used for debug verification.
std::string invert_bwt(const BWT& bwt);

}  // namespace sidx
