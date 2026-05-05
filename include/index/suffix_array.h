#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace sidx {

// Naive O(n^2 log n) construction. Correct for any text; only use for small inputs.
std::vector<uint64_t> build_suffix_array(const std::string& text);

// SA-IS: O(n) time, O(n) space. Safe for genome-scale inputs.
std::vector<uint64_t> build_suffix_array_sais(const std::string& text);

// Returns false if any adjacent pair is out of sorted order.
bool verify_suffix_array(const std::string& text, const std::vector<uint64_t>& sa);

}  // namespace sidx
