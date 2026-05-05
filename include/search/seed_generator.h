#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace search {

struct Seed {
    std::string kmer;
    uint64_t    query_pos;  // 0-based offset in the read
};

// Extract all non-overlapping k-mers from a read as seeds.
// If read.size() < k, returns an empty vector.
std::vector<Seed> extract_seeds(const std::string& read, uint32_t k);

}  // namespace search
