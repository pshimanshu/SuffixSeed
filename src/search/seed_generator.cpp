#include "search/seed_generator.h"

namespace search {

std::vector<Seed> extract_seeds(const std::string& read, uint32_t k) {
    std::vector<Seed> seeds;
    if (k == 0 || read.size() < k) return seeds;
    for (uint64_t i = 0; i + k <= read.size(); i += k) {
        seeds.push_back({read.substr(i, k), i});
    }
    return seeds;
}

}  // namespace search
