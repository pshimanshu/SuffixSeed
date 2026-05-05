#include "index/sampled_sa.h"

namespace sidx {

SampledSA build_sampled_sa(const std::vector<uint64_t>& sa, uint32_t sample_rate) {
    SampledSA ssa;
    ssa.sample_rate = sample_rate;
    ssa.n           = sa.size();

    uint64_t n_samples = (sa.size() + sample_rate - 1) / sample_rate;
    ssa.samples.reserve(n_samples);
    for (uint64_t i = 0; i < sa.size(); i += sample_rate)
        ssa.samples.push_back(sa[i]);

    return ssa;
}

}  // namespace sidx
