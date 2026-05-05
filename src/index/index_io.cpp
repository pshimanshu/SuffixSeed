#include "index/index_io.h"
#include "index/sampled_sa.h"

#include <cstring>
#include <fstream>
#include <stdexcept>

namespace sidx {

// v3: sampled SA replaces full SA. Incompatible with v2 — rebuild required.
static constexpr char MAGIC[8] = {'S', 'S', 'I', 'D', 'X', '\x03', '\n', '\0'};

void write_index(const std::string& path, const std::string& text,
                 const std::vector<uint64_t>& sa, const BWT& bwt,
                 uint32_t sample_rate) {
    SampledSA ssa = build_sampled_sa(sa, sample_rate);

    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot write index: " + path);

    uint64_t n        = text.size();
    uint64_t n_samples = static_cast<uint64_t>(ssa.samples.size());

    f.write(MAGIC, 8);
    f.write(reinterpret_cast<const char*>(&n), 8);
    f.write(text.data(), static_cast<std::streamsize>(n));
    f.write(reinterpret_cast<const char*>(&ssa.sample_rate), sizeof(uint32_t));
    f.write(reinterpret_cast<const char*>(&n_samples), 8);
    f.write(reinterpret_cast<const char*>(ssa.samples.data()),
            static_cast<std::streamsize>(n_samples * sizeof(uint64_t)));
    f.write(bwt.data.data(), static_cast<std::streamsize>(n));
    f.write(reinterpret_cast<const char*>(&bwt.primary_index), sizeof(uint64_t));
}

IndexData read_index(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open index: " + path);

    char magic[8];
    f.read(magic, 8);
    if (std::memcmp(magic, MAGIC, 8) != 0)
        throw std::runtime_error("invalid or outdated index file (rebuild with current version): " +
                                 path);

    uint64_t n;
    f.read(reinterpret_cast<char*>(&n), 8);

    IndexData d;
    d.text.resize(n);
    f.read(d.text.data(), static_cast<std::streamsize>(n));

    f.read(reinterpret_cast<char*>(&d.sampled_sa.sample_rate), sizeof(uint32_t));
    uint64_t n_samples;
    f.read(reinterpret_cast<char*>(&n_samples), 8);
    d.sampled_sa.samples.resize(n_samples);
    f.read(reinterpret_cast<char*>(d.sampled_sa.samples.data()),
           static_cast<std::streamsize>(n_samples * sizeof(uint64_t)));
    d.sampled_sa.n = n;

    d.bwt.data.resize(n);
    f.read(d.bwt.data.data(), static_cast<std::streamsize>(n));
    f.read(reinterpret_cast<char*>(&d.bwt.primary_index), sizeof(uint64_t));
    return d;
}

}  // namespace sidx
