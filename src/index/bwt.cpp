#include "index/bwt.h"

#include <array>
#include <stdexcept>

namespace sidx {

BWT build_bwt(const std::string& text, const std::vector<uint64_t>& sa) {
    uint64_t n = static_cast<uint64_t>(text.size());
    BWT bwt;
    bwt.data.resize(n);
    bwt.primary_index = 0;
    for (uint64_t i = 0; i < n; i++) {
        bwt.data[i] = (sa[i] == 0) ? text[n - 1] : text[sa[i] - 1];
        if (sa[i] == 0) bwt.primary_index = i;
    }
    return bwt;
}

std::string invert_bwt(const BWT& bwt) {
    uint64_t n = static_cast<uint64_t>(bwt.data.size());

    std::array<uint64_t, 256> cnt{};
    for (unsigned char c : bwt.data) cnt[c]++;
    std::array<uint64_t, 256> c_tbl{};
    for (int i = 1; i < 256; i++) c_tbl[i] = c_tbl[i - 1] + cnt[i - 1];

    std::vector<uint64_t> lf(n);
    std::array<uint64_t, 256> occ{};
    for (uint64_t i = 0; i < n; i++) {
        unsigned char c = static_cast<unsigned char>(bwt.data[i]);
        lf[i] = c_tbl[c] + occ[c]++;
    }

    std::string text(n, '\0');
    uint64_t row = bwt.primary_index;
    for (uint64_t i = n; i-- > 0;) {
        text[i] = bwt.data[row];
        row = lf[row];
    }
    return text;
}

}  // namespace sidx
