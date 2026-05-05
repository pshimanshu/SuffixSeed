#include "index/rle_bwt.h"

#include <algorithm>
#include <cassert>

namespace sidx {

RleBWT build_rle_bwt(const BWT& bwt) {
    RleBWT rle;
    rle.primary_index = bwt.primary_index;
    rle.n             = bwt.data.size();

    if (bwt.data.empty()) return rle;

    // Collect runs.
    uint8_t  cur = static_cast<uint8_t>(bwt.data[0]);
    uint64_t len = 1;
    uint64_t pos = 0;

    auto flush = [&] {
        rle.run_chars.push_back(cur);
        rle.run_lengths.push_back(len);
        rle.run_starts.push_back(pos);
        pos += len;
    };

    for (size_t i = 1; i < bwt.data.size(); ++i) {
        uint8_t c = static_cast<uint8_t>(bwt.data[i]);
        if (c == cur) {
            ++len;
        } else {
            flush();
            cur = c;
            len = 1;
        }
    }
    flush();

    // Build per-character prefix arrays (only for chars that appear).
    size_t r = rle.run_chars.size();
    for (int c = 0; c < 256; ++c) {
        // Check if this char appears in any run.
        bool present = false;
        for (size_t i = 0; i < r && !present; ++i)
            present = (rle.run_chars[i] == static_cast<uint8_t>(c));
        if (!present) continue;

        auto& v = rle.char_prefix[c];
        v.resize(r + 1, 0);
        for (size_t i = 0; i < r; ++i)
            v[i + 1] = v[i] + (rle.run_chars[i] == static_cast<uint8_t>(c) ? rle.run_lengths[i] : 0);
    }

    return rle;
}

uint64_t rle_occ(const RleBWT& rle, uint8_t c, uint64_t pos) {
    if (pos == 0) return 0;
    const auto& v = rle.char_prefix[c];
    if (v.empty()) return 0;

    // Find the run that contains BWT position pos-1.
    // run_starts[i] <= pos-1 < run_starts[i+1]  =>  i = upper_bound(pos-1) - 1
    auto it       = std::upper_bound(rle.run_starts.begin(), rle.run_starts.end(), pos - 1);
    size_t run_idx = static_cast<size_t>(it - rle.run_starts.begin()) - 1;

    uint64_t result = v[run_idx];
    if (rle.run_chars[run_idx] == c)
        result += pos - rle.run_starts[run_idx];
    return result;
}

uint8_t rle_bwt_char(const RleBWT& rle, uint64_t pos) {
    auto it      = std::upper_bound(rle.run_starts.begin(), rle.run_starts.end(), pos);
    size_t run_idx = static_cast<size_t>(it - rle.run_starts.begin()) - 1;
    return rle.run_chars[run_idx];
}

}  // namespace sidx
