#include "index/preprocessor.h"

#include <stdexcept>

namespace sidx {

TextCollection preprocess(const std::vector<io::Sequence>& seqs) {
    if (seqs.empty()) throw std::runtime_error("no sequences to preprocess");
    TextCollection tc;
    for (const auto& s : seqs) {
        for (char c : s.data) tc.text += c;
        tc.bounds.push_back(static_cast<uint32_t>(tc.text.size()));
        tc.text += SEP;
    }
    tc.text += SENTINEL;
    return tc;
}

}  // namespace sidx
