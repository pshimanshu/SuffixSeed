#pragma once
#include "io/fasta_reader.h"

#include <cstdint>
#include <string>
#include <vector>

namespace sidx {

// Inter-sequence separator. ASCII 35, lexicographically between '\0' and 'A'.
static constexpr char SEP = '#';
// End sentinel. ASCII 0, lexicographically smallest — required for BWT correctness.
static constexpr char SENTINEL = '\0';

struct TextCollection {
    std::string text;             // all sequences + SENTINEL
    std::vector<uint32_t> bounds; // end position (exclusive) of each original sequence
};

TextCollection preprocess(const std::vector<io::Sequence>& seqs);

}  // namespace sidx
