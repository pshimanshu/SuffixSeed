#pragma once
#include <string>
#include <vector>

namespace io {

struct Sequence {
    std::string name;
    std::string data;
};

std::vector<Sequence> read_fasta(const std::string& path);

}  // namespace io
