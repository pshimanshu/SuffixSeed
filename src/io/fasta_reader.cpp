#include "io/fasta_reader.h"

#include <fstream>
#include <stdexcept>

namespace io {

std::vector<Sequence> read_fasta(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open: " + path);

    std::vector<Sequence> seqs;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            seqs.push_back({line.substr(1), ""});
            auto& name = seqs.back().name;
            while (!name.empty() && (name.back() == '\r' || name.back() == ' ')) name.pop_back();
        } else {
            if (seqs.empty()) throw std::runtime_error("sequence data before header in " + path);
            auto& data = seqs.back().data;
            for (char c : line)
                if (c != '\r' && c != '\n') data += c;
        }
    }
    if (seqs.empty()) throw std::runtime_error("no sequences found in " + path);
    return seqs;
}

}  // namespace io
