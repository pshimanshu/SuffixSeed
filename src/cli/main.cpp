#include "align/smith_waterman.h"
#include "index/bwt.h"
#include "index/index_io.h"
#include "index/preprocessor.h"
#include "index/rle_bwt.h"
#include "index/sampled_sa.h"
#include "index/suffix_array.h"
#include "io/fasta_reader.h"
#include "search/candidate_manager.h"
#include "search/exact_search.h"
#include "search/seed_generator.h"
#include "util/timer.h"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace fs = std::filesystem;

// ---------------------------------------------------------------------------
// Minimal CLI argument parser
// ---------------------------------------------------------------------------

struct Args {
    std::string command;
    std::string subcommand;
    std::map<std::string, std::string> opts;
};

static Args parse(int argc, char** argv) {
    if (argc < 3) return {};
    Args a;
    a.command = argv[1];
    a.subcommand = argv[2];
    for (int i = 3; i < argc; i++) {
        std::string tok = argv[i];
        if (tok.rfind("--", 0) == 0 && i + 1 < argc) {
            a.opts[tok.substr(2)] = argv[++i];
        }
    }
    return a;
}

static std::string require(const Args& a, const std::string& key) {
    auto it = a.opts.find(key);
    if (it == a.opts.end())
        throw std::runtime_error("missing required option: --" + key);
    return it->second;
}

static std::string opt(const Args& a, const std::string& key, const std::string& def = "") {
    auto it = a.opts.find(key);
    return it == a.opts.end() ? def : it->second;
}

// ---------------------------------------------------------------------------
// index build
// ---------------------------------------------------------------------------

static int cmd_index_build(const Args& a) {
    std::string input = require(a, "input");
    std::string out   = require(a, "out");

    fs::create_directories(fs::path(out).parent_path());
    std::string idx_path = out + ".ssidx";

    util::Timer t;

    std::cout << "reading " << input << " ...\n";
    auto seqs = io::read_fasta(input);
    std::cout << "  sequences : " << seqs.size() << "\n";

    auto tc = sidx::preprocess(seqs);
    size_t n = tc.text.size();
    std::cout << "  text len  : " << n << " (including separators + sentinel)\n";

    std::cout << "building suffix array (SA-IS) ...\n";
    double t0 = t.elapsed_ms();
    auto sa = sidx::build_suffix_array_sais(tc.text);
    std::cout << "  SA built in " << (t.elapsed_ms() - t0) << " ms\n";

    std::cout << "building BWT ...\n";
    auto bwt = sidx::build_bwt(tc.text, sa);

    std::cout << "building RLE-BWT ...\n";
    auto rle = sidx::build_rle_bwt(bwt);

    uint32_t sample_rate = static_cast<uint32_t>(
        std::stoul(opt(a, "sample-rate", "32")));
    sidx::write_index(idx_path, tc.text, sa, bwt, sample_rate);
    auto ssa = sidx::build_sampled_sa(sa, sample_rate);
    double total = t.elapsed_ms();

    std::cout << "index written to " << idx_path << "\n";
    std::cout << "  raw text      : " << n << " B\n";
    std::cout << "  SA size       : " << ssa.bytes() << " B"
              << "  (rate=" << sample_rate << ", " << ssa.samples.size() << " samples"
              << ", " << (100.0 * ssa.bytes() / (n * sizeof(uint64_t))) << "% of full SA)\n";
    std::cout << "  raw BWT       : " << n << " B\n";
    std::cout << "  RLE-BWT runs  : " << rle.num_runs() << "\n";
    std::cout << "  RLE run arrays: " << rle.run_array_bytes() << " B"
              << "  (" << (100.0 * rle.run_array_bytes() / n) << "% of raw BWT)\n";
    std::cout << "  RLE total     : " << rle.total_bytes() << " B\n";
    std::cout << "  build time    : " << total << " ms\n";
    return 0;
}

// ---------------------------------------------------------------------------
// query exact
// ---------------------------------------------------------------------------

static int cmd_query_exact(const Args& a) {
    std::string idx_path = require(a, "index") + ".ssidx";
    std::string pattern  = require(a, "pattern");
    uint64_t max_hits    = std::stoull(opt(a, "max-hits", "20"));

    util::Timer t;
    auto d   = sidx::read_index(idx_path);
    auto rle = sidx::build_rle_bwt(d.bwt);
    auto idx = search::RleExactIndex(rle, d.sampled_sa);
    double load_ms = t.elapsed_ms();

    t.reset();
    auto positions = idx.locate(pattern);
    double query_ms = t.elapsed_ms();

    std::cout << "pattern       : \"" << pattern << "\"\n";
    std::cout << "count         : " << positions.size() << "\n";
    std::cout << "rle runs      : " << rle.num_runs() << "\n";
    std::cout << "rle run arrays: " << rle.run_array_bytes() << " B"
              << "  (" << (100.0 * rle.run_array_bytes() / d.bwt.data.size()) << "% of raw BWT)\n";
    std::cout << "load+rle build: " << load_ms << " ms\n";
    std::cout << "query         : " << query_ms << " ms\n";

    if (!positions.empty()) {
        std::sort(positions.begin(), positions.end());
        uint64_t shown = std::min(static_cast<uint64_t>(positions.size()), max_hits);
        std::cout << "positions (first " << shown << "):\n";
        for (uint64_t i = 0; i < shown; i++) std::cout << "  " << positions[i] << "\n";
        if (positions.size() > max_hits)
            std::cout << "  ... (" << positions.size() - max_hits << " more)\n";
    }
    return 0;
}

// ---------------------------------------------------------------------------
// query approx
// ---------------------------------------------------------------------------

static int cmd_query_approx(const Args& a) {
    std::string idx_path = require(a, "index") + ".ssidx";
    std::string reads_fa = require(a, "reads");
    uint32_t k           = static_cast<uint32_t>(std::stoul(opt(a, "k", "15")));
    uint32_t band        = static_cast<uint32_t>(std::stoul(opt(a, "band", "8")));
    int32_t  threshold   = static_cast<int32_t>(std::stoi(opt(a, "edit-threshold", "0")));
    // edit-threshold is re-interpreted as minimum SW score threshold here.
    // A score of 0 means any positive alignment is reported.

    util::Timer t;
    auto d   = sidx::read_index(idx_path);
    auto rle = sidx::build_rle_bwt(d.bwt);
    auto idx = search::RleExactIndex(rle, d.sampled_sa);
    double load_ms = t.elapsed_ms();

    auto reads = io::read_fasta(reads_fa);

    uint64_t total_reads   = reads.size();
    uint64_t total_cands   = 0;
    uint64_t total_verified = 0;

    // Window length: read length + 2*band padding.
    for (const auto& rec : reads) {
        const std::string& read = rec.data;
        if (read.empty()) continue;

        auto seeds = search::extract_seeds(read, k);
        auto cands = search::collect_candidates(idx, seeds);
        total_cands += cands.size();

        uint64_t window_len = read.size() + 2 * band;
        std::set<uint64_t> reported_positions;

        for (const auto& c : cands) {
            auto [window, win_start] = search::extract_window(
                d.text, c.ref_pos, c.query_pos, read.size(), window_len);
            if (window.empty()) continue;

            auto res = align::banded_sw(window, read, band);
            if (res.score > threshold) {
                uint64_t hit_pos = win_start + res.ref_start;
                if (reported_positions.count(hit_pos)) continue;
                reported_positions.insert(hit_pos);
                ++total_verified;
                std::cout << rec.name
                          << "\tref_pos=" << hit_pos
                          << "\tscore=" << res.score << "\n";
            }
        }
    }

    std::cout << "---\n";
    std::cout << "reads          : " << total_reads   << "\n";
    std::cout << "candidates     : " << total_cands   << "\n";
    std::cout << "verified_hits  : " << total_verified << "\n";
    if (total_reads > 0)
        std::cout << "cands_per_read : "
                  << (static_cast<double>(total_cands) / total_reads) << "\n";
    if (total_cands > 0)
        std::cout << "verif_rate     : "
                  << (100.0 * total_verified / total_cands) << "%\n";
    std::cout << "load_ms        : " << load_ms << "\n";
    std::cout << "total_ms       : " << t.elapsed_ms() << "\n";
    return 0;
}

// ---------------------------------------------------------------------------
// main
// ---------------------------------------------------------------------------

static void usage() {
    std::cerr <<
        "usage:\n"
        "  suffixseed index build  --input <fasta> --out <prefix>\n"
        "  suffixseed query exact  --index <prefix> --pattern <str> [--max-hits N]\n"
        "  suffixseed query approx --index <prefix> --reads <fasta> [--k 15] [--band 8] [--edit-threshold 0]\n";
}

int main(int argc, char** argv) {
    try {
        auto a = parse(argc, argv);
        if (a.command == "index" && a.subcommand == "build")  return cmd_index_build(a);
        if (a.command == "query" && a.subcommand == "exact")  return cmd_query_exact(a);
        if (a.command == "query" && a.subcommand == "approx") return cmd_query_approx(a);
        usage();
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
