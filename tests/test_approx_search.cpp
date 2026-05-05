#include "align/smith_waterman.h"
#include "index/bwt.h"
#include "index/preprocessor.h"
#include "index/rle_bwt.h"
#include "index/sampled_sa.h"
#include "index/suffix_array.h"
#include "search/candidate_manager.h"
#include "search/exact_search.h"
#include "search/seed_generator.h"

#include <catch2/catch_test_macros.hpp>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Seed generator
// ---------------------------------------------------------------------------

TEST_CASE("extract_seeds: basic non-overlapping", "[seed]") {
    auto seeds = search::extract_seeds("ACGTACGTACGT", 4);
    REQUIRE(seeds.size() == 3);
    CHECK(seeds[0].kmer == "ACGT");
    CHECK(seeds[0].query_pos == 0);
    CHECK(seeds[1].kmer == "ACGT");
    CHECK(seeds[1].query_pos == 4);
    CHECK(seeds[2].kmer == "ACGT");
    CHECK(seeds[2].query_pos == 8);
}

TEST_CASE("extract_seeds: read shorter than k", "[seed]") {
    CHECK(search::extract_seeds("ACG", 4).empty());
}

TEST_CASE("extract_seeds: exact fit", "[seed]") {
    auto seeds = search::extract_seeds("AAAA", 4);
    REQUIRE(seeds.size() == 1);
    CHECK(seeds[0].kmer == "AAAA");
}

TEST_CASE("extract_seeds: leftover ignored", "[seed]") {
    // 7 chars with k=3 → 2 seeds (positions 0,3), last char ignored
    auto seeds = search::extract_seeds("ACGTACG", 3);
    REQUIRE(seeds.size() == 2);
    CHECK(seeds[0].query_pos == 0);
    CHECK(seeds[1].query_pos == 3);
}

// ---------------------------------------------------------------------------
// Banded Smith-Waterman
// ---------------------------------------------------------------------------

TEST_CASE("banded_sw: identical strings", "[sw]") {
    auto res = align::banded_sw("ACGT", "ACGT", 2);
    CHECK(res.score == 8);  // 4 matches × 2
}

TEST_CASE("banded_sw: one mismatch", "[sw]") {
    // ACGT vs ACTT: 3 match + 1 mismatch = 3*2 + (-1) = 5
    auto res = align::banded_sw("ACGT", "ACTT", 2);
    CHECK(res.score == 5);
}

TEST_CASE("banded_sw: empty strings", "[sw]") {
    auto res = align::banded_sw("", "ACGT", 4);
    CHECK(res.score == 0);
}

TEST_CASE("banded_sw: query in longer ref", "[sw]") {
    // "ACGT" should align inside "NNNNACGTNNNN" with score 8
    auto res = align::banded_sw("NNNNACGTNNNN", "ACGT", 4);
    CHECK(res.score >= 6);  // at minimum the exact match portion
}

TEST_CASE("banded_sw: completely different", "[sw]") {
    // SW score >= 0 always (local alignment)
    auto res = align::banded_sw("AAAA", "CCCC", 2);
    CHECK(res.score >= 0);
}

// ---------------------------------------------------------------------------
// Candidate manager with a real index
// ---------------------------------------------------------------------------

static search::RleExactIndex build_test_idx(const std::string& text_raw,
                                            std::string& out_text) {
    std::vector<io::Sequence> seqs = {{"s", text_raw}};
    auto tc  = sidx::preprocess(seqs);
    out_text = tc.text;
    auto sa  = sidx::build_suffix_array_sais(tc.text);
    auto bwt = sidx::build_bwt(tc.text, sa);
    auto rle = sidx::build_rle_bwt(bwt);
    auto ssa = sidx::build_sampled_sa(sa, 1);  // rate=1: all entries sampled
    return search::RleExactIndex(rle, ssa);
}

TEST_CASE("collect_candidates: seed hit found", "[candidate]") {
    std::string text;
    auto idx = build_test_idx("ACGTACGTACGT", text);

    auto seeds = search::extract_seeds("ACGT", 4);
    auto cands = search::collect_candidates(idx, seeds);
    REQUIRE(!cands.empty());
    // The pattern ACGT appears 3 times; we should have candidates.
    bool found = false;
    for (const auto& c : cands)
        if (c.ref_pos < text.size()) found = true;
    CHECK(found);
}

TEST_CASE("collect_candidates: no seed hit for absent pattern", "[candidate]") {
    std::string text;
    auto idx = build_test_idx("AAAAAAAAAA", text);

    auto seeds = search::extract_seeds("CCCC", 4);
    auto cands = search::collect_candidates(idx, seeds);
    CHECK(cands.empty());
}

TEST_CASE("extract_window: clamps to text bounds", "[window]") {
    std::string ref(100, 'A');
    auto [win, start] = search::extract_window(ref, 2, 10, 20, 30);
    // start would be negative if unclamped; must clamp to 0
    CHECK(start == 0);
    CHECK(!win.empty());
}

TEST_CASE("extract_window: normal case", "[window]") {
    std::string ref = "AAAACGTAAAAA";
    // ref_pos=4, query_pos=0, read_len=3, window_len=5
    auto [win, start] = search::extract_window(ref, 4, 0, 3, 5);
    CHECK(!win.empty());
    CHECK(win.size() <= 5);
}
