#include <catch2/catch_test_macros.hpp>

#include "index/bwt.h"
#include "index/rle_bwt.h"
#include "index/sampled_sa.h"
#include "index/suffix_array.h"
#include "search/exact_search.h"

#include <algorithm>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

static sidx::RleBWT make_rle(const std::string& text) {
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    return sidx::build_rle_bwt(bwt);
}

static std::pair<search::ExactIndex, search::RleExactIndex> make_both(const std::string& text) {
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    auto rle = sidx::build_rle_bwt(bwt);
    auto ssa = sidx::build_sampled_sa(sa, 1);
    return {search::ExactIndex(bwt, ssa), search::RleExactIndex(rle, ssa)};
}

// ---------------------------------------------------------------------------
// RLE construction
// ---------------------------------------------------------------------------

TEST_CASE("rle run structure invariants", "[rle_bwt]") {
    std::string text = "abbc";
    text += '\0';
    auto rle = make_rle(text);

    REQUIRE(rle.n == text.size());

    uint64_t total = 0;
    for (auto l : rle.run_lengths) total += l;
    REQUIRE(total == rle.n);

    REQUIRE(rle.run_starts[0] == 0);
    for (size_t i = 1; i < rle.num_runs(); ++i)
        REQUIRE(rle.run_starts[i] == rle.run_starts[i - 1] + rle.run_lengths[i - 1]);

    // Adjacent runs must differ.
    for (size_t i = 1; i < rle.num_runs(); ++i)
        REQUIRE(rle.run_chars[i] != rle.run_chars[i - 1]);
}

TEST_CASE("rle single-run string", "[rle_bwt]") {
    // "aaa\0" — BWT will have a small number of distinct runs.
    std::string text(10, 'a');
    text += '\0';
    auto rle = make_rle(text);
    REQUIRE(rle.n == 11);
    REQUIRE(rle.num_runs() >= 1);
    uint64_t total = 0;
    for (auto l : rle.run_lengths) total += l;
    REQUIRE(total == rle.n);
}

TEST_CASE("char_prefix arrays are consistent", "[rle_bwt]") {
    std::string text = "mississippi";
    text += '\0';
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    auto rle = sidx::build_rle_bwt(bwt);

    // char_prefix[c][r] must equal total count of c across all runs.
    size_t r = rle.num_runs();
    for (int c = 0; c < 256; ++c) {
        const auto& v = rle.char_prefix[c];
        if (v.empty()) continue;
        REQUIRE(v.size() == r + 1);
        REQUIRE(v[0] == 0);

        // Check monotone non-decreasing.
        for (size_t i = 1; i <= r; ++i)
            REQUIRE(v[i] >= v[i - 1]);

        // Last entry = total occurrences of c in BWT.
        uint64_t expected = 0;
        for (char ch : bwt.data)
            if (static_cast<uint8_t>(ch) == static_cast<uint8_t>(c)) ++expected;
        REQUIRE(v[r] == expected);
    }
}

// ---------------------------------------------------------------------------
// rle_occ correctness
// ---------------------------------------------------------------------------

static void check_occ(const std::string& text) {
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    auto rle = sidx::build_rle_bwt(bwt);

    for (uint64_t i = 0; i <= rle.n; ++i) {
        for (int c = 0; c < 256; ++c) {
            uint64_t expected = 0;
            for (uint64_t j = 0; j < i; ++j)
                if (static_cast<uint8_t>(bwt.data[j]) == static_cast<uint8_t>(c)) ++expected;
            REQUIRE(sidx::rle_occ(rle, static_cast<uint8_t>(c), i) == expected);
        }
    }
}

TEST_CASE("rle_occ matches brute-force on abbc", "[rle_bwt]") {
    std::string t = "abbc";
    t += '\0';
    check_occ(t);
}

TEST_CASE("rle_occ matches brute-force on mississippi", "[rle_bwt]") {
    std::string t = "mississippi";
    t += '\0';
    check_occ(t);
}

TEST_CASE("rle_occ matches brute-force on banana", "[rle_bwt]") {
    std::string t = "banana";
    t += '\0';
    check_occ(t);
}

TEST_CASE("rle_occ matches brute-force on ACGTACGT", "[rle_bwt]") {
    std::string t = "ACGTACGTACGT";
    t += '\0';
    check_occ(t);
}

TEST_CASE("rle_occ boundary: pos=0 returns 0", "[rle_bwt]") {
    std::string t = "banana";
    t += '\0';
    auto rle = make_rle(t);
    for (int c = 0; c < 256; ++c)
        REQUIRE(sidx::rle_occ(rle, static_cast<uint8_t>(c), 0) == 0);
}

// ---------------------------------------------------------------------------
// RleExactIndex vs ExactIndex
// ---------------------------------------------------------------------------

static void check_search(const std::string& text, const std::vector<std::string>& patterns) {
    auto [flat, rle] = make_both(text);
    for (const auto& pat : patterns) {
        REQUIRE(flat.count(pat) == rle.count(pat));
        REQUIRE(flat.contains(pat) == rle.contains(pat));
        auto p1 = flat.locate(pat);
        auto p2 = rle.locate(pat);
        std::sort(p1.begin(), p1.end());
        std::sort(p2.begin(), p2.end());
        REQUIRE(p1 == p2);
    }
}

TEST_CASE("RleExactIndex matches ExactIndex on mississippi", "[rle_bwt]") {
    std::string t = "mississippi";
    t += '\0';
    check_search(t, {"issi", "miss", "ippi", "ssi", "i", "p", "zz", "mississippi"});
}

TEST_CASE("RleExactIndex matches ExactIndex on banana", "[rle_bwt]") {
    std::string t = "banana";
    t += '\0';
    check_search(t, {"ana", "an", "ban", "a", "na", "xyz", "banana"});
}

TEST_CASE("RleExactIndex matches ExactIndex on repetitive DNA", "[rle_bwt]") {
    std::string t = "ACGTACGTACGT";
    t += '\0';
    check_search(t, {"ACGT", "CGT", "GT", "ACGTACGT", "TTTT", "A", "C"});
}

TEST_CASE("RleExactIndex empty pattern returns text length", "[rle_bwt]") {
    std::string t = "banana";
    t += '\0';
    auto [flat, rle] = make_both(t);
    REQUIRE(rle.count("") == t.size());
}

TEST_CASE("RleExactIndex on abaab", "[rle_bwt]") {
    std::string t = "abaab";
    t += '\0';
    check_search(t, {"a", "b", "ab", "abaab", "ba", "aa", "xyz"});
}

// ---------------------------------------------------------------------------
// Space accounting
// ---------------------------------------------------------------------------

TEST_CASE("RLE compresses highly repetitive BWT", "[rle_bwt]") {
    // All-A input: the BWT will be dominated by a few runs.
    std::string t(500, 'A');
    t += '\0';
    auto sa  = sidx::build_suffix_array(t);
    auto bwt = sidx::build_bwt(t, sa);
    auto rle = sidx::build_rle_bwt(bwt);

    REQUIRE(rle.n == t.size());
    // Very few runs expected.
    REQUIRE(rle.num_runs() < 10);
    // Core run arrays fit in much less space than raw BWT.
    REQUIRE(rle.run_array_bytes() < bwt.data.size());
}

TEST_CASE("size_bytes reports plausible sizes", "[rle_bwt]") {
    std::string t = "mississippi";
    t += '\0';
    auto rle = make_rle(t);

    REQUIRE(rle.run_array_bytes() > 0);
    REQUIRE(rle.total_bytes() >= rle.run_array_bytes());
    // total_bytes should be less than a naive (n * 256 * 8) occ table.
    size_t naive_occ_bytes = t.size() * 256 * sizeof(uint64_t);
    REQUIRE(rle.total_bytes() < naive_occ_bytes);
}
