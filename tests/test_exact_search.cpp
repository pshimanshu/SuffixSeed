#include <catch2/catch_test_macros.hpp>

#include "index/bwt.h"
#include "index/preprocessor.h"
#include "index/rle_bwt.h"
#include "index/sampled_sa.h"
#include "index/suffix_array.h"
#include "search/exact_search.h"

#include <algorithm>
#include <string>

// Naive reference implementation.
static std::vector<uint64_t> naive_locate(const std::string& text, const std::string& pat) {
    std::vector<uint64_t> positions;
    size_t pos = 0;
    while ((pos = text.find(pat, pos)) != std::string::npos) {
        positions.push_back(static_cast<uint64_t>(pos));
        ++pos;
    }
    return positions;
}

// Build an ExactIndex from a raw text string (sentinel must already be appended).
static search::ExactIndex make_index(const std::string& text, uint32_t rate = 1) {
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    auto ssa = sidx::build_sampled_sa(sa, rate);
    return search::ExactIndex(bwt, ssa);
}

static search::RleExactIndex make_rle_index(const std::string& text, uint32_t rate = 1) {
    auto sa  = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    auto rle = sidx::build_rle_bwt(bwt);
    auto ssa = sidx::build_sampled_sa(sa, rate);
    return search::RleExactIndex(rle, ssa);
}

TEST_CASE("exact search: count on 'abracadabra'", "[search]") {
    std::string text = {'a', 'b', 'r', 'a', 'c', 'a', 'd', 'a', 'b', 'r', 'a', '\0'};
    auto idx = make_index(text);
    CHECK(idx.count("abra") == 2u);
    CHECK(idx.count("a") == 5u);
    CHECK(idx.count("xyz") == 0u);
}

TEST_CASE("exact search: locate matches naive", "[search]") {
    std::string text = {'m', 'i', 's', 's', 'i', 's', 's', 'i', 'p', 'p', 'i', '\0'};
    auto idx = make_index(text);
    for (const char* pat : {"issi", "ss", "i", "p", "miss", "zzz"}) {
        auto got = idx.locate(pat);
        auto exp = naive_locate(text, pat);
        std::sort(got.begin(), got.end());
        std::sort(exp.begin(), exp.end());
        INFO("pattern: " << pat);
        CHECK(got == exp);
    }
}

TEST_CASE("exact search: contains", "[search]") {
    std::string text = {'b', 'a', 'n', 'a', 'n', 'a', '\0'};
    auto idx = make_index(text);
    CHECK(idx.contains("an"));
    CHECK(idx.contains("ban"));
    CHECK(!idx.contains("bana1"));
    CHECK(!idx.contains("xyz"));
}

TEST_CASE("exact search: preprocessed multi-seq text", "[search]") {
    std::vector<io::Sequence> seqs = {{"s1", "ACGT"}, {"s2", "ACGT"}};
    auto tc = sidx::preprocess(seqs);
    auto idx = make_index(tc.text);
    // "ACGT" appears twice in the concatenated collection.
    CHECK(idx.count("ACGT") == 2u);
    CHECK(idx.count("XYZ") == 0u);
}

TEST_CASE("exact search: empty pattern returns text length", "[search]") {
    std::string text = {'A', 'C', '\0'};
    auto idx = make_index(text);
    CHECK(idx.count("") == static_cast<uint64_t>(text.size()));
}

TEST_CASE("exact search: long query matches naive with sampled SA", "[search]") {
    std::string genome =
        "ACGTTGCAACGTTGCA"
        "GATTACAGATTACAGATTACA"
        "TTTTCCCCAAAAGGGG"
        "GATTACAGATTACAGATTACA"
        "ACGTTGCA";
    std::string text = genome + '\0';
    std::string pattern = "GATTACAGATTACAGATTACA";

    auto idx = make_index(text, 5);
    auto got = idx.locate(pattern);
    auto exp = naive_locate(text, pattern);
    std::sort(got.begin(), got.end());
    std::sort(exp.begin(), exp.end());

    CHECK(idx.count(pattern) == exp.size());
    CHECK(got == exp);
}

TEST_CASE("exact search: long absent query with matching prefix returns zero", "[search]") {
    std::string genome =
        "AAAACCCCGGGGTTTT"
        "GATTACAGATTACAGATTACA"
        "CCCCGGGGAAAATTTT";
    std::string text = genome + '\0';
    auto idx = make_index(text, 7);

    CHECK(idx.count("GATTACAGATTACAGATTACG") == 0u);
    CHECK(!idx.contains("GATTACAGATTACAGATTACG"));
    CHECK(idx.locate("GATTACAGATTACAGATTACG").empty());
}

TEST_CASE("rle exact search: long query matches naive with sampled SA", "[search][rle]") {
    std::string genome =
        "ACGTACGTACGTACGT"
        "TTGACCGATGACCCCGGTTCAGCT"
        "ACGTACGTACGTACGT"
        "TTGACCGATGACCCCGGTTCAGCT";
    std::string text = genome + '\0';
    std::string pattern = "TTGACCGATGACCCCGGTTCAGCT";

    auto idx = make_rle_index(text, 6);
    auto got = idx.locate(pattern);
    auto exp = naive_locate(text, pattern);
    std::sort(got.begin(), got.end());
    std::sort(exp.begin(), exp.end());

    CHECK(idx.count(pattern) == exp.size());
    CHECK(got == exp);
}
