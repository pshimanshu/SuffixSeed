#include <catch2/catch_test_macros.hpp>

#include "index/suffix_array.h"

#include <algorithm>
#include <string>

static size_t naive_count(const std::string& text, const std::string& pattern) {
    size_t count = 0, pos = 0;
    while ((pos = text.find(pattern, pos)) != std::string::npos) { ++count; ++pos; }
    return count;
}

// ---- Naive builder tests ----

TEST_CASE("naive sa: mississippi", "[index][naive]") {
    std::string text = "mississippi\0";
    text.back() = '\0';
    auto sa = sidx::build_suffix_array(text);
    REQUIRE(sa.size() == text.size());
    CHECK(sidx::verify_suffix_array(text, sa));
}

TEST_CASE("naive sa: SA[0] is sentinel position", "[index][naive]") {
    std::string text = "banana\0";
    text.back() = '\0';
    auto sa = sidx::build_suffix_array(text);
    REQUIRE(!sa.empty());
    CHECK(sa[0] == static_cast<uint64_t>(text.size() - 1));
}

TEST_CASE("naive sa: binary-search locate", "[index][naive]") {
    std::string text = "abracadabra\0";
    text.back() = '\0';
    auto sa = sidx::build_suffix_array(text);
    std::string pat = "abra";
    auto lo = std::lower_bound(sa.begin(), sa.end(), pat,
        [&](uint64_t i, const std::string& p) { return text.compare(i, p.size(), p) < 0; });
    auto hi = std::upper_bound(sa.begin(), sa.end(), pat,
        [&](const std::string& p, uint64_t i) { return text.compare(i, p.size(), p) > 0; });
    CHECK(static_cast<size_t>(hi - lo) == naive_count(text, pat));
}

// ---- SA-IS tests ----

TEST_CASE("sais: mississippi matches naive", "[index][sais]") {
    std::string text = "mississippi\0";
    text.back() = '\0';
    CHECK(sidx::verify_suffix_array(text, sidx::build_suffix_array_sais(text)));
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}

TEST_CASE("sais: single char repeated", "[index][sais]") {
    std::string text = "aaaa\0";
    text.back() = '\0';
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}

TEST_CASE("sais: all distinct chars", "[index][sais]") {
    std::string text = "abcde\0";
    text.back() = '\0';
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}

TEST_CASE("sais: banana", "[index][sais]") {
    std::string text = "banana\0";
    text.back() = '\0';
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}

TEST_CASE("sais: highly repetitive aababab", "[index][sais]") {
    std::string text = "aababababababab\0";
    text.back() = '\0';
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}

TEST_CASE("sais: DNA string", "[index][sais]") {
    std::string text = "ACGTACGTACGT\0";
    text.back() = '\0';
    CHECK(sidx::build_suffix_array_sais(text) == sidx::build_suffix_array(text));
}
