#include <catch2/catch_test_macros.hpp>

#include "index/bwt.h"
#include "index/suffix_array.h"

TEST_CASE("bwt: known string 'abbc'", "[index]") {
    // text = "abbc\0"  (sentinel appended)
    std::string text = {'a', 'b', 'b', 'c', '\0'};
    auto sa = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);

    // Expected BWT of "abbc\0": "c\0abb"  (primary_index = 1)
    CHECK(bwt.data == std::string({'c', '\0', 'a', 'b', 'b'}));
    CHECK(bwt.primary_index == uint64_t{1});
}

TEST_CASE("bwt: inversion round-trips", "[index]") {
    for (const char* s : {"mississippi", "abaab", "banana", "ACGTACGT"}) {
        std::string text(s);
        text += '\0';
        auto sa = sidx::build_suffix_array(text);
        auto bwt = sidx::build_bwt(text, sa);
        CHECK(sidx::invert_bwt(bwt) == text);
    }
}

TEST_CASE("bwt: primary_index points to sentinel row", "[index]") {
    std::string text = {'A', 'C', 'G', 'T', '\0'};
    auto sa = sidx::build_suffix_array(text);
    auto bwt = sidx::build_bwt(text, sa);
    // At primary_index, SA[primary_index] == 0 → BWT char is text[n-1] = '\0'
    CHECK(bwt.data[bwt.primary_index] == '\0');
}
