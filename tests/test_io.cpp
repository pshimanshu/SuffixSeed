#include <catch2/catch_test_macros.hpp>

#include "index/preprocessor.h"
#include "io/fasta_reader.h"

#include <fstream>

// Write a temp FASTA and read it back.
TEST_CASE("fasta reader: single sequence", "[io]") {
    const std::string path = "/tmp/ss_test_single.fa";
    {
        std::ofstream f(path);
        f << ">seq1 description\nACGTACGT\nACGT\n";
    }
    auto seqs = io::read_fasta(path);
    REQUIRE(seqs.size() == 1);
    CHECK(seqs[0].name == "seq1 description");
    CHECK(seqs[0].data == "ACGTACGTACGT");
}

TEST_CASE("fasta reader: multi-sequence", "[io]") {
    const std::string path = "/tmp/ss_test_multi.fa";
    {
        std::ofstream f(path);
        f << ">alpha\nAAAA\n>beta\nCCCC\nGGGG\n";
    }
    auto seqs = io::read_fasta(path);
    REQUIRE(seqs.size() == 2);
    CHECK(seqs[0].data == "AAAA");
    CHECK(seqs[1].data == "CCCCGGGG");
}

TEST_CASE("preprocessor: appends sentinel and separators", "[index]") {
    std::vector<io::Sequence> seqs = {{"a", "ACGT"}, {"b", "TTTT"}};
    auto tc = sidx::preprocess(seqs);
    // text = "ACGT" + '#' + "TTTT" + '#' + '\0'
    REQUIRE(tc.text.size() == 11);
    CHECK(tc.text.back() == sidx::SENTINEL);
    CHECK(tc.text[4] == sidx::SEP);
    CHECK(tc.text[9] == sidx::SEP);
    REQUIRE(tc.bounds.size() == 2);
    CHECK(tc.bounds[0] == 4);
    CHECK(tc.bounds[1] == 9);
}
