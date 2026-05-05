#include "index/suffix_array.h"

#include <algorithm>
#include <numeric>

namespace sidx {

// ---------------------------------------------------------------------------
// Naive O(n^2 log n) — for small inputs and cross-checking SA-IS correctness.
// ---------------------------------------------------------------------------

std::vector<uint64_t> build_suffix_array(const std::string& text) {
    uint64_t n = text.size();
    std::vector<uint64_t> sa(n);
    std::iota(sa.begin(), sa.end(), uint64_t{0});
    std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) {
        return text.compare(a, std::string::npos, text, b) < 0;
    });
    return sa;
}

bool verify_suffix_array(const std::string& text, const std::vector<uint64_t>& sa) {
    if (sa.size() != text.size()) return false;
    for (size_t i = 1; i < sa.size(); i++) {
        if (text.compare(sa[i - 1], std::string::npos, text, sa[i]) >= 0) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// SA-IS (Suffix Array Induced Sorting) — Nong, Zhang, Chan 2009.
// O(n) time, O(n) space. Handles arbitrary byte alphabets via integer mapping.
//
// Key concepts:
//   S-type suffix i: text[i..] < text[i+1..], or i == n-1 (sentinel).
//   L-type suffix i: text[i..] > text[i+1..].
//   LMS (Left-Most S-type): position i where is_S[i] && is_L[i-1].
//
// Algorithm overview:
//   1. Classify each suffix as S or L in O(n).
//   2. Place LMS suffixes into bucket tails.
//   3. Induced-sort: left pass fills L-types at bucket heads,
//      right pass fills S-types at bucket tails. After this, LMS are sorted.
//   4. Name each LMS substring with a rank (equal substrings get equal rank).
//   5. Build a reduced string of those ranks (length = number of LMS positions).
//   6. If all ranks are unique: base case — invert directly.
//      Otherwise: recurse on the reduced string.
//   7. Use the recursively sorted LMS to seed a final induced sort.
// ---------------------------------------------------------------------------

static constexpr uint64_t SAIS_EMPTY = ~uint64_t{0};

static void bucket_heads(const std::vector<uint64_t>& bsz, std::vector<uint64_t>& out) {
    uint64_t sum = 0;
    for (size_t c = 0; c < bsz.size(); c++) { out[c] = sum; sum += bsz[c]; }
}

static void bucket_tails(const std::vector<uint64_t>& bsz, std::vector<uint64_t>& out) {
    uint64_t sum = 0;
    for (size_t c = 0; c < bsz.size(); c++) { sum += bsz[c]; out[c] = sum - 1; }
}

// One induced-sort pass: L-types left-to-right, then S-types right-to-left.
static void induced_sort(const std::vector<uint32_t>& s, const std::vector<bool>& is_s,
                         const std::vector<uint64_t>& bsz, std::vector<uint64_t>& sa) {
    uint64_t n = s.size();
    uint32_t sigma = static_cast<uint32_t>(bsz.size());
    std::vector<uint64_t> buf(sigma);

    bucket_heads(bsz, buf);
    for (uint64_t i = 0; i < n; i++) {
        if (sa[i] == SAIS_EMPTY || sa[i] == 0) continue;
        uint64_t j = sa[i] - 1;
        if (!is_s[j]) sa[buf[s[j]]++] = j;
    }

    bucket_tails(bsz, buf);
    for (uint64_t i = n; i-- > 0;) {
        if (sa[i] == SAIS_EMPTY || sa[i] == 0) continue;
        uint64_t j = sa[i] - 1;
        if (is_s[j]) sa[buf[s[j]]--] = j;
    }
}

static std::vector<uint64_t> sais_rec(const std::vector<uint32_t>& s, uint32_t sigma) {
    uint64_t n = s.size();

    // Step 1: classify S/L types.
    std::vector<bool> is_s(n, false);
    is_s[n - 1] = true;
    for (uint64_t i = n - 1; i-- > 0;)
        is_s[i] = s[i] < s[i + 1] || (s[i] == s[i + 1] && is_s[i + 1]);

    auto is_lms = [&](uint64_t i) -> bool { return i > 0 && is_s[i] && !is_s[i - 1]; };

    // Step 2: bucket sizes.
    std::vector<uint64_t> bsz(sigma, 0);
    for (auto c : s) bsz[c]++;

    // Step 3: seed LMS suffixes into bucket tails.
    std::vector<uint64_t> sa(n, SAIS_EMPTY);
    {
        std::vector<uint64_t> tails(sigma);
        bucket_tails(bsz, tails);
        for (uint64_t i = n; i-- > 0;)
            if (is_lms(i)) sa[tails[s[i]]--] = i;
    }

    // Step 4: induced sort to get LMS substrings sorted.
    induced_sort(s, is_s, bsz, sa);

    // Step 5: name LMS substrings.
    // Two adjacent LMS substrings in sorted order are equal iff they share the
    // same characters and S/L type pattern from start up to and including the
    // next LMS boundary.
    std::vector<uint64_t> name_arr(n, SAIS_EMPTY);
    uint64_t num_names = 0;
    uint64_t prev = SAIS_EMPTY;
    for (uint64_t i = 0; i < n; i++) {
        uint64_t pos = sa[i];
        if (!is_lms(pos)) continue;
        bool new_name = (prev == SAIS_EMPTY);
        if (!new_name) {
            for (uint64_t d = 0; ; d++) {
                if (s[pos + d] != s[prev + d] || is_s[pos + d] != is_s[prev + d]) {
                    new_name = true; break;
                }
                if (d > 0 && (is_lms(pos + d) || is_lms(prev + d))) {
                    new_name = !(is_lms(pos + d) && is_lms(prev + d));
                    break;
                }
            }
        }
        if (new_name) { num_names++; prev = pos; }
        name_arr[pos] = num_names - 1;
    }

    // Step 6: build reduced string (LMS positions in text order → their names).
    std::vector<uint64_t> lms_pos;
    std::vector<uint32_t> s1;
    lms_pos.reserve(num_names);
    s1.reserve(num_names);
    for (uint64_t i = 0; i < n; i++) {
        if (name_arr[i] != SAIS_EMPTY) {
            lms_pos.push_back(i);
            s1.push_back(static_cast<uint32_t>(name_arr[i]));
        }
    }
    uint64_t n1 = lms_pos.size();

    // Step 7: recurse or base case.
    std::vector<uint64_t> sorted_lms(n1);
    if (num_names == n1) {
        // All names unique: no recursion needed, invert rank → position directly.
        for (uint64_t i = 0; i < n1; i++) sorted_lms[s1[i]] = lms_pos[i];
    } else {
        auto sa1 = sais_rec(s1, static_cast<uint32_t>(num_names));
        for (uint64_t i = 0; i < n1; i++) sorted_lms[i] = lms_pos[sa1[i]];
    }

    // Step 8: induce final SA from the sorted LMS positions.
    std::fill(sa.begin(), sa.end(), SAIS_EMPTY);
    {
        std::vector<uint64_t> tails(sigma);
        bucket_tails(bsz, tails);
        for (uint64_t i = n1; i-- > 0;)
            sa[tails[s[sorted_lms[i]]]--] = sorted_lms[i];
    }
    induced_sort(s, is_s, bsz, sa);

    return sa;
}

std::vector<uint64_t> build_suffix_array_sais(const std::string& text) {
    if (text.empty()) return {};
    uint64_t n = text.size();
    // Map bytes to uint32_t; the full 256-character alphabet is the sigma.
    std::vector<uint32_t> s(n);
    for (uint64_t i = 0; i < n; i++) s[i] = static_cast<unsigned char>(text[i]);
    return sais_rec(s, 256);
}

}  // namespace sidx
