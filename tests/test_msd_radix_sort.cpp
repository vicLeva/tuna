// Unit test for include/msd_radix_sort.hpp.
//
// Sorts arrays of 1-, 2- and 4-word keys drawn from several distributions and
// checks the result against std::sort with the same order (most significant
// word first). The distributions target the paths of the sort that random
// keys alone would not reach: all keys equal (every level skipped), constant
// high bytes (the "one bucket" shortcut), few distinct values (deep buckets of
// duplicates), and sizes around the small-sort thresholds.
//
// Usage: test_msd_radix_sort [--seed N]

#include "msd_radix_sort.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace {

template <std::size_t W>
struct Key {
    uint64_t w[W];
};

template <std::size_t W>
bool key_less(const Key<W>& a, const Key<W>& b)
{
    for (std::size_t i = W; i-- > 0;) {
        if (a.w[i] != b.w[i]) return a.w[i] < b.w[i];
    }
    return false;
}

template <std::size_t W>
bool key_equal(const Key<W>& a, const Key<W>& b)
{
    return std::memcmp(a.w, b.w, sizeof(a.w)) == 0;
}

enum class Dist { Random, AllEqual, HighBytesZero, FewDistinct, Lexicographic62Bits };

const char* dist_name(Dist d)
{
    switch (d) {
        case Dist::Random: return "random";
        case Dist::AllEqual: return "all_equal";
        case Dist::HighBytesZero: return "high_bytes_zero";
        case Dist::FewDistinct: return "few_distinct";
        case Dist::Lexicographic62Bits: return "62_bit_words";
    }
    return "?";
}

template <std::size_t W>
std::vector<Key<W>> make_keys(std::size_t n, Dist dist, std::mt19937_64& rng)
{
    std::vector<Key<W>> keys(n);
    std::vector<Key<W>> pool(7);
    for (auto& p : pool) for (auto& x : p.w) x = rng();

    for (auto& key : keys) {
        for (std::size_t i = 0; i < W; ++i) {
            switch (dist) {
                case Dist::Random:              key.w[i] = rng(); break;
                case Dist::AllEqual:            key.w[i] = 0x0123456789abcdefULL; break;
                case Dist::HighBytesZero:       key.w[i] = rng() & 0x0000000000ffffffULL; break;
                case Dist::FewDistinct:         key = pool[rng() % pool.size()]; break;
                case Dist::Lexicographic62Bits: key.w[i] = rng() >> 2; break;
            }
        }
    }
    return keys;
}

template <std::size_t W>
bool check_one(std::size_t n, Dist dist, int top_byte, std::mt19937_64& rng)
{
    auto keys = make_keys<W>(n, dist, rng);
    auto expected = keys;
    std::sort(expected.begin(), expected.end(), key_less<W>);

    std::vector<Key<W>> tmp(n);
    tuna::msd_radix_sort<Key<W>, W>(keys.data(), tmp.data(), n, top_byte);

    for (std::size_t i = 0; i < n; ++i) {
        if (!key_equal(keys[i], expected[i])) {
            std::cerr << "FAIL W=" << W << " n=" << n << " dist=" << dist_name(dist)
                      << " top_byte=" << top_byte << " first mismatch at " << i << "\n";
            return false;
        }
    }
    return true;
}

template <std::size_t W>
int run_suite(std::mt19937_64& rng)
{
    const std::vector<std::size_t> sizes = {0, 1, 2, 31, 32, 33, 383, 384, 385, 1000, 100000, 1000000};
    const std::array<Dist, 5> dists = {Dist::Random, Dist::AllEqual, Dist::HighBytesZero,
                                       Dist::FewDistinct, Dist::Lexicographic62Bits};
    int failures = 0;
    for (std::size_t n : sizes) {
        for (Dist d : dists) {
            const int full_top = static_cast<int>(8 * W) - 1;
            failures += !check_one<W>(n, d, full_top, rng);
            // HighBytesZero keys are zero above byte 2 of every word only for
            // W = 1, so a tighter top_byte is valid there alone.
            if (W == 1 && d == Dist::HighBytesZero) failures += !check_one<W>(n, d, 2, rng);
        }
    }
    return failures;
}


// sort_u64_low_bits: keys share every bit at or above `bits` (one bin of the
// sorted table), the low bits are random, few-distinct or all equal.
int run_low_bits_suite(std::mt19937_64& rng)
{
    const std::vector<std::size_t> sizes = {0, 1, 2, 47, 48, 49, 95, 96, 97, 300, 1000,
                                            17000, 70000, 300000};
    const std::vector<int> bit_counts = {1, 6, 8, 9, 20, 50, 56, 62};
    std::vector<uint32_t> hist;
    int failures = 0;
    for (std::size_t n : sizes) {
        for (int bits : bit_counts) {
            for (int kind = 0; kind < 3; ++kind) {
                const uint64_t low  = bits >= 64 ? ~uint64_t(0) : (uint64_t(1) << bits) - 1;
                const uint64_t high = rng() & ~low;
                std::vector<uint64_t> pool(kind == 1 ? 7 : 1);
                for (auto& x : pool) x = rng() & low;
                std::vector<uint64_t> keys(n), tmp(n);
                for (auto& x : keys)
                    x = high | (kind == 0 ? (rng() & low) : pool[rng() % pool.size()]);
                std::vector<uint64_t> ref = keys;
                std::sort(ref.begin(), ref.end());
                tuna::sort_u64_low_bits(keys.data(), tmp.data(), n, bits, hist);
                if (keys != ref) {
                    std::cerr << "FAIL sort_u64_low_bits n=" << n << " bits=" << bits
                              << " kind=" << kind << "\n";
                    ++failures;
                }
            }
        }
    }
    return failures;
}

int parse_seed(int argc, char** argv)
{
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--seed") return std::atoi(argv[i + 1]);
    }
    return 42;
}

} // namespace

int main(int argc, char** argv)
{
    std::mt19937_64 rng(static_cast<uint64_t>(parse_seed(argc, argv)));
    int failures = 0;
    failures += run_suite<1>(rng);
    failures += run_suite<2>(rng);
    failures += run_suite<4>(rng);
    failures += run_low_bits_suite(rng);
    if (failures) {
        std::cerr << failures << " case(s) failed\n";
        return 1;
    }
    std::cout << "msd_radix_sort: all cases passed\n";
    return 0;
}
