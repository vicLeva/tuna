#pragma once
// msd_radix_sort — most-significant-digit radix sort for fixed-width keys
// made of 64-bit words, one byte per pass, with a second buffer.
//
// This follows the scheme KMC 3 uses for its bins (kmc_core/kb_sorter.h and
// raduls_impl.h, v3.2.4): one byte per pass from the most significant byte
// down, 256 buckets, a scatter into a second buffer of the same size, the
// roles of the two buffers swapping at each level, and a comparison sort below
// a small-bucket threshold. It leaves out what makes RADULS fast in practice
// (write-combining buffers, SIMD copies, sorting one bin with several threads):
// tuna already runs one partition per thread, and this is the reference
// version to measure against before tuning anything.
//
// Key layout
// ----------
// A key is `W` uint64_t words. Word W-1 is the most significant and, within a
// word, the usual integer order applies. This is exactly the layout of
// kache_hash::Kmer<k> (kmer_data[0] holds the suffix, kmer_data[W-1] the
// prefix), so sorting k-mers with this order sorts them lexicographically
// under A<C<G<T.
//
// On a little-endian machine, byte `b` of the key (0 = least significant) is
// byte b of the in-memory representation, which is what digit() reads.
//
// `top_byte` lets the caller skip bytes that are zero in every key, such as
// the unused high bits of the last word when k is not a multiple of 32. The
// sort is still correct with top_byte = 8*W-1; it only spends a histogram pass
// per constant byte (no scatter: a level whose bytes are all equal is skipped
// without moving data).

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace tuna {

static_assert(std::endian::native == std::endian::little,
              "msd_radix_sort reads key bytes in memory order and assumes little-endian");

namespace msd_detail {

// Below this many keys a bucket is finished by comparison sort.
inline constexpr std::size_t INSERTION_THRESHOLD = 48;
inline constexpr std::size_t SMALL_SORT_THRESHOLD = 96;

template <typename Key>
inline uint8_t digit(const Key& key, int byte) noexcept
{
    return reinterpret_cast<const uint8_t*>(&key)[byte];
}

// Compare the bytes [0, byte] of two keys, most significant first. Higher
// bytes are already known to be equal when this is called.
template <typename Key, std::size_t W>
inline bool less_up_to(const Key& a, const Key& b, int byte) noexcept
{
    const auto* wa = reinterpret_cast<const uint64_t*>(&a);
    const auto* wb = reinterpret_cast<const uint64_t*>(&b);
    for (int w = byte / 8; w >= 0; --w) {
        if (wa[w] != wb[w]) return wa[w] < wb[w];
    }
    return false;
}

template <typename Key, std::size_t W>
void small_sort(Key* a, std::size_t n, int byte)
{
    if (n < 2) return;
    if (n <= INSERTION_THRESHOLD) {
        for (std::size_t i = 1; i < n; ++i) {
            Key v = a[i];
            std::size_t j = i;
            while (j > 0 && less_up_to<Key, W>(v, a[j - 1], byte)) {
                a[j] = a[j - 1];
                --j;
            }
            a[j] = v;
        }
        return;
    }
    std::sort(a, a + n, [byte](const Key& x, const Key& y) {
        return less_up_to<Key, W>(x, y, byte);
    });
}

// Sort the n keys that currently sit in `in_a ? a : t` on bytes [0, byte],
// leaving the result in `a`. `a` and `t` are the same slice of the two buffers.
template <typename Key, std::size_t W>
void sort_level(Key* a, Key* t, std::size_t n, int byte, bool in_a)
{
    Key* src = in_a ? a : t;

    for (;;) {
        if (n <= SMALL_SORT_THRESHOLD || byte < 0) {
            if (byte >= 0) small_sort<Key, W>(src, n, byte);
            if (!in_a) std::memcpy(a, src, n * sizeof(Key));
            return;
        }

        std::array<std::size_t, 256> count{};
        for (std::size_t i = 0; i < n; ++i) ++count[digit(src[i], byte)];

        // All keys share this byte: go one byte down without moving anything.
        if (count[digit(src[0], byte)] == n) {
            --byte;
            continue;
        }

        Key* dst = in_a ? t : a;
        std::array<std::size_t, 256> start{};
        std::size_t acc = 0;
        for (std::size_t d = 0; d < 256; ++d) { start[d] = acc; acc += count[d]; }

        std::array<std::size_t, 256> pos = start;
        for (std::size_t i = 0; i < n; ++i) {
            const uint8_t d = digit(src[i], byte);
            dst[pos[d]++] = src[i];
        }

        for (std::size_t d = 0; d < 256; ++d) {
            if (count[d] == 0) continue;
            sort_level<Key, W>(a + start[d], t + start[d], count[d], byte - 1, !in_a);
        }
        return;
    }
}

} // namespace msd_detail

// Sort `keys[0, n)` in place, using `tmp[0, n)` as scratch.
// Key must be trivially copyable and exactly W uint64_t words.
template <typename Key, std::size_t W = sizeof(Key) / sizeof(uint64_t)>
void msd_radix_sort(Key* keys, Key* tmp, std::size_t n,
                    int top_byte = static_cast<int>(8 * W) - 1)
{
    static_assert(std::is_trivially_copyable_v<Key>);
    static_assert(sizeof(Key) == W * sizeof(uint64_t),
                  "Key must be a plain array of 64-bit words");
    if (n < 2) return;
    msd_detail::sort_level<Key, W>(keys, tmp, n, top_byte, true);
}


// Sort 64-bit keys whose bits at or above `bits` are all equal (one bin of
// Sorted_Kmer_Table for k <= 32): one radix pass on the top B bits of the
// varying range, B sized so that buckets hold a handful of keys (about
// n / 8 buckets, 2^8 to 2^16), then insertion sort per bucket, or the byte
// MSD above for a bucket that came out large. On bins of 10^4 to 10^5 keys
// that fit in L2 this is about twice as fast as the byte MSD alone, whose
// leaves were comparison sorts of ~100 keys. `hist` is caller-owned scratch.
inline void sort_u64_low_bits(uint64_t* a, uint64_t* t, std::size_t n, int bits,
                              std::vector<uint32_t>& hist)
{
    using namespace msd_detail;
    if (n < 2 || bits <= 0) return;
    if (n <= SMALL_SORT_THRESHOLD || bits <= 8) {
        msd_detail::sort_level<uint64_t, 1>(a, t, n, (bits - 1) / 8, true);
        return;
    }
    int B = static_cast<int>(std::bit_width(n)) - 3;
    B = std::clamp(B, 8, std::min(16, bits));
    const int      sh   = bits - B;
    const uint32_t R    = uint32_t(1) << B;
    const uint64_t mask = R - 1;
    hist.assign(2 * std::size_t(R) + 1, 0);
    uint32_t* c = hist.data();          // c[0, R]: bucket starts after the prefix sum
    uint32_t* p = hist.data() + R + 1;  // p[0, R): write cursors
    for (std::size_t i = 0; i < n; ++i) ++c[((a[i] >> sh) & mask) + 1];
    for (uint32_t r = 0; r < R; ++r) c[r + 1] += c[r];
    std::memcpy(p, c, R * sizeof(uint32_t));
    for (std::size_t i = 0; i < n; ++i) {
        const uint64_t x = a[i];
        t[p[(x >> sh) & mask]++] = x;
    }
    for (uint32_t r = 0; r < R; ++r) {
        const std::size_t lo = c[r], m = c[r + 1] - lo;
        if (m == 0) continue;
        std::memcpy(a + lo, t + lo, m * sizeof(uint64_t));
        if (m < 2 || sh == 0) continue;
        if (m <= INSERTION_THRESHOLD) {
            uint64_t* d = a + lo;
            for (std::size_t i = 1; i < m; ++i) {
                const uint64_t v = d[i];
                std::size_t j = i;
                while (j > 0 && d[j - 1] > v) { d[j] = d[j - 1]; --j; }
                d[j] = v;
            }
        } else {
            msd_detail::sort_level<uint64_t, 1>(a + lo, t + lo, m, (sh - 1) / 8, true);
        }
    }
}

} // namespace tuna
