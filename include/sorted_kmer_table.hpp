#pragma once
// Sorted_Kmer_Table — phase-2 counting by sorting, the way KMC counts a bin.
//
// It exposes the subset of the Dense_Kmer_Hash_Table interface that
// src/count.hpp uses, so the counting loop (count_partition) and the output
// drains (TSV, KFF, callback) run unchanged on either table. What differs:
//
//   upsert()    appends the k-mer to a flat array instead of looking it up.
//   finalize()  sorts the array (MSD radix, include/msd_radix_sort.hpp) and
//               collapses runs of equal k-mers into (k-mer, count).
//   for_each()  walks the collapsed result, in lexicographic order.
//
// Why it can win: a hash table larger than the cache pays one cache miss per
// k-mer occurrence, and unordered_dense offers no way to prefetch it (see
// dense_kmer_table.hpp). The sort touches memory sequentially, a few passes
// over the data. Why it can lose: it stores every occurrence, not every
// distinct k-mer, so on redundant input it holds and sorts many copies of the
// same key. The harness decides per partition which table to use.
//
// Memory: two arrays of one Kmer<k> per occurrence (keys and the radix
// scratch, i.e. 16 bytes per occurrence for k <= 32) plus one uint32_t per
// distinct k-mer. The arrays live in a SortScratch owned by the worker thread
// and are reused from one partition to the next, so the allocation and page
// faults are paid once per thread, not once per partition.
//
// Counts are uint32_t and wrap exactly as the hash table's `v + 1` does, so
// the two paths give byte-identical output. (The wrap past 2^32 - 1 is a
// pre-existing limitation of the hash path, kept here on purpose.)

#include "kache-hash/Kmer.hpp"
#include "kache-hash/Streaming_Kmer_Hash_Table.hpp"   // ResizeEvent, Kmer_Window
#include "msd_radix_sort.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace tuna {

template <uint16_t k>
struct SortScratch
{
    std::vector<kache_hash::Kmer<k>> keys;
    std::vector<kache_hash::Kmer<k>> tmp;
    std::vector<uint32_t>            counts;
};

template <uint16_t k, bool mt_, typename T_ = uint32_t, uint16_t l = 19, bool canonical_ = true>
class Sorted_Kmer_Table
{
    static_assert(!mt_, "Sorted_Kmer_Table is single-threaded; one table per partition.");

public:
    using key_t = kache_hash::Kmer<k>;
    using val_t = T_;
    struct Token {};
    static constexpr std::size_t OV_HIST_BITS_PUBLIC = 8;

    static constexpr std::size_t WORDS = (k + 31) / 32;
    static_assert(sizeof(key_t) == WORDS * sizeof(uint64_t),
                  "Kmer<k> must be a plain array of 64-bit words to be radix sorted");

    // Highest byte that can be non-zero in a k-mer: the last word holds
    // r = k - 32 (WORDS - 1) bases, i.e. 2r bits.
    static constexpr int TOP_BYTE =
        8 * static_cast<int>(WORDS - 1) +
        static_cast<int>((2 * (k - 32 * (WORDS - 1)) + 7) / 8) - 1;

private:
    SortScratch<k>& s_;
    std::size_t     n_unique_ = 0;
    bool            finalized_ = false;

public:
    // `expected_occurrences` sizes the key array the first time a scratch is
    // used; later partitions reuse whatever capacity is already there.
    Sorted_Kmer_Table(SortScratch<k>& scratch, std::size_t expected_occurrences)
        : s_(scratch)
    {
        s_.keys.clear();
        s_.counts.clear();
        if (s_.keys.capacity() < expected_occurrences) s_.keys.reserve(expected_occurrences);
    }

    Sorted_Kmer_Table(const Sorted_Kmer_Table&) = delete;
    Sorted_Kmer_Table& operator=(const Sorted_Kmer_Table&) = delete;

    // Same signature as Dense_Kmer_Hash_Table::upsert. The harness only sends
    // val = 1 here (the sort path does not replay aggregated superkmers), but
    // a larger multiplicity is still counted correctly, by repetition.
    template <typename F, typename V>
    val_t upsert(const kache_hash::Kmer_Window<k, l>& w, const F&, const V& val, const Token&)
    {
        const auto& vtx = w.vertex();
        const key_t key = canonical_ ? vtx.canonical() : vtx.kmer();
        for (V i = 0; i < val; ++i) s_.keys.push_back(key);
        return val_t(0);
    }

    void prefetch(const kache_hash::Kmer_Window<k, l>&) const noexcept {}
    void prefetch_packed(const uint8_t*, uint16_t) const noexcept {}

    // Sort and collapse. Must be called once, after the last upsert and before
    // size() or for_each(). Unique keys end up in keys[0, n_unique), their
    // counts in counts[0, n_unique).
    void finalize()
    {
        if (finalized_) return;
        finalized_ = true;

        auto& keys = s_.keys;
        const std::size_t n = keys.size();
        if (n == 0) { n_unique_ = 0; return; }

        if (s_.tmp.size() < n) s_.tmp.resize(n);
        msd_radix_sort<key_t, WORDS>(keys.data(), s_.tmp.data(), n, TOP_BYTE);

        auto& counts = s_.counts;
        counts.clear();
        std::size_t u = 0;
        uint32_t run = 1;
        for (std::size_t i = 1; i < n; ++i) {
            if (keys[i] == keys[u]) {
                ++run;               // wraps like the hash table's `v + 1`
            } else {
                counts.push_back(run);
                keys[++u] = keys[i];
                run = 1;
            }
        }
        counts.push_back(run);
        n_unique_ = u + 1;
    }

    template <typename F>
    void for_each(F&& f) const
    {
        for (std::size_t i = 0; i < n_unique_; ++i)
            f(std::pair<key_t, val_t>(s_.keys[i], static_cast<val_t>(s_.counts[i])));
    }

    std::size_t size() const { return n_unique_; }

    // Reported in the debug stats in place of the hash table's figures.
    std::size_t capacity() const { return s_.keys.capacity(); }
    std::size_t initial_capacity() const { return s_.keys.capacity(); }
    std::size_t bucket_count() const { return 0; }

    uint64_t overflow_insert_count() const { return 0; }
    std::vector<kache_hash::ResizeEvent> resize_log() const { return {}; }
    std::vector<std::pair<uint32_t, uint64_t>> overflow_top_minimizers(std::size_t) const { return {}; }
};

} // namespace tuna
