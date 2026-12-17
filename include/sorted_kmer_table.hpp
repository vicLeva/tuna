#pragma once
// Sorted_Kmer_Table — phase-2 counting by sorting, the way KMC counts a bin.
//
// It exposes the subset of the Dense_Kmer_Hash_Table interface that
// src/count.hpp uses, so the counting loop (count_partition) and the output
// drains (TSV, KFF, callback) run unchanged on either table. What differs:
//
//   upsert()    appends the k-mer to one of 64 bins (by its top bits) instead
//               of looking it up.
//   finalize()  sorts each bin (MSD radix, include/msd_radix_sort.hpp) and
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
// Memory: one Kmer<k> per occurrence, spread over 64 bins by the top bits
// (8 bytes per occurrence for k <= 32, plus vector slack), a radix scratch the
// size of the largest bin, and one uint32_t per distinct k-mer. The arrays live
// in a SortScratch owned by the worker thread and are reused from one
// partition to the next, so the allocation and page faults are paid once per
// thread, not once per partition.
//
// Counts are uint32_t and wrap exactly as the hash table's `v + 1` does, so
// the two paths give byte-identical output. (The wrap past 2^32 - 1 is a
// pre-existing limitation of the hash path, kept here on purpose.)

#include "kache-hash/Kmer.hpp"
#include "kache-hash/Streaming_Kmer_Hash_Table.hpp"   // ResizeEvent, Kmer_Window
#include "msd_radix_sort.hpp"
#include "p2_profile.hpp"

#include <cstddef>
#include <cstdint>
#include <array>
#include <utility>
#include <vector>

namespace tuna {

// Keys are binned by their most significant bits as they arrive (BIN_BITS of
// the top word, so 64 bins for k <= 32 and 2k >= 6), which does the first
// radix level during the fill for free; each bin is then sorted on its own,
// small enough to stay in cache. After finalize(), bin b holds its distinct
// keys in [0, ucount[b]) and their counts sit in counts[ustart[b], ...).
template <uint16_t k>
struct SortScratch
{
    static constexpr std::size_t WORDS    = (k + 31) / 32;
    static constexpr int         TOP_BITS = 2 * (k - 32 * (static_cast<int>(WORDS) - 1));
    static constexpr int         BIN_BITS = TOP_BITS < 6 ? TOP_BITS : 6;
    static constexpr int         BIN_SHIFT = TOP_BITS - BIN_BITS;
    static constexpr std::size_t NBINS    = std::size_t(1) << BIN_BITS;

    std::array<std::vector<kache_hash::Kmer<k>>, NBINS> bins;
    std::vector<kache_hash::Kmer<k>>                    tmp;
    std::vector<uint32_t>                               counts;
    std::vector<uint32_t>                               hist;   // sort_u64_low_bits scratch
    std::array<std::size_t, NBINS>                      ucount{};
    std::array<std::size_t, NBINS>                      ustart{};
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
    using scratch_t = SortScratch<k>;
    scratch_t&      s_;
    std::size_t     n_unique_ = 0;
    bool            finalized_ = false;

public:
    // `expected_occurrences` sizes the key array the first time a scratch is
    // used; later partitions reuse whatever capacity is already there.
    Sorted_Kmer_Table(SortScratch<k>& scratch, std::size_t expected_occurrences)
        : s_(scratch)
    {
        const std::size_t per_bin = expected_occurrences / scratch_t::NBINS
                                  + expected_occurrences / scratch_t::NBINS / 4;
        for (auto& b : s_.bins) {
            b.clear();
            if (b.capacity() < per_bin) b.reserve(per_bin);
        }
        s_.counts.clear();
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
        auto& bin = s_.bins[bin_of(key)];
        for (V i = 0; i < val; ++i) bin.push_back(key);
        return val_t(0);
    }

    // Fast path used by count_partition_sorted.
    void append(const key_t& key) { s_.bins[bin_of(key)].push_back(key); }

    static std::size_t bin_of(const key_t& key) noexcept
    {
        if constexpr (scratch_t::BIN_BITS == 0) return 0;
        else return static_cast<std::size_t>(
            reinterpret_cast<const uint64_t*>(&key)[WORDS - 1] >> scratch_t::BIN_SHIFT)
            & (scratch_t::NBINS - 1);
    }

    // Highest byte that still varies inside one bin: the byte holding bit
    // BIN_SHIFT - 1 of the top word (its higher bits are equal within a bin,
    // which the sort accepts), or the top byte of the word below.
    static constexpr int BIN_TOP_BYTE =
        scratch_t::BIN_SHIFT > 0 ? 8 * static_cast<int>(WORDS - 1) + (scratch_t::BIN_SHIFT - 1) / 8
                                 : 8 * static_cast<int>(WORDS - 1) - 1;

    void prefetch(const kache_hash::Kmer_Window<k, l>&) const noexcept {}
    void prefetch_packed(const uint8_t*, uint16_t) const noexcept {}

    // Sort and collapse. Must be called once, after the last upsert and before
    // size() or for_each(). Unique keys end up in keys[0, n_unique), their
    // counts in counts[0, n_unique).
    void finalize()
    {
        if (finalized_) return;
        finalized_ = true;

        auto& prof = p2_profile();
        uint64_t t_sort = 0, t_coll = 0;
        std::size_t n = 0, max_bin = 0;
        for (const auto& b : s_.bins) { n += b.size(); max_bin = std::max(max_bin, b.size()); }
        if (s_.tmp.size() < max_bin) s_.tmp.resize(max_bin);

        auto& counts = s_.counts;
        counts.clear();
        std::size_t u_total = 0;
        for (std::size_t bi = 0; bi < scratch_t::NBINS; ++bi) {
            auto& keys = s_.bins[bi];
            const std::size_t m = keys.size();
            s_.ustart[bi] = u_total;
            if (m == 0) { s_.ucount[bi] = 0; continue; }
            const uint64_t t0 = prof.on ? P2Profile::now() : 0;
            if constexpr (WORDS == 1)
                sort_u64_low_bits(reinterpret_cast<uint64_t*>(keys.data()),
                                  reinterpret_cast<uint64_t*>(s_.tmp.data()), m,
                                  scratch_t::BIN_SHIFT, s_.hist);
            else
                msd_radix_sort<key_t, WORDS>(keys.data(), s_.tmp.data(), m, BIN_TOP_BYTE);
            const uint64_t t1 = prof.on ? P2Profile::now() : 0;
            std::size_t u = 0;
            uint32_t run = 1;
            for (std::size_t i = 1; i < m; ++i) {
                if (keys[i] == keys[u]) {
                    ++run;               // wraps like the hash table's `v + 1`
                } else {
                    counts.push_back(run);
                    keys[++u] = keys[i];
                    run = 1;
                }
            }
            counts.push_back(run);
            s_.ucount[bi] = u + 1;
            u_total += u + 1;
            if (prof.on) { t_sort += t1 - t0; t_coll += P2Profile::now() - t1; }
        }
        n_unique_ = u_total;
        if (prof.on) {
            prof.sort_radix.fetch_add(t_sort, std::memory_order_relaxed);
            prof.sort_collapse.fetch_add(t_coll, std::memory_order_relaxed);
            prof.sort_occ.fetch_add(n, std::memory_order_relaxed);
            prof.sort_uniq.fetch_add(n_unique_, std::memory_order_relaxed);
            P2Profile::max_into(prof.sort_max_occ, n);
            std::size_t cap = s_.tmp.capacity();
            for (const auto& b : s_.bins) cap += b.capacity();
            P2Profile::max_into(prof.max_scratch_bytes,
                cap * sizeof(key_t) + s_.counts.capacity() * sizeof(uint32_t));
        }
    }

    template <typename F>
    void for_each(F&& f) const
    {
        for (std::size_t bi = 0; bi < scratch_t::NBINS; ++bi) {
            const auto& keys = s_.bins[bi];
            const uint32_t* c = s_.counts.data() + s_.ustart[bi];
            for (std::size_t i = 0; i < s_.ucount[bi]; ++i)
                f(std::pair<key_t, val_t>(keys[i], static_cast<val_t>(c[i])));
        }
    }

    std::size_t size() const { return n_unique_; }

    // Reported in the debug stats in place of the hash table's figures.
    std::size_t capacity() const
    {
        std::size_t c = 0;
        for (const auto& b : s_.bins) c += b.capacity();
        return c;
    }
    std::size_t initial_capacity() const { return capacity(); }
    std::size_t bucket_count() const { return 0; }

    uint64_t overflow_insert_count() const { return 0; }
    std::vector<kache_hash::ResizeEvent> resize_log() const { return {}; }
    std::vector<std::pair<uint32_t, uint64_t>> overflow_top_minimizers(std::size_t) const { return {}; }
};

} // namespace tuna
