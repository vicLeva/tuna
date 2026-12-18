#pragma once

// Phase 2+3 — partition files → counted k-mers → output.
//
// Three independently modifiable bricks:
//
//   count_partition<k,m>   — read one partition, fill a hash table.
//   drain one table        — write_counts (TSV), KffBatchWriter (KFF),
//                            write_counts_callback (user callback), or
//                            count_filtered (count only, no output).
//   count_and_write<k,m>   — parallel harness (threading / scheduling), with
//     count_and_write_mem    one variant reading partition files and one
//                            reading in-memory buffers.
//
// There is one harness per source, not one per output. Picking an output mode
// changes only which drain runs at the end of a partition, so every caller,
// CLI or library, gets the same counting: the same deduplication decision, the
// same table sizing, the same statistics. count_and_callback* are thin
// wrappers that select the callback drain. They used to be separate copies of
// the harness and drifted out of step, silently skipping the deduplication the
// write path performed, which cost roughly a factor of two on redundant input.

#include "Config.hpp"
#include "kff_output.hpp"
#include "superkmer_io.hpp"

#include <array>
#include <fstream>
#include <string>
#include <mutex>
#include <thread>
#include <atomic>
#include <utility>
#include <algorithm>
#include <iomanip>
#include <sstream>
#include <limits>
#include <cassert>
#include <type_traits>
#include <unordered_map>
#include <vector>
#include <exception>
#include <stdexcept>
#include <charconv>
#include <cstring>
#include <string_view>
#include <filesystem>
#include <unistd.h>

#include <ankerl/unordered_dense.h>
#include "xxHash/xxhash.h"
#include "kache-hash/Streaming_Kmer_Hash_Table.hpp"
#include "dense_kmer_table.hpp"
#include "sorted_kmer_table.hpp"

// Phase-2 counting table. kache-hash's quotienting table is still included for
// Kmer, Kmer_Window and ResizeEvent, but no longer counts: measurements across
// the paper suite put unordered_dense ahead on every dataset (1.3-1.7x on
// phase 2), at equal peak memory. The quotienting version lives on
// feat/kmer-routing if it is ever needed again.
template <uint16_t k_, bool mt_, typename T_, uint16_t l_, bool canonical_>
using phase2_table_t = tuna::Dense_Kmer_Hash_Table<k_, mt_, T_, l_, canonical_>;


// Returns the smallest power of two >= v (returns 1 for v == 0).
inline size_t next_pow2(size_t v) noexcept {
    size_t p = 1;
    while (p < v) p <<= 1;
    return p;
}

// Number of ELEMENTS to reserve for one partition's counting table.
//
// `cal` is the unique-k-mer count of the first partition to finish, reused to
// size every partition after it. Until that lands, the only estimate available
// is the occurrence count per partition, which bounds unique from above.
//
// This is an element count, not a capacity. unordered_dense::reserve() takes a
// number of elements and derives the bucket array itself: it divides by its
// own 0.8 max load factor and rounds up to a power of two. Inflating the
// figure here as well - the /0.75 headroom and the next_pow2 the kache-hash
// quotienting table needed, neither of which unordered_dense wants - compounds
// with that rounding and left tables sitting at load 0.10-0.20 against a 0.8
// target, i.e. 3-8x more buckets than elements to put in them.
//
// Sizing to the estimate alone lands near 0.5, which is what a power-of-two
// bucket array at 0.8 max load gives on average. Partitions heavier than `cal`
// will outgrow it and rehash; that is amortised doubling, and debug_table_stats
// records init_cap alongside table_cap so the frequency is measurable rather
// than guessed at.
inline size_t partition_init_size(uint64_t cal, uint64_t total_kmers, size_t n_parts) noexcept {
    const size_t est = (cal > 0)
        ? static_cast<size_t>(cal)
        : (total_kmers > 0 ? static_cast<size_t>(total_kmers / n_parts)
                           : size_t(1u << 27) / n_parts);
    return std::clamp(est, size_t(1u << 12), size_t(1u << 22));
}


// ─── Phase-2 mode policy ──────────────────────────────────────────────────────
//
// Decides, partition by partition, whether to count with the hash table or by
// sorting (Config::phase2_mode). Shared by both harnesses so they cannot drift.
//
// Auto decides for each partition on its own. The number of distinct k-mers
// varies little from one partition to the next (minimizers spread distinct
// content evenly), while the number of occurrences does: a few partitions
// gather repeats and are many times larger and more redundant than the rest.
// So the policy estimates a partition's ratio occurrences / distinct k-mers as
//
//     estimated occurrences (its share of the partition bytes x total k-mers)
//     / mean distinct k-mers per partition counted so far,
//
// and sorts it when that is below cfg.sort_max_ratio and its sort buffers
// (32 bytes per occurrence for k <= 32) fit this thread's share of the RAM
// budget. Partitions that start before any partition has finished use the
// hash table.

class Phase2Policy
{
public:
    Phase2Policy(Phase2Mode mode, double max_ratio, uint64_t total_kmers,
                 uint64_t total_bytes, uint64_t max_sort_occ) noexcept
        : mode_(mode), max_ratio_(max_ratio), total_kmers_(total_kmers),
          total_bytes_(total_bytes), max_sort_occ_(max_sort_occ) {}

    // `bytes` is the size of the partition's super-k-mer data.
    bool use_sort(uint64_t bytes) noexcept
    {
        switch (mode_) {
            case Phase2Mode::Hash: return false;
            case Phase2Mode::Sort: return true;
            case Phase2Mode::Auto: break;
        }
        const uint64_t n = n_done_.load(std::memory_order_acquire);
        if (n == 0 || total_bytes_ == 0) { n_nocal_.fetch_add(1, std::memory_order_relaxed); return false; }
        const double mean_unique =
            static_cast<double>(sum_unique_.load(std::memory_order_relaxed)) / static_cast<double>(n);
        const double est_occ =
            static_cast<double>(total_kmers_) * static_cast<double>(bytes) / static_cast<double>(total_bytes_);
        if (est_occ > static_cast<double>(max_sort_occ_)) { n_big_.fetch_add(1, std::memory_order_relaxed); return false; }
        if (!(est_occ < max_ratio_ * mean_unique))         { n_red_.fetch_add(1, std::memory_order_relaxed); return false; }
        return true;
    }

    // Called after every counted partition, whichever table it used.
    void record_partition(uint64_t occurrences, uint64_t unique) noexcept
    {
        if (mode_ != Phase2Mode::Auto || unique == 0) return;
        sum_occ_.fetch_add(occurrences, std::memory_order_relaxed);
        sum_unique_.fetch_add(unique, std::memory_order_relaxed);
        n_done_.fetch_add(1, std::memory_order_release);
    }

    void count(bool sorted) noexcept
    {
        (sorted ? n_sort_ : n_hash_).fetch_add(1, std::memory_order_relaxed);
    }

    // Machine-readable "key: value" lines, written like the run statistics
    // (phase1:, unique_kmers: ...) whatever -hp says, so a benchmark log
    // records which table each run used and, under auto, why. Nothing is
    // written for the hash mode, which makes no choice.
    void report() const
    {
        if (mode_ == Phase2Mode::Hash) return;
        const uint64_t n_hash = n_hash_.load();
        const uint64_t n_sort = n_sort_.load();
        std::ostringstream os;
        os << "p2_mode: " << (mode_ == Phase2Mode::Sort ? "sort" : "auto") << "\n"
           << "p2_hash_partitions: " << n_hash << "\n"
           << "p2_sort_partitions: " << n_sort << "\n";
        if (mode_ == Phase2Mode::Auto) {
            const uint64_t n = n_done_.load();
            os << "p2_threshold: " << max_ratio_ << "\n"
               << "p2_max_sort_occurrences: " << max_sort_occ_ << "\n"
               << "p2_hash_uncalibrated: " << n_nocal_.load() << "\n"
               << "p2_hash_too_big: " << n_big_.load() << "\n"
               << "p2_hash_redundant: " << n_red_.load() << "\n";
            if (n > 0)
                os << "p2_mean_ratio: " << std::fixed << std::setprecision(3)
                   << static_cast<double>(sum_occ_.load()) / static_cast<double>(sum_unique_.load())
                   << std::defaultfloat << "\n";
            os << "p2_choice: per partition\n"
               << "p2_reason: a partition is sorted when its estimated occurrences per"
                  " distinct k-mer are below the threshold (-p2r) and its sort buffers fit"
                  " the thread's RAM share; otherwise, or before any partition finished,"
                  " it is counted by hash\n";
        }
        std::cerr << os.str();
    }

private:
    Phase2Mode            mode_;
    double                max_ratio_;
    uint64_t              total_kmers_;
    uint64_t              total_bytes_;
    uint64_t              max_sort_occ_;
    std::atomic<uint64_t> n_done_{0};
    std::atomic<uint64_t> sum_occ_{0};
    std::atomic<uint64_t> sum_unique_{0};
    std::atomic<uint64_t> n_hash_{0};
    std::atomic<uint64_t> n_sort_{0};
    std::atomic<uint64_t> n_nocal_{0};
    std::atomic<uint64_t> n_big_{0};
    std::atomic<uint64_t> n_red_{0};
};

// Largest partition, in k-mer occurrences, that auto may sort: its two sort
// arrays (2 x sizeof(Kmer<k>) per occurrence) must fit half of one thread's
// share of the RAM budget (-ram, or the physical memory when unset).
template <uint16_t k>
inline uint64_t max_sort_occurrences(const Config& cfg, size_t n_threads) noexcept
{
    uint64_t ram = cfg.ram_budget_bytes;
    if (ram == 0) {
        const long pages = sysconf(_SC_PHYS_PAGES), psz = sysconf(_SC_PAGESIZE);
        ram = (pages > 0 && psz > 0) ? static_cast<uint64_t>(pages) * static_cast<uint64_t>(psz)
                                     : (uint64_t(8) << 30);
    }
    const uint64_t per_thread = ram / 2 / std::max<size_t>(1, n_threads);
    return per_thread / (2 * sizeof(kache_hash::Kmer<k>));
}

// Expected number of k-mer occurrences in one partition, used only to size
// the sort buffer the first time a worker uses it.
inline size_t partition_expected_occurrences(uint64_t total_kmers, size_t n_parts) noexcept
{
    if (n_parts == 0 || total_kmers == 0) return size_t(1) << 16;
    return static_cast<size_t>(total_kmers / n_parts + total_kmers / n_parts / 8);
}


// ─── Debug stats ──────────────────────────────────────────────────────────────
// Populated by count_partition when dbg != nullptr (-dbg flag).
// coverage_hist is aggregated globally and written to debug_min_coverage.csv.

struct PartitionDebugInfo {
    uint64_t init_sz     = 0;   // initial hash table capacity (slots) at construction
    uint64_t n_inserted  = 0;   // total k-mer insertions (with multiplicity)
    uint64_t n_unique    = 0;   // unique k-mers stored (table.size() after counting)
    uint64_t n_overflow  = 0;   // insertions that went to overflow table
    uint64_t table_cap   = 0;   // final flat-table capacity (k-mer slots, after any resizes)
    uint64_t init_cap    = 0;   // capacity right after construction, before any insert
    uint64_t n_buckets   = 0;   // table_cap / B

    // Resize events recorded during count_partition for this partition.
    std::vector<kache_hash::ResizeEvent> resize_log;

    // coverage → count_of_minimizers_with_that_coverage
    // Only populated for superkmers with min_pos != 0xFFFF.
    std::unordered_map<uint32_t, uint64_t> coverage_hist;
};


// Tables that take whole k-mers through add(kmer, delta) (Dense_Kmer_Hash_Table).
template <typename Table, typename = void>
struct takes_kmers : std::false_type {};
template <typename Table>
struct takes_kmers<Table, std::void_t<decltype(Table::takes_kmers)>>
    : std::bool_constant<Table::takes_kmers> {};

// Adds every k-mer of one packed superkmer to a takes_kmers table, each with
// count `multiplicity`. Rolls a Directed_Vertex only, like the sort path: the
// rolling hash and minimizer a Kmer_Window keeps are not needed to count.
template <uint16_t k, bool canonical_, typename Table>
inline uint64_t add_packed_superkmer(const uint8_t* packed, size_t len,
                                     uint32_t multiplicity, Table& table)
{
    if (len < k || multiplicity == 0) return 0;
    kache_hash::Directed_Vertex<k> v;
    v.from_packed_2bit_msb(packed);
    table.add(canonical_ ? v.canonical() : v.kmer(), multiplicity);
    const uint8_t* byte_ptr = packed + (k >> 2);
    int shift = static_cast<int>(6u - 2u * (k & 3u));
    for (size_t i = k; i < len; ++i) {
        const auto b = static_cast<kache_hash::DNA::Base>((*byte_ptr >> shift) & 3u);
        shift -= 2;
        if (shift < 0) { shift = 6; ++byte_ptr; }
        v.roll_forward(b);
        table.add(canonical_ ? v.canonical() : v.kmer(), multiplicity);
    }
    return static_cast<uint64_t>(multiplicity) * (len - k + 1);
}

// ─── Counting brick ───────────────────────────────────────────────────────────
//
// Drains a superkmer reader into the caller-provided hash table (mt_=false).
// Two windows alternate so the next superkmer is initialized and prefetched
// while the current one is still available to hide the bucket lookup latency.
//
// Returns the total number of k-mer insertions (with multiplicity).

// Sort-path counting brick: the sorted table needs only each k-mer (or its
// canonical form), not the rolling hash and minimizer hash that the generic
// brick maintains for the hash table, so this one rolls a Directed_Vertex and
// nothing else. No coverage histogram (-dbg) is collected on this path.
template <uint16_t k, uint16_t m, bool canonical_, typename Reader, typename Table>
uint64_t count_partition_sorted(Reader& reader, Table& table)
{
    uint64_t inserted = 0;
    kache_hash::Directed_Vertex<k> v;
    while (reader.next()) {
        const size_t len = reader.size();
        if (len < k) continue;
        const uint8_t* packed = reader.packed_data();
        v.from_packed_2bit_msb(packed);
        table.append(canonical_ ? v.canonical() : v.kmer());
        const uint8_t* byte_ptr = packed + (k >> 2);
        int shift = static_cast<int>(6u - 2u * (k & 3u));
        for (size_t i = k; i < len; ++i) {
            const auto b = static_cast<kache_hash::DNA::Base>((*byte_ptr >> shift) & 3u);
            shift -= 2;
            if (shift < 0) { shift = 6; ++byte_ptr; }
            v.roll_forward(b);
            table.append(canonical_ ? v.canonical() : v.kmer());
        }
        inserted += len - k + 1;
    }
    return inserted;
}

template <uint16_t k, uint16_t m, bool canonical_ = true, typename Reader = SuperkmerReader<k, m>,
          typename Table = phase2_table_t<k, false, uint32_t, m, canonical_>>
uint64_t count_partition(
    Reader&                 reader,
    Table&                  table,
    typename Table::Token&  token,
    PartitionDebugInfo* dbg = nullptr)
{
    using hdr_t = sk_hdr_t<k, m>;              // superkmer header type (local alias)
    static constexpr hdr_t NO_MIN = sk_no_min<k, m>;  // sentinel: no precomputed minimizer hash

    auto inc = [](uint32_t v) { return v + 1; };
    uint64_t inserted = 0;

    if constexpr (takes_kmers<Table>::value) {
        if (!dbg) {   // -dbg's per-minimizer histogram needs the window below
            while (reader.next())
                inserted += add_packed_superkmer<k, canonical_>(
                    reader.packed_data(), reader.size(), 1u, table);
            return inserted;
        }
    }

    // Per-minimizer k-mer count (only allocated when debug is requested).
    std::unordered_map<uint64_t, uint32_t> min_kmer_count;

    // ── Prime the pump ────────────────────────────────────────────────────────
    if (!reader.next()) return inserted;

    const uint8_t* cur_packed  = reader.packed_data();  // packed bases of current superkmer
    size_t         cur_len     = reader.size();
    hdr_t          cur_min_pos = reader.min_pos();       // minimizer position in current superkmer

    std::array<kache_hash::Kmer_Window<k, m>, 2> windows;
    auto* win = &windows[0];
    auto* next_win = &windows[1];
    if (cur_len >= k) {
        if (cur_min_pos != NO_MIN) {
            const uint64_t mh = win->init_packed_with_min(cur_packed, cur_min_pos);
            if (dbg) min_kmer_count[mh] += static_cast<uint32_t>(cur_len - k + 1);
        } else {
            win->init_packed_known_out(cur_packed);
        }
        table.prefetch(*win);
    }

    // ── Main loop ─────────────────────────────────────────────────────────────
    while (reader.next()) {
        const uint8_t* nxt_packed  = reader.packed_data();  // packed bases of next superkmer (prefetch target)
        const size_t   nxt_len     = reader.size();
        const hdr_t    nxt_min_pos = reader.min_pos();

        if (nxt_len >= k) {
            if (nxt_min_pos != NO_MIN) {
                const uint64_t mh = next_win->init_packed_with_min(nxt_packed, nxt_min_pos);
                if (dbg) min_kmer_count[mh] += static_cast<uint32_t>(nxt_len - k + 1);
            } else {
                next_win->init_packed_known_out(nxt_packed);
            }
            table.prefetch(*next_win);
        }

        // Process CURRENT superkmer.
        if (cur_len >= k) {
            table.upsert(*win, inc, uint32_t(1), token);
            ++inserted;

            // Unpack subsequent bases directly as DNA::Base (kache encoding).
            const uint8_t* byte_ptr = cur_packed + (k >> 2);
            int shift = static_cast<int>(6u - 2u * (k & 3u));
            for (size_t i = k; i < cur_len; ++i) {
                const auto b = static_cast<kache_hash::DNA::Base>((*byte_ptr >> shift) & 3u);
                shift -= 2;
                if (shift < 0) { shift = 6; ++byte_ptr; }
                win->advance_known_out(b);
                table.upsert(*win, inc, uint32_t(1), token);
                ++inserted;
            }
        }

        // Advance to the initialized and already-prefetched window.
        cur_packed  = nxt_packed;
        cur_len     = nxt_len;
        std::swap(win, next_win);
    }

    // ── Last superkmer ────────────────────────────────────────────────────────
    if (cur_len >= k) {
        table.upsert(*win, inc, uint32_t(1), token);
        ++inserted;
        const uint8_t* byte_ptr = cur_packed + (k >> 2);
        int shift = static_cast<int>(6u - 2u * (k & 3u));
        for (size_t i = k; i < cur_len; ++i) {
            const auto b = static_cast<kache_hash::DNA::Base>((*byte_ptr >> shift) & 3u);
            shift -= 2;
            if (shift < 0) { shift = 6; ++byte_ptr; }
            win->advance_known_out(b);
            table.upsert(*win, inc, uint32_t(1), token);
            ++inserted;
        }
    }

    if (dbg) {
        // Convert per-minimizer k-mer counts to a coverage histogram.
        for (auto& [mh, cnt] : min_kmer_count)
            dbg->coverage_hist[cnt]++;
    }

    return inserted;
}

// Insert every k-mer represented by one packed superkmer, increasing counts by
// multiplicity. This is the replay primitive for exact record aggregation.
template <uint16_t k, uint16_t m, bool canonical_ = true,
          typename Table = phase2_table_t<k, false, uint32_t, m, canonical_>>
uint64_t count_initialized_superkmer_record(
    const uint8_t* packed,
    size_t len,
    uint32_t multiplicity,
    kache_hash::Kmer_Window<k, m>& win,
    Table& table,
    typename Table::Token& token)
{
    if (len < k || multiplicity == 0) return 0;

    auto inc = [multiplicity](uint32_t v) { return v + multiplicity; };
    table.upsert(win, inc, multiplicity, token);

    const uint8_t* byte_ptr = packed + (k >> 2);
    int shift = static_cast<int>(6u - 2u * (k & 3u));
    for (size_t i = k; i < len; ++i) {
        const auto b = static_cast<kache_hash::DNA::Base>((*byte_ptr >> shift) & 3u);
        shift -= 2;
        if (shift < 0) { shift = 6; ++byte_ptr; }
        win.advance_known_out(b);
        table.upsert(win, inc, multiplicity, token);
    }

    return static_cast<uint64_t>(multiplicity) * (len - k + 1);
}

template <uint16_t k, uint16_t m, bool canonical_ = true,
          typename Table = phase2_table_t<k, false, uint32_t, m, canonical_>>
uint64_t count_superkmer_record(
    const uint8_t* packed,
    size_t len,
    uint32_t multiplicity,
    Table& table,
    typename Table::Token& token)
{
    if (len < k || multiplicity == 0) return 0;

    kache_hash::Kmer_Window<k, m> win;
    win.init_packed_known_out(packed);
    table.prefetch(win);
    return count_initialized_superkmer_record<k, m, canonical_>(
        packed, len, multiplicity, win, table, token);
}

inline size_t superkmer_dedup_worker_budget(const Config& cfg, size_t n_threads)
{
    static constexpr uint64_t MiB = uint64_t(1) << 20;
    if (cfg.ram_budget_bytes == 0) return static_cast<size_t>(256 * MiB);

    const uint64_t share =
        (cfg.ram_budget_bytes * 3u / 8u) / std::max<uint64_t>(1, n_threads);
    return static_cast<size_t>(
        std::clamp<uint64_t>(share, 16 * MiB, 512 * MiB));
}

struct SuperkmerRecordHash {
    using is_avalanching = void;

    size_t operator()(std::string_view record) const noexcept
    {
        return static_cast<size_t>(XXH3_64bits(record.data(), record.size()));
    }
};

struct SuperkmerDedupStats {
    std::atomic<uint64_t> records{0};
    std::atomic<uint64_t> unique_records{0};
    std::atomic<uint64_t> aggregate_ns{0};
    std::atomic<uint64_t> replay_ns{0};
    std::atomic<uint64_t> aggregated_partitions{0};
    std::atomic<uint64_t> direct_partitions{0};
};

// Aggregate identical encoded records while their mmap/string backing remains
// alive, then replay each record once with its exact multiplicity. In auto mode
// a low-redundancy sample or a memory-limit hit resets the reader and uses the
// direct path before anything has been inserted into the k-mer table.
template <uint16_t k, uint16_t m, bool canonical_ = true, typename Reader>
uint64_t count_partition_aggregated(
    Reader& reader,
    SuperkmerDedupMode mode,
    size_t memory_budget,
    phase2_table_t<k, false, uint32_t, m, canonical_>& table,
    typename phase2_table_t<k, false, uint32_t, m, canonical_>::Token& token,
    PartitionDebugInfo* dbg = nullptr,
    SuperkmerDedupStats* stats = nullptr)
{
    using map_t =
        ankerl::unordered_dense::map<std::string_view, uint32_t, SuperkmerRecordHash>;
    static constexpr size_t ENTRY_ESTIMATE = 32;
    static constexpr size_t AUTO_SAMPLE_RECORDS = 16u << 10;
    static constexpr size_t AUTO_MIN_RECORDS = 4u << 10;
    static constexpr size_t AUTO_DUPLICATE_DENOMINATOR = 16;

    map_t multiplicities;
    const size_t reserve_by_data =
        std::max<size_t>(1024, reader.data_size() / 8);
    const size_t reserve_by_budget =
        std::max<size_t>(1024, memory_budget / ENTRY_ESTIMATE);
    multiplicities.reserve(std::min(reserve_by_data, reserve_by_budget));

    size_t records = 0;
    bool use_aggregation = true;
    const auto aggregate_start = std::chrono::steady_clock::now();
    while (reader.next()) {
        const std::string_view record(reader.record_data(), reader.record_size());
        auto [it, inserted] = multiplicities.try_emplace(record, uint32_t(1));
        if (!inserted) ++it->second;
        ++records;

        if ((records & 4095u) == 0) {
            if (multiplicities.size() * ENTRY_ESTIMATE > memory_budget) {
                use_aggregation = false;
                break;
            }
            if (mode == SuperkmerDedupMode::Auto &&
                records == AUTO_SAMPLE_RECORDS) {
                const size_t duplicates = records - multiplicities.size();
                if (duplicates * AUTO_DUPLICATE_DENOMINATOR < records) {
                    use_aggregation = false;
                    break;
                }
            }
        }
    }

    if (mode == SuperkmerDedupMode::Auto && records < AUTO_SAMPLE_RECORDS) {
        const size_t duplicates = records - multiplicities.size();
        use_aggregation =
            records >= AUTO_MIN_RECORDS &&
            duplicates * AUTO_DUPLICATE_DENOMINATOR >= records;
    }
    const auto aggregate_ns = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - aggregate_start).count());

    if (!use_aggregation) {
        if (stats) {
            stats->aggregate_ns.fetch_add(aggregate_ns, std::memory_order_relaxed);
            stats->direct_partitions.fetch_add(1, std::memory_order_relaxed);
        }
        multiplicities.clear();
        multiplicities.rehash(0);
        reader.reset();
        return count_partition<k, m, canonical_, Reader>(reader, table, token, dbg);
    }

    using hdr_t = sk_hdr_t<k, m>;
    uint64_t total_inserted = 0;
    const auto replay_start = std::chrono::steady_clock::now();

    auto decode_record = [](const std::string_view record,
                            const uint8_t*& packed,
                            size_t& len) {
        hdr_t encoded_len;
        std::memcpy(&encoded_len, record.data(), sizeof(hdr_t));
        len = static_cast<size_t>(encoded_len);
        packed = reinterpret_cast<const uint8_t*>(
            record.data() + sizeof(hdr_t));
    };

    auto it = multiplicities.begin();
    const auto end = multiplicities.end();
    // Fast path; when taken it consumes every record and the window loop
    // below does nothing.
    using table_type = std::remove_reference_t<decltype(table)>;
    if constexpr (takes_kmers<table_type>::value) {
        for (; it != end; ++it) {
            const uint8_t* packed = nullptr;
            size_t len = 0;
            decode_record(it->first, packed, len);
            total_inserted += add_packed_superkmer<k, canonical_>(packed, len, it->second, table);
        }
    }
    std::array<kache_hash::Kmer_Window<k, m>, 2> windows;
    auto* win = &windows[0];
    auto* next_win = &windows[1];

    const uint8_t* cur_packed = nullptr;
    size_t cur_len = 0;
    uint32_t cur_multiplicity = 0;
    if (it != end) {
        decode_record(it->first, cur_packed, cur_len);
        cur_multiplicity = it->second;
        win->init_packed_known_out(cur_packed);
        table.prefetch(*win);
        ++it;
    }

    while (it != end) {
        const uint8_t* next_packed = nullptr;
        size_t next_len = 0;
        decode_record(it->first, next_packed, next_len);
        const uint32_t next_multiplicity = it->second;
        next_win->init_packed_known_out(next_packed);
        table.prefetch(*next_win);

        total_inserted += count_initialized_superkmer_record<k, m, canonical_>(
            cur_packed, cur_len, cur_multiplicity, *win, table, token);

        cur_packed = next_packed;
        cur_len = next_len;
        cur_multiplicity = next_multiplicity;
        std::swap(win, next_win);
        ++it;
    }

    if (cur_packed != nullptr) {
        total_inserted += count_initialized_superkmer_record<k, m, canonical_>(
            cur_packed, cur_len, cur_multiplicity, *win, table, token);
    }
    if (stats) {
        const auto replay_ns = static_cast<uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now() - replay_start).count());
        stats->records.fetch_add(records, std::memory_order_relaxed);
        stats->unique_records.fetch_add(multiplicities.size(), std::memory_order_relaxed);
        stats->aggregate_ns.fetch_add(aggregate_ns, std::memory_order_relaxed);
        stats->replay_ns.fetch_add(replay_ns, std::memory_order_relaxed);
        stats->aggregated_partitions.fetch_add(1, std::memory_order_relaxed);
    }
    return total_inserted;
}

inline void emit_superkmer_dedup_stats(const SuperkmerDedupStats& stats)
{
    const uint64_t records = stats.records.load(std::memory_order_relaxed);
    const uint64_t unique = stats.unique_records.load(std::memory_order_relaxed);
    const double multiplicity =
        unique > 0 ? static_cast<double>(records) / static_cast<double>(unique) : 0.0;
    std::cerr << "[dedup] records=" << records
              << " unique_records=" << unique
              << " multiplicity=" << std::fixed << std::setprecision(3) << multiplicity
              << " aggregate_cpu_s="
              << (static_cast<double>(stats.aggregate_ns.load(std::memory_order_relaxed)) / 1e9)
              << " replay_cpu_s="
              << (static_cast<double>(stats.replay_ns.load(std::memory_order_relaxed)) / 1e9)
              << " aggregated_partitions="
              << stats.aggregated_partitions.load(std::memory_order_relaxed)
              << " direct_partitions="
              << stats.direct_partitions.load(std::memory_order_relaxed) << "\n";
}


// ─── Output brick ─────────────────────────────────────────────────────────────

template <uint16_t k, uint16_t m, bool mt_ = false, bool canonical_ = true,
          typename Table = phase2_table_t<k, mt_, uint32_t, m, canonical_>>
uint64_t write_counts(
    Table& table,
    const Config&   cfg,
    std::string&    chunk,
    std::ofstream&  out,
    std::mutex&     out_mutex)
{
    constexpr size_t WRITE_BATCH = 1u << 20; // 1 MB
    if (chunk.capacity() < WRITE_BATCH + 64) chunk.reserve(WRITE_BATCH + 64);

    const auto flush_chunk = [&]() {
        std::lock_guard<std::mutex> g(out_mutex);
        out.write(chunk.data(), chunk.size());
        chunk.clear();
    };

    std::string label;
    uint64_t written = 0;

    table.for_each([&](const auto& entry) {
        const uint64_t cnt = entry.second;
        if (cnt < cfg.ci || cnt > cfg.cx) return;
        entry.first.get_label(label);
        chunk += label;
        chunk += '\t';
        char cnt_buf[32];
        const auto [ptr, ec] = std::to_chars(std::begin(cnt_buf), std::end(cnt_buf), cnt);
        if (ec == std::errc()) chunk.append(cnt_buf, ptr);
        else chunk += std::to_string(cnt);
        chunk += '\n';
        ++written;
        if (chunk.size() >= WRITE_BATCH) flush_chunk();
    });
    if (!chunk.empty()) flush_chunk();
    return written;
}


// ─── KFF output brick ─────────────────────────────────────────────────────────
//
// Encodes complete KFF records in four worker-local buffers, one per lossless
// count width. Batching by width avoids a compaction pass and keeps section
// changes bounded while giving every record its minimum 1-4 byte count.

template <uint16_t k>
class KffBatchWriter
{
public:
    static constexpr size_t KMER_BYTES  = (k + 3) / 4;
    static constexpr size_t BATCH_BYTES = size_t(1) << 20;

    explicit KffBatchWriter(KffOutput* out)
        : out_(out)
    {
        if (out_) {
            init_buffer<1>();
            init_buffer<2>();
            init_buffer<3>();
            init_buffer<4>();
        }
    }

    template <typename Table>
    uint64_t write(Table& table, const Config& cfg)
    {
        uint64_t written = 0;
        table.for_each([&](const auto& entry) {
            const uint64_t cnt = entry.second;
            if (cnt < cfg.ci || cnt > cfg.cx) return;

            const uint32_t c = static_cast<uint32_t>(cnt);
            if (c <= std::numeric_limits<uint8_t>::max())
                append<1>(entry.first, c);
            else if (c <= std::numeric_limits<uint16_t>::max())
                append<2>(entry.first, c);
            else if (c <= 0xFFFFFFu)
                append<3>(entry.first, c);
            else
                append<4>(entry.first, c);
            ++written;
        });
        return written;
    }

    void flush()
    {
        flush_buffer<1>();
        flush_buffer<2>();
        flush_buffer<3>();
        flush_buffer<4>();
    }

private:
    struct Buffer {
        std::vector<uint8_t> records;
        size_t buffered = 0;
    };

    template <size_t COUNT_BYTES>
    static constexpr size_t batch_kmers()
    {
        return BATCH_BYTES / (KMER_BYTES + COUNT_BYTES);
    }

    template <size_t COUNT_BYTES>
    void init_buffer()
    {
        auto& buffer = buffers_[COUNT_BYTES - 1];
        buffer.records.resize(
            batch_kmers<COUNT_BYTES>() * (KMER_BYTES + COUNT_BYTES));
    }

    template <size_t COUNT_BYTES, typename Kmer>
    void append(const Kmer& kmer, uint32_t count)
    {
        constexpr size_t RECORD_SIZE = KMER_BYTES + COUNT_BYTES;
        auto& buffer = buffers_[COUNT_BYTES - 1];
        uint8_t* dst = buffer.records.data() + buffer.buffered * RECORD_SIZE;
        kmer.write_packed_2bit_msb(dst);
        for (size_t i = 0; i < COUNT_BYTES; ++i) {
            const size_t shift = 8 * (COUNT_BYTES - 1 - i);
            dst[KMER_BYTES + i] = static_cast<uint8_t>(count >> shift);
        }
        if (++buffer.buffered >= batch_kmers<COUNT_BYTES>())
            flush_buffer<COUNT_BYTES>();
    }

    template <size_t COUNT_BYTES>
    void flush_buffer()
    {
        auto& buffer = buffers_[COUNT_BYTES - 1];
        if (buffer.buffered == 0) return;
        out_->write_batch(
            buffer.records.data(), buffer.buffered, COUNT_BYTES);
        buffer.buffered = 0;
    }

    KffOutput* out_;
    std::array<Buffer, 4> buffers_;
};

template <uint16_t k, uint16_t m, bool mt_ = false, bool canonical_ = true,
          typename Table = phase2_table_t<k, mt_, uint32_t, m, canonical_>>
uint64_t count_filtered(
    const Table& table,
    const Config& cfg)
{
    if (cfg.ci <= 1 && cfg.cx >= std::numeric_limits<uint32_t>::max())
        return static_cast<uint64_t>(table.size());

    uint64_t written = 0;
    table.for_each([&](const auto& entry) {
        const uint64_t cnt = entry.second;
        written += cnt >= cfg.ci && cnt <= cfg.cx;
    });
    return written;
}


// ─── Callback output brick ────────────────────────────────────────────────────
//
// Drains the table, applies ci/cx filters, and calls cb(kmer, count) for each
// passing k-mer.  cb is called from the calling thread only (one table per call),
// so no internal mutex is used.  If multiple worker threads drain different tables
// concurrently, cb may be invoked from several threads simultaneously — the caller
// is responsible for any needed synchronisation.

template <uint16_t k, uint16_t m, bool mt_ = false, bool canonical_ = true, typename Callback,
          typename Table = phase2_table_t<k, mt_, uint32_t, m, canonical_>>
uint64_t write_counts_callback(
    Table& table,
    const Config& cfg,
    Callback& cb)
{
    uint64_t written = 0;
    [[maybe_unused]] std::string label;

    table.for_each([&](const auto& entry) {
        const uint64_t cnt = entry.second;
        if (cnt < cfg.ci || cnt > cfg.cx) return;
        if constexpr (std::is_invocable_v<Callback, const kache_hash::Kmer<k>&, uint32_t>) {
            cb(entry.first, static_cast<uint32_t>(cnt));
        } else {
            entry.first.get_label(label);
            cb(std::string_view(label), static_cast<uint32_t>(cnt));
        }
        ++written;
    });

    return written;
}


// Output mode for the counting harnesses below. A harness drains each finished
// table through exactly one of four sinks: a TSV stream, a KFF writer, a user
// callback, or nothing at all when only the count is wanted. Which one is in
// play is fixed at compile time by the Callback template parameter and, for the
// file modes, by which of the two output pointers is non-null.
//
// NoCallback is the default: it means "not the callback mode" and is never
// instantiated. It exists so the common case reads as a named choice rather
// than as a pointer to std::nullptr_t.
struct NoCallback {};

// ─── Callback counting entry points ──────────────────────────────────────────
//
// These do not reimplement counting. They call the same harness the CLI uses
// and pass a callback as the output mode, so an API run and a CLI run execute
// identical code and differ only in where the counted kmers go. An earlier
// version duplicated the harness here and drifted: it never applied the
// superkmer deduplication the write path chose, which cost about a factor of
// two on redundant input.
//
// Thread safety: cb may be called concurrently, one table per worker. Each
// partition's kmers are disjoint, so no kmer is reported twice, but the caller
// must make cb safe to call from several threads when num_threads > 1.

template <uint16_t k, uint16_t m, bool canonical_ = true, typename Callback>
std::pair<uint64_t, uint64_t> count_and_callback_mem(
    const Config&             cfg,
    uint64_t                  total_kmers,
    std::vector<std::string>& part_bufs,
    Callback&&                cb)
{
    // cb is a named parameter, so it is an lvalue whatever Callback deduces to
    // and taking its address is safe. The harness only borrows it: every call
    // happens before this function returns.
    using CB = std::remove_reference_t<Callback>;
    return count_and_write_mem<k, m, canonical_, CB>(
        cfg, total_kmers, part_bufs, nullptr, nullptr, &cb);
}

template <uint16_t k, uint16_t m, bool canonical_ = true, typename Callback>
std::pair<uint64_t, uint64_t> count_and_callback(
    const Config& cfg,
    uint64_t      total_kmers,
    Callback&&    cb)
{
    // See count_and_callback_mem on why &cb is safe here.
    using CB = std::remove_reference_t<Callback>;
    return count_and_write<k, m, canonical_, CB>(
        cfg, total_kmers, nullptr, nullptr, &cb);
}


// Called by count_and_write (disk) and count_and_write_mem (in-memory) after
// all partitions have been processed.  Prints per-partition table stats,
// aggregate load-factor analysis, resize summary, and minimizer coverage.
// Also writes to cfg.work_dir:
//   debug_table_stats.csv   — one row per partition (all partitions)
//   debug_min_coverage.csv  — minimizer coverage histogram

inline void emit_debug_stats(
    const std::vector<PartitionDebugInfo>& part_infos,
    size_t n_parts,
    const Config& cfg)
{
    // ── Per-partition table summary (first 20) ────────────────────────────────
    std::cerr << "\n[debug] per-partition table stats (first 20):\n";
    std::cerr << "  part   init_sz   table_cap   n_inserted    n_unique  load%  n_resizes\n";
    for (size_t p = 0; p < std::min(n_parts, size_t(20)); ++p) {
        const auto& d = part_infos[p];
        const double lf = d.table_cap ? 100.0 * d.n_unique / d.table_cap : 0.0;
        std::cerr << "  " << std::setw(5)  << p
                  << "  " << std::setw(8)  << d.init_sz
                  << "  " << std::setw(9)  << d.table_cap
                  << "  " << std::setw(11) << d.n_inserted
                  << "  " << std::setw(10) << d.n_unique
                  << "  " << std::fixed << std::setprecision(1) << std::setw(5) << lf << "%"
                  << "  " << d.resize_log.size() << "\n";
    }
    if (n_parts > 20) std::cerr << "  ... (" << (n_parts - 20) << " more partitions)\n";

    // ── Aggregate stats ───────────────────────────────────────────────────────
    double   sum_lf = 0.0,                    min_lf = 2.0,                    max_lf = -1.0;
    double   sum_or = 0.0,                    min_or = 1e18,                   max_or = -1e18;
    uint64_t sum_unique = 0,                  min_unique = static_cast<uint64_t>(-1), max_unique = 0;
    uint64_t sum_init   = 0,                  min_init   = static_cast<uint64_t>(-1), max_init   = 0;
    size_t   n_valid = 0, n_nonempty = 0;
    uint64_t total_resizes = 0;
    size_t   n_parts_resized = 0;

    for (size_t p = 0; p < n_parts; ++p) {
        const auto& d = part_infos[p];
        if (d.table_cap == 0) continue;
        ++n_valid;
        const double lf = static_cast<double>(d.n_unique) / d.table_cap;
        sum_lf     += lf;
        min_lf      = std::min(min_lf, lf);
        max_lf      = std::max(max_lf, lf);
        sum_init   += d.init_sz;
        min_init    = std::min(min_init, d.init_sz);
        max_init    = std::max(max_init, d.init_sz);
        sum_unique += d.n_unique;
        min_unique  = std::min(min_unique, d.n_unique);
        max_unique  = std::max(max_unique, d.n_unique);
        if (d.n_unique > 0) {
            ++n_nonempty;
            const double or_ = static_cast<double>(d.init_sz) / d.n_unique;
            sum_or += or_;
            min_or  = std::min(min_or, or_);
            max_or  = std::max(max_or, or_);
        }
        if (!d.resize_log.empty()) ++n_parts_resized;
        total_resizes += d.resize_log.size();
    }

    if (n_valid > 0) {
        const double mean_lf     = sum_lf / n_valid;
        const double mean_or     = n_nonempty ? sum_or    / n_nonempty : 0.0;
        const double mean_unique = static_cast<double>(sum_unique) / n_valid;
        const double mean_init   = static_cast<double>(sum_init)   / n_valid;

        std::cerr << "\n[debug] aggregate table stats (" << n_parts << " partitions):\n"
                  << std::fixed;
        std::cerr << "  load_factor:    mean=" << std::setprecision(3) << mean_lf
                  << "  min=" << min_lf << "  max=" << max_lf << "\n";
        if (n_nonempty > 0)
            std::cerr << "  oversize_ratio: mean=" << std::setprecision(1) << mean_or
                      << "  min=" << min_or << "  max=" << max_or
                      << "  (init_sz / n_unique)\n";
        std::cerr << "  n_unique/part:  mean=" << std::setprecision(0) << mean_unique
                  << "  min=" << min_unique << "  max=" << max_unique << "\n";
        std::cerr << "  init_sz/part:   mean=" << mean_init
                  << "  min=" << min_init << "  max=" << max_init << "\n";

        // Machine-parseable structured lines (grep-friendly for bench scripts).
        std::cerr << "dbg_load_mean: "     << std::setprecision(6) << mean_lf    << "\n"
                  << "dbg_load_min: "      << min_lf                              << "\n"
                  << "dbg_load_max: "      << max_lf                              << "\n"
                  << "dbg_oversize_mean: " << std::setprecision(2) << mean_or    << "\n"
                  << "dbg_unique_mean: "   << std::setprecision(0) << mean_unique << "\n"
                  << "dbg_n_resizes: "     << total_resizes                       << "\n"
                  << "dbg_parts_resized: " << n_parts_resized                     << "\n";
    }

    // ── Per-resize CSV: how each partition's table grew ───────────────────────
    // init_sz is the capacity of the first round; every resize doubles it, so
    // round r has capacity old_cap and round r+1 has 2*old_cap. The aggregate
    // report only counts resizes, which hides the size trajectory.
    {
        const std::string csv_path = cfg.work_dir + "debug_resize_events.csv";
        std::ofstream csv(csv_path);
        if (csv) {
            csv << "partition_id,round,cap_before,cap_after,trigger,elapsed_s,main_sz,ov_count\n";
            for (size_t p = 0; p < n_parts; ++p) {
                const auto& d = part_infos[p];
                // Round 0 is the initial allocation, before any resize.
                csv << p << ",0," << d.init_sz << "," << d.init_sz
                    << ",initial,0,0,0\n";
                size_t r = 1;
                for (const auto& ev : d.resize_log) {
                    csv << p              << ","
                        << r++            << ","
                        << ev.old_cap     << ","
                        << (ev.old_cap * 2) << ","
                        << (ev.overflow_triggered ? "overflow" : "load") << ","
                        << std::fixed << std::setprecision(6) << ev.elapsed_s << ","
                        << ev.main_sz     << ","
                        << ev.ov_count    << "\n";
                }
            }
            std::cerr << "[debug] resize events CSV: " << csv_path << "\n";
        } else {
            std::cerr << "[debug] warning: could not write resize events CSV to " << csv_path << "\n";
        }
    }

    // ── Per-partition CSV (all partitions) ────────────────────────────────────
    {
        const std::string csv_path = cfg.work_dir + "debug_table_stats.csv";
        std::ofstream csv(csv_path);
        if (csv) {
            csv << "partition_id,init_sz,init_cap,table_cap,n_inserted,n_unique,load_factor,n_resizes,resize_s\n";
            for (size_t p = 0; p < n_parts; ++p) {
                const auto& d = part_infos[p];
                const double lf = d.table_cap
                    ? static_cast<double>(d.n_unique) / d.table_cap : 0.0;
                double resize_s = 0.0;
                for (const auto& ev : d.resize_log) resize_s += ev.elapsed_s;
                csv << p             << ","
                    << d.init_sz     << ","
                    << d.init_cap    << ","
                    << d.table_cap   << ","
                    << d.n_inserted  << ","
                    << d.n_unique    << ","
                    << std::fixed << std::setprecision(6) << lf << ","
                    << d.resize_log.size() << ","
                    << std::setprecision(6) << resize_s << "\n";
            }
            std::cerr << "[debug] table stats CSV: " << csv_path << "\n";
        } else {
            std::cerr << "[debug] warning: could not write table stats CSV to " << csv_path << "\n";
        }
    }

    // ── Resize event summary ──────────────────────────────────────────────────
    {
        uint64_t total_resize_events = 0;
        double   total_resize_s      = 0.0;
        uint64_t n_ov_triggered      = 0;
        uint64_t n_load_triggered    = 0;
        size_t   n_parts_resized_    = 0;
        double   max_resize_s        = 0.0;
        size_t   max_resize_part     = 0;
        uint64_t max_resize_count    = 0;
        size_t   max_resize_count_part = 0;

        struct PartResizeSummary {
            size_t   part;
            uint64_t n_resizes;
            double   total_s;
            uint64_t n_ov;
            uint64_t n_load;
        };
        std::vector<PartResizeSummary> summaries;

        for (size_t p = 0; p < n_parts; ++p) {
            const auto& rlog = part_infos[p].resize_log;
            if (rlog.empty()) continue;
            ++n_parts_resized_;
            PartResizeSummary ps{p, rlog.size(), 0.0, 0, 0};
            for (const auto& ev : rlog) {
                ps.total_s += ev.elapsed_s;
                ps.n_ov    += ev.overflow_triggered ? 1 : 0;
                ps.n_load  += ev.overflow_triggered ? 0 : 1;
                if (ev.elapsed_s > max_resize_s) { max_resize_s = ev.elapsed_s; max_resize_part = p; }
            }
            total_resize_events += ps.n_resizes;
            total_resize_s      += ps.total_s;
            n_ov_triggered      += ps.n_ov;
            n_load_triggered    += ps.n_load;
            if (ps.n_resizes > max_resize_count) { max_resize_count = ps.n_resizes; max_resize_count_part = p; }
            summaries.push_back(ps);
        }

        std::cerr << "\n[debug] resize summary:\n";
        std::cerr << "  partitions with resizes : " << n_parts_resized_ << " / " << n_parts << "\n";
        std::cerr << "  total resize events     : " << total_resize_events << "\n";
        std::cerr << "  total resize time       : " << std::fixed << std::setprecision(3) << total_resize_s << "s\n";
        std::cerr << "  overflow-triggered      : " << n_ov_triggered << "\n";
        std::cerr << "  load-triggered          : " << n_load_triggered << "\n";
        if (total_resize_events > 0) {
            std::cerr << "  slowest single resize   : " << std::setprecision(3) << max_resize_s
                      << "s (part " << max_resize_part << ")\n";
            std::cerr << "  most resizes in one part: " << max_resize_count
                      << " (part " << max_resize_count_part << ")\n";
        }

        if (!summaries.empty()) {
            std::partial_sort(summaries.begin(),
                              summaries.begin() + std::min(summaries.size(), size_t(10)),
                              summaries.end(),
                              [](const auto& a, const auto& b){ return a.total_s > b.total_s; });
            const size_t show = std::min(summaries.size(), size_t(10));
            std::cerr << "\n  top " << show << " partitions by resize cost:\n";
            std::cerr << "  part   n_resizes  resize_s   n_ov_trig  n_load_trig\n";
            for (size_t i = 0; i < show; ++i) {
                const auto& ps = summaries[i];
                std::cerr << "  " << std::setw(5) << ps.part
                          << "  " << std::setw(9) << ps.n_resizes
                          << "  " << std::setprecision(3) << std::setw(9) << ps.total_s
                          << "  " << std::setw(9) << ps.n_ov
                          << "  " << std::setw(11) << ps.n_load << "\n";
                for (const auto& ev : part_infos[ps.part].resize_log)
                    std::cerr << "           "
                              << ev.old_cap << "->" << (ev.old_cap * 2)
                              << "  " << (ev.overflow_triggered ? "ov  " : "load")
                              << "  " << std::setprecision(3) << ev.elapsed_s << "s"
                              << "  ov_count=" << ev.ov_count
                              << "  main_sz=" << ev.main_sz << "\n";
            }
        }
    }

    // ── Minimizer coverage histogram summary ──────────────────────────────────
    {
        // Aggregate from per-partition histograms (populated by count_partition when dbg != nullptr).
        std::unordered_map<uint32_t, uint64_t> global_coverage_hist;
        for (size_t p = 0; p < n_parts; ++p)
            for (const auto& [cov, cnt] : part_infos[p].coverage_hist)
                global_coverage_hist[cov] += cnt;

        if (!global_coverage_hist.empty()) {
            uint64_t total_minimizers = 0, total_kmers_covered = 0;
            uint32_t max_cov = 0;
            for (auto& [cov, cnt] : global_coverage_hist) {
                total_minimizers    += cnt;
                total_kmers_covered += static_cast<uint64_t>(cov) * cnt;
                if (cov > max_cov) max_cov = cov;
            }
            const double avg_cov = total_minimizers
                ? static_cast<double>(total_kmers_covered) / total_minimizers : 0.0;

            std::cerr << "\n[debug] minimizer coverage (k-mers sharing one minimizer):\n";
            std::cerr << "  unique minimizers tracked : " << total_minimizers << "\n";
            std::cerr << "  total k-mers covered      : " << total_kmers_covered << "\n";
            std::cerr << "  avg k-mers / minimizer    : " << std::fixed << std::setprecision(2) << avg_cov << "\n";
            std::cerr << "  max k-mers / minimizer    : " << max_cov << "\n";

            const std::string csv_path = cfg.work_dir + "debug_min_coverage.csv";
            std::ofstream csv(csv_path);
            if (csv) {
                csv << "coverage,n_minimizers,total_kmers\n";
                std::vector<std::pair<uint32_t, uint64_t>> sorted(
                    global_coverage_hist.begin(), global_coverage_hist.end());
                std::sort(sorted.begin(), sorted.end(),
                          [](const auto& a, const auto& b){ return a.first < b.first; });
                for (auto& [cov, cnt] : sorted)
                    csv << cov << "," << cnt << ","
                        << (static_cast<uint64_t>(cov) * cnt) << "\n";
                std::cerr << "[debug] minimizer coverage CSV written to: " << csv_path << "\n";
            } else {
                std::cerr << "[debug] warning: could not write CSV to " << csv_path << "\n";
            }
        }
    }
}


// ─── Parallel harness ─────────────────────────────────────────────────────────
//
// Workers steal partitions round-robin (p = tid, tid+n_threads, …).
// init_sz = clamp(2 × total_kmers/n_parts, 4K, 4M).
// total_kmers counts all occurrences (with multiplicity), so 2× gives headroom
// for the unique fraction without oversizing beyond the 4M cap.

template <uint16_t k, uint16_t m, bool canonical_ = true,
          typename Callback = NoCallback>
std::pair<uint64_t, uint64_t> count_and_write(
    const Config&  cfg,
    uint64_t       total_kmers,
    std::ofstream* out,       // non-null for TSV output
    KffOutput*     kff_out,   // non-null for KFF output
    Callback*      cb = nullptr)  // set only in callback mode
{
    // Exactly one sink, as in the in-memory harness.
    if constexpr (!std::is_same_v<Callback, NoCallback>) {
        assert(cb && !out && !kff_out && "callback mode takes no output file");
    } else {
        assert(!(out && kff_out) && "TSV and KFF are mutually exclusive");
    }

    using table_t = phase2_table_t<k, false, uint32_t, m, canonical_>;

    const size_t n_parts   = cfg.num_partitions;
    const size_t n_threads = std::min(static_cast<size_t>(cfg.num_threads), n_parts);
    const size_t dedup_budget = superkmer_dedup_worker_budget(cfg, n_threads);
    std::atomic<size_t> next_part{0};

    std::mutex            out_mutex;
    std::atomic<uint64_t> total_inserted{0}, total_written{0};
    std::atomic<bool> stop{false};
    std::exception_ptr worker_error = nullptr;
    std::mutex worker_error_mutex;

    // Overflow statistics accumulated across all partitions.
    std::mutex                                     ov_stats_mutex;
    std::vector<std::pair<uint32_t, uint64_t>>     ov_top_global;   // merged top minimizers
    std::atomic<uint64_t>                          ov_total{0};     // total k-mers sent to overflow table

    // Debug statistics (only used when cfg.debug_stats).
    std::vector<PartitionDebugInfo>                part_infos;
    if (cfg.debug_stats) part_infos.resize(n_parts);
    std::atomic<uint64_t> calibrated_unique{0};
    SuperkmerDedupStats dedup_stats;
    // Auto weighs each partition by its file size: sum them once up front.
    uint64_t total_bytes = 0;
    if (cfg.phase2_mode == Phase2Mode::Auto)
        for (size_t p = 0; p < n_parts; ++p) {
            std::error_code ec;
            const auto sz = std::filesystem::file_size(partition_path(cfg.work_dir, p), ec);
            if (!ec) total_bytes += sz;
        }
    Phase2Policy policy(cfg.phase2_mode, cfg.sort_max_ratio, total_kmers, total_bytes,
                        max_sort_occurrences<k>(cfg, n_threads));
    const size_t expected_occ = partition_expected_occurrences(total_kmers, n_parts);

    auto worker = [&](size_t /*tid*/) {
        try {
            typename table_t::Token token;
            std::string chunk;
            KffBatchWriter<k> kff_writer(kff_out);
            tuna::SortScratch<k> sort_scratch;   // reused across this worker's partitions

            while (true) {
                if (stop.load(std::memory_order_relaxed)) break;
                const size_t p = next_part.fetch_add(1, std::memory_order_relaxed);
                if (p >= n_parts) break;
                const std::string path = partition_path(cfg.work_dir, p);
                const uint64_t cal = calibrated_unique.load(std::memory_order_relaxed);
                const size_t init_sz = partition_init_size(cal, total_kmers, n_parts);
                PartitionDebugInfo* dbg = cfg.debug_stats ? &part_infos[p] : nullptr;

                // Everything after counting is the same for both tables.
                auto finish = [&](auto& table, uint64_t ins) {
                    if (!cfg.keep_tmp) {
                        std::error_code ec;
                        std::filesystem::remove(path, ec);
                    }
                    total_inserted.fetch_add(ins, std::memory_order_relaxed);
                    if (cal == 0) {
                        const uint64_t unique = static_cast<uint64_t>(table.size());
                        if (unique > 0) {
                            uint64_t expected = 0;
                            calibrated_unique.compare_exchange_strong(
                                expected, unique,
                                std::memory_order_relaxed, std::memory_order_relaxed);
                        }
                    }

                    if (dbg) {
                        dbg->n_inserted  = ins;
                        dbg->n_unique    = static_cast<uint64_t>(table.size());
                        dbg->n_overflow  = table.overflow_insert_count();
                        dbg->table_cap   = table.capacity();
                        dbg->init_cap    = table.initial_capacity();
                        dbg->n_buckets   = table.bucket_count();
                        dbg->resize_log  = table.resize_log();
                    }

                    // As in the in-memory harness: the output mode changes only
                    // this drain, never the counting above it.
                    uint64_t wrt;
                    if constexpr (std::is_same_v<Callback, NoCallback>) {
                        wrt = kff_out
                            ? kff_writer.write(table, cfg)
                            : out ? write_counts<k, m>(table, cfg, chunk, *out, out_mutex)
                                  : count_filtered<k, m>(table, cfg);
                    } else {
                        wrt = write_counts_callback<k, m, false, canonical_>(table, cfg, *cb);
                    }
                    total_written.fetch_add(wrt, std::memory_order_relaxed);

                    // Collect per-partition overflow stats.
                    const uint64_t ov_cnt = table.overflow_insert_count();
                    if(ov_cnt > 0)
                    {
                        ov_total.fetch_add(ov_cnt, std::memory_order_relaxed);
                        auto top = table.overflow_top_minimizers(20);
                        std::lock_guard<std::mutex> lg(ov_stats_mutex);
                        for(auto& [bin, cnt] : top)
                        {
                            auto it = std::find_if(ov_top_global.begin(), ov_top_global.end(),
                                                   [bin](const auto& e){ return e.first == bin; });
                            if(it != ov_top_global.end()) it->second += cnt;
                            else ov_top_global.emplace_back(bin, cnt);
                        }
                    }
                };

                uint64_t part_bytes = 0;
                if (cfg.phase2_mode == Phase2Mode::Auto) {
                    std::error_code ec;
                    const auto sz = std::filesystem::file_size(path, ec);
                    if (!ec) part_bytes = sz;
                }
                const bool sorted = policy.use_sort(part_bytes);
                policy.count(sorted);
                auto& prof_ = tuna::p2_profile();
                if (sorted) {
                    const uint64_t pt0_ = prof_.on ? tuna::P2Profile::now() : 0;
                    using sorted_t = tuna::Sorted_Kmer_Table<k, false, uint32_t, m, canonical_>;
                    sorted_t table(sort_scratch, expected_occ);
                    uint64_t ins;
                    {
                        SuperkmerReader<k, m> reader(path);
                        if (!reader.ok())
                            throw std::runtime_error(
                                "tuna: cannot open partition file for reading: " + path);
                        ins = count_partition_sorted<k, m, canonical_>(reader, table);
                    }
                    if (prof_.on) prof_.sort_fill.fetch_add(tuna::P2Profile::now() - pt0_, std::memory_order_relaxed);
                    table.finalize();
                    policy.record_partition(ins, static_cast<uint64_t>(table.size()));
                    if (dbg) dbg->init_sz = expected_occ;
                    const uint64_t pt2_ = prof_.on ? tuna::P2Profile::now() : 0;
                    finish(table, ins);
                    if (prof_.on) { prof_.sort_write.fetch_add(tuna::P2Profile::now() - pt2_, std::memory_order_relaxed); prof_.sort_parts.fetch_add(1, std::memory_order_relaxed); }
                } else {
                    const uint64_t pt0_ = prof_.on ? tuna::P2Profile::now() : 0;
                    table_t table(init_sz, 1);
                    uint64_t ins;
                    {
                        SuperkmerReader<k, m> reader(path);
                        if (!reader.ok())
                            throw std::runtime_error(
                                "tuna: cannot open partition file for reading: " + path);
                        ins =
                            cfg.dedup_mode == SuperkmerDedupMode::Off
                                ? count_partition<k, m, canonical_>(reader, table, token, dbg)
                                : count_partition_aggregated<k, m, canonical_>(
                                    reader, cfg.dedup_mode, dedup_budget,
                                    table, token, dbg,
                                    cfg.debug_stats ? &dedup_stats : nullptr);
                    }
                    policy.record_partition(ins, static_cast<uint64_t>(table.size()));
                    if (dbg) dbg->init_sz = init_sz;
                    const uint64_t pt1_ = prof_.on ? tuna::P2Profile::now() : 0;
                    if (prof_.on) { prof_.hash_fill.fetch_add(pt1_ - pt0_, std::memory_order_relaxed); prof_.hash_occ.fetch_add(ins, std::memory_order_relaxed); prof_.hash_uniq.fetch_add(table.size(), std::memory_order_relaxed); tuna::P2Profile::max_into(prof_.hash_max_occ, ins); tuna::P2Profile::max_into(prof_.hash_max_uniq, table.size()); }
                    finish(table, ins);
                    if (prof_.on) { prof_.hash_write.fetch_add(tuna::P2Profile::now() - pt1_, std::memory_order_relaxed); prof_.hash_parts.fetch_add(1, std::memory_order_relaxed); }
                }
            }
            kff_writer.flush();
        } catch (...) {
            {
                std::lock_guard<std::mutex> lk(worker_error_mutex);
                if (!worker_error) worker_error = std::current_exception();
            }
            stop.store(true, std::memory_order_relaxed);
        }
    };

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (size_t t = 0; t < n_threads; ++t)
        threads.emplace_back(worker, t);
    for (auto& th : threads) th.join();
    if (worker_error) std::rethrow_exception(worker_error);

    // Print overflow summary (always printed to stderr, regardless of -hp).
    if(ov_total.load() > 0)
    {
        const uint64_t tot_ov = ov_total.load();
        const uint64_t tot_ins = total_inserted.load();
        std::cerr << "[overflow] " << tot_ov << " k-mers went to overflow ("
                  << std::fixed << std::setprecision(2)
                  << (100.0 * tot_ov / tot_ins) << "% of total)\n";

        // Sort global top and print top-20.
        std::partial_sort(ov_top_global.begin(),
                          ov_top_global.begin() + std::min(std::size_t(20), ov_top_global.size()),
                          ov_top_global.end(),
                          [](const auto& a, const auto& b){ return a.second > b.second; });
        if(ov_top_global.size() > 20) ov_top_global.resize(20);

        std::cerr << "[overflow] top routing-hash bins (top "
                  << table_t::OV_HIST_BITS_PUBLIC << " bits):\n";
        std::cerr << "  rank     bin_id (hex)     overflow_kmers\n";
        for(std::size_t i = 0; i < ov_top_global.size(); ++i)
            std::cerr << "  " << std::setw(4) << (i+1)
                      << "     0x" << std::hex << std::setw(4) << std::setfill('0') << ov_top_global[i].first
                      << std::dec << std::setfill(' ')
                      << "     " << ov_top_global[i].second << "\n";
    }

    if (cfg.debug_stats)
        emit_debug_stats(part_infos, n_parts, cfg);
    if (cfg.debug_stats && cfg.dedup_mode != SuperkmerDedupMode::Off)
        emit_superkmer_dedup_stats(dedup_stats);
    policy.report();

    return { total_inserted.load(), total_written.load() };
}


// ─── In-memory counting harness ───────────────────────────────────────────────
//
// Same as count_and_write but reads from per-partition std::string buffers
// (populated by partition_kmers_mem) instead of mmap'd disk files.
// Each partition buffer is cleared after processing to release memory
// incrementally — peak RSS ≈ largest-single-partition buffer, not all at once.

template <uint16_t k, uint16_t m, bool canonical_ = true,
          typename Callback = NoCallback>
std::pair<uint64_t, uint64_t> count_and_write_mem(
    const Config&             cfg,
    uint64_t                  total_kmers,
    std::vector<std::string>& part_bufs,
    std::ofstream*            out,       // non-null for TSV output
    KffOutput*                kff_out,   // non-null for KFF output
    Callback*                 cb = nullptr)  // set only in callback mode
{
    // Exactly one sink, always. In callback mode the file pointers are ignored
    // by the drain below, so a caller passing both would silently lose its
    // output; catch that here rather than at a user's expense.
    if constexpr (!std::is_same_v<Callback, NoCallback>) {
        assert(cb && !out && !kff_out && "callback mode takes no output file");
    } else {
        assert(!(out && kff_out) && "TSV and KFF are mutually exclusive");
    }
    using table_t = phase2_table_t<k, false, uint32_t, m, canonical_>;

    const size_t n_parts   = cfg.num_partitions;
    const size_t n_threads = std::min(static_cast<size_t>(cfg.num_threads), n_parts);
    const size_t dedup_budget = superkmer_dedup_worker_budget(cfg, n_threads);
    std::atomic<size_t> next_part{0};

    // chunk, kff_writer and out_mutex below serve the file sinks only; in
    // callback mode they are built and left unused, which costs nothing.
    std::mutex            out_mutex;
    std::atomic<uint64_t> total_inserted{0}, total_written{0};
    std::atomic<uint64_t> ov_total{0};
    // Matches count_and_write: a throwing worker stops the others and the
    // exception is rethrown from here rather than terminating the process.
    std::atomic<bool>     stop{false};
    std::exception_ptr    worker_error = nullptr;
    std::mutex            worker_error_mutex;

    // Debug statistics (only used when cfg.debug_stats).
    std::vector<PartitionDebugInfo> part_infos;
    if (cfg.debug_stats) part_infos.resize(n_parts);
    std::atomic<uint64_t> calibrated_unique{0};
    SuperkmerDedupStats dedup_stats;
    uint64_t total_bytes = 0;
    for (const auto& b : part_bufs) total_bytes += b.size();
    Phase2Policy policy(cfg.phase2_mode, cfg.sort_max_ratio, total_kmers, total_bytes,
                        max_sort_occurrences<k>(cfg, n_threads));
    const size_t expected_occ = partition_expected_occurrences(total_kmers, n_parts);

    auto worker = [&](size_t /*tid*/) {
      try {
        typename table_t::Token token;
        std::string chunk;
        KffBatchWriter<k> kff_writer(kff_out);
        tuna::SortScratch<k> sort_scratch;   // reused across this worker's partitions

        while (true) {
            if (stop.load(std::memory_order_relaxed)) break;
            const size_t p = next_part.fetch_add(1, std::memory_order_relaxed);
            if (p >= n_parts) break;
            const uint64_t cal = calibrated_unique.load(std::memory_order_relaxed);
            const size_t init_sz = partition_init_size(cal, total_kmers, n_parts);
            PartitionDebugInfo* dbg = cfg.debug_stats ? &part_infos[p] : nullptr;

            // Everything after counting is the same for both tables.
            auto finish = [&](auto& table, uint64_t ins) {
                // Release the buffer immediately after counting to cap peak RSS.
                { std::string tmp; part_bufs[p].swap(tmp); }

                total_inserted.fetch_add(ins, std::memory_order_relaxed);
                ov_total.fetch_add(table.overflow_insert_count(), std::memory_order_relaxed);
                if (cal == 0) {
                    const uint64_t unique = static_cast<uint64_t>(table.size());
                    if (unique > 0) {
                        uint64_t expected = 0;
                        calibrated_unique.compare_exchange_strong(
                            expected, unique,
                            std::memory_order_relaxed, std::memory_order_relaxed);
                    }
                }

                if (dbg) {
                    dbg->n_inserted  = ins;
                    dbg->n_unique    = static_cast<uint64_t>(table.size());
                    dbg->n_overflow  = table.overflow_insert_count();
                    dbg->table_cap   = table.capacity();
                    dbg->init_cap    = table.initial_capacity();
                    dbg->n_buckets   = table.bucket_count();
                    dbg->resize_log  = table.resize_log();
                }

                // The only thing an output mode changes is this drain. Everything
                // above it, the dedup decision included, is shared by every caller.
                uint64_t wrt;
                if constexpr (std::is_same_v<Callback, NoCallback>) {
                    wrt = kff_out
                        ? kff_writer.write(table, cfg)
                        : out ? write_counts<k, m>(table, cfg, chunk, *out, out_mutex)
                              : count_filtered<k, m>(table, cfg);
                } else {
                    wrt = write_counts_callback<k, m, false, canonical_>(table, cfg, *cb);
                }
                total_written.fetch_add(wrt, std::memory_order_relaxed);
            };

            const bool sorted = policy.use_sort(part_bufs[p].size());
            policy.count(sorted);
            auto& prof_ = tuna::p2_profile();
            if (sorted) {
                const uint64_t pt0_ = prof_.on ? tuna::P2Profile::now() : 0;
                using sorted_t = tuna::Sorted_Kmer_Table<k, false, uint32_t, m, canonical_>;
                sorted_t table(sort_scratch, expected_occ);
                uint64_t ins;
                {
                    MemoryReader<k, m> reader(part_bufs[p]);
                    ins = count_partition_sorted<k, m, canonical_>(reader, table);
                }
                if (prof_.on) prof_.sort_fill.fetch_add(tuna::P2Profile::now() - pt0_, std::memory_order_relaxed);
                table.finalize();
                policy.record_partition(ins, static_cast<uint64_t>(table.size()));
                if (dbg) dbg->init_sz = expected_occ;
                const uint64_t pt2_ = prof_.on ? tuna::P2Profile::now() : 0;
                finish(table, ins);
                if (prof_.on) { prof_.sort_write.fetch_add(tuna::P2Profile::now() - pt2_, std::memory_order_relaxed); prof_.sort_parts.fetch_add(1, std::memory_order_relaxed); }
            } else {
                const uint64_t pt0_ = prof_.on ? tuna::P2Profile::now() : 0;
                table_t table(init_sz, 1);
                uint64_t ins;
                {
                    MemoryReader<k, m> reader(part_bufs[p]);
                    ins = cfg.dedup_mode == SuperkmerDedupMode::Off
                        ? count_partition<k, m, canonical_, MemoryReader<k, m>>(
                            reader, table, token, dbg)
                        : count_partition_aggregated<k, m, canonical_>(
                            reader, cfg.dedup_mode, dedup_budget,
                            table, token, dbg,
                            cfg.debug_stats ? &dedup_stats : nullptr);
                }
                policy.record_partition(ins, static_cast<uint64_t>(table.size()));
                if (dbg) dbg->init_sz = init_sz;
                const uint64_t pt1_ = prof_.on ? tuna::P2Profile::now() : 0;
                if (prof_.on) { prof_.hash_fill.fetch_add(pt1_ - pt0_, std::memory_order_relaxed); prof_.hash_occ.fetch_add(ins, std::memory_order_relaxed); prof_.hash_uniq.fetch_add(table.size(), std::memory_order_relaxed); tuna::P2Profile::max_into(prof_.hash_max_occ, ins); tuna::P2Profile::max_into(prof_.hash_max_uniq, table.size()); }
                finish(table, ins);
                if (prof_.on) { prof_.hash_write.fetch_add(tuna::P2Profile::now() - pt1_, std::memory_order_relaxed); prof_.hash_parts.fetch_add(1, std::memory_order_relaxed); }
            }
        }
        kff_writer.flush();
      } catch (...) {
        {
            std::lock_guard<std::mutex> lk(worker_error_mutex);
            if (!worker_error) worker_error = std::current_exception();
        }
        stop.store(true, std::memory_order_relaxed);
      }
    };

    std::vector<std::thread> threads;
    threads.reserve(n_threads);
    for (size_t t = 0; t < n_threads; ++t)
        threads.emplace_back(worker, t);
    for (auto& th : threads) th.join();
    if (worker_error) std::rethrow_exception(worker_error);

    if (ov_total.load() > 0)
        std::cerr << "[overflow] " << ov_total.load() << " k-mers went to overflow\n";

    if (cfg.debug_stats)
        emit_debug_stats(part_infos, n_parts, cfg);
    if (cfg.debug_stats && cfg.dedup_mode != SuperkmerDedupMode::Off)
        emit_superkmer_dedup_stats(dedup_stats);
    policy.report();

    return { total_inserted.load(), total_written.load() };
}
