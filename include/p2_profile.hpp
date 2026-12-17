#pragma once
// p2_profile - where phase 2 spends its time, per table kind. Diagnostic only.
//
// Enabled at run time with TUNA_P2_PROFILE=1: the totals (summed over worker
// threads, so CPU-seconds, not wall) go to stderr at exit. When the variable
// is unset the cost is a few steady_clock reads per partition.
//
//   sort.fill      reading the partition and appending every k-mer
//   sort.radix     msd_radix_sort
//   sort.collapse  collapsing runs of equal k-mers
//   sort.write     drain (KFF / TSV / count)
//   hash.fill      reading the partition and inserting into the hash table
//   hash.write     drain
// plus the largest partition seen by each path (occurrences, distinct) and the
// largest sort scratch a thread kept (keys + tmp capacity, bytes).

#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

namespace tuna {

struct P2Profile {
    std::atomic<uint64_t> sort_fill{0}, sort_radix{0}, sort_collapse{0}, sort_write{0};
    std::atomic<uint64_t> hash_fill{0}, hash_write{0};
    std::atomic<uint64_t> sort_parts{0}, hash_parts{0};
    std::atomic<uint64_t> sort_occ{0}, sort_uniq{0}, hash_occ{0}, hash_uniq{0};
    std::atomic<uint64_t> sort_max_occ{0}, hash_max_occ{0}, hash_max_uniq{0};
    std::atomic<uint64_t> max_scratch_bytes{0};
    const bool on = std::getenv("TUNA_P2_PROFILE") != nullptr;

    static uint64_t now() noexcept
    {
        return static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()).count());
    }
    static void max_into(std::atomic<uint64_t>& a, uint64_t v) noexcept
    {
        uint64_t cur = a.load(std::memory_order_relaxed);
        while (v > cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {}
    }

    ~P2Profile()
    {
        if (!on) return;
        const auto s = [](const std::atomic<uint64_t>& x) { return x.load() / 1e9; };
        std::fprintf(stderr,
            "p2_profile_sort: parts=%llu occ=%llu uniq=%llu fill=%.2fs radix=%.2fs collapse=%.2fs write=%.2fs max_occ=%llu max_scratch_MB=%.0f\n"
            "p2_profile_hash: parts=%llu occ=%llu uniq=%llu fill=%.2fs write=%.2fs max_occ=%llu max_uniq=%llu\n",
            (unsigned long long) sort_parts.load(), (unsigned long long) sort_occ.load(),
            (unsigned long long) sort_uniq.load(),
            s(sort_fill), s(sort_radix), s(sort_collapse), s(sort_write),
            (unsigned long long) sort_max_occ.load(), max_scratch_bytes.load() / 1e6,
            (unsigned long long) hash_parts.load(), (unsigned long long) hash_occ.load(),
            (unsigned long long) hash_uniq.load(),
            s(hash_fill), s(hash_write),
            (unsigned long long) hash_max_occ.load(), (unsigned long long) hash_max_uniq.load());
    }
};

inline P2Profile& p2_profile() { static P2Profile p; return p; }

} // namespace tuna
