#pragma once

#include <string>
#include <vector>
#include <cstdint>
#include <limits>

struct PartitionStats {
    uint64_t seqs = 0, kmers = 0, superkmers = 0;
    // Phase 1 started in memory, crossed the memory budget, and drained every
    // partition to disk. Phase 2 must then read from disk.
    bool spilled      = false;
    // A spill was needed but could not be completed (partition files could not
    // be opened or written). The run has to be reported as failed.
    bool spill_failed = false;
};

// The minimizer length tuna uses when -m is not given.
//
// Measured over four regimes (500 bacterial assemblies, one human assembly, a
// read set and a metagenome) at nine values of k, k=21 to k=127. Summed wall
// time picks 13 below k=31 and 17 at or above it; that rule
// is within 3.1% of the best m at every k measured and 0.6% on average. The
// per-k optima are flatter than they look -- at k=63 everything from m=15 to
// m=25 is within 1% -- so a two-step rule beats fitting each k, which would be
// fitting noise.
//
// Clamped to k-2 so small k stay valid: k=11 gives 9, k=13 gives 11.
constexpr uint16_t auto_m(uint16_t k) noexcept
{
    uint16_t m = (k < 31) ? uint16_t(13) : uint16_t(17);
    const uint16_t hi = (k > 2) ? uint16_t(k - 2) : uint16_t(1);
    if (m > hi) m = hi;
    if ((m & 1u) == 0u) --m;            // the dispatch table carries odd m only
    return m;
}

enum class SuperkmerDedupMode : uint8_t {
    Auto,
    On,
    Off
};

// How phase 2 counts one partition.
//   Hash  insert every k-mer into a hash table (the historical path).
//   Sort  append every k-mer to an array, radix sort it, collapse runs
//         (KMC-style; see include/sorted_kmer_table.hpp).
//   Auto  decide per partition: sort when its estimated ratio occurrences /
//         distinct k-mers is below Config::sort_max_ratio and its sort
//         buffers fit the thread's RAM share, hash otherwise (see
//         Phase2Policy in src/count.hpp). The default.
enum class Phase2Mode : uint8_t {
    Hash,
    Sort,
    Auto
};

struct Config {
    std::vector<std::string> input_files;
    std::string  output_file;
    std::string  work_dir;            // directory for temp partition files
    uint16_t     k              = 31;
    uint16_t     l              = 0;  // 0 = auto: resolved to auto_m(k) by the CLI
    uint32_t     num_partitions = 0;    // 0 = auto-tune from input size (set in main)
    uint32_t     num_threads    = 1;  // worker threads: phase 1 over files, phase 2 over partitions
    // Gzipped FASTQ input, phase 1: number of inflate threads that run on top
    // of num_threads, each feeding one reader. -1 = auto (num_threads / 2);
    // 0 = inflate inside the num_threads budget. See partition_kmers_gz_pc_impl.
    int32_t      gz_threads     = -1;
    uint32_t     ci             = 1;  // minimum count to report
    uint64_t     cx             = std::numeric_limits<uint64_t>::max(); // maximum count
    bool         hide_progress  = false;
    bool         keep_tmp      = false; // skip cleanup of partition files (useful for benchmarking)
    bool         partition_only = false; // exit after phase 1 (for benchmarking partition speed)
    bool         count_only    = false; // skip output writing after counting (for benchmarking)
    bool         debug_stats   = false; // print per-partition table stats + write minimizer coverage CSV
    bool         output_kff    = false; // write output in KFF binary format instead of TSV
    bool         canonical     = true;  // count canonical k-mers (lex-min of k-mer and RC); set false with -b
    uint64_t     ram_budget_bytes = 0; // 0 = auto-detect available RAM
    SuperkmerDedupMode dedup_mode = SuperkmerDedupMode::Auto;
    Phase2Mode   phase2_mode    = Phase2Mode::Auto;
    // Phase2Mode::Auto sorts a partition when its estimated occurrences /
    // distinct k-mers is below this value. Measured at -t 8, k = 31: sorting
    // wins on Tara (ratio ~1.6, phase 2 184 s against 322 s by hash) and loses
    // on a gut metagenome (ratio ~3, 75 s against 70 s). Per partition, 2.5
    // beats 2 on the Tara collection (phase 2 183 s against 199 s at k = 27,
    // 167 s against 171 s at k = 31: Tara's partitions with ratios between 2
    // and 2.5 sort faster), and changes nothing on gut, whose partitions all
    // have ratios above 2.7.
    double       sort_max_ratio = 2.5;
};
