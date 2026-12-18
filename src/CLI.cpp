#include "CLI.hpp"

#include <iostream>
#include <fstream>
#include <limits>
#include <cstdlib>
#include <string_view>


void print_usage(const char* prog)
{
    std::cerr <<
        "tuna — streaming k-mer counter\n"
        "\n"
        "Usage:\n"
        "  " << prog << " [options] <input1.fa [input2.fa ...]> <output_file>\n"
        "  " << prog << " [options] @<input_list_file>          <output_file>\n"
        "\n"
        "Options:\n"
        "  -k  <int>   k-mer length               [default: 31]\n"
        "              this build accepts: odd values in [11,63], plus 127\n"
        "              for other values recompile with -DFIXED_K=<k> -DFIXED_M=<m>\n"
        "  -m  <int>   partition minimizer length  [default: chosen from k]\n"
        "              left out, tuna picks it from k: 13 below k=31, 17 at or\n"
        "              above, which measured within 3.1% of the best m at every k\n"
        "              tested. This build carries that one m per k; to choose m\n"
        "              freely rebuild with -DTUNA_ALL_M=ON, or pin one pair with\n"
        "              -DFIXED_K=<k> -DFIXED_M=<m>\n"
        "  -n  <int>   number of partitions        [default: auto, ~2 MB input/partition]\n"
        "  -t  <int>   worker threads              [default: 1]\n"
        "              phase 1: pipelined decompression, parsing, and partitioning\n"
        "              phase 2: parallel over partitions  (capped at -n)\n"
        "  -gt <int>   gzip inflate threads, on top of -t  [default: -t / 2]\n"
        "              gzipped FASTQ only: each inflate thread decompresses a file\n"
        "              for one reader thread of -t. 0 keeps inflation within -t\n"
        "  -ci <int>   minimum k-mer count         [default: 1]\n"
        "  -cx <int>   maximum k-mer count         [default: max]\n"
        "  -ram <int>  RAM budget in GB            [default: auto-detect available RAM]\n"
        "              controls in-memory vs disk pipeline selection and write-buffer\n"
        "              sizing; set lower than physical RAM to leave headroom for other\n"
        "              processes, or higher to force the in-memory pipeline\n"
        "  -p2 <mode>  phase-2 counting: hash, sort or auto  [default: auto]\n"
        "              hash: one hash table per partition\n"
        "              sort: radix sort the partition's k-mers, then collapse runs\n"
        "              auto: per partition: sort when its estimated\n"
        "              occurrences/distinct k-mers is below -p2r and its sort\n"
        "              buffers fit the thread's RAM share, else hash\n"
        "  -p2r <float> ratio threshold for -p2 auto        [default: 2.5]\n"
        "  -w  <dir>   working directory for temp files\n"
        "              [default: tuna_tmp/ next to output file]\n"
        "\n"
        "  -b          disable canonical k-mers: count each strand independently\n"
        "              (default: forward and reverse-complement are merged into one count)\n"
        "  -hp         hide progress messages\n"
        "  -kt         keep temp partition files after run (useful for benchmarking)\n"
        "  -co         count only: skip output writing after counting (for benchmarking)\n"
        "  -tp         stop after partitioning (phase 1 only, for benchmarking)\n"
        "  -dbg        debug stats: per-partition table summary + minimizer coverage\n"
        "              CSV written to <work_dir>/debug_min_coverage.csv\n"
        "  -kff        write output in KFF binary format (auto-detected from .kff extension)\n"
        "  -h/--help   show this help\n"
        "  -v/--version print version\n"
        "\n"
        "Output: plain text TSV (<kmer>\\t<count>) by default; use -kff for KFF binary.\n";
}


bool parse_args(int argc, char* argv[], Config& cfg)
{
    if (argc < 2) return false;

    std::vector<std::string> positionals;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];

        if (arg == "-h" || arg == "--help") return false;

        if (arg == "-v" || arg == "--version") {
#ifdef TUNA_USE_ISAL
            std::cerr << "tuna " << TUNA_VERSION << " (gzip inflate: isa-l)\n";
#else
            std::cerr << "tuna " << TUNA_VERSION << " (gzip inflate: zlib)\n";
#endif
            std::exit(0);
        }

        // Consume the next token as the value for 'flag'.
        auto next_val = [&](const char* flag) -> const char* {
            if (i + 1 >= argc) {
                std::cerr << "tuna: error: " << flag << " requires an argument\n";
                return nullptr;
            }
            return argv[++i];
        };

        auto parse_u64 = [&](const char* flag, const char* txt, uint64_t max, uint64_t& out) -> bool {
            try {
                const std::string_view s(txt);
                size_t pos = 0;
                const unsigned long long v = std::stoull(std::string(s), &pos, 10);
                if (pos != s.size()) {
                    std::cerr << "tuna: error: invalid integer for " << flag << ": " << s << "\n";
                    return false;
                }
                if (v > max) {
                    std::cerr << "tuna: error: value out of range for " << flag << ": " << s << "\n";
                    return false;
                }
                out = static_cast<uint64_t>(v);
                return true;
            } catch (const std::exception&) {
                std::cerr << "tuna: error: invalid integer for " << flag << ": " << txt << "\n";
                return false;
            }
        };

        if (arg == "-k") {
            const char* v = next_val("-k"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-k", v, std::numeric_limits<uint16_t>::max(), parsed)) return false;
            cfg.k = static_cast<uint16_t>(parsed);
        } else if (arg == "-m") {
            const char* v = next_val("-m"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-m", v, std::numeric_limits<uint16_t>::max(), parsed)) return false;
            cfg.l = static_cast<uint16_t>(parsed);
        } else if (arg == "-n") {
            const char* v = next_val("-n"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-n", v, std::numeric_limits<uint32_t>::max(), parsed)) return false;
            cfg.num_partitions = static_cast<uint32_t>(parsed);
        } else if (arg == "-ci") {
            const char* v = next_val("-ci"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-ci", v, std::numeric_limits<uint32_t>::max(), parsed)) return false;
            cfg.ci = static_cast<uint32_t>(parsed);
        } else if (arg == "-cx") {
            const char* v = next_val("-cx"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-cx", v, std::numeric_limits<uint64_t>::max(), parsed)) return false;
            cfg.cx = parsed;
        } else if (arg == "-t") {
            const char* v = next_val("-t"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-t", v, std::numeric_limits<uint32_t>::max(), parsed)) return false;
            cfg.num_threads = static_cast<uint32_t>(parsed);
        } else if (arg == "-gt") {
            const char* v = next_val("-gt"); if (!v) return false;
            uint64_t parsed = 0;
            if (!parse_u64("-gt", v, 1024, parsed)) return false;
            cfg.gz_threads = static_cast<int32_t>(parsed);
        } else if (arg == "-ram") {
            const char* v = next_val("-ram"); if (!v) return false;
            uint64_t parsed_gb = 0;
            const uint64_t max_gb = std::numeric_limits<uint64_t>::max() >> 30;
            if (!parse_u64("-ram", v, max_gb, parsed_gb)) return false;
            cfg.ram_budget_bytes = parsed_gb << 30;
        } else if (arg == "-p2") {
            const char* v = next_val("-p2"); if (!v) return false;
            const std::string_view mode(v);
            if (mode == "hash")      cfg.phase2_mode = Phase2Mode::Hash;
            else if (mode == "sort") cfg.phase2_mode = Phase2Mode::Sort;
            else if (mode == "auto") cfg.phase2_mode = Phase2Mode::Auto;
            else {
                std::cerr << "tuna: error: -p2 must be hash, sort or auto, got: " << mode << "\n";
                return false;
            }
        } else if (arg == "-p2r") {
            const char* v = next_val("-p2r"); if (!v) return false;
            try {
                size_t pos = 0;
                const double r = std::stod(v, &pos);
                if (pos != std::string_view(v).size() || !(r > 0.0)) throw std::invalid_argument(v);
                cfg.sort_max_ratio = r;
            } catch (const std::exception&) {
                std::cerr << "tuna: error: -p2r needs a positive number, got: " << v << "\n";
                return false;
            }
        } else if (arg == "-w") {
            const char* v = next_val("-w"); if (!v) return false;
            cfg.work_dir = v;
        } else if (arg == "-b") {
            cfg.canonical = false;
        } else if (arg == "-dbg") {
            cfg.debug_stats = true;
        } else if (arg == "-kff") {
            cfg.output_kff = true;
        } else if (arg == "-hp") {
            cfg.hide_progress = true;
        } else if (arg == "-kt") {
            cfg.keep_tmp = true;
        } else if (arg == "-co") {
            cfg.count_only = true;
        } else if (arg == "-tp") {
            cfg.partition_only = true;
        } else if (!arg.empty() && arg[0] == '-') {
            std::cerr << "tuna: error: unknown option: " << arg << "\n";
            return false;
        } else {
            positionals.push_back(arg);
        }
    }

    if (positionals.size() < 2) {
        std::cerr << "tuna: error: need at least one input file and an output file\n";
        return false;
    }

    // Last positional is the output file; everything before is input.
    cfg.output_file = positionals.back();
    positionals.pop_back();

    // Single positional starting with '@' is a file listing input paths.
    if (positionals.size() == 1 && positionals[0][0] == '@') {
        std::string list_path = positionals[0].substr(1);
        // Expand a leading ~/ since the shell won't do it when ~ isn't the
        // first character of the token (e.g. @~/foo stays literal).
        if (list_path.size() >= 2 && list_path[0] == '~' && list_path[1] == '/') {
            const char* home = std::getenv("HOME");
            if (home) list_path = std::string(home) + list_path.substr(1);
        }
        std::ifstream list_f(list_path);
        if (!list_f) {
            std::cerr << "tuna: error: cannot open input list: " << list_path << "\n";
            return false;
        }
        std::string line;
        while (std::getline(list_f, line))
            if (!line.empty()) cfg.input_files.push_back(line);
    } else {
        cfg.input_files = std::move(positionals);
    }

    if (cfg.input_files.empty()) {
        std::cerr << "tuna: error: no input files\n";
        return false;
    }

    // Auto-detect KFF output from .kff extension.
    if (!cfg.output_kff) {
        const auto& of = cfg.output_file;
        if (of.size() >= 4 && of.compare(of.size() - 4, 4, ".kff") == 0)
            cfg.output_kff = true;
    }

    if (cfg.k < 2 || cfg.k > 256) {
        std::cerr << "tuna: error: k-mer length (-k " << cfg.k
                  << ") must be in [2, 256]\n";
        return false;
    }

    // -m not given: pick it from k. Done here, after k is parsed, so the
    // order of the flags on the command line does not matter.
    if (cfg.l == 0) cfg.l = auto_m(cfg.k);

    if (cfg.l < 1 || cfg.l > 32) {
        std::cerr << "tuna: error: minimizer length (-m " << cfg.l
                  << ") must be in [1, 32]\n";
        return false;
    }

    if (cfg.l >= cfg.k) {
        std::cerr << "tuna: error: minimizer length (-m " << cfg.l
                  << ") must be strictly less than k-mer length (-k " << cfg.k << ")\n";
        return false;
    }

    if (cfg.num_threads == 0) {
        std::cerr << "tuna: error: number of threads (-t) must be > 0\n";
        return false;
    }

    return true;
}
