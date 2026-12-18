# Changelog

## 1.6.0

### Behaviour changes
- **`-p2 auto` is the default** (was `hash`). Counts are identical in every mode, but the order of k-mers in the output differs from 1.5.x: sorted partitions are written in lexicographic order. Use `-p2 hash` to get the 1.5.x behaviour back.
- **Gzipped FASTQ input uses extra threads**: `-t / 2` decompression threads run on top of `-t` (see `-gt`). Use `-gt 0` to make `-t` the total thread count again.
- **`-co` no longer writes the output file.** In KFF mode it used to write it anyway.

### New
- **Sort-based phase 2** (`-p2 sort`). A partition is counted by radix sorting its k-mer occurrences and collapsing runs, as KMC 3 does, instead of inserting them into a hash table.
  - k-mers are binned by their top bits while the partition is read, and each bin is sorted in cache.
  - For k ≤ 32, each bin gets one adaptive radix pass followed by an insertion sort per bucket.
  - A dedicated fill loop reads the partition without the rolling hash or minimizer.
- **`-p2 auto`** chooses hash or sort for each partition:
  - sort when its estimated occurrences/distinct k-mers ratio is below `-p2r` (default 2.5) and its sort buffers fit the thread's share of RAM;
  - hash otherwise.
  
  The choice and its reasons are written next to the run statistics, even with `-hp`.
- **ISA-L gzip decompression**, about 1.5× faster than zlib-ng:
  - CMake uses an installed ISA-L, or else builds ISA-L 2.32.1 from source (Linux x86-64 with nasm ≥ 2.14, Linux AArch64), or else falls back to zlib;
  - controlled by `-DTUNA_USE_ISAL=AUTO|ON|OFF` and `-DTUNA_FETCH_ISAL`;
  - `tuna --version` reports the inflater in use.
- **`-gt <int>`** sets the number of gzip decompression threads for FASTQ input, on top of `-t`. Default `-t / 2`; `-gt 0` keeps decompression within `-t`. Phase 1 reports the thread split.
- **`TUNA_P2_PROFILE=1`** prints where phase 2 spends its time (fill, radix, collapse, write; CPU seconds summed over threads).

### Performance
- KFF output is written by a dedicated thread instead of under a global lock.
- **Faster hash phase 2.** Superkmers are counted into the hash table by rolling only the k-mer, as the sort path does, instead of also updating a rolling hash and the minimizer at every base. On 4 Gallus files at k = 31 with 8 threads, the table fill takes 26 % less CPU time and phase 2 goes from 20.9 to 16.8 s, at the same peak memory. Read sets and genome collections that go mostly through the hash table (Gallus, Human3, gut) gain the most. The whole-run timings below were measured before this change.
- At k = 31, 8 threads, `-ram 8`, whole runs against 1.5.2 (seconds):

  | dataset | 1.5.2 | 1.6.0 |
  |---|---|---|
  | Tara (12 fastq.gz) | 498 | 276 |
  | Gallus (12 fastq.gz) | 170 | 126 |
  | Human3 (36 fastq.gz) | 3576 | 2339 |
  | genome collections (ecoli, salmonella, gut, human) | | within noise of 1.5.2, human −6 % |

  Peak memory stays below 3 GB on the read sets.

### Fixes
- **Clearer error on empty gzip input.** A `.gz` file that decompresses to nothing (a valid empty archive, or a 0-byte file) was reported as `Cannot read: <path>`, as if it were an I/O failure. It is now `Empty file (no data after decompression): <path>`, like the `Empty file` error for plain input.
- **Truncated or corrupt gzip input is an error.** With the zlib back end, a truncated `.gz` was read up to the cut and counted with exit code 0. With either back end, a decompression error in the middle of a gzipped FASTA (or FASTQ with `-t` below 3) also ended the file silently. tuna now stops with `Truncated gzip file: <path>` or the decompression error.
- **Build on macOS with Homebrew LLVM**. kff-cpp-api 1.1 used `uint`, which the macOS SDK does not always define ([kff-cpp-api#25](https://github.com/Kmer-File-Format/kff-cpp-api/issues/25), fixed upstream in 1.2), and a plain `make` also built kff-cpp-api's own targets. tuna now uses kff-cpp-api 1.2 and leaves its targets out of the default build.

### Packaging and tests
- **Conda recipe**: builds with ISA-L (`isa-l` host dependency).
- **CI**: new job that builds ISA-L from source and checks gzipped FASTQ counts against plain FASTQ (`scripts/ci_gz_test.sh`). The test also checks that a truncated `.gz` fails with `Truncated` and an empty one with `Empty file`, as FASTA and FASTQ, through both gzip readers. The Linux job builds with `-DTUNA_USE_ISAL=OFF` and runs it too, so the test covers zlib as well as ISA-L.
- **CI on Linux AArch64 and macOS Apple Silicon**: default build with ISA-L, gz test, radix sort unit tests and `test_phase2_modes.sh`. On a build failure, compiler errors are copied to the job's annotations.
- **Unit tests** for the radix sort (`-DTUNA_BUILD_TESTS=ON`).
- **`scripts/test_phase2_modes.sh`** checks that hash, sort and auto give identical counts, and that they match KMC 3 when it is installed.

## 1.5.2

- The conda package uses the default build. The 1.5.1 package only accepted k in {21, 31, 51, 63, 127} and failed at k = 63 and 127 without `-m`.
- kff-cpp-api is pinned to v1.2 (37ce857). CMake configures `kff_io.hpp` only when upstream still ships the template.
- CI job for the conda build flags, and a conda section in the README.
- Scripts: one downloads the benchmark datasets (`scripts/fetch_data.sh`), and `scripts/smoke_test.sh` is new. Only the scripts behind the paper's numbers are kept.
- README: refreshed benchmarks, pipeline figure, citation.

## 1.5.1

- **`-march=native` is gated behind `TUNA_MARCH_NATIVE`** (on by default for source builds). The 1.4.0 and 1.5.0 conda packages had been built on an AVX-512 host and crashed with SIGILL on narrower CPUs; packaging now passes `-DTUNA_MARCH_NATIVE=OFF`.
- The conda package is built against zlib-ng, with unordered_dense declared as a source and a portable install step.
- `L1_CACHE_LINE_SIZE` defaults to 64 when the probe returns nothing.
