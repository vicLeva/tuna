# scripts/ — benchmark suite for the tuna paper

These are the scripts the published numbers come from, and only those: every
experiment here produces a figure or a table in the paper. The scaling, thread
and minimizer-length sweeps that earlier sets of numbers used were removed,
along with the ad-hoc scripts that preceded this directory.

## Layout

| file | what it measures | what it feeds in the paper |
|---|---|---|
| `fetch_data.sh` | nothing. Downloads the eight collections and writes the `fof.list` files the rest of the directory reads | — |
| `run_paper_suite.sh` | **every experiment the paper reports, in one invocation.** Runs the big-data matrix over both k values and both budgets. | all of the below |
| `bench_common.sh` | shared machinery: tool runners, timing, guards. Sourced, not run. | — |
| `bench_all_datasets.sh` | one file at a time, then each collection whole, across five collections (tuna, KMC, FastK, mkc) | `fig:all_datasets` and `fig:all_datasets_full`; with `-p2 hash`, the hashed-only Tara time |
| `bench_big_data.sh` | the two large read sets, whole (tuna, KMC, FastK, mkc) | `tab:big_data` |
| `bench_ecoli_sort_hash.sh` | 10 E. coli genomes one at a time, `-p2 sort` against `-p2 hash`, 3 rounds (tuna only) | the per-file remark that sorting and hashing cost the same on one genome |
| `bench_coverage_sweep.sh` | coverage 1x-100x on one read set (tuna, KMC) | `fig:coverage` |
| `bench_nsweep.sh` | partition count `-n` = 2^5..2^21: timings and table stats via `-dbg`, at every `n` (tuna only) | `fig:nsweep` |
| `kmer_stats.sh` | count statistics from a kept KMC database | the per-collection columns of `tab:datasets` |
| `smoke_test.sh` | nothing. Runs every experiment on tiny synthetic inputs to check the harness is wired up | — |

| `figures/make_fig23.py` | nothing. Draws Fig. 2 and 3 from `coverage_sweep.csv`, `nsweep.csv`, `nsweep_parts.csv` | `fig:coverage`, `fig:nsweep` |
| `figures/make_fig45.py` | nothing. Draws Fig. 4 and 5 from `all_datasets.csv` | `fig:all_datasets`, `fig:all_datasets_full` |
| `figures/make_tab3.py` | nothing. Prints the LaTeX body of Tab. 3, and the ratios the text quotes, from the `big_data_k*_ram*` CSVs | `tab:big_data` |

`fig:overview` is a hand-drawn schematic and comes from no script. See
[Figures and Tab. 3](#figures-and-tab-3) for how to build the rest.

## Start here

The full suite takes days and needs hundreds of gigabytes of input, so check
the harness first on synthetic data. This takes about a minute and needs only
a tuna binary:

```bash
cmake -S .. -B ../build -DCMAKE_BUILD_TYPE=Release
cmake --build ../build --target tuna -j$(nproc)

TUNA=../build/tuna bash smoke_test.sh
```

It builds a miniature copy of the dataset tree described below, runs every
experiment against it, and checks that each produced rows with `status=ok`. It
says nothing about performance, since the inputs are a few hundred kB of random
sequence. It answers only "is my setup correct", which is the question worth
settling before starting a two-day run. Once it passes, `fetch_data.sh` below
downloads the real collections.

## Input data

`fetch_data.sh` downloads every collection and writes the file lists the other
scripts read. Start with the plan, which downloads nothing:

```bash
DATA_ROOT=/scratch/collections bash fetch_data.sh
```

It prints what each collection costs and waits for a yes. The whole set is
about 800 GB and 614 GB of that is one collection, so narrowing it is usually
the right move:

```bash
# the two cheapest, ~25 GB
ONLY_DATASETS="ecoli gut" YES=1 bash fetch_data.sh

# everything bench_all_datasets.sh needs, ~190 GB
ONLY_DATASETS="ecoli salmonella gut human tara" YES=1 bash fetch_data.sh

# the coverage sweep's one file, 2.5 GB
ONLY_DATASETS="humanr" YES=1 bash fetch_data.sh
```

Every download resumes. A file already there at its full size is skipped, a
partial one is continued, and re-running after an interruption or after
widening `ONLY_DATASETS` costs only what is missing. Other settings:

| variable | effect |
|---|---|
| `DATA_ROOT` | where the tree goes (default `$BENCH_HOME/data`) |
| `ONLY_DATASETS` | subset of `ecoli salmonella gut human tara gallus human3 humanr` |
| `JOBS` | parallel downloads, default 4 |
| `YES=1` | skip the confirmation |
| `MANIFEST_ONLY=1` | resolve every URL into `$DATA_ROOT/urls.tsv` and download nothing, for handing the list to a transfer tool |
| `FOF_ONLY=1` | rebuild the file lists from what is already on disk |
| `KEEP_ARCHIVES=1` | keep the Ecoli and HumGut archives after extraction |
| `N_SALMONELLA`, `N_GUT`, `N_HUMAN` | how much of the three large public sets to take (25000, 10000, 30 samples) |

Two of the eight collections cannot be reproduced exactly any more, and the
script says so when it runs: HumGut v1 has been replaced by HumGut2 on its
server, so the Gut genomes are not the same 10000, and the record of which 30
HPRC samples made up Human is incomplete, so it takes the first 30. The other
six are named accessions or a single archive and come back identical. The
Salmonella subset is recovered exactly, by intersecting the ENA 661k
collection with ENA's Salmonella enterica samples and taking the first 25000
in sorted order, which starts at `SAMD00002684` as the paper's run did.

The tree it builds is what every script looks for, and the directory names
matter:

```
$DATA_ROOT/
  dataset_genome_ecoli/fof.list            Ecoli        assemblies, gz
  dataset_genome_human/fof.list            Human        assemblies, gz
  dataset_pangenome_salmonella/fof.list    Salmonella   per-file sample
  dataset_pangenome_salmonella/fof_150k.list            whole collection
  dataset_metagenome_gut/fof.list          Gut          assemblies, gz
  dataset_metagenome_tara/fof.list         Tara         reads, gz
  dataset_reads_gallus/fof.list            Gallus       reads, gz
  dataset_reads_human3/fof.list            Human3       reads, gz
  dataset_reads_humanr/SRR622461_1.fastq.gz  HumanR, the coverage sweep's source
```

Each `fof.list` is a newline-separated list of absolute paths. A dataset whose
`fof.list` is missing is skipped with a `[skip]` line rather than failing the
run, so a partial tree measures whatever it has. The main
[README](../README.md#datasets) says where each collection comes from and how
many files the paper takes from it. Salmonella is the one collection reading a
different list in each pass, the per-file sample from `fof.list` and the whole
collection from `fof_150k.list`.

## Running

```bash
export BENCH_HOME=/scratch/tuna_bench     # results and data live under here
export DATA_ROOT=/scratch/collections     # the tree fetch_data.sh built
export TUNA=../build/tuna
export KMC=.../kmc  KMC_DUMP=.../kmc_dump
export FASTK=.../FastK  TABEX=.../Tabex
export MKC=.../mkc                        # github.com/iczelia/mkc
export TUNA_VALIDATION=../build_zlib/tuna # see "Settings the paper uses"

bash run_paper_suite.sh                   # every tool, every experiment

ONLY_TOOLS=tuna bash run_paper_suite.sh   # refresh tuna alone
```

`ROOT` defaults to `$BENCH_HOME/results` and `DATA_ROOT` to `$BENCH_HOME/data`,
with `BENCH_HOME` itself defaulting to `~/tuna_bench`, so the scripts run
anywhere without editing. The paper's numbers were produced with both pointed
into a cluster scratch filesystem.

`run_paper_suite.sh` is the entry point. Each `bench_*.sh` measures a single
configuration, and the paper's big-data table reports four of them (two k
values against two memory budgets), which is why running the scripts once each
leaves that table incomplete. The driver runs every experiment over the
configurations the paper needs, cheapest first, so a run stopped partway has
finished as many experiments as possible. Measured tuna-only cost of each:

| step | wall time |
|---|---|
| `ecoli_sort_hash` | 3 min |
| `all_datasets` | 0.2 h |
| `tara_hash` | 5 min, into `$ROOT/tara_hash/` |
| `coverage_sweep` | 1.6 h, plus building the replicated read files |
| `big_data` | 4.0 h, four configurations |
| `nsweep` | 47.0 h, two passes over 18 partition counts |

Stopping after a day leaves everything but `nsweep` done, and `nsweep` is
worth starting only when the node is free for a while.

It runs every tool by default (an empty `ONLY_TOOLS`). `ONLY_TOOLS=tuna`
refreshes tuna alone, and the competitor rows are then merged in from an
earlier set: the figure scripts take each tool's CSV separately for that.
It writes `$ROOT/RUN_INFO.txt` recording m, the k values, the binaries and the
commit, so a set of numbers can be traced back to how it was produced.

There is no `M` setting. tuna derives the minimizer length from `k`, which is
what a user gets and therefore what the paper measures, so every experiment is
automatically on the same one. `FORCE_M` overrides it for a one-off and needs a
`-DTUNA_ALL_M=ON` build.

### Settings the paper uses

These are the driver's defaults, so a plain `run_paper_suite.sh` reproduces
them. A script run on its own does not apply them.

- **Memory.** In `all_datasets` and `tara_hash`, tuna runs under 8 GB
  (`TUNA_RAM_MAIN`, passed as `TUNA_RAM_GB`) and its competitors under 256 GB
  (`RAM_MAIN`, passed as `RAM_GB`). In `big_data` every tool gets the same
  budget, which is what the table compares.
- **Validation section.** `coverage_sweep` and `nsweep` measure algorithm H
  alone, every partition hashed and gzip inflation within `-t`
  (`TUNA_VALIDATION_ARGS="-p2 hash -gt 0"`), on a build with plain zlib:

  ```bash
  cmake -S .. -B ../build_zlib -DCMAKE_BUILD_TYPE=Release -DTUNA_USE_ISAL=OFF
  cmake --build ../build_zlib --target tuna -j$(nproc)
  export TUNA_VALIDATION=$PWD/../build_zlib/tuna
  ```

  Without `TUNA_VALIDATION` these two steps run on the main binary.
- **Tara, hashed only.** `tara_hash` counts the Tara collection again with
  `TARA_HASH_ARGS="-p2 hash -gt 0"`, into `$ROOT/tara_hash/all_datasets.csv`.
- **Everything else** runs tuna as a user gets it: no `-p2`, no `-gt`, so
  phase 2 picks sort or hash per partition and gzipped FASTQ gets `-t/2` extra
  inflate threads.
- **Disk.** `MEASURE_DISK=1`, so `peak_disk_mb` is filled for every tool (the
  last column of Tab. 3). `MEASURE_DISK=` turns it off.
- **mkc** has no memory budget (its `-M`, `MKC_M`, sizes a workspace and is
  left at its default, 6400 MiB). In `big_data` it runs at the first budget of
  `BIG_BUDGETS` only, once per k.

The individual scripts still run standalone and in any order:

```bash
bash bench_all_datasets.sh
bash bench_big_data.sh           # one (k, budget); the driver covers all four
bash bench_nsweep.sh
bash bench_coverage_sweep.sh
bash bench_ecoli_sort_hash.sh
```

### Use a plain build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --target tuna -j$(nproc)
```

No `-DTUNA_ALL_M`, no `-DFIXED_K`. The scripts pass no `-m`, so tuna derives it
from k exactly as it does for a user, and that is what the paper reports. At
k=31 that is m=17, at k=27 m=13.

Anything run with `FORCE_M` is the exception, since it sets `-m` itself and so
needs `-DTUNA_ALL_M=ON`. To sweep m at a single k, add `-DFIXED_K` as well: the
two switches are orthogonal, the first picks which k, the second whether every
m is available.

### One tuna binary per k

A build made with `-DFIXED_K=<k>` exits on any other k, so the big-data matrix
spanning k=31 and k=27 needs one build each:

```bash
cmake -S . -B build_k31 -DCMAKE_BUILD_TYPE=Release -DFIXED_K=31
cmake -S . -B build_k27 -DCMAKE_BUILD_TYPE=Release -DFIXED_K=27
export TUNA_K31=$PWD/build_k31/tuna TUNA_K27=$PWD/build_k27/tuna
```

`TUNA_K<k>` takes precedence over `TUNA`, which on its own is enough for a
default build, since that carries the whole dispatch table. The driver proves
each binary can actually count at the requested (k, m) on a few hundred bases
before starting, rather than failing hours in.

### Output modes

Only each tool's native binary output is measured now. The paper no longer
reports the ASCII totals, and that pass repeats the same counting work with
TSV formatting on top, roughly doubling the cost of the suite. `ONLY_MODES`
defaults to `bin`, and `ONLY_MODES="bin ascii"` measures both again. In
`bench_coverage_sweep.sh` the equivalent line is the commented-out `PASSES`.
What the two modes mean, and why each tool is timed the way it is, is in
[The two output modes](#the-two-output-modes) below.

### Overrides

Results land in `$ROOT`, one CSV per experiment.

| variable | what it does |
|---|---|
| `BENCH_HOME` | base for `ROOT` and `DATA_ROOT` when neither is set (default `~/tuna_bench`) |
| `ROOT` | where CSVs, logs and scratch go |
| `DATA_ROOT` | root of the input tree ([Input data](#input-data)) |
| `TUNA`, `TUNA_K<k>` | tuna binary, optionally one per k ([One tuna binary per k](#one-tuna-binary-per-k)) |
| `K`, `THREADS`, `RAM_GB` | the configuration passed to every tool |
| `TUNA_RAM_GB` | tuna's own `-ram` when it must differ from `RAM_GB` (default `RAM_GB`) |
| `TUNA_ARGS` | extra tuna options appended to every tuna run, e.g. `-p2 hash -gt 0` |
| `MKC`, `MKC_M` | mkc binary, and its `-M` workspace in MiB (default: mkc's own) |
| `TIMEOUT_S`, `FASTK_TIMEOUT_S` | per-run limit, 6 h; FastK's defaults to `TIMEOUT_S` |
| `ONLY_TOOLS` | subset of `tuna kmc fastk mkc` |
| `ONLY_MODES` | subset of `bin ascii` |
| `ONLY_DATASETS` | subset of one experiment's datasets |
| `MAX_FILES` | cap on files per dataset |
| `FORCE_M` | pass an explicit `-m` instead of letting tuna derive it from k. Needs a `-DTUNA_ALL_M=ON` build |
| `KEEP_OUTPUT` | preserve binary results ([Keeping outputs](#keeping-outputs)) |
| `KMC_TOOLS` | enables the per-input k-mer statistics |
| `MEASURE_DISK` | sample peak scratch size into `peak_disk_mb`; off in the scripts, on in the driver |
| `ONLY_EXPES`, `BIG_KS`, `BIG_BUDGETS`, `K_MAIN`, `RAM_MAIN`, `TUNA_RAM_MAIN`, `TUNA_VALIDATION`, `TUNA_VALIDATION_ARGS`, `TARA_HASH_ARGS` | driver only ([Settings the paper uses](#settings-the-paper-uses)) |

## k-mer statistics

Set `KMC_TOOLS` and every experiment also describes each input it measures, in
`$ROOT/<experiment>_kmer_stats.csv`:

```
dataset,key,label,distinct_kmers,total_kmers,singletons,pct_singletons,
mean_count,median_count,p99_count,max_count,cov_peak,top1pct_mass_pct,gini
```

- `singletons` — k-mers seen exactly once: mostly sequencing error in reads,
  near zero in assemblies
- `cov_peak` — most common count above 1, i.e. the coverage mode
- `top1pct_mass_pct`, `gini` — how skewed the count distribution is

This costs a few seconds per point and no extra disk. The numbers come from the
count histogram of the database the KMC run just built, taken before that
database is deleted; the histogram is a few hundred kB whatever the input size,
while an ASCII dump would be ~40 bytes per distinct k-mer — hundreds of GB on
the big read sets — and a pass over it would take hours to yield the same
figures. Histograms are kept under `$ROOT/hist/<experiment>/`.

Statistics need a KMC run, so they are not produced when `ONLY_TOOLS=tuna`.

`max_count` and the quantiles are capped at 10^6 occurrences (`-cx1000000`),
which is far above anything these datasets reach but matters if the number is
ever quoted as an absolute.

### Keeping outputs

Runs delete their output as soon as it is measured. `KEEP_OUTPUT=<dir>`
preserves the **binary** results instead — the KMC database and tuna's KFF:

```bash
KEEP_OUTPUT=$ROOT/kept bash bench_big_data.sh
KMC_TOOLS=.../kmc_tools bash kmer_stats.sh $ROOT/kept/*.kmc_pre
```

ASCII output is never kept, for the size reason above. `kmer_stats.sh` re-runs
the same analysis on databases kept this way.

Every experiment is independent and **resumable**: re-running a script only
fills the gaps in its own CSV, so one experiment can be redone without
disturbing the others.

## The two output modes

Timings are only comparable within a mode.

| mode | meaning |
|---|---|
| `bin` | the tool's own binary output: tuna KFF, KMC `.kmc_pre`/`.kmc_suf`, FastK `.ktab`, the mkc index |
| `ascii` | a plain-text k-mer/count table |

The tools reach ASCII differently, which is why they are timed differently:

- **tuna** writes ASCII directly, in one pass, so it gets **two separate runs**
  (one KFF, one TSV). Its ASCII cost is `ascii_wall - bin_wall`.
- **KMC** writes a binary DB and `kmc_dump` converts it: one KMC run plus a
  separately timed dump, `ascii_wall = kmc + dump`.
- **FastK** writes a `.ktab` and `Tabex -A` converts it: same shape as KMC.
- **mkc** builds its queryable index and `mkc dump` converts it: same shape
  again. The index size goes to `<experiment>_mkc_index_sizes.csv`.

So `dump_s` holds the conversion step alone for KMC, FastK and mkc, and is empty for
tuna, where the equivalent quantity is the difference between its two runs.

There is deliberately no count-only mode: two measurements per tool are enough
to isolate the price of ASCII, and a third would add ~50 % machine time.

## CSV schema

```
dataset,key,label,tool,mode,wall_s,rss_mb,phase1_s,phase2_s,dump_s,
unique_kmers,total_kmers,status,peak_disk_mb
```

- `key` — the experiment's independent variable: file index (`all_datasets`)
  or number of input files (`big_data`).
- `label` — free text: the file name in `all_datasets`, empty elsewhere.
- `phase1_s` / `phase2_s` — tuna's own phases; KMC's 1st/2nd stage; empty for
  FastK, which reports no equivalent breakdown; mkc's `count=` and `assemble=`
  stages, which are not phases 1 and 2 in tuna's sense (the paper writes n/a).
- `status` — `ok`, `fail`, or `timeout`.
- `peak_disk_mb` — peak size of the tool's own scratch directory, sampled
  every `DU_INTERVAL` s when `MEASURE_DISK` is set; empty otherwise.

Empty means *not measured*, never zero.

## Figures and Tab. 3

From the `ROOT` of a suite run (matplotlib needed):

```bash
python3 figures/make_fig23.py --root $ROOT --out-cov fig2_coverage.pdf --out-nsweep fig3_nsweep.pdf
python3 figures/make_fig45.py --root $ROOT --out-per-file fig4_per_file.pdf --out-collection fig5_whole_collection.pdf
python3 figures/make_tab3.py  --root $ROOT > tab3_rows.tex     # ratios on stderr
```

After a tuna-only refresh, point each tool at the CSV that holds it:
`make_fig23.py --cov-tuna ... --cov-kmc ...`, `make_fig45.py --tuna-csv ...
--competitors-csv ... --mkc-csv ...`. `make_tab3.py` reads
`$ROOT/big_data_k<k>_ram<budget>/big_data.csv`, so merge rows into those
files first. The hashed-only Tara time is the `wall_s` of
`$ROOT/tara_hash/all_datasets.csv`, and the E. coli Phase 2 means are printed
by `bench_ecoli_sort_hash.sh` itself.

## Failure handling

Every run is wrapped in `timeout`. FastK is known to **hang** rather than fail
on certain file-count/thread-count combinations — it spins in `Scan_All_Input`
and never returns — so hangs are capped and recorded as `timeout`, while any
other non-zero exit is `fail`. Keeping the two distinct matters: a hang and a
crash say different things about a tool.

`Tabex` crashes on a large share of FastK tables. When it does, the `bin` row
still stands and only the `ascii` row is marked failed.

Failed rows are written, not dropped. "FastK cannot do this" is a result.

## bench_coverage_sweep.sh

Kept for provenance, **not** to be re-run: it is the exact script behind
the coverage-sweep results produced 2026-08-28. It stands apart from
the rest on purpose — it does not source `bench_common.sh`, and its default
`ROOT` still points at `expes_tuna/coverage_sweep` — because editing it would
break the correspondence between the script and those results.

It also differs in design, for reasons specific to that experiment: one full
pass per tool rather than per input, and level files built incrementally
(`mv` + append one source copy), so each level is written once and only one
level file exists at a time.

## bench_nsweep.sh

Partition-count sweep on the two large read sets (`gallus`, `human3`), tuna
only. `-n` is rounded up to a power of two by tuna itself, so
`n = 2^5, 2^6, ..., 2^21` (plus `auto`, the value tuna picks with no `-n`) is
the entire reachable search space — nothing finer exists between two
consecutive powers of two.

Unlike every other script here, this takes **one tuna binary per run** with no
tool comparison: the question is how tuna's own partition count trades off
against its own table, not tuna vs KMC vs FastK. To compare branches (say
kache-hash vs unordered_dense), run it once per build with a different `TUNA`
and `ROOT` each time and diff the CSVs afterwards.

Each `n` gets two passes, writing two different CSVs, because they answer
different questions:

- **pass 1, timing** — every `n` in `$NS`. Measures wall time, phase1/phase2,
  and peak RSS. Output is always `.kff` (bin): the sweep is about
  partitioning and counting cost, not output format. Written to
  `$ROOT/nsweep.csv`.
- **pass 2, table stats** — every `n` in `$DBG_NS`, which **defaults to all of
  `$NS`**, run with `-dbg`. This makes tuna emit `debug_table_stats.csv`
  (one row per partition: `init_sz`, `table_cap`, `n_inserted`, `n_unique`,
  `load_factor`, `n_resizes`) and `debug_resize_events.csv` (one row per
  resize), copied to `$ROOT/dbg/<dataset>_n<n>/` and aggregated into
  `$ROOT/nsweep_parts.csv` (mean/median/min/max unique k-mers per partition,
  mean init size and capacity, mean load factor, total resizes). `-dbg`'s
  bookkeeping perturbs wall time, so **pass 2's own timings are not comparable
  to pass 1's** — it exists to look inside the tables, not to race them, which
  is why it is a separate run rather than `-dbg` on the timed one. Because
  `$DBG_NS` defaults to `$NS`, **every `n` costs two full runs of the
  workload**; set `DBG_NS` to a subset to sample the statistics more coarsely
  (they move smoothly between points), or to the empty string to skip pass 2.

Table layout is branch-specific — kache-hash quotients the key out of the
bucket address, unordered_dense and absl::flat_hash_map store it in full — so
`table_cap` means whatever that branch calls capacity/bucket_count, and
converting it to bytes per partition needs a branch-aware constant applied at
analysis time, not inside the script. A branch whose table does not track
resizes (unordered_dense's `resize_log()` is a stub) will always show
`n_resizes = 0`: that is a property of the table, not a failed measurement.

Resumable per `(dataset, n)`, independently for each pass, same as everything
else here — an interrupted sweep restarts at the exact missing measurement,
including the case where a point has its timing row but not yet its stats row.
Default grid is 18 points x 2 datasets x 2 passes = 72 tuna runs; narrow `NS`
or `DBG_NS` for a faster first signal, and the full run will skip whatever is
already in the CSVs.

## Notes

- **FastK input names**: FastK dispatches on file extension and does not accept
  `.fna`, so inputs are exposed through a symlink farm under `$ROOT/fastk_links`.
  The real data is never touched.
- **Minimizer length** is never passed: tuna derives it from k. The big-data
  table therefore spans two values, m=17 at k=31 and m=13 at k=27, which is
  what a user of those k actually gets. `FORCE_M` overrides it for a one-off,
  against a `-DTUNA_ALL_M=ON` build.
