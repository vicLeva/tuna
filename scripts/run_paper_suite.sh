#!/usr/bin/env bash
# run_paper_suite.sh - every experiment the paper reports, in one invocation.
#
# Each bench_*.sh script measures one configuration. The paper's big-data table
# reports four of them (two k values against two memory budgets), which is why
# running the scripts once left that table incomplete. This driver runs each
# experiment over the configurations the paper actually needs, in increasing
# order of cost, and records what it ran.
#
# The steps run fastest first, so that a run stopped partway has finished as
# many experiments as possible. Measured *tuna-only* wall time of each, from
# the previous set of numbers. With KMC and FastK as well, expect roughly
# three times these, and more where FastK runs to its timeout:
#
#   ecoli_sort_hash 0.05 h  (10 E. coli genomes, -p2 sort vs -p2 hash, 3 rounds)
#   all_datasets    0.4 h   (per file, then each collection as a whole)
#   tara_hash       0.1 h   (the Tara collection again, every partition hashed)
#   coverage_sweep  1.6 h   (plus building the replicated read files)
#   big_data        4.0 h   (four configurations, about an hour each)
#   nsweep         47.0 h   (two passes over 18 partition counts)
#
# What each step feeds in the paper:
#   ecoli_sort_hash  the per-file remark that sorting and hashing cost the same
#                    on one bacterial genome (Phase 2 per file, either mode)
#   all_datasets     Fig. 4 (per file) and Fig. 5 (whole collections), Tab. 3
#   tara_hash        the Tara whole-collection time with every partition hashed
#   coverage_sweep   Fig. 2      nsweep  Fig. 3      big_data  Tab. 3
#
# Settings the paper uses, and which are therefore the defaults here:
#   - tuna runs under TUNA_RAM_MAIN (8 GB) in all_datasets and tara_hash, its
#     competitors under RAM_MAIN (256 GB). Every big_data configuration gives
#     all tools the same budget.
#   - coverage_sweep and nsweep (the Validation section) measure algorithm H
#     alone: TUNA_VALIDATION_ARGS="-p2 hash -gt 0", on TUNA_VALIDATION, a build
#     with plain zlib (-DTUNA_USE_ISAL=OFF). Unset, TUNA_VALIDATION falls back
#     on the main tuna binary.
#   - peak scratch disk is sampled (MEASURE_DISK=1), for the disk column of
#     Tab. 3. Set MEASURE_DISK= to turn it off.
#   - mkc has no memory budget (-M is a workspace size), so in big_data it runs
#     at the first budget of BIG_BUDGETS only.
#
# Everything is resumable: each script skips rows already in its CSV, so an
# interrupted suite can be restarted and picks up where it stopped. Stopping
# after a day therefore leaves everything but nsweep complete.
#
# Required:
#   (m is not a setting here: tuna derives it from k, which is what a user
#   gets and so what the paper measures. A plain build is what you want --
#   no -DTUNA_ALL_M, no -DFIXED_K.)
#   TUNA          tuna binary. A -DFIXED_K build only accepts its own k, so
#                 when the big-data matrix spans two k values, export
#                 TUNA_K27 and TUNA_K31 instead (or both, plus TUNA).
#   KMC, KMC_DUMP, FASTK, TABEX, MKC   required unless ONLY_TOOLS excludes
#                 them.
#
# Useful:
#   ROOT          output base, one CSV per experiment at its root
#   ONLY_TOOLS    which tools to run, among "tuna kmc fastk mkc". All four by
#                 default. Set it to "tuna"
#                 to refresh tuna alone and merge the competitor rows in from
#                 an earlier set afterwards.
#   ONLY_EXPES    subset of the step names below
#   BIG_KS        k values for the big-data matrix   [default: 31 27]
#   BIG_BUDGETS   memory budgets, GB, for it        [default: 256 8]
#
# Usage:
#   TUNA=/path/tuna TUNA_VALIDATION=/path/tuna_zlib KMC=... KMC_DUMP=... \
#   FASTK=... TABEX=... MKC=... bash run_paper_suite.sh

set -u

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Same defaults bench_common.sh uses, so the driver and the scripts it calls
# agree on where results and inputs live even when neither is set.
: "${BENCH_HOME:=$HOME/tuna_bench}"
: "${ROOT:=$BENCH_HOME/results}"
: "${DATA_ROOT:=$BENCH_HOME/data}"
export DATA_ROOT
: "${BIG_KS:=31 27}"
: "${BIG_BUDGETS:=256 8}"
: "${ONLY_TOOLS:=}"
: "${ONLY_EXPES:=}"

# The configuration the paper's figures read from the flat CSVs, and the one
# big-data configuration copied to $ROOT/big_data.csv for make_figures.R.
: "${K_MAIN:=31}"
: "${RAM_MAIN:=256}"
# tuna's own budget in all_datasets and tara_hash (Fig. 4 and 5).
: "${TUNA_RAM_MAIN:=8}"
# The Validation section's tuna: algorithm H alone, zlib build.
: "${TUNA_VALIDATION:=}"
: "${TUNA_VALIDATION_ARGS:=-p2 hash -gt 0}"
: "${TARA_HASH_ARGS:=-p2 hash -gt 0}"
: "${MEASURE_DISK=1}"
export MEASURE_DISK

# In execution order, cheapest first. These are the experiments the paper
# reports, and nothing else: the scaling, thread and m sweeps were dropped
# once the whole-collection pass of all_datasets replaced scaling and tuna
# started picking m itself.
STEPS="ecoli_sort_hash all_datasets tara_hash coverage_sweep big_data nsweep"

step_enabled() { [[ -z "$ONLY_EXPES" || " $ONLY_EXPES " == *" $1 "* ]]; }

# Mirrors tuna_for_k in bench_common.sh, for validating before spending hours.
tuna_for_k() {
    local v="TUNA_K$1"
    [[ -n "${!v:-}" ]] && { printf '%s\n' "${!v}"; return; }
    printf '%s\n' "${TUNA:-}"
}

# --- checks ----------------------------------------------------------------
err=0

# A typo in ONLY_EXPES would otherwise run nothing at all, silently.
for want in $ONLY_EXPES; do
    [[ " $STEPS " == *" $want "* ]] || {
        echo "[error] ONLY_EXPES: unknown step '$want'"
        echo "        known steps: $STEPS"
        err=1
    }
done

wants_tuna=1
[[ -n "$ONLY_TOOLS" && " $ONLY_TOOLS " != *" tuna "* ]] && wants_tuna=0

# Which k values this run needs a tuna binary for.
needed_ks="$K_MAIN"
if step_enabled big_data; then
    for k in $BIG_KS; do
        [[ " $needed_ks " == *" $k "* ]] || needed_ks="$needed_ks $k"
    done
fi

if (( wants_tuna )); then
    for k in $needed_ks; do
        tb=$(tuna_for_k "$k")
        if [[ -z "$tb" ]]; then
            echo "[error] no tuna binary for k=$k: set TUNA_K$k (or TUNA)"; err=1
        elif [[ ! -x "$tb" ]]; then
            echo "[error] not executable: $tb (k=$k)"; err=1
        else
            # A -DFIXED_K (or -DFIXED_M) build exits on any other k. Prove
            # this binary accepts this k on a few hundred bases now, rather
            # than discovering it after the cheap experiments have run.
            probe=$(mktemp -d)
            { echo ">probe"
              for _ in $(seq 1 40); do printf 'ACGTTGCAGGTCATAC'; done
              echo
            } > "$probe/p.fa"
            if ! "$tb" -k "$k" -t 1 -co -hp -w "$probe/w" \
                    "$probe/p.fa" /dev/null >/dev/null 2>"$probe/err"; then
                echo "[error] $tb cannot count k=$k:"
                sed 's/^/        /' "$probe/err" | head -3
                err=1
            fi
            rm -rf "$probe"
        fi
    done
fi

# Same for the competitors: better to hear about a missing binary now than
# once per step, after the first experiment has already started.
tool_wanted() { [[ -z "$ONLY_TOOLS" || " $ONLY_TOOLS " == *" $1 "* ]]; }
for pair in "kmc:KMC KMC_DUMP" "fastk:FASTK TABEX" "mkc:MKC"; do
    tool_wanted "${pair%%:*}" || continue
    for v in ${pair#*:}; do
        if [[ -z "${!v:-}" ]]; then
            echo "[error] $v is not set (needed by ${pair%%:*})"; err=1
        elif [[ ! -x "${!v}" ]]; then
            echo "[error] not executable: ${!v} ($v)"; err=1
        fi
    done
done

if [[ -n "$TUNA_VALIDATION" && ! -x "$TUNA_VALIDATION" ]]; then
    echo "[error] not executable: $TUNA_VALIDATION (TUNA_VALIDATION)"; err=1
fi

(( err )) && exit 1

mkdir -p "$ROOT" "$ROOT/run_logs"
VAL_TUNA="${TUNA_VALIDATION:-$(tuna_for_k "$K_MAIN")}"

# --- provenance ------------------------------------------------------------
INFO="$ROOT/RUN_INFO.txt"
{
    echo "run_paper_suite.sh"
    echo "started      : $(date -Is)"
    echo "host         : $(hostname)"
    echo "git          : $(cd "$HERE/.." && git rev-parse --short HEAD 2>/dev/null) $(cd "$HERE/.." && git rev-parse --abbrev-ref HEAD 2>/dev/null)"
    echo "m            : auto (tuna derives it from k)"
    echo "K_MAIN       : $K_MAIN   RAM_MAIN: ${RAM_MAIN}GB   TUNA_RAM_MAIN: ${TUNA_RAM_MAIN}GB"
    echo "validation   : $VAL_TUNA $TUNA_VALIDATION_ARGS"
    echo "tara_hash    : $TARA_HASH_ARGS"
    echo "MEASURE_DISK : ${MEASURE_DISK:-off}"
    [[ -n "${MKC:-}" ]] && echo "mkc          : $MKC ($(git -C "$(dirname "$MKC")" rev-parse --short HEAD 2>/dev/null))"
    echo "big matrix   : k={$BIG_KS} x ram={$BIG_BUDGETS}GB"
    echo "ONLY_TOOLS   : ${ONLY_TOOLS:-all}"
    echo "ONLY_EXPES   : ${ONLY_EXPES:-all}"
    for k in $needed_ks; do
        tb=$(tuna_for_k "$k")
        echo "tuna k=$k     : $tb ($(stat -c %y "$tb" 2>/dev/null | cut -d. -f1))"
    done
    echo "ROOT         : $ROOT"
    echo
} >> "$INFO"
echo "[suite] provenance appended to $INFO"

run_step() {
    local name="$1"; shift
    local log="$ROOT/run_logs/${name}.log"
    echo ""
    echo "######## $name  ($(date +%H:%M:%S))"
    if "$@" 2>&1 | tee -a "$log"; then
        echo "[suite] $name done"
    else
        echo "[suite] $name FAILED (see $log); continuing with the rest"
    fi
}

# --- the experiments, cheapest first ---------------------------------------
# all_datasets, nsweep and the coverage sweep are all single-configuration:
# one k, one budget, as the paper reports them.
if step_enabled ecoli_sort_hash && (( wants_tuna )); then
    run_step ecoli_sort_hash env ROOT="$ROOT" K="$K_MAIN" TUNA_RAM_GB="$TUNA_RAM_MAIN" \
        bash "$HERE/bench_ecoli_sort_hash.sh"
fi

if step_enabled all_datasets; then
    run_step all_datasets env ROOT="$ROOT" K="$K_MAIN" RAM_GB="$RAM_MAIN" \
        TUNA_RAM_GB="$TUNA_RAM_MAIN" ONLY_TOOLS="$ONLY_TOOLS" bash "$HERE/bench_all_datasets.sh"
fi

# Its own ROOT: the rows would otherwise collide with the default-mode ones.
if step_enabled tara_hash && (( wants_tuna )); then
    mkdir -p "$ROOT/tara_hash"
    run_step tara_hash env ROOT="$ROOT/tara_hash" K="$K_MAIN" RAM_GB="$RAM_MAIN" \
        TUNA_RAM_GB="$TUNA_RAM_MAIN" TUNA_ARGS="$TARA_HASH_ARGS" ONLY_TOOLS=tuna \
        ONLY_DATASETS=tara ONLY_PASS=all bash "$HERE/bench_all_datasets.sh"
fi

# The coverage sweep does not source bench_common.sh, so it takes ROOT, K and
# RAM_GB directly like the rest, but validates its own inputs.
if step_enabled coverage_sweep; then
    run_step coverage_sweep env ROOT="$ROOT" K="$K_MAIN" RAM_GB="$RAM_MAIN" \
        TUNA="$VAL_TUNA" TUNA_ARGS="$TUNA_VALIDATION_ARGS" \
        ONLY_TOOLS="$ONLY_TOOLS" bash "$HERE/bench_coverage_sweep.sh"
fi

# The big-data matrix: one sub-directory per configuration, because the CSV
# name is fixed per experiment. The main configuration is also copied to
# $ROOT/big_data.csv, which is where make_figures.R looks.
if step_enabled big_data; then
    for k in $BIG_KS; do
        tb=$(tuna_for_k "$k")
        if (( wants_tuna )) && [[ ! -x "${tb:-}" ]]; then
            echo "[suite] big_data k=$k skipped: no tuna binary (set TUNA_K$k)"
            continue
        fi
        first=1
        for ram in $BIG_BUDGETS; do
            sub="$ROOT/big_data_k${k}_ram${ram}"
            mkdir -p "$sub"
            # mkc ignores the budget: measure it once per k, at the first one.
            tools="${ONLY_TOOLS:-tuna kmc fastk mkc}"
            (( first )) || tools=$(printf '%s\n' $tools | grep -vx mkc | tr '\n' ' ')
            first=0
            [[ -z "${tools// /}" ]] && continue
            run_step "big_data_k${k}_ram${ram}" env ROOT="$sub" K="$k" \
                RAM_GB="$ram" TUNA="${tb:-}" \
                ONLY_TOOLS="$tools" bash "$HERE/bench_big_data.sh"
        done
    done
    main="$ROOT/big_data_k${K_MAIN}_ram${RAM_MAIN}/big_data.csv"
    if [[ -f "$main" ]]; then
        cp -f "$main" "$ROOT/big_data.csv"
        echo "[suite] k=$K_MAIN ram=${RAM_MAIN}GB copied to \$ROOT/big_data.csv for the figures"
    fi
fi

# Last by a wide margin: two passes over 18 partition counts on the two whole
# read collections, about as long as everything above it put together, twice.
if step_enabled nsweep; then
    run_step nsweep env ROOT="$ROOT" K="$K_MAIN" RAM_GB="$RAM_MAIN" \
        TUNA="$VAL_TUNA" TUNA_ARGS="$TUNA_VALIDATION_ARGS" \
        ONLY_TOOLS="$ONLY_TOOLS" bash "$HERE/bench_nsweep.sh"
fi

echo ""
echo "[suite] finished $(date -Is)"
echo "[suite] results in $ROOT"

# Row counts, not just file names. Every script skips a dataset it cannot find
# rather than failing, so a suite can run to the end having measured nothing at
# all, and an empty CSV looks exactly like a successful one from the outside.
total=0
while IFS= read -r f; do
    rows=$(( $(wc -l < "$f") - 1 ))
    (( rows < 0 )) && rows=0
    total=$(( total + rows ))
    printf '  %-34s %6d rows\n' "${f#"$ROOT"/}" "$rows"
done < <(find "$ROOT" -maxdepth 2 -name '*.csv' -not -name '*_kmer_stats.csv' | sort)

if (( total == 0 )); then
    echo ""
    echo "[suite] WARNING: every experiment measured nothing."
    echo "        The usual cause is DATA_ROOT not holding the expected tree."
    echo "        DATA_ROOT=$DATA_ROOT"
    echo "        Build it with 'DATA_ROOT=$DATA_ROOT bash fetch_data.sh', and"
    echo "        run 'TUNA=<binary> bash smoke_test.sh' to check the harness itself."
fi

echo "finished     : $(date -Is)" >> "$INFO"
echo "rows written : $total" >> "$INFO"
