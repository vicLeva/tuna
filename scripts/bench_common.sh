#!/usr/bin/env bash
# bench_common.sh - shared machinery for the tuna paper benchmarks.
#
# Sourced by every bench_*.sh in this directory. Not runnable on its own.
#
# ---------------------------------------------------------------------------
# What is measured
# ---------------------------------------------------------------------------
# Two output modes per tool, so the cost of writing ASCII can be isolated:
#
#   bin    the tool's own binary output   (tuna KFF, KMC .kmc_pre/.kmc_suf,
#                                          FastK .ktab, mkc index)
#   ascii  a plain-text k-mer/count table (TSV)
#
# The tools reach ASCII differently, and that shapes how they are timed:
#
#   tuna   writes ASCII directly, in a single pass. It therefore needs TWO
#          separate runs - one producing KFF, one producing TSV - and the
#          ASCII cost is (ascii_wall - bin_wall).
#   KMC    writes a binary DB, then kmc_dump converts it. ONE kmc run plus a
#          separately timed kmc_dump: ascii_wall = kmc_wall + dump_wall.
#   FastK  writes a .ktab table, then Tabex converts it. Same shape as KMC:
#          ascii_wall = fastk_wall + tabex_wall.
#
#   mkc    writes its queryable index, then `mkc dump` converts it. Same
#          shape as KMC: ascii_wall = build_wall + dump_wall.
#
# So for KMC, FastK and mkc the `dump_s` column holds the conversion step on
# its own; for tuna it is empty and the equivalent quantity is ascii - bin.
#
# ---------------------------------------------------------------------------
# CSV schema (one file per experiment)
# ---------------------------------------------------------------------------
#   dataset,key,label,tool,mode,wall_s,rss_mb,phase1_s,phase2_s,dump_s,
#   unique_kmers,total_kmers,status
#
#   key    the experiment's independent variable: file index (all_datasets),
#          number of input files (scaling, big_data) or thread count
#          (thread_sweep).
#   label  free text for that point; the file name in all_datasets, empty
#          elsewhere.
#   phase1_s / phase2_s
#          tuna: its own phase1/phase2. KMC: 1st/2nd stage. FastK: empty,
#          it reports no equivalent breakdown. mkc: its own count= and
#          assemble= times, which are not phases 1 and 2 in tuna's sense.
#   status ok | fail | timeout. Rows are always written, including failures:
#          "FastK cannot do this" is a result and must survive into the CSV.
#
# ---------------------------------------------------------------------------
# Failure handling
# ---------------------------------------------------------------------------
# Every run is wrapped in `timeout`, because FastK is known to hang outright
# on some file-count/thread-count combinations (it spins in Scan_All_Input and
# never returns). A run killed by the timeout is recorded as `timeout`; any
# other non-zero exit is `fail`. The two are kept distinct: a hang and a crash
# say different things about a tool.
#
# Tabex crashes on a large fraction of FastK tables. When that happens the
# `bin` row still stands and only the `ascii` row is marked failed.

set -uo pipefail
export LC_ALL=C LANG=C

# ---------------------------------------------------------------------------
# Configuration (override from the environment)
# ---------------------------------------------------------------------------
: "${TUNA:=}"                # required
: "${KMC:=}"                 # required
: "${KMC_DUMP:=}"            # required
: "${FASTK:=}"               # required only by experiments that use FastK
: "${TABEX:=}"
: "${MKC:=}"                 # required only by experiments that use mkc
: "${MKC_M:=}"               # mkc workspace -M in MiB; empty = mkc's default (6400)
: "${KMC_TOOLS:=}"           # optional: enables per-input k-mer statistics

# Where results go, and where the input collections live. Both default to a
# directory under $HOME so a fresh checkout runs anywhere, and both are meant
# to be overridden: the paper's numbers were produced with ROOT and DATA_ROOT
# pointing into a cluster scratch filesystem. DATA_ROOT must hold the tree
# described in README.md ("Input data"); smoke_test.sh builds a tiny valid one.
: "${BENCH_HOME:=$HOME/tuna_bench}"
: "${ROOT:=$BENCH_HOME/results}"
: "${DATA_ROOT:=$BENCH_HOME/data}"

: "${K:=31}"
: "${THREADS:=8}"
: "${RAM_GB:=256}"
# TUNA_RAM_GB  tuna's own -ram, when it must differ from the budget given to
#              the competitors. The paper's Fig. 4 and 5 run tuna under 8 GB
#              against KMC and FastK under 256 GB. Defaults to RAM_GB.
: "${TUNA_RAM_GB:=$RAM_GB}"
# TUNA_ARGS    extra tuna options, word-split and appended to every tuna run,
#              for instance "-p2 hash -gt 0" (every partition hashed, gzip
#              inflation within -t), which is how the paper's Validation
#              section and its hash-only tara figure were measured.
: "${TUNA_ARGS:=}"
read -r -a TUNA_EXTRA <<< "$TUNA_ARGS"

: "${TIMEOUT_S:=21600}"      # 6 h per run, all tools

# --- overrides, mainly for side experiments -------------------------------
# FORCE_M    pass an explicit -m instead of letting tuna choose from k. Only
#            works against a -DTUNA_ALL_M=ON build; a default build carries
#            one m per k and rejects anything else.
#            everywhere (for choosing m by comparing whole experiments).
# ONLY_DATASETS space-separated subset of an experiment's datasets to run.
#            Lets one experiment be split across invocations, for instance to
#            give each dataset its own timeout.
# ONLY_TOOLS space-separated subset of "tuna kmc fastk mkc" to actually run.
# MAX_FILES  cap on how many files a dataset contributes, where the
#            experiment iterates over files.
: "${FORCE_M:=}"
# The -m argument every script passes to tuna: nothing at all by default, so
# tuna derives m from k, which is what a user gets and so what the paper
# measures. FORCE_M fills it in, for a -DTUNA_ALL_M build.
MFLAG=()
[[ -n "$FORCE_M" ]] && MFLAG=(-m "$FORCE_M")
: "${ONLY_TOOLS:=}"
: "${ONLY_DATASETS:=}"
: "${MAX_FILES:=0}"
# ONLY_MODES  subset of "bin ascii" to measure. Defaults to bin alone: the
#             paper no longer reports the ASCII totals, and the ascii run
#             repeats the same counting work with TSV formatting on top, so it
#             roughly doubles the cost of the suite for a number nothing reads.
#             Set ONLY_MODES="bin ascii" to measure both again.
: "${ONLY_MODES:=bin}"
# KEEP_OUTPUT  directory in which to preserve the BINARY output of each run
#              instead of deleting it (KMC .kmc_pre/.kmc_suf, tuna .kff).
#              ASCII output is never kept: it is ~40 bytes per distinct k-mer
#              against ~5 for binary, which runs to hundreds of GB on the big
#              read sets. Everything a k-mer histogram can tell you is already
#              in the binary DB - see scripts/kmer_stats.sh.
: "${KEEP_OUTPUT:=}"

# MEASURE_DISK  sample peak scratch-directory size while each tool runs, into
#               the peak_disk_mb column. Off by default: the sampler walks the
#               scratch tree every DU_INTERVAL seconds, which on a disk-mode
#               run with tens of thousands of partition files is real I/O and
#               could move the timings this suite exists to measure. Turn it on
#               for a dedicated pass when you want RAM and disk side by side.
: "${MEASURE_DISK:=}"
: "${DU_INTERVAL:=5}"
# FastK gets a shorter leash than the others. It has never completed a gallus
# run, so at the 6 h limit the suite spent about 30 h waiting on runs that
# were always going to be killed.
#
# 2 h is safe for binary output: the longest FastK bin run that ever finished
# took 5515 s (human3, k=27, 8 GB), so there is 1.3x of headroom. It is NOT
# safe with ascii: that path peaked at 7184 s on the same input and would be
# killed here. Raise this if you re-enable ONLY_MODES=ascii.
: "${FASTK_TIMEOUT_S:=7200}"

WORK="$ROOT/work"; AUX="$ROOT/aux"; LINKS="$ROOT/fastk_links"

# ---------------------------------------------------------------------------
# Setup / validation
# ---------------------------------------------------------------------------
# args: <experiment name> <"tool tool ..."> - the tools this experiment needs
bench_init() {
    EXPERIMENT="$1"; TOOLS_USED="$2"
    CSV="$ROOT/${EXPERIMENT}.csv"
    AUX="$ROOT/aux/$EXPERIMENT"

    # Only demand the binaries that will actually be used.
    [[ -n "$ONLY_TOOLS" ]] && TOOLS_USED="$ONLY_TOOLS"

    local err=0 v tb
    if [[ "$TOOLS_USED" == *tuna* ]]; then
        tb=$(tuna_for_k "$K")
        [[ -z "$tb" ]] && { echo "[error] TUNA is not set (nor TUNA_K$K)"; err=1; }
        [[ -n "$tb" && ! -x "$tb" ]] && { echo "[error] not executable: $tb"; err=1; }
    fi
    if [[ "$TOOLS_USED" == *kmc* ]]; then
        for v in KMC KMC_DUMP; do
            [[ -z "${!v}" ]] && { echo "[error] $v is not set"; err=1; }
            [[ -n "${!v}" && ! -x "${!v}" ]] && { echo "[error] not executable: ${!v}"; err=1; }
        done
    fi
    if [[ "$TOOLS_USED" == *fastk* ]]; then
        for v in FASTK TABEX; do
            [[ -z "${!v}" ]] && { echo "[error] $v is not set (needed by $EXPERIMENT)"; err=1; }
            [[ -n "${!v}" && ! -x "${!v}" ]] && { echo "[error] not executable: ${!v}"; err=1; }
        done
    fi
    if [[ "$TOOLS_USED" == *mkc* ]]; then
        [[ -z "$MKC" ]] && { echo "[error] MKC is not set (needed by $EXPERIMENT)"; err=1; }
        [[ -n "$MKC" && ! -x "$MKC" ]] && { echo "[error] not executable: $MKC"; err=1; }
    fi
    (( err )) && exit 1

    if ! mkdir -p "$ROOT" "$WORK" "$AUX" "$LINKS" 2>/dev/null; then
        echo "[error] cannot create ROOT=$ROOT"
        echo "        Set ROOT (or BENCH_HOME) to a writable directory."
        exit 1
    fi
    local hdr="dataset,key,label,tool,mode,wall_s,rss_mb,phase1_s,phase2_s,dump_s,unique_kmers,total_kmers,status,peak_disk_mb"
    if [[ -f "$CSV" ]]; then
        local got; got=$(head -1 "$CSV")
        if [[ "$got" != "$hdr" ]]; then
            echo "[error] $CSV was written with a different schema."
            echo "        expected: $hdr"
            echo "        found:    $got"
            echo "        Move it aside, or point ROOT somewhere else."
            exit 1
        fi
    else
        echo "$hdr" > "$CSV"
    fi

    SCSV="$ROOT/${EXPERIMENT}_kmer_stats.csv"
    HIST="$ROOT/hist/$EXPERIMENT"
    if [[ -n "$KMC_TOOLS" ]]; then
        mkdir -p "$HIST"
        [[ -f "$SCSV" ]] || echo "dataset,key,label,distinct_kmers,total_kmers,singletons,pct_singletons,mean_count,median_count,p99_count,max_count,cov_peak,top1pct_mass_pct,gini" > "$SCSV"
        echo "[bench] k-mer stats : $SCSV"
    fi

    echo "[bench] experiment : $EXPERIMENT"
    echo "[bench] tools      : $TOOLS_USED"
    [[ -n "$FORCE_M" ]] && echo "[bench] FORCE_M=$FORCE_M (needs a -DTUNA_ALL_M build)"
    [[ "$MAX_FILES" != 0 ]] && echo "[bench] MAX_FILES=$MAX_FILES"
    echo "[bench] k=$K m=${FORCE_M:-auto} threads=$THREADS ram=${RAM_GB}GB (tuna ${TUNA_RAM_GB}GB) timeout=${TIMEOUT_S}s (fastk ${FASTK_TIMEOUT_S}s)"
    local tbh; tbh=$(tuna_for_k "$K")
    echo "[bench] tuna       : $tbh ($(stat -c %y "$tbh" 2>/dev/null | cut -d. -f1))"
    [[ -n "$TUNA_ARGS" ]] && echo "[bench] tuna args  : $TUNA_ARGS"
    [[ "$TOOLS_USED" == *mkc* ]] && echo "[bench] mkc        : $MKC (-M ${MKC_M:-default})"
    [[ -n "$MEASURE_DISK" ]] && echo "[bench] peak disk sampled every ${DU_INTERVAL}s"
    echo "[bench] output     : $CSV"
}

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
wall_of() { awk -F: '/Elapsed \(wall clock\)/{t=$0} END{n=split(t,a," ");split(a[n],b,":");
            if(length(b)==3) printf "%.3f",b[1]*3600+b[2]*60+b[3]; else printf "%.3f",b[1]*60+b[2]}' "$1" 2>/dev/null; }
rss_of()  { awk '/Maximum resident/{printf "%.0f",$NF/1024}' "$1" 2>/dev/null; }
se_val()  { grep -m1 "^${1}:" "$2" 2>/dev/null | awk -F: '{v=$2;gsub(/^ +/,"",v);sub(/s$/,"",v);print v}'; }
kmc_num() { grep -m1 "$1" "$2" 2>/dev/null | awk -F: '{gsub(/^ +/,"",$2);print $2}'; }

row() { echo "$1" >> "$CSV"; }

# The tuna binary to use for a given k. A build made with -DFIXED_K=<k> exits
# on any other k, so a suite covering several k values needs one build each:
# export TUNA_K27 and TUNA_K31 to point at them. TUNA alone is enough for a
# default build, which carries the whole dispatch table.
tuna_for_k() {
    local v="TUNA_K$1"
    [[ -n "${!v:-}" ]] && { printf '%s\n' "${!v}"; return; }
    printf '%s\n' "$TUNA"
}

# Is this output mode part of the run? (ONLY_MODES empty means both)
mode_enabled() { [[ -z "$ONLY_MODES" || " $ONLY_MODES " == *" $1 "* ]]; }

have_stats() { [[ -f "${SCSV:-}" ]] && awk -F, -v d="$1" -v k="$2" 'NR>1 && $1==d && $2==k {f=1} END{exit !f}' "$SCSV"; }

# ---------------------------------------------------------------------------
# k-mer count statistics
# ---------------------------------------------------------------------------
# Everything is derived from the count histogram rather than from an ASCII
# dump: the histogram is a few hundred kB whatever the input size, while a TSV
# is ~40 bytes per distinct k-mer - hundreds of GB on the big read sets - and a
# pass over it would cost hours for numbers that are already implied.
#
#   singletons     k-mers seen exactly once: mostly sequencing error in reads
#   cov_peak       most common count above 1, i.e. the coverage mode
#   top1pct_mass   share of all occurrences held by the 1% most abundant k-mers
#   gini           inequality of the count distribution, 0 = flat, 1 = extreme
#
# args: <csv field prefix> <kmc db prefix> <histogram path>
# Echoes one CSV line, or nothing if the histogram could not be produced.
kmer_stats_line() {
    local prefix="$1" db="$2" hist="$3"
    [[ -z "$KMC_TOOLS" || ! -x "$KMC_TOOLS" ]] && return 0
    [[ -s "${db}.kmc_suf" ]] || return 0
    "$KMC_TOOLS" transform "$db" histogram "$hist" -ci1 -cx1000000 >/dev/null 2>&1 || return 0
    awk -v pre="$prefix" '
        { c=$1+0; n=$2+0; if(n==0) next
          cnt[++m]=c; num[m]=n; d+=n; t+=c*n; if(c==1) s1=n; if(c>mx) mx=c
          if(c>1 && n>peakn){peakn=n; peak=c} }
        END{
          if(d==0){ exit }
          need50=d*0.5; need99=d*0.99; need1=d*0.01
          cum=0; for(i=1;i<=m;i++){ cum+=num[i]
            if(!med && cum>=need50) med=cnt[i]
            if(!p99 && cum>=need99) p99=cnt[i] }
          cum=0; mass=0; for(i=m;i>=1;i--){ take=num[i]
            if(cum+take>need1) take=need1-cum
            mass+=take*cnt[i]; cum+=take; if(cum>=need1) break }
          cum=0; area=0; for(i=1;i<=m;i++){ area+=num[i]*(2*cum+num[i])*cnt[i]; cum+=num[i] }
          gini=(d>1&&t>0)? area/(d*t)-1 : 0
          printf "%s,%d,%d,%d,%.3f,%.3f,%d,%d,%d,%d,%.2f,%.4f\n",
                 pre,d,t,s1,100*s1/d,t/d,med,p99,mx,peak,100*mass/t,gini
        }' "$hist"
}

# Is this tool part of the run? (ONLY_TOOLS empty means "all of them")
tool_enabled() { [[ -z "$ONLY_TOOLS" || " $ONLY_TOOLS " == *" $1 "* ]]; }

# Is this dataset part of the run? (ONLY_DATASETS empty means "all of them")
dataset_enabled() { [[ -z "$ONLY_DATASETS" || " $ONLY_DATASETS " == *" $1 "* ]]; }

# Resume at measurement granularity: re-running a script only fills the gaps.
have_run() {
    awk -F, -v d="$1" -v k="$2" -v t="$3" -v m="$4" \
        'NR>1 && $1==d && $2==k && $4==t && $5==m {f=1} END{exit !f}' "$CSV"
}

# ── Peak scratch usage ───────────────────────────────────────────────────────
#
# du in a loop, keeping the maximum. Sampling cannot see a peak that opens and
# closes between two ticks, so this is a lower bound; with DU_INTERVAL=5 against
# runs of minutes to hours that is close enough to report. Each tool is pointed
# at its own scratch directory, not at the shared $WORK, so the figure is the
# temporary space the tool itself demanded and excludes its output.
PEAK_DISK_PID=""
PEAK_DISK_FILE=""

peak_disk_start() {
    [[ -z "$MEASURE_DISK" ]] && return 0
    local dir="$1"
    PEAK_DISK_FILE="$(mktemp)"
    echo 0 > "$PEAK_DISK_FILE"
    (
        local mx=0 v
        while :; do
            if [[ -d "$dir" ]]; then
                v=$(du -s --block-size=1 "$dir" 2>/dev/null | cut -f1)
                if [[ -n "$v" ]] && (( v > mx )); then mx=$v; echo "$mx" > "$PEAK_DISK_FILE"; fi
            fi
            sleep "$DU_INTERVAL"
        done
    ) &
    PEAK_DISK_PID=$!
}

# Echoes the peak in MB, or nothing when sampling was off.
peak_disk_stop() {
    [[ -z "$MEASURE_DISK" || -z "$PEAK_DISK_PID" ]] && { PEAK_DISK_PID=""; return 0; }
    kill "$PEAK_DISK_PID" 2>/dev/null
    wait "$PEAK_DISK_PID" 2>/dev/null
    PEAK_DISK_PID=""
    local b; b=$(cat "$PEAK_DISK_FILE" 2>/dev/null)
    rm -f "$PEAK_DISK_FILE"; PEAK_DISK_FILE=""
    [[ -n "$b" ]] && awk -v x="$b" 'BEGIN{printf "%.0f", x/1048576}'
}

# rc 124 is what `timeout` returns when it had to kill the process.
status_of() { [[ "$1" -eq 0 ]] && echo ok || { [[ "$1" -eq 124 ]] && echo timeout || echo fail; }; }

# ---------------------------------------------------------------------------
# FastK input links
# ---------------------------------------------------------------------------
# FastK dispatches on file extension and does not recognise .fna, so inputs are
# exposed through a symlink farm with names it accepts. Cheap, and it leaves
# the real data untouched.
fastk_link() {
    local f="$1" base; base=$(basename "$f")
    case "$base" in
        *.fna.gz) echo "$LINKS/${base%.fna.gz}.fa.gz" ;;
        *.fna)    echo "$LINKS/${base%.fna}.fa"       ;;
        *)        echo "$LINKS/$base"                 ;;
    esac
}

# args: <fof> <n> <out fof>  - first n entries of fof, as FastK-safe links
fastk_fof() {
    local fof="$1" n="$2" out="$3" f lnk
    : > "$out"
    while IFS= read -r f; do
        [[ -z "$f" ]] && continue
        lnk=$(fastk_link "$f"); ln -sf "$f" "$lnk"; echo "$lnk" >> "$out"
    done < <(head -n "$n" "$fof")
}

# ---------------------------------------------------------------------------
# Tool runners
# ---------------------------------------------------------------------------
# Each writes one bin row and one ascii row, and prints one line per mode.
#
# Common args: <dataset> <key> <label> <input>
#   <input> is what the tool should read: "@/path/fof.list" for a file of
#   files, or a plain path for a single file.

run_tuna() {
    tool_enabled tuna || return 0
    local ds="$1" key="$2" label="$3" input="$4" mode out tag tf se rc st pdisk=""
    local tb; tb=$(tuna_for_k "$K")
    if [[ -z "$tb" || ! -x "$tb" ]]; then
        echo "    [error] no tuna binary for k=$K (set TUNA_K$K or TUNA)"
        return 1
    fi
    for mode in bin ascii; do
        mode_enabled "$mode" || continue
        have_run "$ds" "$key" tuna "$mode" && { echo "    [tuna $mode] already measured"; continue; }
        tag="${ds}_${key}_tuna_${mode}"; tf="$AUX/$tag.time"; se="$AUX/$tag.stderr"
        [[ $mode == bin ]] && out="$WORK/out.kff" || out="$WORK/out.tsv"
        rm -rf "$WORK/t"; mkdir -p "$WORK/t"
        peak_disk_start "$WORK/t"
        /usr/bin/time -v -o "$tf" timeout "$TIMEOUT_S" \
            "$tb" -k "$K" "${MFLAG[@]}" -t "$THREADS" -ram "$TUNA_RAM_GB" -hp "${TUNA_EXTRA[@]}" \
            -w "$WORK/t/" "$input" "$out" >/dev/null 2>"$se"
        rc=$?; st=$(status_of "$rc"); pdisk=$(peak_disk_stop)
        if [[ -n "$KEEP_OUTPUT" && $mode == bin && $st == ok ]]; then
            mkdir -p "$KEEP_OUTPUT"
            mv -f "$out" "$KEEP_OUTPUT/${ds}_${key}_tuna.kff" 2>/dev/null
        fi
        rm -f "$out"; rm -rf "$WORK/t"
        if [[ $st != ok ]]; then
            row "$ds,$key,$label,tuna,$mode,,,,,,,,$st,$pdisk"; echo "    [$st] tuna $mode"; continue
        fi
        row "$ds,$key,$label,tuna,$mode,$(wall_of "$tf"),$(rss_of "$tf"),$(se_val phase1 "$se"),$(se_val phase2 "$se"),,$(se_val unique_kmers "$se"),$(se_val total_kmers "$se"),ok,$pdisk"
        printf "    [tuna  %-5s] wall=%9ss  p1=%9ss  p2=%9ss  RSS=%8sMB\n" \
            "$mode" "$(wall_of "$tf")" "$(se_val phase1 "$se")" "$(se_val phase2 "$se")" "$(rss_of "$tf")"
    done
}

# extra arg: <kmc format flag>  (-fm multi-FASTA, -fq FASTQ)
run_kmc() {
    tool_enabled kmc || return 0
    local ds="$1" key="$2" label="$3" input="$4" fmt="$5"
    local tag tf se dt rc st wall rss p1 p2 uniq tot dump drc dst pdisk=""
    local need_bin=1 need_ascii=1
    have_run "$ds" "$key" kmc bin   && need_bin=0
    have_run "$ds" "$key" kmc ascii && need_ascii=0
    mode_enabled ascii || need_ascii=0
    mode_enabled bin   || need_bin=0
    (( need_bin == 0 && need_ascii == 0 )) && { echo "    [kmc] already measured"; return; }

    tag="${ds}_${key}_kmc"; tf="$AUX/$tag.time"; se="$AUX/$tag.stderr"; dt="$AUX/$tag.dumptime"
    rm -rf "$WORK/kmctmp"; mkdir -p "$WORK/kmctmp"
    peak_disk_start "$WORK/kmctmp"
    /usr/bin/time -v -o "$tf" timeout "$TIMEOUT_S" \
        "$KMC" -k"$K" -ci1 -cs4294967295 "$fmt" -m"$RAM_GB" -hp -t"$THREADS" \
        "$input" "$WORK/kmcdb" "$WORK/kmctmp" > "$se" 2>&1
    rc=$?; st=$(status_of "$rc"); pdisk=$(peak_disk_stop); rm -rf "$WORK/kmctmp"
    if [[ $st != ok ]]; then
        (( need_bin ))   && row "$ds,$key,$label,kmc,bin,,,,,,,,$st,$pdisk"
        (( need_ascii )) && row "$ds,$key,$label,kmc,ascii,,,,,,,,$st,$pdisk"
        echo "    [$st] kmc"; rm -f "$WORK/kmcdb".kmc_*; return
    fi
    wall=$(wall_of "$tf"); rss=$(rss_of "$tf")
    p1=$(se_val "1st stage" "$se"); p2=$(se_val "2nd stage" "$se")
    uniq=$(kmc_num "No. of unique k-mers" "$se"); tot=$(kmc_num "Total no. of k-mers" "$se")
    if (( need_bin )); then
        row "$ds,$key,$label,kmc,bin,$wall,$rss,$p1,$p2,,$uniq,$tot,ok,$pdisk"
        printf "    [kmc   %-5s] wall=%9ss  p1=%9ss  p2=%9ss  RSS=%8sMB\n" bin "$wall" "$p1" "$p2" "$rss"
    fi
    # ASCII = the same binary DB, plus a separately timed kmc_dump.
    if (( need_ascii )); then
        /usr/bin/time -v -o "$dt" timeout "$TIMEOUT_S" \
            "$KMC_DUMP" "$WORK/kmcdb" "$WORK/out.tsv" >/dev/null 2>>"$se"
        drc=$?; dst=$(status_of "$drc"); rm -f "$WORK/out.tsv"
        if [[ $dst != ok ]]; then
            row "$ds,$key,$label,kmc,ascii,,,,,,,,$dst,$pdisk"; echo "    [$dst] kmc_dump"
        else
            dump=$(wall_of "$dt")
            row "$ds,$key,$label,kmc,ascii,$(awk "BEGIN{printf \"%.3f\",$wall+$dump}"),$rss,$p1,$p2,$dump,$uniq,$tot,ok,$pdisk"
            printf "    [kmc   %-5s] wall=%9ss  (kmc=%ss + dump=%ss)\n" ascii \
                "$(awk "BEGIN{printf \"%.3f\",$wall+$dump}")" "$wall" "$dump"
        fi
    fi
    # Statistics come from the database this run just built, before it goes.
    if [[ -n "$KMC_TOOLS" ]] && ! have_stats "$ds" "$key"; then
        local line; line=$(kmer_stats_line "$ds,$key,$label" "$WORK/kmcdb" "$HIST/${ds}_${key}.hist")
        if [[ -n "$line" ]]; then
            echo "$line" >> "$SCSV"
            echo "    [stats] $(echo "$line" | awk -F, '{printf "distinct=%s singletons=%.1f%% peak=%sx top1%%=%s%% gini=%s",$4,$7,$12,$13,$14}')"
        fi
    fi
    if [[ -n "$KEEP_OUTPUT" ]]; then
        mkdir -p "$KEEP_OUTPUT"
        mv -f "$WORK/kmcdb.kmc_pre" "$KEEP_OUTPUT/${ds}_${key}.kmc_pre" 2>/dev/null
        mv -f "$WORK/kmcdb.kmc_suf" "$KEEP_OUTPUT/${ds}_${key}.kmc_suf" 2>/dev/null
        echo "    [keep] $KEEP_OUTPUT/${ds}_${key}.kmc_{pre,suf}  ($(du -sh "$KEEP_OUTPUT" 2>/dev/null | cut -f1) kept so far)"
    fi
    rm -f "$WORK/kmcdb".kmc_*
}

# args: <dataset> <key> <label> <fastk fof of symlinks>
run_fastk() {
    tool_enabled fastk || return 0
    local ds="$1" key="$2" label="$3" fof="$4"
    local tag tf se dt rc st wall rss dump drc dst db tmp pdisk=""
    local need_bin=1 need_ascii=1
    have_run "$ds" "$key" fastk bin   && need_bin=0
    have_run "$ds" "$key" fastk ascii && need_ascii=0
    mode_enabled ascii || need_ascii=0
    mode_enabled bin   || need_bin=0
    (( need_bin == 0 && need_ascii == 0 )) && { echo "    [fastk] already measured"; return; }

    tag="${ds}_${key}_fastk"; tf="$AUX/$tag.time"; se="$AUX/$tag.stderr"; dt="$AUX/$tag.dumptime"
    db="$WORK/fastk_$tag"; tmp="$WORK/fastktmp_$tag"
    rm -rf "$tmp"; mkdir -p "$tmp"
    peak_disk_start "$tmp"
    mapfile -t files < "$fof"
    # -t1 makes FastK write the .ktab table; without it only a histogram is
    # produced and there would be nothing for Tabex to convert.
    /usr/bin/time -v -o "$tf" timeout "$FASTK_TIMEOUT_S" \
        "$FASTK" -k"$K" -t1 -T"$THREADS" -M"$RAM_GB" -N"$db" -P"$tmp" "${files[@]}" \
        >/dev/null 2>"$se"
    rc=$?; st=$(status_of "$rc"); pdisk=$(peak_disk_stop); rm -rf "$tmp"
    if [[ $st != ok ]]; then
        (( need_bin ))   && row "$ds,$key,$label,fastk,bin,,,,,,,,$st,$pdisk"
        (( need_ascii )) && row "$ds,$key,$label,fastk,ascii,,,,,,,,$st,$pdisk"
        echo "    [$st] fastk"; rm -f "$db"* ".${db##*/}"* 2>/dev/null; return
    fi
    wall=$(wall_of "$tf"); rss=$(rss_of "$tf")
    if (( need_bin )); then
        row "$ds,$key,$label,fastk,bin,$wall,$rss,,,,,,ok,$pdisk"
        printf "    [fastk %-5s] wall=%9ss  RSS=%8sMB\n" bin "$wall" "$rss"
    fi
    # Tabex crashes on a good share of FastK tables; when it does, only the
    # ascii row fails and the bin measurement above still stands.
    if (( need_ascii )); then
        /usr/bin/time -v -o "$dt" timeout "$FASTK_TIMEOUT_S" \
            "$TABEX" -A "$db" > "$WORK/out.tsv" 2>>"$se"
        drc=$?; dst=$(status_of "$drc"); rm -f "$WORK/out.tsv"
        if [[ $dst != ok ]]; then
            row "$ds,$key,$label,fastk,ascii,,,,,,,,$dst,$pdisk"; echo "    [$dst] Tabex"
        else
            dump=$(wall_of "$dt")
            row "$ds,$key,$label,fastk,ascii,$(awk "BEGIN{printf \"%.3f\",$wall+$dump}"),$rss,,,$dump,,,ok,$pdisk"
            printf "    [fastk %-5s] wall=%9ss  (fastk=%ss + tabex=%ss)\n" ascii \
                "$(awk "BEGIN{printf \"%.3f\",$wall+$dump}")" "$wall" "$dump"
        fi
    fi
    rm -f "$db"* 2>/dev/null
    rm -f "$(dirname "$db")/.$(basename "$db")"* 2>/dev/null
}

# args: <dataset> <key> <label> <input>
#   <input> as for run_tuna: "@/path/fof.list" or a single path. mkc takes its
#   inputs on the command line, so they go through a farm of short symlinks:
#   25000 full paths do not fit in one command line (ARG_MAX is 2 MiB).
# The index size goes to $ROOT/${EXPERIMENT}_mkc_index_sizes.csv.
run_mkc() {
    tool_enabled mkc || return 0
    local ds="$1" key="$2" label="$3" input="$4"
    local tag tf se dt rc st wall rss cnt asm occ dis dump drc dst pdisk="" i=0 f ext
    local need_bin=1 need_ascii=1
    have_run "$ds" "$key" mkc bin   && need_bin=0
    have_run "$ds" "$key" mkc ascii && need_ascii=0
    mode_enabled ascii || need_ascii=0
    mode_enabled bin   || need_bin=0
    (( need_bin == 0 && need_ascii == 0 )) && { echo "    [mkc] already measured"; return; }

    tag="${ds}_${key}_mkc"; tf="$AUX/$tag.time"; se="$AUX/$tag.stderr"; dt="$AUX/$tag.dumptime"
    local links="$WORK/mkclinks" tmp="$WORK/mkctmp" idx="$WORK/out.mkc" args=()
    rm -rf "$links" "$tmp" "$idx"; mkdir -p "$links" "$tmp"
    if [[ "$input" == @* ]]; then
        while IFS= read -r f; do
            [[ -z "$f" ]] && continue
            i=$((i+1)); ext=${f##*/}; ext=${ext#*.}
            ln -s "$f" "$links/$i.$ext"; args+=("$i.$ext")
        done < "${input#@}"
    else
        ext=${input##*/}; ext=${ext#*.}; ln -s "$input" "$links/1.$ext"; args=("1.$ext")
    fi
    local mflag=(); [[ -n "$MKC_M" ]] && mflag=(-M "$MKC_M")
    peak_disk_start "$tmp"
    ( cd "$links" && /usr/bin/time -v -o "$tf" timeout "$TIMEOUT_S" \
        "$MKC" build -k "$K" -t "$THREADS" "${mflag[@]}" -T "$tmp" -o "$idx" "${args[@]}" ) \
        >/dev/null 2>"$se"
    rc=$?; st=$(status_of "$rc"); pdisk=$(peak_disk_stop); rm -rf "$links" "$tmp"
    if [[ $st != ok ]]; then
        (( need_bin ))   && row "$ds,$key,$label,mkc,bin,,,,,,,,$st,$pdisk"
        (( need_ascii )) && row "$ds,$key,$label,mkc,ascii,,,,,,,,$st,$pdisk"
        echo "    [$st] mkc"; rm -f "$idx"; return
    fi
    wall=$(wall_of "$tf"); rss=$(rss_of "$tf")
    cnt=$(grep -o 'count=[0-9.]*s' "$se" | tail -1 | tr -dc '0-9.')
    asm=$(grep -o 'assemble=[0-9.]*s' "$se" | tail -1 | tr -dc '0-9.')
    occ=$(grep -o 'occurrences=[0-9]*' "$se" | tail -1 | cut -d= -f2)
    dis=$(grep -o 'distinct=[0-9]*' "$se" | tail -1 | cut -d= -f2)
    local sizes="$ROOT/${EXPERIMENT}_mkc_index_sizes.csv"
    [[ -f "$sizes" ]] || echo "dataset,key,index_bytes" > "$sizes"
    echo "$ds,$key,$(stat -c %s "$idx")" >> "$sizes"
    if (( need_bin )); then
        row "$ds,$key,$label,mkc,bin,$wall,$rss,$cnt,$asm,,$dis,$occ,ok,$pdisk"
        printf "    [mkc   %-5s] wall=%9ss  count=%9ss  assemble=%9ss  RSS=%8sMB\n" bin "$wall" "$cnt" "$asm" "$rss"
    fi
    if (( need_ascii )); then
        /usr/bin/time -v -o "$dt" timeout "$TIMEOUT_S" "$MKC" dump "$idx" > "$WORK/out.tsv" 2>>"$se"
        drc=$?; dst=$(status_of "$drc"); rm -f "$WORK/out.tsv"
        if [[ $dst != ok ]]; then
            row "$ds,$key,$label,mkc,ascii,,,,,,,,$dst,$pdisk"; echo "    [$dst] mkc dump"
        else
            dump=$(wall_of "$dt")
            row "$ds,$key,$label,mkc,ascii,$(awk "BEGIN{printf \"%.3f\",$wall+$dump}"),$rss,$cnt,$asm,$dump,$dis,$occ,ok,$pdisk"
        fi
    fi
    if [[ -n "$KEEP_OUTPUT" ]]; then
        mkdir -p "$KEEP_OUTPUT"; mv -f "$idx" "$KEEP_OUTPUT/${ds}_${key}.mkc" 2>/dev/null
    fi
    rm -f "$idx"
}

bench_done() {
    echo ""
    echo "[bench] done - $(date)"
    echo "[bench] $CSV  ($(( $(wc -l < "$CSV") - 1 )) rows)"
    awk -F, 'NR>1{print "         "$4"-"$5"-"$13}' "$CSV" | sort | uniq -c
}
