#!/usr/bin/env bash
# smoke_test.sh - prove the harness works before spending days on real data.
#
# Builds a tiny synthetic copy of the dataset tree the benchmark scripts
# expect, runs every experiment against it with the grids cut down to a couple
# of points, and checks that each one produced rows. Takes about a minute and
# needs nothing but a tuna binary.
#
# What it does NOT do: say anything about performance. The inputs are a few
# hundred kB of random sequence, so the timings are meaningless. It answers
# one question only, "is my setup wired up correctly", which is the question
# worth answering before starting a run that takes two days.
#
# Usage:
#   TUNA=../build/tuna bash smoke_test.sh
#
#   TUNA        tuna binary to exercise                        (required)
#   KMC KMC_DUMP, FASTK TABEX, MKC                             (optional)
#               set these to smoke-test the competitor paths too. Left unset,
#               only tuna runs, which is enough to validate the harness.
#   SMOKE_HOME  where to build the fake tree and write results
#               (default $HOME/tuna_bench/smoke, wiped on each run)
#   KEEP        set to 1 to leave SMOKE_HOME behind for inspection

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${SMOKE_HOME:=$HOME/tuna_bench/smoke}"
: "${KEEP:=}"

if [[ -z "${TUNA:-}" ]]; then
    echo "[smoke] TUNA is not set."
    echo "        Build tuna and point TUNA at it, for example:"
    echo "          cmake -S .. -B ../build -DCMAKE_BUILD_TYPE=Release"
    echo "          cmake --build ../build --target tuna -j\$(nproc)"
    echo "          TUNA=../build/tuna bash smoke_test.sh"
    exit 1
fi
if [[ ! -x "$TUNA" ]]; then
    echo "[smoke] not executable: $TUNA"
    exit 1
fi
TUNA="$(cd "$(dirname "$TUNA")" && pwd)/$(basename "$TUNA")"

TOOLS=tuna
[[ -n "${KMC:-}" && -n "${KMC_DUMP:-}" ]] && TOOLS="$TOOLS kmc"
[[ -n "${FASTK:-}" && -n "${TABEX:-}" ]] && TOOLS="$TOOLS fastk"
[[ -n "${MKC:-}" ]] && TOOLS="$TOOLS mkc"

DATA="$SMOKE_HOME/data"
OUT="$SMOKE_HOME/results"
rm -rf "$SMOKE_HOME"
mkdir -p "$DATA" "$OUT" || { echo "[smoke] cannot write $SMOKE_HOME"; exit 1; }

echo "[smoke] tuna  : $TUNA"
echo "[smoke] tools : $TOOLS"
echo "[smoke] tree  : $SMOKE_HOME"
echo ""

# --- synthetic inputs ------------------------------------------------------
# Random sequence is the right shape here: the harness only has to parse it,
# route it and count it. Each read file repeats its sequence block so that
# some k-mers have an abundance above one, which exercises deduplication.

rand_seq() {  # args: <bases> <seed>
    awk -v n="$1" -v seed="$2" 'BEGIN{
        srand(seed); b="ACGT";
        for (i=0;i<n;i++) printf "%s", substr(b, int(rand()*4)+1, 1);
    }'
}

write_fasta() {  # args: <path> <nseq> <len> <seed>
    local path="$1" nseq="$2" len="$3" seed="$4" i
    : > "$path"
    for ((i=0;i<nseq;i++)); do
        echo ">contig_$i" >> "$path"
        rand_seq "$len" "$((seed+i))" | fold -w 80 >> "$path"
    done
}

write_fastq_gz() {  # args: <path.gz> <nreads> <len> <seed> <dup>
    local path="$1" nreads="$2" len="$3" seed="$4" dup="$5" i d tmp
    tmp="${path%.gz}"
    : > "$tmp"
    for ((d=0;d<dup;d++)); do
        for ((i=0;i<nreads;i++)); do
            {
                echo "@read_${i}/1"
                rand_seq "$len" "$((seed+i))"
                echo ""
                echo "+"
                head -c "$len" < /dev/zero | tr '\0' 'I'
                echo ""
            } >> "$tmp"
        done
    done
    gzip -f "$tmp"
}

echo "[smoke] building synthetic inputs"

# assemblies: plain FASTA, near-unique k-mers
for spec in dataset_genome_ecoli:3:1 dataset_genome_human:2:2 \
            dataset_pangenome_salmonella:3:3 dataset_metagenome_gut:3:4; do
    IFS=: read -r dir nfiles seed <<< "$spec"
    mkdir -p "$DATA/$dir"
    : > "$DATA/$dir/fof.list"
    for ((f=0;f<nfiles;f++)); do
        g="$DATA/$dir/sample_$f.fna"
        write_fasta "$g" 2 8000 "$((seed*100000+f*1000))"
        echo "$g" >> "$DATA/$dir/fof.list"
    done
done
# salmonella's collection pass reads a second, larger list
cp "$DATA/dataset_pangenome_salmonella/fof.list" \
   "$DATA/dataset_pangenome_salmonella/fof_150k.list"

# read sets: gzipped FASTQ, each block repeated so abundance exceeds one
for spec in dataset_metagenome_tara:2:11:2 dataset_reads_gallus:2:12:3 \
            dataset_reads_human3:2:13:3; do
    IFS=: read -r dir nfiles seed dup <<< "$spec"
    mkdir -p "$DATA/$dir"
    : > "$DATA/$dir/fof.list"
    for ((f=0;f<nfiles;f++)); do
        g="$DATA/$dir/reads_$f.fastq"
        write_fastq_gz "$g.gz" 60 300 "$((seed*100000+f*1000))" "$dup"
        echo "$g.gz" >> "$DATA/$dir/fof.list"
    done
done

echo "[smoke] $(find "$DATA" -type f -name 'fof*.list' | wc -l) file lists, $(du -sh "$DATA" | cut -f1) of input"
echo ""

# --- run every experiment on a cut-down grid -------------------------------
common=(ROOT="$OUT" DATA_ROOT="$DATA" TUNA="$TUNA" ONLY_TOOLS="$TOOLS"
        K=31 THREADS=2 RAM_GB=2 TIMEOUT_S=180 FASTK_TIMEOUT_S=180 MAX_FILES=2)
[[ -n "${KMC:-}" ]] && common+=(KMC="$KMC" KMC_DUMP="$KMC_DUMP")
[[ -n "${FASTK:-}" ]] && common+=(FASTK="$FASTK" TABEX="$TABEX")
[[ -n "${MKC:-}" ]] && common+=(MKC="$MKC")

declare -a FAILED=()
run_one() {  # args: <label> <script> [extra env ...]
    local label="$1" script="$2"; shift 2
    echo "─── $label ───"
    if env "${common[@]}" "$@" bash "$HERE/$script" > "$OUT/$label.log" 2>&1; then
        echo "    ran OK"
    else
        echo "    FAILED (see $OUT/$label.log)"
        tail -5 "$OUT/$label.log" | sed 's/^/      /'
        FAILED+=("$label")
    fi
}

run_one all_datasets bench_all_datasets.sh MEASURE_DISK=1 DU_INTERVAL=1 TUNA_RAM_GB=1
run_one big_data     bench_big_data.sh
run_one nsweep       bench_nsweep.sh NS="16 32" DBG_NS="" TUNA_ARGS="-p2 hash -gt 0"
run_one ecoli_sort_hash bench_ecoli_sort_hash.sh N_FILES=2 ROUNDS=1

echo ""
echo "[smoke] checking the CSVs"

# Column positions differ between experiments: nsweep writes its own schema,
# so every check resolves the column it wants out of the header by name.
col_of() {  # args: <csv> <column name> -> 1-based index, empty if absent
    awk -F, -v want="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==want){print i; exit}}' "$1"
}

# A script can exit 0 having measured nothing, if every dataset was skipped,
# so the rows are what actually gets checked.
check_csv() {  # args: <csv name> <min data rows>
    local f="$OUT/$1" want="$2" rows bad sc
    if [[ ! -f "$f" ]]; then
        echo "    MISSING  $1"; FAILED+=("$1 missing"); return
    fi
    rows=$(( $(wc -l < "$f") - 1 ))
    sc=$(col_of "$f" status)
    if [[ -z "$sc" ]]; then
        echo "    NO STATUS COLUMN in $1"; FAILED+=("$1 schema"); return
    fi
    bad=$(awk -F, -v s="$sc" 'NR>1 && $s!="ok"' "$f" | wc -l)
    if (( rows < want )); then
        echo "    TOO FEW  $1: $rows rows, expected at least $want"
        FAILED+=("$1 rows")
    elif (( bad > 0 )); then
        echo "    BAD ROWS $1: $rows rows, $bad not ok"
        awk -F, -v s="$sc" 'NR>1 && $s!="ok" {print "      "$1" "$2" -> "$s}' "$f" | head -5
        FAILED+=("$1 status")
    else
        echo "    ok       $1: $rows rows, all ok"
    fi
}

check_csv all_datasets.csv 8
check_csv big_data.csv 2
check_csv nsweep.csv 4
check_csv ecoli_sort_hash.csv 4

# The counts themselves must agree across partition counts: n changes how
# superkmers are cut, never which k-mers exist. A mismatch here is a real bug
# and the one correctness claim this script can cheaply make.
echo ""
echo "[smoke] checking counts are invariant under n"
uc=$(col_of "$OUT/nsweep.csv" unique_kmers)
if [[ -z "$uc" ]]; then
    echo "    SKIPPED: no unique_kmers column in nsweep.csv"
    FAILED+=("nsweep schema")
else
    # one distinct (dataset, unique_kmers) pair per dataset, or n changed the
    # answer, which would be a real bug rather than a setup problem
    inv=$(awk -F, -v u="$uc" 'NR>1 {print $1, $u}' "$OUT/nsweep.csv" \
          | sort -u | awk '{print $1}' | uniq -d | wc -l)
    if (( inv > 0 )); then
        echo "    MISMATCH: a dataset reports different unique_kmers at different n"
        awk -F, -v u="$uc" 'NR>1 {print "      "$1" n="$2" unique="$u}' "$OUT/nsweep.csv"
        FAILED+=("count invariance")
    else
        echo "    ok       unique_kmers constant across n ($(awk -F, -v u="$uc" 'NR>1{print $u}' "$OUT/nsweep.csv" | sort -u | tr '\n' ' '))"
    fi
fi

echo ""
if (( ${#FAILED[@]} )); then
    echo "[smoke] FAILED: ${FAILED[*]}"
    echo "        Logs and CSVs are in $OUT"
    exit 1
fi
echo "[smoke] all good. The harness is wired up correctly."
echo ""
echo "Next: download the real collections, then measure them:"
echo "  DATA_ROOT=<real data> bash fetch_data.sh        # prints a plan first"
echo "  DATA_ROOT=<real data> bash run_paper_suite.sh"
[[ -n "$KEEP" ]] && { echo ""; echo "[smoke] kept $SMOKE_HOME"; exit 0; }
rm -rf "$SMOKE_HOME"
