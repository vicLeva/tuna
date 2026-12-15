#!/usr/bin/env bash
# test_phase2_modes.sh - check that every phase-2 mode counts exactly the same.
#
# Builds small synthetic inputs, runs tuna with -p2 hash, sort and auto over a
# grid of k, thread counts, pipelines (in-memory and disk) and count filters,
# and compares every output with the hash output using compare_counts.py. When
# KMC and KMC_TOOLS are set, the hash output is also checked against KMC 3.
#
# Usage:
#   TUNA=../build/tuna bash test_phase2_modes.sh
#
#   TUNA       tuna binary (required)
#   KS         k values to test             (default: "11 21 27 31 33 63")
#              must be values the binary was built for
#   KMC        kmc binary                   (optional)
#   KMC_TOOLS  kmc_tools binary             (optional, needed with KMC)
#   WORK       scratch directory            (default: a new mktemp -d)

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMPARE="python3 $HERE/compare_counts.py"
: "${KS:=11 21 27 31 33 63}"
: "${KMC:=}"
: "${KMC_TOOLS:=}"

if [[ -z "${TUNA:-}" || ! -x "$TUNA" ]]; then
    echo "[phase2-test] set TUNA to an executable tuna binary"
    exit 2
fi
WORK="${WORK:-$(mktemp -d)}"
mkdir -p "$WORK"
echo "[phase2-test] tuna: $TUNA"
echo "[phase2-test] work: $WORK"

# --- inputs -----------------------------------------------------------------
# reads_low : 1x coverage of a random genome (mostly distinct k-mers)
# reads_high: 30x coverage with substitutions and N (redundant input)
# lowcomp   : poly-A, tandem repeats and palindromes (skewed radix buckets,
#             self-reverse-complement k-mers)
python3 - "$WORK" <<'EOF'
import random, sys
work = sys.argv[1]
rng = random.Random(7)

def genome(n):
    return "".join(rng.choice("ACGT") for _ in range(n))

def reads(g, n_reads, length, error_rate):
    out = []
    for i in range(n_reads):
        p = rng.randrange(0, len(g) - length)
        r = list(g[p:p + length])
        for j in range(length):
            if rng.random() < error_rate:
                r[j] = rng.choice("ACGTN")
        if rng.random() < 0.5:
            r = list("".join(r)[::-1].translate(str.maketrans("ACGTN", "TGCAN")))
        out.append("".join(r))
    return out

def write_fasta(path, seqs):
    with open(path, "w") as f:
        for i, s in enumerate(seqs):
            f.write(f">s{i}\n{s}\n")

g = genome(300_000)
write_fasta(f"{work}/reads_low.fa", reads(g, 2_000, 150, 0.01))
write_fasta(f"{work}/reads_high.fa", reads(genome(50_000), 10_000, 150, 0.005))
low = ["A" * 400, "AC" * 300, "ACGT" * 200, "AT" * 250, "GGGCCC" * 80,
       "ACGTACGTTTAA" * 50, genome(70) + "N" + genome(5), "ACG"]
write_fasta(f"{work}/lowcomp.fa", low)
EOF

fail=0
runs=0

run_case() {   # k input threads pipeline extra_flags...
    local k=$1 input=$2 threads=$3 pipeline=$4; shift 4
    local tag="k${k}_$(basename "$input" .fa)_t${threads}_${pipeline}${*:+_$(echo "$*" | tr -d ' -')}"
    local env_prefix=()
    [[ "$pipeline" == disk ]] && env_prefix=(env TUNA_SPILL_LIMIT_MB=1)

    for mode in hash sort auto; do
        local out="$WORK/$tag.$mode.tsv"
        # -p2r 1000 makes auto sort every partition after the first, so the
        # auto run really mixes both tables.
        if ! ${env_prefix[@]+"${env_prefix[@]}"} "$TUNA" -k "$k" -t "$threads" -hp -p2 "$mode" -p2r 1000 \
                -w "$WORK/tmp_${tag}_${mode}" "$@" "$input" "$out" > "$WORK/$tag.$mode.log" 2>&1; then
            echo "FAIL (exit status) $tag mode=$mode, see $WORK/$tag.$mode.log"
            fail=$((fail + 1)); continue
        fi
        runs=$((runs + 1))
        if [[ "$mode" != hash ]]; then
            if ! $COMPARE --left "$WORK/$tag.hash.tsv" --right "$out" --quiet > "$WORK/$tag.$mode.cmp"; then
                echo "FAIL (counts differ) $tag mode=$mode, see $WORK/$tag.$mode.cmp"
                fail=$((fail + 1))
            fi
        fi
    done
}

for k in $KS; do
    for input in "$WORK/reads_low.fa" "$WORK/reads_high.fa" "$WORK/lowcomp.fa"; do
        for threads in 1 4; do
            for pipeline in mem disk; do
                run_case "$k" "$input" "$threads" "$pipeline"
            done
        done
    done
    run_case "$k" "$WORK/reads_high.fa" 4 mem -ci 3 -cx 40
    run_case "$k" "$WORK/reads_high.fa" 4 mem -b
done

if [[ -n "$KMC" && -n "$KMC_TOOLS" ]]; then
    for k in $KS; do
        for input in "$WORK/reads_low.fa" "$WORK/reads_high.fa"; do
            tag="kmc_k${k}_$(basename "$input" .fa)"
            mkdir -p "$WORK/$tag.tmp"
            "$KMC" -k"$k" -ci1 -cs4294967295 -fm -t4 "$input" "$WORK/$tag" "$WORK/$tag.tmp" > /dev/null 2>&1 &&
                "$KMC_TOOLS" transform "$WORK/$tag" dump "$WORK/$tag.txt" > /dev/null 2>&1
            "$TUNA" -k "$k" -t 4 -hp -p2 sort "$input" "$WORK/$tag.sort.tsv" > /dev/null 2>&1
            if ! $COMPARE --left "$WORK/$tag.txt" --right "$WORK/$tag.sort.tsv" --quiet > "$WORK/$tag.cmp"; then
                echo "FAIL (differs from KMC) $tag, see $WORK/$tag.cmp"
                fail=$((fail + 1))
            fi
            runs=$((runs + 1))
        done
    done
fi

echo "[phase2-test] runs=$runs failures=$fail"
[[ $fail -eq 0 ]]
