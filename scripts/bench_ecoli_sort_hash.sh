#!/usr/bin/env bash
# bench_ecoli_sort_hash.sh - Phase 2 of one bacterial genome, sorted or hashed.
#
# The per-file paragraph of the paper says that on a single E. coli assembly,
# whose tables fit in cache, sorting every partition and hashing every
# partition take the same time (71 ms of Phase 2 per file either way). This
# measures it: the first N_FILES assemblies of the Ecoli list, one at a time,
# each counted with -p2 sort and with -p2 hash, ROUNDS times over.
#
# tuna runs as everywhere else in the suite (K, THREADS, TUNA_RAM_GB), with
# gzip inflation kept within -t (-gt 0) so that both modes see the same
# threads, plus TUNA_ARGS if set.
#
# Output: $ROOT/ecoli_sort_hash.csv
#   round,mode,file,wall_s,phase1_s,phase2_s,unique_kmers,status
# and a per-mode mean of phase2_s on stdout.

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/bench_common.sh"

: "${N_FILES:=10}"
: "${ROUNDS:=3}"
FOF="$DATA_ROOT/dataset_genome_ecoli/fof.list"

tb=$(tuna_for_k "$K")
[[ -n "$tb" && -x "$tb" ]] || { echo "[error] no tuna binary for k=$K (set TUNA_K$K or TUNA)"; exit 1; }
[[ -f "$FOF" ]] || { echo "  [skip] ecoli: no fof at $FOF"; exit 0; }
(( MAX_FILES > 0 && MAX_FILES < N_FILES )) && N_FILES=$MAX_FILES

CSV="$ROOT/ecoli_sort_hash.csv"; AUX="$ROOT/aux/ecoli_sort_hash"
mkdir -p "$WORK" "$AUX" || { echo "[error] cannot create ROOT=$ROOT"; exit 1; }
hdr="round,mode,file,wall_s,phase1_s,phase2_s,unique_kmers,status"
[[ -f "$CSV" ]] || echo "$hdr" > "$CSV"
echo "[bench] experiment : ecoli_sort_hash ($N_FILES files x $ROUNDS rounds x {sort,hash})"
echo "[bench] k=$K threads=$THREADS ram=${TUNA_RAM_GB}GB tuna=$tb ${TUNA_ARGS:+args=$TUNA_ARGS}"
echo "[bench] output     : $CSV"

mapfile -t files < <(awk 'NF' "$FOF" | head -n "$N_FILES")
for ((r = 1; r <= ROUNDS; r++)); do
    for f in "${files[@]}"; do
        [[ -f "$f" ]] || continue
        b=$(basename "$f")
        for mode in sort hash; do
            if awk -F, -v r="$r" -v m="$mode" -v f="$b" 'NR>1 && $1==r && $2==m && $3==f {x=1} END{exit !x}' "$CSV"; then
                continue
            fi
            tag="r${r}_${mode}_${b}"; tf="$AUX/$tag.time"; se="$AUX/$tag.stderr"
            rm -rf "$WORK/t"; mkdir -p "$WORK/t"
            /usr/bin/time -v -o "$tf" timeout "$TIMEOUT_S" \
                "$tb" -k "$K" "${MFLAG[@]}" -t "$THREADS" -gt 0 -ram "$TUNA_RAM_GB" -p2 "$mode" -hp \
                "${TUNA_EXTRA[@]}" -w "$WORK/t/" "$f" "$WORK/out.kff" >/dev/null 2>"$se"
            rc=$?; st=$(status_of "$rc"); rm -rf "$WORK/t" "$WORK/out.kff"
            if [[ $st != ok ]]; then
                echo "$r,$mode,$b,,,,,$st" >> "$CSV"; echo "    [$st] $b $mode"; continue
            fi
            echo "$r,$mode,$b,$(wall_of "$tf"),$(se_val phase1 "$se"),$(se_val phase2 "$se"),$(se_val unique_kmers "$se"),ok" >> "$CSV"
        done
    done
    echo "  round $r done"
done

echo ""
awk -F, 'NR>1 && $8=="ok" {s[$2]+=$6; n[$2]++}
         END {for (m in s) printf "[bench] %s: mean phase 2 %.1f ms over %d runs\n", m, 1000*s[m]/n[m], n[m]}' "$CSV"
