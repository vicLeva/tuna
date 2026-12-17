#!/usr/bin/env bash
# ci_gz_test.sh - gzipped FASTQ must give the same counts as plain FASTQ.
#
# Usage: bash ci_gz_test.sh <tuna binary> [isa-l|zlib]
#
# Two gzipped FASTQ files, one of them multi-member, read with -t 4 -gt 2 so
# phase 1 runs the gzip reader threads; counted again from the plain files
# with -t 1. With a second argument, also checks that tuna --version reports
# that gzip inflater.
set -euo pipefail

TUNA=$1
WANT=${2:-}
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT

if [[ -n "$WANT" ]]; then
    "$TUNA" --version 2>&1 | grep -q "inflate: $WANT" || {
        echo "expected gzip inflate: $WANT, got: $("$TUNA" --version 2>&1)"; exit 1; }
fi

awk 'BEGIN { srand(7); q = ""; for (i = 0; i < 150; i++) q = q "I"
             for (r = 0; r < 4000; r++) { s = ""
                 for (i = 0; i < 150; i++) s = s substr("ACGT", int(rand() * 4) + 1, 1)
                 print "@r" r; print s; print "+"; print q } }' > "$W/a.fq"
head -n 8000 "$W/a.fq" > "$W/b1.fq"
tail -n +8001 "$W/a.fq" > "$W/b2.fq"
gzip -c "$W/b1.fq" > "$W/r1.fq.gz"
{ gzip -c "$W/b1.fq"; gzip -c "$W/b2.fq"; } > "$W/r2.fq.gz"   # multi-member
cat "$W/b1.fq" "$W/b2.fq" > "$W/plain.fq"

"$TUNA" -hp -k 31 -t 4 -gt 2 "$W/r1.fq.gz" "$W/r2.fq.gz" "$W/gz.tsv"
"$TUNA" -hp -k 31 -t 1 "$W/b1.fq" "$W/plain.fq" "$W/plain.tsv"
sort "$W/gz.tsv" > "$W/gz.sorted"
sort "$W/plain.tsv" > "$W/plain.sorted"
cmp "$W/gz.sorted" "$W/plain.sorted"
echo "gz test passed ($(wc -l < "$W/gz.tsv" | tr -d ' ') k-mers)"
