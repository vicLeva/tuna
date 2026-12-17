#!/usr/bin/env bash
# ci_gz_test.sh - gzipped FASTQ must give the same counts as plain FASTQ, and
# broken gzip input must fail.
#
# Usage: bash ci_gz_test.sh <tuna binary> [isa-l|zlib]
#
# Two gzipped FASTQ files, one of them multi-member, read with -t 4 -gt 2 so
# phase 1 runs the gzip reader threads; counted again from the plain files
# with -t 1. With a second argument, also checks that tuna --version reports
# that gzip inflater.
#
# Then a truncated .gz must fail with "Truncated", and an empty .gz (a valid
# empty archive, or a 0-byte file) with "Empty file". Each case is read as
# FASTA and as FASTQ, with -t 1 and with -t 4 -gt 2: gzipped FASTA and -t 1
# go through GzInput, gzipped FASTQ with -t 4 through AsyncGzInput.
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

# expect_error <pattern> <tuna arguments...>: tuna must exit non-zero and
# print <pattern> on stderr.
expect_error() {
    local pattern=$1; shift
    local status=0
    "$TUNA" "$@" > /dev/null 2> "$W/err" || status=$?
    if [[ $status -eq 0 ]]; then
        echo "expected failure with \"$pattern\", got exit code 0: tuna $*"; exit 1
    fi
    grep -q "$pattern" "$W/err" || {
        echo "expected \"$pattern\" (exit code $status), got: $(cat "$W/err")"; exit 1; }
}

awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2' "$W/a.fq" > "$W/a.fa"
gzip -c "$W/a.fa" > "$W/a.fa.gz"
gzip -c "$W/a.fq" > "$W/a.fq.gz"
head -c $(( $(wc -c < "$W/a.fa.gz") / 2 )) "$W/a.fa.gz" > "$W/trunc.fa.gz"
head -c $(( $(wc -c < "$W/a.fq.gz") / 2 )) "$W/a.fq.gz" > "$W/trunc.fq.gz"
gzip -c < /dev/null > "$W/empty.fa.gz"
cp "$W/empty.fa.gz" "$W/empty.fq.gz"
: > "$W/zero.fa.gz"
: > "$W/zero.fq.gz"

for ext in fa fq; do
    for threads in "-t 1" "-t 4 -gt 2"; do
        # shellcheck disable=SC2086  # $threads holds two options
        expect_error "Truncated"  -hp -k 31 $threads "$W/trunc.$ext.gz" "$W/out.tsv"
        # shellcheck disable=SC2086
        expect_error "Empty file" -hp -k 31 $threads "$W/empty.$ext.gz" "$W/out.tsv"
        # shellcheck disable=SC2086
        expect_error "Empty file" -hp -k 31 $threads "$W/zero.$ext.gz"  "$W/out.tsv"
    done
done
echo "broken gz test passed (truncated and empty, FASTA and FASTQ)"
