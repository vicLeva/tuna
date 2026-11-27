#!/usr/bin/env bash
# fetch_data.sh - download the eight collections the paper measures, and write
# the file lists the benchmark scripts expect.
#
# This builds the $DATA_ROOT tree documented in README.md ("Input data"):
#
#   $DATA_ROOT/
#     dataset_genome_ecoli/          fof.list
#     dataset_pangenome_salmonella/  fof.list, fof_150k.list
#     dataset_metagenome_gut/        fof.list
#     dataset_genome_human/          fof.list
#     dataset_metagenome_tara/       fof.list
#     dataset_reads_gallus/          fof.list
#     dataset_reads_human3/          fof.list
#     dataset_reads_humanr/          SRR622461_1.fastq.gz
#
# ---------------------------------------------------------------------------
# Read this before starting
# ---------------------------------------------------------------------------
# The whole set is about 800 GB, and 614 GB of that is one collection
# (human3). Nothing here is quick. Pick what you need:
#
#   ONLY_DATASETS="ecoli gut"              the two cheapest, ~25 GB
#   ONLY_DATASETS="ecoli salmonella gut human tara"   all_datasets, ~190 GB
#   ONLY_DATASETS="humanr"                 coverage_sweep, 2.5 GB
#   ONLY_DATASETS="gallus"                 big_data and nsweep, in part, 24 GB
#   ONLY_DATASETS="gallus human3"          all of big_data and nsweep, 638 GB
#
# Every download resumes: a file already on disk at its expected size is
# skipped, a partial one is continued. Re-running after an interruption, or
# after widening ONLY_DATASETS, costs only what is missing.
#
# ---------------------------------------------------------------------------
# What is NOT exactly reproducible, and why
# ---------------------------------------------------------------------------
# Five of the eight collections are subsets of much larger public sets, and
# the paper's subsets were selected in 2026. Three of those selections are
# recovered here exactly, two only approximately:
#
#   salmonella  EXACT. The 25000 samples are the first, in sorted accession
#               order, of the intersection between the ENA 661k collection and
#               ENA's Salmonella enterica samples (taxid 28901). That
#               intersection is 181140 samples today and the first two are
#               SAMD00002684 and SAMD00003501, which is what the paper's run
#               used. ENA keeps growing, so the intersection may gain members,
#               but not at the head of the sorted order. The portal has been
#               seen to answer the sample query with a truncated list and no
#               error, which would quietly change the subset, so the list is
#               checked against the portal's count endpoint and re-fetched
#               until it is complete.
#   ecoli       EXACT. One Zenodo tarball, 3682 assemblies, of which every
#               experiment takes the first 3500.
#   tara,       EXACT. Named accessions.
#   gallus,
#   human3,
#   humanr
#   gut         APPROXIMATE. The paper used HumGut v1. That server now
#               publishes HumGut2 only (31225 genomes, August 2025) and v1 is
#               gone, so the 10000 genomes taken here are not the same 10000.
#               Expect the Gut per-file numbers to shift slightly.
#   human       APPROXIMATE. The HPRC Year 1 index holds 47 samples plus two
#               references; the paper's 60 files came from 30 of those samples,
#               and the record of which 30 is incomplete (it is the first 30 in
#               sorted order except HG005 and HG00733, with no note of why
#               those two are absent). This script takes the first 30
#               non-reference samples, so it includes those two and omits the
#               two that follow.
#
# ---------------------------------------------------------------------------
# Usage
# ---------------------------------------------------------------------------
#   bash fetch_data.sh                     print the plan, download nothing
#   YES=1 bash fetch_data.sh               download everything
#   ONLY_DATASETS="ecoli" YES=1 bash fetch_data.sh
#
#   DATA_ROOT      where the tree goes   [default $BENCH_HOME/data]
#   ONLY_DATASETS  subset of: ecoli salmonella gut human tara gallus human3 humanr
#   JOBS           parallel downloads    [default 4]
#   YES            1 to skip the confirmation prompt
#   FOF_ONLY       1 to only rebuild the fof lists from what is already there
#   KEEP_ARCHIVES  1 to keep the ecoli and gut tarballs after extraction
#   MANIFEST_ONLY  1 to resolve every download URL and write them to
#                  $DATA_ROOT/urls.tsv without downloading anything. Use it to
#                  hand the list to a transfer tool, or to check from a login
#                  node that every source still resolves.
#   N_SALMONELLA   how many 661k samples       [default 25000]
#   N_GUT          how many HumGut genomes     [default 10000]
#   N_HUMAN        how many HPRC samples, x2 files  [default 30]
#
# Needs: curl, tar, gzip, awk, sort. No SRA toolkit: everything comes over
# plain HTTPS from EBI, Zenodo, NMBU and the HPRC S3 bucket.

set -uo pipefail
export LC_ALL=C LANG=C

# --- internal worker: one file, resumable ---------------------------------
# Re-invoked through xargs for parallelism, so it has to come before anything
# that would run on a normal invocation.
if [[ "${1:-}" == "--fetch-one" ]]; then
    url="$2"; dest="$3"; want="${4:-0}"
    mkdir -p "$(dirname "$dest")"

    curl_opts=(-fsSL --retry 8 --retry-delay 15 --retry-all-errors
               --connect-timeout 30 --speed-time 300 --speed-limit 10240)

    # Some sources publish sizes (ENA, Zenodo) and some do not (the HPRC S3
    # index, the 661k path map). Without one there is no way to tell a complete
    # file from a truncated one, so ask the server, but only when there is
    # something on disk to compare against: on a cold run that would be one
    # extra request per file for nothing.
    if [[ -f "$dest" && "$want" == 0 ]]; then
        want=$(curl -fsSLI "${curl_opts[@]}" "$url" \
               | awk 'BEGIN{IGNORECASE=1} /^content-length:/{v=$2} END{gsub(/\r/,"",v); print v+0}')
        [[ -z "$want" ]] && want=0
    fi

    have=$(stat -c %s "$dest" 2>/dev/null || echo 0)
    if [[ "$want" != 0 && "$have" == "$want" ]]; then
        echo "  [have] $(basename "$dest")"; exit 0
    fi

    echo "  [get ] $(basename "$dest")"
    curl "${curl_opts[@]}" -C - -o "$dest" "$url"
    rc=$?
    # 33 is "this server cannot resume": start the file over, once.
    if (( rc == 33 )); then
        rm -f "$dest"
        curl "${curl_opts[@]}" -o "$dest" "$url"; rc=$?
    fi
    # A complete file plus -C - makes curl ask for a range past the end, which
    # some servers answer with 416. That is success, not failure.
    if (( rc != 0 )) && [[ "$want" != 0 ]] \
       && [[ "$(stat -c %s "$dest" 2>/dev/null || echo 0)" == "$want" ]]; then
        rc=0
    fi
    (( rc == 0 )) || echo "  [FAIL] $(basename "$dest") (curl $rc)" >&2
    exit $rc
fi

SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"

: "${BENCH_HOME:=$HOME/tuna_bench}"
: "${DATA_ROOT:=$BENCH_HOME/data}"
: "${ONLY_DATASETS:=}"
: "${JOBS:=4}"
: "${YES:=}"
: "${FOF_ONLY:=}"
: "${KEEP_ARCHIVES:=}"
: "${MANIFEST_ONLY:=}"
: "${N_SALMONELLA:=25000}"
: "${N_GUT:=10000}"
: "${N_HUMAN:=30}"

ALL="ecoli salmonella gut human tara gallus human3 humanr"
TMP="$DATA_ROOT/.fetch_tmp"

ENA_API="https://www.ebi.ac.uk/ena/portal/api"
EBI_FTP="https://ftp.ebi.ac.uk/pub/databases/ENA2018-bacteria-661k"
HPRC_INDEX="https://raw.githubusercontent.com/human-pangenomics/HPP_Year1_Assemblies/main/assembly_index/Year1_assemblies_v2_genbank.index"
HPRC_S3="https://s3-us-west-2.amazonaws.com/human-pangenomics"
HUMGUT="https://arken.nmbu.no/~larssn/humgut/HumGut2.tar"
ECOLI_TGZ="https://zenodo.org/records/6577997/files/coli3682_dataset.tar.gz?download=1"

want() { [[ -z "$ONLY_DATASETS" || " $ONLY_DATASETS " == *" $1 "* ]]; }

for d in $ONLY_DATASETS; do
    [[ " $ALL " == *" $d "* ]] || { echo "[error] unknown dataset '$d'"; echo "        known: $ALL"; exit 1; }
done
case "$DATA_ROOT" in
    *[[:space:]]*) echo "[error] DATA_ROOT must not contain whitespace: $DATA_ROOT"; exit 1 ;;
esac
for c in curl tar gzip awk sort; do
    command -v "$c" >/dev/null || { echo "[error] $c not found"; exit 1; }
done

# --- the plan -------------------------------------------------------------
# Download sizes are the real byte counts as of November 2026, from the ENA
# and Zenodo APIs; disk is what remains after extraction.
tot_files=0; tot_gb=0
plan_row() {
    printf '  %-11s %6s files  %8s download  %8s on disk  %s\n' "$@"
    tot_files=$(( tot_files + $2 ))
    tot_gb=$(awk -v a="$tot_gb" -v b="$3" 'BEGIN{printf "%.1f", a+b}')
}
echo "[fetch] DATA_ROOT : $DATA_ROOT"
echo "[fetch] datasets  : ${ONLY_DATASETS:-all}"
echo ""
want ecoli      && plan_row ecoli      3682  "5.8 GB"  "6 GB"   "Zenodo 6577997"
want salmonella && plan_row salmonella "$N_SALMONELLA" "37 GB" "37 GB" "ENA 661k, Salmonella subset"
want gut        && plan_row gut        31225 "19.4 GB" "39 GB"  "HumGut2 (see note above)"
want human      && plan_row human      $((N_HUMAN*2)) "50 GB" "50 GB" "HPRC Year 1 assemblies"
want tara       && plan_row tara       12    "44 GB"   "44 GB"  "ENA, 6 Tara Oceans runs"
want gallus     && plan_row gallus     12    "24 GB"   "24 GB"  "ENA, 6 runs"
want human3     && plan_row human3     36    "614 GB"  "614 GB" "ENA, 18 runs"
want humanr     && plan_row humanr     1     "2.5 GB"  "2.5 GB" "ENA SRR622461, forward only"
echo "  ---------------------------------------------------------------"
printf '  %-11s %6s files  %8s download\n' total "$tot_files" "$tot_gb GB"
echo ""
echo "  gut needs the 19.4 GB tar and its 19 GB of contents at the same time."
echo "  Pass KEEP_ARCHIVES=1 to keep the ecoli and gut archives afterwards."
echo ""

if [[ -n "$MANIFEST_ONLY" ]]; then
    echo "[fetch] MANIFEST_ONLY=1: resolving urls, downloading nothing"
    mkdir -p "$DATA_ROOT" "$TMP" 2>/dev/null
    : > "$DATA_ROOT/urls.tsv"
elif [[ -n "$FOF_ONLY" ]]; then
    echo "[fetch] FOF_ONLY=1: rebuilding file lists from what is already on disk"
elif [[ -z "$YES" ]]; then
    if [[ -t 0 ]]; then
        read -r -p "Start downloading? [y/N] " a
        [[ "$a" == y || "$a" == Y ]] || { echo "Nothing done. Set YES=1 to skip this prompt."; exit 0; }
    else
        echo "Nothing downloaded: this is a plan only."
        echo "Re-run with YES=1 to start, or narrow it with ONLY_DATASETS."
        exit 0
    fi
fi

mkdir -p "$DATA_ROOT" "$TMP" || { echo "[error] cannot write $DATA_ROOT"; exit 1; }

# --- helpers --------------------------------------------------------------
# A manifest is "url<TAB>dest<TAB>expected_bytes" lines; fetch_all downloads
# them JOBS at a time and reports how many failed.
fetch_all() {  # args: <manifest> <label>
    local man="$1" label="$2" n
    n=$(wc -l < "$man")
    (( n == 0 )) && { echo "  nothing to fetch"; return 0; }
    if [[ -n "$MANIFEST_ONLY" ]]; then
        cat "$man" >> "$DATA_ROOT/urls.tsv"
        echo "  $n urls -> $DATA_ROOT/urls.tsv"
        return 0
    fi
    echo "  $n files, $JOBS at a time"
    local fails=0
    # -L is not available everywhere; feed xargs one line at a time instead.
    if ! tr '\t' '\n' < "$man" | xargs -P "$JOBS" -n 3 "$SELF" --fetch-one; then
        fails=1
    fi
    (( fails )) && echo "  [warn] $label: some files failed; re-run to retry them"
    return 0
}

# One ENA run's file list. Echoes "url<TAB>bytes" lines.
# args: <accession> <fastq|submitted>
ena_files() {
    local acc="$1" which="$2" f b
    case "$which" in
        fastq)     f=fastq_ftp;     b=fastq_bytes     ;;
        submitted) f=submitted_ftp; b=submitted_bytes ;;
    esac
    curl -fsSL --retry 5 --retry-delay 10 --max-time 180 \
        "$ENA_API/filereport?accession=$acc&result=read_run&fields=run_accession,$f,$b&format=tsv" \
    | awk -F'\t' 'NR==2 {
          np=split($2,p,";"); nb=split($3,q,";");
          for (i=1;i<=np;i++) if (p[i] != "") printf "https://%s\t%s\n", p[i], (i<=nb ? q[i] : 0)
      }'
}

# fof.list from a directory, sorted, absolute paths, optionally capped.
# args: <dir> <glob> <fof path> [limit]
write_fof() {
    local dir="$1" glob="$2" fof="$3" lim="${4:-0}"
    [[ -d "$dir" ]] || { echo "  [skip] no $dir, no fof written"; return 0; }
    ( cd "$dir" && ls -1 $glob 2>/dev/null | sort ) \
        | awk -v d="$dir" '{print d"/"$0}' > "$fof.tmp"
    # An empty fof is worse than none: the bench scripts test for the file,
    # so one that exists and lists nothing turns a clean [skip] into a run
    # that measures nothing.
    if [[ ! -s "$fof.tmp" ]]; then
        rm -f "$fof.tmp" "$fof"
        echo "  [skip] $dir holds no $glob, no fof written"
        return 0
    fi
    if (( lim > 0 )); then head -n "$lim" "$fof.tmp" > "$fof"; else mv "$fof.tmp" "$fof"; fi
    rm -f "$fof.tmp"
    echo "  [fof ] $fof  ($(wc -l < "$fof") files)"
}

# --- ecoli ----------------------------------------------------------------
# One tarball of 3682 plain .fna. The paper counts them gzipped, as it does
# every other collection, so they are compressed after extraction.
do_ecoli() {
    local dir="$DATA_ROOT/dataset_genome_ecoli" data
    data="$dir/data"
    mkdir -p "$dir"
    if [[ -z "$FOF_ONLY" ]] && ! ls "$data"/*.fna.gz >/dev/null 2>&1; then
        local tgz="$TMP/coli3682_dataset.tar.gz"
        printf '%s\t%s\t%s\n' "$ECOLI_TGZ" "$tgz" 5831901280 > "$TMP/man_ecoli"
        fetch_all "$TMP/man_ecoli" ecoli
        [[ -n "$MANIFEST_ONLY" ]] && return 0
        [[ -s "$tgz" ]] || { echo "  [FAIL] ecoli: no archive"; return 1; }
        echo "  extracting"
        mkdir -p "$data"
        tar -xzf "$tgz" -C "$data" --strip-components=1 || return 1
        [[ -n "$KEEP_ARCHIVES" ]] || rm -f "$tgz"
        echo "  compressing $(ls -1 "$data"/*.fna 2>/dev/null | wc -l) assemblies"
        find "$data" -name '*.fna' -print0 | xargs -0 -P "$JOBS" -n 32 gzip -f
    fi
    write_fof "$data" '*.fna.gz' "$dir/fof.list"
}

# --- salmonella -----------------------------------------------------------
# The 661k collection publishes a sample-id to path map but no species label,
# so the species comes from ENA itself: every sample under taxid 28901
# (Salmonella enterica), intersected with the collection. Sorted, the first
# N are taken. This reproduces the paper's subset exactly - see the note at
# the top of the file.
do_salmonella() {
    local dir="$DATA_ROOT/dataset_pangenome_salmonella" data="$DATA_ROOT/dataset_pangenome_salmonella/data"
    mkdir -p "$dir" "$data"
    if [[ -z "$FOF_ONLY" ]]; then
        local sal="$TMP/salmonella_samples.tsv" paths="$TMP/661k_paths.txt" sel="$TMP/salmonella_selected.txt"
        local n_exp got try
        # The portal's search endpoint has been seen to return a truncated
        # result with a 200 and no error - 298417 rows where there were
        # 940648 - which would silently shrink the intersection below. Its
        # count endpoint is cheap and reliable, so it is the check.
        n_exp=$(curl -fsSL --retry 5 --max-time 180 \
                "$ENA_API/count?result=sample&query=tax_tree(28901)" | tail -1)
        [[ "$n_exp" =~ ^[0-9]+$ ]] || n_exp=0
        (( n_exp )) && echo "  ENA has $n_exp Salmonella enterica samples (taxid 28901)"
        got=0
        [[ -s "$sal" ]] && got=$(( $(wc -l < "$sal") - 1 ))
        for try in 1 2 3; do
            if (( n_exp > 0 && got >= n_exp )); then break; fi
            (( try > 1 || got > 0 )) && echo "  [warn] sample list had $got of $n_exp rows, re-fetching"
            echo "  listing ENA Salmonella enterica samples (attempt $try)"
            curl -fsSL --retry 5 --max-time 900 \
                "$ENA_API/search?result=sample&query=tax_tree(28901)&fields=sample_accession&format=tsv&limit=0" \
                -o "$sal.part" || { echo "  [FAIL] ENA sample search"; return 1; }
            mv -f "$sal.part" "$sal"
            got=$(( $(wc -l < "$sal") - 1 ))
        done
        if (( n_exp > 0 && got < n_exp )); then
            echo "  [FAIL] ENA kept returning $got of $n_exp sample accessions."
            echo "         The subset would not be the paper's. Try again later."
            return 1
        fi
        if [[ ! -s "$paths" ]]; then
            echo "  fetching the 661k sample-to-path map"
            curl -fsSL --retry 5 --max-time 600 "$EBI_FTP/sampleid_assembly_paths.txt" -o "$paths.part" \
                || { echo "  [FAIL] 661k path map"; return 1; }
            mv -f "$paths.part" "$paths"
        fi
        awk 'NR>1 && $1 ~ /^SAM/ {print $1}' "$sal" | sort -u > "$TMP/sal.ids"
        awk -F'\t' '{print $1"\t"$2}' "$paths" | sort -k1,1 > "$TMP/all.paths"
        join -t $'\t' -1 1 -2 1 "$TMP/sal.ids" "$TMP/all.paths" > "$TMP/sal.in661k"
        local n_isect; n_isect=$(wc -l < "$TMP/sal.in661k")
        echo "  $n_isect of them are in the 661k collection; taking the first $N_SALMONELLA"
        if (( n_isect < N_SALMONELLA )); then
            echo "  [FAIL] only $n_isect available, $N_SALMONELLA asked for"; return 1
        fi
        head -n "$N_SALMONELLA" "$TMP/sal.in661k" > "$sel"
        # The map's second field is a server-side path under /ebi/ftp; strip
        # that prefix to get the public one.
        awk -F'\t' -v e="$EBI_FTP" -v d="$data" '{
                p=$2; sub(/^\/ebi\/ftp\/pub\/databases\/ENA2018-bacteria-661k/, "", p);
                n=$1".contigs.fa.gz";
                printf "%s%s\t%s/%s\t0\n", e, p, d, n
            }' "$sel" > "$TMP/man_salmonella"
        fetch_all "$TMP/man_salmonella" salmonella
        [[ -n "$MANIFEST_ONLY" ]] && return 0
    fi
    write_fof "$data" '*.contigs.fa.gz' "$dir/fof.list"
    # bench_all_datasets.sh reads fof.list for the per-file sample and
    # fof_150k.list for the whole-collection pass. Both are this collection.
    cp -f "$dir/fof.list" "$dir/fof_150k.list"
    echo "  [fof ] $dir/fof_150k.list  (copy of fof.list, which is what the collection pass reads)"
}

# --- gut ------------------------------------------------------------------
do_gut() {
    local dir="$DATA_ROOT/dataset_metagenome_gut" data="$DATA_ROOT/dataset_metagenome_gut/data"
    mkdir -p "$dir"
    if [[ -z "$FOF_ONLY" ]] && ! ls "$data"/*.fna.gz >/dev/null 2>&1; then
        local tarf="$TMP/HumGut2.tar"
        printf '%s\t%s\t%s\n' "$HUMGUT" "$tarf" 19370137600 > "$TMP/man_gut"
        fetch_all "$TMP/man_gut" gut
        [[ -n "$MANIFEST_ONLY" ]] && return 0
        [[ -s "$tarf" ]] || { echo "  [FAIL] gut: no archive"; return 1; }
        echo "  extracting (19 GB, fna/*.fna.gz)"
        mkdir -p "$data"
        tar -xf "$tarf" -C "$data" --strip-components=1 || return 1
        [[ -n "$KEEP_ARCHIVES" ]] || rm -f "$tarf"
    fi
    # HumGut2 holds 31225 genomes; the paper counts 10000 of them.
    write_fof "$data" '*.fna.gz' "$dir/fof.list" "$N_GUT"
}

# --- human ----------------------------------------------------------------
# The HPRC index lists both haplotypes per sample as s3:// URLs; the bucket is
# public over HTTPS. CHM13 and GRCh38 are references, not cohort samples, so
# they are dropped before taking the first N samples.
do_human() {
    local dir="$DATA_ROOT/dataset_genome_human" data="$DATA_ROOT/dataset_genome_human/data"
    mkdir -p "$dir" "$data"
    if [[ -z "$FOF_ONLY" ]]; then
        local idx="$TMP/hprc_year1.index"
        [[ -s "$idx" ]] || curl -fsSL --retry 5 --max-time 180 "$HPRC_INDEX" -o "$idx" \
            || { echo "  [FAIL] HPRC index"; return 1; }
        awk -F'\t' 'NR>1 && $1 !~ /^(CHM13|GRCh38)/ {print $1"\t"$2"\t"$3}' "$idx" \
            | sort -k1,1 | head -n "$N_HUMAN" > "$TMP/human_samples"
        echo "  $(wc -l < "$TMP/human_samples") samples, 2 haplotypes each"
        awk -F'\t' -v s3="$HPRC_S3" -v d="$data" '{
                for (i=2;i<=3;i++) {
                    u=$i; if (u=="") continue
                    sub(/^s3:\/\/human-pangenomics/, s3, u)
                    n=u; sub(/.*\//, "", n)
                    printf "%s\t%s/%s\t0\n", u, d, n
                }
            }' "$TMP/human_samples" > "$TMP/man_human"
        fetch_all "$TMP/man_human" human
        [[ -n "$MANIFEST_ONLY" ]] && return 0
    fi
    write_fof "$data" '*.fa.gz' "$dir/fof.list"
}

# --- the read sets: tara, gallus, human3, humanr --------------------------
# All four come from ENA, resolved through the portal API rather than from
# hard-coded paths, because the directory layout under vol1 has changed before.
#
# tara takes the SUBMITTED files, not the ENA-generated ones: the paper counts
# the Genoscope-submitted AHX_* files, and the generated ERR*.fastq.gz of the
# same runs differ in size and read count.
TARA_RUNS="ERR315827 ERR318594 ERR318583 ERR318616 ERR318585 ERR1726642"
GALLUS_RUNS="SRR105788 SRR105789 SRR105792 SRR105794 SRR197985 SRR197986"
HUMAN3_RUNS="ERR174324 ERR174325 ERR174326 ERR174327 ERR174328 ERR174329
             ERR174330 ERR174331 ERR174332 ERR174333 ERR174334 ERR174335
             ERR174336 ERR174337 ERR174338 ERR174339 ERR174340 ERR174341"

# args: <dataset dir name> <"runs"> <fastq|submitted> <glob>
do_ena_reads() {
    local dirname="$1" runs="$2" which="$3" glob="$4"
    local dir="$DATA_ROOT/$dirname" data="$DATA_ROOT/$dirname/data"
    mkdir -p "$dir" "$data"
    if [[ -z "$FOF_ONLY" ]]; then
        local man="$TMP/man_$dirname" acc lines
        : > "$man"
        for acc in $runs; do
            lines=$(ena_files "$acc" "$which")
            [[ -z "$lines" ]] && { echo "  [warn] $acc: ENA returned no files"; continue; }
            printf '%s\n' "$lines" | awk -F'\t' -v d="$data" '{
                    n=$1; sub(/.*\//, "", n)
                    printf "%s\t%s/%s\t%s\n", $1, d, n, $2
                }' >> "$man"
        done
        fetch_all "$man" "$dirname"
        [[ -n "$MANIFEST_ONLY" ]] && return 0
    fi
    write_fof "$data" "$glob" "$dir/fof.list"
}

do_tara()   { do_ena_reads dataset_metagenome_tara "$TARA_RUNS"  submitted '*.fastq.gz'; }
do_gallus() { do_ena_reads dataset_reads_gallus    "$GALLUS_RUNS" fastq    '*.fastq.gz'; }
do_human3() { do_ena_reads dataset_reads_human3    "$HUMAN3_RUNS" fastq    '*.fastq.gz'; }

# humanr is the coverage sweep's single source file, and bench_coverage_sweep.sh
# expects it at a fixed path, not through a fof. Forward reads only.
do_humanr() {
    local dir="$DATA_ROOT/dataset_reads_humanr"
    mkdir -p "$dir"
    if [[ -z "$FOF_ONLY" ]]; then
        ena_files SRR622461 fastq \
            | awk -F'\t' -v d="$dir" '$1 ~ /_1\.fastq\.gz$/ {n=$1; sub(/.*\//,"",n); printf "%s\t%s/%s\t%s\n", $1, d, n, $2}' \
            > "$TMP/man_humanr"
        fetch_all "$TMP/man_humanr" humanr
        [[ -n "$MANIFEST_ONLY" ]] && return 0
    fi
    if [[ -f "$dir/SRR622461_1.fastq.gz" ]]; then
        echo "  [ok  ] $dir/SRR622461_1.fastq.gz"
    else
        echo "  [warn] $dir/SRR622461_1.fastq.gz missing; bench_coverage_sweep.sh will not run"
    fi
}

# --- run ------------------------------------------------------------------
started=$(date +%s)
for ds in $ALL; do
    want "$ds" || continue
    echo ""
    echo "######## $ds"
    "do_$ds" || echo "  [warn] $ds did not finish; re-run to continue"
done

rmdir "$TMP" 2>/dev/null

echo ""
echo "[fetch] done in $(( ($(date +%s) - started) / 60 )) min"
if [[ -n "$MANIFEST_ONLY" ]]; then
    echo "[fetch] $(wc -l < "$DATA_ROOT/urls.tsv") urls in $DATA_ROOT/urls.tsv"
    echo "[fetch] columns: url, destination, expected bytes (0 = ask the server)"
    exit 0
fi

echo ""
printf '  %-32s %8s  %s\n' directory files size
for ds in dataset_genome_ecoli dataset_pangenome_salmonella dataset_metagenome_gut \
          dataset_genome_human dataset_metagenome_tara dataset_reads_gallus \
          dataset_reads_human3 dataset_reads_humanr; do
    d="$DATA_ROOT/$ds"
    [[ -d "$d" ]] || continue
    printf '  %-32s %8s  %s\n' "$ds" \
        "$(find "$d" -type f \( -name '*.gz' -o -name '*.fna' \) 2>/dev/null | wc -l)" \
        "$(du -sh "$d" 2>/dev/null | cut -f1)"
done
echo ""
echo "[fetch] next: TUNA=../build/tuna bash smoke_test.sh     (checks the harness)"
echo "[fetch]       DATA_ROOT=$DATA_ROOT bash run_paper_suite.sh"
