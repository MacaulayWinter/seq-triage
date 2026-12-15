#!/usr/bin/env bash
#*******************************************************************************
# build_samplesheet.sh: a seq-triage / seq-resistome samplesheet from an ENA
#                       project accession (real-study run, ISCA job 5)
#
# WHAT IT DOES  Reads ENA's table of runs for one study (a small text table, no
#               reads) and writes, in the output folder:
#                 samplesheet.csv        sample,fastq_1,fastq_2,platform[,sample_type]
#                                        paths are LOCAL (inside --reads-dir):
#                                        the reads are fetched by fetch_reads.sh
#                 download_manifest.tsv  run, file, url, md5, bytes, dest
#                 run_info.tsv           sample, run, instrument, pairs, bytes
#                 selection_log.txt      what was kept and why each row was dropped
#                 ena_filereport.tsv     the ENA table as received (a saved copy)
#               It downloads NO reads. With --accession it asks ENA for the table
#               (one small request); with --ena-table it works offline from a
#               saved table (used by the tests).
# KEEPS         Illumina, paired-end, library strategy WGS, library source
#               METAGENOMIC. Everything else in the study (amplicon, RNA-seq,
#               single-end ...) is dropped and counted in selection_log.txt.
#               A sample sequenced in several runs gets one row per run, same
#               sample name (both pipelines join them as lanes).
# CHOOSING      --max-samples N keeps N samples chosen by a fixed, seeded
#               pseudo-random rule (POSIX cksum of "<seed>:<sample>"), not the
#               first N: the same study, N and seed always give the same sheet.
#
# Usage:  bash build_samplesheet.sh (--accession PRJEB45516 | --ena-table FILE)
#             --out DIR [--reads-dir DIR] [--max-samples N] [--seed S]
#             [--min-pairs N] [--sample-type metagenome|none] [--url-prefix https://]
#   --reads-dir    where fetch_reads.sh will put the reads (default OUT/reads)
#   --select       seeded (default) or first: 'first' takes the samples with the
#                  lowest run accessions, after --min-pairs (a rule you can state
#                  before the run)
#   --min-pairs    drop runs with fewer read pairs than this (default 0: keep
#                  thin samples, so triage's left-out decisions get exercised)
#   --sample-type  declare this sample_type for every sample (default
#                  metagenome, as a user who knows their study would); 'none'
#                  leaves it undeclared so the reads must decide
#*******************************************************************************
set -euo pipefail

accession=""; table=""; out=""; reads_dir=""; max_samples=0; seed=1; min_pairs=0; select=seeded
sample_type=metagenome; prefix="https://"
die() { echo "build_samplesheet.sh: $*" >&2; exit 1; }
while [ $# -gt 0 ]; do
    case $1 in
        --accession)   accession=${2:?}; shift 2 ;;
        --ena-table)   table=${2:?}; shift 2 ;;
        --out)         out=${2:?}; shift 2 ;;
        --reads-dir)   reads_dir=${2:?}; shift 2 ;;
        --max-samples) max_samples=${2:?}; shift 2 ;;
        --seed)        seed=${2:?}; shift 2 ;;
        --select)      select=${2:?}; shift 2 ;;
        --min-pairs)   min_pairs=${2:?}; shift 2 ;;
        --sample-type) sample_type=${2:?}; shift 2 ;;
        --url-prefix)  prefix=${2:?}; shift 2 ;;
        -h|--help)     sed -n '2,/^#\*\*\*\*/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done
[ -n "$out" ] || die "--out DIR is required"
{ [ -n "$accession" ] || [ -n "$table" ]; } || die "give --accession or --ena-table"
{ [ -z "$accession" ] || [ -z "$table" ]; } || die "give --accession or --ena-table, not both"
case $max_samples in ''|*[!0-9]*) die "--max-samples must be a whole number" ;; esac
case $min_pairs   in ''|*[!0-9]*) die "--min-pairs must be a whole number" ;; esac
case $select in seeded|first) ;; *) die "--select must be seeded or first" ;; esac
case $sample_type in metagenome|none) ;; *) die "--sample-type must be metagenome or none" ;; esac
if [ -n "$accession" ]; then
    [[ $accession =~ ^(PRJ(EB|NA|DB)[0-9]+|[EDS]RP[0-9]+)$ ]] || die "'$accession' is not a project or study accession (PRJEB..., PRJNA..., PRJDB..., ERP...)"
fi

mkdir -p "$out"; out=$(cd "$out" && pwd)
[ -n "$reads_dir" ] || reads_dir="$out/reads"
case $reads_dir in /*) ;; *) reads_dir="$PWD/$reads_dir" ;; esac

raw="$out/ena_filereport.tsv"
if [ -n "$accession" ]; then
    fields=run_accession,sample_accession,study_accession,library_strategy,library_source,instrument_platform,instrument_model,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,first_public,scientific_name
    echo "Asking ENA for the run table of $accession (a small table, no reads) ..."
    curl -sS --fail --retry 3 --max-time 120 -G "https://www.ebi.ac.uk/ena/portal/api/filereport" \
        --data-urlencode "accession=$accession" --data-urlencode "result=read_run" \
        --data-urlencode "fields=$fields" --data-urlencode "format=tsv" -o "$raw" \
        || die "could not fetch the run table from ENA"
else
    [ -f "$table" ] || die "no such file: $table"
    cp "$table" "$raw"
fi
[ "$(wc -l < "$raw")" -ge 2 ] || die "ENA returned no runs for this accession (is it a read study, and public?)"

# ---- 1. row filter (columns found by NAME: ENA does not keep the order asked) ---
kept="$out/.kept.tsv"; reasons="$out/.reasons.tsv"
awk -F'\t' -v minpairs="$min_pairs" -v kept="$kept" -v reasons="$reasons" '
NR == 1 { for (i = 1; i <= NF; i++) { gsub(/\r/, "", $i); col[$i] = i }
          need = "run_accession sample_accession library_strategy library_source instrument_platform library_layout read_count fastq_ftp fastq_md5 fastq_bytes"
          n = split(need, nm, " ")
          for (i = 1; i <= n; i++) if (!(nm[i] in col)) { print "missing column " nm[i] > "/dev/stderr"; exit 3 }
          next }
function fail(r) { if (!bad) { bad = 1; why[r]++ } }
{
    gsub(/\r/, ""); bad = 0; m1 = m2 = b1 = b2 = ""
    run = $col["run_accession"]; sample = $col["sample_accession"]
    if ($col["library_strategy"] != "WGS")            fail("library_strategy is not WGS")
    if ($col["library_source"]   != "METAGENOMIC")    fail("library_source is not METAGENOMIC")
    if ($col["instrument_platform"] != "ILLUMINA")    fail("platform is not ILLUMINA")
    if ($col["library_layout"]   != "PAIRED")         fail("not paired-end")
    if (sample == "" || sample !~ /^[A-Za-z0-9._-]+$/) fail("no usable sample accession")
    if ($col["fastq_ftp"] == "")                      fail("no FASTQ files listed by ENA")
    nf = split($col["fastq_ftp"], f, ";"); split($col["fastq_md5"], m, ";"); split($col["fastq_bytes"], b, ";")
    u1 = ""; u2 = ""
    for (i = 1; i <= nf; i++) {
        if (f[i] ~ /_1\.fastq\.gz$/) { u1 = f[i]; m1 = m[i]; b1 = b[i] }
        if (f[i] ~ /_2\.fastq\.gz$/) { u2 = f[i]; m2 = m[i]; b2 = b[i] }
    }
    if (u1 == "" || u2 == "")                         fail("paired run without both _1 and _2 files")
    if (m1 == "" || m2 == "")                         fail("ENA lists no checksum for the files")
    pairs = $col["read_count"] + 0
    if (pairs < minpairs)                             fail("fewer than --min-pairs read pairs")
    if (bad) next
    model = ("instrument_model" in col) ? $col["instrument_model"] : ""
    gsub(/\t/, " ", model)
    printf "%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", sample, run, model, pairs, b1 + b2, u1, m1, b1, u2, m2, b2 > kept
}
END { for (r in why) printf "%d\t%s\n", why[r], r > reasons }
' "$raw" || die "the ENA table is missing a column the builder needs"
touch "$kept" "$reasons"
total_rows=$(( $(wc -l < "$raw") - 1 ))
n_kept=$(wc -l < "$kept" | tr -d ' ')
[ "$n_kept" -gt 0 ] || { echo "No run passed the filters:"; sort -rn "$reasons" | sed 's/^/  /'; die "nothing to build"; }

# ---- 2. choose samples (seeded, reproducible) ---------------------------------
chosen="$out/.chosen.txt"
if [ "$select" = first ]; then
    # rule written down before any run: samples in order of their lowest run accession
    sort -t$'\t' -k2,2 "$kept" | awk -F'\t' '!seen[$1]++ {print NR, $1}' > "$out/.ranked.txt"
else
    cut -f1 "$kept" | sort -u | while read -r s; do
        printf '%s %s\n' "$(printf '%s:%s' "$seed" "$s" | cksum | cut -d' ' -f1)" "$s"
    done | sort -n -k1,1 -k2,2 > "$out/.ranked.txt"
fi
n_samples_all=$(wc -l < "$out/.ranked.txt" | tr -d ' ')
if [ "$max_samples" -gt 0 ] && [ "$max_samples" -lt "$n_samples_all" ]; then
    head -n "$max_samples" "$out/.ranked.txt" | cut -d' ' -f2 | sort > "$chosen"
else
    cut -d' ' -f2 "$out/.ranked.txt" | sort > "$chosen"
fi

# ---- 3. write the outputs -----------------------------------------------------
sort -t$'\t' -k1,1 -k2,2 "$kept" | awk -F'\t' -v chosen="$chosen" -v rd="$reads_dir" -v pre="$prefix" -v st="$sample_type" \
    -v sheet="$out/samplesheet.csv" -v man="$out/download_manifest.tsv" -v info="$out/run_info.tsv" '
BEGIN { while ((getline s < chosen) > 0) pick[s] = 1
        hdr = "sample,fastq_1,fastq_2,platform"; if (st != "none") hdr = hdr ",sample_type"
        print hdr > sheet
        print "run\tfile\turl\tmd5\tbytes\tdest" > man
        print "sample\trun\tinstrument\tpairs\tfastq_bytes" > info }
($1 in pick) {
    r1 = rd "/" $2 "_1.fastq.gz"; r2 = rd "/" $2 "_2.fastq.gz"
    line = $1 "," r1 "," r2 ",illumina"; if (st != "none") line = line "," st
    print line > sheet
    printf "%s\t%s_1.fastq.gz\t%s%s\t%s\t%s\t%s\n", $2, $2, pre, $6, $7, $8, r1 > man
    printf "%s\t%s_2.fastq.gz\t%s%s\t%s\t%s\t%s\n", $2, $2, pre, $9, $10, $11, r2 > man
    printf "%s\t%s\t%s\t%s\t%s\n", $1, $2, $3, $4, $5 > info
}'

n_out_samples=$(wc -l < "$chosen" | tr -d ' ')
n_out_runs=$(( $(wc -l < "$out/run_info.tsv") - 1 ))
sum=$(awk -F'\t' 'NR>1{p+=$4; b+=$5; if($4<2000000)low++} END{printf "%d\t%.1f\t%d", p, b/1e9, low}' "$out/run_info.tsv")
pairs_total=${sum%%$'\t'*}; rest=${sum#*$'\t'}; gb=${rest%%$'\t'*}; low=${rest#*$'\t'}
{
    echo "ENA table: ${accession:-$table}"
    echo "runs in the table: $total_rows"
    echo "runs passing the filters (Illumina, paired, WGS, METAGENOMIC): $n_kept"
    echo "samples among them: $n_samples_all"
    echo "samples written (--max-samples ${max_samples}, --select $select, --seed $seed): $n_out_samples"
    echo "runs written: $n_out_runs"
    echo "read pairs in the samplesheet: $pairs_total (runs under 2 million pairs: $low)"
    echo "FASTQ download size: $gb GB"
    echo "declared sample_type: $sample_type"
    echo "reads will be read from: $reads_dir"
    echo "rows dropped, by first reason:"
    if [ -s "$reasons" ]; then sort -rn "$reasons" | awk -F'\t' '{printf "  %6d  %s\n", $1, $2}'; else echo "  none"; fi
} | tee "$out/selection_log.txt"
rm -f "$kept" "$reasons" "$chosen" "$out/.ranked.txt"
echo "Wrote $out/samplesheet.csv. No reads were downloaded: fetch_reads.sh does that, after your yes."
