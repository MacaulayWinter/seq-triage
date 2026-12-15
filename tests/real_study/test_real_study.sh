#!/usr/bin/env bash
#*******************************************************************************
# test_real_study.sh: offline tests of the real-study helper scripts
#   validation/real_study/{build_samplesheet,fetch_reads,collect_outcomes,preflight}.sh
# No network, no real reads: ENA's answer is a saved mock table, "downloads" are
# file:// copies of tiny dummy files, and results are invented tables.
# Run from the repository root:  bash tests/real_study/test_real_study.sh
#*******************************************************************************
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
S="$root/validation/real_study"; MOCK="$here/mock_ena_filereport.tsv"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
pass=0; fail=0
ok()   { pass=$((pass + 1)); }
bad()  { fail=$((fail + 1)); echo "FAIL: $*"; }
eq()   { if [ "$2" = "$3" ]; then ok; else bad "$1: got [$2], expected [$3]"; fi; }
has()  { if grep -qF -- "$3" <<< "$2"; then ok; else bad "$1: output lacks [$3]"; fi; }
fails(){ local name=$1; shift; if "$@" >"$tmp/o.txt" 2>&1; then bad "$name: should have stopped"; else ok; fi; }
md5of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }

# ---- builder -----------------------------------------------------------------
B="$tmp/b1"; bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$B" --reads-dir /reads >"$tmp/log1.txt" 2>&1
eq "B1 samplesheet" "$(cat "$B/samplesheet.csv")" "$(cat "$here/expected_samplesheet.csv")"
eq "B2 8 runs written (7 samples, one with 2 runs)" "$(( $(wc -l < "$B/run_info.tsv") - 1 ))" 8
eq "B3 manifest has 2 files per run" "$(( $(wc -l < "$B/download_manifest.tsv") - 1 ))" 16
eq "B4 paired run with a third unpaired file: only _1/_2 used" "$(grep -c 'ERR0000008' "$B/download_manifest.tsv")" 2
eq "B5 the unpaired file is not in the manifest" "$(grep -c 'ERR0000008\.fastq\.gz' "$B/download_manifest.tsv")" 0
eq "B6 md5 follows its file" "$(awk -F'\t' '$2=="ERR0000008_2.fastq.gz"{print $4}' "$B/download_manifest.tsv")" "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb2"
has "B7 url" "$(sed -n 2p "$B/download_manifest.tsv")" "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR000/ERR0000001/ERR0000001_1.fastq.gz"
log=$(cat "$B/selection_log.txt")
for r in "library_strategy is not WGS" "library_source is not METAGENOMIC" "platform is not ILLUMINA" "not paired-end" \
         "paired run without both _1 and _2 files" "no FASTQ files listed by ENA"; do has "B8 dropped: $r" "$log" "$r"; done
has "B9 counts runs in the table" "$log" "runs in the table: 14"
has "B10 low-depth runs counted" "$log" "runs under 2 million pairs: 2"
eq "B11 same sample two runs keep the sample name" "$(grep -c '^SAMEA0003,' "$B/samplesheet.csv")" 2

# reproducible subset, whole samples
b2="$tmp/b2"; b3="$tmp/b3"
bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b2" --reads-dir /reads --max-samples 3 --seed 7 >/dev/null 2>&1
bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b3" --reads-dir /reads --max-samples 3 --seed 7 >/dev/null 2>&1
eq "B12 --max-samples gives 3 samples" "$(tail -n +2 "$b2/samplesheet.csv" | cut -d, -f1 | sort -u | wc -l | tr -d ' ')" 3
eq "B13 same seed, same sheet" "$(cat "$b2/samplesheet.csv")" "$(cat "$b3/samplesheet.csv")"
# a chosen sample keeps all its runs
for s in $(tail -n +2 "$b2/samplesheet.csv" | cut -d, -f1 | sort -u); do
    full=$(grep -c "^$s," "$B/samplesheet.csv"); got=$(grep -c "^$s," "$b2/samplesheet.csv"); eq "B14 $s keeps all its runs" "$got" "$full"
done
sub=$(tail -n +2 "$b2/samplesheet.csv" | cut -d, -f1 | sort -u | while read -r s; do grep -c "^$s," "$B/samplesheet.csv" >/dev/null && echo ok; done | wc -l | tr -d ' ')
eq "B15 subset is part of the full sheet" "$sub" 3
b4="$tmp/b4"; bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b4" --max-samples 3 --seed 8 >/dev/null 2>&1
eq "B16 another seed may choose other samples but still 3" "$(tail -n +2 "$b4/samplesheet.csv" | cut -d, -f1 | sort -u | wc -l | tr -d ' ')" 3

b5="$tmp/b5"; bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b5" --min-pairs 2000000 >/dev/null 2>&1
eq "B17 --min-pairs drops the thin runs" "$(( $(wc -l < "$b5/run_info.tsv") - 1 ))" 6
eq "B18 the sample with one thin and one good run stays" "$(grep -c '^SAMEA0003,' "$b5/samplesheet.csv")" 1
b6="$tmp/b6"; bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b6" --sample-type none >/dev/null 2>&1
eq "B19 --sample-type none: no sample_type column" "$(head -1 "$b6/samplesheet.csv")" "sample,fastq_1,fastq_2,platform"
eq "B20 the sheet has no sample_type value" "$(sed -n 2p "$b6/samplesheet.csv" | awk -F, '{print NF}')" 4
# CRLF line endings from a saved file
sed 's/$/\r/' "$MOCK" > "$tmp/crlf.tsv"; b7="$tmp/b7"
bash "$S/build_samplesheet.sh" --ena-table "$tmp/crlf.tsv" --out "$b7" --reads-dir /reads >/dev/null 2>&1
eq "B21 CRLF table gives the same sheet" "$(cat "$b7/samplesheet.csv")" "$(cat "$here/expected_samplesheet.csv")"

b8="$tmp/b8"; bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$b8" --reads-dir /reads --min-pairs 1000000 --select first --max-samples 3 >/dev/null 2>&1
eq "B29 --select first: lowest run accessions" "$(tail -n +2 "$b8/samplesheet.csv" | cut -d, -f1 | sort -u | tr '\n' ' ')" "SAMEA0001 SAMEA0002 SAMEA0003 "
eq "B30 SAMEA0003 keeps both runs (1.5 M pairs passes 1 M)" "$(grep -c '^SAMEA0003,' "$b8/samplesheet.csv")" 2
fails "B31 bad --select" bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$tmp/x" --select random

# stops
fails "B22 bad accession" bash "$S/build_samplesheet.sh" --accession 'PRJEB1; rm -rf x' --out "$tmp/x"
has "B22b names the problem" "$(cat "$tmp/o.txt")" "not a project or study accession"
fails "B23 no --out" bash "$S/build_samplesheet.sh" --ena-table "$MOCK"
fails "B24 both sources" bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --accession PRJEB1 --out "$tmp/x"
fails "B25 non-numeric --max-samples" bash "$S/build_samplesheet.sh" --ena-table "$MOCK" --out "$tmp/x" --max-samples many
head -1 "$MOCK" | cut -f1-3 > "$tmp/thin.tsv"; sed -n 2p "$MOCK" | cut -f1-3 >> "$tmp/thin.tsv"
fails "B26 table missing needed columns" bash "$S/build_samplesheet.sh" --ena-table "$tmp/thin.tsv" --out "$tmp/x"
has "B26b names the column" "$(cat "$tmp/o.txt")" "missing column"
head -1 "$MOCK" > "$tmp/nodata.tsv"
fails "B27 no runs" bash "$S/build_samplesheet.sh" --ena-table "$tmp/nodata.tsv" --out "$tmp/x"
# a table where nothing passes
awk -F'\t' 'NR==1 || $0 ~ /AMPLICON/' "$MOCK" > "$tmp/amp.tsv"
fails "B28 nothing passes the filters" bash "$S/build_samplesheet.sh" --ena-table "$tmp/amp.tsv" --out "$tmp/x"
has "B28b says why" "$(cat "$tmp/o.txt")" "library_strategy is not WGS"

# ---- fetch_reads ---------------------------------------------------------------
F="$tmp/f"; mkdir -p "$F/src" "$F/dst"
for r in R1 R2; do for m in 1 2; do printf 'dummy %s %s\n' "$r" "$m" | gzip -n > "$F/src/${r}_$m.fastq.gz"; done; done
man="$F/download_manifest.tsv"; printf 'run\tfile\turl\tmd5\tbytes\tdest\n' > "$man"
for r in R1 R2; do for m in 1 2; do f="$F/src/${r}_$m.fastq.gz"
    printf '%s\t%s_%s.fastq.gz\tfile://%s\t%s\t%s\t%s\n' "$r" "$r" "$m" "$f" "$(md5of "$f")" "$(wc -c < "$f" | tr -d ' ')" "$F/dst/${r}_$m.fastq.gz" >> "$man"; done; done
out=$(bash "$S/fetch_reads.sh" "$man" --dry-run 2>&1)
has "F1 dry run counts files" "$out" "4 files"
eq "F2 dry run downloads nothing" "$(ls "$F/dst" | wc -l | tr -d ' ')" 0
out=$(bash "$S/fetch_reads.sh" "$man" --jobs 2 2>&1); rc=$?
eq "F3 download exit 0" "$rc" 0; has "F3b" "$out" "downloaded: 4"
eq "F4 four files in place" "$(ls "$F/dst" | wc -l | tr -d ' ')" 4
eq "F5 no .part left" "$(ls "$F/dst" | grep -c part)" 0
out=$(bash "$S/fetch_reads.sh" "$man" 2>&1); has "F6 second run fetches nothing" "$out" "already present: 4"
# wrong md5 -> deleted and reported
rm "$F/dst/R1_1.fastq.gz"; awk -F'\t' -v OFS='\t' '$1=="R1"{$4="deadbeefdeadbeefdeadbeefdeadbeef"} {print}' "$man" > "$F/bad.tsv"
out=$(bash "$S/fetch_reads.sh" "$F/bad.tsv" 2>&1); rc=$?
eq "F7 wrong md5 exits 1" "$rc" 1; has "F7b says md5" "$out" "md5"
eq "F8 the bad file is not kept" "$([ -e "$F/dst/R1_1.fastq.gz" ] && echo kept || echo gone)" gone
# a damaged (present but wrong) file is replaced
bash "$S/fetch_reads.sh" "$man" >/dev/null 2>&1
printf 'junk' > "$F/dst/R2_1.fastq.gz"
out=$(bash "$S/fetch_reads.sh" "$man" 2>&1); has "F9 a wrong file already on disk is fetched again" "$out" "downloaded: 1"
eq "F10 and is right now" "$(md5of "$F/dst/R2_1.fastq.gz")" "$(md5of "$F/src/R2_1.fastq.gz")"
fails "F11 missing url" bash "$S/fetch_reads.sh" "$tmp/nope.tsv"
fails "F12 too many jobs" bash "$S/fetch_reads.sh" "$man" --jobs 9

# ---- collect_outcomes ----------------------------------------------------------
C="$tmp/study"; mkdir -p "$C/triage_results/pipeline_info" "$C/triage_results/recommendations" "$C/resistome_results/pipeline_info" "$C/resistome_results/bundle/layers"
cp "$B/samplesheet.csv" "$B/run_info.tsv" "$B/selection_log.txt" "$C/"
printf 'stage\tstart\tend\tseconds\texit_code\tcommit\ntriage\ta\tb\t100\t0\tabc\n' > "$C/stage_times.tsv"
printf 'sample\tverdict\tdetected_type\ttype_code\tdetected_platform\nS1\tPASS\tmetagenome\t\tillumina\nS2\tFAIL\tuncertain\t\tillumina\nS3\tWARN\tisolate\t\tillumina\nS4\tPASS\tmetagenome\t\tillumina\n' > "$C/triage_results/triage_summary.tsv"
printf 'sample\treason\nS2\tseq-triage verdict FAIL: few reads\nS3\tseq-triage found this is not a metagenome\n' > "$C/resistome_results/samples_left_out.tsv"
printf 'sample\treads\nS1\t5\n' > "$C/resistome_results/denominators.tsv"
printf 'x\n' > "$C/resistome_results/bundle/manifest.yaml"; printf 'sample\tfeature\tvalue\n' > "$C/resistome_results/bundle/layers/counts.tsv"
printf '@r1\nACGT\n+\nIIII\n' > "$C/resistome_results/bundle/layers/decoy.txt"
trace="task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%%cpu\tpeak_rss\tpeak_vmem\trchar\twchar"
{ printf "$trace\n"
  printf '1\tab\t1\tSEQ_TRIAGE:KRAKEN2 (S1)\tCOMPLETED\t0\t-\t10m\t8m 30s\t100%%\t8.5 GB\t9 GB\t1\t1\n'
  printf '2\tab\t2\tSEQ_TRIAGE:KRAKEN2 (S2)\tCOMPLETED\t0\t-\t20m\t1h 1m\t100%%\t9 GB\t9 GB\t1\t1\n'
  printf '3\tab\t3\tSEQ_TRIAGE:FASTP (S1)\tFAILED\t1\t-\t1m\t30s\t100%%\t512 MB\t1 GB\t1\t1\n'; } > "$C/triage_results/pipeline_info/execution_trace.txt"
{ printf "$trace\n"; printf '1\tab\t1\tSEQ_RESISTOME:DIAMOND (S1)\tCOMPLETED\t0\t-\t1h\t30m\t300%%\t3.5 GB\t5 GB\t1\t1\n'; } > "$C/resistome_results/pipeline_info/execution_trace.txt"
out=$(bash "$S/collect_outcomes.sh" "$C" 2>&1); rc=$?
eq "C1 collector exit 0" "$rc" 0
has "C2 refuses reads-like file" "$out" "REFUSED (looks like reads): resistome_results/bundle/layers/decoy.txt"
list=$(tar -tzf "$C/real_study_results.tgz")
has "C3 pack has summary" "$list" "triage_results/triage_summary.tsv"; has "C3b pack has bundle table" "$list" "resistome_results/bundle/layers/counts.tsv"
eq "C4 decoy not packed" "$(grep -c decoy <<< "$list")" 0
tm="$C/collected/timings.tsv"
eq "C5 KRAKEN2 tasks" "$(awk -F'\t' '$1=="triage"&&$2=="KRAKEN2"{print $3}' "$tm")" 2
eq "C6 KRAKEN2 total hours (8.5 min + 61 min = 1.16 h)" "$(awk -F'\t' '$2=="KRAKEN2"{print $5}' "$tm")" 1.16
eq "C7 KRAKEN2 longest minutes" "$(awk -F'\t' '$2=="KRAKEN2"{print $6}' "$tm")" 61.0
eq "C8 peak memory max" "$(awk -F'\t' '$2=="KRAKEN2"{print $7}' "$tm")" 9.00
eq "C9 MB converted to GB, failed task counted" "$(awk -F'\t' '$2=="FASTP"{print $4"/"$7}' "$tm")" "1/0.50"
eq "C10 resistome stage listed" "$(awk -F'\t' '$1=="resistome"{print $2}' "$tm")" DIAMOND
hs="$C/collected/handoff_samples.tsv"
eq "C11 S1 analysed" "$(awk -F'\t' '$1=="S1"{print $6}' "$hs")" analysed
eq "C12 S2 left out with its reason" "$(awk -F'\t' '$1=="S2"{print $6"|"$7}' "$hs")" "left_out|seq-triage verdict FAIL: few reads"
eq "C13 counts: 2 analysed" "$(awk -F'\t' '$2=="metagenome"&&$3=="analysed"{print $4}' "$C/collected/handoff_counts.tsv")" 2
# triage only: resistome not run
C2="$tmp/study2"; mkdir -p "$C2/triage_results"; cp "$C/triage_results/triage_summary.tsv" "$C2/triage_results/"
bash "$S/collect_outcomes.sh" "$C2" >/dev/null 2>&1
eq "C14 triage-only run: samples marked not_run" "$(awk -F'\t' '$1=="S1"{print $6}' "$C2/collected/handoff_samples.tsv")" not_run
fails "C15 nothing to collect" bash "$S/collect_outcomes.sh" "$tmp/empty"

# ---- preflight (only on a folder we build; never real data) -----------------------
P="$tmp/pre"; mkdir -p "$P"; cp "$B/samplesheet.csv" "$P/"
fakehome="$tmp/home"; mkdir -p "$fakehome"
printf "process.queue = 'q'\n" > "$P/r.config"; printf "params.kraken2_db = '%s/nodb'\n" "$tmp" > "$P/t.config"
out=$(HOME="$fakehome" TRIAGE_REPO="$tmp/none1" RESISTOME_REPO="$tmp/none2" bash "$S/preflight.sh" "$P" "$P/t.config" "$P/r.config" 2>&1); rc=$?
eq "P1 preflight exit 1 when things are missing" "$rc" 1
has "P2 reads missing" "$out" "read files are not on disk yet"
has "P3 database missing" "$out" "no hash.k2d"
has "P4 does not create a CARD cache" "$out" "no CARD cache"
eq "P5 creates nothing" "$(ls -A "$fakehome" | wc -l | tr -d ' ')" 0
printf "params.kraken2_db = 'x'\n" >> "$P/r.config"
out=$(HOME="$fakehome" TRIAGE_REPO="$tmp/none1" RESISTOME_REPO="$tmp/none2" bash "$S/preflight.sh" "$P" "$P/t.config" "$P/r.config" 2>&1)
has "P6 warns when resistome settings carry kraken2_db" "$out" "does not know that parameter"

echo "real_study tests: $pass passed, $fail failed"
[ "$fail" = 0 ]
