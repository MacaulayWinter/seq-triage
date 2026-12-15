#!/usr/bin/env bash
#*******************************************************************************
# fetch_reads.sh: download the reads listed in download_manifest.tsv
#                 (real-study run, ISCA job 5)
#
# THIS DOWNLOADS READS: run it only after the user has said yes to the sizes
# printed by --dry-run. It writes nothing but the FASTQ files (inside the
# manifest's dest folders) and a fetch_log.tsv next to the manifest.
#
# WHAT IT DOES  For every row: skip if the file is already there with the right
#               md5; otherwise download to <dest>.part (resumes an interrupted
#               download), check the md5 ENA gave, then rename. A file whose md5
#               is wrong is deleted and reported. Safe to run again: it only
#               fetches what is missing. Exit 1 if any file failed.
# Usage:  bash fetch_reads.sh download_manifest.tsv [--dry-run] [--jobs N]
#   --dry-run  print how many files and how many GB, and what is already there;
#              downloads nothing
#   --jobs N   parallel downloads (default 2; ENA asks for politeness, max 4)
#*******************************************************************************
set -uo pipefail

manifest=${1:-}; shift || true
dry=0; jobs=2
while [ $# -gt 0 ]; do
    case $1 in
        --dry-run) dry=1; shift ;;
        --jobs)    jobs=${2:?}; shift 2 ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
done
[ -f "$manifest" ] || { echo "Usage: fetch_reads.sh download_manifest.tsv [--dry-run] [--jobs N]" >&2; exit 2; }
case $jobs in ''|*[!0-9]*|0) echo "--jobs must be 1-4" >&2; exit 2 ;; esac
[ "$jobs" -le 4 ] || { echo "--jobs: at most 4, to stay polite to ENA" >&2; exit 2; }

md5of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
log="$(cd "$(dirname "$manifest")" && pwd)/fetch_log.tsv"

fetch_one() {   # run file url md5 bytes dest   -> prints "file<TAB>result<TAB>detail"
    local run=$1 file=$2 url=$3 md5=$4 bytes=$5 dest=$6
    if [ -f "$dest" ] && [ "$(md5of "$dest")" = "$md5" ]; then printf '%s\tpresent\t%s\n' "$file" "$bytes"; return 0; fi
    mkdir -p "$(dirname "$dest")"
    if ! curl -sS --fail --location --retry 5 --retry-delay 20 --retry-connrefused -C - -o "$dest.part" "$url" 2>"$dest.err"; then
        printf '%s\tFAILED\tdownload: %s\n' "$file" "$(tr '\n' ' ' < "$dest.err")"; rm -f "$dest.err"; return 1
    fi
    rm -f "$dest.err"
    local got; got=$(md5of "$dest.part")
    if [ "$got" != "$md5" ]; then
        rm -f "$dest.part"; printf '%s\tFAILED\tmd5 %s, ENA says %s (file deleted)\n' "$file" "$got" "$md5"; return 1
    fi
    mv "$dest.part" "$dest"; printf '%s\tdownloaded\t%s\n' "$file" "$bytes"
}
export -f fetch_one md5of

if [ "$dry" = 1 ]; then
    awk -F'\t' 'NR>1{n++; b+=$5; if (system("test -f \"" $6 "\"") == 0) have++} END{printf "%d files, %.1f GB in total; %d already on disk (md5 not checked in a dry run)\n", n, b/1e9, have}' "$manifest"
    echo "Nothing downloaded (--dry-run)."
    exit 0
fi

printf 'file\tresult\tdetail\n' > "$log"
fetch_line() { local run file url md5 bytes dest; IFS=$'\t' read -r run file url md5 bytes dest <<< "$1"; fetch_one "$run" "$file" "$url" "$md5" "$bytes" "$dest"; }
export -f fetch_line
tail -n +2 "$manifest" | tr '\n' '\0' | xargs -0 -n1 -P "$jobs" bash -c 'fetch_line "$1"' _ >> "$log"
fail=$(awk -F'\t' 'NR>1 && $2=="FAILED"' "$log" | wc -l | tr -d ' ')
echo "downloaded: $(awk -F'\t' '$2=="downloaded"' "$log" | wc -l | tr -d ' '), already present: $(awk -F'\t' '$2=="present"' "$log" | wc -l | tr -d ' '), failed: $fail   (see $log)"
[ "$fail" = 0 ] || { awk -F'\t' '$2=="FAILED"' "$log" >&2; echo "Run the same command again to retry the failed files." >&2; exit 1; }
