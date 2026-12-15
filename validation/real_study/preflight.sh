#!/usr/bin/env bash
#*******************************************************************************
# preflight.sh: look, never touch (real-study run, ISCA job 5)
#
# Checks everything the run needs that is NOT downloaded by the run itself, and
# prints what is present or missing. It only lists and reads: no downloads, no
# installs, no writes. Run it before asking for any "yes".
# Usage:  bash preflight.sh STUDY_DIR TRIAGE_SETTINGS RESISTOME_SETTINGS
#         (STUDY_DIR holds samplesheet.csv from build_samplesheet.sh)
# Environment: TRIAGE_REPO (default $HOME/seq-triage), RESISTOME_REPO (default
#         $HOME/seq-resistome), CARD_CACHE and HOST_CACHE if you moved them.
# Exit 0: nothing a run cannot do without is missing. Exit 1 otherwise.
#*******************************************************************************
set -uo pipefail
study=${1:-}; tset=${2:-}; rset=${3:-}
[ -n "$study" ] && [ -n "$tset" ] && [ -n "$rset" ] || { echo "Usage: preflight.sh STUDY_DIR TRIAGE_SETTINGS RESISTOME_SETTINGS" >&2; exit 2; }
TRIAGE_REPO=${TRIAGE_REPO:-$HOME/seq-triage}; RESISTOME_REPO=${RESISTOME_REPO:-$HOME/seq-resistome}
CARD_CACHE=${CARD_CACHE:-$HOME/.seq-resistome/card}; HOST_CACHE=${HOST_CACHE:-$HOME/.seq-resistome/hostile}
bad=0
ok()   { printf '  ok       %s\n' "$*"; }
miss() { printf '  MISSING  %s\n' "$*"; bad=1; }
note() { printf '  note     %s\n' "$*"; }

echo "== Programs"
command -v nextflow >/dev/null 2>&1 && ok "nextflow: $(nextflow -version 2>/dev/null | awk '/version/{print $3; exit}')" || note "nextflow is not on PATH here (the job activates a conda env that has it; check that env below)"
command -v conda >/dev/null 2>&1 && ok "conda on PATH" || miss "conda not on PATH"
if command -v conda >/dev/null 2>&1; then
    envs=$(conda env list 2>/dev/null)
    for e in seq-triage-dev seq-resistome-dev; do
        grep -q "^$e " <<< "$envs" && ok "conda environment $e" || miss "conda environment $e (create: conda env create -f <repo>/environment.yml; that installs packages: needs your yes)"
    done
fi

echo "== Pipelines"
for r in "$TRIAGE_REPO" "$RESISTOME_REPO"; do
    [ -f "$r/main.nf" ] && ok "$r (commit $(git -C "$r" rev-parse --short HEAD 2>/dev/null || echo unknown))" || miss "$r/main.nf"
done
[ -f "$RESISTOME_REPO/bin/write_bundle.R" ] && ok "resistome has the handoff bundle writer" || note "resistome has no bin/write_bundle.R: this checkout has no bundle step"

echo "== Study"
sheet="$study/samplesheet.csv"
if [ -f "$sheet" ]; then
    n=$(( $(wc -l < "$sheet") - 1 )); ns=$(tail -n +2 "$sheet" | cut -d, -f1 | sort -u | wc -l | tr -d ' ')
    ok "samplesheet: $n rows, $ns samples"
    absent=0; total=0
    while IFS=, read -r s f1 f2 rest; do
        total=$((total + 2)); [ -s "$f1" ] || absent=$((absent + 1)); [ -s "$f2" ] || absent=$((absent + 1))
    done < <(tail -n +2 "$sheet")
    [ "$absent" = 0 ] && ok "all $total read files exist" || miss "$absent of $total read files are not on disk yet (fetch_reads.sh, after your yes)"
else miss "$sheet (run build_samplesheet.sh)"; fi

echo "== Settings and databases"
for f in "$tset" "$rset"; do [ -f "$f" ] && ok "settings file $f" || miss "settings file $f"; done
db=$(sed -n "s/^[[:space:]]*params\.kraken2_db[[:space:]]*=[[:space:]]*['\"]\([^'\"]*\)['\"].*/\1/p" "$tset" 2>/dev/null | head -1)
if [ -z "$db" ]; then note "no params.kraken2_db in $tset: triage will not screen contamination, so it cannot call the sample type from the reads"
elif [ -f "$db/hash.k2d" ]; then ok "Kraken2 database $db ($(du -sh "$db" 2>/dev/null | cut -f1), hash.k2d present)"
else miss "Kraken2 database: no hash.k2d in $db"; fi
if grep -q "kraken2_db" "$rset" 2>/dev/null; then miss "$rset sets kraken2_db: seq-resistome does not know that parameter and stops on it; keep it only in the triage settings"; fi
ls "$CARD_CACHE" >/dev/null 2>&1 && [ -n "$(ls -A "$CARD_CACHE" 2>/dev/null)" ] && ok "CARD cache $CARD_CACHE: $(ls "$CARD_CACHE" | tr '\n' ' ')" || note "no CARD cache at $CARD_CACHE: the first resistome task would download CARD (4 MB; needs your yes)"
ls "$HOST_CACHE" >/dev/null 2>&1 && [ -n "$(ls -A "$HOST_CACHE" 2>/dev/null)" ] && ok "host index cache $HOST_CACHE ($(du -sh "$HOST_CACHE" 2>/dev/null | cut -f1))" || note "no host index at $HOST_CACHE: the first host-removal task would download hostile's human index (about 4 GB; needs your yes)"

echo "== Disk"
d=$(dirname "$study"); df -Pk "$d" 2>/dev/null | awk -v d="$d" 'NR==2{printf "  note     %.0f GB free where %s lives\n", $4/1048576, d}'
note "rule of thumb: work folders hold about 2-3 times the FASTQ size for triage plus the same again for resistome; delete them after the tables are collected"
[ "$bad" = 0 ] && echo "Preflight: nothing blocking." || echo "Preflight: something is MISSING (see above)."
exit "$bad"
