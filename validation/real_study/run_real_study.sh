#!/usr/bin/env bash
#SBATCH --job-name=real-study
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=real-study_%j.log
#*******************************************************************************
# run_real_study.sh: the Nextflow head job for ISCA job 5 (conda + SLURM)
#
# Runs seq-triage on the samplesheet, then seq-resistome on the same samplesheet
# with --triage_results, so resistome analyses exactly the samples triage passed.
# This job only conducts: Nextflow submits every pipeline step as its own SLURM
# job, so 2 CPUs and 8 GB are enough here.
#
# Needs the reads already on disk (fetch_reads.sh) and the settings files.
# Settings are SEPARATE for the two pipelines because each stops on parameters
# it does not know (the Kraken2 database path belongs to triage only).
#
# Usage (settings and study folder as environment variables; --export=ALL):
#   STUDY_DIR=$HOME/real_study_PRJEB45516 \
#   TRIAGE_SETTINGS=$HOME/seq-triage/validation/layer_D/settings.config \
#   RESISTOME_SETTINGS=$HOME/real_study_PRJEB45516/settings_resistome.config \
#   sbatchm --export=ALL validation/real_study/run_real_study.sh
# Optional: STAGE=triage | resistome | both (default both): run triage alone, look
#   at it, and run resistome later; TRIAGE_ARGS / RESISTOME_ARGS: extra pipeline
#   options (e.g. RESISTOME_ARGS="--count_mode dna" for job C);
#   TRIAGE_REPO, RESISTOME_REPO (default $HOME/seq-triage, $HOME/seq-resistome).
# Safe to submit again: both stages use -resume.
#*******************************************************************************
set -euo pipefail

: "${STUDY_DIR:?set STUDY_DIR to the folder with samplesheet.csv}"
: "${TRIAGE_SETTINGS:?set TRIAGE_SETTINGS}"
: "${RESISTOME_SETTINGS:?set RESISTOME_SETTINGS}"
STAGE=${STAGE:-both}
TRIAGE_REPO=${TRIAGE_REPO:-$HOME/seq-triage}; RESISTOME_REPO=${RESISTOME_REPO:-$HOME/seq-resistome}
W=$(cd "$STUDY_DIR" && pwd); SHEET="$W/samplesheet.csv"
for f in "$SHEET" "$TRIAGE_SETTINGS" "$RESISTOME_SETTINGS" "$TRIAGE_REPO/main.nf" "$RESISTOME_REPO/main.nf"; do
    [ -f "$f" ] || { echo "ERROR: missing $f" >&2; exit 1; }
done
case $STAGE in triage|resistome|both) ;; *) echo "ERROR: STAGE must be triage, resistome or both" >&2; exit 1 ;; esac
TRIAGE_SETTINGS=$(realpath "$TRIAGE_SETTINGS"); RESISTOME_SETTINGS=$(realpath "$RESISTOME_SETTINGS")

eval "$(conda shell.bash hook)"
envs=$(conda env list)
times="$W/stage_times.tsv"; [ -f "$times" ] || printf 'stage\tstart\tend\tseconds\texit_code\tcommit\n' > "$times"

stage() {   # stage name, repo, env, settings, cache var, extra args, outdir, extra Nextflow options
    local name=$1 repo=$2 env=$3 settings=$4 args=$5 outdir=$6 extra=${7:-}
    grep -q "^$env " <<< "$envs" || { echo "ERROR: conda environment $env not found. Create it once (needs your yes): conda env create -f $repo/environment.yml" >&2; return 1; }
    conda activate "$env"
    export NXF_CONDA_CACHEDIR=${NXF_CONDA_CACHEDIR_BASE:-$HOME/.nxf-conda}/$name
    mkdir -p "$NXF_CONDA_CACHEDIR" "$W/${name}_run"
    echo "== $name | commit $(git -C "$repo" rev-parse --short HEAD) | $(date '+%F %T')"
    local t0=$SECONDS s0; s0=$(date '+%F %T'); local rc=0
    # shellcheck disable=SC2086
    ( cd "$W/${name}_run" && nextflow run "$repo/main.nf" -profile conda,slurm -c "$settings" \
        --input "$SHEET" --outdir "$outdir" -w "$W/${name}_work" -resume $extra $args ) || rc=$?
    printf '%s\t%s\t%s\t%d\t%d\t%s\n' "$name" "$s0" "$(date '+%F %T')" $((SECONDS - t0)) "$rc" "$(git -C "$repo" rev-parse --short HEAD)" >> "$times"
    conda deactivate
    return "$rc"
}

if [ "$STAGE" = triage ] || [ "$STAGE" = both ]; then
    stage triage "$TRIAGE_REPO" seq-triage-dev "$TRIAGE_SETTINGS" "${TRIAGE_ARGS:-}" "$W/triage_results"
fi
if [ "$STAGE" = resistome ] || [ "$STAGE" = both ]; then
    [ -f "$W/triage_results/triage_summary.tsv" ] || { echo "ERROR: no $W/triage_results/triage_summary.tsv: run the triage stage first" >&2; exit 1; }
    stage resistome "$RESISTOME_REPO" seq-resistome-dev "$RESISTOME_SETTINGS" "${RESISTOME_ARGS:-}" "$W/resistome_results" "--triage_results $W/triage_results"
fi
echo "Done $(date '+%F %T'). Next: bash validation/real_study/collect_outcomes.sh $W"
