#!/usr/bin/env bash
#*******************************************************************************
# collect_outcomes.sh: gather the small result tables of a real-study run
#                      (ISCA job 5). Tables and timings only: NO READS.
#
# WHAT IT DOES  1. Makes three tables from what the run wrote:
#                  timings.tsv         per stage and process: tasks, failed,
#                                      total and longest run time, peak memory
#                                      (from each pipeline's execution_trace.txt)
#                  handoff_samples.tsv one row per sample: triage verdict, type,
#                                      platform, and whether resistome analysed
#                                      it (or why not)
#                  handoff_counts.tsv  the same, counted
#               2. Packs those with triage's and resistome's own result tables
#                  and the stage times into STUDY_DIR/real_study_results.tgz.
#               3. Refuses anything that looks like reads (FASTQ/BAM by name or
#                  by content) and any single file over 40 MB (listed, skipped).
#               The pack holds sample accessions, tool versions, and the work
#               paths in the trace: copy it to your Mac and do NOT commit it.
# Usage:  bash collect_outcomes.sh STUDY_DIR
#*******************************************************************************
set -euo pipefail
W=${1:?Usage: collect_outcomes.sh STUDY_DIR}
W=$(cd "$W" && pwd)
T="$W/triage_results"; R="$W/resistome_results"
[ -d "$T" ] || [ -d "$R" ] || { echo "Neither $T nor $R exists: nothing to collect." >&2; exit 1; }
gen="$W/collected"; mkdir -p "$gen"

# ---- timings from the Nextflow trace files ------------------------------------
printf 'stage\tprocess\ttasks\tnot_completed\ttotal_realtime_h\tlongest_realtime_min\tpeak_rss_max_gb\n' > "$gen/timings.tsv"
for stage in triage resistome; do
    d="$W/${stage}_results"; tr="$d/pipeline_info/execution_trace.txt"
    [ -f "$tr" ] || continue
    awk -F'\t' -v stage="$stage" '
    function secs(x,   n, i, p, t, v) {            # "1d 2h 3m 4.5s 120ms" -> seconds
        t = 0; n = split(x, p, " ")
        for (i = 1; i <= n; i++) {
            v = p[i] + 0
            if (p[i] ~ /ms$/) t += v / 1000; else if (p[i] ~ /d$/) t += v * 86400; else if (p[i] ~ /h$/) t += v * 3600
            else if (p[i] ~ /m$/) t += v * 60; else if (p[i] ~ /s$/) t += v
        }
        return t }
    function gb(x,   v) { v = x + 0; if (x ~ /TB/) return v * 1024; if (x ~ /GB/) return v; if (x ~ /MB/) return v / 1024; if (x ~ /KB/) return v / 1048576; if (x ~ /B/) return v / 1073741824; return 0 }
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    {
        nm = $c["name"]; sub(/ \(.*$/, "", nm); n = split(nm, seg, ":"); nm = seg[n]
        st = $c["status"]; rt = secs($c["realtime"]); m = gb($c["peak_rss"])
        cnt[nm]++; if (st != "COMPLETED" && st != "CACHED") bad[nm]++
        tot[nm] += rt; if (rt > mx[nm]) mx[nm] = rt; if (m > mem[nm]) mem[nm] = m
    }
    END { for (k in cnt) printf "%s\t%s\t%d\t%d\t%.2f\t%.1f\t%.2f\n", stage, k, cnt[k], bad[k] + 0, tot[k] / 3600, mx[k] / 60, mem[k] }' "$tr" | sort -t$'\t' -k5,5nr >> "$gen/timings.tsv"
done

# ---- the handoff, per sample ---------------------------------------------------
if [ -f "$T/triage_summary.tsv" ]; then
    left="$R/samples_left_out.tsv"
    if [ ! -f "$left" ]; then left="$gen/.no_left_out.tsv"; printf 'sample\treason\n' > "$left"; fi
    awk -F'\t' -v OFS='\t' '
    FNR == 1 { fi++ }
    fi == 1 && FNR == 1 { next }
    fi == 1 { sub(/\r$/, ""); why[$1] = $2; next }
    fi == 2 && FNR == 1 { for (i = 1; i <= NF; i++) c[$i] = i
        print "sample", "triage_verdict", "detected_type", "type_code", "detected_platform", "resistome", "reason_left_out"; next }
    fi == 2 {
        s = $c["sample"]; v = ("verdict" in c) ? $c["verdict"] : ""; ty = ("detected_type" in c) ? $c["detected_type"] : ""
        tc = ("type_code" in c) ? $c["type_code"] : ""; pl = ("detected_platform" in c) ? $c["detected_platform"] : ""
        state = (s in why) ? "left_out" : (resdir ? "analysed" : "not_run")
        print s, v, ty, tc, pl, state, (s in why) ? why[s] : "" }' resdir="$([ -d "$R" ] && echo 1 || echo "")" "$left" "$T/triage_summary.tsv" > "$gen/handoff_samples.tsv"
    awk -F'\t' -v OFS='\t' 'NR>1 { n[$2 OFS $3 OFS $6]++ } END { print "triage_verdict", "detected_type", "resistome", "samples"; for (k in n) print k, n[k] }' "$gen/handoff_samples.tsv" | { read -r h; echo "$h"; sort; } > "$gen/handoff_counts.tsv"
else
    echo "note: no $T/triage_summary.tsv, so no handoff table" >&2
fi

# ---- choose the files, refuse reads, pack ---------------------------------------
cand=()
add() { [ -f "$W/$1" ] && cand+=("$1") || true; }
for f in samplesheet.csv run_info.tsv selection_log.txt stage_times.tsv fetch_log.tsv; do add "$f"; done
for f in collected/timings.tsv collected/handoff_samples.tsv collected/handoff_counts.tsv; do add "$f"; done
for f in triage_summary.tsv triage_summary.md triage_metrics.tsv qc_values.tsv recommendations/recommendations.tsv recommendations/analyses.tsv \
         pipeline_info/software_versions.tsv pipeline_info/execution_trace.txt; do add "triage_results/$f"; done
for f in resistome_summary.md samples_left_out.tsv denominators.tsv arg_long.tsv arg_reads.tsv arg_rpm.tsv arg_rpkm.tsv arg_copies_per_16s.tsv \
         pipeline_info/software_versions.tsv pipeline_info/execution_trace.txt; do add "resistome_results/$f"; done
if [ -d "$R/bundle" ]; then
    while IFS= read -r f; do cand+=("${f#"$W"/}"); done < <(find "$R/bundle" -type f | sort)
fi

pack=(); skipped=0
looks_like_reads() { case $1 in *.fastq|*.fq|*.fastq.gz|*.fq.gz|*.bam|*.cram|*.sam|*.pod5|*.fast5|*.sra) return 0 ;; esac
    local a c; a=$(head -c 1 "$1" 2>/dev/null || true); c=$(sed -n 3p "$1" 2>/dev/null | head -c 1 || true)
    [ "$a" = "@" ] && [ "$c" = "+" ]; }
for f in "${cand[@]}"; do
    p="$W/$f"
    if looks_like_reads "$p"; then echo "REFUSED (looks like reads): $f" >&2; skipped=$((skipped + 1)); continue; fi
    sz=$(wc -c < "$p")
    if [ "$sz" -gt 41943040 ]; then echo "SKIPPED (over 40 MB): $f" >&2; skipped=$((skipped + 1)); continue; fi
    pack+=("$f")
done
[ "${#pack[@]}" -gt 0 ] || { echo "Nothing to pack." >&2; exit 1; }
tar -czf "$W/real_study_results.tgz" -C "$W" "${pack[@]}"
echo "Packed ${#pack[@]} files ($skipped skipped) into $W/real_study_results.tgz ($(du -h "$W/real_study_results.tgz" | cut -f1))."
echo "Handoff:"; [ -f "$gen/handoff_counts.tsv" ] && cat "$gen/handoff_counts.tsv" | sed 's/^/  /'
echo "Slowest steps:"; head -6 "$gen/timings.tsv" | sed 's/^/  /'
echo "Copy it to your Mac with scp or rsync; keep it out of any repository."
