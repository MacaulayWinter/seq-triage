# Real-study run: seq-triage, then seq-resistome through its handoff (ISCA job 5)

**What this is for.** Everything so far was timed on copies of tiny files. This run puts one real
public shotgun-metagenome study (40-100 samples, real depth) through seq-triage on ISCA, then
through seq-resistome with `--triage_results`, to see whether the handoff holds up on real
verdicts, many samples and real depth. It is a robustness and speed check only. It says nothing
about whether the numbers are right, and it cannot count toward a version tag.

**Nothing here has been run on ISCA, and no reads have been downloaded.** The scripts are tested
offline (`bash tests/real_study/test_real_study.sh`: ENA's answer is a saved mock table, downloads
are `file://` copies of dummy files, results are invented tables). The one thing not tested is
the Nextflow head job itself (`run_real_study.sh`), because it needs the real pipelines, the
conda environments and SLURM: its first real run is the test.

The scripts, in the order you use them:

| Script | What it does | Touches the network? |
|---|---|---|
| `CANDIDATES.md` | Ranked list of studies; choose one | no |
| `build_samplesheet.sh` | ENA project accession -> `samplesheet.csv`, `download_manifest.tsv`, `run_info.tsv`, `selection_log.txt` | **one small request to ENA** for the run table (kilobytes, no reads); `--ena-table` works offline |
| `fetch_reads.sh` | downloads the FASTQ files in the manifest, checks every md5, resumes, skips what is there; `--dry-run` only counts | **downloads reads (tens of GB)** |
| `preflight.sh` | lists what is present and missing (envs, repos, Kraken2 database, CARD and host caches, reads, disk) | no; reads and lists only |
| `run_real_study.sh` | the Nextflow head job: triage, then resistome with `--triage_results`; `STAGE=` runs one half | the pipelines' own fetches (see the yes list) |
| `collect_outcomes.sh` | packs only small tables and timings into `real_study_results.tgz`; refuses anything that looks like reads | no |
| `settings_resistome.example.config` | placeholders for queue, account and task sizes | no |

## Steps that need your yes

Nothing below is done for you. Each of these is marked **YES** in the commands.

1. **YES: the ENA table request** (step 1). Or build the sheet on your Mac and copy it over, then it is not needed on ISCA.
2. **YES: downloading the reads** (step 4). Say yes only after `--dry-run` has told you the size and you have checked the free space.
3. **YES: any conda environment that is missing** (`seq-triage-dev`, `seq-resistome-dev`). `preflight.sh` tells you; the job stops with the exact command rather than creating one itself.
4. **YES: a missing Kraken2 database.** Triage needs one to call the sample type from the reads. If it is not there, the run still works but cannot call type (and resistome then leaves metagenomes out unless declared; the sheet declares `sample_type = metagenome`).
5. **YES: CARD and the human host index.** CARD (4 MB) is fetched into `~/.seq-resistome/card` on first use; the host index (about 4 GB) into `~/.seq-resistome/hostile`. Job 1b suggests CARD is already cached; `preflight.sh` shows whether the host index is. Their first fetch happens inside a SLURM task on a compute node.

## The commands

`$HOME` paths; replace `PRJEB44119` and the sample count with your choice. Run the checks in a
shell where `sbatchm` works (the one you used for the earlier jobs).

```bash
# 0. Variables used below
export STUDY=PRJEB44119
export SD=$HOME/real_study_$STUDY
export TRIAGE_REPO=$HOME/seq-triage RESISTOME_REPO=$HOME/seq-resistome
export RS=$TRIAGE_REPO/validation/real_study       # these scripts (copy the folder over if your checkout is older)
mkdir -p $SD
```

**1. YES (one small table from ENA). Build the sheet, no reads.**
```bash
bash $RS/build_samplesheet.sh --accession $STUDY --out $SD --reads-dir $SD/reads --min-pairs 1000000 --select first --max-samples 60
cat $SD/selection_log.txt
```
The selection rule, fixed before the run: samples in order of their lowest run accession, after dropping runs under 1 million read pairs, first 60. (For PRJEB44119 on 2026-12-15 that is ERR5664927 to ERR5664986, 60 runs, about 47 GB; the one sample with two runs is not among them.)

Read `selection_log.txt`: runs kept, runs dropped and why, read pairs, **FASTQ size in GB**.
`--sample-type none` leaves the type undeclared so the reads alone must decide (a harder test;
the default declares `metagenome`, as a user who knows their study would). `--min-pairs 1000000`
drops thin samples if you do not want left-outs from depth.

**2. Settings files (placeholders only; no names in the repository).**
```bash
# triage: your layer D settings (queue, account, params.kraken2_db). Copy or point to it:
export TS=$TRIAGE_REPO/validation/layer_D/settings.config
# resistome: its own file (it stops on parameters it does not know, so no kraken2_db here)
cp $RS/settings_resistome.example.config $SD/settings_resistome.config
# edit process.queue and process.clusterOptions in $SD/settings_resistome.config
export RSET=$SD/settings_resistome.config
```

**3. Look, touch nothing.**
```bash
bash $RS/preflight.sh $SD $TS $RSET
```
Missing items are listed (reads not yet on disk is expected at this point). Fix the others first:
a missing environment, Kraken2 database or settings file is a **YES** item above.

**4. YES (downloads reads). Count first, then fetch as a batch job.**
```bash
bash $RS/fetch_reads.sh $SD/download_manifest.tsv --dry-run
df -h $SD            # is there room? the work folders need several times the FASTQ size on top (an estimate, not measured)
sbatchm --time=1-00:00:00 --cpus-per-task=1 --mem=2G --job-name=fetch-reads --output=$SD/fetch_%j.log --wrap "bash $RS/fetch_reads.sh $SD/download_manifest.tsv --jobs 3"
```
It checks every file's md5 against ENA's and can be submitted again: it fetches only what is
missing or wrong. When it ends: `cat $SD/fetch_log.tsv | cut -f2 | sort | uniq -c` should be all
`downloaded` or `present`. Run `preflight.sh` again; "all read files exist" should now be ok.

**5. Triage first (the head job only conducts; Nextflow submits each step as its own SLURM job).**
```bash
cd $SD && STUDY_DIR=$SD TRIAGE_SETTINGS=$TS RESISTOME_SETTINGS=$RSET STAGE=triage \
  sbatchm --export=ALL --time=1-00:00:00 --job-name=rs-triage $RS/run_real_study.sh
```
When it ends, look before going on: `column -t -s$'\t' $SD/triage_results/triage_summary.tsv | cut -c1-150 | head -80`
(verdicts, detected type and platform), and `$SD/triage_results/triage_summary.md`.
A first submit that stops early is cheap to fix and re-submit: both stages use `-resume`.

**6. Resistome with the handoff.**
```bash
cd $SD && STUDY_DIR=$SD TRIAGE_SETTINGS=$TS RESISTOME_SETTINGS=$RSET STAGE=resistome \
  sbatchm --export=ALL --time=3-00:00:00 --job-name=rs-resistome $RS/run_real_study.sh
```
(`STAGE=both` does steps 5 and 6 in one submit.) Resistome analyses only samples triage passed
that are short-read metagenomes; the others appear in `resistome_results/samples_left_out.tsv`
with the reason. Do not feed the resulting bundle to the longitudinal engine unless that engine
commit handles a blank 16S value (the job list's T8 note).

**7. Collect the small tables and timings.**
```bash
bash $RS/collect_outcomes.sh $SD
```
This writes `$SD/real_study_results.tgz` (tables only; it prints what it refused or skipped) and
three summary tables in `$SD/collected/`: `timings.tsv` (per process: tasks, failures, total and
longest time, peak memory), `handoff_samples.tsv` (per sample: triage verdict and type, analysed
or left out and why) and `handoff_counts.tsv`. Copy the tgz to your Mac; **do not commit it**
(it holds your work paths).

**8. Clean up (YES: it deletes).** When the tables are safe on your Mac:
`rm -rf $SD/triage_work $SD/resistome_work $SD/reads`. Human reads are personal data: do not leave copies.

## What to look for (so the run is judged on something)

- No crash, and no sample silently missing: `handoff_samples.tsv` has every sample, each either
  analysed or left out with a reason; the number in `denominators.tsv` matches.
- Left-outs match triage's own verdict text, not a resistome guess.
- Time and memory per step against the extrapolations (16S count about 145 s and DIAMOND about
  115 s per million pairs on a Mac; 3.5 GB peak at test scale): `timings.tsv`.
- Any task with `not_completed` above 0: read its `.command.log` in the work folder before
  deleting it.

## Known limits of this preparation

- `run_real_study.sh` has never run: expect a small fix on the first submit.
- Resistome's settings file sets only queue, account and larger memory and time for the medium
  steps; the task sizes are guesses (planning figure 16 GB) until a real run shows the peaks.
- Short reads, one study, no planted truth. Nothing here tests long reads, isolates or DNA mode (job C).
- The builder keeps Illumina paired WGS metagenome runs only; a study with other layouts needs
  another builder. Samples with several runs become one sample with several rows (lanes).
