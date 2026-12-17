# Changelog

All notable changes to seq-triage. Versions follow
[semantic versioning](https://semver.org/); each entry names the decisions
(`D` numbers) recorded in [CLAUDE.md](CLAUDE.md).

## v0.3.0dev (unreleased)

### Removed

- Analysis of human data: the suite is for microbial applications only for now
  (register W94). A declared human sample (`target_taxid` 9606, 9605, 63221 or
  741158) gets "no suitable analysis set up: this suite covers microbial data
  only", sample type `uncertain` and `type_code = human_not_covered`. The
  nf-core/sarek rule, its samplesheet writer and the germline and somatic
  variant-calling menu rows are gone, and a declared human RNA sample is no
  longer sent to nf-core/rnaseq. Nothing is refused because of what the reads
  contain (17 Dec: an earlier version refused samples Kraken2 found mostly
  human; that, `too_few_to_exclude_human` and the 50% classification limit were
  removed). A mostly human sample with no declared target stays UNCERTAIN
  (`HOST_DOMINANT`), with new text: it may be a human sample, a microbial sample
  with many human reads, or an organism the database does not hold. A declared
  metagenome or marker-gene library that is mostly human is kept, at most
  `possible`, and told to remove the human reads first (`HOST_RICH`).
  `host_fraction` is shown but never judged for a declared `marker_gene` sample,
  as for metagenomes (a 16S sample with 41% human reads used to FAIL on it). The
  README states the intended use, and the report carries one line saying so.
  Triage cannot reliably recognise human samples.

### Added

- Declared library protocols (W86, D102): `library` takes `shotgun`,
  `marker_gene`, `viral_amplicon`, `single_cell_rna`, `bisulfite`, 14 values
  with no analysis set up (`atac`, `exome`, `other`, ...), all listed in
  `assets/library_types.tsv`. A value with no analysis answers "no suitable
  analysis set up"; a declaration the reads contradict gets no suggestion
  (`LIBRARY_CONTRADICTS`, at most WARN; this includes `marker_gene`, `viral_amplicon`, `single_cell_rna` or `bisulfite` clashing with a barcode or bisulfite flag seen in the reads; kinds with no analysis are not checked this way); blank `library` (and blank `molecule`
  where it matters) shows nothing `ready`, except bisulfite seen in the reads;
  a bacterial genome is assumed only when a screen result shows bacteria, and
  never above 20 Mb; reads written with U are taken as RNA. New `--library` and
  `--molecule` fill blank rows only, with no default. Every declared library
  except `shotgun` gets sample type `uncertain` and `type_code =
  library_not_shotgun`, so seq-resistome leaves it out. **The test profile
  declares no library, so its analysis menu now shows no `ready`.** Verdicts and
  QC limits are unchanged; an old-versus-new report test shows blank-library,
  shotgun and bisulfite samples get an identical report.
- `triage_summary.tsv` column `type_code`: `screen_off_not_amplicon` when no
  contamination screen ran and the reads rule out an amplicon library, so a
  downstream pipeline can act on it without reading free text. Verdicts, sample
  types and confidences are unchanged.
- Control samples (D97): a column-guide role `sample_control` marks extraction
  and PCR blanks and mock communities, from a closed list (`sample`,
  `negative_extraction`, `negative_pcr`, `negative_other`, `positive_mock`,
  `positive_other`). Controls are counted by kind and left out of the design;
  an unknown or empty value stops the run; a run without controls is warned
  about.
- Known human pathogens (D96): each species unit at 1% or more in the
  contamination screen is checked against Bartlett et al. 2022's list of
  bacterial human pathogens (from the authors' GitHub, resolved to NCBI
  taxids, cached in `--pathogen_cache`); `pathogens/pathogen_flags.tsv` and a
  report section, information only, with a caveat on close relatives of the
  main organism. Off with `--skip_pathogen_flags`; offline it uses the cached
  copy or says "not checked".
- Study metadata and the column guide (D95): any number of extra samplesheet
  columns (or a `--metadata` table) are carried to `metadata/study_metadata.tsv`
  and checked against a user-written column guide (`--column_guide`; template
  and an invented worked example in `assets/`). Nothing about a column is
  guessed; anything that looks like a typo stops the run, naming it.
- Samplesheet column `library` (D93): declare `bisulfite` (or WGBS, RRBS,
  PBAT, EM-seq) for a methylation library. It is treated as one even when the
  reads show no conversion, which validation found in about 1 in 6 ENA
  bisulfite runs; the report says when that happens.
- Comparative genomics across the batch (D89): `recommendations/pathogensurveillance/`
  is one nf-core/pathogensurveillance 1.1.0 samplesheet of every isolate ready
  for assembly (Element, several-file and non-gzipped samples left out, each
  named); the analysis menu's comparative-genomics row points to it, and a
  single isolate is "possible" (placed among public reference genomes).
- One genome or many, from the reads alone (D86): detection measures k-mer
  recurrence and per-read GC spread (new information metrics
  `kmer_repeat_share` and `gc_spread`). A short-read metagenome call is high
  confidence only when both say "many genomes" and at least 5 Mb was
  examined; on held-out data this removed 3 of 4 wrong high calls without
  losing a correct one.

### Changed

- Unknown samplesheet columns no longer stop the run (they are study
  metadata); a column name close to a pipeline column still does (D95, D19).
- Fixed (D94): `validation/fetch_panel.sh` now fetches runs by role (panel,
  then backup) instead of file order, so a panel with other rows (screened
  out) fetches the right runs. Earlier panels fetch the same runs as before.
- Fixed (D92): platform detection hung (hours, then a time-limit kill) on a
  FASTQ of chromosome-length records, such as an assembly uploaded as reads.
  Records are now read at most 1 Mb long and probing stops at 100 Mb.
- Fixed (D91): the HPC validation scripts could decide an existing conda
  environment was missing (a broken pipe under `pipefail`) and stop at start.
- Fixed (D90): no-signal poly-G reads (70% G, little C) were flagged as a
  bisulfite library. The flag now also needs the converted base (T, or A on
  the other strand) to be the commonest.
- Fixed (D89): a sample given as uncompressed, .bz2, .xz or .zst FASTQ was
  recommended a pipeline whose samplesheet schema rejects those files; it now
  gets the reason (compress first) instead.
- CI lint fails on any pipeline lint warning or failure, but no longer on a
  newer nf-core release of a module, which is taken as its own reviewed
  change (D86). FastQC module updated (whitespace only).
- NanoPlot 1.47.0 -> 1.48.0 (nf-core module `c50a9a357d`, D88). Its conda
  recipe stays pinned to the container's plotting libraries, now plotly
  6.9.0, python-kaleido 1.3.0 and Python 3.14 (CI fix #1).

## v0.2.0 (2026-10-23)

seq-triage now reads almost any raw-read input, recognises what kind of
library it is, and ends with what can be done with each sample. Every rule
added here is provisional, recorded in CLAUDE.md with what it was checked
against.

### Added

- PacBio HiFi QC (D64): reads named PacBio AND marked HiFi (read names
  ending `/ccs`, or a BAM written by `ccs`) are routed to NanoPlot and judged
  with HiFi limits (mean read quality warn below Q20, fail below Q10; read
  count and N50 as for nanopore); Kraken2 screens them like nanopore.
  `platform` accepts `pacbio`; a PacBio declaration alone never routes.
  Other PacBio data (CLR, subreads) is still recognised and not QC'd.

- Sample type from the reads (D65): isolate / metagenome / amplicon /
  uncertain, with confidence; contradicting a declared type caps at WARN; an
  inferred type never relaxes a verdict. Validation layer E pre-registered.
- Downstream recommendation (D66): for each ready sample, the next nf-core
  pipeline at a pinned version (bacass 2.6.1, taxprofiler 2.0.1, ampliseq
  2.18.0, viralrecon 3.0.0, rnaseq 3.27.0; rules in
  `assets/downstream_pipelines.tsv`), with a samplesheet in that pipeline's
  format and a params file. CI validates every generated samplesheet
  against the pipeline's own schema at the pinned commit.
- After validation layer E (D67): isolate at high confidence also needs at
  most 25% of reads unclassified; a virus-dominated sample is isolate at
  most at medium confidence; new information metric `viral_fraction`.

- Input formats (D69): plain FASTQ and `.bz2`/`.xz`/`.zst` (rewritten as
  `.fastq.gz` first, `NORMALISE_FASTQ`; a file that will not decompress is a
  FAIL row); SAM and CRAM in the `bam` column (`--cram_fasta`, or EBI's
  reference registry; a missing reference is a FAIL row, not a crash).
- MGI/DNBSEQ and Element are QC'd (D69): short-read QC like Illumina, own
  guide rows, MGI adapters given to fastp; `platform` accepts `dnbseq`/`mgi`/
  `bgiseq` and `element`/`aviti`; the downstream rules accept them where the
  next pipeline does.

- Several files per sample (D75): repeat the sample ID on several rows
  (lanes, top-up runs) or give a folder in the new `fastq_dir` column (a
  nanopore barcode folder). Every file is checked; one damaged file fails
  the whole sample. The platform is detected per lane and combined (new
  local step `COMBINE_DETECTION`), then the files are joined with nf-core
  `cat/fastq` before QC.

- Human and other eukaryotic samples (D76): optional `target_taxid` column
  (NCBI taxid of the organism the sample is meant to be). Off-target is
  measured against it; new information metrics `target_fraction` and
  `bacterial_fraction`; flags `TARGET_NOT_DOMINANT` and `TARGET_NOT_SEEN`
  (at most WARN). Human as the target is not host contamination. With no
  target, a sample whose classified reads are at least half human is
  UNCERTAIN (`HOST_DOMINANT`) instead of FAIL. Human DNA isolates are
  recommended nf-core/sarek 3.10.0; bacass only when most classified reads
  are bacterial.

- Library structure from the reads (D78): index-only reads (`INDEX_READS`,
  not QC'd), 10x-style single-cell (`BARCODE_READ`: QC on R2, next pipeline
  nf-core/scrnaseq 4.2.0), an index read given as R2
  (`INDEX_READ_AS_MATE`), bisulfite/EM-seq (`BISULFITE`: contamination not
  judged, next pipeline nf-core/methylseq 4.2.0), interleaved FASTQ
  (`INTERLEAVED`: split into R1/R2 before QC, local `DEINTERLEAVE`).

- FASTA reads (D79): `.fa`/`.fasta`/`.fna` in any compression are converted
  to FASTQ with a placeholder quality, so quality is not judged and the
  sample cannot PASS; raw nanopore signal, BCL run folders and SRA files
  stop the run with the conversion to do first.

- Depth of coverage (D80): new information metrics `genome_size` (from the
  new optional `genome_size` column, else NCBI's expected size for the
  target or most common species, bundled as `assets/species_genome_size.tsv`,
  `--genome_sizes`) and `depth_of_coverage` (all bases / genome size), for one
  organism's DNA only; never judged. bacass and sarek advice states the depth
  and warns when it is thin.

- rRNA screen (D81): with `--rrna_db` (an rRNA FASTA or manifest), RNA
  samples are classified by SortMeRNA 4.3.7 (nf-core module; index built
  once) and judged on the new metric `rrna_fraction` (warn > 25%, fail
  > 75%, provisional; not judged for amplicons).

- Analysis menu (D82): `recommendations/analyses.md` and `.tsv` list, per
  sample, the analyses its data supports, each ready / possible / not now
  with the reason (depth, read count, replicates, batch size, library
  kind), naming nf-core/bacass, funcscan, taxprofiler, mag, ampliseq,
  viralrecon, rnaseq, metatdenovo, scrnaseq, methylseq or sarek.

- Linked samples (D83): optional `group` column. A short- and a long-read
  isolate in one group get one nf-core/bacass hybrid samplesheet row
  (unless they look like different species); an RNA and a DNA metagenome in
  one group make the RNA/DNA (activity vs abundance) analysis ready.

### Changed

- For declared RNA, uneven read starts give at most "amplicon, medium"
  (RNA libraries start unevenly; found on the test RNA-seq reads, D85).
- The report opens with where to find the analysis menu and shows each
  sample's type (D85).

- A contradiction between detected and declared platform (D60) is now short
  reads vs long reads: a medium "illumina" call no longer contradicts a
  declared MGI or Element sample (D69).
- `CHECK_BAM` decodes every base (`samtools fastq`), not only counts reads:
  counting passed a CRAM whose reference was missing (D69).
- The report takes each metric's limits from the guide row it was judged
  by, so one metric can have different limits per platform (D64).
- After validation layer E round 2 (D73): a metagenome call is high
  confidence only if the most common genus holds under 50% of genus-level
  reads; a new phage or poorly-known bacterium split over sister species is
  now metagenome at medium confidence. Layer E round 2 failed as registered
  (7 wrong at high; 2 with D73).

### Fixed

- The virus rule (D67) matched Viruses at rank D; the Oct 2025 databases
  report it as R1, so it never fired on real data. Now matched by taxid (D70).
- `validation/fetch_panel.sh` kept no checksums when a re-run reused files
  (D73).

### Validation ([docs/validation.md](docs/validation.md))

- Layer E (sample type), rounds 1-3: each **failed as registered** (4, 7 and
  4 wrong at high confidence). Each round's failures led to a rule (D67,
  D73) that the next round tested on unseen studies: D67 held (nothing
  wrongly called isolate since), D73 prevented 6 errors in round 3 and cost
  6 correct metagenomes their high confidence. The remaining errors are
  organisms the Kraken2 database knows poorly (archaea, some phages),
  stated as a limit; no rule was changed after round 3.
- Layer D round 2 (contamination): pass mark not met on either database
  (Standard-8 20/24, full Standard 22/24); host DNA right in every case.
- The library-structure, depth and rRNA rules (D78-D81) were checked on
  real reads (192 ordinary files for false positives; real 10x, WGBS and
  RNA runs) but have no pre-registered round yet.

### Known limitations

- An organism the database knows poorly can be called a metagenome at high
  confidence; declare `sample_type` when you know it.
- Ion Torrent, PacBio CLR and Ultima are named but not QC'd.
- Contamination is species-level only.

## v0.1.0 (2026-10-22)

The first release. It also contains two features first planned for v0.2,
the contamination screen and BAM input; both are tested and documented
below, so they are released rather than held back.

### Added

- Samplesheet validation with nf-schema: hard errors before any data is read
  (D19, D21), then a metadata screen in R across the whole sheet (D23).
- Platform and layout detection from the reads, with a confidence level and
  `uncertain` rather than a guess (D33). Read-name markers name PacBio,
  MGI/DNBSEQ and Element runs, which are not routed (D40).
- Conservative routing: no sample can PASS unless the reads confirm its
  metadata (D1, D2).
- Routed QC: fastp + FastQC for Illumina, NanoPlot for nanopore, MultiQC over
  all, from pinned nf-core modules.
- Plain-language report: per-sample PASS / WARN / FAIL / UNCERTAIN with every
  reason, each metric explained from `assets/metric_guide.tsv` (D12, D34).
- `molecule` column (dna / rna) and RNA-aware judgements (D36).
- Integrity check: a damaged file becomes a FAIL row and the batch carries on
  (D45).
- Contamination screen at species level with Kraken2 and Bracken, off unless
  `--kraken2_db` is given (D41); trace species under 1% do not count as
  off-target (D47); `--kraken2_batch` loads a large database once (D50).
- Profiles: `docker`, `emulate_amd64` and native `arm64` for Apple Silicon
  (D9, D44), `conda` and `slurm` for HPCs without containers (D42).
- BAM input (`bam` column), aligned or unaligned: checked from header to end
  (`CHECK_BAM`), converted with nf-core `samtools/collatefastq`; layout from
  the reads' READ1/READ2 flags; a damaged BAM becomes a FAIL row (D55).
- BAM header: `@PG` software of one platform counts as detection evidence;
  `@RG PL` stands in for a blank samplesheet platform, and a disagreement
  with the samplesheet is flagged (D57).
- `--help` generated from the parameter schema (D53).
- Tests: R unit tests, nf-test module and pipeline tests (D46), end-to-end
  runs with Docker and conda, lockfile rebuild, repository guard (D52).
- Repository guard: pre-commit hook and CI job against sequencing data, HPC
  details and non-noreply emails (D52); nf-core lint clean in CI (D53).

### Changed after validation round 2 (decided after seeing the data)

- Binned quality alone gives at most medium confidence (D58).
- A medium or low call that contradicts the declared platform is not routed;
  the sample is UNCERTAIN, for review (D60).

### Validation ([docs/validation.md](docs/validation.md))

- Round 1 (40 runs, 29 damaged samples): every pass mark met (D39, D40).
- Round 2 (115 runs from a whole-ENA draw, 31 damaged samples): layers B and
  C met; **layer A failed as registered** (2 wrong at high confidence; D54).
- Round 3 (54 runs from unseen studies, pre-registered to test D58): **every
  pass mark met**; D58 stopped one wrong call it was not designed on (D62).
- Contamination (layer D): host DNA right in every case; the all-samples
  pass mark was not met in either round (round 1 19/24; round 2 20/24 with
  Standard-8, 22/24 with the full Standard database; D47, D56).

### Known limitations

- PacBio, MGI/DNBSEQ, Element and Ion Torrent are recognised (or left
  uncertain) but not QC'd.
- D60 has not yet met a real mislabelled run; it is tested by the test
  profile and a unit test only.
- Contamination: another strain of the same species cannot be detected;
  same-genus contamination is under-estimated on Illumina; with Standard-8,
  Illumina species estimates are inflated (read them as upper bounds); the
  full database assigns some E. coli of one lineage to K. pneumoniae (D59).
- CRAM input is not accepted yet.
