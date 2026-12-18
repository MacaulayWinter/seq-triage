# seq-triage

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![CI](https://github.com/MacaulayWinter/seq-triage/actions/workflows/ci.yml/badge.svg)](https://github.com/MacaulayWinter/seq-triage/actions/workflows/ci.yml)

A Nextflow DSL2 pipeline that inspects incoming sequencing data before any
analysis starts. From the reads themselves it works out what they are
(platform, layout, library structure, isolate / metagenome / amplicon,
contamination, rRNA share, depth), checks that against the sample
metadata, runs the right QC, and writes a plain-language report: which
samples are ready and why, and **what can be done with each one next**,
with the nf-core pipeline and a ready-to-fill samplesheet.

> **Status:** v0.2.0. Every change is tested end to end in CI. Validated in
> pre-registered rounds on public data it was not tuned on, failures
> included: see [Validation](#validation).

**Intended use: microbial sequencing data.** This suite is not designed for, or tested for, the analysis of human sequence data, and we strongly discourage using it for that. It is research software, not for clinical or diagnostic use. Human reads can be present in microbial samples; remove them before analysis, and follow the approvals and data rules that apply to your samples. Triage cannot reliably recognise human samples.

**Quick start** (needs [conda](https://conda-forge.org/download/) and
[Docker](https://www.docker.com/)):

```bash
git clone https://github.com/MacaulayWinter/seq-triage.git && cd seq-triage
conda env create -f environment.yml && conda activate seq-triage-dev
nextflow run main.nf -profile test,docker --outdir results   # Apple Silicon: test,docker,arm64
```

Then open `results/triage_summary.md`. For your own data, see [Usage](#usage).

**What it reads:** FASTQ (plain, `.gz`, `.bz2`, `.xz`, `.zst`), FASTA reads,
BAM, SAM and CRAM; single, paired or interleaved; one file or several per
sample (lanes, a nanopore barcode folder). **Platforms QC'd:** Illumina,
MGI/DNBSEQ, Element, Oxford Nanopore and PacBio HiFi; other platforms are
named and left UNCERTAIN rather than guessed. **Libraries recognised from
the reads:** isolate, metagenome, amplicon, 10x single-cell, bisulfite /
EM-seq. Other targets can be declared with `target_taxid`.

**What happens to human samples.** A sample you declare human (`target_taxid`
9606, 9605, 63221 or 741158) is QC'd and reported, then gets no suggested
pipeline or analysis, whatever its library. Nothing is refused because of what
the reads look like: a sample that is mostly human but not declared is marked
UNCERTAIN (`HOST_DOMINANT`) with the reasons in the report, and a declared
metagenome or `marker_gene` (16S, 18S, ITS) library that is mostly human is
kept, at most `possible`, with a reminder to remove the human reads first
(`HOST_RICH`). Human reads found in microbial samples are still measured
(`host_fraction`).

## Why

Sequencing data often arrives with incomplete or wrong metadata: a run marked
Illumina that is really nanopore, a paired-end sample listed with one file, a
sample ID that doesn't match its files. Analysing such data with the wrong
assumptions produces results that look plausible and are wrong.

seq-triage checks the metadata against the reads before anything else runs.
Its rule is conservative: **a sample is only marked PASS when the reads
independently confirm its metadata.** When the evidence is weak, the report
says "uncertain" rather than guessing.

## How it works

```
samplesheet ─► validate (nf-schema; rows of one sample must agree) ─► screen metadata
     │
     ▼  per file: convert to .fastq.gz (BAM/SAM/CRAM, FASTA, .bz2/.xz/.zst) ─► integrity check
     ▼  per lane: read statistics (seqkit) ─► detect platform, layout, library structure
     ▼  combine lanes ─► route by confidence and agreement with the metadata
     ▼  merge lanes / split interleaved ─► QC
            short reads (Illumina, MGI/DNBSEQ, Element): fastp + FastQC
            long reads (nanopore, PacBio HiFi): NanoPlot
     ▼  optional screens: Kraken2 + Bracken (contamination, sample type), SortMeRNA (rRNA)
     ▼  triage report: verdicts, explained metrics, sample type, depth   + MultiQC
     ▼  next steps: nf-core pipeline + samplesheet per sample, and the analysis menu
```

| Detection | Declared metadata | QC routed by | Best possible verdict |
|---|---|---|---|
| high confidence | agrees | detected | PASS |
| high confidence | missing | detected | WARN (inferred, not declared) |
| high confidence | contradicts | detected | WARN (metadata contradicts reads) |
| low or medium, same platform or uncertain | present | declared | WARN (not confirmed by reads) |
| low or medium, other read class (short vs long) | contradicts | not routed | UNCERTAIN (review: neither is certain enough to pick the QC) |
| uncertain | missing | not routed | UNCERTAIN |
| PacBio HiFi (read names ending `/ccs`, or a BAM written by `ccs`) | as for any platform | detected | PASS if declared `pacbio`, else WARN; NanoPlot QC with HiFi limits |
| MGI/DNBSEQ or Element (named by read names or adapters) | as for any platform | detected | short-read QC (fastp + FastQC), their own guide rows |
| PacBio other than HiFi (named) | any | not routed | UNCERTAIN (platform not handled) |
| none at high confidence | `pacbio` | not routed | UNCERTAIN (only HiFi is QC'd) |
| empty file | any | not routed | FAIL |

**How the platform is detected.** Read lengths make the call: Illumina reads
are short and nearly all the same length; nanopore reads are long and vary
widely. Independent evidence then sets the confidence:

- **read names**, which each instrument writes in its own fixed format;
- **library adapters**, synthetic sequences each platform's kits attach to
  the DNA, often still present in some reads;
- **quality values**: NovaSeq and NextSeq use only a handful of distinct scores.

PacBio, MGI/DNBSEQ and Element are recognised by their read names (and
PacBio and MGI by their adapters). MGI/DNBSEQ and Element get the same
short-read QC as Illumina; PacBio is QC'd only as HiFi. Illumina adapters
never raise confidence, because Element and MGI
instruments can sequence converted Illumina libraries. The rules and their
calibration are in CLAUDE.md (D33, D40); how well they work on data they
were not tuned on is in [docs/validation.md](docs/validation.md).

QC metrics can lower a verdict but never raise it. If quality cannot be
assessed (every base has the same score), a sample cannot PASS. Every metric in the report
comes with an explanation of what it measures and how to read it, from
[`assets/metric_guide.tsv`](assets/metric_guide.tsv). The thresholds there
are provisional defaults and are labelled as such.

## Requirements

- [conda](https://conda-forge.org/download/) (Miniforge recommended)
- [Docker](https://www.docker.com/) (Docker Desktop on macOS)

Everything else is installed by the environment file below.

## Installation

```bash
git clone https://github.com/MacaulayWinter/seq-triage.git
cd seq-triage
conda env create -f environment.yml
conda activate seq-triage-dev
```

This installs Java 17, Nextflow 26.10.2 and nf-core tools 4.1.0, with every
version pinned. For a byte-identical environment (every dependency, with
checksums), use the lockfile for your system instead:

```bash
conda create -n seq-triage-dev --file envs/seq-triage-dev.linux-64.lock.txt        # Linux and WSL2 (Intel/AMD)
conda create -n seq-triage-dev --file envs/seq-triage-dev.linux-aarch64.lock.txt   # Linux on ARM
conda create -n seq-triage-dev --file envs/seq-triage-dev.osx-arm64.lock.txt       # Apple Silicon Mac
```

The analysis tools themselves run in version-pinned
containers and need no installation. See
[docs/reproducibility.md](docs/reproducibility.md) for how each layer is
pinned.

## Usage

```bash
nextflow run main.nf -profile docker --input samplesheet.csv --outdir results
```

`--help` lists every parameter with its description and default;
`--help <name>` explains one in full.

**On Apple Silicon Macs**, add `arm64`:

```bash
nextflow run main.nf -profile docker,arm64 --input samplesheet.csv --outdir results
```

seqkit, fastp, FastQC, MultiQC, samtools and the R steps then run natively.
NanoPlot, Kraken2, Bracken, untar, SortMeRNA and the file-merging step have
no Apple Silicon images yet, so they still run under Rosetta emulation. Enable it first: Docker Desktop → Settings →
General → *Use Rosetta for x86_64/amd64 emulation on Apple Silicon*. Put
`arm64` after `docker`.

On the test profile this is 32% faster than emulating everything (99 s
against 145 s), and the results are **identical**: verdicts, metrics and
every raw QC number. `-profile docker,emulate_amd64` (everything emulated)
still works.

If the first run stops with Docker's `failed to extract layer … not found`,
two tasks tried to download the same new image at once. Pull it once by
hand, then rerun with `-resume`:

```bash
docker pull --platform linux/arm64 docker.io/rocker/r-ver:4.5.2@sha256:fd4ccdd3a4a6f7ef805e2daeee2a0fe3bf126bc231f36351223baecf5a595a4c
```

**On Windows**, use WSL2 (Windows Subsystem for Linux). Nextflow and most
bioinformatics tools do not run on Windows itself, but WSL2 is a full Linux
built into Windows 10 (version 2004 or later) and 11, and inside it
seq-triage runs exactly as on any Linux machine:

1. In PowerShell as administrator, install WSL2 with Ubuntu, then restart:
   `wsl --install -d Ubuntu-24.04`
2. Install [Docker Desktop](https://docs.docker.com/desktop/setup/install/windows-install/)
   with the WSL 2 backend, and switch on *Settings → Resources → WSL
   integration* for Ubuntu.
3. Open Ubuntu, install [Miniforge](https://conda-forge.org/download/), and
   continue with [Installation](#installation) and the Linux commands above,
   **inside Ubuntu**.

Keep the repository and your data in the Linux file system (`~/...`), not
under `/mnt/c/...`: Windows drives seen from WSL2 are much slower and do not
handle Linux file permissions. These steps follow the official Microsoft,
Docker and Nextflow instructions; they have not been tried on a Windows
machine by this project, so please report any step that needs changing.

**On an HPC or any machine without Docker** (no Apptainer/Singularity
either), use conda for the tools and SLURM for the jobs:

```bash
nextflow run main.nf -profile conda,slurm -c my_cluster.config --input samplesheet.csv --outdir results
```

where `my_cluster.config` holds your own cluster settings, which never
belong in this repository:

```groovy
process.queue          = 'my_partition'
process.clusterOptions = '-A my_account'
```

Each tool's environment is built once from its pinned recipe; set
`NXF_CONDA_CACHEDIR` to a shared folder to reuse them between runs. CI runs
the full test with conda as well as Docker, and expects identical verdicts.

### Contamination screen (optional)

Give a Kraken2 database to also check each sample for human DNA and for a
second organism:

```bash
nextflow run main.nf -profile docker --input samplesheet.csv --outdir results \
    --kraken2_db /path/to/kraken2_db          # a directory, or a .tar.gz of one
```

The report then adds the human fraction, the share of reads from species
other than the most common one, the unclassified fraction and the top
species. Illumina samples get Bracken's species-level re-estimate. Results
depend on the database, and the screen **cannot detect contamination by
another strain of the same species**. Without a database the report says
"not screened". On a laptop, add `--kraken2_memory_mapping` to read the
database from disk instead of loading it into memory. With a big database
on an HPC (the full Standard database is ~94 GB), add `--kraken2_batch`:
every sample is classified in one task, so the database is read once
instead of once per sample. Results are identical either way.

### rRNA screen (optional)

For RNA samples (`molecule = rna`), give an rRNA reference to measure how
much of the library is ribosomal RNA, which tells you whether rRNA
depletion worked:

```bash
nextflow run main.nf -profile docker --input samplesheet.csv --outdir results \
    --rrna_db https://github.com/sortmerna/sortmerna/releases/download/v7.0.0/smr_v4.3_fast_db.fasta.gz
```

SortMeRNA (4.3.7) classifies each RNA sample against it; the report adds
`rrna_fraction` (warn above 25%, fail above 75%, provisional; not judged
for amplicons, which are rRNA by design). `--rrna_db` takes one FASTA or a
`.txt` manifest of several (paths or URLs); the index is built once per
run. The `smr_v4.3_*` databases match the SortMeRNA version the pipeline
runs. Without `--rrna_db`, RNA samples say "not screened".

### Known human pathogens (with the contamination screen)

When the contamination screen runs, every species it counts (at least 1% of
species-level reads) is checked against the list of bacterial pathogens known
to infect humans by Bartlett, Padfield, Lear, Bendall & Vos (2022,
*Microbiology* 168:001269; 1,513 species, "established" or "putative"). The
report gets a section *Known human pathogens (information only)*, and
`pathogens/pathogen_flags.tsv` has one row per flag. It is there to point you
to what may matter while the rest of your work runs; **it changes no verdict**.

- **Always the newest list.** At each run the pipeline asks the authors'
  GitHub repository for the newest change to the list (they corrected names
  there in 2025; Zenodo still holds the 2022 file). The report names the
  commit, so a run can be repeated exactly. The first run that sees a new version builds it
  (about 4 minutes and 4 GB of memory, once) into `~/.seq-triage/pathogens/`
  (`--pathogen_cache`); later runs reuse it. Offline, the newest cached copy is
  used and the report says the latest was not checked; with no copy at all,
  the report says the check was not done. The list itself is never part of
  this repository.
- **Matched by NCBI taxonomy number, not name.** Names change: the list says
  *Rhodococcus equi*, NCBI says *Prescottella equi*. Each name is matched to
  NCBI's taxonomy once, including old names. Names NCBI files below species
  level, such as *Salmonella typhi* (a serovar) or *Mycobacterium bovis* (a
  variant of *M. tuberculosis*), cannot be told apart by species counts and are
  not matched; every name not matched is listed, with the reason, in
  `pathogens/pathogen_list_unresolved.tsv` (28 of 1,513 in the July 2025 version).
- **Close relatives are marked, not hidden.** Pure cultures put 1-9% of their
  reads on close relatives (an *E. coli* isolate shows some *Klebsiella* and
  *Salmonella*). A flagged species from the same family as the sample's main
  species therefore says "may be misread DNA of" the main species.
- **What a flag does not mean.** It means the reads contain DNA classified to
  a species on the list, not that a sample is infectious: "putative" species
  have fewer than three reported human cases, and the list does not separate
  pathogenic strains from harmless ones.

If the list cannot be downloaded or built, the run carries on and the report
says the check was not done; Nextflow's end-of-run line then counts the
`FETCH_PATHOGEN_LIST` task as failed, which is expected.

`--skip_pathogen_flags` turns the check off. `--pathogen_list <folder>` uses a
copy you built yourself (`bin/pathogen_list.R`), for offline runs or to repeat
a run exactly.

### Samplesheet

A CSV with one row per sample, or several rows with the same `sample` for
a sample whose reads are in several files:

```csv
sample,fastq_1,fastq_2,bam,fastq_dir,platform,sample_type,molecule
ISO_01,ISO_01_R1.fastq.gz,ISO_01_R2.fastq.gz,,,illumina,isolate,dna
LANES_01,LANES_01_L001_R1_001.fastq.gz,LANES_01_L001_R2_001.fastq.gz,,,illumina,,
LANES_01,LANES_01_L002_R1_001.fastq.gz,LANES_01_L002_R2_001.fastq.gz,,,illumina,,
MTX_01,MTX_01_R1.fastq.gz,MTX_01_R2.fastq.gz,,,illumina,metagenome,rna
ONT_01,ONT_01.fastq.gz,,,,ont,,
ONT_02,,,ONT_02.bam,,ont,,
ONT_03,,,,fastq_pass/barcode03,ont,,
UNKNOWN_01,UNKNOWN_01.fastq.gz,,,,,,
```

**Several files for one sample** (lanes, a top-up run, a nanopore barcode
folder): repeat the `sample` on each row, or give a folder in `fastq_dir`.
The rows must agree on `platform`, `sample_type` and `molecule`, and be all
paired or all single; a file may appear only once; a BAM must be a sample's
only row. Otherwise the run stops before reading anything, naming the
sample. Every file is checked on its own, and **one damaged file fails the
whole sample**, naming the file, rather than silently dropping a lane. The
platform is detected per lane and the lanes must agree (the sample takes
the weakest lane's confidence; lanes that disagree make it uncertain).
Then the files are joined (nf-core `cat/fastq`) and QC, the contamination
screen and the sample type judge the whole sample.

| Column | Required | Notes |
|---|---|---|
| `sample` | yes | Sample ID. Repeat it on several rows for a sample in several files. |
| `fastq_1` | yes, unless `bam` or `fastq_dir` | FASTQ: `.fastq`/`.fq`, plain or compressed as `.gz`, `.bz2`, `.xz` or `.zst`. Anything that is not `.fastq.gz` is rewritten as `.fastq.gz` in the work folder first; a file that will not decompress becomes a FAIL row. FASTA reads (`.fa`, `.fasta`, `.fna`) are accepted too: they have no quality values, so a placeholder is written, quality is not judged and the sample cannot PASS. Raw signal (POD5/FAST5), BCL run folders and `.sra` files are not reads yet: the run stops and says how to convert them. |
| `fastq_2` | no | Second mate for paired-end data. Leave blank for single-end or ONT. |
| `bam` | instead of FASTQ | A BAM, SAM or CRAM file, aligned or unaligned (CRAM needs the reference it was written against: `--cram_fasta`, or samtools fetches it from EBI's reference registry; if neither works, the sample is a FAIL row saying so): dorado and PacBio deliver reads as unaligned BAM. Give either FASTQ or one BAM per row. The BAM is checked from header to end, then converted to FASTQ (`samtools collate \| samtools fastq`); paired or single is decided from the reads' own READ1/READ2 flags, and secondary and supplementary alignments are left out, so each read counts once. The header is read too: software that only runs on one platform's data (`@PG` ccs or lima for PacBio, dorado or guppy for nanopore) counts as evidence, like read names; `@RG PL`, which people type, stands in for a blank `platform`, and a samplesheet that disagrees with it is flagged for review. |
| `fastq_dir` | instead of FASTQ files | A folder of one sample's FASTQ files (every `.fastq`/`.fq` in it, plain or compressed), each a file of single-end or long reads: for example a nanopore `fastq_pass/barcode03`. A local or cluster path (a web address cannot be listed as a folder). |
| `platform` | no | `illumina`, `dnbseq` (also `mgi`, `bgiseq`), `element` (also `aviti`), `ont` or `pacbio`. Leave blank to have it detected. MGI/DNBSEQ and Element get the same short-read QC as Illumina; PacBio is QC'd only when the reads are HiFi. |
| `sample_type` | no | `isolate`, `metagenome`, `amplicon` or `unknown`. Amplicon samples are not judged on read N50 or duplication, which amplicon libraries fail by design. |
| `target_taxid` | no | The NCBI taxonomy ID of the organism the sample is meant to be: `9606` human, `4932` *S. cerevisiae*, `10090` mouse, `562` *E. coli*. A number, not a name, because names change between database versions. With the contamination screen on, it sets what counts as off-target (anything that is not the target), reports `target_fraction`, and flags a target that is not the most common species (`TARGET_NOT_DOMINANT`, at most WARN) or that no read was classified to (`TARGET_NOT_SEEN`: contamination cannot be judged, at most WARN; Standard-8 holds no eukaryote but human, so use e.g. PlusPF for fungi). `9606` (also the genus `9605`, or the subspecies `63221` and `741158`) declares a human sample: it is QC'd and its human reads are not counted as contamination, but its sample type is not judged (`type_code = human_not_covered`) and **no pipeline or analysis is suggested**, because this suite is for microbial data. With no target declared, a sample whose classified reads are at least half human is UNCERTAIN (`HOST_DOMINANT`): it may be a human sample, a microbial sample with many human reads, or an organism the database does not hold. |
| `genome_size` | no | Expected genome size in bases (`5200000`, `5.2m`, `3g`), for the depth-of-coverage estimate. Without it, the NCBI expected size of the declared `target_taxid`, or of the most common species, is used (`assets/species_genome_size.tsv`, NCBI `species_genome_size.txt`). Depth is information only, reported for one organism's DNA; it feeds the next-pipeline advice (under 30x: an assembly will be fragmented). |
| `group` | no | Samples of one isolate or biological sample sequenced separately share a group: short and long reads of one isolate (the advice becomes one nf-core/bacass **hybrid** assembly, which closes plasmids), or the RNA and DNA of one metagenome (activity vs abundance becomes ready). Each sample is still QC'd on its own. |
| `molecule` | no | `dna` or `rna`. Use `rna` for RNA-seq, metatranscriptomes and direct RNA, even though Illumina RNA reads are cDNA. RNA samples are not judged on duplication, and FastQC's base-content and overrepresented-sequence modules are marked as known false alarms. RNA mostly cannot be detected from the reads, so it must be declared; direct-RNA reads written with U are flagged if `molecule` says `dna`. |
| `library` | no | What kind of library the sample is. **Declare it:** with it blank, triage still names a next pipeline but marks nothing `ready`. One of `shotgun` (random fragments: genome, metagenome, RNA-seq, metatranscriptome; `sample_type` and `molecule` still say which), `marker_gene` (16S, 18S, ITS: nf-core/ampliseq), `viral_amplicon` (tiled amplicons: nf-core/viralrecon, SARS-CoV-2 only), `single_cell_rna` (cell barcodes: nf-core/scrnaseq), `bisulfite` (`wgbs`, `rrbs`, `pbat`, `em-seq`, `methylation` are read as it: nf-core/methylseq), or one with **no analysis set up** (`targeted_amplicon`, `crispr_screen`, `exome`, `capture`, `atac`, `chip`, `hic`, `tnseq`, `small_rna`, `trna`, `ribo_seq`, `single_cell_other`, `spatial`, `other`), for which triage says "no suitable analysis set up" and suggests nothing else. A value that is not in the list stops the run (use `other`); the list is `assets/library_types.tsv`, so a new kind of library is one new row there plus the same value in the pattern of `assets/schema_input.json` (a test fails if the two differ). `wgs` is not accepted: it is one letter from `wgbs`. A bisulfite library is seen in the reads only when its conversion is visible in them (19 of 23 ENA bisulfite runs, D93), so declare it when you know. |

**Declared library and what is assumed** (W86). The declaration decides before anything else:

- A value with no analysis (`atac`, `exome`, `other`, ...) gets "no suitable analysis set up", even before the verdict and file-format checks, and the sample is left out of batch counts, RNA/DNA pairing, hybrid assembly and comparative genomics. Exome is refused for v1: its route would need its own test.
- A declaration the reads contradict (`shotgun` but a cell-barcode read, bisulfite conversion or an amplicon call at high confidence is seen; `marker_gene` or `viral_amplicon` with `sample_type` isolate or metagenome, or reads called isolate or metagenome at high confidence, or a marker gene that is mostly viral; `bisulfite` with a cell-barcode read; `marker_gene`, `viral_amplicon` or `bisulfite` with a cell-barcode read, or `marker_gene`, `viral_amplicon` or `single_cell_rna` with bisulfite conversion, in the reads; the unanalysed kinds such as `spatial`, `capture` or `other` can carry both structures and are never flagged this way) gets no suggestion, flag `LIBRARY_CONTRADICTS` and at most WARN. Random read starts alone never contradict `marker_gene` or `viral_amplicon`: some real amplicon libraries are fragmented before sequencing.
- Every declared value except `shotgun` gets sample type `uncertain` in the report and `type_code = library_not_shotgun`, so seq-resistome leaves it out.
- **Blank `library`:** nothing shows `ready`; it shows `possible`, and every line says "Assumed an ordinary shotgun or amplicon library; declare `library` if not." The one exception is bisulfite seen in the reads (detected, not assumed). Blank `molecule` with `library` shotgun or blank is treated the same way ("DNA assumed"); reads written with U (direct RNA) are taken as RNA.
- A bacterial genome is assumed only when a contamination-screen result shows bacteria (otherwise at most `possible`, and the line says so), and never for a genome over 20 Mb.

**Run-wide settings:** `--library shotgun` and `--molecule dna` fill the blank cells only (a value on a row wins; `NA` counts as blank). They have no default anywhere, including the test profile: they are your statement for every blank row, so a mixed batch needs the column. The report marks such a value as declared for the whole run, and the contradiction checks apply to it like any other declaration.

**Library structure is read from the reads** (D78), whatever was declared:

| Seen in the reads | Flag | What happens |
|---|---|---|
| Every read 30 bp or shorter | `INDEX_READS` | Index or barcode reads, not the sample's DNA: no QC, UNCERTAIN, give R1/R2 instead. |
| R1 30 bp or shorter, R2 longer | `BARCODE_READ` | A 10x Genomics-style single-cell library (cell barcode + UMI in R1): QC on R2; next pipeline nf-core/scrnaseq. |
| fastq_2 30 bp or shorter, fastq_1 longer | `INDEX_READ_AS_MATE` | An index (I1) read given as R2: QC on fastq_1 only, at most WARN. |
| One strand with little C (or G), and the converted base (T, or A) the commonest: under 10% and under half of the other base | `BISULFITE` | A bisulfite or EM-seq methylation library whose conversion shows in the reads: contamination not judged; next pipeline nf-core/methylseq. Some bisulfite runs show no conversion, so declare `library` if you know it. |
| One file whose consecutive reads share a name | `INTERLEAVED` | Both mates in one file: split into R1 and R2 before QC (never published). |

Plate-based single-cell (Smart-seq) has no barcode read, so it looks like
bulk RNA-seq; RRBS and EM-seq cannot be told from WGBS by the reads.

Unknown parameters and unknown samplesheet columns are errors, not warnings.
This stops a typo such as `fastq2` from silently turning paired data into
single-end.

### Study metadata and the column guide

Your study's own variables (treatment, temperature, day, animal, diet...)
travel with the reads into every analysis pipeline. seq-triage does not use
them for QC: it **checks** them and carries them on, so that problems surface
before any analysis. Nothing about a column is ever guessed. You say what each
column is in a **column guide**, and the data are used only to check what you
said.

**1. Put your metadata in a tidy table**

- One row per sample, one column per variable, one value per cell.
- The first row holds the column names, and nothing above or below the table.
- Spell every value the same way every time (`control`, never also `Control`
  or `control `).
- Numbers only in number columns: units go in the guide, not in the cells
  (`19.8`, not `19.8 g`). Use a decimal point (`12.5`, not `12,5`).
- Dates as `YYYY-MM-DD`.
- Leave a missing value blank (or `NA`). If your lab uses a code such as `99`
  for "not recorded", say so in the guide's `missing_codes`.
- No merged cells, no colours or bold carrying meaning, no notes in extra rows.
- Save as CSV, or tab-separated `.tsv`/`.txt`. Windows line endings are fine.

Give the table either as extra columns of the samplesheet, or as a separate
file with `--metadata metadata.csv`, joined on its `sample` column. The
separate file may contain samples that were not sequenced (they are left out
and listed).

**2. Describe every column in a column guide**

Copy `assets/column_guide_template.csv` and add one row per metadata column.
Three columns are required:

| `role`: what the column does | |
|---|---|
| `sample_id` | the sample ID, if your metadata table does not call it `sample` |
| `subject_id` | the unit sampled more than once (animal, patient, reactor) |
| `predictor` | a variable that may explain differences (treatment, temperature, diet) |
| `outcome` | a measurement on the sample to be explained (weight, MIC) |
| `time` | when the sample was taken (day, visit, date) |
| `block` | a grouping within which comparisons are made (cage, site, litter) |
| `batch` | a technical grouping (extraction run, sequencing lane) |
| `sample_control` | which samples are controls (below) |
| `ignore` | kept in the outputs, never analysed (notes, duplicate information) |

| `type`: how to handle it | |
|---|---|
| `binary` | two values (yes/no, 0/1) |
| `categorical` | named groups with no order |
| `ordinal` | groups with an order: list them in order in `levels` |
| `count` | whole numbers 0 or more |
| `continuous` | any number |
| `proportion` | a number from 0 to 1 |
| `date` | a date written `YYYY-MM-DD` |
| `text` | free text or an identifier: described, never modelled |

Each list ends in a catch-all, so every column fits: a column the pipeline
cannot model is `text` or `ignore`. Whether a number is a quantity or a set of
groups is yours to say. A temperature of 26 or 30 can be `categorical` (two
groups) or `continuous` (a covariate), and the pipeline treats it as declared.

**Controls** (blanks, mock communities) need a column of their own with role
`sample_control` and type `categorical`. Every sample gets one of these values:

| `sample_control` value | |
|---|---|
| `sample` | a real sample, not a control |
| `negative_extraction` | an extraction blank |
| `negative_pcr` | a PCR or library blank |
| `negative_other` | any other negative control |
| `positive_mock` | a mock community of known make-up |
| `positive_other` | any other positive control |

Controls are counted by kind in the check and are never analysed as biology.
They need no other values: a blank's empty diet or day is expected. A real
sample is `sample`, not `none`, because `none` is read as an empty cell. An
*experimental* control group (untreated animals) is not a control sample: it
is a value of a `predictor`, listed first in `levels` as the reference
(`control|antibiotic`).

Optional columns, when a type or the design needs them:

- `levels`: the allowed values, separated by `|`; for `ordinal` in their
  order, and the first is the reference group (`control|antibiotic`);
- `missing_codes`: values meaning "not recorded" (`99`), or `none` to confirm
  that values like 99 are real;
- `unit` (for example `g`, `days`);
- `nested_in`: the column this one sits within (each mouse lives in one cage:
  `mouse` is nested in `cage`);
- `derived_from`: the column(s) this one is made from (`collection_date` from
  `day`). It is then checked against them, and analysed only through them;
- `description`: plain words, copied into the reports.

**3. Run it, read the check, fix, rerun**

1. Run once without a guide. `metadata/column_guide_draft.csv` lists every
   column with what the data show (`2 values: control|drug`,
   `whole numbers: 0|1|2|99`), with `role` and `type` left blank for you.
2. Fill it in and run again with `--column_guide column_guide.csv`.
3. Read `metadata/metadata_check.md`: the design as read (groups and their
   sizes, subjects, timepoints, whether it is a snapshot or a change over
   time) and every finding.

**What stops the run.** Each case is named; nothing is assumed:

- a value that looks like a typo of another: differing only in case, spaces
  or punctuation, or by one keystroke (`contol` and `control`). Confirm both
  are intended by listing them in `levels`;
- a column name close to one of the pipeline's (`fastq2`, `Platform`, `groups`):
  rename it, or list it in the guide to confirm the name;
- a value contradicting its type (`19.8g` in a `continuous` column, `0.5` in a
  `count`, a third value in a `binary`) or outside its `levels`;
- a code such as `99` in a number column without `missing_codes`;
- a column missing from the guide, a guide row with no column in the data, or
  a role or type not in the lists above;
- a sample with two different values of one variable (for example two lanes);
- a `derived_from` or `nested_in` the data contradict;
- in the `sample_control` column, an empty cell or a value not in its list
  (`negative_PCR`, `blank`), or a second `sample_control` column.

**Warnings** do not stop the run but must be read. The main one is two
columns that always move together (every female in extraction batch B1),
whose effects can never be separated. A run with no controls (no
`sample_control` column, or every sample `sample`) is warned about too, since
contamination from reagents cannot then be measured.

**Worked example** (invented data): `assets/examples/metadata_example.csv`
(24 samples from 8 mice, antibiotic x diet, 3 days, cages, extraction
batches, a score with `99` for "not scored", plus 2 extraction blanks and a
mock community) and its guide,
`assets/examples/column_guide_example.csv`. They pass with no warnings:

```bash
nextflow run MacaulayWinter/seq-triage -profile docker --input samplesheet.csv --metadata assets/examples/metadata_example.csv --column_guide assets/examples/column_guide_example.csv --outdir results
```

### Outputs

| File (in `--outdir`) | What it is |
|---|---|
| `triage_summary.md` | **Start here.** One line per sample with its verdict, then each sample's reasons, its QC numbers with their limits, and a *How to read these numbers* section explaining every metric shown (N50, Q30 and so on) |
| `triage_summary.tsv` | The same verdicts and reasons as a table. Its `type_code` column is a fixed value for other pipelines: checked in this order: `human_not_covered` (a human target was declared), `library_not_shotgun` (a library other than `shotgun` was declared), `screen_off_not_amplicon` (no contamination screen ran, no `--kraken2_db`, and the reads rule out an amplicon library), otherwise empty. `library_source` and `molecule_source` say whether a value was typed on the row or filled by `--library` / `--molecule`; `library_contradiction` holds the sentence when a declared library contradicts the reads |
| `triage_metrics.tsv` | One row per sample and metric: value, limits, result and note |
| `qc_values.tsv` | Every raw number the report judged, traced to the tool and file it came from |
| `multiqc/` | MultiQC report over all QC tools |
| `fastp/`, `fastqc/`, `nanoplot/` | Each tool's own reports (no reads are ever copied here) |
| `integrity/` | Whether each file was readable and well-formed FASTQ. A damaged file gets a FAIL row saying exactly what is wrong, and the other samples still finish |
| `metadata/` | `metadata_screen.tsv` (samplesheet checks), and for your study's variables: `study_metadata.tsv` (one row per sample), `metadata_check.md` / `.tsv` (the design as read and every finding), and `column_guide_draft.csv` (every column, to fill in) |
| `recommendations/analyses.md` | **What can be done with each sample** (D82): every analysis the data supports (assembly, typing, AMR, plasmids, comparative genomics, profiling, binning, resistome, expression, single-cell, methylation), each marked ready, possible (with the caveat) or not now (with what is missing: depth, reads, replicates, more samples, a declaration), and the nf-core pipeline where one exists. Also as `analyses.tsv`. |
| `detection/` | The platform evidence for each sample |
| `recommendations/` | The next nf-core pipeline for each ready sample (`recommendations.tsv`: a pipeline and pinned version, or the reason there is none), and one folder per rule (e.g. `bacass_short/`) with a `samplesheet.csv` in that pipeline's own format, a `params.yaml` and a `README.md` with the command. For the batch as a whole, `pathogensurveillance/` holds one nf-core/pathogensurveillance samplesheet of every isolate ready for assembly (species ID, reference choice and phylogeny across the batch). The pipelines take gzipped FASTQ, so samples given in another format get the reason instead of a samplesheet. Values only you know (primers, databases, reference) are never guessed: the pipeline will not run until you add them |
| `pipeline_info/` | Software versions actually used, run timeline, resource report, workflow diagram (`pipeline_dag.html`) |

Verdicts:

- **PASS:** the reads confirm the metadata and every QC number is within its limits.
- **WARN:** usable, but something needs a look; the report says what.
- **FAIL:** too little or too poor data to use.
- **UNCERTAIN:** something only you can settle: the platform could not be
  established, the reads contradict the metadata, only index reads were
  given, or a sample is mostly human with no `target_taxid`. The reason
  says which; no verdict is guessed.

## Testing

The `test` profile runs the whole pipeline on 21 small public samples,
pinned by commit, each with a known correct answer. From
[nf-core/test-datasets](https://github.com/nf-core/test-datasets): simulated
and real Illumina and nanopore reads, Illumina reads mislabelled as ONT, a
sample with no metadata, a malformed FASTQ, aligned BAM, unaligned PacBio
HiFi BAM, plain FASTQ, CRAM, two lanes of one sample, human DNA and RNA-seq
reads, and real 10x Genomics single-cell reads. From
[seq-triage-test-data](https://github.com/MacaulayWinter/seq-triage-test-data):
real NovaSeq and R10.4.1 nanopore reads of one *E. coli* isolate (linked as
one `group`, so the hybrid-assembly advice runs), and real MGI/DNBSEQ and
Element isolates. The test Kraken2 database and rRNA reference are tiny
stand-ins: they test the plumbing, not accuracy (that is what
[Validation](#validation) is for).

```bash
nextflow run main.nf -profile test,docker --outdir results         # Linux
nextflow run main.nf -profile test,docker,arm64 --outdir results   # Apple Silicon
Rscript tests/e2e/check_test_profile.R results
```

The check confirms that every sample got a verdict, that each verdict matches
`tests/e2e/expected_verdicts.tsv`, that no reads were copied into `results/`,
that every tool's version was recorded, that every sample sent to QC has
judged metrics, that MultiQC read every tool's output, that every sample has
a next-pipeline recommendation or a reason, and that every sample has an
analysis menu.

Unit tests, each on synthetic inputs built inside the test (no data needed):

```bash
Rscript tests/screen_metadata/test_screen_metadata.R     # metadata screen
Rscript tests/detect_platform/test_detect_platform.R     # platform and library detection
Rscript tests/combine_detection/test_combine_detection.R # combining the lanes of a sample
Rscript tests/triage_report/test_triage_report.R         # QC limits, verdicts, type, depth
Rscript tests/recommend/test_recommend.R                 # next pipelines and the analysis menu
Rscript tests/recommend/test_library_declarations.R      # declared libraries: refusals, contradictions, blank = nothing ready
Rscript tests/library/test_library_table.R               # library table = schema = screen; run-wide settings
bash tests/normalise/test_normalise.sh                   # format conversion (in the samtools image)
```

**nf-test**, Nextflow's own testing framework (as used by nf-core), tests
the pipeline's processes and the whole workflow:

```bash
nf-test test --profile docker          # Apple Silicon: --profile docker,arm64
```

| Test | Checks |
|---|---|
| `CHECK_FASTQ` | a good pair passes; malformed FASTQ inside valid gzip, and a truncated gzip, are caught with the right message |
| `CHECK_BAM` | an intact unaligned BAM passes; a truncated BAM, and a BAM damaged part-way through (which samtools quickcheck alone passes), are caught |
| `DETECT_PLATFORM` | real Illumina and nanopore reads, through the real seqkit step, are called correctly at high confidence |
| `SCREEN_METADATA` | the synthetic samplesheet gives exactly the saved output |
| whole pipeline | `-profile test` succeeds, and every sample's verdict and every tool's version match the saved snapshot |

A change that alters any verdict or version fails the pipeline test until
the snapshot is deliberately updated (`nf-test test --update-snapshot`), so
such changes are always visible in review.

GitHub Actions runs all of these on every pull request, and changes reach
`main` only after they pass. `tests/survey/check_survey.R` checks detection
against 12 real public samples; it runs locally, because the data stays
outside the repository.

## Validation

Tests check that the code does what it was designed to do. Validation checks
that the design is right, on public data it was never tuned on, against
answers known independently of the pipeline. Every round's pass marks were
fixed (and committed) before its data was drawn, and a failed round stays
recorded as failed: a rule chosen after seeing the data is only trusted once
a later round tests it. Full write-up: [docs/validation.md](docs/validation.md).

| Round | What it tests | Data | Result |
|---|---|---|---|
| Round 1 | Platform calls (A), every reported number (B), damaged files (C) | 40 ENA runs, 29 damaged samples | A 0 wrong at high, B 526/526; **C 28/29** (placeholder quality could PASS; fixed by D40, re-run 29/29) |
| Round 2 | as round 1, whole-ENA draw | 115 runs, 31 damaged samples | B 1158/1158, C 30/30; **A failed: 2 wrong at high confidence** (one an ENA labelling error; one led to rule D58) |
| Round 3 | D58 on unseen studies | 54 runs | **all pass marks met**; D58 stopped a wrong call it was not designed on |
| Layer D, rounds 1-2 | Contamination estimates on mixtures with known answers | 13 mixtures x 2 platforms, 2 databases | host DNA right in every case; **all-samples pass mark not met** (best: 22/24 with the full database) |
| Layer D round 3 | sylph as the off-target estimator (D99), new isolates | 13 mixtures x 2 platforms | **failed: 15/24**; on the same reads sylph's estimate was within tolerance 16 times, Kraken2/Bracken's 19, so sylph was not adopted |
| Layer E | Sample type: isolate / metagenome / amplicon | 57 runs | **failed: 4 wrong at high confidence** (fragmented viral amplicons; a mostly-unclassified soil metagenome); led to D67 |
| Layer E round 2 | D67 on unseen studies | 49 runs | **failed: 7 wrong at high**, all true isolates called metagenome or amplicon (D67's own target held: nothing wrongly called isolate); led to D73 |
| Layer E round 3 | D73 on unseen studies | 50 runs | **failed: 4 wrong at high** (3 archaea, 1 phage); D73 prevented 6 others, and cost 6 correct metagenomes their high confidence |
| Layer E round 4 | D86, plus library structure (D78), rRNA (D81) and RNA starts (D85), on unseen studies | 74 runs | A (type) **0 wrong at high**, C 7/8 bisulfite found; **B failed: 1 false bisulfite flag** (no-signal poly-G reads); led to D90 |
| Layer E round 5 | D90 on unseen studies, with tiny two-colour runs on purpose | 40 runs | A 0 wrong at high, B 0 false flags; **C failed: bisulfite found in 11 of 14** (3 runs show no conversion in the reads); D inconclusive; led to the `library` column (D93) |
| Layer E round 6 | D93 on unseen studies | 50 runs | **A, B, C met** (bisulfite found in 14 of 16); D inconclusive (too few G-dominated tiny runs) |
| Layer E round 7 | G-dominated tiny runs, found by a rule fixed before looking | 12 runs | **B and D met**: every bisulfite pass mark has now passed on unseen data |

Along the way validation found: a silent failure in a dependency (seqkit
reports success on a truncated gzip), two runs whose ENA instrument labels
are wrong, a full-size Kraken2 database that files one E. coli lineage
under *K. pneumoniae*, and a taxonomy change (NCBI's 2024 virus
reorganisation) that broke a rule on real data while synthetic tests passed.

## Known limitations

- **Libraries (W86):** nothing is detected from the reads for ATAC, ChIP, capture,
  Hi-C, plate-based single-cell or the other refused kinds, so a blank or wrong
  declaration is caught only where the contradiction rules above say; a blank
  library still gets the nearest pipeline named, shown only as `possible` with
  the assumption stated. The list of values comes from the planned scope, not a
  survey of protocols, so some protocols fall under `other`. There are no values
  for pooled-population sequencing, spike-in designs or virus-particle
  enrichment, and native nanopore methylation is declared `shotgun`, so
  methylation is not offered for it. QC limits and verdicts do not depend on the
  library (a declared ATAC or small-RNA library may be judged by limits made for
  other libraries; very short reads are called index reads), and a declared
  `marker_gene` is not yet exempt from the amplicon exemptions (declare
  `sample_type = amplicon` too). With the contamination screen off the reads
  cannot contradict `marker_gene` or `viral_amplicon` at all, and small
  eukaryotes are still sent to the bacterial assembler, though only as
  `possible`. Fragmented one-organism marker-gene amplicons can still be flagged
  as contradicting `marker_gene` when the composition calls them an isolate at
  high confidence. The wrong routes were tested with made-up triage results,
  not real reads, and the claims of each nf-core pipeline about the libraries it
  accepts were not checked against its documentation. These rules are new and
  were not part of any validation round.

- **Platforms:** PacBio CLR, Ion Torrent, Ultima and older platforms are not
  QC'd. Without read names, an MGI or Element run can only be called a
  short-read platform at medium confidence.
- **Inputs:** raw signal (FAST5/POD5), BCL run folders and SRA files are
  named and refused with the conversion to do first. Index (I1/I2) files
  are recognised but not used. The next-pipeline samplesheet cannot be
  written for a `fastq_dir` folder, for nf-core/ampliseq with several files
  per sample, or for interleaved or FASTA reads (the advice says what to do
  first).
- **Sample kinds:** this suite is for microbial data. A sample declared human
  gets no suggested analysis; nothing is inferred from the reads. **Triage
  cannot reliably recognise human samples:** without a declaration or a Kraken2
  database it cannot know a sample is human and may offer it a microbial
  pipeline, and a mostly human sample is only marked UNCERTAIN, which also
  covers a microbial sample with many human reads or an organism the database
  lacks. A declared metagenome or marker-gene library is taken as microbial data
  however much host DNA it holds. Bisulfite-converted reads classify poorly, so
  a human methylation library may be missed. Eukaryotes need `target_taxid` (D76); a eukaryote missing from the Kraken2 database cannot be checked for
  contamination. Plate-based single-cell (Smart-seq), Hi-C and ChIP/ATAC
  libraries are not recognised; RRBS and EM-seq cannot be told from WGBS.
  Long-read amplicons cannot be recognised from the reads.
- **Sample type:** an organism the Kraken2 database knows poorly (archaea,
  novel bacteria, some phages) can look like a metagenome: its reads scatter
  across many species and genera. Since D86 a metagenome call is high only
  when the reads themselves (k-mer recurrence and GC spread, no database)
  also look like many genomes. This was confirmed by pre-registered rounds 4-6
  (no wrong type call at high confidence on unseen data), at a cost: some
  isolates of poorly known organisms are called metagenome at medium
  confidence. Declare `sample_type` when you know it.
- **Without a Kraken2 database** isolate and metagenome cannot be told apart.
  seq-resistome accepts a declared metagenome only when the reads rule out an
  amplicon (short reads; `type_code` `screen_off_not_amplicon`). A later version
  should accept any declared metagenome, with a warning.
- **Contamination:** species level only (another strain of the same species
  is invisible); same-genus contamination is under-estimated on short reads;
  estimates depend on the Kraken2 database (see layer D).
- **Thresholds** are provisional defaults, each labelled as such in
  `assets/metric_guide.tsv`.

## How this was built

seq-triage was built by Macaulay Winter with
[Claude Code](https://claude.com/claude-code) as a coding assistant; commits
it wrote carry a `Co-Authored-By: Claude` line. The design decisions and
their reasons are recorded as they were made in [CLAUDE.md](CLAUDE.md)
(D1-D98), including every rule that validation overturned and every CI
failure and how it was fixed.

## Roadmap

**v0.1**

- [x] Reproducible launch environment (`environment.yml` + lockfile)
- [x] Configuration, resource labels and retry policy
- [x] Parameter validation
- [x] Samplesheet validation and metadata screening
- [x] Platform and layout detection with confidence levels
- [x] Routed QC (fastp + FastQC, NanoPlot) and MultiQC
- [x] Triage summary report: QC metrics judged and explained, `molecule` column for RNA
- [x] `-profile test` on small public data, run in GitHub Actions
- [x] Validation round 1: 40 public runs + 29 damaged samples, all pass marks met
- [x] PacBio, MGI/DNBSEQ and Element recognised and named
- [x] Validation round 2 (115 runs, whole-ENA draw) and round 3 (54 runs, testing the rule round 2 led to)

**v0.2.0**

- [x] BAM, SAM and CRAM input; plain, `.bz2`, `.xz`, `.zst` and FASTA reads (D55, D69, D79)
- [x] Several files per sample: lanes and nanopore barcode folders (D75)
- [x] QC for MGI/DNBSEQ, Element and PacBio HiFi (D64, D69)
- [x] Library structure from the reads: index, 10x single-cell, bisulfite, interleaved (D78)
- [x] Isolate / metagenome / amplicon from the reads (D65-D74, D84): layer E rounds 1-3 did not meet their mark; the revised rule (D86) met it in rounds 4-6
- [x] Contamination screen (D41), evaluated in layer D: the all-samples mark was not met; declared targets (D76; analysis of human samples since removed)
- [x] rRNA share of RNA samples (D81); genome size and depth of coverage (D80)
- [x] Next nf-core pipeline with a ready-to-fill samplesheet (D66), and the analysis menu (D82)
- [x] Linked samples: hybrid assembly, RNA/DNA pairs (D83)

**v0.3.0 (in progress)**

- [x] One genome or many from the reads (k-mer recurrence, GC spread), validated in layer E rounds 4-6 (D86)
- [x] Bisulfite libraries recognised, and declared with `library`, validated in layer E rounds 4-7 (D90, D93, D94)
- [x] Comparative genomics across the batch: nf-core/pathogensurveillance (D89)
- [x] Study metadata and the column guide (D95), with control samples (`sample_control`, D97)
- [x] Known human pathogens flagged in the contamination screen, information only (D96)

**Next**

- Contamination accuracy: same-genus contamination on short reads and another strain of the same species (layer D: not met; sylph tried and not adopted, D99). Kept as a documented limit for now, for the limitations sweep below
- QC for declared Ion Torrent samples
- A validation round for depth of coverage (D80) and the rRNA limits (D81)
- **Limitations sweep:** once suite v1 is complete, every outstanding limitation in [Known limitations](#known-limitations) is revisited, to make the pipelines as universal as possible

### The seq- suite: where it is going

seq-triage is the first step of a planned family of pipelines for **microbial sequencing data**. It reads your data, works out what kind of sample it is where the reads allow, and suggests which analyses suit it.

**Scope: microbial applications, for now.** Analysis of human sequencing data is outside the scope of this suite, and no human analysis is planned. A sample declared as human gets no suggested analysis; one that is merely mostly human is marked UNCERTAIN, and a declared metagenome or marker-gene library that is mostly human is kept, at most `possible`, with a reminder to remove the human reads first. Triage cannot reliably recognise human samples. Human reads inside microbial samples, such as a gut or skin metagenome, are a different matter: seq-resistome removes the host reads it detects (human by default) before counting. seq-triage reports the human share when given a Kraken2 database, but does not remove any reads.

**Today (alpha)**

| Part | What it does | Status |
|---|---|---|
| seq-triage | Checks the reads, suggests the kind of sample, marks analyses `ready`, `possible` or `not now` | Tested on public data in pre-registered rounds; some marks passed, some did not (see [Validation](#validation)) |
| seq-resistome | Counts antibiotic resistance genes in short-read shotgun metagenomes | v0.1.0: the default protein mode passed its final round, on simulated reads only; DNA mode did not pass |
| seqcompendium | Compares count tables between groups and over time | Not validated; not for real analyses yet |

seq-resistome can read seq-triage's results. Passing seq-resistome's results to seqcompendium is still being tested and is not available yet. Leave RNA samples out of seq-resistome: it treats them as DNA.

**Next**

- **v1 (open beta):** these three parts working together, with every pre-registered check passed, no known crash or silently wrong result, and every known limitation listed.
- **v1.1:** RNA from microbial communities (metatranscriptomics). Until then, no part of the suite analyses RNA itself.

**Longer-term aims (not started; no order or dates)**

Comparative genomics of whole genomes; marker genes (16S, ITS); RNA-seq of a single microbial organism; viruses and phages; plasmids and mobile elements; fungi and other microbial eukaryotes; strain tracking and transmission; gene-phenotype association; experimental evolution; transposon insertion sequencing; absolute abundance (spike-ins, qPCR, cell counts); phenotype tables (MIC, growth curves); several data types on the same samples; microbial single-cell and methylation; further metagenomic analyses. Metabolomics and proteomics would come last.

The aim is to take data from Illumina, PacBio and Oxford Nanopore instruments.

Where our own pipelines do not cover an analysis, seq-triage suggests an nf-core pipeline if one is set up. Otherwise it says that nothing suitable is set up.

Status and scope may change; a listed item is an aim, not a promise.

## Data policy

No real research data is stored in this repository. Test data comes from
public sources and is referenced by URL. `.gitignore` blocks sequencing file
formats anywhere in the tree as a second safeguard.

**Human reads can identify a person, so treat them as sensitive.** seq-triage never publishes reads: its
results hold counts, QC numbers and species names only. The work folder
does hold copies of the reads while it runs, so keep it, like the input,
where your data-protection rules allow, and delete it after the run.

### Repository guard

A pre-commit hook refuses any commit that holds sequencing data (by file
type or by content), a file over 1 MB, an HPC account or cluster path, or a
non-noreply author email. Turn it on once per clone:

```bash
git config core.hooksPath .githooks
```

Add your own private strings (account names, usernames), one per line, to
`.githooks/private_patterns.txt`; that file is git-ignored. CI runs the same
check on every tracked file, in case the hook was skipped.

`main` is protected: GitHub refuses a merge until every CI check has passed
(a check skipped because a pull request changes only documentation counts as
passed). To wait for the checks and merge in one step:

```bash
bash .githooks/merge_when_green.sh <PR number>
```

## Citations

If you use seq-triage, please cite the tools it is built on, listed in
[CITATIONS.md](CITATIONS.md).

## Author

Macaulay Winter ([@MacaulayWinter](https://github.com/MacaulayWinter))

## Licence

[MIT](LICENSE)
