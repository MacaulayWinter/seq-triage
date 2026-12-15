#!/usr/bin/env Rscript
# Test for bin/recommend.R (D66)
#
# Synthetic triage results: one sample per rule in assets/downstream_pipelines.tsv
# and one per "no recommendation" reason. Checks each sample's recommendation,
# that every recommended pipeline gets samplesheet.csv, params.yaml and
# README.md, and that values only the user knows are FILL_IN. The outputs are
# kept in <out_dir> (argument, optional) so CI can validate each samplesheet
# against that pipeline's own schema (tests/recommend/check_schemas.py).
#
# Run from the repository root:
#   Rscript tests/recommend/test_recommend.R [out_dir]

args <- commandArgs(trailingOnly = TRUE)
out  <- if (length(args)) args[1] else file.path(tempdir(), "recommendations")
tmp  <- tempfile("rec_"); dir.create(tmp)
wt   <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")

#        sample        verdict  routed_by   platform  decl_type    det_type     conf    molecule flags                 dominant                                                  bam  expected
cases <- read.table(header = TRUE, sep = "|", strip.white = TRUE, stringsAsFactors = FALSE, na.strings = "", text = "
sample        | verdict   | routed_by | platform | decl_type  | det_type   | conf      | molecule | flags            | dominant                                               | bam | expected
ILM_ISOLATE   | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
ONT_ISOLATE   | WARN      | detected  | ont      | isolate    | isolate    | medium    |          |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
ILM_META      | WARN      | detected  | illumina |            | metagenome | high      | dna      |                  | Bacteroides uniformis (20.0%)                          |     | nf-core/taxprofiler
ONT_META      | WARN      | declared  | ont      | metagenome | metagenome | medium    | dna      |                  | Bacteroides uniformis (20.0%)                          |     | nf-core/taxprofiler
ILM_16S       | PASS      | detected  | illumina | amplicon   | amplicon   | high      | dna      |                  | Escherichia coli / Shigella (30.0%)                    |     | nf-core/ampliseq
ILM_SC2       | WARN      | detected  | illumina | amplicon   | amplicon   | high      | rna      |                  | Severe acute respiratory syndrome coronavirus 2 (99%)  |     | nf-core/viralrecon
ILM_RNA       | PASS      | detected  | illumina | isolate    | uncertain  | uncertain | rna      |                  | Pseudomonas aeruginosa (98.0%)                         |     | nf-core/rnaseq
ILM_SC2_NEWNAME | WARN    | detected  | illumina | amplicon   | amplicon   | high      | dna      |                  | Betacoronavirus pandemicum (100.0% of species-level reads, Bracken) |     | nf-core/viralrecon
ILM_MUMPS     | WARN      | detected  | illumina | amplicon   | amplicon   | high      | rna      |                  | Orthorubulavirus parotitidis (100.0% of species-level reads, Bracken) |   | none
DNB_ISOLATE   | PASS      | detected  | dnbseq   | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
DNB_META      | WARN      | detected  | dnbseq   | metagenome | metagenome | high      | dna      |                  | Bacteroides uniformis (20.0%)                          |     | nf-core/taxprofiler
ELEMENT_META  | WARN      | detected  | element  | metagenome | metagenome | high      | dna      |                  | Bacteroides uniformis (20.0%)                          |     | none
FAILED        | FAIL      | detected  | illumina | isolate    | isolate    | high      | dna      |                  |                                                        |     | none
BAM_INPUT     | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  |                                                        | yes | none
CONFLICT      | WARN      | detected  | illumina | isolate    | amplicon   | high      | dna      | TYPE_CONTRADICTS |                                                        |     | none
NO_TYPE       | WARN      | detected  | illumina |            | uncertain  | uncertain | dna      |                  |                                                        |     | none
ONT_AMPLICON  | WARN      | detected  | ont      | amplicon   | isolate    | medium    | dna      |                  | Severe acute respiratory syndrome coronavirus 2 (99%)  |     | none
AMP_NO_SCREEN | PASS      | detected  | illumina | amplicon   | amplicon   | high      | dna      |                  |                                                        |     | nf-core/ampliseq
PB_ISOLATE    | WARN      | detected  | pacbio   | isolate    | isolate    | medium    | dna      |                  | Escherichia coli (99.0%)                               |     | none
META_RNA      | WARN      | detected  | illumina | metagenome | metagenome | high      | rna      |                  | Bacteroides uniformis (20.0%)                          |     | none
LANES_ISOLATE | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
LANES_META    | WARN      | detected  | illumina | metagenome | metagenome | high      | dna      |                  | Bacteroides uniformis (20.0%)                          |     | nf-core/taxprofiler
LANES_16S     | PASS      | detected  | illumina | amplicon   | amplicon   | high      | dna      |                  | Escherichia coli / Shigella (30.0%)                    |     | none
DIR_ONT       | WARN      | detected  | ont      | isolate    | isolate    | medium    | dna      |                  | Escherichia coli (99.0%)                               |     | none
HUMAN_WGS     | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Homo sapiens (99.0%)                                   |     | nf-core/sarek
LANES_HUMAN   | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Homo sapiens (99.0%)                                   |     | nf-core/sarek
YEAST_ISOLATE | WARN      | detected  | illumina | isolate    | uncertain  | uncertain | dna      |                  | Escherichia coli (60.0%)                               |     | none
SC_10X        | PASS      | detected  | illumina |            | uncertain  | uncertain |          | BARCODE_READ     |                                                        |     | nf-core/scrnaseq
METHYL_WGBS   | PASS      | detected  | illumina |            | uncertain  | uncertain | dna      | BISULFITE        |                                                        |     | nf-core/methylseq
METHYL_DECLARED | PASS    | detected  | illumina |            | uncertain  | uncertain | dna      |                  |                                                        |     | nf-core/methylseq
INTERLEAVED_ISO | PASS    | detected  | illumina | isolate    | isolate    | high      | dna      | INTERLEAVED      | Escherichia coli (99.0%)                               |     | none
INDEX_MATE_ISO | WARN     | detected  | illumina | isolate    | isolate    | high      | dna      | INDEX_READ_AS_MATE | Escherichia coli (99.0%)                             |     | none
FASTA_READS   | WARN      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | none
HYB_ILM       | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
HYB_ONT       | PASS      | detected  | ont      | isolate    | isolate    | medium    | dna      |                  | Escherichia coli (98.0%)                               |     | nf-core/bacass
HYB_BAD_ILM   | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
HYB_BAD_ONT   | PASS      | detected  | ont      | isolate    | isolate    | medium    | dna      |                  | Klebsiella pneumoniae (97.0%)                          |     | nf-core/bacass
ELEMENT_ISOLATE | PASS    | detected  | element  | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | nf-core/bacass
PLAIN_FQ_ISO  | PASS      | detected  | illumina | isolate    | isolate    | high      | dna      |                  | Escherichia coli (99.0%)                               |     | none
")
summ <- data.frame(sample = cases$sample, verdict = cases$verdict, routed_by = cases$routed_by,
                   detected_platform = cases$platform, declared_platform = cases$platform,
                   declared_type = cases$decl_type, detected_type = cases$det_type, type_confidence = cases$conf,
                   declared_molecule = cases$molecule, detection_flags = cases$flags,
                   detected_layout = ifelse(cases$sample == "INTERLEAVED_ISO", "interleaved", "paired"),
                   declared_target = ifelse(cases$sample %in% c("HUMAN_WGS", "LANES_HUMAN"), "9606", ""),
                   # W86: every case declares its library (an undeclared one never shows `ready`), except
                   # ONT_META, which stays blank to check that it shows `possible` with the assumption said.
                   # D93: METHYL_DECLARED has no conversion visible in the reads.
                   declared_library = ifelse(cases$sample == "METHYL_DECLARED", "bisulfite",
                                      ifelse(cases$sample %in% c("ILM_16S", "AMP_NO_SCREEN", "LANES_16S", "ONT_AMPLICON"), "marker_gene",
                                      ifelse(cases$sample %in% c("ILM_SC2", "ILM_SC2_NEWNAME", "ILM_MUMPS"), "viral_amplicon",
                                      ifelse(cases$sample %in% "SC_10X", "single_cell_rna",
                                      ifelse(cases$sample %in% c("METHYL_WGBS", "ONT_META"), "", "shotgun"))))))
has_dom <- !is.na(cases$dominant)
viral   <- grepl("coronavirus|Betacoronavirus|Orthorubulavirus", cases$dominant)
mets <- rbind(data.frame(sample = cases$sample[has_dom], metric = "dominant_species", value = cases$dominant[has_dom]),
              data.frame(sample = cases$sample[has_dom], metric = "viral_fraction",
                         value = ifelse(viral[has_dom], "100.0%", "0.10%")),
              # D76: a yeast-like isolate: few classified reads are bacterial.
              data.frame(sample = "YEAST_ISOLATE", metric = "bacterial_fraction", value = "2.0%"),
              # W86: a bacterial share is needed for `ready` on a bacterial assembly (the screen ran and saw bacteria).
              data.frame(sample = cases$sample[grepl("^Escherichia|^Klebsiella", cases$dominant) & cases$sample != "YEAST_ISOLATE" & cases$decl_type == "isolate"],
                         metric = "bacterial_fraction", value = "98.0%"),
              # D80: depth of coverage for two isolates.
              data.frame(sample = c("ILM_ISOLATE", "DNB_ISOLATE"), metric = "depth_of_coverage", value = c("8.2x", "64.0x")))
paired <- cases$platform %in% c("illumina", "dnbseq", "element")
sheet <- data.frame(sample = cases$sample,
                    fastq_1 = ifelse(is.na(cases$bam), sprintf("/data/%s_R1.fastq.gz", cases$sample), ""),
                    fastq_2 = ifelse(is.na(cases$bam) & paired, sprintf("/data/%s_R2.fastq.gz", cases$sample), ""),
                    bam = ifelse(is.na(cases$bam), "", sprintf("/data/%s.bam", cases$sample)), fastq_dir = "")
# D75: LANES_* samples have a second lane (a second row); DIR_ONT is a folder.
lanes <- sheet[startsWith(sheet$sample, "LANES_"), ]
lanes$fastq_1 <- sub("_R1", "_L002_R1", lanes$fastq_1); lanes$fastq_2 <- sub("_R2", "_L002_R2", lanes$fastq_2)
sheet <- rbind(sheet, lanes)
sheet[sheet$sample == "DIR_ONT", c("fastq_1", "fastq_dir")] <- c("", "/data/fastq_pass/barcode01")
sheet[sheet$sample == "FASTA_READS", c("fastq_1", "fastq_2")] <- c("/data/FASTA_READS_R1.fasta.gz", "/data/FASTA_READS_R2.fasta.gz")
sheet[sheet$sample == "PLAIN_FQ_ISO", c("fastq_1", "fastq_2")] <- c("/data/PLAIN_FQ_ISO_R1.fastq", "/data/PLAIN_FQ_ISO_R2.fastq")
# D83: groups. A short + long pair of one E. coli (G1); a pair that looks like
# two species (G2); an RNA and a DNA metagenome of one sample (G3).
sheet$group <- c(HYB_ILM = "G1", HYB_ONT = "G1", HYB_BAD_ILM = "G2", HYB_BAD_ONT = "G2", META_RNA = "G3", ILM_META = "G3")[sheet$sample]
sheet$group[is.na(sheet$group)] <- ""
wt(summ, file.path(tmp, "summary.tsv")); wt(mets, file.path(tmp, "metrics.tsv"))
write.csv(sheet, file.path(tmp, "samplesheet.csv"), row.names = FALSE, quote = FALSE)
unlink(out, recursive = TRUE)
status <- system2("Rscript", c("--vanilla", "bin/recommend.R", file.path(tmp, "summary.tsv"), file.path(tmp, "metrics.tsv"),
                               file.path(tmp, "samplesheet.csv"), "assets/downstream_pipelines.tsv", out))
if (status != 0) stop("recommend.R exited with status ", status)

rec <- read.delim(file.path(out, "recommendations.tsv"), colClasses = "character", na.strings = "")
res <- data.frame(case = cases$sample, got = rec$pipeline[match(cases$sample, rec$sample)], expected = cases$expected)
# Every recommended pipeline: three files, FILL_IN where the user must decide.
for (rl in unique(rec$rule[rec$pipeline != "none"])) {
  d <- file.path(out, rl)
  ok <- all(file.exists(file.path(d, c("samplesheet.csv", "params.yaml", "README.md"))))
  res <- rbind(res, data.frame(case = paste0("FILES_", rl), got = if (ok) "3 files" else "missing", expected = "3 files"))
}
# One folder per rule, so short- and long-read bacass each run as they are.
for (k in c("short", "long")) {
  y <- readLines(file.path(out, paste0("bacass_", k), "params.yaml"))
  res <- rbind(res, data.frame(case = paste0("BACASS_", toupper(k), "_ASSEMBLY_TYPE"),
                               got = if (any(y == sprintf("assembly_type: %s", k))) k else "wrong", expected = k))
}
fill <- function(p, key) any(grepl(sprintf("^%s: FILL_IN$", key), readLines(file.path(out, p, "params.yaml"))))
# Free-text values must NOT be written as a live FILL_IN (ampliseq would run
# with the "primer" FILL_IN); they appear commented out, so ampliseq stops.
for (key in c("FW_primer", "RV_primer")) {
  y <- readLines(file.path(out, "ampliseq", "params.yaml"))
  ok <- !any(grepl(sprintf("^%s:", key), y)) && any(grepl(sprintf("^# %s: ", key), y))
  res <- rbind(res, data.frame(case = sprintf("COMMENTED_ampliseq_%s", key), got = if (ok) "commented" else "live", expected = "commented"))
}
checks <- list(c("viralrecon", "primer_set"),
               c("rnaseq", "fasta"), c("taxprofiler", "databases"))
for (k in checks) res <- rbind(res, data.frame(case = sprintf("FILL_IN_%s_%s", k[1], k[2]),
                                               got = if (fill(k[1], k[2])) "FILL_IN" else "set", expected = "FILL_IN"))
# D75: a sample in two lanes is two rows in bacass's and taxprofiler's
# samplesheets (taxprofiler: one run_accession per row).
bs <- read.csv(file.path(out, "bacass_short", "samplesheet.csv"), colClasses = "character")
res <- rbind(res, data.frame(case = "LANES_BACASS_TWO_ROWS", got = as.character(sum(bs$ID == "LANES_ISOLATE")), expected = "2"))
tp <- read.csv(file.path(out, "taxprofiler", "samplesheet.csv"), colClasses = "character")
res <- rbind(res, data.frame(case = "LANES_TAXPROFILER_RUNS", got = paste(tp$run_accession[tp$sample == "LANES_META"], collapse = ","),
                             expected = "LANES_META_1,LANES_META_2"))
am <- read.csv(file.path(out, "ampliseq", "samplesheet.csv"), colClasses = "character")
res <- rbind(res, data.frame(case = "LANES_NOT_IN_AMPLISEQ", got = as.character(sum(am$sample == "LANES_16S")), expected = "0"))
# D76: sarek gets one row per lane, lanes distinct (its uniqueEntries).
sk <- read.csv(file.path(out, "sarek", "samplesheet.csv"), colClasses = "character")
res <- rbind(res, data.frame(case = "SAREK_LANES", got = paste(sk$lane[sk$sample == "LANES_HUMAN"], collapse = ","), expected = "L1,L2"))
res <- rbind(res, data.frame(case = "SAREK_UNIQUE_ENTRIES", got = as.character(!anyDuplicated(sk[, c("patient", "sample", "lane")])), expected = "TRUE"))
for (k in list(c("scrnaseq", "fasta"), c("scrnaseq", "gtf"), c("methylseq", "fasta")))
  res <- rbind(res, data.frame(case = sprintf("FILL_IN_%s_%s", k[1], k[2]), got = if (fill(k[1], k[2])) "FILL_IN" else "set", expected = "FILL_IN"))
res <- rbind(res, data.frame(case = "SC_10X_ASSUMES_RNA", got = as.character(grepl("RNA assumed", rec$reason[rec$sample == "SC_10X"])), expected = "TRUE"))
res <- rbind(res, data.frame(case = "FILL_IN_sarek_tools", got = if (fill("sarek", "tools")) "FILL_IN" else "set", expected = "FILL_IN"))
res <- rbind(res, data.frame(case = "DEPTH_THIN_NOTE", got = as.character(grepl("about 8x: below 30x", rec$reason[rec$sample == "ILM_ISOLATE"])), expected = "TRUE"))
res <- rbind(res, data.frame(case = "DEPTH_OK_NOTE", got = as.character(grepl("depth about 64x", rec$reason[rec$sample == "DNB_ISOLATE"]) && !grepl("below", rec$reason[rec$sample == "DNB_ISOLATE"])), expected = "TRUE"))
# D82: the analysis menu.
am <- read.delim(file.path(out, "analyses.tsv"), colClasses = "character", na.strings = "")
st <- function(id, analysis) { v <- am$status[am$sample == id & am$analysis == analysis]; if (length(v)) v[1] else "missing" }
for (k in list(c("ILM_ISOLATE", "Genome assembly and annotation", "not now"),               # 8x: too thin
               c("DNB_ISOLATE", "Genome assembly and annotation", "ready"),                 # 64x
               c("DNB_ISOLATE", "AMR and virulence genes", "ready"),
               c("ONT_ISOLATE", "Plasmids and mobile genetic elements", "possible"),        # long reads, depth unknown
               c("DNB_ISOLATE", "Plasmids and mobile genetic elements", "possible"),        # short reads: hybrid advised
               c("DNB_ISOLATE", "Comparative genomics (pangenome, core-genome phylogeny)", "ready"),  # several E. coli
               c("YEAST_ISOLATE", "Genome assembly and annotation", "not now"),             # not bacterial
               c("HUMAN_WGS", "Germline variant calling", "possible"),
               c("HUMAN_WGS", "Somatic variant calling", "not now"),
               c("ILM_META", "Taxonomic profiling", "ready"),
               c("ELEMENT_META", "Taxonomic profiling", "not now"),
               c("ILM_RNA", "Differential expression", "not now"),                          # replicates unseen
               c("META_RNA", "Activity vs abundance (RNA/DNA ratio)", "ready"),             # paired by group G3 (D83)
               c("SC_10X", "Single-cell expression (cell barcodes, UMI counts)", "ready"),
               c("METHYL_WGBS", "DNA methylation calling", "ready"),
               c("METHYL_DECLARED", "DNA methylation calling", "ready"),             # D93: declared, not seen
               c("ILM_SC2", "Viral consensus, variants and lineage", "ready"),
               c("ILM_MUMPS", "Viral consensus and variants", "not now"),
               c("FAILED", "any", "not now"),
               c("NO_TYPE", "any", "not now")))
  res <- rbind(res, data.frame(case = sprintf("MENU_%s_%s", k[1], substr(gsub("[^A-Za-z]", "", k[2]), 1, 18)), got = st(k[1], k[2]), expected = k[3]))
# W86: a blank library never shows ready, and says what was assumed.
res <- rbind(res, data.frame(case = "MENU_BLANK_LIBRARY_ONT_META_POSSIBLE", got = st("ONT_META", "Taxonomic profiling"), expected = "possible"))
res <- rbind(res, data.frame(case = "BLANK_LIBRARY_SAID", got = as.character(grepl("Assumed an ordinary shotgun or amplicon library", rec$reason[rec$sample == "ONT_META"])), expected = "TRUE"))
res <- rbind(res, data.frame(case = "MENU_EVERY_SAMPLE", got = as.character(all(summ$sample %in% am$sample)), expected = "TRUE"))
res <- rbind(res, data.frame(case = "MENU_MARKDOWN", got = as.character(file.exists(file.path(out, "analyses.md"))), expected = "TRUE"))
hy <- read.csv(file.path(out, "bacass_hybrid", "samplesheet.csv"), colClasses = "character")
res <- rbind(res, data.frame(case = "HYBRID_ONE_ROW", got = paste(hy$ID, basename(hy$R1), basename(hy$LongFastQ)), expected = "G1 HYB_ILM_R1.fastq.gz HYB_ONT_R1.fastq.gz"))
res <- rbind(res, data.frame(case = "HYBRID_RULES", got = paste(rec$rule[match(c("HYB_ILM", "HYB_ONT", "HYB_BAD_ILM", "HYB_BAD_ONT"), rec$sample)], collapse = ","),
                             expected = "bacass_hybrid,bacass_hybrid,bacass_short,bacass_long"))
res <- rbind(res, data.frame(case = "HYBRID_PARAM", got = as.character(any(readLines(file.path(out, "bacass_hybrid", "params.yaml")) == "assembly_type: hybrid")), expected = "TRUE"))
res <- rbind(res, data.frame(case = "HYBRID_MISMATCH_SAID", got = as.character(grepl("different organisms", rec$reason[rec$sample == "HYB_BAD_ILM"])), expected = "TRUE"))
res <- rbind(res, data.frame(case = "MENU_HYBRID_PLASMIDS", got = st("HYB_ILM", "Plasmids and mobile genetic elements"), expected = "ready"))
res <- rbind(res, data.frame(case = "MENU_RNA_DNA_PAIRED", got = st("META_RNA", "Activity vs abundance (RNA/DNA ratio)"), expected = "ready"))
# D89: one pathogensurveillance folder for the batch's isolates, never a
# sample's own next step.
psd <- file.path(out, "pathogensurveillance")
res <- rbind(res, data.frame(case = "PS_FILES", got = if (all(file.exists(file.path(psd, c("samplesheet.csv", "params.yaml", "README.md"))))) "3 files" else "missing", expected = "3 files"))
ps <- read.csv(file.path(psd, "samplesheet.csv"), colClasses = "character", na.strings = "")
res <- rbind(res, data.frame(case = "PS_SAMPLES", got = paste(sort(ps$sample_id), collapse = ","),
                             expected = "DNB_ISOLATE,HYB_BAD_ILM,HYB_BAD_ONT,HYB_ILM,HYB_ONT,ILM_ISOLATE,ONT_ISOLATE"))  # not lanes, Element, plain FASTQ
pv <- function(id, col) { v <- ps[[col]][ps$sample_id == id]; if (length(v) && !is.na(v)) v else "" }
for (k in list(c("DNB_ISOLATE", "sequence_type", "bgiseq"), c("ONT_ISOLATE", "sequence_type", "nanopore"),
               c("ILM_ISOLATE", "sequence_type", "illumina"), c("ONT_ISOLATE", "path_2", ""),
               c("HYB_BAD_ONT", "report_group_ids", "Klebsiella pneumoniae"), c("HYB_ILM", "description", "group G1")))
  res <- rbind(res, data.frame(case = sprintf("PS_%s_%s", k[1], k[2]), got = pv(k[1], k[2]), expected = k[3]))
rd <- readLines(file.path(psd, "README.md"))
for (k in list(c("LANES_ISOLATE", "several files"), c("ELEMENT_ISOLATE", "element is not one")))
  res <- rbind(res, data.frame(case = sprintf("PS_LEFT_OUT_%s", k[1]), got = as.character(any(grepl(k[1], rd) & grepl(k[2], rd))), expected = "TRUE"))
res <- rbind(res, data.frame(case = "PS_NOT_A_SAMPLE_RULE", got = as.character(!any(rec$rule %in% "pathogensurveillance")), expected = "TRUE"))
res <- rbind(res, data.frame(case = "PS_NO_LIVE_FILL_IN", got = as.character(!any(grepl("FILL_IN", readLines(file.path(psd, "params.yaml"))))), expected = "TRUE"))
pp <- function(id) { v <- am$pipeline[am$sample == id & am$analysis == "Comparative genomics (pangenome, core-genome phylogeny)"]; if (length(v) && !is.na(v)) v else "" }
res <- rbind(res, data.frame(case = "PS_MENU_READY", got = paste(st("DNB_ISOLATE", "Comparative genomics (pangenome, core-genome phylogeny)"), pp("DNB_ISOLATE")),
                             expected = "ready nf-core/pathogensurveillance 1.1.0"))
res <- rbind(res, data.frame(case = "PS_MENU_ONE_ISOLATE", got = paste(st("HYB_BAD_ONT", "Comparative genomics (pangenome, core-genome phylogeny)"), pp("HYB_BAD_ONT")),
                             expected = "possible nf-core/pathogensurveillance 1.1.0"))  # the only K. pneumoniae
res <- rbind(res, data.frame(case = "PS_MENU_LEFT_OUT", got = pp("ELEMENT_ISOLATE"), expected = ""))
res <- rbind(res, data.frame(case = "NOT_GZIPPED_SAID", got = as.character(grepl("not gzipped", rec$reason[rec$sample == "PLAIN_FQ_ISO"])), expected = "TRUE"))
# A reason is always given.
res <- rbind(res, data.frame(case = "EVERY_ROW_HAS_A_REASON", got = if (all(nzchar(rec$reason))) "yes" else "no", expected = "yes"))
res$result <- ifelse(res$got == res$expected, "PASS", "FAIL")
print(res, row.names = FALSE, right = FALSE)
cat(sprintf("\n%d / %d cases as expected\n", sum(res$result == "PASS"), nrow(res)))
if (any(res$result == "FAIL")) quit(status = 1)
