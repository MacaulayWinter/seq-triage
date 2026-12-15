#!/usr/bin/env Rscript
#*******************************************************************************
# recommend.R: which nf-core pipeline each ready sample should go to next,
#              with a ready-to-run samplesheet and params file (CLAUDE.md D66)
#
# WHAT IT DOES  For every sample in the triage summary, either names ONE
#               downstream pipeline (from assets/downstream_pipelines.tsv,
#               pinned versions) or says why there is none. Then writes, per
#               rule (one folder each, e.g. bacass_short and bacass_long, so
#               every folder runs as it is), a samplesheet in that pipeline's
#               own format, a params.yaml and a README with the command.
# READY MEANS   verdict PASS or WARN; platform confirmed (routed by detection,
#               or by a declaration the reads did not contradict); sample type
#               declared, or detected with high confidence (D65); no metadata
#               conflict flag; FASTQ input (no pipeline here takes BAM).
# FILL_IN       Values only the user knows (primers, databases, reference) are
#               never guessed. Where the pipeline would reject the word
#               FILL_IN (a file that must exist, a number, a fixed list), it
#               is written as `key: FILL_IN`. Free-text fields marked with !
#               in the table (ampliseq's primers) would ACCEPT it and run with
#               nonsense, so they are written commented out instead: the
#               pipeline then stops because the value is missing (checked in
#               ampliseq 2.18.0's code).
# WRITES        <outdir>/recommendations.tsv and <outdir>/<rule>/...
#
# LIBRARY       (W86) The declared `library` decides before anything else
#               (assets/library_types.tsv, one row per value):
#                 1. a value with no analysis set up (atac, exome, other, ...)
#                    -> "no suitable analysis set up", never the nearest one;
#                    even before the verdict and file-format checks;
#                 2. a declaration the reads contradict (the report's
#                    library_contradiction) -> no suggestion, review;
#                 3. marker_gene / viral_amplicon set the type to amplicon,
#                    single_cell_rna and bisulfite their own kind.
#               Blank library: nothing shows `ready` (everything is `possible`
#               and says what was assumed), except bisulfite SEEN in the reads.
#               Blank molecule, where library is shotgun or blank: the same,
#               "DNA assumed". The ONE function library_gate() is used by
#               decide() and by the analysis menu, so they cannot disagree.
#               A bacterial genome is assumed only when a contamination-screen
#               result shows bacteria (else at most `possible`), and never for
#               a genome over 20 Mb.
#
# Usage:  recommend.R <triage_summary.tsv> <triage_metrics.tsv> <samplesheet.csv> <downstream_pipelines.tsv> <outdir> [library_types.tsv]
#*******************************************************************************

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 5:6) stop("Usage: recommend.R <triage_summary.tsv> <triage_metrics.tsv> <samplesheet.csv> <downstream_pipelines.tsv> <outdir> [library_types.tsv]")
rt   <- function(f) read.delim(f, colClasses = "character", na.strings = "", quote = "", check.names = FALSE)
summ <- rt(args[1]); mets <- rt(args[2]); rules <- rt(args[4]); out <- args[5]
if (!"declared_library" %in% names(summ)) summ$declared_library <- NA_character_   # summaries before D93
for (col in c("library_source", "molecule_source", "library_contradiction", "declared_genome_size", "declared_target"))
  if (!col %in% names(summ)) summ[[col]] <- NA_character_                           # summaries before W86
lib_tab <- rt(if (length(args) == 6) args[6] else "assets/library_types.tsv")
lib_analysis <- setNames(lib_tab$analysis, lib_tab$value); lib_plain <- setNames(lib_tab$plain_name, lib_tab$value)
sheet <- read.csv(args[3], colClasses = "character", na.strings = "", check.names = FALSE, strip.white = TRUE)
for (col in c("fastq_1", "fastq_2", "bam", "fastq_dir", "group")) if (!col %in% names(sheet)) sheet[[col]] <- NA_character_
sheet$sample <- trimws(sheet$sample)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# SARS-CoV-2 under every name it has in NCBI taxonomy versions: the virus,
# its old species ("SARS-related coronavirus") and the 2023 ICTV binomial,
# "Betacoronavirus pandemicum", which the Oct 2025 Kraken2 databases use. The
# first version matched only the virus name, so validation layer E's real
# SARS-CoV-2 amplicons would have been sent to ampliseq (found 2026-10-22).
SARSCOV2 <- c("Severe acute respiratory syndrome coronavirus 2", "Severe acute respiratory syndrome-related coronavirus",
              "Betacoronavirus pandemicum")
has <- function(x) !is.na(x) & nzchar(x)
`%|%` <- function(a, b) ifelse(is.na(a), b, a)
in_list <- function(value, list) value %in% strsplit(list, ",")[[1]]

# W86 ------------------------------------------------------------------------------------
ASSUME_LIB <- "Assumed an ordinary shotgun or amplicon library; declare `library` if not."
ASSUME_MOL <- "Molecule not declared, so DNA assumed; declare `molecule` if not."
LIB_AMPLICON <- c("marker_gene", "viral_amplicon")
flags_of <- function(s) if (has(s$detection_flags)) strsplit(s$detection_flags, ",")[[1]] else character(0)
# WHAT IT DOES  The one library check, used by decide() AND the analysis menu.
# RETURNS       NULL (go on), or the sentence that is the whole answer.
# W94: the suite is for microbial data only. A declared human target (Homo
# sapiens 9606, or the genus 9605) is refused before anything else is judged.
HUMAN_TARGETS <- c("9606", "9605", "63221", "741158")   # sapiens, genus, neanderthalensis, Denisovan
# A declared metagenome or marker gene that is at least half human is kept,
# capped at `possible`, and told so: the report's sentence, or nothing.
host_note <- function(s) {
  if (!"HOST_RICH" %in% flags_of(s)) return(NULL)
  regmatches(s$type_reason, regexpr("[0-9]+% of classified reads are human\\. Remove human reads before analysis\\.", s$type_reason))
}
library_gate <- function(s) {
  if ("declared_target" %in% names(s) && s$declared_target %in% HUMAN_TARGETS)
    return(sprintf("Declared human (target_taxid %s): no suitable analysis set up: this suite covers microbial data only.%s", s$declared_target,
                   if (!s$verdict %in% "PASS") sprintf(" (Triage verdict: %s.)", s$verdict) else ""))
  # Too little recognised to say either way: no suggestion, and not called human.
  if ("type_code" %in% names(s) && s$type_code %in% "too_few_to_exclude_human")
    return(sprintf("Too few reads were recognised to tell whether this sample is human: declare target_taxid or use a fuller Kraken2 database; no suitable analysis set up until then.%s",
                   if (!s$verdict %in% "PASS") sprintf(" (Triage verdict: %s.)", s$verdict) else ""))
  # Or found mostly human by the report's Kraken2 screen.
  if ("type_code" %in% names(s) && s$type_code %in% "human_not_covered")
    return(sprintf("Found mostly human (Kraken2): no suitable analysis set up: this suite covers microbial data only.%s",
                   if (!s$verdict %in% "PASS") sprintf(" (Triage verdict: %s.)", s$verdict) else ""))
  l <- s$declared_library
  if (has(l)) {
    if (!l %in% names(lib_analysis))
      return(sprintf("Declared library '%s' is not in assets/library_types.tsv: no suitable analysis set up here.", l))
    if (lib_analysis[[l]] == "none")
      return(sprintf("Declared %s: no suitable analysis set up here.%s", lib_plain[[l]],
                     if (!s$verdict %in% "PASS") sprintf(" (Triage verdict: %s.)", s$verdict) else ""))
  }
  if (has(s$library_contradiction))
    return(paste(sub("\\s*Review this sample\\.$", "", s$library_contradiction), "Review this sample: no analysis is suggested until you have."))
  NULL
}
# WHAT IT DOES  What was ASSUMED for this sample (and so caps `ready` at `possible`).
#               Bisulfite seen in the reads was detected, not assumed.
assumed <- function(s) {
  fl <- flags_of(s); lib_blank <- !has(s$declared_library)
  seen <- lib_blank && "BISULFITE" %in% fl
  c(lib = lib_blank && !seen,
    mol = !has(s$declared_molecule) && !"U_BASES" %in% fl && !"BARCODE_READ" %in% fl && !seen &&
          (lib_blank || s$declared_library %in% "shotgun"))
}
metric_num <- function(sample, name) suppressWarnings(as.numeric(gsub("[,x%]", "", { v <- mets$value[mets$sample == sample & mets$metric == name]; if (length(v)) v[1] else NA })))
# Genome size, from the report's metric or the declared size; over 20 Mb is not a bacterium.
BIG_GENOME <- 20e6
genome_size_of <- function(s) { g <- metric_num(s$sample, "genome_size"); if (is.na(g)) g <- suppressWarnings(as.numeric(s$declared_genome_size)); g }

# WHAT IT DOES  The ONE place that decides what kind of library a sample is, for
#               decide() (the next pipeline) and kind_of() (the analysis menu), so
#               they cannot disagree. Order: the declared library (the user's
#               statement) first; then what the reads show (cell-barcode read,
#               bisulfite conversion); then the declared sample_type; then the
#               reads' own call. Whether a declared library that meets a flag of
#               another kind is a CONTRADICTION is the report's question
#               (library_contradiction), not decided here.
# medium_ok     the menu also takes a medium call that is not "amplicon"
#               (the pipeline suggestion wants high).
# RETURNS       list(type = single_cell | methylation | amplicon | isolate |
#               metagenome | NA, source = library | flag | declared | detected)
kind_type <- function(s, medium_ok = FALSE) {
  l <- if (has(s$declared_library)) s$declared_library else NA_character_
  fl <- flags_of(s)
  if (l %in% "bisulfite")        return(list(type = "methylation", source = "library"))
  if (l %in% "single_cell_rna")  return(list(type = "single_cell", source = "library"))
  if (l %in% LIB_AMPLICON)       return(list(type = "amplicon",    source = "library"))
  if ("BARCODE_READ" %in% fl)    return(list(type = "single_cell", source = "flag"))   # D78
  if ("BISULFITE" %in% fl)       return(list(type = "methylation", source = "flag"))
  if (has(s$declared_type) && s$declared_type %in% c("isolate", "metagenome", "amplicon"))
    return(list(type = s$declared_type, source = "declared"))
  # A medium "amplicon" means the reads cannot settle it (long reads, RNA with
  # uneven starts, D85), so it does not open the amplicon menu.
  if (has(s$detected_type) && (s$type_confidence %in% "high" ||
        (medium_ok && s$type_confidence %in% "medium" && s$detected_type != "amplicon")))
    return(list(type = s$detected_type, source = "detected"))
  list(type = NA_character_, source = "")
}

# WHAT IT DOES  Decides for one sample. RETURNS list(rule = row of rules or
#               NULL, reason = text).
# row: the sample's samplesheet rows (several for a sample in several
# files, D75), in samplesheet order.
decide <- function(s, row) {
  d <- decide_(s, row)
  if (is.null(d$rule) && is.null(library_gate(s)) && !has(s$declared_molecule) && "U_BASES" %in% flags_of(s))
    d$reason <- paste(d$reason, "(The reads are written with U, direct RNA, so the molecule is taken as RNA.)")
  if (is.null(library_gate(s)) && length(host_note(s))) d$reason <- paste(d$reason, host_note(s))
  d
}
decide_ <- function(s, row) {
  none <- function(why) list(rule = NULL, reason = why)
  gate <- library_gate(s)
  if (!is.null(gate)) return(none(gate))
  if (!s$verdict %in% c("PASS", "WARN"))
    return(none(sprintf("Verdict is %s: resolve the triage findings first.", s$verdict)))
  if (any(grepl("\\.(fa|fasta|fna)(\\.(gz|bz2|xz|zst))?$", c(row$fastq_1, row$fastq_2))))
    return(none("Reads given as FASTA (no quality values): the downstream pipelines take FASTQ; convert or obtain the FASTQ first."))
  # D89: the downstream pipelines' schemas take gzipped FASTQ only (checked
  # at every pinned commit; rnaseq alone also takes plain .fastq). seq-triage
  # converts other compressions for itself (D69), but the samplesheet written
  # here points at the user's own files, which would be rejected.
  fq <- c(row$fastq_1, row$fastq_2); fq <- fq[has(fq)]
  if (length(fq) && !all(grepl("\\.f(ast)?q\\.gz$", fq)))
    return(none("Reads not gzipped (plain, .bz2, .xz or .zst): the downstream pipelines take .fastq.gz; compress them first (gzip or bgzip), then point the samplesheet at the new files."))
  if (any(has(row$fastq_dir)))
    return(none("Reads given as a folder (fastq_dir): list the files in the next pipeline's samplesheet, one row each, or merge them first."))
  if (any(has(row$bam)))
    return(none("BAM input: the downstream pipelines take FASTQ. Convert first (samtools collate | samtools fastq)."))
  flags <- if (has(s$detection_flags)) strsplit(s$detection_flags, ",")[[1]] else character(0)
  conflict <- intersect(flags, c("TYPE_CONTRADICTS", "BAM_HEADER_DISAGREES"))
  if (length(conflict))
    return(none(sprintf("Metadata conflict (%s): review the sample first.", paste(conflict, collapse = ", "))))
  platform <- switch(s$routed_by, detected = s$detected_platform, declared = s$declared_platform, NA)
  if (!has(platform)) return(none("Platform not confirmed by the reads."))
  kt <- kind_type(s); type <- kt$type
  lib <- if (has(s$declared_library)) s$declared_library else NA_character_
  if (!has(type)) return(none("Sample type not declared and not detected with high confidence: declare sample_type."))
  # Single-cell libraries are almost always RNA (D78); otherwise DNA is assumed.
  # W86: reads written with U (direct RNA) prove RNA when nobody declared it.
  u_rna <- !has(s$declared_molecule) && "U_BASES" %in% flags
  molecule <- if (has(s$declared_molecule)) s$declared_molecule else if (type == "single_cell" || u_rna) "rna" else "dna"
  dom <- mets$value[mets$sample == s$sample & mets$metric == "dominant_species"]
  vir <- suppressWarnings(as.numeric(sub("%", "", mets$value[mets$sample == s$sample & mets$metric == "viral_fraction"]))) / 100
  bac <- suppressWarnings(as.numeric(sub("%", "", mets$value[mets$sample == s$sample & mets$metric == "bacterial_fraction"]))) / 100
  # D76: bacass also needs most classified reads to be bacterial when the
  # screen ran (a yeast isolate is not a job for bacass).
  gsize <- genome_size_of(s); big <- !is.na(gsize) && gsize > BIG_GENOME
  bacterial <- !big && (!length(bac) || is.na(bac) || bac >= 0.5)
  # target: SARS-CoV-2 (by name, every taxonomy version); another virus (by
  # taxonomy: most classified reads under Viruses, D67); or a cellular
  # organism/community. A mumps amplicon must not go to ampliseq, which is
  # for marker genes (layer E, 2026-10-22).
  # A declared marker gene is "not SARS-CoV-2" by declaration, so it needs no screen
  # (the report flags a mostly viral one as a contradiction, and none is suggested).
  target <- if (lib %in% "marker_gene") "other"
            else if (!length(dom) || !has(dom)) NA
            else if (any(startsWith(dom, SARSCOV2))) "sarscov2"
            else if (length(vir) && !is.na(vir) && vir >= 0.5) "virus"
            else if (length(vir) && !is.na(vir)) "other" else NA
  fits <- which(vapply(seq_len(nrow(rules)), function(i) {
    r <- rules[i, ]
    in_list(platform, r$platform) && r$sample_type == type && in_list(molecule, r$molecule) &&
      (r$target == "any" || (r$target == "sarscov2" && target %in% "sarscov2") ||
       (r$target == "not_sarscov2" && target %in% "other") ||
       (r$target == "bacterial" && bacterial))
  }, TRUE))
  # ampliseq's samplesheet takes one row per sample (its schema says so,
  # whatever its code allows), so several files must be merged first (D75).
  fits <- fits[!(rules$pipeline[fits] == "ampliseq" & nrow(row) > 1)]
  # W86: a declared marker gene goes to ampliseq only, a declared viral amplicon to viralrecon only.
  if (lib %in% "marker_gene")    fits <- fits[rules$pipeline[fits] == "ampliseq"]
  if (lib %in% "viral_amplicon") fits <- fits[rules$pipeline[fits] == "viralrecon"]
  if (lib %in% "viral_amplicon" && !length(fits))
    return(none(sprintf("Declared a tiled viral amplicon library: nf-core/viralrecon is set up here for SARS-CoV-2 only, and %s. No suitable analysis set up for this virus.",
                        if (is.na(target)) "the virus is not known without the contamination screen (--kraken2_db)" else sprintf("the most common species is %s", sub(" \\(.*$", "", dom)))))
  if (length(fits) == 0 && nrow(row) > 1 && type == "amplicon" && !target %in% c("sarscov2", "virus"))
    return(none("Several files for one sample: nf-core/ampliseq takes one row per sample, so merge the files first (cat), then use nf-core/ampliseq."))
  # D78: the files as given cannot go to the next pipeline as they are.
  if (length(fits) && s$detected_layout %in% "interleaved")
    return(none(sprintf("Interleaved FASTQ (both mates in one file): split it into R1 and R2 first (e.g. seqtk seq -1 and seqtk seq -2, or reformat.sh in= out1= out2=), then use nf-core/%s %s.",
                        rules$pipeline[fits[1]], rules$version[fits[1]])))
  if ("INDEX_READ_AS_MATE" %in% flags)
    return(none("fastq_2 looks like an index read, not R2: fix the samplesheet first."))
  if (length(fits)) {
    # D80: depth of coverage, where the next step depends on it.
    dep <- suppressWarnings(as.numeric(sub("x$", "", mets$value[mets$sample == s$sample & mets$metric == "depth_of_coverage"])))
    dep_note <- if (!length(dep) || is.na(dep) || rules$pipeline[fits[1]] != "bacass") NULL
                else if (rules$pipeline[fits[1]] == "bacass" && dep < 30) sprintf("depth about %.0fx: below 30x, so the assembly will be fragmented; more data would help", dep)
                else sprintf("depth about %.0fx", dep)
    bact_note <- if (rules$pipeline[fits[1]] == "bacass" && (!length(bac) || is.na(bac)))
                   "bacterial genome assumed: no contamination-screen result shows bacteria" else NULL
    run_note <- c(if (s$library_source %in% "run") "library declared for the whole run (--library)",
                  if (s$molecule_source %in% "run") "molecule declared for the whole run (--molecule)")
    note <- c(dep_note, bact_note, run_note,
              if (u_rna) "reads are written with U (direct RNA), so RNA"
              else if (!has(s$declared_molecule)) sprintf("molecule not declared, so %s assumed", toupper(molecule)) else NULL,
              # said only for what the reads showed: a declared library or sample_type is the user's own statement
              if (kt$source == "flag") sprintf("%s detected from the reads", c(single_cell = "single-cell library", methylation = "methylation library")[type])
              else if (kt$source == "detected") sprintf("sample type %s detected from the reads", type) else NULL)
    rnote <- rules$note[fits[1]]
    # "was recognised" says the reads showed it; when the user declared the library they did not (D102)
    if (kt$source == "library") rnote <- sub(" \\((a cell-barcode R1|one strand without C) was recognised, D78\\)", "", rnote)
    return(list(rule = rules[fits[1], ], extra = note, bact_assumed = !is.null(bact_note),
                reason = paste(c(rnote, if (length(note)) sprintf("(%s)", paste(note, collapse = "; "))), collapse = " ")))
  }
  # Known gaps, said plainly.
  if (type == "isolate" && molecule == "dna" && big)
    return(none(sprintf("Genome size about %.0f Mb is over 20 Mb: not a bacterial genome, and no pipeline for it is set up here.", gsize / 1e6)))
  if (type == "isolate" && molecule == "dna" && !bacterial)
    return(none(sprintf("Isolate whose classified reads are mostly not bacterial (bacterial: %.0f%%): no pipeline set up here for non-bacterial organisms (a eukaryote may also be missing from the Kraken2 database).", 100 * bac)))
  if (type == "amplicon" && platform != "illumina")
    return(none("Long-read amplicons: no pipeline set up here (nf-core/viralrecon expects the sequencer's barcode folders)."))
  if (type == "amplicon" && is.na(target))
    return(none("Amplicon target unknown without the contamination screen (--kraken2_db): marker gene or virus?"))
  if (type == "amplicon" && target == "virus")
    return(none(sprintf("Viral amplicon other than SARS-CoV-2 (%s): no pipeline set up here.", sub(" \\(.*$", "", dom))))
  if (type == "isolate" && platform == "pacbio")
    return(none("PacBio HiFi isolates: no pipeline set up here yet."))
  if (type == "metagenome" && platform == "element")
    return(none("Element metagenome: nf-core/taxprofiler does not list Element as a platform; nf-core/mag (assembly) does."))
  if (molecule == "rna" && type != "isolate")
    return(none(sprintf("RNA %s (e.g. metatranscriptome): no pipeline set up here yet.", type)))
  none(sprintf("No pipeline in assets/downstream_pipelines.tsv for %s / %s / %s.", platform, type, molecule))
}

# WHAT IT DOES  The "Assumed" lines of a pipeline README: every assumption made for the
#               samples in it (library, molecule, bacterial genome), each with its samples.
assumed_lines <- function(sel) {
  one <- function(field, text) { w <- vapply(sel[vapply(sel, `[[`, TRUE, field)], `[[`, "", "sample")
                                 if (length(w)) sprintf("**Assumed:** %s For: %s.", text, paste(w, collapse = ", ")) else NULL }
  l <- c(one("assumed_lib", ASSUME_LIB), one("assumed_mol", ASSUME_MOL),
         one("bact_assumed", "No contamination-screen result shows bacteria: bacterial genome assumed."))
  if (length(l)) c(l, "") else NULL
}

rows <- lapply(seq_len(nrow(summ)), function(i) {
  s   <- summ[i, ]
  row <- sheet[sheet$sample == s$sample, , drop = FALSE]
  d   <- decide(s, row)
  a   <- assumed(s)
  if (!is.null(d$rule) && a[["lib"]]) d$reason <- paste(d$reason, ASSUME_LIB)
  list(sample = s$sample, row = row, assumed_lib = !is.null(d$rule) && a[["lib"]],
       assumed_mol = !is.null(d$rule) && a[["mol"]] && !"U_BASES" %in% flags_of(s),
       bact_assumed = isTRUE(d$bact_assumed), host = host_note(s), extra = d$extra, platform = switch(s$routed_by, detected = s$detected_platform, declared = s$declared_platform, NA),
       rule = d$rule, reason = d$reason)
})

# D83: samples of one isolate sequenced on a short- and a long-read platform
# (same samplesheet `group`) are assembled together: one bacass hybrid row
# (R1, R2 and the long reads), which resolves plasmids and repeats. Only
# when both are ready for bacass on their own and look like the same
# organism (same most common species, when the screen ran).
group_of <- function(id) { g <- sheet$group[sheet$sample == id]; if (length(g) && has(g[1])) g[1] else NA_character_ }
hybrid_rule <- rules[rules$rule == "bacass_short", ][1, ]
hybrid_rule$rule <- "bacass_hybrid"; hybrid_rule$format <- "bacass_hybrid"; hybrid_rule$params <- "assembly_type=hybrid"
hybrid_rule$note <- "Hybrid assembly of short and long reads of one isolate: long reads span repeats and close plasmids, short reads correct errors."
hybrids <- list()
for (g in unique(na.omit(vapply(rows, function(r) group_of(r$sample), "")))) {
  idx   <- which(vapply(rows, function(r) group_of(r$sample) %in% g, TRUE))
  short <- idx[vapply(rows[idx], function(r) !is.null(r$rule) && r$rule$rule == "bacass_short", TRUE)]
  long  <- idx[vapply(rows[idx], function(r) !is.null(r$rule) && r$rule$rule == "bacass_long", TRUE)]
  if (length(short) != 1 || length(long) != 1) next
  # One samplesheet row each: bacass merges repeated rows of one ID, which
  # would repeat the long reads once per short-read lane.
  if (nrow(rows[[short]]$row) != 1 || nrow(rows[[long]]$row) != 1) next
  sp <- vapply(c(short, long), function(i) { v <- mets$value[mets$sample == rows[[i]]$sample & mets$metric == "dominant_species"]
                                              if (length(v) && has(v[1])) sub(" \\(.*$", "", v[1]) else NA_character_ }, "")
  if (all(!is.na(sp)) && sp[1] != sp[2]) {
    for (i in c(short, long)) rows[[i]]$reason <- paste(rows[[i]]$reason, sprintf("(group %s: the short- and long-read samples look like different organisms, %s and %s, so no hybrid assembly is advised)", g, sp[1], sp[2]))
    next
  }
  for (i in c(short, long)) {
    rows[[i]]$rule   <- hybrid_rule
    # Keep what each sample assumed or was told (library, molecule, bacterial genome, run-wide): a hybrid
    # pair must not lose them (D102).
    ex <- unique(unlist(lapply(c(short, long), function(j) rows[[j]]$extra)))
    rows[[i]]$reason <- paste(c(sprintf("%s (group %s: %s short reads + %s long reads)", hybrid_rule$note, g, rows[[short]]$sample, rows[[long]]$sample),
                                if (length(ex)) sprintf("(%s)", paste(ex, collapse = "; ")),
                                if (any(vapply(rows[c(short, long)], `[[`, TRUE, "assumed_lib"))) ASSUME_LIB), collapse = " ")
    rows[[i]]$assumed_lib <- any(vapply(rows[c(short, long)], `[[`, TRUE, "assumed_lib"))
    rows[[i]]$assumed_mol <- any(vapply(rows[c(short, long)], `[[`, TRUE, "assumed_mol"))
    rows[[i]]$bact_assumed <- any(vapply(rows[c(short, long)], `[[`, TRUE, "bact_assumed"))
  }
  hybrids[[g]] <- list(short = rows[[short]], long = rows[[long]])
}

rec <- data.frame(
  sample   = vapply(rows, `[[`, "", "sample"),
  pipeline = vapply(rows, function(r) if (is.null(r$rule)) "none" else paste0("nf-core/", r$rule$pipeline), ""),
  version  = vapply(rows, function(r) if (is.null(r$rule)) "" else r$rule$version, ""),
  rule     = vapply(rows, function(r) if (is.null(r$rule)) "" else r$rule$rule, ""),
  reason   = vapply(rows, `[[`, "", "reason"),
  stringsAsFactors = FALSE)
write.table(rec, file.path(out, "recommendations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# Samplesheets, one format per pipeline (checked against each pipeline's own
# assets/schema_input.json at the pinned commit; tests/recommend/).
NAv <- function(x) ifelse(has(x), x, "NA")
blank <- function(x) ifelse(has(x), x, "")
# One output row per samplesheet row: the pipelines that accept a sample
# in several files take repeated rows (bacass, viralrecon, rnaseq; taxprofiler
# with a different run_accession per row), checked in their code (D75).
sheet_row <- function(fmt, r) {
  f1 <- r$row$fastq_1; f2 <- r$row$fastq_2
  run <- if (nrow(r$row) > 1) sprintf("%s_%d", r$sample, seq_len(nrow(r$row))) else r$sample
  switch(fmt,
    bacass_short = data.frame(ID = r$sample, R1 = NAv(f1), R2 = NAv(f2), LongFastQ = "NA", Fast5 = "NA", GenomeSize = "NA"),
    bacass_long  = data.frame(ID = r$sample, R1 = "NA", R2 = "NA", LongFastQ = NAv(f1), Fast5 = "NA", GenomeSize = "NA"),
    taxprofiler  = data.frame(sample = r$sample, run_accession = run,
                              instrument_platform = c(illumina = "ILLUMINA", dnbseq = "DNBSEQ", ont = "OXFORD_NANOPORE",
                                                      pacbio = "PACBIO_SMRT")[[r$platform]],
                              fastq_1 = f1, fastq_2 = blank(f2), fasta = ""),
    ampliseq     = data.frame(sample = r$sample, fastq_1 = f1, fastq_2 = blank(f2)),
    viralrecon   = data.frame(sample = r$sample, fastq_1 = f1, fastq_2 = blank(f2)),
    rnaseq       = data.frame(sample = r$sample, fastq_1 = f1, fastq_2 = blank(f2), strandedness = "auto"),
    scrnaseq     = data.frame(sample = r$sample, fastq_1 = f1, fastq_2 = blank(f2)),
    methylseq    = data.frame(sample = r$sample, fastq_1 = f1, fastq_2 = blank(f2)),
    stop("unknown samplesheet format: ", fmt))
}

for (rl in unique(rec$rule[rec$pipeline != "none"])) {
  sel  <- Filter(function(r) !is.null(r$rule) && r$rule$rule == rl, rows)
  rule <- sel[[1]]$rule
  dir  <- file.path(out, rl); dir.create(dir, showWarnings = FALSE)
  ss <- if (rl == "bacass_hybrid")
          do.call(rbind, lapply(names(hybrids), function(g) data.frame(ID = g, R1 = NAv(hybrids[[g]]$short$row$fastq_1[1]),
                  R2 = NAv(hybrids[[g]]$short$row$fastq_2[1]), LongFastQ = NAv(hybrids[[g]]$long$row$fastq_1[1]), Fast5 = "NA", GenomeSize = "NA")))
        else do.call(rbind, lapply(sel, function(r) sheet_row(r$rule$format, r)))
  write.csv(ss, file.path(dir, "samplesheet.csv"), row.names = FALSE, quote = FALSE)

  fixed <- if (has(rule$params)) strsplit(rule$params, ";")[[1]] else character(0)
  if (rule$pipeline == "ampliseq" && all(vapply(sel, function(r) all(!has(r$row$fastq_2)), TRUE))) fixed <- c(fixed, "single_end=true")
  kv <- do.call(rbind, strsplit(fixed, "=", fixed = TRUE))
  fill <- if (has(rule$fill_in)) strsplit(rule$fill_in, ",")[[1]] else character(0)
  free <- endsWith(fill, "!"); fill <- sub("!$", "", fill)
  yaml <- c(sprintf("# nf-core/%s %s, written by seq-triage (recommend.R, D66).", rule$pipeline, rule$version),
            "# Replace every FILL_IN before running: the pipeline refuses to start with them.",
            "input: samplesheet.csv",
            if (length(fixed)) sprintf("%s: %s", kv[, 1], kv[, 2]),
            if (any(!free)) sprintf("%s: FILL_IN", fill[!free]),
            if (any(free)) c("# Free text, so left out until you supply it (the pipeline stops without it):",
                             sprintf("# %s: <your value>", fill[free])))
  writeLines(yaml, file.path(dir, "params.yaml"))

  readme <- c(sprintf("# nf-core/%s %s", rule$pipeline, rule$version), "",
              sprintf("Recommended by seq-triage for %d sample(s): %s.", length(sel), paste(vapply(sel, `[[`, "", "sample"), collapse = ", ")), "",
              rule$note, "",
              assumed_lines(sel),
              unlist(lapply(sel, function(r) if (length(r$host)) c(sprintf("**Before running:** %s For: %s.", r$host, r$sample), ""))),
              if (length(fill)) c(sprintf("**Fill in first** (in `params.yaml`): %s.", paste(sprintf("`%s`", fill), collapse = ", ")), "") else NULL,
              "Run from this folder:", "", "```bash",
              sprintf("nextflow run nf-core/%s -r %s -profile <docker|singularity|conda> -params-file params.yaml --outdir results", rule$pipeline, rule$version),
              "```", "",
              "File paths in `samplesheet.csv` are copied from your seq-triage samplesheet; if they are relative, run from the same folder or make them absolute.")
  writeLines(readme, file.path(dir, "README.md"))
}

# Comparative genomics of the batch (D89) ------------------------------------
# WHAT IT DOES  Writes one nf-core/pathogensurveillance folder for the whole
#               batch: every isolate ready for assembly (bacass, above) that
#               its samplesheet can take. It is not any sample's next step;
#               recommendations.tsv is unchanged. The analysis menu points to
#               it. Report groups are the most common species, so each species
#               gets its own report; samples of one `group` (D83) are the same
#               isolate and say so in `description`.
# LEAVES OUT    (checked in its schema_input.json and usage.md at the pinned
#               commit) platforms it does not list (Element); samples in
#               several files (one source of reads per sample ID); files that
#               are not gzipped FASTQ. Each is named in the README.
ps_rule <- rules[rules$rule == "pathogensurveillance", , drop = FALSE]
PS_TYPE <- c(illumina = "illumina", dnbseq = "bgiseq", ont = "nanopore")
ps_why_not <- function(r) {
  if (is.null(r$rule) || r$rule$pipeline != "bacass") return(NA_character_)
  if (!r$platform %in% names(PS_TYPE)) return(sprintf("%s is not one of its sequencing types", r$platform))
  if (nrow(r$row) != 1) return("several files for one sample (it takes one source of reads per sample): merge them first")
  if (!all(grepl("\\.f(ast)?q\\.gz$", na.omit(c(r$row$fastq_1, r$row$fastq_2))))) return("it takes gzipped FASTQ (.fastq.gz or .fq.gz)")
  ""
}
ps_reason <- setNames(vapply(rows, ps_why_not, ""), vapply(rows, `[[`, "", "sample"))
ps_ids <- names(ps_reason)[ps_reason %in% ""]
if (nrow(ps_rule) && length(ps_ids)) {
  dir <- file.path(out, "pathogensurveillance"); dir.create(dir, showWarnings = FALSE)
  sel <- Filter(function(r) r$sample %in% ps_ids, rows)
  ss <- do.call(rbind, lapply(sel, function(r) {
    sp <- mets$value[mets$sample == r$sample & mets$metric == "dominant_species"]
    sp <- if (length(sp) && has(sp[1])) sub(" \\(.*$", "", sp[1]) else NA; g <- group_of(r$sample)
    data.frame(sample_id = r$sample, path = r$row$fastq_1, path_2 = blank(r$row$fastq_2), sequence_type = PS_TYPE[[r$platform]],
               report_group_ids = if (has(sp)) gsub("[^A-Za-z0-9_ -]", "_", sp) else "",
               description = if (has(g)) sprintf("group %s", g) else "")
  }))
  write.csv(ss, file.path(dir, "samplesheet.csv"), row.names = FALSE, quote = FALSE)
  writeLines(c(sprintf("# nf-core/pathogensurveillance %s, written by seq-triage (recommend.R, D89).", ps_rule$version),
               "input: samplesheet.csv",
               "# By default it downloads the light Bakta database (~2 GB) on every run without -resume.",
               "# If you have one already, set it here instead:",
               "# bakta_db: <folder>"), file.path(dir, "params.yaml"))
  left <- ps_reason[!ps_reason %in% "" & !is.na(ps_reason)]
  writeLines(c(sprintf("# nf-core/pathogensurveillance %s", ps_rule$version), "",
               sprintf("Written by seq-triage for %d isolate(s) of this batch: %s.", length(ps_ids), paste(ps_ids, collapse = ", ")), "",
               ps_rule$note, "",
               "Samples are grouped into reports by their most common species (report_group_ids). Two samples that share a `group` are the same isolate on two platforms, so both appear in the tree.", "",
               assumed_lines(Filter(function(r) r$sample %in% ps_ids, rows)),
               if (length(left)) c("Left out (ready for assembly, but this pipeline cannot take them as they are):", "",
                                   sprintf("- %s: %s", names(left), left), "") else NULL,
               "Run from this folder:", "", "```bash",
               sprintf("nextflow run nf-core/pathogensurveillance -r %s -profile <docker|singularity|conda> -params-file params.yaml --outdir results", ps_rule$version),
               "```", "",
               "File paths in `samplesheet.csv` are copied from your seq-triage samplesheet; if they are relative, run from the same folder or make them absolute."),
             file.path(dir, "README.md"))
}
message(sprintf("Recommendations: %d of %d samples have a next pipeline (%s).", sum(rec$pipeline != "none"), nrow(rec),
                paste(unique(rec$pipeline[rec$pipeline != "none"]), collapse = ", ")))


# Analysis menu (D82) ------------------------------------------------------------
# WHAT IT DOES  For every sample, the analyses its data can support next, each
#               with a status and the reason, so the user sees the options and
#               what is missing, not only one pipeline:
#                 ready     the data supports it now
#                 possible  it can be run, with the caveat given
#                 not now   something is missing (more data, more samples,
#                           a declaration); the reason says what
#               Decided from what the triage found (type, molecule, platform,
#               library structure, depth, rRNA share, target) and from the
#               whole batch (comparative analyses need several samples).
#               Limits are provisional and stated in each reason.
# WRITES        <outdir>/analyses.tsv and <outdir>/analyses.md
metric <- function(sample, name) {
  v <- mets$value[mets$sample == sample & mets$metric == name]
  if (length(v)) v[1] else NA_character_
}
num_of <- function(x) suppressWarnings(as.numeric(gsub("[,x%]", "", x)))
dom_species <- function(sample) { v <- metric(sample, "dominant_species"); if (has(v)) sub(" \\(.*$", "", v) else NA_character_ }
SHORT <- c("illumina", "dnbseq", "element"); LONG <- c("ont", "pacbio")
kind_of <- function(s) {
  if (!is.null(library_gate(s))) return("gated")   # W86: the same check as decide()
  fl <- flags_of(s)
  t <- kind_type(s, medium_ok = TRUE)$type
  if (t %in% c("single_cell", "methylation")) return(t)
  mol <- if (has(s$declared_molecule)) s$declared_molecule else if ("U_BASES" %in% fl) "rna" else "dna"
  if (is.na(t)) return(NA_character_)
  if (mol == "rna") return(if (t == "metagenome") "metatranscriptome" else if (t == "isolate") "rna_isolate" else "amplicon")
  t
}
ready_samples <- summ[summ$verdict %in% c("PASS", "WARN"), ]
kinds <- setNames(vapply(seq_len(nrow(ready_samples)), function(i) kind_of(ready_samples[i, ]) %|% "", ""), ready_samples$sample)
iso_species <- vapply(names(kinds)[kinds == "isolate"], dom_species, "")
row_ <- function(sample, analysis, status, pipeline, reason) data.frame(sample = sample, analysis = analysis, status = status, pipeline = pipeline, reason = reason)
menu_for <- function(s) {
  id <- s$sample
  gate <- library_gate(s)   # W86: before the verdict, as in decide()
  if (!is.null(gate)) return(row_(id, "any", "not now", "", gate))
  if (!s$verdict %in% c("PASS", "WARN"))
    return(row_(id, "any", "not now", "", sprintf("Verdict is %s: resolve the triage findings first.", s$verdict)))
  k <- kind_of(s)
  platform <- switch(s$routed_by, detected = s$detected_platform, declared = s$declared_platform, s$detected_platform)
  long <- platform %in% LONG
  depth <- num_of(metric(id, "depth_of_coverage"))
  reads <- num_of(metric(id, if (long) "number_of_reads" else "total_reads"))
  rrna  <- num_of(metric(id, "rrna_fraction"))
  bac   <- num_of(metric(id, "bacterial_fraction"))
  n_of  <- function(kind) sum(kinds == kind)
  if (is.na(k))
    return(row_(id, "any", "not now", "", "Sample type not known (not declared, and not detected with confidence): declare sample_type to see the analyses it supports."))
  rrna_note <- if (!is.na(rrna) && rrna > 25) sprintf(" rRNA is %.0f%% of reads, so fewer reads describe genes; sequence deeper or improve depletion.", rrna) else ""
  switch(k,
    isolate = {
      sp <- dom_species(id); same <- if (has(sp)) sum(iso_species == sp, na.rm = TRUE) else 0
      gsz <- genome_size_of(s); big <- !is.na(gsz) && gsz > BIG_GENOME
      non_bact <- big || (!is.na(bac) && bac < 50)
      asm_status <- if (non_bact) "not now" else if (is.na(depth)) "possible" else if (depth >= 30) "ready" else if (depth >= 10) "possible" else "not now"
      asm_why <- if (big) sprintf("Genome size about %.0f Mb is over 20 Mb: not a bacterial genome; no assembler for it is set up here.", gsz / 1e6)
                 else if (non_bact) "Most classified reads are not bacterial; no assembler for non-bacterial genomes is set up here."
                 else if (is.na(depth)) "Depth unknown: declare genome_size (or target_taxid) to check it is enough (30x or more)."
                 else if (depth >= 30) sprintf("Depth about %.0fx: enough for de novo assembly.", depth)
                 else if (depth >= 10) sprintf("Depth about %.0fx: an assembly will be fragmented (30x or more is better).", depth)
                 else sprintf("Depth about %.0fx: too thin for de novo assembly; sequence more (30x or more).", depth)
      rbind(row_(id, "Genome assembly and annotation", asm_status, sprintf("nf-core/bacass 2.6.1 (%s)", if (long) "long" else "short"), asm_why),
            row_(id, "Species confirmation and typing (ANI, MLST)", if (asm_status == "not now" && !non_bact && !is.na(depth) && depth >= 5) "possible" else asm_status, "",
                 "From the assembly (e.g. fastANI, mlst), or read-based typing at lower depth."),
            row_(id, "AMR and virulence genes", if (asm_status == "ready") "ready" else if (asm_status == "possible") "possible" else "not now", "nf-core/funcscan 4.0.0 (on the assembly)",
                 if (asm_status == "ready") "On the assembled contigs (AMRFinderPlus, RGI, ABRicate)." else "Needs an assembly; with thin data genes split across contigs can be missed."),
            {
              g <- group_of(id); hyb <- !is.na(g) && g %in% names(hybrids)
              row_(id, "Plasmids and mobile genetic elements", if (hyb || (long && asm_status == "ready")) "ready" else if (asm_status == "not now") "not now" else "possible",
                   if (hyb) "nf-core/bacass 2.6.1 (hybrid)" else "",
                   if (hyb) sprintf("Short and long reads of this isolate (group %s): a hybrid assembly closes plasmids and places mobile elements.", g)
                   else if (long) "Long reads can close plasmids and resolve where mobile elements sit."
                   else "Short reads fragment plasmids and repeats; long reads of the same isolate (give both the same group) allow a hybrid assembly that resolves them.")
            },
            {
              # D89: pathogensurveillance places even one isolate among public
              # reference genomes, so a single isolate it can take is "possible".
              ps <- id %in% ps_ids
              batch <- if (same >= 3) sprintf("%d isolates of %s in this batch.", same, sp)
                       else if (!has(sp)) "A comparison within the batch needs several isolates of one species; the species is not known here (turn on the contamination screen to name it)."
                       else sprintf("A comparison within the batch needs several isolates of one species; this batch has %d of %s.", same, sp)
              why_not <- ps_reason[[id]]
              row_(id, "Comparative genomics (pangenome, core-genome phylogeny)", if (same >= 3) "ready" else if (ps) "possible" else "not now",
                   if (ps) sprintf("nf-core/pathogensurveillance %s", ps_rule$version) else "",
                   trimws(paste(batch, if (ps) "nf-core/pathogensurveillance identifies each isolate and places it among public reference genomes (folder pathogensurveillance/)."
                                else if (has(why_not)) sprintf("Not in the pathogensurveillance samplesheet: %s.", why_not) else "")))
            })
    },
    metagenome = rbind(
      row_(id, "Taxonomic profiling", if (platform == "element") "not now" else "ready", "nf-core/taxprofiler 2.0.1",
           if (platform == "element") "taxprofiler does not list Element as a platform." else "Read-based profiles (Kraken2, MetaPhlAn and others)."),
      row_(id, "Assembly and binning (MAGs)", if (is.na(reads)) "possible" else if (reads >= 5e6) "ready" else if (reads >= 1e6) "possible" else "not now", "nf-core/mag 5.5.0",
           if (is.na(reads)) "Read count unknown." else sprintf("%s reads: binning needs millions (5 million or more is a usual minimum; deeper for diverse communities).", format(reads, big.mark = ","))),
      row_(id, "Resistome (antimicrobial resistance genes)", "possible", "nf-core/funcscan 4.0.0 (on MAG contigs)", "Contig-based after assembly, or read-based mapping to a resistance database; read-based is more sensitive at low depth."),
      row_(id, "Diversity across samples (alpha, beta, differential abundance)", if (n_of("metagenome") >= 3) "ready" else "not now", "",
           sprintf("Needs several metagenomes; this batch has %d.", n_of("metagenome")))),
    amplicon = {
      dom <- metric(id, "dominant_species"); vir <- num_of(metric(id, "viral_fraction"))
      sc2 <- has(dom) && any(startsWith(dom, SARSCOV2))
      lib_ <- s$declared_library
      if (lib_ %in% "viral_amplicon" && !sc2) row_(id, "Viral consensus and variants", "not now", "", "Declared a tiled viral amplicon library: nf-core/viralrecon is set up here for SARS-CoV-2 only, and this sample is not known to be SARS-CoV-2 (the contamination screen names the species). No suitable analysis set up for this virus.")
      else if (sc2 && !lib_ %in% "marker_gene") row_(id, "Viral consensus, variants and lineage", if (platform %in% SHORT) "ready" else "possible", "nf-core/viralrecon 3.0.0", "SARS-CoV-2 amplicons: needs the primer scheme.")
      else if (!is.na(vir) && vir >= 50 && !lib_ %in% "marker_gene") row_(id, "Viral consensus and variants", "not now", "", "A viral amplicon other than SARS-CoV-2: no pipeline set up here.")
      else rbind(row_(id, "Marker-gene analysis (ASVs, taxonomy)", if (platform %in% SHORT) "ready" else "not now", "nf-core/ampliseq 2.18.0",
                      if (platform %in% SHORT) "Needs the primer sequences." else "Long-read amplicons: no pipeline set up here."),
                 row_(id, "Diversity across samples", if (n_of("amplicon") >= 3) "ready" else "not now", "", sprintf("Needs several amplicon samples; this batch has %d.", n_of("amplicon"))))
    },
    rna_isolate = rbind(
      row_(id, "Expression quantification", if (platform %in% SHORT) "ready" else "possible", "nf-core/rnaseq 3.27.0", paste0("Needs the reference genome and annotation.", rrna_note)),
      row_(id, "Differential expression", "not now", "nf-core/rnaseq 3.27.0, then DESeq2 / edgeR", "Needs biological replicates (2-3 or more per condition), which the reads cannot show.")),
    metatranscriptome = rbind(
      row_(id, "De novo metatranscriptome (genes, expression)", "possible", "nf-core/metatdenovo 1.4.1", paste0("Assembles and quantifies community transcripts.", rrna_note)),
      {
        g <- group_of(id)
        mates <- if (is.na(g)) character(0) else names(kinds)[kinds == "metagenome" & vapply(names(kinds), group_of, "") %in% g]
        row_(id, "Activity vs abundance (RNA/DNA ratio)", if (length(mates)) "ready" else if (n_of("metagenome") >= 1) "possible" else "not now", "",
             if (length(mates)) sprintf("Matched DNA metagenome in group %s: %s.", g, paste(mates, collapse = ", "))
             else if (n_of("metagenome") >= 1) "This batch also has DNA metagenomes: give each RNA sample and the DNA of the same sample one group to pair them."
             else "Needs a matched DNA metagenome of the same sample.")
      }),
    single_cell = row_(id, "Single-cell expression (cell barcodes, UMI counts)", "ready", "nf-core/scrnaseq 4.2.0", "Needs the reference genome and annotation."),
    methylation = row_(id, "DNA methylation calling", "ready", "nf-core/methylseq 4.2.0", "Needs the reference genome; say whether the library is WGBS, EM-seq or RRBS."),
    row_(id, "any", "not now", "", "No analyses set up for this kind of sample yet."))
}
# W86: what was ASSUMED caps `ready` at `possible` and says so on every line; a
# bacterial genome is assumed only when a screen result shows bacteria.
finish_menu <- function(s, m) {
  open <- m$analysis != "any"
  say <- function(m, rows, text) { m$reason[rows] <- paste(m$reason[rows], text); m$status[rows & m$status == "ready"] <- "possible"; m }
  if (any(open) && kind_of(s) %in% "isolate" && is.na(metric_num(s$sample, "bacterial_fraction")) && !is.na(kind_of(s)))
    m <- say(m, open & !grepl("not a bacterial genome", m$reason), "No contamination-screen result shows bacteria: bacterial genome assumed.")
  a <- assumed(s)
  if (a[["lib"]]) m <- say(m, open, ASSUME_LIB)
  if (a[["mol"]]) m <- say(m, open, ASSUME_MOL)
  if (is.null(library_gate(s)) && length(host_note(s))) m <- say(m, rep(TRUE, nrow(m)), host_note(s))
  if (s$library_source %in% "run") m$reason[open] <- paste(m$reason[open], "(Library declared for the whole run with --library.)")
  if (s$molecule_source %in% "run") m$reason[open] <- paste(m$reason[open], "(Molecule declared for the whole run with --molecule.)")
  m
}
menu <- do.call(rbind, lapply(seq_len(nrow(summ)), function(i) finish_menu(summ[i, ], menu_for(summ[i, ]))))
write.table(menu, file.path(out, "analyses.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
md <- c("# What can be done with each sample", "",
        "From seq-triage's findings (D82). **ready**: the data supports it now; **possible**: it can be run, with the caveat given; **not now**: something is missing, and the reason says what. Limits are provisional.", "")
for (id in unique(menu$sample)) {
  m <- menu[menu$sample == id, ]
  md <- c(md, sprintf("## %s", id), "", "| Analysis | Status | Pipeline | Why |", "|---|---|---|---|",
          sprintf("| %s | %s | %s | %s |", m$analysis, m$status, ifelse(nzchar(m$pipeline), m$pipeline, "-"), m$reason), "")
}
writeLines(md, file.path(out, "analyses.md"))
message(sprintf("Analysis menu: %d analyses ready, %d possible, %d not now, over %d samples.",
                sum(menu$status == "ready"), sum(menu$status == "possible"), sum(menu$status == "not now"), length(unique(menu$sample))))
