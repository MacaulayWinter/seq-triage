#!/usr/bin/env Rscript
# Test for the declared-library rules in bin/recommend.R (W86; design:
# triage_library_declarations_design.md, sections 2-6). Written BEFORE the code.
#
# Synthetic triage results, one made-up sample per case; recommend.R is run once
# on all of them. No real reads: the report's contradiction checks have their own
# tests (tests/triage_report); here the summary columns the report would write
# are given directly.
#
# Run from the repository root:  Rscript tests/recommend/test_library_declarations.R
tmp <- tempfile("libdecl_"); dir.create(tmp)
out <- file.path(tmp, "rec")
wt  <- function(x, f) write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
ECOLI <- "Escherichia coli (99.0%)"; SC2 <- "Severe acute respiratory syndrome coronavirus 2 (99%)"
ASSUME_LIB <- "Assumed an ordinary shotgun or amplicon library; declare `library` if not."
cs <- list()
# case(): defaults = an Illumina E. coli isolate that PASSed, 50x, bacterial, library and molecule declared.
case <- function(id, ...) {
  d <- list(sample = id, verdict = "PASS", platform = "illumina", decl_type = "isolate", det_type = "isolate", conf = "high",
            molecule = "dna", library = "shotgun", flags = "", dominant = ECOLI, target = "", depth = "50.0x", bac = "99.0%",
            viral = "0.10%", code = "", why_type = "", contradiction = "", lib_source = "", mol_source = "", gsize = "", files = "gz", group = "")
  a <- list(...); d[names(a)] <- a
  cs[[id]] <<- d
}
REFUSED <- c("targeted_amplicon", "crispr_screen", "exome", "capture", "atac", "chip", "hic", "tnseq", "small_rna", "trna",
             "ribo_seq", "single_cell_other", "spatial", "other")

# --- 1. every value: one made-up sample each ------------------------------------------------
case("V_SHOTGUN",   library = "shotgun")
case("V_MARKER",    library = "marker_gene", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = "Escherichia coli / Shigella (30.0%)", depth = "")
case("V_VIRAL_SC2", library = "viral_amplicon", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = SC2, viral = "100.0%", depth = "")
case("V_VIRAL_OTHER", library = "viral_amplicon", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "",
     dominant = "Orthorubulavirus parotitidis (100.0% of species-level reads, Bracken)", viral = "100.0%", depth = "")
case("V_SCRNA",     library = "single_cell_rna", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", flags = "BARCODE_READ", dominant = NA, depth = "", bac = "")
case("V_BISULFITE", library = "bisulfite", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = NA, depth = "", bac = "")
for (l in REFUSED)
  case(paste0("V_", toupper(l)), library = l, decl_type = if (l %in% c("targeted_amplicon", "crispr_screen", "capture")) "amplicon" else "isolate")

# --- 2. refused values: verdict and file format never hide the refusal ----------------------
case("R_ATAC_FAIL",   library = "atac", verdict = "FAIL")
case("R_ATAC_WARN",   library = "atac", verdict = "WARN")
case("R_ATAC_PLAIN",  library = "atac", files = "plain")   # reads not gzipped: still "no suitable analysis", not "compress them"
# Refused samples must not feed batch analyses: 3 shotgun E. coli isolates (comparative genomics ready) with 2 more
# declared atac, and a short + long pair of one isolate where the short one is atac (no hybrid).
# (Klebsiella, a species no other case uses: two shotgun isolates + two atac ones must count as TWO.)
KPN <- "Klebsiella pneumoniae (97.0%)"
for (k in 1:2) case(paste0("B_ISO", k), dominant = KPN)
case("B_ATAC1", library = "atac", dominant = KPN); case("B_ATAC2", library = "atac", dominant = KPN)
case("H_SHORT_ATAC", library = "atac", group = "GH"); case("H_LONG", platform = "ont", conf = "medium", group = "GH", depth = "")
# RNA/DNA pairing: a metagenome of the group declared atac does not pair with the RNA sample.
case("P_RNA", library = "shotgun", molecule = "rna", decl_type = "metagenome", det_type = "metagenome", dominant = "Bacteroides uniformis (20.0%)", group = "GP", depth = "", bac = "")
case("P_DNA_ATAC", library = "atac", decl_type = "metagenome", det_type = "metagenome", dominant = "Bacteroides uniformis (20.0%)", group = "GP", depth = "", bac = "")

# --- 3. blank library: nothing ready, assumption stated; bisulfite SEEN stays ready ---------
case("BL_ISOLATE",  library = "")
case("BL_META",     library = "", decl_type = "metagenome", det_type = "metagenome", dominant = "Bacteroides uniformis (20.0%)", depth = "", bac = "")
case("BL_BISULFITE_SEEN", library = "", decl_type = "", det_type = "uncertain", conf = "uncertain", flags = "BISULFITE", dominant = NA, depth = "", bac = "", molecule = "")
case("BL_BARCODE_SEEN", library = "", decl_type = "", det_type = "uncertain", conf = "uncertain", flags = "BARCODE_READ", dominant = NA, depth = "", bac = "", molecule = "")

# --- 4. blank molecule (question 6): only where library is shotgun or blank ------------------
case("MOL_SHOTGUN_BLANK", library = "shotgun", molecule = "")
case("MOL_SHOTGUN_DNA",   library = "shotgun", molecule = "dna")
case("MOL_MARKER_BLANK",  library = "marker_gene", molecule = "", decl_type = "", det_type = "uncertain", conf = "uncertain", dominant = "Escherichia coli / Shigella (30.0%)", depth = "")
case("MOL_BLANK_BOTH",    library = "", molecule = "")

# --- 5. the wrong routes (design section 5), each declared and blank -------------------------
HUMAN <- "Homo sapiens (99.0%)"
for (v in c("ATAC", "BLANK")) {
  lib <- if (v == "ATAC") "atac" else ""
  case(paste0("W1_HUMAN_ATAC_", v), library = lib, target = "9606", dominant = HUMAN, depth = "25.0x", bac = "0.10%")
  case(paste0("W3_PANEL_", v), library = if (v == "ATAC") "targeted_amplicon" else "", decl_type = "amplicon", det_type = "amplicon", dominant = HUMAN, bac = "0.10%", depth = "", molecule = "dna")
  case(paste0("W4_PLATE_SC_", v), library = if (v == "ATAC") "single_cell_other" else "", molecule = "rna", dominant = "Mus musculus (95.0%)", depth = "", bac = "0.10%")
  case(paste0("W5_BACT_ATAC_", v), library = lib)
}
# --- 9. human data is out of scope (W94): every library x molecule, both target taxids ------
ALL_LIB <- c("", "shotgun", "marker_gene", "viral_amplicon", "single_cell_rna", "bisulfite", REFUSED)
hid <- character(0)
for (l in ALL_LIB) for (m in c("", "dna", "rna")) {
  id <- sprintf("HU_%s_%s", if (nzchar(l)) l else "blank", if (nzchar(m)) m else "blank")
  case(id, library = l, molecule = m, target = "9606", dominant = HUMAN, depth = "30.0x", bac = "0.10%"); hid <- c(hid, id)
}
# found mostly human by Kraken2 (the report's type_code), nothing or a non-human target declared
for (k in list(list("MHR_DNA", molecule = "dna"), list("MHR_RNA", molecule = "rna", library = "shotgun"), list("MHR_SC", library = "single_cell_rna", flags = "BARCODE_READ"),
               list("MHR_METHYL", library = "bisulfite"), list("MHR_METHYL_SEEN", library = "", flags = "BISULFITE"), list("MHR_MOUSE", target = "10090", verdict = "WARN"))) {
  do.call(case, c(k[1], modifyList(list(code = "human_not_covered", dominant = HUMAN, bac = "0.10%", depth = "", decl_type = "", det_type = "uncertain", conf = "uncertain"), k[-1]))); hid <- c(hid, k[[1]])
}
for (t in c("63221", "741158")) { id <- paste0("HU_SUB_", t); case(id, target = t, dominant = HUMAN, bac = "0.10%"); hid <- c(hid, id) }
# almost nothing recognised: no suggestion, but not called human
case("FEW_RNA", code = "too_few_to_exclude_human", molecule = "rna", dominant = HUMAN, bac = "", depth = "", flags = "HOST_DOMINANT", verdict = "UNCERTAIN")
case("FEW_METHYL", code = "too_few_to_exclude_human", library = "bisulfite", dominant = HUMAN, bac = "", depth = "", flags = "HOST_DOMINANT")
# a declared metagenome that is mostly human: kept, capped, and told so
HOST_SAY <- "95% of classified reads are human. Remove human reads before analysis."
case("HR_META", decl_type = "metagenome", det_type = "metagenome", flags = "HOST_RICH", why_type = paste("Declared metagenome.", HOST_SAY), dominant = "Bacteroides uniformis (20.0%)", depth = "", bac = "")
case("HR_16S", library = "marker_gene", molecule = "", decl_type = "", det_type = "uncertain", conf = "uncertain", flags = "HOST_RICH", why_type = paste("Declared marker gene.", HOST_SAY), dominant = "Escherichia coli / Shigella (30.0%)", depth = "")
case("HU_GENUS", target = "9605", dominant = HUMAN, depth = "30.0x", bac = "0.10%"); hid <- c(hid, "HU_GENUS")
case("HU_FAILED", verdict = "FAIL", target = "9606", dominant = HUMAN, bac = "0.10%"); hid <- c(hid, "HU_FAILED")
case("HU_META", target = "9606", decl_type = "metagenome", det_type = "metagenome", dominant = HUMAN, bac = "0.10%", depth = ""); hid <- c(hid, "HU_META")
case("HU_HYB_SHORT", target = "9606", group = "GHU", dominant = HUMAN, bac = "0.10%"); case("HU_HYB_LONG", target = "9606", group = "GHU", platform = "ont", conf = "medium", dominant = HUMAN, bac = "0.10%")
hid <- c(hid, "HU_HYB_SHORT", "HU_HYB_LONG")
case("W2_HUMAN_EXOME_EXOME", library = "exome", target = "9606", dominant = HUMAN, depth = "3.0x", bac = "0.10%")
case("W2_HUMAN_EXOME_BLANK", library = "", target = "9606", dominant = HUMAN, depth = "3.0x", bac = "0.10%")
case("W6_BACT_RNA_BLANKMOL", library = "shotgun", molecule = "", dominant = "Pseudomonas aeruginosa (98.0%)", depth = "")   # RNA-seq, molecule not declared
case("W7_COMM_RNA_BLANKMOL", library = "shotgun", molecule = "", decl_type = "metagenome", det_type = "metagenome", dominant = "Bacteroides uniformis (20.0%)", depth = "", bac = "")
case("W8_HUMAN_RNA_BLANKMOL", library = "shotgun", molecule = "", target = "9606", dominant = HUMAN, depth = "5.0x", bac = "0.10%")
case("W9_DIRECT_RNA_U", library = "shotgun", molecule = "", platform = "ont", conf = "medium", flags = "U_BASES", depth = "")
case("W10_MOUSE_SCREEN_OFF", library = "shotgun", target = "10090", dominant = NA, bac = "", depth = "0.02x", gsize = "2728222451")
case("W10_MOUSE_SCREEN_ON", library = "shotgun", target = "10090", dominant = "Mus musculus (95.0%)", bac = "0.10%", depth = "0.02x", gsize = "2728222451")
case("W11_BIG_GENOME_20MB", library = "shotgun", dominant = "Saccharomyces cerevisiae (95.0%)", bac = "", depth = "10.0x", gsize = "25000000")
case("W11_SMALL_GENOME_OK", library = "shotgun", gsize = "5000000")
case("W11_SCREEN_OFF_ECOLI", library = "shotgun", dominant = NA, bac = "", depth = "50.0x")           # no screen result: bacterial assumed

# --- 6. contradictions given by the report ---------------------------------------------------
case("X_SHOTGUN_BARCODE", library = "shotgun", flags = "BARCODE_READ,LIBRARY_CONTRADICTS", verdict = "WARN",
     contradiction = "Declared an ordinary shotgun library, but the reads have a cell-barcode read (a single-cell library).")
case("X_MARKER_ISOLATE", library = "marker_gene", decl_type = "isolate", flags = "LIBRARY_CONTRADICTS", verdict = "WARN",
     contradiction = "Declared a marker-gene amplicon library, but sample_type says isolate. One of the two is wrong.")

# --- 7. run-wide declarations ---------------------------------------------------------------
case("RW_LIB_RUN", library = "shotgun", lib_source = "run", molecule = "dna", mol_source = "run")


# --- 8. second-opinion fixes (2026-12-15) ---------------------------------------------------
# (1) a declared marker gene goes to ampliseq WITHOUT the contamination screen, and also when
#     the dominant species is SARS-CoV-2 (the report flags that as a contradiction; recommend.R
#     never sends a declared marker gene to viralrecon).
case("F1_MARKER_SCREEN_OFF", library = "marker_gene", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = NA, depth = "", bac = "", viral = "")
case("F1_MARKER_SC2", library = "marker_gene", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = SC2, viral = "100.0%", depth = "", bac = "")
case("F1_VIRAL_SCREEN_OFF", library = "viral_amplicon", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", dominant = NA, depth = "", bac = "", viral = "")
# (2) a declared library meeting a barcode or bisulfite flag: ONE kind, so pipeline and menu agree
case("F2_MARKER_BISULFITE", library = "marker_gene", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", flags = "BISULFITE,LIBRARY_CONTRADICTS", dominant = "Escherichia coli / Shigella (30.0%)", depth = "", bac = "", verdict = "WARN", contradiction = "Declared a marker-gene amplicon library, but bisulfite conversion is visible in the reads.")
case("F2_MARKER_BARCODE", library = "marker_gene", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", flags = "BARCODE_READ,LIBRARY_CONTRADICTS", dominant = "Escherichia coli / Shigella (30.0%)", depth = "", bac = "", verdict = "WARN", contradiction = "Declared a marker-gene amplicon library, but the reads have a cell-barcode read (a single-cell library).")
case("F2_SCRNA_BISULFITE", library = "single_cell_rna", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", flags = "BARCODE_READ,BISULFITE,LIBRARY_CONTRADICTS", dominant = NA, depth = "", bac = "", verdict = "WARN", contradiction = "Declared a single-cell RNA library, but bisulfite conversion is visible in the reads.")
# (3a) hybrid pairs keep the assumption notes (library, molecule, bacterial genome, run-wide)
case("F3_HYB_SHORT", library = "", molecule = "", group = "GF", dominant = ECOLI, bac = "", depth = "", lib_source = "")
case("F3_HYB_LONG", library = "shotgun", molecule = "", platform = "ont", conf = "medium", group = "GF", dominant = ECOLI, bac = "", depth = "", lib_source = "run")
# (4) single_cell_rna with no barcode seen: never told a barcode was recognised
case("F4_SCRNA_NO_BARCODE", library = "single_cell_rna", decl_type = "", det_type = "uncertain", conf = "uncertain", molecule = "", flags = "", dominant = NA, depth = "", bac = "")

# --- build inputs ---------------------------------------------------------------------------
ids <- names(cs); g <- function(f) vapply(cs, function(x) if (is.na(x[[f]])) NA_character_ else as.character(x[[f]]), "")
summ <- data.frame(sample = ids, verdict = g("verdict"), routed_by = "detected", detected_platform = g("platform"), declared_platform = g("platform"),
                   declared_type = g("decl_type"), detected_type = g("det_type"), type_confidence = g("conf"), declared_molecule = g("molecule"),
                   detection_flags = g("flags"), detected_layout = "paired", declared_target = g("target"), declared_library = g("library"),
                   library_source = g("lib_source"), molecule_source = g("mol_source"), library_contradiction = g("contradiction"),
                   declared_genome_size = "", type_code = g("code"), type_reason = g("why_type"), row.names = NULL)
has_dom <- !is.na(g("dominant"))
mets <- rbind(data.frame(sample = ids[has_dom], metric = "dominant_species", value = g("dominant")[has_dom]),
              data.frame(sample = ids, metric = "viral_fraction", value = g("viral")),
              data.frame(sample = ids[g("bac") != ""], metric = "bacterial_fraction", value = g("bac")[g("bac") != ""]),
              data.frame(sample = ids[g("depth") != ""], metric = "depth_of_coverage", value = g("depth")[g("depth") != ""]),
              data.frame(sample = ids[g("gsize") != ""], metric = "genome_size", value = format(as.numeric(g("gsize")[g("gsize") != ""]), big.mark = ",", scientific = FALSE)))
ext <- ifelse(g("files") == "plain", "fastq", "fastq.gz")
sheet <- data.frame(sample = ids, fastq_1 = sprintf("/data/%s_R1.%s", ids, ext), fastq_2 = ifelse(g("platform") == "ont", "", sprintf("/data/%s_R2.%s", ids, ext)),
                    bam = "", fastq_dir = "", group = g("group"))
wt(summ, file.path(tmp, "summary.tsv")); wt(mets, file.path(tmp, "metrics.tsv")); write.csv(sheet, file.path(tmp, "samplesheet.csv"), row.names = FALSE, quote = FALSE)
st <- system2("Rscript", c("--vanilla", "bin/recommend.R", file.path(tmp, "summary.tsv"), file.path(tmp, "metrics.tsv"), file.path(tmp, "samplesheet.csv"),
                           "assets/downstream_pipelines.tsv", out, "assets/library_types.tsv"))
if (st != 0) stop("recommend.R exited with status ", st)
rec  <- read.delim(file.path(out, "recommendations.tsv"), colClasses = "character", na.strings = "")
menu <- read.delim(file.path(out, "analyses.tsv"), colClasses = "character", na.strings = "")
md   <- readLines(file.path(out, "analyses.md"))

res <- data.frame(case = character(), got = character(), expected = character(), stringsAsFactors = FALSE)
chk <- function(case, got, expected) res <<- rbind(res, data.frame(case = case, got = paste(got, collapse = " "), expected = paste(expected, collapse = " "), stringsAsFactors = FALSE))
pl   <- function(id) rec$pipeline[rec$sample == id]
why  <- function(id) rec$reason[rec$sample == id]
stat <- function(id, a) { v <- menu$status[menu$sample == id & menu$analysis == a]; if (length(v)) v[1] else "missing" }
sts  <- function(id) menu$status[menu$sample == id]
ASM <- "Genome assembly and annotation"; COMP <- "Comparative genomics (pangenome, core-genome phylogeny)"; PLAS <- "Plasmids and mobile genetic elements"

# 1. every value
chk("V_SHOTGUN_pipeline_menu", c(pl("V_SHOTGUN"), stat("V_SHOTGUN", ASM)), c("nf-core/bacass", "ready"))
chk("V_MARKER_pipeline_menu", c(pl("V_MARKER"), stat("V_MARKER", "Marker-gene analysis (ASVs, taxonomy)")), c("nf-core/ampliseq", "ready"))
chk("V_VIRAL_SC2_pipeline_menu", c(pl("V_VIRAL_SC2"), stat("V_VIRAL_SC2", "Viral consensus, variants and lineage")), c("nf-core/viralrecon", "ready"))
chk("V_VIRAL_OTHER_none", pl("V_VIRAL_OTHER"), "none")
chk("V_VIRAL_OTHER_menu_no_ampliseq", any(menu$sample == "V_VIRAL_OTHER" & grepl("Marker-gene", menu$analysis)), FALSE)
chk("V_SCRNA_pipeline_menu", c(pl("V_SCRNA"), stat("V_SCRNA", "Single-cell expression (cell barcodes, UMI counts)")), c("nf-core/scrnaseq", "ready"))
chk("V_BISULFITE_pipeline_menu", c(pl("V_BISULFITE"), stat("V_BISULFITE", "DNA methylation calling")), c("nf-core/methylseq", "ready"))
for (l in REFUSED) {
  id <- paste0("V_", toupper(l))
  chk(paste0(id, "_no_pipeline"), pl(id), "none")
  chk(paste0(id, "_says_no_suitable_analysis"), grepl("no suitable analysis set up", why(id), fixed = TRUE) && grepl("Declared", why(id), fixed = TRUE), TRUE)
  chk(paste0(id, "_one_menu_line"), c(sum(menu$sample == id), sts(id)), c(1, "not now"))
  chk(paste0(id, "_menu_says_the_same"), menu$reason[menu$sample == id] == why(id), TRUE)
  chk(paste0(id, "_no_folder"), id %in% unlist(lapply(list.dirs(out, recursive = FALSE), function(d) { f <- file.path(d, "samplesheet.csv"); if (file.exists(f)) read.csv(f, colClasses = "character")[[1]] else character(0) })), FALSE)
}
chk("V_OTHER_says_other", grepl("another kind", why("V_OTHER")), TRUE)
chk("V_EXOME_refused_for_v1", pl("V_EXOME"), "none")

# 2. refusal first; verdict mentioned; batch analyses unaffected
chk("R_ATAC_FAIL_refusal_first", grepl("^Declared", why("R_ATAC_FAIL")) && grepl("FAIL", why("R_ATAC_FAIL")), TRUE)
chk("R_ATAC_WARN_mentions_verdict", grepl("WARN", why("R_ATAC_WARN")), TRUE)
chk("R_ATAC_PLAIN_not_told_to_compress", grepl("no suitable analysis", why("R_ATAC_PLAIN")) && !grepl("compress", why("R_ATAC_PLAIN")), TRUE)
chk("B_ISO_comparative_counts_two_not_four", c(stat("B_ISO1", COMP), grepl("has 2 of Klebsiella pneumoniae", menu$reason[menu$sample == "B_ISO1" & menu$analysis == COMP])), c("possible", "TRUE"))
chk("B_ATAC_not_in_pathogensurveillance", any(grepl("B_ATAC", readLines(file.path(out, "pathogensurveillance", "samplesheet.csv")))), FALSE)
chk("H_SHORT_ATAC_no_hybrid", pl("H_LONG"), "nf-core/bacass")
chk("H_SHORT_ATAC_no_hybrid_rule", rec$rule[rec$sample == "H_LONG"], "bacass_long")
chk("P_RNA_not_paired_with_refused_dna", grepl("Matched DNA metagenome", menu$reason[menu$sample == "P_RNA" & menu$analysis == "Activity vs abundance (RNA/DNA ratio)"]), FALSE)
chk("P_RNA_activity_not_ready", stat("P_RNA", "Activity vs abundance (RNA/DNA ratio)"), "possible")

# 3. blank library
for (id in c("BL_ISOLATE", "BL_META", "BL_BARCODE_SEEN")) {
  chk(paste0(id, "_nothing_ready"), any(sts(id) == "ready"), FALSE)
  chk(paste0(id, "_assumption_in_every_menu_line"), all(grepl(ASSUME_LIB, menu$reason[menu$sample == id], fixed = TRUE)), TRUE)
  chk(paste0(id, "_assumption_in_recommendation"), grepl(ASSUME_LIB, why(id), fixed = TRUE), TRUE)
}
chk("BL_ISOLATE_pipeline_still_named", pl("BL_ISOLATE"), "nf-core/bacass")
chk("BL_ISOLATE_assembly_possible", stat("BL_ISOLATE", ASM), "possible")
chk("BL_BISULFITE_SEEN_stays_ready", c(pl("BL_BISULFITE_SEEN"), stat("BL_BISULFITE_SEEN", "DNA methylation calling")), c("nf-core/methylseq", "ready"))
chk("BL_BISULFITE_SEEN_no_assumption_text", grepl("Assumed an ordinary", why("BL_BISULFITE_SEEN")), FALSE)
chk("BL_BARCODE_SEEN_possible_not_ready", stat("BL_BARCODE_SEEN", "Single-cell expression (cell barcodes, UMI counts)"), "possible")
chk("BL_pipeline_README_says_assumption", any(grepl(ASSUME_LIB, readLines(file.path(out, "bacass_short", "README.md")), fixed = TRUE)), TRUE)
chk("BL_analyses_md_says_assumption", any(grepl(ASSUME_LIB, md, fixed = TRUE)), TRUE)

# 4. blank molecule (question 6)
chk("MOL_SHOTGUN_BLANK_assembly_possible", stat("MOL_SHOTGUN_BLANK", ASM), "possible")
chk("MOL_SHOTGUN_BLANK_says_DNA_assumed", grepl("DNA assumed", why("MOL_SHOTGUN_BLANK")), TRUE)
chk("MOL_SHOTGUN_DNA_assembly_ready", stat("MOL_SHOTGUN_DNA", ASM), "ready")
chk("MOL_MARKER_BLANK_unaffected", stat("MOL_MARKER_BLANK", "Marker-gene analysis (ASVs, taxonomy)"), "ready")
chk("MOL_BLANK_BOTH_both_assumptions", all(grepl(ASSUME_LIB, menu$reason[menu$sample == "MOL_BLANK_BOTH"], fixed = TRUE)) && all(grepl("DNA assumed", menu$reason[menu$sample == "MOL_BLANK_BOTH"])), TRUE)
chk("V_SCRNA_blank_molecule_unaffected", stat("V_SCRNA", "Single-cell expression (cell barcodes, UMI counts)"), "ready")
chk("V_BISULFITE_blank_molecule_unaffected", stat("V_BISULFITE", "DNA methylation calling"), "ready")

# 5. wrong routes: declared refused; blank never ready with the assumption stated
for (k in list(c("W3_PANEL", "ATAC"), c("W4_PLATE_SC", "ATAC"), c("W5_BACT_ATAC", "ATAC"))) {
  d <- paste0(k[1], "_ATAC"); b <- paste0(k[1], "_BLANK")
  chk(paste0(d, "_refused"), pl(d), "none")
  chk(paste0(b, "_never_ready"), any(sts(b) == "ready"), FALSE)
  chk(paste0(b, "_assumption_stated"), all(grepl(ASSUME_LIB, menu$reason[menu$sample == b], fixed = TRUE)), TRUE)
}
chk("W2_HUMAN_EXOME_declared_refused", pl("W2_HUMAN_EXOME_EXOME"), "none")
chk("W2_HUMAN_EXOME_blank_never_ready", any(sts("W2_HUMAN_EXOME_BLANK") == "ready"), FALSE)
for (id in c("W6_BACT_RNA_BLANKMOL", "W7_COMM_RNA_BLANKMOL", "W8_HUMAN_RNA_BLANKMOL")) {
  chk(paste0(id, "_never_ready"), any(sts(id) == "ready"), FALSE)
  if (id != "W8_HUMAN_RNA_BLANKMOL") chk(paste0(id, "_DNA_assumed_said"), all(grepl("DNA assumed", menu$reason[menu$sample == id])), TRUE)
}
chk("W9_DIRECT_RNA_not_bacass", pl("W9_DIRECT_RNA_U") != "nf-core/bacass", TRUE)
chk("W9_DIRECT_RNA_says_U", grepl("written with U", why("W9_DIRECT_RNA_U")) && grepl("RNA", why("W9_DIRECT_RNA_U")), TRUE)
chk("W9_DIRECT_RNA_menu_not_dna_analyses", any(menu$analysis[menu$sample == "W9_DIRECT_RNA_U"] == ASM), FALSE)
chk("W10_MOUSE_SCREEN_OFF_not_bacass", pl("W10_MOUSE_SCREEN_OFF") != "nf-core/bacass", TRUE)
chk("W10_MOUSE_SCREEN_ON_not_bacass", pl("W10_MOUSE_SCREEN_ON") != "nf-core/bacass", TRUE)
chk("W10_MOUSE_says_20Mb", grepl("20 Mb|20 million", why("W10_MOUSE_SCREEN_OFF")), TRUE)
chk("W10_MOUSE_assembly_not_now", stat("W10_MOUSE_SCREEN_OFF", ASM), "not now")
chk("W11_BIG_GENOME_20MB_not_bacass", pl("W11_BIG_GENOME_20MB") != "nf-core/bacass", TRUE)
chk("W11_BIG_GENOME_assembly_not_now", stat("W11_BIG_GENOME_20MB", ASM), "not now")
chk("W11_SMALL_GENOME_OK", c(pl("W11_SMALL_GENOME_OK"), stat("W11_SMALL_GENOME_OK", ASM)), c("nf-core/bacass", "ready"))
chk("W11_SCREEN_OFF_pipeline_named", pl("W11_SCREEN_OFF_ECOLI"), "nf-core/bacass")
chk("W11_SCREEN_OFF_assembly_at_most_possible", stat("W11_SCREEN_OFF_ECOLI", ASM), "possible")
chk("W11_SCREEN_OFF_says_bacterial_assumed", grepl("bacterial genome assumed", why("W11_SCREEN_OFF_ECOLI"), ignore.case = TRUE) &&
      any(grepl("bacterial genome assumed", menu$reason[menu$sample == "W11_SCREEN_OFF_ECOLI"], ignore.case = TRUE)), TRUE)
chk("W11_SCREEN_OFF_nothing_ready", any(sts("W11_SCREEN_OFF_ECOLI") == "ready"), FALSE)
chk("W11_SCREEN_ON_bacterial_share_ready_kept", stat("MOL_SHOTGUN_DNA", ASM), "ready")   # bacterial share 99% shown: no cap

# 6. contradictions
for (id in c("X_SHOTGUN_BARCODE", "X_MARKER_ISOLATE")) {
  chk(paste0(id, "_no_pipeline"), pl(id), "none")
  chk(paste0(id, "_reason_is_the_contradiction"), grepl(cs[[id]]$contradiction, why(id), fixed = TRUE), TRUE)
  chk(paste0(id, "_one_menu_line"), c(sum(menu$sample == id), sts(id)), c(1, "not now"))
  chk(paste0(id, "_menu_same_reason"), menu$reason[menu$sample == id] == why(id), TRUE)
}

# 7. run-wide
chk("RW_LIB_RUN_says_whole_run", grepl("declared for the whole run", why("RW_LIB_RUN")), TRUE)
chk("RW_LIB_RUN_still_ready", stat("RW_LIB_RUN", ASM), "ready")

# 8. the same check in decide() and kind_of(): for EVERY sample, "refused / contradicted" in one means the same in the other
gated_rec  <- rec$sample[rec$pipeline == "none" & grepl("^Declared .*(no suitable analysis set up|Review|review)", rec$reason)]
one_line   <- names(which(table(menu$sample) == 1)); one_line <- one_line[menu$analysis[match(one_line, menu$sample)] == "any" & menu$status[match(one_line, menu$sample)] == "not now"]
gated_menu <- one_line[vapply(one_line, function(i) grepl("^Declared", menu$reason[menu$sample == i]), TRUE)]
chk("SAME_CHECK_BOTH_PLACES_samples", sort(gated_rec), sort(gated_menu))
chk("SAME_CHECK_BOTH_PLACES_text_identical", all(vapply(gated_rec, function(i) identical(why(i), menu$reason[menu$sample == i]), TRUE)), TRUE)
chk("EVERY_SAMPLE_HAS_A_MENU_AND_A_REASON", all(ids %in% menu$sample) && all(nzchar(rec$reason)), TRUE)

# 9. human refusal
REFUSAL <- "no suitable analysis set up: this suite covers microbial data only"
hm <- menu[menu$sample %in% hid, ]
chk("HUMAN_no_pipeline_ever", paste(hid[vapply(hid, pl, "") != "none"], collapse = ","), "")
chk("HUMAN_every_reason_is_the_refusal", paste(hid[!vapply(hid, function(i) grepl(REFUSAL, why(i), fixed = TRUE), TRUE)], collapse = ","), "")
chk("HUMAN_menu_one_line_each", nrow(hm), length(hid))
chk("HUMAN_menu_any_not_now_no_pipeline", all(hm$analysis == "any" & hm$status == "not now" & !nzchar(ifelse(is.na(hm$pipeline), "", hm$pipeline)) & grepl(REFUSAL, hm$reason, fixed = TRUE)), TRUE)
chk("HUMAN_no_variant_calling_row_anywhere", any(grepl("variant calling", menu$analysis, ignore.case = TRUE)), FALSE)
chk("HUMAN_no_sarek_anywhere", any(grepl("sarek", c(rec$pipeline, menu$pipeline, list.files(out, recursive = TRUE)))), FALSE)
chk("HUMAN_failed_verdict_also_said", grepl("Triage verdict: FAIL", why("HU_FAILED")), TRUE)
tsv <- read.delim("assets/downstream_pipelines.tsv", colClasses = "character")
chk("RULES_no_sarek_no_human_target", any(tsv$pipeline == "sarek" | tsv$target == "human"), FALSE)
chk("FEW_no_suggestion_and_says_why", all(vapply(c("FEW_RNA", "FEW_METHYL"), function(i) pl(i) == "none" && grepl("Too few reads were recognised", why(i)) && !grepl("Found mostly human", why(i)) &&
      sum(menu$sample == i) == 1 && menu$status[menu$sample == i] == "not now" && menu$reason[menu$sample == i] == why(i), TRUE)), TRUE)
chk("HOST_META_still_taxprofiler", pl("HR_META"), "nf-core/taxprofiler")
chk("HOST_META_reason_says_remove", grepl(HOST_SAY, why("HR_META"), fixed = TRUE), TRUE)
chk("HOST_META_nothing_ready", any(sts("HR_META") == "ready"), FALSE)
chk("HOST_META_profiling_possible", stat("HR_META", "Taxonomic profiling"), "possible")
chk("HOST_META_every_menu_row_says_it", all(grepl(HOST_SAY, menu$reason[menu$sample == "HR_META"], fixed = TRUE)), TRUE)
chk("HOST_META_pipeline_readme_says_it", any(grepl(HOST_SAY, readLines(file.path(out, "taxprofiler", "README.md")), fixed = TRUE) & grepl("HR_META", readLines(file.path(out, "taxprofiler", "README.md")))), TRUE)

chk("HOST_16S_still_ampliseq", pl("HR_16S"), "nf-core/ampliseq")
chk("HOST_16S_reason_says_remove", grepl(HOST_SAY, why("HR_16S"), fixed = TRUE), TRUE)
chk("HOST_16S_nothing_ready", any(sts("HR_16S") == "ready"), FALSE)
chk("HOST_16S_analysis_possible", stat("HR_16S", "Marker-gene analysis (ASVs, taxonomy)"), "possible")
chk("HOST_16S_every_menu_row_says_it", all(grepl(HOST_SAY, menu$reason[menu$sample == "HR_16S"], fixed = TRUE)), TRUE)
chk("HOST_16S_pipeline_readme_says_it", any(grepl(HOST_SAY, readLines(file.path(out, "ampliseq", "README.md")), fixed = TRUE) & grepl("HR_16S", readLines(file.path(out, "ampliseq", "README.md")))), TRUE)

# 8. second-opinion fixes
chk("F1_MARKER_SCREEN_OFF_pipeline_and_menu", c(pl("F1_MARKER_SCREEN_OFF"), stat("F1_MARKER_SCREEN_OFF", "Marker-gene analysis (ASVs, taxonomy)")), c("nf-core/ampliseq", "ready"))
chk("F1_MARKER_SC2_ampliseq_not_viralrecon", pl("F1_MARKER_SC2"), "nf-core/ampliseq")
chk("F1_VIRAL_SCREEN_OFF_none_both_places", c(pl("F1_VIRAL_SCREEN_OFF"), stat("F1_VIRAL_SCREEN_OFF", "Viral consensus and variants")), c("none", "not now"))
chk("V_VIRAL_SC2_still_viralrecon", pl("V_VIRAL_SC2"), "nf-core/viralrecon")
chk("F2_MARKER_BISULFITE_contradiction", c(pl("F2_MARKER_BISULFITE"), grepl("bisulfite conversion", why("F2_MARKER_BISULFITE"), fixed = TRUE), !any(menu$analysis[menu$sample == "F2_MARKER_BISULFITE"] %in% c("DNA methylation calling")) ), c("none", TRUE, TRUE))
chk("F2_MARKER_BARCODE_contradiction", c(pl("F2_MARKER_BARCODE"), grepl("cell-barcode", why("F2_MARKER_BARCODE"), fixed = TRUE)), c("none", TRUE))
chk("F2_SCRNA_BISULFITE_contradiction", c(pl("F2_SCRNA_BISULFITE"), grepl("bisulfite conversion", why("F2_SCRNA_BISULFITE"), fixed = TRUE)), c("none", TRUE))
# for EVERY sample with a pipeline, the menu offers that pipeline's analysis (one kind function)
PIPE_MENU <- c("nf-core/bacass" = ASM, "nf-core/ampliseq" = "Marker-gene analysis (ASVs, taxonomy)", "nf-core/viralrecon" = "Viral consensus, variants and lineage",
               "nf-core/scrnaseq" = "Single-cell expression (cell barcodes, UMI counts)", "nf-core/methylseq" = "DNA methylation calling",
               "nf-core/taxprofiler" = "Taxonomic profiling", "nf-core/rnaseq" = "Expression quantification")
disagree <- rec$sample[rec$pipeline %in% names(PIPE_MENU) & !vapply(seq_len(nrow(rec)), function(i) rec$pipeline[i] %in% names(PIPE_MENU) &&
              any(menu$sample == rec$sample[i] & menu$analysis == PIPE_MENU[[rec$pipeline[i]]]), TRUE)]
chk("PIPELINE_AND_MENU_AGREE_FOR_EVERY_SAMPLE", paste(disagree, collapse = ","), "")
hr <- function(id) why(id)
for (id in c("F3_HYB_SHORT", "F3_HYB_LONG")) {
  chk(paste0(id, "_is_hybrid"), rec$rule[rec$sample == id], "bacass_hybrid")
  chk(paste0(id, "_keeps_molecule_note"), grepl("DNA assumed", hr(id)), TRUE)
  chk(paste0(id, "_keeps_bacterial_note"), grepl("bacterial genome assumed", hr(id)), TRUE)
}
chk("F3_HYB_SHORT_keeps_library_assumption", grepl(ASSUME_LIB, hr("F3_HYB_SHORT"), fixed = TRUE), TRUE)
chk("F3_HYB_LONG_keeps_run_wide_note", grepl("declared for the whole run", hr("F3_HYB_LONG")), TRUE)
rd <- function(d) paste(readLines(file.path(out, d, "README.md")), collapse = "\n")
chk("README_bacass_hybrid_says_all_assumptions", grepl("DNA assumed", rd("bacass_hybrid")) && grepl("bacterial genome assumed", rd("bacass_hybrid")) && grepl(ASSUME_LIB, rd("bacass_hybrid"), fixed = TRUE), TRUE)
chk("README_bacass_short_says_DNA_and_bacterial_assumed", grepl("DNA assumed", rd("bacass_short")) && grepl("bacterial genome assumed", rd("bacass_short")), TRUE)
chk("README_pathogensurveillance_says_library_assumption", grepl(ASSUME_LIB, rd("pathogensurveillance"), fixed = TRUE), TRUE)
chk("F4_SCRNA_NO_BARCODE_pipeline", pl("F4_SCRNA_NO_BARCODE"), "nf-core/scrnaseq")
chk("F4_SCRNA_NO_BARCODE_not_told_recognised", grepl("detected from the reads|recognised", why("F4_SCRNA_NO_BARCODE")), FALSE)
chk("F1_MARKER_not_told_type_detected", grepl("detected from the reads", why("F1_MARKER_SCREEN_OFF")), FALSE)

res$result <- ifelse(res$got == res$expected, "PASS", "FAIL")
options(width = 250); print(res[res$result == "FAIL", ], row.names = FALSE, right = FALSE)
n_fail <- sum(res$result == "FAIL")
cat(sprintf("\n%d / %d cases as expected\n", nrow(res) - n_fail, nrow(res)))
unlink(tmp, recursive = TRUE)
if (n_fail > 0) quit(status = 1)
