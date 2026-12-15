#!/usr/bin/env Rscript
# Test for the declared-library values (design: triage_library_declarations_design.md, W86).
#
# 1. assets/library_types.tsv (the one table of values) and the samplesheet
#    schema (assets/schema_input.json) list exactly the same values.
# 2. The metadata screen reads every value (and every synonym) as its canonical
#    value, and never accepts "wgs" (one letter from "wgbs", which means bisulfite).
# 3. Run-wide --library / --molecule fill blank rows only, say so (source =
#    run), and a value on a row wins. Without them nothing is filled.
#
# Run from the repository root:  Rscript tests/library/test_library_table.R
res <- data.frame(case = character(), got = character(), expected = character(), stringsAsFactors = FALSE)
add <- function(case, got, expected) res <<- rbind(res, data.frame(case = case, got = as.character(got), expected = as.character(expected), stringsAsFactors = FALSE))
tab <- read.delim("assets/library_types.tsv", colClasses = "character", na.strings = "", quote = "")
syn <- lapply(tab$synonyms, function(x) if (is.na(x)) character(0) else strsplit(x, ",")[[1]])
TOKENS <- c("na", "n/a", "nan", "null", "none", "missing", ".", "-", "--")   # not declared, as for every column

# 1. table <-> schema
schema <- paste(readLines("assets/schema_input.json"), collapse = "\n")
block <- substring(schema, regexpr('"library": {', schema, fixed = TRUE))
block <- sub('(?s)"errorMessage".*$', "", block, perl = TRUE)
pat <- sub('(?s)^.*?"pattern": "\\(\\?i\\)\\^\\(([^"]*)\\)\\$".*$', "\\1", block, perl = TRUE)
in_schema <- gsub("\\\\\\\\", "", strsplit(pat, "|", fixed = TRUE)[[1]])
want <- c(tab$value, unlist(syn), TOKENS)
add("SCHEMA_SAME_VALUES_AS_TABLE", paste(sort(in_schema), collapse = ","), paste(sort(want), collapse = ","))
add("TABLE_HAS_OTHER", "other" %in% tab$value, TRUE)
add("TABLE_NO_WGS", any(c("wgs", "WGS") %in% c(tab$value, unlist(syn))), FALSE)
add("TABLE_NO_DUPLICATES", anyDuplicated(c(tab$value, unlist(syn))) == 0, TRUE)
add("TABLE_ANALYSIS_COLUMN_VALID", all(tab$analysis %in% c("yes", "none")), TRUE)
add("TABLE_REFUSED_ARE_THE_DESIGN_LIST",
    paste(sort(tab$value[tab$analysis == "none"]), collapse = ","),
    paste(sort(c("targeted_amplicon", "crispr_screen", "exome", "capture", "atac", "chip", "hic", "tnseq", "small_rna", "trna",
                 "ribo_seq", "single_cell_other", "spatial", "other")), collapse = ","))
add("TABLE_ANALYSED_ARE_THE_DESIGN_LIST", paste(sort(tab$value[tab$analysis == "yes"]), collapse = ","),
    "bisulfite,marker_gene,shotgun,single_cell_rna,viral_amplicon")
add("SCHEMA_REJECTS_WGS", grepl("wgs", pat, fixed = TRUE) && !("wgs" %in% in_schema), FALSE)

# the wording: adding a value means the table AND the schema pattern (a test fails if they differ)
for (f in c("README.md", "CHANGELOG.md", "CLAUDE.md")) {
  l <- grep("one new row", readLines(f), value = TRUE)
  add(paste0("WORDING_", f, "_new_value_needs_schema_too"), all(grepl("schema", l)), TRUE)
}

# 2. the screen reads every value
tmp <- tempfile("lib_"); dir.create(tmp)
run_screen <- function(sheet, extra = character(0), name = "s") {
  f <- file.path(tmp, paste0(name, ".csv")); o <- file.path(tmp, paste0(name, ".tsv"))
  write.csv(sheet, f, row.names = FALSE, quote = FALSE, na = "")
  st <- suppressWarnings(system2("Rscript", c("--vanilla", "bin/screen_metadata.R", f, o, extra), stdout = FALSE, stderr = FALSE))
  list(status = st, out = if (file.exists(o) && st == 0) read.delim(o, colClasses = "character", na.strings = "") else NULL)
}
all_vals <- c(tab$value, unlist(syn))
canon <- c(tab$value, rep(tab$value, lengths(syn)))
sh <- data.frame(sample = sprintf("S%02d", seq_along(all_vals)), fastq_1 = sprintf("/d/S%02d.fastq.gz", seq_along(all_vals)),
                 fastq_2 = "", platform = "illumina", sample_type = "", molecule = "", library = all_vals)
r <- run_screen(sh, name = "all", extra = c("--library-types", "assets/library_types.tsv"))
add("SCREEN_EXITS_0_ON_EVERY_VALUE", r$status, 0)
if (!is.null(r$out)) {
  add("SCREEN_CANONICAL_VALUES", paste(r$out$declared_library, collapse = ","), paste(canon, collapse = ","))
  add("SCREEN_SOURCE_ROW", paste(unique(r$out$library_source), collapse = ","), "row")
  up <- run_screen(transform(sh[1:3, ], library = toupper(c("atac", "marker_gene", "Wgbs"))), name = "up",
                   extra = c("--library-types", "assets/library_types.tsv"))
  add("SCREEN_CASE_INSENSITIVE", paste(up$out$declared_library, collapse = ","), "atac,marker_gene,bisulfite")
}

# 3. run-wide settings
rw <- data.frame(sample = c("BLANK", "TOKEN", "OWN", "OWN_RNA"), fastq_1 = sprintf("/d/%s.fastq.gz", c("BLANK", "TOKEN", "OWN", "OWN_RNA")),
                 fastq_2 = "", platform = "illumina", sample_type = "", molecule = c("", "NA", "", "rna"), library = c("", "NA", "atac", ""))
r0 <- run_screen(rw, name = "rw0", extra = c("--library-types", "assets/library_types.tsv"))
if (!is.null(r0$out)) {
  add("NO_RUNWIDE_NOTHING_FILLED_LIBRARY", paste(ifelse(is.na(r0$out$declared_library), "-", r0$out$declared_library), collapse = ","), "-,-,atac,-")
  add("NO_RUNWIDE_NOTHING_FILLED_MOLECULE", paste(ifelse(is.na(r0$out$declared_molecule), "-", r0$out$declared_molecule), collapse = ","), "-,-,-,rna")
  add("NO_RUNWIDE_SOURCES_BLANK_WHERE_BLANK", paste(ifelse(is.na(r0$out$library_source), "-", r0$out$library_source), collapse = ","), "-,-,row,-")
} else add("NO_RUNWIDE_SCREEN_RAN", "failed", "ok")
r1 <- run_screen(rw, name = "rw1", extra = c("--library-types", "assets/library_types.tsv", "--library", "shotgun", "--molecule", "dna"))
add("RUNWIDE_SCREEN_EXITS_0", r1$status, 0)
if (!is.null(r1$out)) {
  add("RUNWIDE_LIBRARY_FILLS_BLANK_ONLY", paste(r1$out$declared_library, collapse = ","), "shotgun,shotgun,atac,shotgun")
  add("RUNWIDE_LIBRARY_SOURCE", paste(r1$out$library_source, collapse = ","), "run,run,row,run")
  add("RUNWIDE_MOLECULE_FILLS_BLANK_ONLY", paste(r1$out$declared_molecule, collapse = ","), "dna,dna,dna,rna")
  add("RUNWIDE_MOLECULE_SOURCE", paste(r1$out$molecule_source, collapse = ","), "run,run,run,row")
}
rbad <- run_screen(rw, name = "rwbad", extra = c("--library-types", "assets/library_types.tsv", "--library", "wgs"))
add("RUNWIDE_MISSPELT_LIBRARY_STOPS", rbad$status != 0, TRUE)
rbad2 <- run_screen(rw, name = "rwbad2", extra = c("--library-types", "assets/library_types.tsv", "--molecule", "protein"))
add("RUNWIDE_MISSPELT_MOLECULE_STOPS", rbad2$status != 0, TRUE)
# a run-wide synonym is read like a row value
r2 <- run_screen(rw[1, ], name = "rw2", extra = c("--library-types", "assets/library_types.tsv", "--library", "WGBS"))
add("RUNWIDE_SYNONYM_READ_AS_CANONICAL", if (is.null(r2$out)) "failed" else r2$out$declared_library, "bisulfite")

res$result <- ifelse(res$got == res$expected, "PASS", "FAIL")
print(res, row.names = FALSE, right = FALSE)
n_fail <- sum(res$result == "FAIL")
cat(sprintf("\n%d / %d cases as expected\n", nrow(res) - n_fail, nrow(res)))
unlink(tmp, recursive = TRUE)
if (n_fail > 0) quit(status = 1)
