# =====================================================================
# find_annotations.R - step 1: find and check HGNC / ChEBI codes
# =====================================================================
# Reads a CellDesigner model, checks the codes it already carries and
# proposes codes for the species that have none. Nothing in the model
# is changed: the result is an Excel DECISION FORM that you review and
# fill in, then give to apply_decisions.R.
#
# USAGE
#   Rscript find_annotations.R model.xml [data_dir] [output.xlsx]
# or set the three lines below and source() the script.
#
# The two databases are downloaded into data_dir the first time
# (hgnc_complete_set.txt and chebi.obo.gz). If the download fails the
# script tells you which file to download by hand and where to put it.
#
# Needs: R >= 4.0, xml2, openxlsx. Optional: stringdist (fuzzy HGNC hints).
# License: MIT
# =====================================================================

xml_path    <- "model.xml"
data_dir    <- "data"
output_xlsx <- ""          # "" = <model>_decision_form.xlsx next to the model
prefill     <- TRUE        # pre-fill APPLY for sure matches and for rule fixes

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) xml_path    <- args[1]
if (length(args) >= 2) data_dir    <- args[2]
if (length(args) >= 3) output_xlsx <- args[3]
xml_path    <- getOption("finder.xml",     xml_path)
data_dir    <- getOption("finder.data",    data_dir)
output_xlsx <- getOption("finder.out",     output_xlsx)
prefill     <- getOption("finder.prefill", prefill)
if (!nzchar(output_xlsx))
  output_xlsx <- file.path(dirname(xml_path), paste0(tools::file_path_sans_ext(basename(xml_path)), "_decision_form.xlsx"))
if (!file.exists(xml_path)) stop("Model file not found: ", xml_path)

script_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
if (is.null(script_dir) || is.na(script_dir)) {
  fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_dir <- if (length(fa)) dirname(sub("^--file=", "", fa[1])) else "."
}
lib <- file.path(script_dir, "R", "annotation_lib.R")
if (!file.exists(lib)) lib <- file.path(script_dir, "annotation_lib.R")   # library placed beside the script
if (!file.exists(lib)) lib <- file.path("R", "annotation_lib.R")
if (!file.exists(lib)) stop("annotation_lib.R not found. Keep the folder R/ (with annotation_lib.R inside) next to this script, or put annotation_lib.R beside it.")
source(lib)
suppressPackageStartupMessages(library(openxlsx))

# ---------------------------------------------------------------------
# 1. Databases and model
# ---------------------------------------------------------------------
hgnc_path  <- get_database("hgnc",  data_dir)
chebi_path <- get_database("chebi", data_dir)
cat("Reading HGNC ...\n");  hdb <- hgnc_db(hgnc_path)
cat("HGNC rows:", nrow(hdb$h), "\n")
cat("Reading ChEBI (about a minute) ...\n"); cdb <- chebi_db(chebi_path)
cat("ChEBI terms:", nrow(cdb$terms), "| names+synonyms:", nrow(cdb$names), "| secondary ids:", nrow(cdb$alt), "\n")

sp <- read_model_species(xml_path)
cat("Species in the model (top-level):", nrow(sp), "\n")
sp$strict <- strict_name(sp$name)
sp <- sp[sp$class %in% c(HGNC_CLASSES, CHEBI_CLASSES), ]
sp$grp <- paste(sp$class, sp$strict, sep = " || ")

# ---------------------------------------------------------------------
# 2. One decision row for every (class, name)
# ---------------------------------------------------------------------
fmt_genes <- function(ids) paste0(db_symbol(ids), " (", ids, ")")
db_symbol <- function(ids) hdb$h$symbol[match(ids, hdb$h$hgnc_id)]
nm_of_chebi <- function(ids) cdb$terms$name[match(ids, cdb$terms$chebi_id)]

rows <- list(); ok_rows <- list()
for (g in unique(sp$grp)) {
  s <- sp[sp$grp == g, ]
  nm <- s$name[1]; cl <- s$class[1]
  cur_h <- split_codes(s$hgnc); cur_c <- split_codes(s$chebi)
  sets <- unique(paste(s$hgnc, s$chebi))
  warn <- character(0); reason <- character(0)
  cur_status <- character(0)
  prop_h <- ""; prop_c <- ""; conf <- ""; field <- ""; cand <- ""

  if (length(sets) > 1) { reason <- c(reason, "CODES_DIFFER"); warn <- c(warn, "species with this name carry different codes") }

  if (cl %in% HGNC_CLASSES) {
    # existing HGNC codes
    bad <- FALSE
    for (cd in cur_h) {
      ck <- hgnc_check_code(hdb, nm, cd)
      cur_status <- c(cur_status, paste0(cd, ":", ck$status, if (!is.na(ck$symbol)) paste0(" ", ck$symbol)))
      if (ck$status %in% c("CHECK", "NOT_FOUND", "WITHDRAWN")) { bad <- TRUE; warn <- c(warn, paste0(cd, " ", ck$status, if (nzchar(ck$note)) paste0(" - ", ck$note))) }
    }
    if (length(cur_h) == 0 || bad) {
      lk <- hgnc_lookup(hdb, nm)
      if (lk$status != "NOT_FOUND") {
        field <- lk$field
        cand  <- paste(fmt_genes(head(lk$ids, 3)), collapse = " | ")
        if (lk$status == "UNIQUE") {
          prop_h <- paste(lk$ids, collapse = ";")
          conf <- if (lk$field %in% c("symbol", "name")) "HIGH" else "MEDIUM"
          if (lk$field %in% c("alias_symbol", "alias_name", "prev_symbol", "prev_name") && lk$other_genes > 0) { conf <- "MEDIUM"; warn <- c(warn, "the name is also a term of other genes") }
        } else { conf <- "LOW"; warn <- c(warn, "several genes carry this name - decide by hand") }
        if (identical(lk$via, "greek_short") && conf == "HIGH") { conf <- "MEDIUM"; warn <- c(warn, "matched after writing the Greek letter as one letter (beta -> B)") }
      } else {
        fz <- hgnc_fuzzy(hdb, nm)
        if (!is.null(fz) && nrow(fz)) { cand <- paste0(fz$symbol, " (", fz$hgnc_id, ", ", fz$score, ")", collapse = " | "); conf <- "LOW"; field <- "fuzzy" }
      }
      reason <- c(reason, if (length(cur_h) == 0) "MISSING_HGNC" else "CHECK_HGNC")
    }
    if (length(cur_c)) { reason <- c(reason, "RULE_R2"); warn <- c(warn, "ChEBI code on a gene/RNA/protein"); prop_c <- "-" }
  } else {
    bad <- FALSE
    for (cd in cur_c) {
      ck <- chebi_check_code(cdb, nm, cd)
      cur_status <- c(cur_status, paste0(cd, ":", ck$status, if (nzchar(ck$name_check)) paste0(" ", ck$name_check), if (!is.na(ck$name)) paste0(" ", ck$name)))
      if (ck$status %in% c("NOT_FOUND", "OBSOLETE") || ck$name_check == "DIFFERENT") { bad <- TRUE; warn <- c(warn, paste0(cd, " ", ck$status, if (nzchar(ck$name_check)) paste0(" / name ", ck$name_check))) }
      if (ck$status == "SECONDARY") warn <- c(warn, paste0(cd, " is secondary, current id ", ck$id))
    }
    if (length(cur_c) == 0 || bad) {
      lk <- chebi_lookup(cdb, nm, cl)
      if (lk$status != "NOT_FOUND") {
        field <- lk$field
        cand <- paste0(lk$names, " (", lk$ids, ")", collapse = " | ")
        if (lk$status == "UNIQUE") { prop_c <- lk$ids; conf <- if (lk$field == "name") "HIGH" else "MEDIUM" }
        else { conf <- "LOW"; warn <- c(warn, if (lk$field == "contains") "only a partial name match" else "several ChEBI terms fit") }
      }
      reason <- c(reason, if (length(cur_c) == 0) "MISSING_CHEBI" else "CHECK_CHEBI")
    }
    if (length(cur_h)) {
      if (cl == "ION") { reason <- c(reason, "RULE_R1"); warn <- c(warn, "HGNC code on an ion"); prop_h <- "-" }
      else if (length(cur_c) == 0) warn <- c(warn, "has HGNC but no ChEBI: probably a protein typed as a molecule (peptides can stay molecules)")
    }
    if (length(cur_c) == 0 && length(cur_h) == 0 && !nzchar(prop_c)) {   # molecule without any code: is it a gene product?
      hk <- hgnc_lookup(hdb, nm)
      if (hk$status != "NOT_FOUND") warn <- c(warn, paste0("name is also an HGNC term: ", paste(fmt_genes(head(hk$ids, 2)), collapse = ", "), " - maybe a protein typed as a molecule"))
    }
  }

  row <- data.frame(name = nm, class = cl, n_species = nrow(s), species_ids = paste(head(s$id, 6), collapse = " "),
                    current_HGNC = paste(cur_h, collapse = ";"), current_ChEBI = paste(cur_c, collapse = ";"),
                    current_status = paste(cur_status, collapse = " | "), reason = paste(unique(reason), collapse = ", "),
                    proposed_HGNC = prop_h,
                    proposed_HGNC_symbol = if (nzchar(prop_h) && prop_h != "-") paste(db_symbol(strsplit(prop_h, ";")[[1]]), collapse = ";") else "",
                    proposed_ChEBI = prop_c,
                    proposed_ChEBI_name = if (nzchar(prop_c) && prop_c != "-") paste(nm_of_chebi(prop_c), collapse = ";") else "",
                    confidence = conf, matched_field = field, candidates = cand,
                    warning = paste(unique(warn), collapse = "; "), stringsAsFactors = FALSE)
  if (length(reason) == 0) ok_rows[[length(ok_rows) + 1]] <- row else rows[[length(rows) + 1]] <- row
}

form <- if (length(rows)) do.call(rbind, rows) else NULL
okdf <- if (length(ok_rows)) do.call(rbind, ok_rows) else NULL
if (!is.null(form)) {
  form$YOUR_DECISION <- ""
  if (prefill) {
    sure  <- form$confidence == "HIGH" & grepl("^MISSING", form$reason) & !grepl("RULE|DIFFER|CHECK", form$reason) & form$warning == ""
    rule  <- grepl("RULE_R[12]", form$reason) & !grepl("MISSING|CHECK", form$reason) & !grepl("CODES_DIFFER", form$reason)
    form$YOUR_DECISION[(sure | rule)] <- "APPLY"
  }
  form$YOUR_HGNC <- ""; form$YOUR_ChEBI <- ""; form$YOUR_NOTE <- ""
  form <- form[order(-grepl("^MISSING", form$reason), form$confidence != "HIGH", form$class, form$name), ]
  form$row_id <- seq_len(nrow(form)); form <- form[, c("row_id", setdiff(names(form), "row_id"))]
}

detail <- NULL
if (!is.null(form)) {
  detail <- merge(sp[, c("id", "name", "class", "compartment", "hgnc", "chebi", "grp")],
                  data.frame(grp = paste(form$class, strict_name(form$name), sep = " || "), row_id = form$row_id), by = "grp")
  detail <- detail[order(detail$row_id, detail$id), setdiff(names(detail), "grp")]
}

# ---------------------------------------------------------------------
# 3. The Excel form
# ---------------------------------------------------------------------
wb <- createWorkbook()
hs <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "bottom", wrapText = TRUE, valign = "top")
readme <- c(
  "DECISION FORM - how to use it",
  "",
  "One row per species name (and class). A decision applies to ALL species with that name.",
  "Fill in the column YOUR_DECISION (blank = leave the species as it is):",
  "  APPLY    use the proposed codes of this row (proposed_HGNC / proposed_ChEBI; '-' means: remove all codes of that database)",
  "  KEEP     leave the codes as they are",
  "  CUSTOM   use the codes you type in YOUR_HGNC and/or YOUR_ChEBI (gene symbols or HGNC ids; CHEBI ids; '-' removes that database)",
  "  NO_CODE  remove all HGNC and ChEBI codes of these species",
  "",
  "confidence: HIGH = the name is exactly one approved symbol / full name / ChEBI name;",
  "            MEDIUM = a previous symbol, alias, synonym or an ion formula; LOW = several candidates, partial or fuzzy match.",
  "A match means the NAME fits; it does not prove that the biology fits. Read 'candidates' and 'warning' before you accept.",
  "Rows pre-filled with APPLY: sure matches for names that have no code, and rule fixes (R1 HGNC on an ion, R2 ChEBI on a gene/RNA/protein).",
  "",
  paste("Model:", basename(xml_path)),
  paste("HGNC file:", basename(hgnc_path), "| rows:", nrow(hdb$h)),
  paste("ChEBI file:", basename(chebi_path), "| terms:", nrow(cdb$terms)),
  paste("Rows to decide:", if (is.null(form)) 0 else nrow(form), "| names already fine:", if (is.null(okdf)) 0 else nrow(okdf)),
  "",
  "Next step: Rscript apply_decisions.R model.xml this_form.xlsx   (writes a NEW copy of the model; the original is never changed).")
addWorksheet(wb, "0_read_me"); writeData(wb, "0_read_me", data.frame(text = readme), colNames = FALSE); setColWidths(wb, "0_read_me", 1, 140)
if (!is.null(form)) {
  addWorksheet(wb, "1_decisions"); writeData(wb, "1_decisions", form, headerStyle = hs)
  freezePane(wb, "1_decisions", firstActiveRow = 2, firstActiveCol = 4)
  setColWidths(wb, "1_decisions", seq_len(ncol(form)), c(6, 26, 14, 8, 20, 22, 22, 40, 22, 22, 16, 22, 14, 14, 40, 40, 14, 22, 22, 24))
  dc <- match("YOUR_DECISION", names(form))
  dataValidation(wb, "1_decisions", cols = dc, rows = 2:(nrow(form) + 1), type = "list", value = '"APPLY,KEEP,CUSTOM,NO_CODE"')
  addStyle(wb, "1_decisions", createStyle(fgFill = "#E2EFDA"), rows = which(form$confidence == "HIGH") + 1, cols = 1:ncol(form), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "1_decisions", createStyle(fgFill = "#FFF2CC"), rows = which(form$confidence %in% c("MEDIUM")) + 1, cols = 1:ncol(form), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "1_decisions", createStyle(fgFill = "#FCE4D6"), rows = which(form$confidence == "LOW") + 1, cols = 1:ncol(form), gridExpand = TRUE, stack = TRUE)
  addWorksheet(wb, "2_species_detail"); writeData(wb, "2_species_detail", detail, headerStyle = hs)
}
if (!is.null(okdf)) { addWorksheet(wb, "3_names_already_ok"); writeData(wb, "3_names_already_ok", okdf[, c("name", "class", "n_species", "current_HGNC", "current_ChEBI", "current_status")], headerStyle = hs) }
saveWorkbook(wb, output_xlsx, overwrite = TRUE)

cat("\n===== SUMMARY =====\n")
cat("Names checked:", length(unique(sp$grp)), "| need a decision:", if (is.null(form)) 0 else nrow(form), "| already fine:", if (is.null(okdf)) 0 else nrow(okdf), "\n")
if (!is.null(form)) { print(table(form$reason)); cat("\nConfidence:\n"); print(table(form$confidence)); cat("Pre-filled APPLY:", sum(form$YOUR_DECISION == "APPLY"), "\n") }
cat("\nDecision form written to:", output_xlsx, "\n")
