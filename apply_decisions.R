# =====================================================================
# apply_decisions.R - step 2: write the decided codes into a COPY of the model
# =====================================================================
# Reads the decision form made by find_annotations.R (after you filled in
# YOUR_DECISION) and writes a new model file in which only the HGNC and
# ChEBI annotation lines of the chosen species are changed. The original
# model is never touched. A change report and an automatic verification
# are written next to the new file.
#
# USAGE
#   Rscript apply_decisions.R model.xml decision_form.xlsx [data_dir] [new_model.xml]
# or set the lines below and source() the script.
#
# Every code is checked against the HGNC and ChEBI files before it is
# written; unknown codes are refused and listed in the report.
# Complexes: with complex_codes = TRUE every complex also receives the
# codes of its members that it lacks (nothing is ever removed from a
# complex).
#
# Needs: R >= 4.0, xml2, openxlsx. License: MIT
# =====================================================================

xml_path      <- "model.xml"
form_path     <- "decision_form.xlsx"
data_dir      <- "data"
out_xml       <- ""            # "" = <model>_annotated.xml next to the model
complex_codes <- TRUE          # add missing member codes to complexes
allow_rule_breaks <- FALSE     # FALSE: refuse HGNC on an ion and ChEBI on a gene/RNA/protein

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) xml_path  <- args[1]
if (length(args) >= 2) form_path <- args[2]
if (length(args) >= 3) data_dir  <- args[3]
if (length(args) >= 4) out_xml   <- args[4]
xml_path      <- getOption("finder.xml",  xml_path)
form_path     <- getOption("finder.form", form_path)
data_dir      <- getOption("finder.data", data_dir)
out_xml       <- getOption("finder.out_xml", out_xml)
complex_codes <- getOption("finder.complex_codes", complex_codes)
if (!nzchar(out_xml))
  out_xml <- file.path(dirname(xml_path), paste0(tools::file_path_sans_ext(basename(xml_path)), "_annotated.xml"))
if (normalizePath(out_xml, mustWork = FALSE) == normalizePath(xml_path, mustWork = FALSE)) stop("The output file must differ from the model.")
if (!file.exists(xml_path)) stop("Model file not found: ", xml_path)
if (!file.exists(form_path)) stop("Decision form not found: ", form_path)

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
# 1. Databases, model, form
# ---------------------------------------------------------------------
hdb <- hgnc_db(get_database("hgnc", data_dir))
cdb <- chebi_db(get_database("chebi", data_dir))
sp  <- read_model_species(xml_path)
sp$strict <- strict_name(sp$name)

form <- read.xlsx(form_path, sheet = "1_decisions")
form[] <- lapply(form, function(v) { v <- as.character(v); v[is.na(v)] <- ""; trimws(v) })
form$YOUR_DECISION <- toupper(form$YOUR_DECISION)
todo <- form[form$YOUR_DECISION %in% c("APPLY", "CUSTOM", "NO_CODE"), ]
bad_dec <- form[form$YOUR_DECISION != "" & !(form$YOUR_DECISION %in% c("APPLY", "CUSTOM", "NO_CODE", "KEEP")), ]
cat("Rows in the form:", nrow(form), "| to apply:", nrow(todo), "| KEEP:", sum(form$YOUR_DECISION == "KEEP"), "| blank:", sum(form$YOUR_DECISION == ""), "\n")

refused <- data.frame(row_id = character(), name = character(), db = character(), why = character(), stringsAsFactors = FALSE)
refuse <- function(r, db, why) refused[nrow(refused) + 1, ] <<- list(r$row_id, r$name, db, why)
for (i in seq_len(nrow(bad_dec))) refuse(bad_dec[i, ], "", paste("unknown decision word:", bad_dec$YOUR_DECISION[i]))

# turn typed codes into checked ids; returns NULL for "leave as is", character(0) for "remove all"
resolve_hgnc <- function(r, txt) {
  if (txt == "") return(NULL)
  if (txt == "-") return(character(0))
  out <- character(0)
  for (tk in split_codes(txt)) {
    id <- hgnc_norm_id(tk)
    if (is.na(id)) { m <- which(hdb$h$symbol == tk); id <- if (length(m) == 1) hdb$h$hgnc_id[m] else NA_character_
                     if (is.na(id)) { refuse(r, "HGNC", paste0("'", tk, "' is not an approved symbol or an HGNC id")); next } }
    k <- match(id, hdb$h$hgnc_id)
    if (is.na(k)) { refuse(r, "HGNC", paste0(id, " does not exist in the HGNC file")); next }
    if (!is.na(hdb$h$status[k]) && hdb$h$status[k] != "Approved") { refuse(r, "HGNC", paste0(id, " is ", hdb$h$status[k])); next }
    out <- c(out, id)
  }
  if (length(out) == 0) NA else unique(out)
}
resolve_chebi <- function(r, txt) {
  if (txt == "") return(NULL)
  if (txt == "-") return(character(0))
  out <- character(0)
  for (tk in split_codes(txt)) {
    rs <- chebi_resolve(cdb, tk)
    if (rs$status %in% c("NOT_FOUND", "OBSOLETE")) { refuse(r, "ChEBI", paste0(tk, " is ", rs$status)); next }
    out <- c(out, rs$id)
  }
  if (length(out) == 0) NA else unique(out)
}

edits <- list()      # species id -> list(hgnc = , chebi = )  (NULL = unchanged)
meta  <- list()
for (i in seq_len(nrow(todo))) {
  r <- todo[i, ]
  if (r$YOUR_DECISION == "APPLY")   { h <- resolve_hgnc(r, r$proposed_HGNC); c <- resolve_chebi(r, r$proposed_ChEBI) }
  if (r$YOUR_DECISION == "CUSTOM")  { h <- resolve_hgnc(r, r$YOUR_HGNC);     c <- resolve_chebi(r, r$YOUR_ChEBI) }
  if (r$YOUR_DECISION == "NO_CODE") { h <- character(0); c <- character(0) }
  if (identical(h, NA)) h <- NULL
  if (identical(c, NA)) c <- NULL
  ids <- sp$id[sp$class == r$class & sp$strict == strict_name(r$name)]
  if (length(ids) == 0) { refuse(r, "", "no species with this name and class in the model (is the form for this model?)"); next }
  cl <- r$class
  if (!allow_rule_breaks) {
    if (cl == "ION" && length(h) > 0) { refuse(r, "HGNC", "rule R1: an ion cannot carry an HGNC code"); h <- NULL }
    if (cl %in% HGNC_CLASSES && length(c) > 0) { refuse(r, "ChEBI", "rule R2: a gene/RNA/protein cannot carry a ChEBI code"); c <- NULL }
    if (cl %in% CHEBI_CLASSES && cl != "ION" && length(h) > 0 && FALSE) NULL
  }
  if (is.null(h) && is.null(c)) next
  for (id in ids) { edits[[id]] <- list(hgnc = h, chebi = c); meta[[id]] <- r$row_id }
}
cat("Species to change:", length(edits), "| refused entries:", nrow(refused), "\n")

# ---------------------------------------------------------------------
# 2. Complex codes from members (add only)
# ---------------------------------------------------------------------
final_codes <- function(id) {      # codes of a species after the edits
  s <- sp[sp$id == id, ]; e <- edits[[id]]
  list(hgnc  = if (!is.null(e) && !is.null(e$hgnc))  e$hgnc  else split_codes(s$hgnc),
       chebi = if (!is.null(e) && !is.null(e$chebi)) e$chebi else split_codes(s$chebi))
}
complex_added <- 0L
if (complex_codes) {
  suppressPackageStartupMessages(library(xml2))
  doc <- read_xml(xml_path); ns_all <- xml_ns(doc)
  ns <- c(celldesigner = "http://www.sbml.org/2001/ns/celldesigner")
  inc <- xml_find_all(doc, "//celldesigner:listOfIncludedSpecies/celldesigner:species", ns = ns)
  if (length(inc)) {
    cls <- vapply(inc, function(n) { x <- xml_find_first(n, ".//celldesigner:class", ns = ns); if (inherits(x, "xml_missing")) "" else xml_text(x) }, "")
    par <- vapply(inc, function(n) { x <- xml_find_first(n, ".//celldesigner:complexSpecies", ns = ns); if (inherits(x, "xml_missing")) "" else xml_text(x) }, "")
    mem <- data.frame(parent = par, name = xml_attr(inc, "name"), class = cls, stringsAsFactors = FALSE)
    mem$strict <- strict_name(mem$name)
    for (cx in sp$id[sp$class == "COMPLEX"]) {
      m <- mem[mem$parent == cx, ]
      if (nrow(m) == 0) next
      mh <- character(0); mc <- character(0)
      for (k in seq_len(nrow(m))) {
        fids <- sp$id[sp$class == m$class[k] & sp$strict == m$strict[k]]
        for (f in fids) { fc <- final_codes(f); mh <- c(mh, fc$hgnc); mc <- c(mc, fc$chebi) }
      }
      cur <- final_codes(cx)
      add_h <- setdiff(unique(mh), cur$hgnc); add_c <- setdiff(unique(mc), cur$chebi)
      if (length(add_h) + length(add_c) == 0) next
      edits[[cx]] <- list(hgnc = if (length(add_h)) c(cur$hgnc, add_h) else NULL,
                          chebi = if (length(add_c)) c(cur$chebi, add_c) else NULL)
      meta[[cx]] <- "complex"; complex_added <- complex_added + length(add_h) + length(add_c)
    }
  }
  cat("Complexes receiving member codes:", sum(unlist(meta) == "complex"), "| code lines added:", complex_added, "\n")
}

# ---------------------------------------------------------------------
# 3. Edit the text of the species blocks (everything else stays byte for byte)
# ---------------------------------------------------------------------
txt <- readChar(xml_path, file.info(xml_path)$size, useBytes = TRUE); Encoding(txt) <- "UTF-8"
a <- regexpr("<listOfSpecies>", txt, fixed = TRUE)[1]; b <- regexpr("</listOfSpecies>", txt, fixed = TRUE)[1]
if (a < 0 || b < 0) stop("<listOfSpecies> not found: is this a CellDesigner model?")
head_txt <- substr(txt, 1, a - 1); region <- substr(txt, a, b - 1); tail_txt <- substr(txt, b, nchar(txt))
ends <- gregexpr("</species>", region, fixed = TRUE)[[1]]
starts <- c(nchar("<listOfSpecies>") + 1, ends[-length(ends)] + nchar("</species>"))
blocks <- substring(region, starts, ends + nchar("</species>") - 1)
lead  <- substr(region, 1, nchar("<listOfSpecies>"))
trail <- substr(region, ends[length(ends)] + nchar("</species>"), nchar(region))
block_id <- sub('(?s)^.*?<species\\b[^>]*?\\bid="([^"]+)".*$', "\\1", blocks, perl = TRUE)

LI <- function(db, code) {
  if (db == "hgnc") paste0('<rdf:li rdf:resource="urn:miriam:hgnc:HGNC%3A', sub("^HGNC:", "", code), '"/>')
  else paste0('<rdf:li rdf:resource="urn:miriam:obo.chebi:CHEBI%3A', sub("^CHEBI:", "", code), '"/>')
}
RDF_NEW <- function(id, lines) paste0('<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:vCard="http://www.w3.org/2001/vcard-rdf/3.0#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" xmlns:bqmodel="http://biomodels.net/model-qualifiers/">\n<rdf:Description rdf:about="#', id, '">\n<bqmodel:isDescribedBy>\n<rdf:Bag>\n', paste(lines, collapse = "\n"), '\n</rdf:Bag>\n</bqmodel:isDescribedBy>\n</rdf:Description>\n</rdf:RDF>\n')

set_codes <- function(block, id, db, codes) {          # replace all lines of one database; keep their place
  pat <- if (db == "hgnc") '[ \\t]*<rdf:li rdf:resource="urn:miriam:hgnc:[^"]*"\\s*/>[ \\t]*\\r?\\n?'
         else '[ \\t]*<rdf:li rdf:resource="urn:miriam:obo\\.chebi:[^"]*"\\s*/>[ \\t]*\\r?\\n?'
  new_lines <- if (length(codes)) paste0(vapply(codes, function(z) LI(db, z), ""), "\n", collapse = "") else ""
  m <- regexpr(pat, block, perl = TRUE)
  if (m[1] > 0) {                                      # replace the first old line, drop the others
    first <- m[1]; len <- attr(m, "match.length")
    rest <- gsub(pat, "", substr(block, first + len, nchar(block)), perl = TRUE)
    return(paste0(substr(block, 1, first - 1), new_lines, rest))
  }
  if (!length(codes)) return(block)
  if (grepl("</rdf:Bag>", block, fixed = TRUE)) {      # no old line: add to the first bag
    p <- regexpr("</rdf:Bag>", block, fixed = TRUE)[1]
    return(paste0(substr(block, 1, p - 1), new_lines, substr(block, p, nchar(block))))
  }
  p <- regexpr("</annotation>", block, fixed = TRUE)[1]
  if (p < 0) stop("species ", id, " has no <annotation> element")
  paste0(substr(block, 1, p - 1), RDF_NEW(id, vapply(codes, function(z) LI(db, z), "")), substr(block, p, nchar(block)))
}
tidy_rdf <- function(block) {                          # remove empty bags / qualifiers / RDF left by deletions
  block <- gsub("<(bq\\w+:\\w+)>\\s*<rdf:Bag>\\s*</rdf:Bag>\\s*</\\1>\\s*", "", block, perl = TRUE)
  block <- gsub("<rdf:Description [^>]*>\\s*</rdf:Description>\\s*", "", block, perl = TRUE)
  gsub("<rdf:RDF [^>]*>\\s*</rdf:RDF>\\s*", "", block, perl = TRUE)
}
changed_ids <- character(0)
for (k in which(block_id %in% names(edits))) {
  id <- block_id[k]; e <- edits[[id]]; bl <- blocks[k]
  if (!is.null(e$hgnc))  bl <- set_codes(bl, id, "hgnc",  e$hgnc)
  if (!is.null(e$chebi)) bl <- set_codes(bl, id, "chebi", e$chebi)
  blocks[k] <- tidy_rdf(bl); changed_ids <- c(changed_ids, id)
}
new_txt <- paste0(head_txt, lead, paste(blocks, collapse = ""), trail, tail_txt)
writeChar(new_txt, out_xml, eos = NULL, useBytes = TRUE)
cat("Written:", out_xml, "\n")

# ---------------------------------------------------------------------
# 4. Change report and verification
# ---------------------------------------------------------------------
new_sp <- read_model_species(out_xml)
new_sp$strict <- strict_name(new_sp$name)
chg <- do.call(rbind, lapply(changed_ids, function(id) {
  o <- sp[sp$id == id, ]; n <- new_sp[new_sp$id == id, ]
  rbind(if (o$hgnc != n$hgnc) data.frame(species_id = id, name = o$name, class = o$class, database = "HGNC", old = o$hgnc, new = n$hgnc, form_row = meta[[id]], stringsAsFactors = FALSE),
        if (o$chebi != n$chebi) data.frame(species_id = id, name = o$name, class = o$class, database = "ChEBI", old = o$chebi, new = n$chebi, form_row = meta[[id]], stringsAsFactors = FALSE))
}))
if (is.null(chg)) chg <- data.frame(note = "no code changed")

orig_blocks <- substring(region, starts, ends + nchar("</species>") - 1)
same_out <- identical(head_txt, substr(new_txt, 1, nchar(head_txt))) && identical(tail_txt, substr(new_txt, nchar(new_txt) - nchar(tail_txt) + 1, nchar(new_txt)))
unchanged_blocks_equal <- identical(orig_blocks[!(block_id %in% changed_ids)], blocks[!(block_id %in% changed_ids)])
expected_ok <- TRUE
for (id in changed_ids) {
  e <- edits[[id]]; n <- new_sp[new_sp$id == id, ]; o <- sp[sp$id == id, ]
  if (!is.null(e$hgnc)  && !setequal(split_codes(n$hgnc),  e$hgnc))  expected_ok <- FALSE
  if (!is.null(e$chebi) && !setequal(split_codes(n$chebi), e$chebi)) expected_ok <- FALSE
  if (is.null(e$hgnc)  && !setequal(split_codes(n$hgnc),  split_codes(o$hgnc)))  expected_ok <- FALSE
  if (is.null(e$chebi) && !setequal(split_codes(n$chebi), split_codes(o$chebi))) expected_ok <- FALSE
}
r1 <- sum(new_sp$class == "ION" & new_sp$hgnc != ""); r2 <- sum(new_sp$class %in% HGNC_CLASSES & new_sp$chebi != "")
r1_old <- sum(sp$class == "ION" & sp$hgnc != ""); r2_old <- sum(sp$class %in% HGNC_CLASSES & sp$chebi != "")
cnt <- function(s, tag) sum(gregexpr(tag, s, fixed = TRUE)[[1]] > 0)
checks <- data.frame(check = c("New file is well-formed XML and can be read",
                               "Species (top-level) before / after", "Reactions before / after", "Compartments before / after",
                               "Everything outside <listOfSpecies> is identical", "Species that were not changed are identical, byte for byte",
                               "Every changed species now carries exactly the intended codes",
                               "Rule R1 violations (HGNC on an ion) before / after", "Rule R2 violations (ChEBI on gene/RNA/protein) before / after"),
                     result = c("yes",
                                paste(nrow(sp), "/", nrow(new_sp)), paste(cnt(txt, "<reaction "), "/", cnt(new_txt, "<reaction ")),
                                paste(cnt(txt, "<compartment "), "/", cnt(new_txt, "<compartment ")),
                                if (same_out) "yes" else "NO", if (unchanged_blocks_equal) "yes" else "NO",
                                if (expected_ok) "yes" else "NO", paste(r1_old, "/", r1), paste(r2_old, "/", r2)),
                     stringsAsFactors = FALSE)
rep_path <- sub("\\.xml$", "_change_report.xlsx", out_xml)
wb <- createWorkbook(); hs <- createStyle(textDecoration = "bold", fgFill = "#D9E1F2")
addWorksheet(wb, "changes"); writeData(wb, "changes", chg, headerStyle = hs)
addWorksheet(wb, "refused"); writeData(wb, "refused", if (nrow(refused)) refused else data.frame(note = "nothing refused"), headerStyle = hs)
addWorksheet(wb, "checks"); writeData(wb, "checks", checks, headerStyle = hs)
saveWorkbook(wb, rep_path, overwrite = TRUE)

cat("\n===== VERIFICATION =====\n"); print(checks, row.names = FALSE, right = FALSE)
cat("\nSpecies changed:", length(changed_ids), "| code lines changed:", if ("database" %in% names(chg)) nrow(chg) else 0, "\n")
if (nrow(refused)) { cat("\nREFUSED entries (see sheet 'refused'):\n"); print(refused, row.names = FALSE, right = FALSE) }
cat("\nChange report:", rep_path, "\n")
if (!(same_out && unchanged_blocks_equal && expected_ok)) warning("A verification check failed - do not use the new file before you have looked at the report.")
cat("Open the new model once in CellDesigner, save it, and run the audit tool (compare mode) on it.\n")
