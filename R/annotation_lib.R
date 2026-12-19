# =====================================================================
# annotation_lib.R - shared functions of the CellDesigner annotation finder
#
# Everything here works OFFLINE on two files that you download once:
#   hgnc_complete_set.txt   (HGNC, tab separated)
#   chebi.obo.gz            (ChEBI ontology, do not unzip)
# Base R plus xml2 and openxlsx; the package stringdist is optional.
# License: MIT
# =====================================================================

# ---------------------------------------------------------------------
# 1. Names -> comparison keys
# ---------------------------------------------------------------------
GREEK <- c("\u03b1" = "alpha", "\u03b2" = "beta", "\u03b3" = "gamma", "\u03b4" = "delta",
           "\u03b5" = "epsilon", "\u03b6" = "zeta", "\u03b7" = "eta", "\u03b8" = "theta",
           "\u03b9" = "iota", "\u03ba" = "kappa", "\u03bb" = "lambda", "\u03bc" = "mu",
           "\u03bd" = "nu", "\u03be" = "xi", "\u03c0" = "pi", "\u03c1" = "rho",
           "\u03c3" = "sigma", "\u03c4" = "tau", "\u03c5" = "upsilon", "\u03c6" = "phi",
           "\u03c7" = "chi", "\u03c8" = "psi", "\u03c9" = "omega")

# Lower case, Greek letters spelled out, everything except a-z and 0-9 removed.
# "TGF-beta 1" and "TGF-\u03b21" give the same key.
norm_key <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  odd <- grepl("[^ -~]", x)
  if (any(odd)) {
    y <- x[odd]
    for (g in names(GREEK)) y <- gsub(g, GREEK[[g]], y, fixed = TRUE)
    x[odd] <- y
  }
  gsub("[^a-z0-9]", "", tolower(x))
}
strict_name <- function(x) tolower(gsub("[[:space:]_]+", "", trimws(as.character(x))))

hgnc_norm_id <- function(x) {                       # "HGNC%3A5", "5", "hgnc:5" -> "HGNC:5"
  x <- toupper(trimws(gsub("%3A", ":", as.character(x), fixed = TRUE)))
  x <- sub("^HGNC:", "", x)
  ifelse(grepl("^[0-9]+$", x), paste0("HGNC:", x), NA_character_)
}
chebi_norm_id <- function(x) {                      # "15378", "chebi:15378" -> "CHEBI:15378"
  x <- toupper(trimws(gsub("%3A", ":", as.character(x), fixed = TRUE)))
  x <- sub("^CHEBI:", "", x)
  ifelse(grepl("^[0-9]+$", x), paste0("CHEBI:", x), NA_character_)
}
split_codes <- function(s) {
  s <- s[!is.na(s) & s != ""]
  u <- unique(trimws(unlist(strsplit(s, "[;,| ]+"))))
  u[u != ""]
}

# ---------------------------------------------------------------------
# 2. HGNC
# ---------------------------------------------------------------------
read_hgnc <- function(path) {
  h <- read.delim(path, sep = "\t", quote = "", comment.char = "", colClasses = "character",
                  na.strings = "", check.names = FALSE, fileEncoding = "UTF-8", stringsAsFactors = FALSE)
  h[] <- lapply(h, function(v) gsub('^"|"$', "", v))        # lists are stored inside quotes
  need <- c("hgnc_id", "symbol", "name")
  miss <- setdiff(need, names(h))
  if (length(miss)) stop("These columns are missing in the HGNC file: ", paste(miss, collapse = ", "))
  for (cn in c("alias_symbol", "prev_symbol", "alias_name", "prev_name", "status",
               "locus_group", "locus_type", "gene_group_id"))
    if (!(cn %in% names(h))) h[[cn]] <- NA_character_
  h
}

build_hgnc_terms <- function(h) {
  one <- function(col, field, multi) {
    v <- h[[col]]; ok <- !is.na(v) & v != ""
    if (!any(ok)) return(NULL)
    if (!multi) return(data.frame(hgnc_id = h$hgnc_id[ok], term = v[ok], field = field, stringsAsFactors = FALSE))
    parts <- strsplit(v[ok], "|", fixed = TRUE)
    data.frame(hgnc_id = rep(h$hgnc_id[ok], lengths(parts)), term = trimws(unlist(parts)),
               field = field, stringsAsFactors = FALSE)
  }
  t <- rbind(one("symbol", "symbol", FALSE), one("prev_symbol", "prev_symbol", TRUE),
             one("alias_symbol", "alias_symbol", TRUE), one("name", "name", FALSE),
             one("alias_name", "alias_name", TRUE), one("prev_name", "prev_name", TRUE))
  t <- t[t$term != "", ]
  t$key <- norm_key(t$term)
  t <- t[t$key != "", ]
  t$rank <- match(t$field, c("symbol", "prev_symbol", "alias_symbol", "name", "alias_name", "prev_name"))
  t
}

hgnc_db <- function(path) {
  h <- read_hgnc(path)
  terms <- build_hgnc_terms(h)
  list(h = h, terms = terms, idx = split(seq_len(nrow(terms)), terms$key))
}

# Look a name up. Returns status and the genes found at the best-ranked field:
#   UNIQUE     one gene          AMBIGUOUS  several genes at the same rank
#   NOT_FOUND  nothing
# HGNC writes Greek letters as one capital letter (TGFB1, not TGFbeta1); the key with the
# letters shortened is only a fallback, and the answer says so in `via`.
greek_short <- function(k) {
  for (g in c("alpha", "beta", "gamma", "delta", "kappa")) k <- gsub(g, substr(g, 1, 1), k, fixed = TRUE)
  k
}
hgnc_lookup <- function(db, name) {
  k <- norm_key(name)
  via <- "exact"
  i <- if (nzchar(k)) db$idx[[k]] else NULL
  if (is.null(i)) {
    k2 <- greek_short(k)
    if (nzchar(k2) && !identical(k2, k)) { i <- db$idx[[k2]]; via <- "greek_short" }
  }
  if (is.null(i)) return(list(status = "NOT_FOUND", field = NA_character_, ids = character(0),
                              symbols = character(0), other_genes = 0L, via = NA_character_))
  hit <- db$terms[i, ]
  best <- min(hit$rank)
  ids <- unique(hit$hgnc_id[hit$rank == best])
  list(status = if (length(ids) == 1) "UNIQUE" else "AMBIGUOUS",
       field = hit$field[hit$rank == best][1], ids = ids,
       symbols = db$h$symbol[match(ids, db$h$hgnc_id)],
       other_genes = length(setdiff(unique(hit$hgnc_id), ids)), via = via)
}

# Check a code that is already on a species:
#   OK, OK_SUBUNIT_SET (name belongs to another member of the same gene group),
#   CHECK (name does not fit the gene), NOT_FOUND, WITHDRAWN
hgnc_check_code <- function(db, name, code) {
  id <- hgnc_norm_id(code)
  r <- match(id, db$h$hgnc_id)
  if (is.na(id) || is.na(r)) return(list(status = "NOT_FOUND", symbol = NA_character_, note = ""))
  sym <- db$h$symbol[r]
  if (!is.na(db$h$status[r]) && db$h$status[r] != "Approved")
    return(list(status = "WITHDRAWN", symbol = sym, note = db$h$status[r]))
  k <- norm_key(name)
  own <- db$terms$key[db$terms$hgnc_id == id]
  if (k %in% own) return(list(status = "OK", symbol = sym, note = ""))
  other <- unique(db$terms$hgnc_id[db$terms$key == k])
  if (length(other)) {
    g0 <- split_codes(db$h$gene_group_id[r])
    for (o in other) {
      g1 <- split_codes(db$h$gene_group_id[match(o, db$h$hgnc_id)])
      if (length(intersect(g0, g1))) return(list(status = "OK_SUBUNIT_SET", symbol = sym,
                                                  note = paste("name belongs to", db$h$symbol[match(o, db$h$hgnc_id)], "of the same gene group")))
    }
    return(list(status = "CHECK", symbol = sym,
                note = paste("name matches", paste(db$h$symbol[match(other, db$h$hgnc_id)][1:min(3, length(other))], collapse = "/"))))
  }
  list(status = "CHECK", symbol = sym, note = "name matches nothing of this gene")
}

# Optional fuzzy suggestions (only with the package stringdist)
hgnc_fuzzy <- function(db, name, n = 3) {
  if (!requireNamespace("stringdist", quietly = TRUE)) return(NULL)
  if (is.null(db$fuzzy)) {
    f <- db$terms[db$terms$field %in% c("symbol", "alias_symbol", "prev_symbol", "name"), ]
    f$t <- tolower(f$term); db$fuzzy <- f
  }
  q <- tolower(trimws(name))
  if (!nzchar(q)) return(NULL)
  d <- (stringdist::stringdist(q, db$fuzzy$t, method = "jw", p = 0.1) +
        stringdist::stringdist(q, db$fuzzy$t, method = "cosine", q = 2)) / 2
  o <- order(d); out <- data.frame(hgnc_id = db$fuzzy$hgnc_id[o], term = db$fuzzy$term[o], score = round(1 - d[o], 3),
                                   stringsAsFactors = FALSE)
  out <- out[!duplicated(out$hgnc_id), ][seq_len(n), ]
  out$symbol <- db$h$symbol[match(out$hgnc_id, db$h$hgnc_id)]
  out[!is.na(out$hgnc_id), ]
}

# ---------------------------------------------------------------------
# 3. ChEBI (reads the OBO file; needs about 2-3 GB of memory)
# ---------------------------------------------------------------------
chebi_db <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  x <- readLines(con, warn = FALSE, encoding = "UTF-8"); close(con)
  hdr  <- startsWith(x, "[")
  stz  <- cumsum(hdr)
  last <- cummax(ifelse(hdr, seq_along(x), 0L))
  in_term <- last > 0L & !hdr & x[pmax(last, 1L)] == "[Term]"
  pick <- function(prefix) {
    w <- which(in_term & startsWith(x, prefix))
    data.frame(stz = stz[w], val = substring(x[w], nchar(prefix) + 1L), stringsAsFactors = FALSE)
  }
  ids <- pick("id: "); nm <- pick("name: "); alt <- pick("alt_id: "); syn <- pick("synonym: ")
  isa <- pick("is_a: "); obs <- pick("is_obsolete: true"); rep <- pick("replaced_by: "); pv <- pick("property_value: ")
  if (nrow(ids) == 0) stop("No [Term] with an id was found in ", path, ". Is it the ChEBI .obo file?")
  syn$text <- sub('^"(.*?)" .*$', "\\1", syn$val, perl = TRUE)
  chg <- pv[grepl('charge "',  pv$val, fixed = TRUE), ]; chg$v <- sub('^.*charge "([^"]*)".*$',  "\\1", chg$val)
  frm <- pv[grepl('formula "', pv$val, fixed = TRUE), ]; frm$v <- sub('^.*formula "([^"]*)".*$', "\\1", frm$val)
  isa$pname <- sub("^.* ! ", "", isa$val)
  terms <- data.frame(chebi_id = ids$val, stz = ids$stz, stringsAsFactors = FALSE)
  terms$name     <- nm$val[match(terms$stz, nm$stz)]
  terms$obsolete <- terms$stz %in% obs$stz
  terms$formula  <- frm$v[match(terms$stz, frm$stz)]
  terms$charge   <- suppressWarnings(as.numeric(chg$v[match(terms$stz, chg$stz)]))
  terms$replaced_by <- rep$val[match(terms$stz, rep$stz)]
  terms$parent   <- isa$pname[match(terms$stz, isa$stz)]
  nt <- rbind(data.frame(stz = nm$stz, text = nm$val, kind = "name", stringsAsFactors = FALSE),
              data.frame(stz = syn$stz, text = syn$text, kind = "synonym", stringsAsFactors = FALSE))
  nt$chebi_id <- terms$chebi_id[match(nt$stz, terms$stz)]
  nt$key <- norm_key(nt$text); nt$rank <- ifelse(nt$kind == "name", 1L, 2L)
  nt <- nt[nt$key != "", ]
  list(terms = terms, names = nt, idx = split(seq_len(nrow(nt)), nt$key),
       alt = data.frame(alt_id = alt$val, chebi_id = terms$chebi_id[match(alt$stz, terms$stz)], stringsAsFactors = FALSE),
       n_lines = length(x))
}

# Primary id for any id: PRIMARY, SECONDARY (returns the current id), OBSOLETE, NOT_FOUND
chebi_resolve <- function(db, code) {
  id <- chebi_norm_id(code)
  r <- match(id, db$terms$chebi_id)
  if (!is.na(r)) {
    st <- if (db$terms$obsolete[r]) "OBSOLETE" else "PRIMARY"
    return(list(status = st, id = id, name = db$terms$name[r], row = r))
  }
  a <- match(id, db$alt$alt_id)
  if (!is.na(a)) { r <- match(db$alt$chebi_id[a], db$terms$chebi_id)
    return(list(status = "SECONDARY", id = db$alt$chebi_id[a], name = db$terms$name[r], row = r)) }
  list(status = "NOT_FOUND", id = id, name = NA_character_, row = NA_integer_)
}

# Does the species name fit the ChEBI term? MATCH / PARTIAL / DIFFERENT
chebi_check_code <- function(db, name, code) {
  rs <- chebi_resolve(db, code)
  if (rs$status %in% c("NOT_FOUND")) return(c(rs, list(name_check = "")))
  k <- norm_key(name)
  nk <- db$names$key[db$names$chebi_id == rs$id]
  nc <- if (k %in% nk) "MATCH" else if (nzchar(k) && nchar(k) >= 3 && any(grepl(k, nk, fixed = TRUE) | vapply(nk, function(z) grepl(z, k, fixed = TRUE) && nchar(z) >= 4, TRUE))) "PARTIAL" else "DIFFERENT"
  if (nc != "MATCH") {                      # an ion written as Ca2+ / Ca++ / Cl- fits by formula and charge
    ion <- parse_ion(trimws(name)); r <- rs$row
    if (!is.null(ion) && !is.na(db$terms$formula[r]) && db$terms$formula[r] == ion$formula &&
        !is.na(db$terms$charge[r]) && db$terms$charge[r] == ion$charge) nc <- "MATCH"
  }
  c(rs, list(name_check = nc))
}

# Ions written as "Ca2+", "Na+", "Cl-": match by formula and charge
parse_ion <- function(name) {
  m <- regmatches(name, regexec("^\\s*([A-Z][a-z]?)([0-9]*)\\s*(\\+|-|\u2212|\\+\\+|--)\\s*$", name))[[1]]
  if (length(m) == 0) return(NULL)
  n <- if (m[3] == "") 1 else as.numeric(m[3])
  sg <- m[4]
  if (sg %in% c("++")) n <- 2; if (sg %in% c("--")) n <- 2
  list(formula = m[2], charge = n * (if (grepl("\\+", sg)) 1 else -1))
}

# Look a name up. Returns status UNIQUE / AMBIGUOUS / NOT_FOUND, the field
# that matched (name, synonym, ion_formula, contains) and the candidates.
chebi_lookup <- function(db, name, class = "") {
  k <- norm_key(name)
  tm <- db$terms
  i <- if (nzchar(k)) db$idx[[k]] else NULL
  if (!is.null(i)) {
    hit <- db$names[i, ]
    hit <- hit[!(tm$obsolete[match(hit$chebi_id, tm$chebi_id)]), ]
    if (nrow(hit)) {
      best <- min(hit$rank); ids <- unique(hit$chebi_id[hit$rank == best])
      return(list(status = if (length(ids) == 1) "UNIQUE" else "AMBIGUOUS",
                  field = if (best == 1) "name" else "synonym", ids = ids,
                  names = tm$name[match(ids, tm$chebi_id)]))
    }
  }
  ion <- parse_ion(trimws(name))
  if (!is.null(ion)) {
    s <- tm[!tm$obsolete & !is.na(tm$formula) & tm$formula == ion$formula & !is.na(tm$charge) & tm$charge == ion$charge, ]
    if (nrow(s) > 1) {
      pure <- s[grepl("^[a-z -]+\\([0-9]*[+-]\\)$", s$name), ]
      if (nrow(pure) >= 1) s <- pure
    }
    if (nrow(s)) return(list(status = if (nrow(s) == 1) "UNIQUE" else "AMBIGUOUS", field = "ion_formula",
                              ids = head(s$chebi_id, 3), names = head(s$name, 3)))
  }
  if (nzchar(k) && nchar(k) >= 5) {
    cand <- db$names[grepl(k, db$names$key, fixed = TRUE), ]
    cand <- cand[!(tm$obsolete[match(cand$chebi_id, tm$chebi_id)]), ]
    if (nrow(cand)) {
      cand <- cand[order(nchar(cand$key)), ]; ids <- head(unique(cand$chebi_id), 3)
      return(list(status = "AMBIGUOUS", field = "contains", ids = ids, names = tm$name[match(ids, tm$chebi_id)]))
    }
  }
  list(status = "NOT_FOUND", field = NA_character_, ids = character(0), names = character(0))
}

# ---------------------------------------------------------------------
# 4. Reading the model (species with their codes)
# ---------------------------------------------------------------------
read_model_species <- function(xml_path) {
  suppressPackageStartupMessages(library(xml2))
  doc <- read_xml(xml_path)
  ns_all <- xml_ns(doc)
  sbml_uri <- unname(ns_all[!grepl("celldesigner", ns_all)][1])
  ns <- c(celldesigner = "http://www.sbml.org/2001/ns/celldesigner", sbml = sbml_uri,
          rdf = "http://www.w3.org/1999/02/22-rdf-syntax-ns#")
  codes <- function(node) {
    rdf <- xml_find_all(node, ".//rdf:RDF", ns = ns)
    if (length(rdf) == 0) return(list(hgnc = character(0), chebi = character(0)))
    txt <- paste(vapply(rdf, as.character, ""), collapse = " ")
    r <- gsub("%3A", ":", unlist(regmatches(txt, gregexpr('urn:miriam:[^"<> ]+', txt))), fixed = TRUE)
    hg <- r[startsWith(r, "urn:miriam:hgnc:")]; ch <- r[startsWith(r, "urn:miriam:obo.chebi:")]
    list(hgnc = if (length(hg)) paste0("HGNC:", sub("^urn:miriam:hgnc:(HGNC:)?", "", hg)) else character(0),
         chebi = if (length(ch)) sub("^urn:miriam:obo\\.chebi:", "", ch) else character(0))
  }
  cls <- function(n) { x <- xml_find_first(n, ".//celldesigner:speciesIdentity/celldesigner:class", ns = ns)
                       if (inherits(x, "xml_missing")) NA_character_ else xml_text(x) }
  nodes <- xml_find_all(doc, "//sbml:listOfSpecies/sbml:species", ns = ns)
  cd <- lapply(nodes, codes)
  data.frame(id = xml_attr(nodes, "id"), name = xml_attr(nodes, "name"),
             class = vapply(nodes, cls, ""), compartment = xml_attr(nodes, "compartment"),
             hgnc = vapply(cd, function(z) paste(z$hgnc, collapse = ";"), ""),
             chebi = vapply(cd, function(z) paste(z$chebi, collapse = ";"), ""),
             stringsAsFactors = FALSE)
}

HGNC_CLASSES  <- c("GENE", "PROTEIN", "RNA", "ANTISENSE_RNA")
CHEBI_CLASSES <- c("ION", "SIMPLE_MOLECULE")

# ---------------------------------------------------------------------
# 5. The databases: find the files, download them when missing
# ---------------------------------------------------------------------
DB_FILES <- list(
  hgnc  = list(file = "hgnc_complete_set.txt",
               urls = c("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
                        "https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/hgnc_complete_set.txt"),
               manual = "https://www.genenames.org/download/archive/  ->  'Current tab separated hgnc_complete_set file' (hgnc_complete_set.txt)"),
  chebi = list(file = "chebi.obo.gz",
               urls = c("https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi.obo.gz"),
               manual = "https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/  ->  chebi.obo.gz (the FULL ontology, about 50 MB; do not unzip it)"))

# Returns the path of the file; downloads it first when it is not in data_dir.
get_database <- function(which, data_dir = "data", force = FALSE) {
  d <- DB_FILES[[which]]
  dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(data_dir, d$file)
  min_bytes <- getOption("finder.min_bytes", 1e5)
  if (file.exists(path) && file.size(path) > min_bytes && !force) return(path)
  old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old))
  for (u in d$urls) {
    message("Downloading ", d$file, " from ", u, " ...")
    ok <- tryCatch({ suppressWarnings(utils::download.file(u, path, mode = "wb", quiet = TRUE)); TRUE },
                   error = function(e) FALSE)
    if (ok && file.exists(path) && file.size(path) > min_bytes) {
      message("  saved ", path, " (", round(file.size(path) / 1e6, 1), " MB, ", format(Sys.time(), "%Y-%m-%d %H:%M"), ")")
      writeLines(c(paste("file:", d$file), paste("source:", u), paste("downloaded:", format(Sys.time())),
                   paste("size_bytes:", file.size(path)), paste("md5:", tools::md5sum(path))),
                 paste0(path, ".info"))
      return(path)
    }
    if (file.exists(path)) file.remove(path)
  }
  stop("\nThe automatic download of ", d$file, " failed (no internet, or the server is blocked).\n",
       "Download it by hand and put it in the folder '", normalizePath(data_dir, mustWork = FALSE), "' under exactly this name:\n",
       "  ", d$file, "\n  from: ", d$manual, "\nThen run the script again.", call. = FALSE)
}
