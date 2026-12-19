# =====================================================================
# make_example_maps.R - writes two tiny synthetic CellDesigner models
# =====================================================================
# Version 1 and version 2 of a small fictional map, with a few deliberate
# annotation problems, to demonstrate and test the audit and finder tools.
# The files carry the full CellDesigner layout (compartment boxes, species
# boxes, reaction lines), so CellDesigner can open them.
#
# USAGE   Rscript make_example_maps.R [output_dir]      (default: this folder)
# Needs only base R. License: MIT
# =====================================================================

args    <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "."
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

esc   <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
                       x <- gsub(">", "&gt;", x, fixed = TRUE); gsub("\"", "&quot;", x, fixed = TRUE) }
HGNC  <- function(n) sprintf('<rdf:li rdf:resource="urn:miriam:hgnc:HGNC%%3A%s"/>', n)
CHEBI <- function(n) sprintf('<rdf:li rdf:resource="urn:miriam:obo.chebi:CHEBI%%3A%s"/>', n)
PUB   <- function(n) sprintf('<rdf:li rdf:resource="urn:miriam:pubmed:%s"/>', n)

rdf <- function(id, lis, q = "bqmodel:isDescribedBy") {
  if (length(lis) == 0) return("")
  sprintf(paste0('<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bqbiol="http://biomodels.net/biology-qualifiers/" ',
                 'xmlns:bqmodel="http://biomodels.net/model-qualifiers/"><rdf:Description rdf:about="#%s"><%s><rdf:Bag>%s</rdf:Bag></%s></rdf:Description></rdf:RDF>'),
          id, q, paste(lis, collapse = ""), q)
}

EMPTY_NOTES <- '<celldesigner:notes><html xmlns="http://www.w3.org/1999/xhtml"><head><title/></head><body/></html></celldesigner:notes>'
ALIAS_VIEW <- function(w, h, col, single = 1, ix = 0, iy = 0)
  sprintf(paste0('<celldesigner:font size="12"/><celldesigner:view state="usual"/>%s',
                 '<celldesigner:usualView><celldesigner:innerPosition x="%s" y="%s"/><celldesigner:boxSize width="%s" height="%s"/>',
                 '<celldesigner:singleLine width="%s"/><celldesigner:paint color="%s" scheme="Color"/></celldesigner:usualView>',
                 '<celldesigner:briefView><celldesigner:innerPosition x="0.0" y="0.0"/><celldesigner:boxSize width="80.0" height="60.0"/>',
                 '<celldesigner:singleLine width="%s"/><celldesigner:paint color="3fff0000" scheme="Color"/></celldesigner:briefView>',
                 '<celldesigner:info state="empty" angle="-1.5707963267948966"/>'),
          "", ix, iy, w, h, single, col, single)
COLOR <- c(PROTEIN = "ffffffcc", GENE = "ffccffcc", RNA = "ffffcccc", SIMPLE_MOLECULE = "ffccccff",
           ION = "ffffcc99", DEGRADED = "ffeeeeee", COMPLEX = "fff7f7f7")

build <- function(v) {
  comps <- data.frame(id = c("c1", "c2", "c3"), name = c("Extracellular", "Cytosol", "Nucleus"),
                      outside = c("default", "default", "c2"), ca = c("ca1", "ca2", "ca3"),
                      x = c(40, 40, 760), y = c(40, 340, 420), w = c(1120, 1120, 340), h = c(260, 640, 360),
                      col = c("ffe6f2ff", "ffffffe6", "ffe6ffe6"), stringsAsFactors = FALSE)
  prot  <- c(pr1 = "Protein A", pr2 = "Protein B", pr3 = "Kinase K", pr9 = "Spare protein")
  if (v == 2) prot <- c(prot, pr4 = "Protein C")
  genes <- c(gn1 = "Gene G1"); rnas <- c(rn1 = "Gene G1")

  # species: id, name, class, compartment, reference or name, codes (list of rdf:li lines)
  S <- list(
    list("s1",  "Protein A",          "PROTEIN",         "c2", "pr1",             list(HGNC(1001))),
    list("s2",  "Protein B",          "PROTEIN",         "c2", "pr2",             list(HGNC(1002), HGNC(1002))),   # repeated line
    list("s3",  "Kinase K",           "PROTEIN",         "c2", "pr3",             list(HGNC(1003), CHEBI(15422))), # ChEBI on a protein
    list("s4",  "Gene G1",            "GENE",            "c3", "gn1",             list(HGNC(1004))),
    list("s5",  "Gene G1",            "RNA",             "c3", "rn1",             list()),
    list("s6",  "Ligand L",           "SIMPLE_MOLECULE", "c1", "Ligand L",        list(CHEBI(16001))),
    list("s7",  "Ca2+",               "ION",             "c1", "Ca2+",            list(CHEBI(29108))),
    list("s8",  "Ca++",               "ION",             "c2", "Ca++",            list(CHEBI(29108), HGNC(1099))), # HGNC on an ion; name variant
    list("s9",  "Protein A ",         "PROTEIN",         "c3", "pr1",             list(HGNC(1001))),              # trailing space
    list("s10", "Kinase  K inactive", "PROTEIN",         "c2", "pr3",             list(HGNC(1003))),              # double space
    list("s11", "A-B complex",        "COMPLEX",         "c2", "A-B complex",     list(HGNC(1001))),              # partial: B missing
    list("s12", "K-L complex",        "COMPLEX",         "c2", "K-L complex",     list(HGNC(1003), CHEBI(16001))),# complete
    list("s13", "Orphan molecule",    "SIMPLE_MOLECULE", "c2", "Orphan molecule", list()),                        # used in no reaction
    list("s14", "Product degraded",   "DEGRADED",        "c2", "Product degraded", list()))
  if (v == 2) {
    S[[1]] <- list("s1", "Protein A", "PROTEIN", "c2", "pr1", list(HGNC(1001), HGNC(1005)))  # codes changed
    S[[8]] <- list("s8", "Ca2+",      "ION",     "c2", "Ca2+", list(CHEBI(29108)))           # renamed, rule fixed
    S[[length(S) + 1]] <- list("s15", "Protein C", "PROTEIN", "c2", "pr4", list(HGNC(1006))) # added
    S <- Filter(function(x) x[[1]] != "s13", S)                                              # removed
  }
  inc <- list(list("s20", "Protein A", "PROTEIN", "pr1", "s11", list()),
              list("s21", "Protein B", "PROTEIN", "pr2", "s11", list()),
              list("s22", "Kinase K",  "PROTEIN", "pr3", "s12", list(HGNC(1003))),    # code on a complex member
              list("s23", "Ligand L",  "SIMPLE_MOLECULE", "Ligand L", "s12", list()))

  # reactions: id, type, reactants, products, catalysts, notes lines, pubmed lines
  R <- list(
    list("re1", "TRANSCRIPTION",           "s4",         "s5",  character(0), c("+PMID:1000001", "PMID:1000002"), list(PUB(1000001), PUB(1000002))),
    list("re2", "TRANSLATION",             "s5",         "s1",  character(0), character(0), list()),
    list("re3", "STATE_TRANSITION",        "s1",         "s2",  "s3",         "PMID:1000003", list(PUB(1000003), PUB(1000001))),
    list("re4", "TRANSPORT",               "s7",         "s8",  character(0), "PMID:1000004", list(PUB(1000004))),
    list("re5", "HETERODIMER_ASSOCIATION", c("s1","s2"), "s11", character(0), character(0), list(PUB(1000005))),
    list("re6", "STATE_TRANSITION",        c("s6","s3"), "s12", character(0), character(0), list()),
    list("re7", "TRANSPORT",               "s9",         "s1",  character(0), character(0), list()),
    list("re8", "STATE_TRANSITION",        "s10",        "s14", "s12",        character(0), list()))
  if (v == 2) {
    R[[length(R) + 1]] <- list("re9", "STATE_TRANSITION", "s15", "s1", "s3", "PMID:1000009", list(PUB(1000009)))
    R[[4]] <- list("re4", "TRANSPORT", "s7", "s8", "s3", "PMID:1000004", list(PUB(1000004)))   # participants changed
  }

  # ---- layout: one alias for each top-level species, boxes on a grid ------------------
  comp_of <- function(id) comps[match(id, comps$id), ]
  alias <- list(); a <- 0; slot <- c(c1 = 0, c2 = 0, c3 = 0)
  for (s in S) {
    if (s[[3]] == "COMPLEX") next
    a <- a + 1; cp <- comp_of(s[[4]]); k <- slot[[s[[4]]]]; slot[[s[[4]]]] <- k + 1
    per_row <- if (s[[4]] == "c3") 2 else 4; x0 <- if (s[[4]] == "c3") 790 else 80
    ax <- x0 + (k %% per_row) * 160; ay <- cp$y + 70 + (k %/% per_row) * 90
    alias[[s[[1]]]] <- list(id = paste0("sa", a), x = ax, y = ay, w = 120, h = 42, comp = cp$ca, cls = s[[3]])
  }
  cx <- c(s11 = 80, s12 = 400)                     # complex boxes at the bottom of the cytosol
  calias <- list()
  for (s in S) if (s[[3]] == "COMPLEX")
    calias[[s[[1]]]] <- list(id = paste0("csa", substring(s[[1]], 2)), x = cx[[s[[1]]]], y = 780, w = 280, h = 150, comp = "ca2")
  inc_alias <- list(); mem <- c(s11 = 0, s12 = 0)
  for (m in inc) {
    a <- a + 1; par <- m[[5]]; k <- mem[[par]]; mem[[par]] <- k + 1
    inc_alias[[m[[1]]]] <- list(id = paste0("sa", a), x = calias[[par]]$x + 20 + (k %% 2) * 130, y = calias[[par]]$y + 45 + (k %/% 2) * 50,
                                w = 110, h = 42, ix = 20 + (k %% 2) * 130, iy = 45 + (k %/% 2) * 50, par = calias[[par]]$id)
  }
  al_of <- function(sid) if (!is.null(alias[[sid]])) alias[[sid]]$id else calias[[sid]]$id
  cls_of <- function(sid) { for (s in S) if (s[[1]] == sid) return(s[[3]]); NA }

  o <- character(0); add <- function(...) o <<- c(o, paste0(...))
  add('<?xml version="1.0" encoding="UTF-8"?>')
  add('<sbml xmlns="http://www.sbml.org/sbml/level2/version4" xmlns:celldesigner="http://www.sbml.org/2001/ns/celldesigner" level="2" version="4">')
  add('<model metaid="example_map" id="example_map">\n<annotation>\n<celldesigner:extension>\n<celldesigner:modelVersion>4.0</celldesigner:modelVersion>')
  add('<celldesigner:modelDisplay sizeX="1240" sizeY="1040"/>\n<celldesigner:listOfIncludedSpecies>')
  for (m in inc) {
    ident <- paste0("<celldesigner:class>", m[[3]], "</celldesigner:class>",
                    if (m[[3]] == "PROTEIN") paste0("<celldesigner:proteinReference>", m[[4]], "</celldesigner:proteinReference>")
                    else paste0("<celldesigner:name>", esc(m[[4]]), "</celldesigner:name>"))
    add('<celldesigner:species id="', m[[1]], '" name="', esc(m[[2]]), '">', EMPTY_NOTES, '<celldesigner:annotation><celldesigner:complexSpecies>', m[[5]],
        '</celldesigner:complexSpecies><celldesigner:speciesIdentity>', ident, '</celldesigner:speciesIdentity>', rdf(m[[1]], m[[6]]), '</celldesigner:annotation></celldesigner:species>')
  }
  add('</celldesigner:listOfIncludedSpecies>\n<celldesigner:listOfCompartmentAliases>')
  for (i in seq_len(nrow(comps))) with(comps[i, ], add(
    '<celldesigner:compartmentAlias id="', ca, '" compartment="', id, '"><celldesigner:class>SQUARE</celldesigner:class><celldesigner:bounds x="', x, '.0" y="', y, '.0" w="', w, '.0" h="', h,
    '.0"/><celldesigner:namePoint x="', x + 20, '.0" y="', y + h - 30, '.0"/><celldesigner:doubleLine thickness="12.0" outerWidth="2.0" innerWidth="1.0"/>',
    '<celldesigner:paint color="', col, '" scheme="Color"/><celldesigner:info state="empty" angle="-1.5707963267948966"/></celldesigner:compartmentAlias>'))
  add('</celldesigner:listOfCompartmentAliases>\n<celldesigner:listOfComplexSpeciesAliases>')
  for (sid in names(calias)) with(calias[[sid]], add(
    '<celldesigner:complexSpeciesAlias id="', id, '" species="', sid, '" compartmentAlias="', comp, '"><celldesigner:activity>inactive</celldesigner:activity>',
    '<celldesigner:bounds x="', x, '.0" y="', y, '.0" w="', w, '.0" h="', h, '.0"/>', ALIAS_VIEW(w, h, COLOR[["COMPLEX"]], 2, x, y),
    '</celldesigner:complexSpeciesAlias>'))
  add('</celldesigner:listOfComplexSpeciesAliases>\n<celldesigner:listOfSpeciesAliases>')
  for (sid in names(alias)) with(alias[[sid]], add(
    '<celldesigner:speciesAlias id="', id, '" species="', sid, '" compartmentAlias="', comp, '"><celldesigner:activity>inactive</celldesigner:activity>',
    '<celldesigner:bounds x="', x, '.0" y="', y, '.0" w="', w, '.0" h="', h, '.0"/>', ALIAS_VIEW(w, h, COLOR[[cls]], 1, x, y), '</celldesigner:speciesAlias>'))
  for (sid in names(inc_alias)) with(inc_alias[[sid]], add(
    '<celldesigner:speciesAlias id="', id, '" species="', sid, '" complexSpeciesAlias="', par, '"><celldesigner:activity>inactive</celldesigner:activity>',
    '<celldesigner:bounds x="', x, '.0" y="', y, '.0" w="', w, '.0" h="', h, '.0"/>', ALIAS_VIEW(w, h, "ffffffcc", 1, ix, iy), '</celldesigner:speciesAlias>'))
  add('</celldesigner:listOfSpeciesAliases>\n<celldesigner:listOfGroups/>\n<celldesigner:listOfProteins>')
  for (k in names(prot))  add('<celldesigner:protein id="', k, '" name="', esc(prot[[k]]), '" type="GENERIC"/>')
  add('</celldesigner:listOfProteins>\n<celldesigner:listOfGenes>')
  for (k in names(genes)) add('<celldesigner:gene id="', k, '" name="', esc(genes[[k]]), '" type="GENE"/>')
  add('</celldesigner:listOfGenes>\n<celldesigner:listOfRNAs>')
  for (k in names(rnas))  add('<celldesigner:RNA id="', k, '" name="', esc(rnas[[k]]), '" type="RNA"/>')
  add('</celldesigner:listOfRNAs>\n</celldesigner:extension>\n</annotation>')
  add('<listOfUnitDefinitions>')
  for (u in list(c("substance", "mole", ""), c("volume", "litre", ""), c("area", "metre", ' exponent="2"'), c("length", "metre", ""), c("time", "second", "")))
    add('<unitDefinition metaid="', u[1], '" id="', u[1], '" name="', u[1], '"><listOfUnits><unit kind="', u[2], '"', u[3], '/></listOfUnits></unitDefinition>')
  add('</listOfUnitDefinitions>\n<listOfCompartments>')
  add('<compartment metaid="default" id="default" size="1" units="volume"/>')
  for (i in seq_len(nrow(comps))) with(comps[i, ], add(
    '<compartment metaid="', id, '" id="', id, '" name="', name, '" size="1" units="volume" outside="', outside,
    '"><annotation><celldesigner:extension><celldesigner:name>', name, '</celldesigner:name></celldesigner:extension></annotation></compartment>'))
  add('</listOfCompartments>\n<listOfSpecies>')
  for (s in S) {
    cl <- s[[3]]
    ident <- if (cl == "PROTEIN") paste0("<celldesigner:class>PROTEIN</celldesigner:class><celldesigner:proteinReference>", s[[5]], "</celldesigner:proteinReference>")
             else if (cl == "GENE") paste0("<celldesigner:class>GENE</celldesigner:class><celldesigner:geneReference>", s[[5]], "</celldesigner:geneReference>")
             else if (cl == "RNA")  paste0("<celldesigner:class>RNA</celldesigner:class><celldesigner:rnaReference>", s[[5]], "</celldesigner:rnaReference>")
             else paste0("<celldesigner:class>", cl, "</celldesigner:class><celldesigner:name>", esc(s[[5]]), "</celldesigner:name>")
    add('<species metaid="', s[[1]], '" id="', s[[1]], '" name="', esc(s[[2]]), '" compartment="', s[[4]], '" initialAmount="0"><annotation><celldesigner:extension>',
        '<celldesigner:positionToCompartment>inside</celldesigner:positionToCompartment><celldesigner:speciesIdentity>', ident,
        '</celldesigner:speciesIdentity></celldesigner:extension>', rdf(s[[1]], s[[6]]), '</annotation></species>')
  }
  add('</listOfSpecies>\n<listOfReactions>')
  ref <- function(tag, id, sid) paste0('<', tag, ' metaid="', id, '" species="', sid, '"><annotation><celldesigner:extension><celldesigner:alias>',
                                       al_of(sid), '</celldesigner:alias></celldesigner:extension></annotation></', tag, '>')
  for (r in R) {
    rid <- r[[1]]; typ <- r[[2]]; rs <- r[[3]]; ps <- r[[4]]; ms <- r[[5]]
    add('<reaction metaid="', rid, '" id="', rid, '" reversible="false">')
    if (length(r[[6]])) add('<notes><html xmlns="http://www.w3.org/1999/xhtml"><head><title/></head><body>', paste(r[[6]], collapse = "\n"), '</body></html></notes>')
    hetero <- typ == "HETERODIMER_ASSOCIATION"
    add('<annotation><celldesigner:extension><celldesigner:reactionType>', typ, '</celldesigner:reactionType>')
    add('<celldesigner:baseReactants>', paste0('<celldesigner:baseReactant species="', rs, '" alias="', vapply(rs, al_of, ""), '"/>', collapse = ""), '</celldesigner:baseReactants>')
    add('<celldesigner:baseProducts>',  paste0('<celldesigner:baseProduct species="', ps, '" alias="', vapply(ps, al_of, ""), '"/>', collapse = ""), '</celldesigner:baseProducts>')
    if (hetero) add('<celldesigner:connectScheme connectPolicy="direct"><celldesigner:listOfLineDirection><celldesigner:lineDirection arm="0" index="0" value="unknown"/>',
                    '<celldesigner:lineDirection arm="1" index="0" value="unknown"/><celldesigner:lineDirection arm="2" index="0" value="unknown"/></celldesigner:listOfLineDirection></celldesigner:connectScheme>',
                    '<celldesigner:editPoints num0="0" num1="0" num2="0" tShapeIndex="0">0.7375377061951838,0.48316469341354207</celldesigner:editPoints>')
    else add('<celldesigner:connectScheme connectPolicy="direct" rectangleIndex="0"><celldesigner:listOfLineDirection><celldesigner:lineDirection index="0" value="unknown"/></celldesigner:listOfLineDirection></celldesigner:connectScheme>')
    add('<celldesigner:line width="1.0" color="ff000000"/>')
    if (length(ms)) add('<celldesigner:listOfModification>', paste0(vapply(ms, function(m) paste0(
      '<celldesigner:modification type="CATALYSIS" modifiers="', m, '" aliases="', al_of(m), '" targetLineIndex="-1,3" editPoints="0.5863670801088254,0.13514700301834726 0.6368093974905165,-0.08370886279031176">',
      '<celldesigner:connectScheme connectPolicy="square"><celldesigner:listOfLineDirection><celldesigner:lineDirection index="0" value="vertical"/>',
      '<celldesigner:lineDirection index="1" value="horizontal"/><celldesigner:lineDirection index="2" value="vertical"/></celldesigner:listOfLineDirection></celldesigner:connectScheme>',
      '<celldesigner:linkTarget species="', m, '" alias="', al_of(m), '"/><celldesigner:line width="1.0" color="ff000000"/></celldesigner:modification>'), ""), collapse = ""),
      '</celldesigner:listOfModification>')
    add('</celldesigner:extension>', rdf(rid, r[[7]]), '</annotation>')
    add('<listOfReactants>', paste0(vapply(seq_along(rs), function(i) ref("speciesReference", paste0(rid, "_r", i - 1), rs[i]), ""), collapse = ""), '</listOfReactants>')
    add('<listOfProducts>',  paste0(vapply(seq_along(ps), function(i) ref("speciesReference", paste0(rid, "_p", i - 1), ps[i]), ""), collapse = ""), '</listOfProducts>')
    if (length(ms)) add('<listOfModifiers>', paste0(vapply(seq_along(ms), function(i) ref("modifierSpeciesReference", paste0(rid, "_m", i - 1), ms[i]), ""), collapse = ""), '</listOfModifiers>')
    add('</reaction>')
  }
  add('</listOfReactions>\n</model>\n</sbml>')
  paste(o, collapse = "\n")
}

for (v in 1:2) {
  f <- file.path(out_dir, sprintf("example_map_v%d.xml", v))
  con <- file(f, "wb"); writeBin(charToRaw(enc2utf8(paste0(build(v), "\n"))), con); close(con)
  cat("wrote", f, "\n")
}
