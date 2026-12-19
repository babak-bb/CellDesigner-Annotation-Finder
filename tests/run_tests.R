# Self-test with small fictional databases and a small example model.
# Run from the project folder:  Rscript tests/run_tests.R
suppressPackageStartupMessages({library(openxlsx); library(xml2)})
root <- if (file.exists("find_annotations.R")) "." else ".."
tmp  <- file.path(tempdir(), "finder_test"); dir.create(tmp, showWarnings = FALSE)
data <- file.path(tmp, "data"); dir.create(data, showWarnings = FALSE)
file.copy(file.path(root, "examples/mock_databases/hgnc_complete_set.txt"), data, overwrite = TRUE)
gz <- gzfile(file.path(data, "chebi.obo.gz"), "wt"); writeLines(readLines(file.path(root, "examples/mock_databases/chebi.obo")), gz); close(gz)
model <- file.path(tmp, "model.xml"); file.copy(file.path(root, "examples/example_map.xml"), model, overwrite = TRUE)
options(finder.min_bytes = 100, finder.data = data, finder.xml = model, finder.out = file.path(tmp, "form.xlsx"))

# ---- step 1
source(file.path(root, "find_annotations.R"))
form <- read.xlsx(file.path(tmp, "form.xlsx"), sheet = "1_decisions")
stopifnot(nrow(form) > 0)
cat("\n--- decision form ---\n"); print(form[, c("row_id", "name", "class", "reason", "proposed_HGNC", "proposed_ChEBI", "confidence", "YOUR_DECISION")], row.names = FALSE)

pick <- function(nm, cl) which(form$name == nm & form$class == cl)
chk <- function(ok, msg) { cat(if (ok) "PASS " else "FAIL ", msg, "\n"); if (!ok) stop("test failed: ", msg) }
r <- pick("Gene G1", "RNA");        chk(length(r) == 1 && form$proposed_HGNC[r] == "HGNC:1004" && form$YOUR_DECISION[r] == "APPLY", "RNA without a code gets HGNC:1004, pre-filled")
r <- pick("Ca++", "ION");           chk(length(r) == 1 && grepl("RULE_R1", form$reason[r]) && form$proposed_HGNC[r] == "-", "HGNC on an ion is flagged (R1) and proposed for removal")
r <- pick("Kinase K", "PROTEIN");   chk(length(r) == 1 && grepl("RULE_R2", form$reason[r]), "ChEBI on a protein is flagged (R2)")
r <- pick("Orphan molecule", "SIMPLE_MOLECULE"); chk(length(r) == 1 && form$proposed_ChEBI[r] == "CHEBI:16002", "molecule without a code gets its ChEBI id")
okdf <- read.xlsx(file.path(tmp, "form.xlsx"), sheet = "3_names_already_ok")
chk("Ligand L" %in% okdf$name, "a correct ChEBI code (name only a synonym) is accepted")

# ---- the person fills in the form: keep the prefilled rows, add one custom row
rr <- pick("Kinase  K inactive", "PROTEIN")
if (length(rr)) { form$YOUR_DECISION[rr] <- "CUSTOM"; form$YOUR_HGNC[rr] <- "PRTB" }   # typed as a symbol
wb <- loadWorkbook(file.path(tmp, "form.xlsx")); writeData(wb, "1_decisions", form); saveWorkbook(wb, file.path(tmp, "form_filled.xlsx"), overwrite = TRUE)

# ---- step 2
options(finder.form = file.path(tmp, "form_filled.xlsx"), finder.out_xml = file.path(tmp, "model_annotated.xml"))
source(file.path(root, "apply_decisions.R"))
new <- read_model_species(file.path(tmp, "model_annotated.xml")); old <- read_model_species(model)
get <- function(df, id, col) df[[col]][df$id == id]
chk(get(new, "s5", "hgnc") == "HGNC:1004", "RNA s5 now carries HGNC:1004")
chk(get(new, "s8", "hgnc") == "", "ion s8 lost its HGNC code")
chk(get(new, "s8", "chebi") == "CHEBI:29108", "ion s8 kept its ChEBI code")
chk(get(new, "s3", "chebi") == "", "protein s3 lost its ChEBI code")
chk(get(new, "s10", "hgnc") == "HGNC:1002", "CUSTOM symbol PRTB was resolved to HGNC:1002 on s10")
chk(get(new, "s13", "chebi") == "CHEBI:16002", "molecule s13 got CHEBI:16002")
chk(identical(old$name, new$name) && identical(old$class, new$class), "names and classes unchanged")
cat("\nALL TESTS PASSED\n")
