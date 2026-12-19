# CellDesigner Annotation Finder 

Finds, checks and applies **HGNC** (gene) and **ChEBI** (chemical) codes for the species of a
[CellDesigner](https://www.celldesigner.org) SBML model, offline, with two public databases:

- `hgnc_complete_set.txt` from [HGNC](https://www.genenames.org/download/archive/)
- `chebi.obo.gz` from [ChEBI](https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/)

Everything is plain R. Nothing is sent to a web service except the two database downloads.

## How it works

| Step | Script | What it does |
|---|---|---|
| 1 | `find_annotations.R` | Reads the model, checks the codes it already carries and proposes codes for species without any. Writes an Excel **decision form**. The model is not changed. |
| 2 | you | Review the form. For each name choose `APPLY`, `KEEP`, `CUSTOM` or `NO_CODE`. |
| 3 | `apply_decisions.R` | Applies your decisions to a **copy** of the model and writes a change report with a verification table. |

Check the result in CellDesigner and with an audit tool (for example
[CellDesigner-Model-Audit-Tool](https://github.com/babak-bb/celldesigner-model-audit-tool)) before you use it.

## Quick start

```
Rscript find_annotations.R my_model.xml data
# edit my_model_decision_form.xlsx, sheet 1_decisions
Rscript apply_decisions.R my_model.xml my_model_decision_form.xlsx data
```

The first run downloads the two database files into `data/`. If a download fails, the script
says which file is missing and where to get it by hand (see [docs/GUIDE.md](docs/GUIDE.md)).

## Requirements

R 4.0 or newer, packages `xml2` and `openxlsx`; `stringdist` is optional (gives fuzzy hints for
names that match nothing). ChEBI needs about 2 to 3 GB of memory while it is read.

## Self-test

`Rscript tests/run_tests.R` (run it from the repository folder) runs the whole pipeline on a tiny fictional model and fictional
mock databases in `examples/`. It needs no download.

## Limits

- A name match is evidence, not proof. Read every proposal marked `MEDIUM` or `LOW`.
- Species inside complexes are never given codes of their own; a complex may carry its members' codes.
- The script edits only the code lines (`rdf:li` entries) of species; everything else in the file
  stays byte for byte as it was, and the change report proves it.

Licence: MIT.
