# Guide

## 1. Install

Install R (4.0 or newer) and the packages:

```r
install.packages(c("xml2", "openxlsx"))
install.packages("stringdist")   # optional
```

## 2. The two databases

The scripts download them into the data folder you give (default `data/`) the first time:

| File | Official address | Manual download |
|---|---|---|
| `hgnc_complete_set.txt` | `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt` | https://www.genenames.org/download/archive/ : *Current tab separated hgnc_complete_set file* |
| `chebi.obo.gz` | `https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/chebi.obo.gz` | https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/ : the full `chebi.obo.gz` (about 50 MB; do not unzip) |

If a download fails (a firewall, a proxy), save the file by hand with exactly that name into the
data folder and run the script again. A `.info` file next to each download records its source, date,
size and md5; quote the date in your methods.

## 3. Step 1: the decision form

`Rscript find_annotations.R model.xml [data_dir] [output.xlsx]`

One row for each (class, name) of proteins, genes, RNAs, ions and simple molecules. Sheets:

- `0_read_me`: the legend.
- `1_decisions`: the rows you decide. Columns `YOUR_DECISION`, `YOUR_HGNC`, `YOUR_ChEBI`, `YOUR_NOTE`.
- `2_species_detail`: every species behind each row, with compartment and complex.
- `3_names_already_ok`: names whose codes already fit.

Confidence: `HIGH` (name equals an approved symbol or name), `MEDIUM` (alias, previous symbol,
or a Greek letter written as one letter such as beta to B), `LOW` (several genes carry the name, or a fuzzy hint).

Rules the form follows: (R1) an ion carries no HGNC code; (R2) a protein, gene or RNA carries no ChEBI code.

## 4. Your decision

| Value | Meaning |
|---|---|
| `APPLY` | use the proposed codes |
| `KEEP` | leave the species as it is |
| `CUSTOM` | use the codes you type in `YOUR_HGNC` (symbols or ids, `;` between) and `YOUR_ChEBI` |
| `NO_CODE` | remove the codes of that database |
| blank | no change |

## 5. Step 2: apply

`Rscript apply_decisions.R model.xml form.xlsx [data_dir] [new_model.xml]`

Every symbol and id is looked up again; unknown, withdrawn or obsolete codes are refused and listed
on the `refused` sheet. The new model is written next to the original, which is never touched.
`<model>_annotated_change_report.xlsx` holds the `changes`, `refused` and `checks` sheets. The checks
show that the file is well formed, the species counts are unchanged, nothing outside the species
list changed, and each intended code is present.

## 6. After applying

1. Open the new model once in CellDesigner.
2. Run your audit tool and compare the two versions.
3. Keep the form and the change report with your project notes.
