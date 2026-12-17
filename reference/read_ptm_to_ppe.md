# Read a PTM / phospho report into a PhosphoExperiment

Unified entry point for converting a post-translational-modification
(PTM) search-engine report into a
[`PhosphoExperiment`](https://rdrr.io/pkg/PhosR/man/PhosphoExperiment.html)
object. Dispatches to a source-specific reader based on `source`. This
consolidates the former
[`maxq_to_ppe()`](https://adhutz.github.io/proteoSE/reference/proteoSE-deprecated-ptm.md)
(MaxQuant) and
[`ptm_to_ppe()`](https://adhutz.github.io/proteoSE/reference/proteoSE-deprecated-ptm.md)
/
[`sn_ptm_to_ppe()`](https://adhutz.github.io/proteoSE/reference/sn_ptm_to_ppe.md)
(Spectronaut) functions, which are retained as deprecated aliases.

## Usage

``` r
read_ptm_to_ppe(file, source = c("maxquant", "spectronaut"), ...)
```

## Arguments

- file:

  Path to the report file (tab-delimited) or a pre-loaded data frame.

- source:

  Character scalar selecting the input format: `"maxquant"` for a
  MaxQuant `Phospho (STY)Sites.txt` table, or `"spectronaut"` for a
  Spectronaut PTM report. Default: `"maxquant"`.

- ...:

  Further arguments passed to the source-specific reader.

  `source = "maxquant"`

  :   `sep`, `filt`, `experimental_design`.

  `source = "spectronaut"`

  :   `sep`, `filt`, `experimental_design`, `output_type`, `assay_name`,
      `mod_type`, `site_prob`, `aggregate_multiplicity`, `use_id` (the
      `rowData` column used as the unique site identifier, default
      `"site"`).

## Value

A
[`PhosphoExperiment`](https://rdrr.io/pkg/PhosR/man/PhosphoExperiment.html)
object. For the Spectronaut reader with `output_type` other than
`"ppe"`, a data frame or list as documented for that reader.

## See also

[`aggregate_phospho`](https://adhutz.github.io/proteoSE/reference/aggregate_phospho.md),
[`PhosphoExperiment`](https://rdrr.io/pkg/PhosR/man/PhosphoExperiment.html)

## Examples

``` r
if (FALSE) { # \dontrun{
# MaxQuant
ppe <- read_ptm_to_ppe("Phospho (STY)Sites.txt", source = "maxquant")

# Spectronaut, aggregating peptide multiplicities by sum
ppe <- read_ptm_to_ppe(
  "Spectronaut_PTM_Report.tsv",
  source                 = "spectronaut",
  aggregate_multiplicity = "sum"
)
} # }
```
