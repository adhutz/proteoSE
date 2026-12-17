# Convert Spectronaut PTM Report to PhosphoExperiment (deprecated)

**Deprecated.** Use
[`read_ptm_to_ppe`](https://adhutz.github.io/proteoSE/reference/read_ptm_to_ppe.md)
with `source = "spectronaut"` instead. This older Spectronaut converter
is retained unchanged because it builds a different intermediate schema
(notably the `use_id = "collapse_key_gene"` identifier) than the current
engine.

This function reads in a long-format Spectronaut PTM report (Moritz
style), processes it, and outputs a PhosphoExperiment object, a long
dataframe, a wide dataframe, or a list of all three depending on
`output_type`.

## Usage

``` r
sn_ptm_to_ppe(
  file,
  sep = "_rep_",
  filt = c("reverse", "potential_contaminant"),
  experimental_design = NA,
  output_type = "ppe",
  assay_name = "orig_assay",
  mod_type = "Phospho (STY)",
  site_prob = 0.75,
  use_id = "collapse_key_gene"
)
```

## Arguments

- file:

  Path to Spectronaut export file (TSV) or a data.frame

- sep:

  Separator between condition and replicate in sample labels. Default:
  "*rep*"

- filt:

  Character vector of columns used to filter out contaminants. Default:
  c("reverse", "potential_contaminant")

- experimental_design:

  Optional data.frame with columns: label, sample, condition, replicate

- output_type:

  Output type: one of "long_df", "wide_df", "ppe", or "all". Default:
  "ppe"

- assay_name:

  Name of the assay in the final PhosphoExperiment object. Default:
  "orig_assay"

- mod_type:

  Character vector of modification types to retain (e.g., "Phospho
  (STY)"). Default: "Phospho (STY)"

- site_prob:

  numeric vector for modifications probabilities to retain (e.g., 0.75).
  Default: 0.75

- use_id:

  Character vector to choose for your "ID" in all subsequent analysis
  and plots default: "collapse_key_gene")

## Value

Depending on `output_type`, returns:

- `"ppe"`: a PhosphoExperiment object

- `"long_df"`: a long-format cleaned tibble

- `"wide_df"`: a wide-format tibble after pivot

- `"all"`: a named list with all three components
