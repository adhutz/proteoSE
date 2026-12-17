# Extract and Combine LIMMA Results from a List of SummarizedExperiments

Iterates over a named list of
[`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
objects produced by DEP2, extracts the LIMMA differential expression
results from `rowData()`, and returns a single tidy long-format data
frame with one row per protein x comparison x dataset combination.

## Usage

``` r
combine_limma_outputs(
  x,
  id_cols = c("name", "ID", "gene_names", "protein_ids"),
  imputation_prefix = c(imp_ = "imputed", nonimp_ = "non-imputed")
)
```

## Arguments

- x:

  A **named** list of
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  objects. Names are used to populate the `dataset` column in the output
  and are therefore required. A common naming convention is to prefix
  names with `"imp_"` or `"nonimp_"` to distinguish imputed from
  non-imputed results (see `imputation_prefix`).

- id_cols:

  Character vector. Non-metric `rowData` columns to retain as
  identifiers in the output. Default:
  `c("name", "ID", "gene_names", "protein_ids")`.

- imputation_prefix:

  Named character vector mapping dataset name prefixes to imputation
  status labels, or `NULL` to skip adding an `imputation_status` column.
  Default: `c(imp_ = "imputed", nonimp_ = "non-imputed")`.

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
one row per protein x comparison x dataset, containing:

- `dataset`:

  Name of the source SE object from `names(x)`.

- `row_id`:

  Original `rownames` of the SE, useful for re-joining to the source
  object.

- id columns:

  All columns listed in `id_cols` (e.g. `name`, `ID`, `gene_names`,
  `protein_ids`).

- `comparison`:

  The contrast name as defined in DEP2 (e.g. `"Treatment_vs_Control"`).

- `log2fc`:

  Log2 fold-change (`_diff` column).

- `pval`:

  Raw p-value (`_p.val` column).

- `adj_pval`:

  Adjusted p-value (`_p.adj` column).

- `abs_log2fc`:

  Absolute log2 fold-change.

- `imputation_status`:

  Imputation label derived from the dataset name prefix, or `NA` if no
  prefix matched. Omitted when `imputation_prefix = NULL`.

## Details

### Expected `rowData` structure

The function selects columns matching the regex
`(_p\.adj|_diff|_p\.val)$`, which is the column naming convention used
by DEP2 / limma for adjusted p-values, log2 fold-changes, and raw
p-values respectively. All other `rowData` columns are dropped except
those listed in `id_cols`.

### Pivoting logic

Metric columns are first pivoted to long format (one row per metric),
the comparison prefix and metric type are parsed from the column name,
and the result is pivoted back to wide format so that each row
represents one protein x comparison combination with dedicated `log2fc`,
`pval`, and `adj_pval` columns.

### Imputation status

If `imputation_prefix` is non-`NULL`, an `imputation_status` column is
derived by matching the start of each `dataset` name against the names
of `imputation_prefix`. Dataset names that match no prefix receive `NA`.
Set `imputation_prefix = NULL` to suppress this column entirely.

### Downstream convenience columns

`abs_log2fc` (absolute log2 fold-change) is always added to the output
as it is almost universally needed for volcano plots and ranking.

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic usage
limma_df <- combine_limma_outputs(diff_final)

# Custom identifier columns
limma_df <- combine_limma_outputs(
  diff_final,
  id_cols = c("name", "ID", "gene_names", "protein_ids", "gene_primary")
)

# Custom imputation prefixes
limma_df <- combine_limma_outputs(
  diff_final,
  imputation_prefix = c(imp_ = "imputed", raw_ = "raw")
)

# Suppress imputation_status column
limma_df <- combine_limma_outputs(diff_final, imputation_prefix = NULL)
} # }
```
