# test_diff_limma

test_diff_limma

## Usage

``` r
test_diff_limma(
  se,
  design_formula = formula(~0 + condition),
  advanced_contrast = NULL,
  fdr.type = c("Strimmer's qvalue(t)", "Strimmer's qvalue(p)", "BH", "Storey's qvalue"),
  n_missing = NULL,
  perc_missing = NULL
)
```

## Arguments

- se:

  SummarizedExperiment with groups as condition column of colData

- design_formula:

  formula object specifying the design of the linear model. Best left
  unchanged

- advanced_contrast:

  character vector specifying the contrasts to be tested. e.g.
  c("condA_vs_condB" = "condA - condB", "condB_vs_sctrl" = "condB -
  (condA + condC)/2"). Unnamed elements are named by replacing `" - "`
  with `"_vs_"`, so `"condA - condB"` alone gives `condA_vs_condB_diff`
  columns.

- fdr.type:

  character string specifying the method to use for multiple testing
  correction. Default is "Strimmer's qvalue(t)".

- n_missing:

  Integer or `NULL`. Per contrast, drop proteins with more than this
  many missing values in any group the contrast depends on, before the
  multiple-testing correction. Mutually exclusive with `perc_missing`.

- perc_missing:

  Numeric in \[0, 1\] or `NULL`. As `n_missing`, but as a fraction of
  the group size; `0.33` reproduces the usual "less than a third
  missing" rule, applied only to the groups in that contrast. Leave both
  `NULL` to test everything (the old behaviour). A protein dropped for
  one contrast gets `NA` in that contrast's columns only.

## Value

SummarizedExperiment with the results of the test added to the rowData
