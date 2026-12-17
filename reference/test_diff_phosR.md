# Test Differential Phosphorylation

This function tests differential phosphorylation using a linear model
fit and an empirical Bayes approach.

## Usage

``` r
test_diff_phosR(
  ppe,
  contrast = c("treatment_vs_control"),
  test_all = FALSE,
  assay = "scaled"
)
```

## Arguments

- ppe:

  A PhosR object containing the phosphorylation data.

- contrast:

  A character vector specifying the contrasts to be tested. Default is
  "treatment_vs_control".

- test_all:

  A logical value indicating whether to test all possible contrasts or
  just the specified ones. Default is FALSE.

- assay:

  A character string specifying the assay to use for the analysis.
  Default is "scaled".

## Value

A modified PhosR object with the differential phosphorylation test
results added to the rowData.
