# Add Significance Information to a SummarizedExperiment Object

This function takes a SummarizedExperiment object, calculates
significance information, and adds it to the rowData.

## Usage

``` r
add_significance(se, p_thr = 0.05, diff_thr = 1)
```

## Arguments

- se:

  A SummarizedExperiment object.

- p_thr:

  A numeric value for the p-value threshold (default: 0.05).

- diff_thr:

  A numeric value for the difference threshold (default: 1).

## Value

A SummarizedExperiment object with added significance information.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming 'se' is a SummarizedExperiment object
se_with_sign <- add_significance(se)
} # }
```
