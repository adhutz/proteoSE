# Convert a SummarizedExperiment object to a long format data frame

This function takes a SummarizedExperiment object and converts it to a
long format data frame. It allows the user to specify the assays to
include in the output data frame.

## Usage

``` r
se_to_long(se, assays_ = NULL)
```

## Arguments

- se:

  A SummarizedExperiment object.

- assays\_:

  A character vector of assay names to include in the output data frame.
  Default is `NULL`, which selects all assays.

## Value

A data frame in long format with assay values, rowData, and colData
combined.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming 'se' is a SummarizedExperiment object
result <- se_to_long(se, assays_ = c("assay1", "assay2"))

# To select all assays
result_all <- se_to_long(se)
} # }
```
