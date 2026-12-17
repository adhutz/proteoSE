# Convert Log2 Differences to Fold Change in SummarizedExperiment Object

This function takes a SummarizedExperiment object and adds new columns
containing fold-changes. The function looks for columns ending with
"\_diff" in the `rowData` slot and uses dplyr::mutate to 'unlog' them
from log2 scale. It preserves `NA` values in the input and returns a
modified SummarizedExperiment object. The function also checks to ensure
that the rowData of the summarizedExperiment object remains identical
before and after the transformation, except for the newly created fold
change columns. Upon success, it prints a confirmation message and lists
the names of the newly added columns.

## Usage

``` r
log2fc_to_fc(se)
```

## Arguments

- se:

  A SummarizedExperiment object. This object should contain rowData with
  columns that end with "\_diff", representing log2 differences.

## Value

A SummarizedExperiment object with the same structure, but with
additional columns where log2 values are converted to fold change.

## Examples

``` r
# Assuming `se` is a SummarizedExperiment object:
# se <- log2fc_to_fc(se)
```
