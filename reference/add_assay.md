# Add assay to se

Convinience function to add a new assay directly as the main assay. The
old assay is retained.

## Usage

``` r
add_assay(se, new_assay, name, withDimnames = TRUE)
```

## Arguments

- se:

  Summarized experiment

- new_assay:

  Assay to add as the main assay (first in the assays() list)

- name:

  Name of the added assay

- withDimnames:

  Logical; passed to `SummarizedExperiment::assays<-`. If `TRUE`
  (default), the dimnames of the new assay are checked against those of
  `se`.

## Value

se with added assay. Old main assay is retained.
