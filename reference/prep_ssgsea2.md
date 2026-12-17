# Prepare Data for Single Sample Gene Set Enrichment Analysis (ssGSEA)

This function prepares the data from a SummarizedExperiment object for
ssGSEA analysis. It removes duplicated rows based on the rowData
sequence_window, creates a GCT object, and optionally writes the GCT
object to a file.

## Usage

``` r
prep_ssgsea2(se, file = "")
```

## Arguments

- se:

  A SummarizedExperiment object.

- file:

  A character string indicating the file name to save the GCT object.
  Defaults to an empty string, which means the GCT object will not be
  saved to a file.

## Value

A list with the following elements:

- "data":

  A GCT object with the unique rows from the input SummarizedExperiment
  object.

- "path":

  A character string indicating the path of the saved GCT file, if
  applicable.

- "duplicated":

  A SummarizedExperiment object containing the duplicated rows removed
  from the input object.

## Examples

``` r
if (FALSE) { # \dontrun{
# Create a SummarizedExperiment object (se) here
# ...
result <- prep_ssgsea2(se)
result <- prep_ssgsea2(se, file = "output")
} # }
```
