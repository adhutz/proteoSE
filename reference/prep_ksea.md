# Prepare KSEA input data from SummarizedExperiment object

This function processes a SummarizedExperiment object and extracts
relevant information for the given contrast. The output is a data frame
containing Protein, Gene, Peptide, Residue.Both, p-value, and fold
change (FC) columns, filtered to exclude rows with missing values.

## Usage

``` r
prep_ksea(se, contrast)
```

## Arguments

- se:

  A SummarizedExperiment object containing the input data.

- contrast:

  A character string specifying the contrast of interest.

## Value

A data frame with columns: Protein, Gene, Peptide, Residue.Both, p, and
FC.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming 'se' is a SummarizedExperiment object and 'contrast' is a character string
# representing the contrast of interest:
prep_ksea_data <- prep_ksea(se, contrast)
} # }
```
