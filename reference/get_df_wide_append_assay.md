# Get Data in Wide Format with Specified/Available Assays Information from summarized experiment

This function converts a SummarizedExperiment object into a wide-format
data frame. It appends all or selected assays data to the regular DEP2
table created with DEP2::get_df_wide()

## Usage

``` r
get_df_wide_append_assay(se, assays = NULL)
```

## Arguments

- se:

  A SummarizedExperiment object containing the assay(s).

- assays:

  Optional character vector specifying the assay(s) to include. If NULL
  or not provided, all available assays from the SummarizedExperiment
  are used.

## Value

A data frame in wide format with selected/all assays data joined via
dplyr::full_join().

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming se_diff is an existing SummarizedExperiment object
df_out <- get_df_wide_append_assay(se_diff, assays = c("lfq_raw", "imputed_DEP2"))
df_out_all <- get_df_wide_append_assay(se_diff)  # Uses all available assays
} # }
```
