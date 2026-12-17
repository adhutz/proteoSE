# Add statistical summaries to SummarizedExperiment

This function calculates various statistical summaries for protein
intensities in a SummarizedExperiment object. The user can specify which
statistics to compute via the `type` argument, with the default being
"all" to calculate all available statistics. The computed statistics are
merged back into the `rowData` of the SummarizedExperiment object.

## Usage

``` r
add_stats(se, type = "all")
```

## Arguments

- se:

  A `SummarizedExperiment` object containing the protein data to be
  summarized.

- type:

  A character vector specifying which statistics to calculate. Options
  include:

  "all"

  :   (default) calculates all available statistics (mean, sd, min, max,
      percentiles, IQR, counts).

  Custom set, e.g. `c("mean", "sd", "min")`

  :   selects only the specified statistics. Available options are:

      - "mean": Mean intensity

      - "sd": Standard deviation

      - "min": Minimum intensity

      - "max": Maximum intensity

      - "p25": 25th percentile intensity

      - "p50": 50th percentile (median) intensity

      - "p75": 75th percentile intensity

      - "iqr": Interquartile range

      - "missing_count": Count of missing (NA) values

      - "measured_count": Count of non-NA values

## Value

The updated `SummarizedExperiment` object with the selected statistics
added to the `rowData`.

## Examples

``` r
if (FALSE) { # \dontrun{
# Example usage with default (all statistics):
updated_se <- add_stats(se)

# Example usage to return only mean, sd, and min statistics:
updated_se_selected <- add_stats(se, type = c("mean", "sd", "min"))

# Example usage to calculate mean and missing_count only:
updated_se_mean_missing <- add_stats(se, type = c("mean", "missing_count"))

} # }
```
