# Plot Overlap of Antigen Intensity Differences

This function creates a summary plot that visualizes the overlap of
proteins based on the mean difference and mean intensity across multiple
samples. It highlights the distribution of data points that meet certain
criteria and optionally labels specific targets.

## Usage

``` r
plot_overlap(
  df = temp_df,
  test_condition = "MGN_ag_neg",
  ctrl_condition = "ctrl",
  min_diff = 0,
  min_intensity = 1,
  targets = data.frame(name = character(0), target = character(0)),
  scaled = FALSE,
  samples = NULL,
  min.segment.length = 0,
  max.overlaps = 10
)
```

## Arguments

- df:

  A data frame containing the processed data, with columns representing
  sample intensities and differences. Defaults to `temp_df`.

- test_condition:

  A string specifying the condition name used for filtering and
  plotting. Defaults to `"MGN_ag_neg"`.

- ctrl_condition:

  A string representing the control condition name, used for labeling
  the plot. Defaults to `"ctrl"`.

- min_diff:

  A numeric value specifying the minimum difference required for data
  points to be considered. Defaults to `0`.

- min_intensity:

  A numeric value specifying the minimum intensity for data points to be
  considered. Defaults to `1`.

- targets:

  A data frame with `name` and `target` columns for highlighting
  specific targets. Defaults to an empty data frame.

- scaled:

  A logical value indicating whether the y-axis should be labeled as
  scaled. Defaults to `FALSE`.

- samples:

  A character vector specifying which sample columns to include. If
  `NULL`, samples matching the condition pattern are selected
  automatically.

- min.segment.length:

  A numeric value specifying the minimum segment length for the text
  labels. Defaults to `0`.

- max.overlaps:

  A numeric value indicating the maximum number of overlapping labels
  for the text. Defaults to `10`.

## Value

A `ggplot2` object representing a scatter plot that shows antigen
overlap based on mean differences and intensities, with options for
customized labeling and color coding.

## Details

The function processes input data to compute summaries for each antigen
and plots them based on the number of samples in which they are
detected. Points can be color-coded by target if provided, and labeled
to show individual antigens and patients.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming `df` is a valid data frame with appropriate columns:
plot_overlap(df, condition = "condition1", ctrl = "control1", targets = targets_df)

} # }
```
