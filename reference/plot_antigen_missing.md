# Plot Antigen Missing Data Visualization

This function creates a detailed plot to visualize missing data
patterns, highlighting the percentage of missing data in test and
control conditions. It also allows for the labeling of specific targets.

## Usage

``` r
plot_antigen_missing(
  se,
  test_condition,
  ctrl_condition,
  quantile = 0.1,
  perc_low_ctrl = 80,
  targets = data.frame(name = character(0), target = character(0))
)
```

## Arguments

- se:

  A `SummarizedExperiment` object containing the data to be analyzed.

- test_condition:

  A string naming the test condition to analyze.

- ctrl_condition:

  A string naming the control condition to compare against.

- quantile:

  A numeric value indicating the quantile cutoff for low intensity in
  the control condition. Defaults to `0.1`.

- perc_low_ctrl:

  A numeric threshold for filtering antigens based on the percentage of
  low-intensity measurements in the control condition. Defaults to `80`.

- targets:

  A data frame with `name` and `target` columns to highlight specific
  targets. Defaults to an empty data frame.

## Value

A `ggplot2` object showing a plot with points representing antigens,
color-coded based on their missing data percentages, and optionally
labeled.

## Details

The function calculates missing and measured data percentages, applies
quantile-based cutoffs for low intensity, and generates a scatter plot
with facets showing different categories of missing data in the test and
control conditions. The visualization helps identify patterns of data
availability.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming `se` is a `SummarizedExperiment` object with relevant data:
plot_antigen_missing(
  se,
  test_condition = "test_cond",
  ctrl_condition = "control_cond",
  quantile       = 0.05,
  perc_low_ctrl  = 70
)

} # }
```
