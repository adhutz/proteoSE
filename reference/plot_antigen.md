# Plot Antigen Intensities and Differences

This function creates patient-wise plots of protein intensity
differences for a given contrast between conditions in a
`SummarizedExperiment` object. Optionally, intensities can be z-scaled.
For z-score calculation, additional conditions can be included. The
function also generates an overlap plot that depicts in how many
patients the given proteins were above the thresholds.

## Usage

``` r
plot_antigen(
  se,
  contrast,
  additional_sets = "none",
  scale = FALSE,
  min_diff = 1,
  min_intensity = 10,
  max.overlaps = 40,
  min.segment.length = 0,
  targets = data.frame(name = character(0), target = character(0))
)
```

## Arguments

- se:

  A `SummarizedExperiment` object containing the experimental data.

- contrast:

  A string specifying the comparison between conditions in the format
  "test_vs_control".

- additional_sets:

  A character vector specifying additional condition sets to include in
  the analysis. Defaults to "none", meaning no additional sets are
  included. Set to "all" to include all conditions.

- scale:

  A logical value indicating whether to scale the data by
  z-transformation. Defaults to `FALSE`.

- min_diff:

  A numeric value specifying the minimum difference required for data
  points to be considered. Defaults to `1`.

- min_intensity:

  A numeric value specifying the minimum intensity for data points to be
  considered. Defaults to `10`. If scaled is set to TRUE, this needs to
  be changed to a lower value.

- max.overlaps:

  A numeric value indicating the maximum number of label overlaps
  allowed in the plot. Defaults to `40`.

- min.segment.length:

  Minimum length of the line segment drawn from a label to its point,
  passed to
  [`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html).
  Defaults to `0`.

- targets:

  A data frame containing `name` and `target` columns, specifying target
  proteins or features of interest. Defaults to an empty data frame.

## Value

A combined plot displaying individual and overlapping data points for
the specified contrast.

## Details

The function processes the `SummarizedExperiment` data to calculate the
mean of control samples and the differences between test samples and
control means. It generates individual plots for test samples and an
overlap plot for the specified conditions.

If the mean for the control condition is not already present in the
data, it is calculated using
[`proteoSE::add_stats()`](https://adhutz.github.io/proteoSE/reference/add_stats.md).

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming `se` is a valid SummarizedExperiment object and `contrast` is specified:
plot_antigen(se, contrast = "treatment_vs_control")

} # }
```
