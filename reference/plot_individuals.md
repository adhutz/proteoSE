# Plot Individual Antigen Differences

This function generates a scatter plot visualizing the difference
between the intensity of a sample and the control mean for individual
data points in a data frame. Points are colored based on whether they
meet specified threshold criteria for both axes.

## Usage

``` r
plot_individuals(
  df,
  x,
  y,
  cut_x,
  cut_y,
  max.overlaps = 10,
  ctrl_condition = "ctrl",
  scaled = FALSE,
  min.segment.length = 0
)
```

## Arguments

- df:

  A data frame containing the data to be plotted.

- x:

  A string representing the column name for the x-axis variable (the
  difference between sample intensity and control mean).

- y:

  A string representing the column name for the y-axis variable (sample
  intensity).

- cut_x:

  A numeric value specifying the threshold for the x-axis variable,
  above which points are highlighted.

- cut_y:

  A numeric value specifying the threshold for the y-axis variable,
  above which points are highlighted.

- max.overlaps:

  A numeric value indicating the maximum number of overlapping labels
  for the text. Defaults to `10`.

- ctrl_condition:

  A string specifying the control condition name, used for labeling the
  plot. Defaults to `"ctrl"`.

- scaled:

  A logical value indicating whether the y-axis should be labeled as
  scaled. Defaults to `FALSE`.

- min.segment.length:

  Minimum length of segments for labels

## Value

A `ggplot2` object representing the scatter plot with points color-coded
based on whether they meet the threshold criteria. Points above the
threshold are labeled with their `name`.

## Details

The function uses `ggplot2` to create a scatter plot where points are
highlighted and labeled if they meet or exceed the specified `cut_x` and
`cut_y` values. Labels for points are added using `geom_text_repel` to
reduce overlap.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming `df` is a valid data frame with relevant columns:
plot_individuals(df, x = "diff_sample1", y = "sample1", cut_x = 1, cut_y = 10)

} # }
```
