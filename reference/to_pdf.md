# Plot to pdf

Convenience function to print plots as pdf document.

## Usage

``` r
to_pdf(.data, filename, w = 7, h = 7)
```

## Arguments

- .data:

  plot object (ggplot, base plot object, or a ComplexHeatmap Heatmap /
  HeatmapList, which is drawn with ComplexHeatmap::draw())

- filename:

  String specifying filename. Can also specify path.

- w:

  width in inches

- h:

  height in inches

## Value

plot
