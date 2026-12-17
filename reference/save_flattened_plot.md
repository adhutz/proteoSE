# Flatten and save a ggplot as an Illustrator-friendly PDF

Convenience wrapper: flattens point layers with flatten_plot_points(),
then saves via cairo_pdf so the remaining vector elements (text, axes,
legend) stay crisp and editable.

## Usage

``` r
save_flattened_plot(
  plot,
  filename,
  dpi = 600,
  width = 7,
  height = 6,
  layer_geoms = c("GeomPoint", "GeomJitter")
)
```

## Arguments

- plot:

  A ggplot object

- filename:

  Output path, e.g. "volcano.pdf"

- dpi:

  Raster resolution for point layer(s). Default 600.

- width, height:

  Figure size in inches (matches ggsave defaults)

- layer_geoms:

  Passed to flatten_plot_points()

## Value

Invisibly, the flattened ggplot object.
