# Flatten point layers of a ggplot for lightweight vector export

Volcano plots (and other scatter-heavy ggplots) become bloated as
PDF/EPS because every point is stored as its own vector path.
Illustrator then has to handle thousands of objects, which tanks
performance. This function rasterises only the point-type layer(s)
(geom_point/geom_jitter by default) at a high DPI, while leaving axes,
titles, legends, and text labels (e.g. ggrepel gene names) as normal
editable vector objects.

## Usage

``` r
flatten_plot_points(
  plot,
  dpi = 600,
  layer_geoms = c("GeomPoint", "GeomJitter")
)
```

## Arguments

- plot:

  A ggplot object

- dpi:

  Raster resolution for the flattened layer(s). 600 is a safe default
  for print figures; use 900-1200 if you need to zoom in a lot.

- layer_geoms:

  Character vector of geom classes to rasterise. Defaults to point-type
  geoms only – text/labels are left vector on purpose so gene names etc.
  stay editable.

## Value

A ggplot object, identical in appearance, with the target layers
replaced by rasterised equivalents.

## Details

At dpi \>= 600 the rasterised points are visually indistinguishable from
vector points in print, but the exported file collapses from thousands
of paths down to one embedded image for that layer.

Requires the `ggrastr` package: install.packages("ggrastr")
