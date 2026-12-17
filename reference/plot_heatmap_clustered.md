# Create a clustered heatmap from a given SummarizedExperiment object

Create a clustered heatmap from a given SummarizedExperiment object

## Usage

``` r
plot_heatmap_clustered(
  se,
  indicate = "condition",
  type = "centered",
  k = 3,
  ...
)
```

## Arguments

- se:

  A SummarizedExperiment object.

- indicate:

  A character string indicating the variable to be used for annotation.

- type:

  A character string indicating the type of heatmap.

- k:

  An integer specifying the number of clusters to be used in k-means
  clustering.

- ...:

  Additional arguments to be passed to the underlying
  ComplexHeatmap::Heatmap function.

## Value

A list containing the heatmap plot, a data frame with the heatmap data,
and a data frame with the protein clusters.

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming se_diff is a SummarizedExperiment object with appropriate data
result <- plot_heatmap_clustered(se_diff, indicate = "condition", type = "centered", k = 5)
result$plot
result$df
result$clusters
} # }
```
