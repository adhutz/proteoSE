# Create a 2D plot_scatter

Plots two columns against each other and marks entries that differ more
than standard_dev SD. This calculation is performed as a moving window.

## Usage

``` r
plot_scatter(
  df,
  col_x,
  col_y,
  col_label = "gene_names",
  show_labels = TRUE,
  title = "",
  standard_dev = 2,
  window = 1
)
```

## Arguments

- df:

  data for plotting

- col_x:

  string column name of x-axis data

- col_y:

  string column name of y-axis data

- col_label:

  string column name of labels

- show_labels:

  Boolean show labels on plot

- title:

  string plot title

- standard_dev:

  int difference to sd that specifies highlighted entries

- window:

  rolling window for which sd is calculated

## Value

list containing the scatterplot and dfs for highlighted entries
