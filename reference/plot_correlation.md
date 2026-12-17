# Create a correlation plot with different conditions and labels

This function takes a dataframe and creates a scatter plot with
correlation analysis, highlighting points based on certain criteria such
as being in a gene list or having a rank among the top N differences.

## Usage

``` r
plot_correlation(
  df,
  x_column,
  y_column,
  label_names,
  gene_list = c(""),
  top_genes = 20,
  max.overlaps = Inf
)
```

## Arguments

- df:

  A data frame with columns for x, y, and label names.

- x_column:

  Character string specifying the column name for the x-axis values.

- y_column:

  Character string specifying the column name for the y-axis values.

- label_names:

  Character string specifying the column name for the labels.

- gene_list:

  A character vector of gene names to be highlighted. Default is an
  empty vector.

- top_genes:

  Integer specifying the number of top differing proteins to consider.
  Default is 20.

- max.overlaps:

  Integer specifying the maximum number of overlapping labels. Default
  is Inf.

## Value

A list containing the plot and subsets of the data used for each part of
the plot.
