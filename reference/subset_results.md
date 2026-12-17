# Subset a Dataframe Based on Conditions, Contrasts, and Additional Columns

This function subsets a dataframe by selecting specified condition
columns, contrast columns, and optionally extra columns. It also
supports selecting summary intensity columns for conditions, and ensures
that the intensity summary columns are selected in a specific order.

## Usage

``` r
subset_results(
  df,
  id_col = "name",
  condition_list,
  contrast_list,
  get_summaries = TRUE,
  extra_cols = NULL
)
```

## Arguments

- df:

  A dataframe from which to subset.

- id_col:

  A string specifying the name of the ID column. Default is "name".

- condition_list:

  A character vector of conditions. Columns matching these conditions
  followed by numbers will be selected.

- contrast_list:

  A character vector of contrasts. Columns starting with these contrasts
  will be selected.

- get_summaries:

  A logical value indicating whether to include summary intensity
  columns for the specified conditions. The intensity summary columns
  include mean, standard deviation, min, max, quartiles, IQR, missing
  counts, and measured counts. Default is TRUE.

- extra_cols:

  A character vector of additional column names to include in the
  subset. The columns must exist in the dataframe. Default is NULL,
  meaning no extra columns will be selected.

## Value

A dataframe containing the selected columns in the following order: ID
column, extra columns (if specified), condition columns (including
intensity summary columns if `get_summaries` is TRUE in the specified
order), and contrast columns.

## Examples

``` r
# Example dataframe
df <- data.frame(
  name = c("A", "B", "C"),
  cond1_1 = c(1, 2, 3),
  cond1_mean_intensity = c(10, 20, 30),
  contrastA_1 = c(100, 200, 300),
  col2 = c("X", "Y", "Z")
)

# Subset the dataframe with conditions and contrasts
subset_results(
  df,
  id_col        = "name",
  condition_list = c("cond1"),
  contrast_list  = c("contrastA"),
  extra_cols     = c("col2")
)
#>   name col2 cond1_1 cond1_mean_intensity contrastA_1
#> 1    A    X       1                   10         100
#> 2    B    Y       2                   20         200
#> 3    C    Z       3                   30         300
```
