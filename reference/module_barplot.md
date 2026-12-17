# Create a bar plot with error bars for the given data

This function takes a matrix and a signalome result, processes the data,
and creates a bar plot with error bars. It returns a list of ggplot
objects, one for each module in the signalome result.

## Usage

``` r
module_barplot(mat, signalome_res)
```

## Arguments

- mat:

  A matrix containing the data to be plotted

- signalome_res:

  A list containing the results of the signalome analysis

## Value

A list of ggplot objects, one for each module in the signalome result
