# Plot Signalome Map

This function creates a Signalome Map plot using the
PhosR::plotSignalomeMap function and customizes the appearance with
additional ggplot2 layers and a custom theme.

## Usage

``` r
plot_signalome_map(signalome_res, kinase_signalome_color)
```

## Arguments

- signalome_res:

  A data frame containing the Signalome results.

- kinase_signalome_color:

  A vector of colors for the kinases in the Signalome Map.

## Value

A ggplot object representing the Signalome Map plot.
