# Make se compatible to iSEE

Transform summarized experiment. The result is a summarized experiment
of the type "SingleCellExperiment" to allow dimensional reduction plots.
GO-enrichment is registered from the metadata as a feature set
collection and p-values and differences are registered to be plotted via
volcano plots. \#'

## Usage

``` r
se_to_isee(se, PValuePatterns = "p.val", LogFCPatterns = "_diff")
```

## Arguments

- se:

  summarized experiment

- PValuePatterns:

  Character vector of column-name patterns identifying p-value columns
  to register for volcano plots (default `"p.val"`).

- LogFCPatterns:

  Character vector of column-name patterns identifying log fold-change
  columns to register for volcano plots (default `"_diff"`).

## Value

se summarized experiment with registered features
