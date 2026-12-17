# Prepare ranked gene lists from a SummarizedExperiment for GSEA

Extracts ranking statistics from a wide data frame derived from a
`SummarizedExperiment` and returns a named list of sorted numeric
vectors, suitable for GSEA workflows such as
[`clusterProfiler::compareCluster()`](https://rdrr.io/pkg/clusterProfiler/man/compareCluster.html).

## Usage

``` r
prep_gse(
  se,
  contrasts = "all",
  stat_suffix = "_diff",
  gene_col = "name",
  deduplicate_method = c("first", "max_abs", "max", "mean")
)
```

## Arguments

- se:

  A `SummarizedExperiment` object.

- contrasts:

  Character vector of contrast names, or `"all"` to use all available
  contrasts.

- stat_suffix:

  Suffix identifying statistic columns in the wide data frame. Default
  is `"_diff"`.

- gene_col:

  Name of the gene identifier column. Default is `"name"`.

- deduplicate_method:

  Method to handle duplicated gene identifiers. One of:

  - `"first"`: keep first occurrence

  - `"max_abs"`: keep value with largest absolute statistic

  - `"max"`: keep largest statistic

  - `"mean"`: average statistics per gene

  Default is `"first"`.

## Value

A named list of ranked numeric vectors.
