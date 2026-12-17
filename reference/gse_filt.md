# Pre-filter GSEA Results Across Clusters

Applies a set of numerical and categorical filters to a clusterProfiler
GSEA result object and returns a data frame that retains any GO term
that passes the filter in *at least one* cluster. Terms that pass in one
cluster are therefore kept for *all* clusters in which they were
identified, enabling consistent cross-cluster visualisation.

## Usage

``` r
gse_filt(
  gsea_res,
  ont = "all",
  comparisons = "all",
  p.adj = 0.05,
  min_nes = 0,
  n_genes_cut = 0,
  gene_ratio_cut = 0
)
```

## Arguments

- gsea_res:

  A clusterProfiler result object. Accepted classes are
  `compareClusterResult` (multi-cluster), objects with a `result` slot
  (single-comparison GSEA/ORA), or anything directly coercible to a data
  frame. The underlying data frame must contain at least the columns
  `Cluster`, `ID`, `ONTOLOGY`, `p.adjust`, `NES`, `core_enrichment`, and
  `setSize`.

- ont:

  Character vector. GO ontology branches to retain. Valid values are
  `"BP"`, `"CC"`, `"MF"`, or `"all"` (default), which expands to all
  three.

- comparisons:

  Character vector. Cluster names to include. `"all"` (default) includes
  every cluster present in the data.

- p.adj:

  Numeric scalar. Adjusted p-value threshold. Only terms with
  `p.adjust <= p.adj` in at least one cluster are retained. Default:
  `0.05`.

- min_nes:

  Numeric scalar. Minimum absolute Normalised Enrichment Score. Default:
  `0` (no NES filter).

- n_genes_cut:

  Integer scalar. Minimum number of leading-edge genes
  (`core_enrichment`) required. Default: `0` (no filter).

- gene_ratio_cut:

  Numeric scalar. Minimum ratio of leading-edge genes to gene-set size
  (`n_genes / setSize`). Default: `0` (no filter).

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) / data
frame containing all rows from the input that belong to GO terms which
passed the filter in at least one cluster. All original columns are
retained, plus the computed columns described above.

## Details

### Computed columns added to the output

- `n_genes`:

  Number of leading-edge genes in `core_enrichment`, derived by counting
  `"/"` separators and adding 1. Assumes no leading or trailing slash.

- `gene_ratio`:

  `n_genes / setSize`.

- `gse_score`:

  \\-\log\_{10}(\text{p.adjust}) \times \|\text{NES}\|\\: a composite
  score balancing statistical significance with effect size, useful for
  ranking terms.

- `is_significant`:

  Logical; `TRUE` if `p.adjust <= p.adj`.

- `survived_filter`:

  Logical; `TRUE` if the term passed *all* filters in that specific
  cluster, `FALSE` otherwise.

- `n_survived`:

  Integer; number of clusters in which this GO term passed all filters.

### Filtering logic

Filters are applied per cluster x GO term row. A term is then retained
across *all* clusters in which it appears if it passes the filter in
*any* one cluster. This means a term significant in cluster A but not
cluster B will still appear for cluster B (with
`survived_filter = FALSE`), preserving the ability to compare enrichment
patterns across the full set of clusters.

## Examples

``` r
if (FALSE) { # \dontrun{
# Basic usage -- default filters
res <- gse_filt(gsea_res = my_gsea)

# Stricter filtering, BP only, subset of clusters
res <- gse_filt(
  gsea_res       = my_gsea,
  ont            = "BP",
  comparisons    = c("Cluster1", "Cluster2"),
  p.adj          = 0.01,
  min_nes        = 1.5,
  n_genes_cut    = 5,
  gene_ratio_cut = 0.1
)

# Inspect how many terms survived per cluster
res |>
  dplyr::filter(survived_filter) |>
  dplyr::count(Cluster)
} # }
```
