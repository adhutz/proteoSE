# Reduce GO Term Redundancy by Removing Ancestral Terms

Removes redundant (broad/ancestral) GO terms from a clusterProfiler GSEA
result, retaining the most specific (leaf-like) terms. Specificity is
determined using a pre-built parent-offspring table: if a GO term acts
as an ancestor of other terms present in the data across *all* its
occurrences, it is removed. The NES score plays no role in this
reduction.

## Usage

``` r
reduce_terms(gsea_res, ont = "all", terms)
```

## Arguments

- gsea_res:

  A clusterProfiler result object or data frame. Must contain at least
  columns `ID` and `is_significant`. If a `Cluster` column is present
  (i.e. a multi-cluster `compareClusterResult`), parent detection is
  performed within each cluster independently before aggregating across
  the full data set.

- ont:

  Character vector. GO ontology branches to retain before reduction. One
  or more of `"BP"`, `"CC"`, `"MF"`, or `"all"` (default), which expands
  to all three. Note: if `gsea_res` does not contain an `ONTOLOGY`
  column this filter is silently skipped.

- terms:

  A data frame with at least columns `ID`, `parents`, and `n_children`,
  as produced by
  [`build_go_terms`](https://adhutz.github.io/proteoSE/reference/build_go_terms.md).
  `parents` should be a pipe-separated (`"|"`) string of ancestor GO
  IDs, or `NA` for root terms.

## Value

The input data frame with redundant ancestral GO terms removed and the
following columns added:

- `parents_in_group`:

  Character. Pipe-separated set of all parent IDs observed in the same
  group (cluster or full data set).

- `is_parent_in_cluster`:

  Logical. `TRUE` if this term's ID appears as a parent of another term
  in its group.

- `n_term_in_df`:

  Integer. Number of times this GO term appears across the full data
  set.

- `n_is_parent_in_df`:

  Integer. Number of times this term was flagged as a parent.

- `perc_is_parent_in_df`:

  Numeric. Fraction of occurrences where the term was a parent
  (`n_is_parent_in_df / n_term_in_df`).

- `n_is_significant_in_df`:

  Integer. Number of clusters in which this term was significant.

## Details

### Reduction algorithm

1.  The GSEA result is joined to `terms` to bring in the `parents`
    column.

2.  Optionally filtered to the requested `ont` branches.

3.  Within each group (cluster x dataset, or dataset-wide if no
    `Cluster` column), the set of all parent IDs referenced by any term
    in the group is collected.

4.  Each term is flagged `is_parent_in_cluster = TRUE` if its own `ID`
    appears in that parent set – i.e. it is an ancestor of at least one
    other term in the same group.

5.  Across the full data set (grouped by `ID`), the fraction of
    occurrences where the term was flagged as a parent is computed
    (`perc_is_parent_in_df`).

6.  Terms where `perc_is_parent_in_df == 1` – i.e. the term was *always*
    a parent, never a leaf – are removed.

### What is and is not removed

A term is only removed if it is a parent in *every* cluster it appears
in. A term that is a parent in some clusters but a leaf in others is
retained, preserving cross-cluster comparability.

### NES not considered

The reduction is purely topology-based. Two terms with the same
`core_enrichment` genes but different specificity will always resolve to
the more specific (smaller `n_children`) term, regardless of NES
magnitude.

## Examples

``` r
if (FALSE) { # \dontrun{
terms <- build_go_terms()

reduced <- reduce_terms(
  gsea_res = my_gsea_filtered,
  ont      = "BP",
  terms    = terms
)

# How many terms were removed?
nrow(my_gsea_filtered) - nrow(reduced)
} # }
```
