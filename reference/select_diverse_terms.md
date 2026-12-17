# Select a Diverse and Balanced Set of GO Terms

Chooses a representative, non-redundant subset of GO terms from a
filtered GSEA result by stratifying terms into `n_quantiles` bins of a
chosen diversity variable, picking the top `n_per_stratum` terms per
bin, and then optionally upsampling under-represented ontologies so that
BP/CC/MF contribute equally. Specific terms can be pinned to the output
via `keep_keywords`.

## Usage

``` r
select_diverse_terms(
  gsea_res,
  ont = "all",
  terms = NULL,
  which_diverse = c("NES", "rank", "gene_ratio", "n_children"),
  n_per_stratum = 3,
  n_quantiles = 3,
  keep_keywords = NULL,
  keywords_only = FALSE,
  balance_ont = TRUE
)
```

## Arguments

- gsea_res:

  A clusterProfiler result object or data frame. Must contain columns
  `ONTOLOGY`, `ID`, `Description`, and the column named by
  `which_diverse`. A `Cluster` column is optional; its presence
  activates multi-cluster mode.

- ont:

  Character vector. Ontology branches to retain. One or more of `"BP"`,
  `"CC"`, `"MF"`, or `"all"` (default), which expands to all three.

- terms:

  A data frame as produced by
  [`build_go_terms`](https://adhutz.github.io/proteoSE/reference/build_go_terms.md),
  containing at least `ID` and `n_children`. Required only if
  `n_children` is not already a column in `gsea_res`.

- which_diverse:

  Character scalar. Column to use for diversity stratification. One of
  `"NES"` (default), `"rank"`, `"gene_ratio"`, or `"n_children"`. Terms
  are split into `n_quantiles` bins by the absolute value of this column
  so that the selection spans the full distribution rather than being
  dominated by only the top-scoring terms.

- n_per_stratum:

  Integer scalar. Number of terms to select per stratum, where one
  stratum = one ontology x one cluster (if present) x one quantile bin.
  The approximate total number of unique IDs selected before balancing
  is therefore: \$\$n\\ontologies \times n\\clusters \times n\\quantiles
  \times n\\per\\stratum\$\$ Default: `3`.

- n_quantiles:

  Integer scalar. Number of quantile bins used to stratify
  `which_diverse`. Higher values create finer strata (more diverse
  output) but also increase the total number of terms selected. Default:
  `3` (tertiles).

- keep_keywords:

  Character vector or `NULL`. Terms whose `Description` matches any of
  these strings (case-insensitive regex) are pinned to the top of the
  selection priority within their stratum, ensuring they consume
  selection slots before non-keyword terms. `NULL` (default) disables
  keyword pinning.

- keywords_only:

  Logical. If `TRUE`, only keyword-matched terms are considered for
  selection. Requires `keep_keywords` to be non-`NULL`; a warning is
  issued and the flag is ignored otherwise. Default: `FALSE`.

- balance_ont:

  Logical. If `TRUE` (default), ontologies with fewer unique IDs than
  the target are upsampled (guided by `which_diverse`, not randomly)
  until all present ontologies reach the same count. If `FALSE`, the raw
  per-stratum selection is returned without balancing.

## Value

A data frame of selected rows from `gsea_res`, with the following
additional columns:

- `quantile`:

  Integer 1-`n_quantiles`. Bin of `abs(which_diverse)` within each
  ontology x cluster group.

- `keyword_match`:

  Integer or `NA`. Index of the first matching element of
  `keep_keywords`, or `NA` if none.

- `matched_keyword`:

  Character or `NA`. The matched keyword string, or `NA`.

- `best_row_for_keyword_match`:

  Logical. `TRUE` for the single strongest row per ID x keyword group.

- `force_keep`:

  Logical. `TRUE` if this row matched a keyword and is the best
  representative for that ID.

## Details

### Selection algorithm

1.  Terms are filtered to the requested `ont` branches.

2.  Each term's `Description` is matched against `keep_keywords`;
    matched terms are flagged `force_keep = TRUE` (best row per ID x
    keyword only).

3.  Terms are split into `n_quantiles` bins by `abs(which_diverse)`
    within each ontology x cluster group.

4.  Within each stratum, `force_keep` terms sort to the top, then by
    `abs(which_diverse)`. Up to `n_per_stratum` unique IDs are taken per
    stratum.

5.  If `balance_ont = TRUE`, under-represented ontologies are topped up
    from the remaining (not-yet-selected) terms in priority order until
    all ontologies reach the target count (see below).

### Upsampling target

The per-ontology target unique-ID count is: \$\$n\\ont\\present \times
n\\clusters \times n\\quantiles \times n\\per\\stratum\$\$ divided
equally across the ontologies present. This means passing `ont = "BP"`
targets the same total as passing all three, but assigns it entirely to
BP – so you will see more BP terms than when all three are active. The
message printed by the function shows the exact arithmetic so the output
size is never a surprise.

### Keyword pinning

Within each stratum, `force_keep` rows are sorted before all others, so
keyword-matched terms consume selection slots first. Only the single
strongest row per `ID x keyword` combination (ordered by `keyword_match`
index then `abs(which_diverse)`) is marked `force_keep = TRUE`,
preventing one ID from occupying multiple slots.

## Examples

``` r
if (FALSE) { # \dontrun{
# Diverse NES-stratified terms, balanced across all three ontologies
selected <- select_diverse_terms(
  gsea_res = my_gsea_reduced,
  terms    = go_terms
)

# Finer stratification: 5 bins, 2 terms per stratum, BP only
selected <- select_diverse_terms(
  gsea_res      = my_gsea_reduced,
  terms         = go_terms,
  ont           = "BP",
  n_quantiles   = 5,
  n_per_stratum = 2,
  balance_ont   = FALSE
)

# Pin metabolic terms to the top across all ontologies
selected <- select_diverse_terms(
  gsea_res      = my_gsea_reduced,
  terms         = go_terms,
  keep_keywords = c("metabol", "biosynthes"),
  balance_ont   = TRUE
)

# Return only keyword-matched terms
selected <- select_diverse_terms(
  gsea_res      = my_gsea_reduced,
  terms         = go_terms,
  keep_keywords = c("lysosome", "autophagy"),
  keywords_only = TRUE
)
} # }
```
