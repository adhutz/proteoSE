# Aggregate phosphopeptide rows to unique phosphosites

Collapses multiple rows that map to the same phosphosite (identified by
`site`, `file_name`, and `sample`) into a single row using a user-chosen
aggregation strategy. Metadata columns are carried forward by taking the
first observed value per group.

## Usage

``` r
aggregate_phospho(df, method = "none")
```

## Arguments

- df:

  A long-format data frame produced upstream (e.g., inside
  [`ptm_to_ppe`](https://adhutz.github.io/proteoSE/reference/proteoSE-deprecated-ptm.md)).
  Must contain at minimum the columns `site`, `file_name`, `sample`,
  `quantity`, `site_probability`, and `nr_of_collapsed_peptides`.

- method:

  Character scalar specifying how `quantity` values from multiple
  peptides mapping to the same site are combined. One of:

  `"none"` (default)

  :   No aggregation; `df` is returned unchanged.

  `"sum"`

  :   Sum of non-`NA` quantities; returns `NA_real_` when all values are
      `NA`.

  `"max"`

  :   Maximum of non-`NA` quantities.

  `"mean"`

  :   Mean of non-`NA` quantities.

  Passing `NULL` is equivalent to `"none"`.

## Value

A data frame (tibble) with one row per unique
`(site, file_name, sample)` combination. Additional columns retained via
[`dplyr::first()`](https://dplyr.tidyverse.org/reference/nth.html):
`genes`, `protein_id`, `protein_accessions`, `site_aa`, `site_location`,
`flanking_region`, `protein_names`, `condition`, `replicate`. A column
`aggregation_method` recording the chosen `method` is appended. Row
order matches the order in which sites first appeared in `df`.

## Details

Regardless of the `quantity` aggregation method chosen:

- `site_probability` is always aggregated by maximum.

- `nr_of_collapsed_peptides` is always aggregated by sum.

- All-`NA` groups produce `NA_real_` rather than raising warnings (safe
  wrappers are used internally).

The original row order is preserved by recording row numbers before
grouping and re-joining them after summarisation.

## Examples

``` r
if (FALSE) { # \dontrun{
# Aggregate by summing quantities of co-eluting multiply phosphorylated
# peptides mapping to the same site
df_agg <- aggregate_phospho(long_df, method = "sum")
} # }
```
