# Fetch UniProt Accessions for a Set of Keywords

For each keyword in a data frame produced by
[`find_kws`](https://adhutz.github.io/proteoSE/reference/find_kws.md),
queries UniProtKB via
[`uniprot_search`](https://csdaw.github.io/uniprotREST/reference/uniprot_search.html)
and returns either a flat gene-keyword mapping or the full per-keyword
result list.

## Usage

``` r
fetch_kw_accessions(
  keywords,
  proteome = "UP000005640",
  fields = c("accession", "id", "gene_names", "gene_primary", "protein_name",
    "organism_id", "organism_name", "reviewed", "go_id", "go", "go_p", "go_f", "go_c",
    "keyword", "keywordid", "cc_subcellular_location", "length", "mass"),
  flatten = TRUE,
  shorten = TRUE
)
```

## Arguments

- keywords:

  A tibble as returned by `find_kws`, containing at least columns `id`
  and `label`.

- proteome:

  Character scalar. UniProt proteome ID to restrict the search. Default:
  `"UP000005640"` (Human).

- fields:

  Character vector of UniProt field names to retrieve. Default covers
  accession, gene names, organism, GO terms, keywords, subcellular
  location, length, and mass.

- flatten:

  Logical. If `TRUE` (default), returns a single two-column tibble of
  `gene`/`keyword` pairs suitable for row annotation. If `FALSE`,
  returns a named list of per-keyword tibbles for inspection or further
  processing.

- shorten:

  Logical. If `TRUE` (default) and `flatten = TRUE`, applies
  [`shorten_terms()`](https://adhutz.github.io/proteoSE/reference/shorten_terms.md)
  to the keyword column.

## Value

See `flatten`: either a named list of tibbles or a flat gene-keyword
tibble.
