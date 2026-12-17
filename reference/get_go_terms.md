# Search GO Terms by Keyword

Retrieves all Gene Ontology (GO) terms associated with a given organism,
then filters them to those whose `term` and/or `definition` fields match
one or more keywords. Returns both the full gene-level mapping and a
deduplicated table of matching GO terms.

## Usage

``` r
get_go_terms(
  keywords,
  organism_db = org.Hs.eg.db,
  ontology_db = GO.db,
  cols_to_search = c("term", "definition")
)
```

## Arguments

- keywords:

  Character vector. One or more search terms to match against GO
  metadata columns. Terms are combined into a single `|`-separated
  regex, so partial matches are supported (e.g. `"lyso"` matches
  `"lysosome"` and `"lysophospholipid"`).

- organism_db:

  An AnnotationDbi-based organism annotation package object, e.g.
  `org.Hs.eg.db` (human, default) or `org.Mm.eg.db` (mouse). Must
  support keytypes `"ENTREZID"` and columns `"GO"`, `"EVIDENCE"`,
  `"ONTOLOGY"`, and `"SYMBOL"`.

- ontology_db:

  An AnnotationDbi-based GO database object. Default: `GO.db`. Must
  support keytype `"GOID"` and columns `"GOID"`, `"TERM"`, `"ONTOLOGY"`,
  and `"DEFINITION"`.

- cols_to_search:

  Character vector. Cleaned column names (i.e. after
  [`clean_names`](https://sfirke.github.io/janitor/reference/clean_names.html))
  to search for keyword matches. Default: `c("term", "definition")`.

## Value

A named list with two elements:

- `filtered`:

  A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) of
  all gene-level GO annotations matching the keyword regex, with columns
  `entrezid`, `go`, `evidence`, `ontology`, `symbol`, `term`, and
  `definition`.

- `unique_terms`:

  A deduplicated
  [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) of the
  matching GO terms with columns `go`, `ontology`, `term`, and
  `definition`. Suitable for use as an annotation reference table.

## Details

### Workflow

1.  All GO IDs are fetched from `ontology_db` with their term, ontology,
    and definition metadata.

2.  All Entrez Gene IDs are fetched from `organism_db` and mapped to
    their GO annotations (evidence code, ontology, gene symbol).

3.  The two tables are joined on `GO`/`GOID` and `ONTOLOGY`, then column
    names are snake_cased via
    [`clean_names`](https://sfirke.github.io/janitor/reference/clean_names.html).

4.  Rows are retained where any of `cols_to_search` matches the keyword
    regex (case-insensitive).

### Evidence codes

The gene-to-GO mapping includes all evidence codes as returned by
`organism_db`. If you want to restrict to experimentally validated
annotations, filter the `filtered` element of the result by the
`evidence` column (e.g. keep `"EXP"`, `"IDA"`, `"IPI"`, `"IMP"`,
`"IGI"`, `"IEP"`).

### Performance note

This function fetches *all* Entrez IDs and GO IDs from the annotation
packages on every call, which can be slow for large organisms. Consider
caching the result with [`saveRDS`](https://rdrr.io/r/base/readRDS.html)
if you call it repeatedly within a session.

## Examples

``` r
if (FALSE) { # \dontrun{
library(org.Hs.eg.db)
library(GO.db)

result <- get_go_terms(
  keywords    = c("lysosome", "autophagy"),
  organism_db = org.Hs.eg.db,
  ontology_db = GO.db
)

# Gene-level mapping
result$filtered

# Unique GO terms only
result$unique_terms

# Restrict to experimental evidence
experimental <- c("EXP", "IDA", "IPI", "IMP", "IGI", "IEP")
result$filtered |>
  dplyr::filter(evidence %in% experimental)
} # }
```
