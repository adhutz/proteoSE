# Retrieve UniProt Keywords by Search Term

Queries the UniProt Keywords REST API for one or more search terms and
returns a tidy data frame of matching keyword entries. Hits from
multiple terms are collapsed so that each unique keyword ID appears only
once, with all matching query terms recorded in a single
semicolon-separated field.

## Usage

``` r
find_kws(terms, limit = 20)
```

## Arguments

- terms:

  Character vector. One or more search terms to look up against the
  UniProt Keywords endpoint.

- limit:

  Integer scalar. Maximum number of results to retrieve *per term*.
  Default: `20`.

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
one row per unique keyword ID and the following columns:

- `id`:

  UniProt keyword accession (e.g. `"KW-0597"`).

- `label`:

  Human-readable keyword name.

- `category`:

  Keyword category as returned by the API (e.g. `"Biological process"`).

- `synonyms`:

  Always `NA_character_`; reserved for future enrichment.

- `definition`:

  Free-text definition, or `NA` if the API does not provide one.

- `source`:

  Fixed value `"UniProtKW"`.

- `query`:

  Semicolon-separated list of the input `terms` that matched this
  keyword.

Returns `NULL` (invisibly, via `map_dfr` empty-bind) if no hits are
found for any term.

## Examples

``` r
if (FALSE) { # \dontrun{
kws <- find_kws(c("glycolysis", "mitochondrion"), limit = 10)
kws
} # }
```
