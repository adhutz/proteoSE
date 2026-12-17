# Build a GO Term Parent-Offspring Relationship Table

Retrieves the full offspring and ancestor relationships for Gene
Ontology (GO) terms across one or more ontologies using internal
GOSemSim functions, and returns them as a single tidy
[`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with one
row per GO term per ontology.

## Usage

``` r
build_go_terms(onts = c("BP", "CC", "MF"), outfile = NULL)
```

## Arguments

- onts:

  Character vector. GO ontologies to process. Valid values are `"BP"`
  (Biological Process), `"CC"` (Cellular Component), and `"MF"`
  (Molecular Function). Default: `c("BP", "CC", "MF")`.

- outfile:

  Character scalar or `NULL`. If non-`NULL`, the result is saved as an
  `.Rds` file at this path. The string `"\{date\}"` in the path is
  replaced with today's date in `YYYYMMDD` format, e.g.
  `"results/\{date\}_go_terms_full_list.Rds"`. Default: `NULL` (no file
  written).

## Value

A [`tibble`](https://tibble.tidyverse.org/reference/tibble.html) with
columns `ID`, `ontology`, `n_children`, `children`, `n_parents`, and
`parents`.

## Details

### Data source

Offspring and ancestor vectors are retrieved via the internal GOSemSim
functions `getOffsprings()` and `getAncestors()`. As these are
unexported, they may change without notice; the GOSemSim version this
function was written against should be recorded in your project's
`renv.lock` or `DESCRIPTION` file.

### Output columns

- `ID`:

  GO term accession (e.g. `"GO:0008150"`).

- `ontology`:

  Ontology abbreviation (`"BP"`, `"CC"`, or `"MF"`).

- `n_children`:

  Number of direct + transitive offspring terms.

- `children`:

  Pipe-separated offspring IDs, or `NA` for leaf nodes.

- `n_parents`:

  Number of ancestor terms (root node `"all"` excluded).

- `parents`:

  Pipe-separated ancestor IDs, or `NA` for the root node.

### Saving to disk

Use the `"\{date\}"` token in `outfile` to embed today's date
automatically:


    build_go_terms(outfile = "results/{date}_go_terms_full_list.Rds")

## Examples

``` r
if (FALSE) { # \dontrun{
# In-memory only
terms <- build_go_terms()

# Save with a datestamped filename
terms <- build_go_terms(
  outfile = "results/{date}_go_terms_full_list.Rds"
)
} # }
```
