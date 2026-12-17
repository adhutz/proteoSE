# Construct a PubMed Query String

This function constructs a PubMed query string using optional keyword
sets, high-impact journal filters, and positive control PMIDs. If no
date range is supplied, it defaults to the last `years_back` years. All
components are optional, but at least one of `keywords1` or `pmid_ctrl`
must be provided.

## Usage

``` r
pubmed_query(
  date_range = NULL,
  years_back = 5,
  authors = NULL,
  author_position = "any",
  keywords1 = NULL,
  keywords2 = NULL,
  operator = NULL,
  high_impact_journals = NULL,
  pmid_ctrl = NULL,
  exclude_reviews = FALSE,
  open_in_browser = TRUE
)
```

## Arguments

- date_range:

  Optional character vector of length 2 for publication date filter.

- years_back:

  Integer; used if `date_range` is NULL. Sets default start year as
  current year minus `years_back`. Default is 5.

- authors:

  Optional character vector of author names (e.g., "Rinschen MM").

- author_position:

  Position to match: "any", "first", "last", or "first_last". Default is
  "any".

- keywords1:

  Optional character vector of primary keywords.

- keywords2:

  Optional character vector of secondary keywords.

- operator:

  Optional keywords1 and keywords2 combination operator: "AND", "OR",
  "COMBINE", "NOT". Default is "AND" if needed.

- high_impact_journals:

  Optional character vector of journal names to restrict the query.

- pmid_ctrl:

  Optional numeric vector of PubMed IDs to include as positive controls.

- exclude_reviews:

  Logical; if TRUE, excludes articles with Publication Type "review".
  Default is TRUE.

- open_in_browser:

  Logical; if TRUE, opens the query in PubMed in your default browser.
  Default is TRUE.

## Value

The constructed PubMed query string (also copied to clipboard and
optionally opened).

## Details

Keywords can be combined using logical operators: `"AND"`, `"OR"`,
`"COMBINE"` (pairwise combinations of keyword1 + keyword2), or `"NOT"`
(to exclude keyword2 terms).

The resulting query is printed to the console, copied to the clipboard,
and optionally opened in your default web browser on PubMed.

## Examples

``` r
if (FALSE) { # \dontrun{
pubmed_query(keywords1 = c("itaconate", "macrophage"))

pubmed_query(
  #date_range = c("2020", "3000"),
  years_back = 5,
  keywords1 = c("itaconate", "itaconylation", "itaconatylation",
                "itaconation", "itaconic acid"),
  keywords2 = c("proteomics", "metabolomics", "PTM", "proteome",
                "metabolite", "metabolome", "modification"),
  operator = "AND",
  authors = c("Rinschen MM", "Smith AB"),
  author_position = "first_last",
  high_impact_journals = c(
    "Nature", "Nat Metab", "Nature Immunology", "Nature Medicine",
    "Nature Communications", "Nat Rev Immunol", "Cell", "Cell Metab",
    "Cell Reports", "BMJ", "Annu Rev Pathol", "Annu Rev Immunol",
    "Trends Endocrinol Metab", "Metabolism", "Science",
    "Science Immunology", "Science Translational Medicine",
    "Signal Transduct Target Ther", "Immunity", "J Clin Invest",
    "EMBO J", "Proc Natl Acad Sci U S A", "J Am Soc Nephrol",
    "Kidney Int", "N Engl J Med", "Circulation", "Nat Rev Nephrol"
  ),
  pmid_ctrl = c(40011782, 37271942),
  open_in_browser = T
)
} # }
```
