# Construct a Scopus Query String

This function constructs a Scopus query string based on the provided
publication date range and combinations of two sets of keywords.

## Usage

``` r
scopus_query(date_range, keywords1, keywords2)
```

## Arguments

- date_range:

  A character vector of length 2 indicating the start and end
  publication years.

- keywords1:

  A character vector of the first set of keywords.

- keywords2:

  A character vector of the second set of keywords.

## Value

A character string representing the Scopus query.

## Examples

``` r
date_range <- c("2015", "2025")
keywords1 <- c("kidney", "renal")
keywords2 <- c("organoid", "spheroid", "tubuloid", "organ-on-chip", "microfluidic")
query <- scopus_query(date_range, keywords1, keywords2)
cat(query)
#> PUBYEAR AFT 2015 AND PUBYEAR BEF 2025 AND (TITLE-ABS-KEY("kidney organoid") OR TITLE-ABS-KEY("kidney spheroid") OR TITLE-ABS-KEY("kidney tubuloid") OR TITLE-ABS-KEY("kidney organ-on-chip") OR TITLE-ABS-KEY("kidney microfluidic") OR TITLE-ABS-KEY("renal organoid") OR TITLE-ABS-KEY("renal spheroid") OR TITLE-ABS-KEY("renal tubuloid") OR TITLE-ABS-KEY("renal organ-on-chip") OR TITLE-ABS-KEY("renal microfluidic"))
```
