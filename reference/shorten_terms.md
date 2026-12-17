# Shorten biological keywords or GO terms

Abbreviates long biological phrases and common words for cleaner display
in plots, tables, and labels.

## Usage

``` r
shorten_terms(
  terms,
  extra_phrases = NULL,
  extra_words = NULL,
  extra_first = FALSE
)
```

## Arguments

- terms:

  Character vector of terms to shorten.

- extra_phrases:

  Optional named character vector of additional phrase-level
  replacements. Names are patterns to match, values are replacements.

- extra_words:

  Optional named character vector of additional word-level replacements.
  Names are words or short expressions to match, values are
  replacements.

- extra_first:

  Logical; if `TRUE`, user-supplied replacements are applied before the
  built-in dictionary. If `FALSE` (default), built-in replacements are
  applied first.

## Value

A character vector of the same length as `terms`.

## Details

Replacements are applied in two stages:

1.  phrase-level replacements

2.  word-level replacements

Matching is case-insensitive. Word-level replacements use word
boundaries to reduce accidental replacement inside larger words.

Matching is case-insensitive, but replacement text is inserted exactly
as provided in the replacement dictionary.

Phrase replacements should generally be more specific than word
replacements. For example, `"transmembrane"` should be replaced before
`"membrane"`.

`NA` values are preserved.

## Examples

``` r
x <- c(
  "transmembrane transport",
  "antigen processing",
  "positive regulation of process",
  "Positive Regulation of Antigen Processing",
  NA
)

shorten_terms(x)
#> [1] "transmembr. transp."   "AG proc."              "pos. reg. of proc."   
#> [4] "pos. reg. of AG proc." NA                     

shorten_terms(
  x,
  extra_words = c("antigen" = "antig."),
  extra_first = TRUE
)
#> [1] "transmembr. transp."       "antig. proc."             
#> [3] "pos. reg. of proc."        "pos. reg. of antig. proc."
#> [5] NA                         
```
