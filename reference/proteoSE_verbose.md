# Turn proteoSE progress messages on or off

Import, enrichment and network functions report what they are doing
while they run. The messages are on at an interactive prompt and off
everywhere else (scripts, `R CMD check`, `knitr`); this function
overrides that.

## Usage

``` r
proteoSE_verbose(on = TRUE)
```

## Arguments

- on:

  `TRUE` to print progress messages, `FALSE` to silence them, or `NULL`
  to restore the default (chatty when interactive, quiet otherwise).

## Value

The previous value of the option, invisibly.

## Details

It is a thin wrapper over `options(proteoSE.verbose = )`, which you can
set directly – in `.Rprofile`, for example.

## Examples

``` r
old <- proteoSE_verbose(FALSE)   # silence
proteoSE_verbose(old$proteoSE.verbose)
```
