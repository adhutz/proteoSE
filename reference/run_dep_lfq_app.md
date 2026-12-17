# Launch the DEP2 LFQ Shiny application

Starts the interactive Shiny app for label-free quantification (LFQ)
analysis with DEP2. The application lives in the installed package under
`inst/shiny/dep_lfq/` and is launched with
[`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html).

## Usage

``` r
run_dep_lfq_app(...)
```

## Arguments

- ...:

  Additional arguments passed on to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html) (for
  example `launch.browser` or `port`).

## Value

Invisibly, the value returned by
[`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html). Called
for its side effect of launching the app.

## Examples

``` r
if (FALSE) { # interactive()
run_dep_lfq_app()
}
```
