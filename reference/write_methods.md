# Draft the methods paragraph for a pipeline

Turns the recipe into prose: one sentence per step with the parameters
filled in, followed by the software versions the steps actually came
from. It is a template fill, not a substitute for reading it – check the
wording and the numbers before they go into a manuscript.

## Usage

``` r
write_methods(pipe, file = NULL)
```

## Arguments

- pipe:

  A `proteoSE_pipeline`.

- file:

  Optional path to write the text to. When `NULL` (default) the text is
  printed.

## Value

The text, as a character vector of paragraphs, invisibly.

## Details

Parameters left at their defaults are reported too, because a methods
section has to state the threshold that was used, not the one that was
typed. The pipeline does not need to have been run.

## Examples

``` r
proteoSE_pipeline(1:10) |>
  add_step("head", n = 3) |>
  write_methods()
#> head() was applied with n = 3.
#> 
#> Analysis was performed with R version 4.6.2 (2026-10-29), proteoSE 0.1.0, utils 4.6.2.
#> 
```
