# Add a step to a pipeline

Appends a function call to the recipe and returns the pipeline, so steps
chain with `|>`. Nothing is executed here – see
[`run_pipeline()`](https://adhutz.github.io/proteoSE/reference/run_pipeline.md).

## Usage

``` r
add_step(pipe, fn, ...)
```

## Arguments

- pipe:

  A `proteoSE_pipeline` from
  [`proteoSE_pipeline()`](https://adhutz.github.io/proteoSE/reference/proteoSE_pipeline.md).

- fn:

  Name of the function to call, as a string, e.g. `"filter_perseus"`. It
  receives the current object as its first argument.

- ...:

  Further arguments to `fn`. Named, and evaluated now.

## Value

The pipeline, with one more step.

## Details

Arguments are evaluated and stored by value, which is what makes the
pipeline a provenance record:
`add_step("filter_perseus", perc_na = cutoff)` stores the number
`cutoff` held when the step was added, not the name `cutoff`.

The function is looked up immediately, so a typo fails while you are
building the pipeline rather than an hour into a run.

## Examples

``` r
proteoSE_pipeline(1:10) |>
  add_step("head", n = 3) |>
  add_step("rev")
#> <proteoSE pipeline>
#>   input:  integer [10]
#>   steps:
#>    1. head(n = 3)
#>    2. rev()
#>   status: not run
```
