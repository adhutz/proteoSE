# Run a pipeline

Folds the recorded steps over the input object, passing the result of
each step as the first argument of the next. Only the final object is
kept; intermediates are discarded.

## Usage

``` r
run_pipeline(pipe)
```

## Arguments

- pipe:

  A `proteoSE_pipeline` with at least one step.

## Value

The pipeline, with `result`, `run_at` and `session` filled in. Use
[`pipeline_result()`](https://adhutz.github.io/proteoSE/reference/pipeline_result.md)
to get the analysed object itself.

## Details

The result, the time of the run and
[`utils::sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html) are
stored on the returned pipeline, so a saved pipeline is a complete
record of what was run and where.

## Examples

``` r
pipe <- proteoSE_pipeline(1:10) |>
  add_step("head", n = 3) |>
  add_step("rev")
pipeline_result(run_pipeline(pipe))
#> [1] 3 2 1
```
