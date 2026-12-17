# The object a pipeline produced

The object a pipeline produced

## Usage

``` r
pipeline_result(pipe)
```

## Arguments

- pipe:

  A `proteoSE_pipeline` that has been run.

## Value

The result of the final step.

## Examples

``` r
pipe <- run_pipeline(add_step(proteoSE_pipeline(1:10), "rev"))
pipeline_result(pipe)
#>  [1] 10  9  8  7  6  5  4  3  2  1
```
