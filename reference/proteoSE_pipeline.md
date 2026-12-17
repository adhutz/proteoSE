# Build a reproducible analysis pipeline

Records the functions and parameters of an analysis instead of running
them, so that the recipe can be inspected, saved, replayed, and turned
into a methods paragraph. A `SummarizedExperiment` already carries the
*data* a pipeline produced; what it does not carry is which functions
with which parameters produced it.

## Usage

``` r
proteoSE_pipeline(input)

# S3 method for class 'proteoSE_pipeline'
print(x, ...)
```

## Arguments

- input:

  The object the pipeline starts from – typically the
  `SummarizedExperiment` returned by
  [`se_read_in()`](https://adhutz.github.io/proteoSE/reference/se_read_in.md).
  Not validated: whatever the first step accepts is fair game.

- x:

  A `proteoSE_pipeline`.

- ...:

  Ignored.

## Value

An object of class `proteoSE_pipeline`.

## Details

Steps are added with
[`add_step()`](https://adhutz.github.io/proteoSE/reference/add_step.md)
and nothing executes until
[`run_pipeline()`](https://adhutz.github.io/proteoSE/reference/run_pipeline.md)
is called. The object is a plain list with an S3 class, so
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) /
[`readRDS()`](https://rdrr.io/r/base/readRDS.html) round-trips it.

## See also

[`add_step()`](https://adhutz.github.io/proteoSE/reference/add_step.md),
[`run_pipeline()`](https://adhutz.github.io/proteoSE/reference/run_pipeline.md),
[`write_methods()`](https://adhutz.github.io/proteoSE/reference/write_methods.md)

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
  assays  = list(intensity = matrix(1:6, nrow = 3)),
  rowData = S4Vectors::DataFrame(gene_names = c("A", "B", "C")),
  colData = S4Vectors::DataFrame(condition = c("ctrl", "treat"))
)

pipe <- proteoSE_pipeline(se) |>
  add_step("filter_perseus", perc_na = 0.33) |>
  add_step("test_diff_limma")
pipe
#> <proteoSE pipeline>
#>   input:  SummarizedExperiment [3 x 2]
#>   steps:
#>    1. filter_perseus(perc_na = 0.33)
#>    2. test_diff_limma()
#>   status: not run

write_methods(pipe)
#> Features were filtered to those quantified in at least 67% of samples (filter mode: each_group). Differential abundance was tested with limma using the design ~0 + condition.
#> 
#> Analysis was performed with R version 4.6.2 (2026-10-29), proteoSE 0.1.0.
#> 
```
