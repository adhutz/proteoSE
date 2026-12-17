# Remove Batch Effects for Visualisation

Applies
[`removeBatchEffect`](https://rdrr.io/pkg/limma/man/removeBatchEffect.html)
to the primary assay of a
[`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
and stores the result as a new assay named `"batch_corrected"`. The
original assay,
[`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
and
[`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
are left entirely unchanged.

## Usage

``` r
rm_batch(
  se,
  batch_col = "batch",
  group_col = "condition",
  assay_name = "batch_corrected"
)
```

## Arguments

- se:

  A
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  object. Must have a `batch` and a `condition` column in `colData(se)`,
  as these are passed directly to
  `limma::removeBatchEffect(batch = ...)` and
  `limma::removeBatchEffect(group = ...)` respectively.

- batch_col:

  Character scalar. Name of the `colData` column containing the batch
  factor. Default: `"batch"`.

- group_col:

  Character scalar. Name of the `colData` column containing the
  biological group / condition factor. This is passed as the `group`
  argument to
  [`limma::removeBatchEffect`](https://rdrr.io/pkg/limma/man/removeBatchEffect.html)
  to protect biological variation from being removed along with the
  batch effect. Default: `"condition"`.

- assay_name:

  Character scalar. Name of the new assay that will be appended to `se`.
  Default: `"batch_corrected"`.

## Value

The input `SummarizedExperiment` with an additional assay named
`assay_name` containing the batch-corrected matrix. All other slots are
identical to the input.

## Details

### What this function does and does not do

- **Does**: appends a new assay (`assay_name`) containing the
  batch-corrected intensity matrix.

- **Does not**: modify the primary assay,
  [`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  or
  [`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html).
  All original data remain accessible in the returned object.

### Visualisation only

Batch correction via
[`limma::removeBatchEffect`](https://rdrr.io/pkg/limma/man/removeBatchEffect.html)
is intended for *visualisation* (PCA, heatmaps, volcano plots) and
**not** for differential expression analysis. For statistical testing,
include `batch` as a covariate in the design matrix passed to limma or
DEP2 directly.

### Applying to a list of SE objects

Use [`lapply`](https://rdrr.io/r/base/lapply.html) to apply this
function to each element of a list:


    list_batch_corrected <- lapply(list_se, rm_batch)

## Examples

``` r
if (FALSE) { # \dontrun{
# Single SE object
se_corrected <- rm_batch(se)

# Custom column names
se_corrected <- rm_batch(
  se,
  batch_col  = "plate",
  group_col  = "treatment",
  assay_name = "plate_corrected"
)

# Apply to a list of SE objects
list_corrected <- lapply(list_se, rm_batch)

# Inspect available assays after correction
SummarizedExperiment::assayNames(se_corrected)
} # }
```
