# Check that a SummarizedExperiment carries what a function needs

Fails early with a message that names the missing column, assay or
contrast *and* lists what the object does have — instead of the
`undefined columns selected` error three frames deep that you get
otherwise.

## Usage

``` r
validate_se(
  se,
  require_rowdata = character(),
  require_coldata = character(),
  require_assays = character(),
  require_contrast = NULL,
  class = "SummarizedExperiment",
  .caller = NULL
)
```

## Arguments

- se:

  Object to check.

- require_rowdata:

  Character vector of column names that must be in `rowData(se)`.

- require_coldata:

  Character vector of column names that must be in `colData(se)`.

- require_assays:

  Character vector of names that must be in `assayNames(se)`.

- require_contrast:

  Character vector of contrast prefixes (e.g. `"treat_vs_ctrl"`) that
  must have differential-testing results in `rowData(se)`.

- class:

  Class `se` must inherit from. Use `"PhosphoExperiment"` for the
  PhosR-based functions; it inherits from `SummarizedExperiment`, so the
  same checks apply.

- .caller:

  Name of the function to blame in the error message. Internal; the
  package's own `.assert_se()` fills it in.

## Value

`se`, invisibly, so the call composes:
`se <- validate_se(se, require_coldata = "condition")`.

## Details

Requirements are additive and all optional; an argument left at its
default checks nothing. Only ask for what the calling function genuinely
needs: an object that is missing `replicate` still plots fine, so do not
require it.

## Examples

``` r
se <- SummarizedExperiment::SummarizedExperiment(
  assays  = list(intensity = matrix(1:6, nrow = 3)),
  rowData = S4Vectors::DataFrame(gene_names = c("A", "B", "C")),
  colData = S4Vectors::DataFrame(condition = c("ctrl", "treat"))
)
validate_se(se, require_rowdata = "gene_names", require_coldata = "condition")

# Tells you what is there, not just what is missing:
try(validate_se(se, require_assays = "imputed"))
#> Error : This object needs assay(s) imputed.
#>   Available assays: intensity.
```
