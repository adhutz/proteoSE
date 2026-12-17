# Render a quality-control report to a self-contained HTML file

The standard opening sequence of a proteomics analysis – identification
counts, missingness pattern, intensity distributions, replicate
variability and sample clustering – rendered in one call so it can be
emailed to collaborators who do not run R.

## Usage

``` r
qc_report(
  se,
  group = "condition",
  batch = NULL,
  assay = 1,
  output = "qc_report.html",
  open = interactive()
)
```

## Arguments

- se:

  A `SummarizedExperiment` with a `condition` column in `colData`.

- group:

  `colData` column used to colour and annotate samples in the PCA and
  correlation panels.

- batch:

  Optional second `colData` column, annotated alongside `group` – the
  quickest way to see whether the samples cluster by batch instead of by
  condition.

- assay:

  Assay to report on, by name or index. Defaults to the first, which for
  a proteoSE object is the raw intensity matrix; pass e.g.
  `"imputed_perseus"` to QC the imputed values instead.

- output:

  Path of the HTML file to write.

- open:

  Open the finished report in a browser.

## Value

The path of the written report, invisibly.

## Details

Every section degrades rather than fails: a panel whose prerequisite is
missing (no missing values to plot, no batch column, too few features
for a PCA) prints a short note and the report carries on.

## Examples

``` r
if (FALSE) { # \dontrun{
se <- optimized_spectronaut_to_se(
  system.file("extdata", "example_project_report.tsv", package = "proteoSE")
)
qc_report(se, output = "qc.html")
} # }
```
