# Deprecated volcano plot functions

These functions are deprecated. Use
[`plot_volcano`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md)
instead, which consolidates `se_volcano`, `lars_volcano`, and `volcano`
into a single function. The wrappers below forward to `plot_volcano`
with arguments that reproduce the original output.

## Usage

``` r
se_volcano(
  se,
  contrast,
  id_col = "gene_names",
  target_names = c(""),
  label_sign = TRUE,
  label_targets = TRUE,
  max.overlaps = Inf
)

lars_volcano(
  se,
  contrast,
  id_col = "gene_names",
  target_names = c(""),
  label_sign = TRUE,
  label_targets = TRUE,
  max.overlaps = 15,
  labelsize = 2
)

volcano(...)
```

## Arguments

- se:

  A `SummarizedExperiment` object whose `rowData` contains differential
  abundance results. Expected columns are derived from `contrast`:
  `<contrast>_p.val`, `<contrast>_p.adj`, `<contrast>_diff`, and
  `<contrast>_significant`.

- contrast:

  Character scalar. Prefix used to identify the relevant result columns
  in `rowData(se)`, e.g. `"condA_vs_condB"`.

- id_col:

  Character scalar. Name of the `rowData` column containing gene or
  protein identifiers used to match `target_names`. Default:
  `"gene_names"`.

- target_names:

  Character vector. Gene or protein identifiers (matched against
  `id_col`) to highlight as targets. All rows whose `id_col` value is in
  this vector are coloured and labelled as targets, including multiple
  phosphosites of the same gene. Default: `c("")` (no targets).

- label_sign:

  Logical. Whether to label significant non-target points. When `FALSE`,
  no significant points are labelled regardless of `top_n_sign`. When
  `TRUE` (default), the top `top_n_sign` significant points by score are
  labelled.

- label_targets:

  Logical. Whether to label target points. When `FALSE`, target points
  are still coloured but not labelled. Default: `TRUE`.

- max.overlaps:

  Integer. Passed to
  [`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
  to control the maximum number of overlapping labels allowed before
  some are hidden. Default: `15`.

- labelsize:

  Numeric. Font size for point labels, in `mm` as interpreted by
  `ggrepel`. Default: `2`.

- ...:

  Passed on to
  [`plot_volcano`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md).

## Value

For `se_volcano` and `lars_volcano`, a `ggplot` object (the `plot_out`
element). For `volcano`, the full list returned by
[`plot_volcano`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md).
