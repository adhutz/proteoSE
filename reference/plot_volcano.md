# Volcano Plot for Proteomics and Phosphoproteomics

Creates a volcano plot from a `SummarizedExperiment` object, visualising
differential abundance results for a given contrast. Supports both
standard proteomics (one row per protein) and phosphoproteomics
(multiple rows per gene, one per phosphosite) via the `unique_id_col`
argument.

## Usage

``` r
plot_volcano(
  se,
  contrast,
  id_col = "gene_names",
  unique_id_col = NULL,
  label_col = NULL,
  target_names = c(""),
  label_sign = TRUE,
  label_targets = TRUE,
  top_n_sign = 20,
  top_n_nonsign = 0,
  direction = "both",
  max.overlaps = 15,
  labelsize = 2,
  pvalorqval = "qval",
  pqcutoff = 0.05,
  diffcutoff = 0.58,
  sig_from_column = FALSE,
  fill_colors = c(Significant = "#E69F00", Target = "#0072B2", None = "grey90"),
  shape_values = c(`FALSE` = 21, `TRUE` = 24),
  alpha_values = c(None = 0.2, goi = 0.7),
  size_values = c(`FALSE` = 1.5, `TRUE` = 2.5),
  target_shape_override = NULL,
  target_color = "#0072B2",
  label_colors = c(Target = "#0072B2", Top = "black")
)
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

- unique_id_col:

  Character scalar or `NULL`. Name of a `rowData` column that uniquely
  identifies each row (e.g. a phosphosite ID such as
  `"phosphosite_id"`). When `NULL` (default), `id_col` is used for
  deduplication, which is appropriate for standard proteomics. For
  phosphoproteomics, set this to a site-level identifier so that all
  sites of the same gene are labelled independently.

- label_col:

  Character scalar or `NULL`. Name of the `rowData` column whose values
  are used as point labels in the plot. When `NULL` (default), the
  `"name"` column is used. For phosphoproteomics, set this to a column
  that includes site information (e.g. `"phosphosite_name"`) so labels
  read as `"EGFR_S1234"` rather than just `"EGFR"`.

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

- top_n_sign:

  Integer. Number of top-scoring significant non-target points to label.
  The budget is split evenly between left (down-regulated) and right
  (up-regulated) when `direction = "both"`; ceiling goes to the left
  side. Default: `20`.

- top_n_nonsign:

  Integer. Number of top-scoring non-significant non-target points to
  label. Follows the same directional split logic as `top_n_sign`.
  Default: `0`.

- direction:

  Character scalar. Which side of the volcano to draw labels from. One
  of `"both"` (default), `"left"` (down-regulated only), or `"right"`
  (up-regulated only).

- max.overlaps:

  Integer. Passed to
  [`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
  to control the maximum number of overlapping labels allowed before
  some are hidden. Default: `15`.

- labelsize:

  Numeric. Font size for point labels, in `mm` as interpreted by
  `ggrepel`. Default: `2`.

- pvalorqval:

  Character scalar. Whether to apply the significance cutoff to the raw
  p-value (`"pval"`) or the adjusted p-value / q-value (`"qval"`,
  default). Controls which column is compared against `pqcutoff`.

- pqcutoff:

  Numeric. Significance threshold applied to the column selected by
  `pvalorqval`. Points with a value \\\le\\ this threshold AND an
  absolute fold change \\\>\\ `diffcutoff` are considered significant.
  Default: `0.05`.

- diffcutoff:

  Numeric. Absolute log2 fold-change threshold for significance.
  Default: `0.58` (equivalent to 1.5-fold change).

- sig_from_column:

  Logical. If `TRUE`, significance is read directly from a precomputed
  `<contrast>_significant` column in `rowData` (the behaviour of the
  former
  [`se_volcano()`](https://adhutz.github.io/proteoSE/reference/proteoSE-deprecated-volcano.md)/[`lars_volcano()`](https://adhutz.github.io/proteoSE/reference/proteoSE-deprecated-volcano.md)),
  and `pvalorqval`, `pqcutoff`, and `diffcutoff` are ignored. If `FALSE`
  (default), significance is recomputed from those cutoffs.

- fill_colors:

  Named character vector of length 3. Fill colours for the three point
  categories. Names must be `"Significant"`, `"Target"`, and `"None"`.
  Default:
  `c(Significant = "#E69F00", Target = "#0072B2", None = "grey90")`.

- shape_values:

  Named numeric vector of length 2. Point shapes for non-significant
  (`FALSE`) and significant (`TRUE`) points. Values should be `pch`
  codes that support a fill aesthetic (21-25). Default:
  `` c(`FALSE` = 21, `TRUE` = 24) ``.

- alpha_values:

  Named numeric vector of length 2. Transparency values for background
  points (`"None"`) and points of interest (`"goi"`). Default:
  `c(None = 0.2, goi = 0.7)`.

- size_values:

  Named numeric vector of length 2. Point sizes for non-significant
  (`FALSE`) and significant (`TRUE`) points. Default:
  `` c(`FALSE` = 1.5, `TRUE` = 2.5) ``.

- target_shape_override:

  Integer or `NULL`. If not `NULL`, target points are re-drawn on top of
  all other layers using this `pch` shape (e.g. `23` for a diamond, `17`
  for a solid triangle), making them visually distinct regardless of
  their significance status. Default: `NULL` (no override; targets use
  the same shape scale as other points).

- target_color:

  Character scalar. Fill colour used for target points when
  `target_shape_override` is set. Default: `"#0072B2"`.

- label_colors:

  Named character vector of length 2. Colours for the two label types.
  Names must be `"Target"` and `"Top"`. Default:
  `c(Target = "#0072B2", Top = "black")`.

## Value

A named list with two elements:

- `plot_out`:

  A `ggplot2` object containing the volcano plot.

- `df_out`:

  A data frame of all labelled points (targets and top-scoring
  non-targets), with all `rowData` columns plus the derived columns
  `target_gene`, `sign`, `target_sign`, `alpha`, `score`, and
  `label_type`.

## Details

### Scoring and label selection

Each point is assigned a score of \\-\log\_{10}(p) \times \|\Delta\|\\,
where \\p\\ is the raw p-value and \\\Delta\\ is the log2 fold change.
This balances statistical evidence with effect size. The top-\\n\\
significant and non-significant non-target points by score are selected
for labelling according to `top_n_sign`, `top_n_nonsign`, and
`direction`.

### Phosphoproteomics support

When `unique_id_col` is supplied, deduplication in the label-combining
step uses that column instead of `id_col`. This ensures that multiple
phosphosites of the same gene are all retained as separate labelled
points. Pair with `label_col` to show site-aware labels (e.g.
`"EGFR_S1234"`).

### Rendering order

Points are drawn in the order: background (non-targets) first, then
targets on top. If `target_shape_override` is set, an additional layer
re-draws target points above everything else.

### Label rendering

All labels (targets and top-scoring non-targets) are passed to a single
[`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html)
call so the repulsion algorithm treats them simultaneously and avoids
inter-group overlaps.

## See also

[`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html),
[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)

## Examples

``` r
if (FALSE) { # \dontrun{
# --- Standard proteomics ---
result <- plot_volcano(
  se       = my_se,
  contrast = "treated_vs_control",
  id_col   = "gene_names"
)
result$plot_out

# --- Highlight specific targets ---
result <- plot_volcano(
  se           = my_se,
  contrast     = "treated_vs_control",
  target_names = c("EGFR", "TP53", "MYC"),
  top_n_sign   = 15
)
result$plot_out

# --- Phosphoproteomics: all sites of target genes labelled ---
result <- plot_volcano(
  se             = my_phospho_se,
  contrast       = "treated_vs_control",
  id_col         = "gene_names",
  unique_id_col  = "phosphosite_id",
  label_col      = "phosphosite_name",
  target_names   = c("EGFR", "AKT1"),
  top_n_sign     = 10
)
result$plot_out
} # }
```
