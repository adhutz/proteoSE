# 2-D Scatter Plot Comparing Two Differential Expression Results

Joins two differential expression data sets on a shared key, classifies
each feature into a directional group (e.g. `"both-up"`, `"x-up"`), and
draws a scatter plot of log2 fold-changes with optional correlation
annotation, threshold lines, and repelled labels.

## Usage

``` r
plot_2D_scatter(
  x,
  y,
  x_key,
  y_key,
  x_col,
  y_col,
  x_anno,
  y_anno,
  x_padj,
  y_padj,
  x_lfc_diff = 0.58,
  y_lfc_diff = 0.58,
  x_alpha_diff = 0.05,
  y_alpha_diff = 0.05,
  require_sig = TRUE,
  as_df = NULL,
  join = c("inner", "left", "right", "full"),
  label_top_n = 0,
  label_groups = NULL,
  label_keys = NULL,
  label_keys_mode = c("always", "if_visible"),
  highlight_groups = NULL,
  label_score = c("diff", "sum_abs", "product_abs", "max_abs"),
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  x_label = NULL,
  y_label = NULL,
  x_lim = NULL,
  y_lim = NULL,
  group_colors = c(`x-up` = "#2166AC", `x-down` = "#92C5DE", `y-up` = "#B2182B", `y-down`
    = "#F4A582", `both-up` = "#762A83", `both-down` = "#C51B7D", neither = "grey80"),
  point_alpha = 0.8,
  point_size_range = c(1.2, 4.5),
  add_diagonal = TRUE,
  add_threshold_lines = TRUE,
  symmetric_axes = TRUE,
  expand = 0.06,
  cor_method = c("pearson", "spearman", "kendall"),
  show_cor = TRUE,
  show_counts = TRUE,
  highlight_label_keys = TRUE,
  label_key_point_size = 3,
  labelsize = 3.1,
  max.overlaps = Inf,
  label_colors = c(Target = "#0072B2", Top = "black"),
  return_data = FALSE
)
```

## Arguments

- x, y:

  Data inputs. Each may be a `data.frame`, a
  [`SummarizedExperiment`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  or any object coercible by `as_df`.

- x_key, y_key:

  Character scalar. Column name used as the join key in `x` and `y`
  respectively (e.g. protein or gene identifier).

- x_col, y_col:

  Character scalar. Column containing the log2 fold-change in `x` and
  `y`.

- x_anno, y_anno:

  Character scalar. Column used as the point label / display name in `x`
  and `y`. When both sides carry identical values the label is shown
  once; otherwise the two are concatenated with `" / "`.

- x_padj, y_padj:

  Character scalar. Column containing the adjusted p-value in `x` and
  `y`.

- x_lfc_diff, y_lfc_diff:

  Numeric scalar. Absolute log2 fold-change threshold for significance
  in `x` and `y`. Default: `0.58` (~1.5-fold).

- x_alpha_diff, y_alpha_diff:

  Numeric scalar. Adjusted p-value threshold for significance in `x` and
  `y`. Default: `0.05`.

- require_sig:

  Logical. If `TRUE` (default), directional group assignment requires
  both the fold-change and p-value thresholds to be met. If `FALSE`,
  only the fold-change threshold is used.

- as_df:

  Function or `NULL`. Coercion function applied to `x` and/or `y` when
  they are not already data frames or `SummarizedExperiment` objects
  (e.g.
  [`DEP2::get_df_wide`](https://rdrr.io/pkg/DEP2/man/get_df_wide.html)).
  Also applied to `SummarizedExperiment` inputs when supplied,
  overriding the default
  [`DEP2::get_df_wide`](https://rdrr.io/pkg/DEP2/man/get_df_wide.html)
  fallback. Default: `NULL`.

- join:

  Character scalar. Join type used to merge `x` and `y`. One of
  `"inner"` (default), `"left"`, `"right"`, or `"full"`.

- label_top_n:

  Integer scalar. Number of top-scoring features to label across all
  groups listed in `label_groups`. Ranking is performed globally across
  all eligible groups (including `"both-up"` / `"both-down"` when their
  constituent groups are eligible), so the top-n are always the
  genuinely highest-scoring points regardless of which specific group
  they fell into. `0` disables top-N labelling. Default: `0`.

- label_groups:

  Character vector or `NULL`. Directional groups eligible for top-N
  labelling. Valid values: `"x-up"`, `"x-down"`, `"y-up"`, `"y-down"`,
  `"both-up"`, `"both-down"`. `"both-up"` is automatically included when
  either `"x-up"` or `"y-up"` is present; similarly for `"both-down"`.
  Default: `NULL` (no top-N labels).

- label_keys:

  Character vector or `NULL`. Specific feature keys (matched against the
  join key column) to label regardless of score. Default: `NULL`.

- label_keys_mode:

  Character scalar. `"always"` (default) labels `label_keys` regardless
  of their directional group; `"if_visible"` only labels them when their
  group is listed in `highlight_groups`.

- highlight_groups:

  Character vector or `NULL`. Directional groups to render in colour;
  all others are collapsed to `"neither"` (grey). `NULL` (default)
  colours all groups.

- label_score:

  Character scalar. Scoring method used to rank features for top-N
  labelling and to scale point sizes. One of:

  `"diff"`

  :   Absolute difference between x and y LFC.

  `"sum_abs"`

  :   Sum of absolute LFCs.

  `"product_abs"`

  :   Product of absolute LFCs.

  `"max_abs"`

  :   Maximum absolute LFC across x and y.

  Default: `"diff"`.

- title, subtitle, caption:

  Character scalar or `NULL`. Plot annotations. `subtitle` is
  auto-generated from matched feature counts when `NULL`.

- x_label, y_label:

  Character scalar or `NULL`. Axis labels. When `NULL` (default), labels
  are derived from the name of the input object and the column name
  (e.g. `"imp_se_std\ntnfa_vs_pbs_diff"`). Supply a string to override
  completely, which is useful when both `x_col` and `y_col` share the
  same name.

- x_lim, y_lim:

  Numeric vector of length 2 or `NULL`. Manual axis limits (e.g.
  `c(-3, 3)`). Partial override is supported: supply only one to
  override a single axis while the other is computed automatically. When
  both are `NULL` (default), limits are derived from the data,
  optionally with `symmetric_axes = TRUE`.

- group_colors:

  Named character vector. Point colours for each directional group. Must
  include `"neither"` for background points. Any groups not present in
  the named vector receive auto-generated colours.

- point_alpha:

  Numeric scalar in `(0, 1]`. Point transparency. Default: `0.8`.

- point_size_range:

  Numeric vector of length 2. Minimum and maximum point sizes mapped to
  `label_score`. Default: `c(1.2, 4.5)`.

- add_diagonal:

  Logical. Draw a \\y = x\\ reference line. Default: `TRUE`.

- add_threshold_lines:

  Logical. Draw dashed lines at the LFC thresholds. Default: `TRUE`.

- symmetric_axes:

  Logical. Force both axes to the same absolute range, centred on zero.
  Ignored for any axis with a manual limit supplied via `x_lim`/`y_lim`.
  Default: `TRUE`.

- expand:

  Numeric scalar. Fractional padding added to each automatically
  computed axis limit. Default: `0.06`.

- cor_method:

  Character scalar. Correlation method passed to
  [`cor.test`](https://rdrr.io/r/stats/cor.test.html). One of
  `"pearson"` (default), `"spearman"`, or `"kendall"`.

- show_cor:

  Logical. Annotate the plot with the correlation coefficient and
  p-value. Default: `TRUE`.

- show_counts:

  Logical. Include per-group feature counts in the auto-generated
  subtitle. Default: `TRUE`.

- highlight_label_keys:

  Logical. Re-draw `label_keys` points on top of all other layers with a
  black outline for visibility. Default: `TRUE`.

- label_key_point_size:

  Numeric scalar. Size of the re-drawn key points. Default: `3.0`.

- labelsize:

  Numeric scalar. Text size for repelled labels (in ggplot2 units).
  Default: `3.1`.

- max.overlaps:

  Integer. Passed to
  [`geom_text_repel`](https://ggrepel.slowkow.com/reference/geom_text_repel.html).
  Default: `Inf`.

- label_colors:

  Named character vector with elements `"Target"` and `"Top"`. Text
  colours for key-label and top-N labels respectively.

- return_data:

  Logical. If `TRUE`, returns a named list with elements `plot`, `data`
  (the full joined data frame), and `label_data` (the subset used for
  labels) instead of just the plot object. Default: `FALSE`.

## Value

A [`ggplot`](https://ggplot2.tidyverse.org/reference/ggplot.html)
object, or when `return_data = TRUE` a named list with elements `plot`,
`data`, and `label_data`.

## Details

### Directional groups

Each feature is assigned to exactly one mutually exclusive group in the
following priority order:

1.  `"both-up"` – up in both x and y

2.  `"both-down"` – down in both x and y

3.  `"x-up"` – up in x only

4.  `"x-down"` – down in x only

5.  `"y-up"` – up in y only

6.  `"y-down"` – down in y only

7.  `"neither"` – does not meet any threshold

When `require_sig = TRUE`, "up/down" means the feature passes both the
p-value and fold-change thresholds. When `FALSE`, only the fold-change
threshold is applied.

### Top-N label ranking

Ranking for `label_top_n` is performed *globally* across all eligible
groups rather than per-group. `"both-up"` and `"both-down"` are
automatically included in the eligible pool when their constituent
directional groups appear in `label_groups`, so they are never
inadvertently excluded from a small within-group pool.

### Colour scale

`scale_color_manual` is called once with the combined point and label
text palette so that the two do not silently override each other.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_2D_scatter(
  x      = diff_final[["imp_se_std"]],
  y      = diff_final[["nonimp_se_unmatched_phos"]],
  x_key  = "name",              y_key  = "final_id",
  x_col  = "tnfa_vs_pbs_diff",  y_col  = "tnfa_vs_pbs_diff",
  x_anno = "name",              y_anno = "name",
  x_padj = "tnfa_vs_pbs_p.adj", y_padj = "tnfa_vs_pbs_p.adj",
  as_df          = DEP2::get_df_wide,
  label_top_n    = 10,
  label_groups   = c("y-up", "y-down"),
  highlight_groups = c("y-up", "y-down"),
  label_keys     = c("NPHS1", "THSD7A", "C3", "PIEZO1"),
  x_label        = "Imputed proteome\nTNFa vs ctrl",
  y_label        = "Non-imputed phospho\nTNFa vs ctrl",
  x_lim          = c(-4, 4),
  title          = "TNFa 48h vs ctrl 48h",
  require_sig    = FALSE
)
} # }
```
