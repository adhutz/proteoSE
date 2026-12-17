# Prepare iPATH3 annotation tables from proteomics results

Converts a `SummarizedExperiment` or wide result data frame into one or
more iPATH3-ready annotation tables, with line color representing fold
change and line width representing statistical significance.

## Usage

``` r
prep_ipath3(
  x,
  contrasts = "all",
  pval_or_qval = c("pval", "qval"),
  cut_off = 0.05,
  color_mode = c("binary", "continuous"),
  range_mode = c("local", "total"),
  width_range = c(10, 20),
  clip_fc = NULL,
  color_pal = c("#3B82F6", "#eeeeee", "#EF4444"),
  color_res = 256,
  id_col = "uni_prot_ids",
  id_mode = c("first", "all"),
  collapse_duplicates = c("none", "first", "max_width"),
  diff_suffix = "_diff",
  pval_suffix = "_p.val",
  qval_suffix = "_p.adj",
  open_in_browser = TRUE,
  ipath_url = "https://pathways.embl.de/ipath3.cgi?map=metabolic",
  plot_scalebars = TRUE,
  neutral_color = "#eeeeee",
  copy_to_clipboard = FALSE,
  clipboard_mode = c("combined", "first")
)
```

## Arguments

- x:

  A `SummarizedExperiment` or a `data.frame`. If a
  `SummarizedExperiment` is supplied, it is converted to a wide data
  frame via
  [`DEP2::get_df_wide()`](https://rdrr.io/pkg/DEP2/man/get_df_wide.html).

- contrasts:

  Character vector of contrast names to use, or `"all"` to use all
  available contrasts detected from the fold-change columns.

- pval_or_qval:

  Which significance column type to use for filtering and width scaling.
  One of `"pval"` or `"qval"`.

- cut_off:

  Numeric scalar. Significance threshold applied to the selected p-value
  or adjusted p-value column.

- color_mode:

  Character scalar. One of `"binary"` or `"continuous"`. In binary mode,
  significant positive and negative fold changes are assigned fixed
  high/low colors and non-significant entries are grey. In continuous
  mode, only significant entries are colored by fold change and
  non-significant entries are grey.

- range_mode:

  Character scalar. One of `"local"` or `"total"`. In local mode, the
  color scale is computed separately for each contrast. In total mode,
  one global symmetric fold-change range is used across all selected
  contrasts.

- width_range:

  Numeric vector of length 2 giving the minimum and maximum iPATH3 line
  widths.

- clip_fc:

  Optional numeric scalar. If supplied, fold changes are clipped to
  `[-clip_fc, clip_fc]` for color scaling. Values beyond this range are
  shown with the most extreme colors.

- color_pal:

  Character vector of colors used for the fold-change gradient.
  Typically low, midpoint, and high.

- color_res:

  Integer scalar giving the number of colors used to build the gradient.

- id_col:

  Character scalar. Column containing UniProt identifiers. Default is
  `"uni_prot_ids"`.

- id_mode:

  How to handle multiple UniProt IDs within one row. One of:

  - `"first"`: keep only the first UniProt ID

  - `"all"`: split all semicolon-separated UniProt IDs into separate
    iPATH3 rows

- collapse_duplicates:

  How to handle duplicated `ipath3_id` values after ID expansion. One
  of:

  - `"none"`: keep all rows

  - `"first"`: keep the first row per `ipath3_id`

  - `"max_width"`: keep the row with the largest line width per
    `ipath3_id`

- diff_suffix:

  Character scalar giving the suffix for fold-change columns. Default is
  `"_diff"`.

- pval_suffix:

  Character scalar giving the suffix for p-value columns. Default is
  `"_p.val"`.

- qval_suffix:

  Character scalar giving the suffix for adjusted p-value columns.
  Default is `"_p.adj"`.

- open_in_browser:

  Logical; if `TRUE`, open iPATH3 in the browser.

- ipath_url:

  Character scalar. URL to open when `open_in_browser = TRUE`.

- plot_scalebars:

  Logical; if `TRUE`, print one fold-change scalebar per contrast.

- neutral_color:

  Character scalar used for non-significant entries.

- copy_to_clipboard:

  Logical; if `TRUE`, copy iPATH3 output to the system clipboard using
  [`clipr::write_clip()`](http://matthewlincoln.net/clipr/reference/write_clip.md).

- clipboard_mode:

  How to copy output when `copy_to_clipboard = TRUE`. One of:

  - `"combined"`: combine all selected contrasts into one data frame and
    add a `contrast` column

  - `"first"`: copy only the first contrast

## Value

A named list, one element per contrast.

## Details

This function is designed for DEP2-style proteomics output where each
contrast has columns such as `"<contrast>_diff"` together with either
`"<contrast>_p.val"` or `"<contrast>_p.adj"`.

For each selected contrast, the function:

1.  identifies the fold-change and significance columns

2.  assigns colors according to `color_mode`

3.  assigns line widths based on significance

4.  extracts UniProt IDs from `id_col`

5.  optionally collapses duplicated `ipath3_id` values

6.  creates an iPATH3-ready table with columns `ipath3_id`, `color`, and
    `width`

In `id_mode = "first"`, only the first UniProt ID per row is used. In
`id_mode = "all"`, all semicolon-separated UniProt IDs are expanded into
separate rows.

If `copy_to_clipboard = TRUE` and more than one contrast is selected,
`clipboard_mode = "combined"` copies a single combined table with a
`contrast` column, which is usually the most practical clipboard format.

The returned object is a named list with one entry per contrast. Each
entry contains:

- `df`: iPATH3-ready annotation data frame

- `scalebar`: data frame describing the fold-change color scale

## Examples

``` r
if (FALSE) { # \dontrun{
res_ipath <- prep_ipath3(
  x = se,
  contrasts = "all",
  pval_or_qval = "pval",
  cut_off = 0.01,
  color_mode = "continuous",
  range_mode = "local",
  width_range = c(10, 20),
  clip_fc = 0.58,
  id_mode = "all",
  collapse_duplicates = "max_width"
)

prep_ipath3(
  x = se,
  contrasts = c("tnfa50_48h_vs_ctrl_48h", "il1b_vs_ctrl"),
  copy_to_clipboard = TRUE,
  clipboard_mode = "combined"
)
} # }
```
