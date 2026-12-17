# Deprecated function names (renamed in Phase 3)

These functions have been renamed for consistency (snake_case,
predictable `verb_noun` prefixes). The old names still work but emit a
deprecation warning and forward to the new function.

## Usage

``` r
scatterPlot(...)

corr_plot(...)

clustered_heatmap(...)

my_theme(...)

colab_subset_df(...)

plot_indiviuals(...)

fix_maxq_pig(...)

se_GOE(...)

to_long(...)

advanced_test(...)

long_test(...)

add_sign(...)

theme_sev(...)
```

## Arguments

- ...:

  Passed on to the renamed function.

## Value

The value returned by the renamed function.

## Details

- `scatterPlot`:

  use
  [`plot_scatter`](https://adhutz.github.io/proteoSE/reference/plot_scatter.md)

- `corr_plot`:

  use
  [`plot_correlation`](https://adhutz.github.io/proteoSE/reference/plot_correlation.md)

- `clustered_heatmap`:

  use
  [`plot_heatmap_clustered`](https://adhutz.github.io/proteoSE/reference/plot_heatmap_clustered.md)

- `my_theme`:

  use
  [`theme_proteoSE`](https://adhutz.github.io/proteoSE/reference/theme_proteoSE.md)

- `colab_subset_df`:

  use
  [`subset_results`](https://adhutz.github.io/proteoSE/reference/subset_results.md)

- `plot_indiviuals`:

  use
  [`plot_individuals`](https://adhutz.github.io/proteoSE/reference/plot_individuals.md)

- `fix_maxq_pig`:

  use
  [`fix_maxquant_pig_annotation`](https://adhutz.github.io/proteoSE/reference/fix_maxquant_pig_annotation.md)

- `se_GOE`:

  use
  [`enrich_go_se`](https://adhutz.github.io/proteoSE/reference/enrich_go_se.md)

- `to_long`:

  use
  [`se_to_long`](https://adhutz.github.io/proteoSE/reference/se_to_long.md)

- `advanced_test`:

  use
  [`test_diff_limma`](https://adhutz.github.io/proteoSE/reference/test_diff_limma.md)

- `long_test`:

  use
  [`test_diff_long`](https://adhutz.github.io/proteoSE/reference/test_diff_long.md)

- `add_sign`:

  use
  [`add_significance`](https://adhutz.github.io/proteoSE/reference/add_significance.md)

- `theme_sev`:

  use
  [`theme_proteoSE`](https://adhutz.github.io/proteoSE/reference/theme_proteoSE.md)
