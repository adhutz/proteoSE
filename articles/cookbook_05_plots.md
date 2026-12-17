# 5 · Plots: volcano & heatmap

**Goal:** the two figures every proteomics paper has: a volcano plot per
comparison and a heatmap of the hits. Also how to check a hit and how to
save figures.

**Catch-up**: run this if you’re starting here

``` r

library(proteoSE)
library(SummarizedExperiment)
se <- optimized_spectronaut_to_se(
  report         = system.file("extdata", "example_project_report.tsv",     package = "proteoSE"),
  conditionSetup = system.file("extdata", "example_project_conditions.tsv", package = "proteoSE"),
  candidates     = NULL)
se_filt <- filter_perseus(se, perc_na = 0.33, filter_mode = "each_group")
se_imp  <- impute_perseus(se_filt)
se_diff <- test_diff_limma(se_imp,
  advanced_contrast = c("TreatA - Ctrl", "TreatB - Ctrl", "TreatA - TreatB",
                        both_vs_Ctrl = "(TreatA + TreatB)/2 - Ctrl"),
  fdr.type = "BH")
se_diff <- DEP2::add_rejections(se_diff, alpha = 0.05, lfc = 0.58)
```

## Volcano plot

One dot per protein. **x** = log2 fold change (left: down, right: up),
**y** = −log10 p-value (higher means more certain). Hits sit in the top
corners.

``` r

v <- proteoSE::plot_volcano(se_diff, contrast = "TreatA_vs_Ctrl",
                            sig_from_column = TRUE, top_n_sign = 15)
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the proteoSE package.
#>   Please report the issue at <https://github.com/adhutz/proteoSE/issues>.
#> This warning is displayed once per session.
#> Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
#> generated.
v$plot_out
```

![](cookbook_05_plots_files/figure-html/unnamed-chunk-3-1.png)

Notes:

- `proteoSE::` because DEP2 has its own
  [`plot_volcano()`](https://adhutz.github.io/proteoSE/reference/plot_volcano.md)
  (chapter 0).
- `sig_from_column = TRUE` colours by the hits you called with
  `add_rejections()`, so the plot and your hit list always agree.
- It returns a list: `v$plot_out` is the plot, `v$df_out` the data
  behind it.
- Highlight proteins you care about with
  `target_names = c("ATF4", "EIF2AK3")`.

**What a healthy volcano looks like:** roughly symmetric, most dots at
the bottom middle. If everything leans to one side, suspect a
normalization problem (chapter 3).

## Check a hit before you believe it

Before building a story on a protein, look at its raw values. Were they
measured or invented by imputation?

``` r

p <- "EIF2AK3"
data.frame(condition = se_diff$condition,
           value     = assay(se_diff)[p, ],
           imputed   = assay(se_diff, "imputed")[p, ] == 1)
#>          condition    value imputed
#> Ctrl_1        Ctrl 14.26000   FALSE
#> Ctrl_2        Ctrl 14.14400   FALSE
#> Ctrl_3        Ctrl 13.51934    TRUE
#> Ctrl_4        Ctrl 14.06633    TRUE
#> Ctrl_5        Ctrl 14.18900   FALSE
#> TreatA_1    TreatA 17.19700   FALSE
#> TreatA_2    TreatA 17.02000   FALSE
#> TreatA_3    TreatA 16.98000   FALSE
#> TreatA_4    TreatA 17.29400   FALSE
#> TreatA_5    TreatA 17.11000   FALSE
#> TreatB_1    TreatB 13.85666    TRUE
#> TreatB_2    TreatB 15.46000   FALSE
#> TreatB_3    TreatB 14.71100   FALSE
#> TreatB_4    TreatB 14.81700   FALSE
#> TreatB_5    TreatB 14.18200   FALSE
```

A hit that’s “up in TreatA” because Ctrl was all imputed tells you the
protein was *undetected* in Ctrl. That might be real, but say so.

## Heatmap with ComplexHeatmap

A heatmap shows a matrix as colours. Rows are proteins, columns are
samples. We plot only the hits, and **centre each row** (subtract its
mean) so the colour shows “higher or lower than this protein’s average”
instead of raw abundance. Otherwise abundant proteins would dominate.

``` r

library(ComplexHeatmap)

hits <- se_diff[which(rowData(se_diff)$significant), ]
m <- assay(hits)
m <- m - rowMeans(m)              # centre each protein

Heatmap(m,
        name           = "log2 vs\nmean",
        column_split   = hits$condition,   # one block per condition
        row_km         = 4,                # cut proteins into 4 clusters
        show_row_names = FALSE)
```

![](cookbook_05_plots_files/figure-html/unnamed-chunk-5-1.png)

Read it as blocks: each row cluster is a group of proteins that behave
alike, for example “up in TreatA only” or “down in TreatB only”.

Arguments you’ll want:

| argument | does |
|----|----|
| `row_km = 4` | k-means clusters of proteins (try 3–6). Rerunning can shuffle the cluster order; call `set.seed(1)` first for a stable result |
| `column_split = hits$condition` | gaps between conditions |
| `cluster_columns = FALSE` | keep samples in their original order |
| `show_row_names = TRUE` | gene names (only readable for \< ~60 proteins) |
| `top_annotation = HeatmapAnnotation(condition = hits$condition)` | coloured bar above the columns |

Full manual, when you need more:
<https://jokergoo.github.io/ComplexHeatmap-reference/book/>

**Which proteins are in which cluster?** You’ll want this for GO
analysis (chapter 6).
[`plot_heatmap_clustered()`](https://adhutz.github.io/proteoSE/reference/plot_heatmap_clustered.md)
makes a k-means heatmap and returns the cluster membership:

``` r

hm <- plot_heatmap_clustered(hits, k = 4)   # draws the heatmap, too
```

![](cookbook_05_plots_files/figure-html/unnamed-chunk-6-1.png)

    #> Warning: The heatmap has not been initialized. You might have different results
    #> if you repeatedly execute this function, e.g. when row_km/column_km was
    #> set. It is more suggested to do as `ht = draw(ht); column_order(ht)`.
    #> Warning: The heatmap has not been initialized. You might have different results
    #> if you repeatedly execute this function, e.g. when row_km/column_km was
    #> set. It is more suggested to do as `ht = draw(ht); row_order(ht)`.
    head(hm$clusters)
    #>   cluster_1 cluster_2 cluster_3 cluster_4
    #> 1    ZNF276     GSTM3     QRFPR      PROZ
    #> 2    METTL3   PLEKHM2      SHC1     OR9G1
    #> 3   ZKSCAN1    OR52R1      CAPS    MRPL50
    #> 4    ERLEC1     ECHS1     KIF3A    ZNF583
    #> 5     FBXO6     GPR39     ELFN2       SYP
    #> 6   C3orf80     APBB3    ADGRE2     PEDS1

It uses a fixed random seed, so the clusters are the same every run. The
“heatmap has not been initialized” warnings come from inside DEP2 and
are harmless.

## Saving figures

ggplot-based plots (volcano, PCA, …):

``` r

ggplot2::ggsave("volcano_TreatA.pdf", v$plot_out, width = 6, height = 5)
```

Heatmaps and anything else:

``` r

pdf("heatmap_hits.pdf", width = 6, height = 8)
draw(Heatmap(m, name = "log2 vs\nmean", column_split = hits$condition, row_km = 4))
dev.off()
```

Save as **PDF**: it stays sharp at any size and can be edited in
Illustrator/Inkscape. Use PNG only for slides.

## Next

[6 · GO enrichment
→](https://adhutz.github.io/proteoSE/articles/cookbook_06_go.md)
