# Proteomics cookbook: from Spectronaut to figures

This cookbook takes you from a Spectronaut export to volcano plots,
heatmaps and GO enrichment, using `proteoSE`. It assumes **no R and no
statistics**. Each chapter is one task, takes 20–40 minutes, and runs on
example data that ships with the package, so you can follow along before
touching your own data.

## The chapters

| \# | Chapter | You will be able to… |
|----|----|----|
| 0 | [R in 30 minutes](https://adhutz.github.io/proteoSE/articles/cookbook_00_r_basics.md) | run code, read an error, find help |
| 1 | [Import Spectronaut data](https://adhutz.github.io/proteoSE/articles/cookbook_01_import.md) | get your export into R as one object |
| 2 | [Quality control & filtering](https://adhutz.github.io/proteoSE/articles/cookbook_02_qc_filter.md) | spot a bad sample, remove sparse proteins |
| 3 | [Missing values](https://adhutz.github.io/proteoSE/articles/cookbook_03_missing_values.md) | understand why values are missing and fill them |
| 4 | [Which proteins changed?](https://adhutz.github.io/proteoSE/articles/cookbook_04_differential.md) | test groups against each other, incl. complex comparisons |
| 5 | [Plots](https://adhutz.github.io/proteoSE/articles/cookbook_05_plots.md) | make volcano plots, heatmaps and a PCA |
| 6 | [GO enrichment](https://adhutz.github.io/proteoSE/articles/cookbook_06_go.md) | learn what GO is and which biology changed |
| 7 | [Reshape, save, export](https://adhutz.github.io/proteoSE/articles/cookbook_07_reshape_export.md) | get tables out for Excel, data into ggplot |

Do 0 and 1 in order. After that, every chapter starts with a short
“catch-up” block that recreates what the previous chapters made, so you
can jump straight to what you need.

## The whole analysis on one screen

    Spectronaut export
      └─ optimized_spectronaut_to_se()   1  import         → one object: se
           └─ filter_perseus()           2  filter         → drop sparse proteins
                └─ impute_perseus()      3  fill gaps      → no missing values
                     └─ test_diff_limma() 4  statistics    → fold changes + p-values
                          ├─ plot_volcano(), Heatmap()  5  figures
                          ├─ enrichGO()                 6  biology
                          └─ get_df_wide() / write      7  tables for others

## Your own analysis

When you start on real data, don’t copy-paste from these pages. Use the
template, which has every step in order with “check this before you go
on” notes:

``` r

rmarkdown::draft("my_analysis.Rmd", template = "proteoSE-analysis",
                 package = "proteoSE", edit = FALSE)
```

In RStudio you can also use *File → New File → R Markdown… → From
Template → proteoSE analysis*.

## When you are stuck

Use these in order: (1) read the error message, (2) open the help page
(`?function_name`), (3) search this site (top right), (4) ask Claude
with the recipe from [chapter
0](https://adhutz.github.io/proteoSE/articles/cookbook_00_r_basics.html#getting-help),
(5) ask Arvid, bringing what you tried in 1–4.
