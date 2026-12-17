# 7 · Reshape, save, export

**Goal:** get your results out of the object: as a table for colleagues,
in the shape ggplot wants for custom figures, and saved so you never
have to rerun everything.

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
  advanced_contrast = c("TreatA - Ctrl", "TreatB - Ctrl"), fdr.type = "BH")
se_diff <- DEP2::add_rejections(se_diff, alpha = 0.05, lfc = 0.58)
```

## Wide and long

The same data can be laid out two ways:

    WIDE: one row per protein               LONG: one row per protein × sample
    gene    Ctrl_1  Ctrl_2  TreatA_1        gene    sample    intensity
    ATF4    18.2    18.0    20.1            ATF4    Ctrl_1    18.2
    EIF3D   16.1    16.3    18.9            ATF4    Ctrl_2    18.0
                                            ATF4    TreatA_1  20.1
                                            EIF3D   Ctrl_1    16.1
                                            ...

**Wide** is what people want in Excel. **Long** is what ggplot wants:
every column is one variable you can put on an axis, a colour or a
facet.

## Wide: a results table for Excel

``` r

wide <- DEP2::get_df_wide(se_diff)
dim(wide)
#> [1] 2831   53
head(colnames(wide), 20)
#>  [1] "name"                 "Ctrl_1"               "Ctrl_2"              
#>  [4] "Ctrl_3"               "Ctrl_4"               "Ctrl_5"              
#>  [7] "TreatA_1"             "TreatA_2"             "TreatA_3"            
#> [10] "TreatA_4"             "TreatA_5"             "TreatB_1"            
#> [13] "TreatB_2"             "TreatB_3"             "TreatB_4"            
#> [16] "TreatB_5"             "protein_groups"       "genes"               
#> [19] "protein_descriptions" "organisms"
```

One row per protein: intensities per sample, annotation, and every
`_diff` / `_p.adj` / `_significant` column. Write it out:

``` r

write.csv(wide, "results_all_proteins.csv", row.names = FALSE)

# a real .xlsx file (install once with install.packages("writexl")):
writexl::write_xlsx(wide, "results_all_proteins.xlsx")
```

Just the hits, with just the columns a colleague needs:

``` r

hits_A <- wide[which(wide$TreatA_vs_Ctrl_significant),
               c("gene_names", "protein_ids", "TreatA_vs_Ctrl_diff", "TreatA_vs_Ctrl_p.adj")]
hits_A <- hits_A[order(hits_A$TreatA_vs_Ctrl_p.adj), ]
head(hits_A)
#>      gene_names protein_ids TreatA_vs_Ctrl_diff TreatA_vs_Ctrl_p.adj
#> 699       EIF3D      A8MWD3            2.566600         1.218173e-06
#> 230        BFAR      H3BMP2            2.801200         1.225094e-06
#> 483       CNOT9      B2RE59           -2.799400         1.225094e-06
#> 932      GLYCTK      Q8IVS8           -2.613200         1.225094e-06
#> 2545    TRAM1L1      Q8N2L7            2.949283         1.225094e-06
#> 2696       WFS1  A0A0S2Z4V6            2.695183         1.225094e-06
```

## Long: intensities for custom plots

``` r

long <- DEP2::get_df_long(se_diff)
head(long[, c("gene_names", "sample", "condition", "intensity")])
#>   gene_names sample condition intensity
#> 1    A3GALT2 Ctrl_1      Ctrl    15.791
#> 2    AADACL3 Ctrl_1      Ctrl    15.285
#> 3       AAMP Ctrl_1      Ctrl    15.962
#> 4      AANAT Ctrl_1      Ctrl    17.701
#> 5       AARD Ctrl_1      Ctrl    19.069
#> 6      AARS2 Ctrl_1      Ctrl    19.119
```

Now any plot is a few lines of ggplot. Here, a handful of proteins
across conditions:

``` r

library(ggplot2)
goi <- c("ATF4", "EIF2AK3", "HSP90AB1")

ggplot(long[long$gene_names %in% goi, ],
       aes(x = condition, y = intensity, colour = condition)) +
  geom_point(position = position_jitter(width = 0.15)) +
  facet_wrap(~ gene_names, scales = "free_y") +
  labs(y = "log2 intensity") +
  theme_bw()
```

![](cookbook_07_reshape_export_files/figure-html/unnamed-chunk-7-1.png)

How to read a ggplot call: `ggplot(data, aes(...))` says which
**columns** go where (x, y, colour). Each `+ geom_...()` adds a layer,
[`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)
makes one panel per value of a column, and `theme_...()` controls the
look. For more, the [R Graph Gallery](https://r-graph-gallery.com/) has
a copy-paste example for every plot type.

## Results of all contrasts in one long table

``` r

res_long <- test_diff_long(se_diff)
head(res_long[, c("gene_names", "contrast", "diff", "significant")])
#> # A tibble: 6 × 4
#>   gene_names contrast         diff significant
#>   <chr>      <chr>           <dbl> <lgl>      
#> 1 A3GALT2    TreatA_vs_Ctrl -0.260 FALSE      
#> 2 A3GALT2    TreatB_vs_Ctrl -0.370 FALSE      
#> 3 AADACL3    TreatA_vs_Ctrl  0.655 FALSE      
#> 4 AADACL3    TreatB_vs_Ctrl  0.351 FALSE      
#> 5 AAMP       TreatA_vs_Ctrl  0.960 FALSE      
#> 6 AAMP       TreatB_vs_Ctrl  0.503 FALSE
```

One row per protein × contrast. Handy for counting or plotting across
contrasts:

``` r

table(res_long$contrast, res_long$significant)
#>                 
#>                  FALSE TRUE
#>   TreatA_vs_Ctrl  2658  173
#>   TreatB_vs_Ctrl  2681  150
```

## Reshaping any table yourself

If a table is wide and you need it long (or the reverse), use **tidyr**:

``` r

library(tidyr)
small <- data.frame(gene = c("ATF4", "EIF3D"),
                    Ctrl = c(18.2, 16.1), TreatA = c(20.1, 18.9))
long_small <- pivot_longer(small, cols = -gene,
                           names_to = "condition", values_to = "intensity")
long_small
#> # A tibble: 4 × 3
#>   gene  condition intensity
#>   <chr> <chr>         <dbl>
#> 1 ATF4  Ctrl           18.2
#> 2 ATF4  TreatA         20.1
#> 3 EIF3D Ctrl           16.1
#> 4 EIF3D TreatA         18.9
pivot_wider(long_small, names_from = condition, values_from = intensity)
#> # A tibble: 2 × 3
#>   gene   Ctrl TreatA
#>   <chr> <dbl>  <dbl>
#> 1 ATF4   18.2   20.1
#> 2 EIF3D  16.1   18.9
```

`cols = -gene` means “every column except `gene`”. Those become the new
rows.

## Save your work

Save the object at the end of each analysis. It holds everything: raw
values, imputed values, annotation and all test results.

``` r

saveRDS(se_diff, "se_diff.rds")
# next week:
se_diff <- readRDS("se_diff.rds")
```

And record which package versions you used, for your methods section and
for anyone trying to reproduce it:

``` r

writeLines(capture.output(sessionInfo()), "session_info.txt")
```

## You’re done

That’s the full analysis. For your own data, start from the template:

``` r

rmarkdown::draft("my_analysis.Rmd", template = "proteoSE-analysis",
                 package = "proteoSE", edit = FALSE)
```

**Where next:** phosphoproteomics is in the [phospho
vignette](https://adhutz.github.io/proteoSE/articles/Phosphoproteome_analysis.md);
every function is listed under
[Reference](https://adhutz.github.io/proteoSE/reference/index.md).
