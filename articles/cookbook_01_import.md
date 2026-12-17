# 1 · Import Spectronaut data

**Goal:** turn your Spectronaut export into one R object that holds the
intensities, the protein annotation and the sample information together.

## What you need from Spectronaut

Two tab-separated files:

1.  **The protein report**: one row per protein group, one
    `PG.Log2Quantity` column per run, plus the annotation columns
    `PG.ProteinGroups`, `PG.Genes`, `PG.ProteinDescriptions`,
    `PG.Organisms`.
2.  **The condition setup**: which run belongs to which condition and
    replicate (`Run.Label`, `Condition`, `Replicate`, `File.Name`).

The example files shipped with proteoSE show the exact layout. Open them
next to your own export and compare the column names:

``` r

library(proteoSE)
library(SummarizedExperiment)

report_path <- system.file("extdata", "example_project_report.tsv",     package = "proteoSE")
cond_path   <- system.file("extdata", "example_project_conditions.tsv", package = "proteoSE")

report <- read.delim(report_path, check.names = FALSE)
colnames(report)[1:6]
#> [1] "PG.ProteinGroups"               "PG.Genes"                      
#> [3] "PG.ProteinDescriptions"         "PG.Organisms"                  
#> [5] "[1] Ctrl_1.raw.PG.Log2Quantity" "[2] Ctrl_2.raw.PG.Log2Quantity"
read.delim(cond_path)
#>       Run.Label    Label Condition Replicate    File.Name
#> 1    Ctrl_1.raw   Ctrl_1      Ctrl         1   Ctrl_1.raw
#> 2    Ctrl_2.raw   Ctrl_2      Ctrl         2   Ctrl_2.raw
#> 3    Ctrl_3.raw   Ctrl_3      Ctrl         3   Ctrl_3.raw
#> 4    Ctrl_4.raw   Ctrl_4      Ctrl         4   Ctrl_4.raw
#> 5    Ctrl_5.raw   Ctrl_5      Ctrl         5   Ctrl_5.raw
#> 6  TreatA_1.raw TreatA_1    TreatA         1 TreatA_1.raw
#> 7  TreatA_2.raw TreatA_2    TreatA         2 TreatA_2.raw
#> 8  TreatA_3.raw TreatA_3    TreatA         3 TreatA_3.raw
#> 9  TreatA_4.raw TreatA_4    TreatA         4 TreatA_4.raw
#> 10 TreatA_5.raw TreatA_5    TreatA         5 TreatA_5.raw
#> 11 TreatB_1.raw TreatB_1    TreatB         1 TreatB_1.raw
#> 12 TreatB_2.raw TreatB_2    TreatB         2 TreatB_2.raw
#> 13 TreatB_3.raw TreatB_3    TreatB         3 TreatB_3.raw
#> 14 TreatB_4.raw TreatB_4    TreatB         4 TreatB_4.raw
#> 15 TreatB_5.raw TreatB_5    TreatB         5 TreatB_5.raw
```

Loading proteoSE prints a few warnings about masked functions and
replaced imports. That’s normal (chapter 0).

The example is a made-up experiment: human cells, **Ctrl** vs two
treatments **TreatA** and **TreatB**, five replicates each, 15 runs.

> For your own data, use `report_path <- "my_report.tsv"`, a path
> relative to your RStudio project folder.

## Import

``` r

se <- optimized_spectronaut_to_se(
  report         = report_path,
  conditionSetup = cond_path,
  candidates     = NULL     # we do the statistics ourselves, not Spectronaut
)
```

## What did we just make?

`se` is a **SummarizedExperiment**: three tables glued together so they
can never get out of sync. Remove a sample and its column disappears
from all of them at once.

                     colData(se): one row per SAMPLE
                     (condition, replicate, ...)
                     ┌──────────────────────────┐
     rowData(se):    │                          │
     one row per     │   assay(se):             │
     PROTEIN         │   intensity matrix       │
     (gene, ID,      │   proteins × samples     │
     description,    │   (log2)                 │
     later: results) │                          │
                     └──────────────────────────┘

Print it first, every time:

``` r

se
#> class: SummarizedExperiment 
#> dim: 4000 15 
#> metadata(0):
#> assays(1): ''
#> rownames(4000): ASB15 N4BP2 ... PRSS48 G3BP2
#> rowData names(8): protein_groups genes ... gene_names protein_ids
#> colnames(15): Ctrl_1 Ctrl_2 ... TreatB_4 TreatB_5
#> colData names(9): label ID ... old_label sample
```

Read that output: **4000 proteins × 15 samples**, one assay. Now look at
each part:

``` r

assay(se)[1:3, 1:4]              # intensities, log2 scale; NA = not measured
#>       Ctrl_1 Ctrl_2 Ctrl_3 Ctrl_4
#> ASB15 16.357 16.170 16.952 16.314
#> N4BP2     NA 15.818 15.095 15.306
#> CD80      NA 15.531 15.016     NA
head(rowData(se)[, c("gene_names", "protein_ids", "protein_descriptions")], 3)
#> DataFrame with 3 rows and 3 columns
#>        gene_names protein_ids protein_descriptions
#>       <character> <character>          <character>
#> ASB15       ASB15  A0A384NYV2        ankyrin re...
#> N4BP2       N4BP2      B2ZZ87        NEDD4 bind...
#> CD80         CD80      A0N0P2        CD80 molec...
colData(se)[, c("condition", "replicate")]
#> DataFrame with 15 rows and 2 columns
#>            condition replicate
#>          <character> <numeric>
#> Ctrl_1          Ctrl         1
#> Ctrl_2          Ctrl         2
#> Ctrl_3          Ctrl         3
#> Ctrl_4          Ctrl         4
#> Ctrl_5          Ctrl         5
#> ...              ...       ...
#> TreatB_1      TreatB         1
#> TreatB_2      TreatB         2
#> TreatB_3      TreatB         3
#> TreatB_4      TreatB         4
#> TreatB_5      TreatB         5
table(se$condition)              # se$x is a shortcut for colData(se)$x
#> 
#>   Ctrl TreatA TreatB 
#>      5      5      5
```

**Check before you go on:**

- Is the number of samples what you measured?
- Does every sample have the right condition? A typo in Spectronaut
  (`Ctrl` vs `ctrl`) becomes a fourth group here. Fix it in the
  condition setup file and import again.
- Are the gene names real gene symbols? GO analysis (chapter 6) needs
  them.

## Subsetting: the one trick you’ll use everywhere

`se[rows, columns]` works like a table. Rows are proteins, columns are
samples:

``` r

se[, se$condition != "TreatB"]   # drop all TreatB samples
#> class: SummarizedExperiment 
#> dim: 4000 10 
#> metadata(0):
#> assays(1): ''
#> rownames(4000): ASB15 N4BP2 ... PRSS48 G3BP2
#> rowData names(8): protein_groups genes ... gene_names protein_ids
#> colnames(10): Ctrl_1 Ctrl_2 ... TreatA_4 TreatA_5
#> colData names(9): label ID ... old_label sample
se[1:10, ]                       # first 10 proteins
#> class: SummarizedExperiment 
#> dim: 10 15 
#> metadata(0):
#> assays(1): ''
#> rownames(10): ASB15 N4BP2 ... TREX1 ANO10
#> rowData names(8): protein_groups genes ... gene_names protein_ids
#> colnames(15): Ctrl_1 Ctrl_2 ... TreatB_4 TreatB_5
#> colData names(9): label ID ... old_label sample
```

## Next

[2 · Quality control & filtering
→](https://adhutz.github.io/proteoSE/articles/cookbook_02_qc_filter.md)
